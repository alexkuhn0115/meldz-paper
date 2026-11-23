"""Template-fit generating means and paired noise/contamination experiments."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from .common import ROOT, cohort, write_json
from .competitors.template_core import TemplateFitter
from .competitors.template_library import TemplateLibrary
from .simulation_noise import generate_case, MASTER_SEED
from .simulation_strong import generate_case as strong_case


def generate(prepared, output, config, sources=None):
    prepared, output = Path(prepared), Path(output)
    if output.exists() and any(output.iterdir()):
        raise ValueError(
            "Simulation generation requires an empty output directory; generate once, then resume fits"
        )
    source_ids = pd.read_csv(ROOT / "data/simulation_sources.csv", dtype=str).object_id
    all_sources = set(source_ids)
    if sources is not None:
        if not set(sources).issubset(all_sources):
            raise ValueError(
                "Requested IDs are not in the declared simulation source panel"
            )
        source_ids = source_ids[source_ids.isin(sources)]
    if not len(source_ids):
        raise ValueError("No simulation sources requested")
    output.mkdir(parents=True, exist_ok=True)
    seed = config["simulation"]["seed"]
    if config["simulation"]["replicates"] != 10:
        raise ValueError(
            "The paper simulation design uses ten replicates per source and regime"
        )
    reference = cohort().set_index("object_id")
    tasks = []
    for object_id in source_ids:
        data = pd.read_csv(prepared / (object_id + ".csv"), dtype={"object_id": str})
        z = float(reference.loc[object_id, "z_best"])
        fitter = TemplateFitter(data, TemplateLibrary(), oversample=8)
        _, best = fitter.at_z(z, [1.2, 1.6, 2.0, 2.4, 2.8])
        data = data.copy()
        data["err"] *= np.sqrt(config["simulation"]["variance_multiplier"])
        bank = {
            "filter": data["filter"].to_numpy(),
            "wavelength": data.wavelength.to_numpy(),
            "err": data.err.to_numpy(),
            "mean": best["model"],
            "continuum": best["continuum"] + best["background"],
            "delta": best["delta"],
        }
        for truth, stream in [("MZ", 0), ("MB", 1)]:
            rng = np.random.default_rng(
                np.random.SeedSequence([seed, 401, int(object_id), stream])
            )
            order = rng.permutation(10)
            combined = set(rng.choice(10, size=2, replace=False).tolist())
            groups = dict(
                zip(
                    map(int, order),
                    np.repeat(["stray", "step", "edge", "trough", "t3"], 2),
                )
            )
            for replicate in range(10):
                index = int(object_id) * 100 + stream * 10 + replicate
                mild, metadata = generate_case(bank, truth, index, seed)
                strong, strong_metadata = strong_case(bank, truth, index, seed)
                scenarios = {
                    "baseline": mild["baseline"],
                    "mild_" + groups[replicate]: mild[groups[replicate]],
                }
                if groups[replicate] != "t3":
                    scenarios["strong_" + groups[replicate]] = strong[groups[replicate]]
                if replicate in combined:
                    scenarios["combined"] = strong["combined"]
                for scenario, value in scenarios.items():
                    key = f"{object_id}_{truth}_{replicate:02d}_{scenario}"
                    frame = data.copy()
                    frame["object_id"] = key
                    frame["flux"] = value["flux"]
                    frame.to_csv(output / (key + ".csv"), index=False)
                    tasks.append(
                        {
                            "case_id": key,
                            "source_id": object_id,
                            "truth": truth,
                            "true_redshift": z,
                            "replicate": replicate,
                            "scenario": scenario,
                        }
                    )
        write_json(
            output / (object_id + "_generating_fit.json"),
            {
                "z": z,
                "delta": float(best["delta"]),
                "coefficients": best["coefficients"].tolist(),
                "template_family": "Grizli FSPS continua and emission-line complexes",
            },
        )
    pd.DataFrame(tasks).to_csv(output / "cases.csv", index=False)
    write_json(
        output / "design.json",
        {
            "sources": len(source_ids),
            "source_ids": source_ids.tolist(),
            "full_study": set(source_ids) == all_sources,
            "n_cases": len(tasks),
            "seed": seed,
            "replicates_per_source_and_truth": 10,
            "template_fitting_shares_generating_family": True,
            "methods_for_lines": ["meldz", "cwt", "template"],
            "methods_for_controls": ["meldz", "cwt"],
        },
    )
