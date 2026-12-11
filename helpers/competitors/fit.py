"""The automated methods receive the same prepared flux/error measurements."""

from pathlib import Path
import time
import numpy as np
import pandas as pd
from ..common import identity, read_json, write_json


def fit_competitor(data, output, method, workers=8, snr_threshold=5.0):
    output = Path(output)
    settings = {"method": method, "snr_threshold": snr_threshold}
    fingerprint = identity(data, settings)
    marker = output / "summary.json"
    if marker.exists():
        saved = read_json(marker)
        if saved["input_configuration_sha256"] != fingerprint:
            raise ValueError("Existing competitor output has different inputs/settings")
        return saved
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    if method == "template":
        from .template_search import fit_spectrum

        result = fit_spectrum(data, jobs=workers)
        best = result["best"]
        for key in ("model", "continuum", "lines", "background"):
            pd.DataFrame({"wavelength": data.wavelength, key: best[key]}).to_csv(
                output / (key + ".csv"), index=False
            )
        record = {
            "z_map": float(best["z"]),
            "detected": None,
            "chi_square": float(best["chi_square"]),
            "n_evaluations": result["n_evaluations"],
        }
    elif method == "cwt":
        from . import passage_surrogate as adapter, cwt_run as api
        from .cwt_inventory import matched_inventory

        if not hasattr(__import__("scipy.signal", fromlist=["ricker"]), "ricker"):
            raise RuntimeError("Run CWT-LS in environment-cwt.yml (SciPy 1.14.1)")
        filters = {
            name: adapter.Spectrum(
                g.wavelength.to_numpy() * 1e4, g.flux.to_numpy(), g.err.to_numpy()
            )
            for name, g in data.groupby("filter", sort=False)
        }
        candidates = adapter.run_cwt_width_grid(
            filters,
            str(data.object_id.iloc[0]),
            api.CWT_WIDTHS,
            config_overrides={
                "n_sigma_above_cont": {5.0: 2.887, 7.0: 4.04, 10.0: 5.77}[snr_threshold]
            },
        )
        any_width = adapter.stable_candidates(candidates, 1)
        stable = adapter.stable_candidates(candidates, api.MINIMUM_STABLE_WIDTHS)
        hypotheses = (
            adapter.seeded_hypotheses(stable) if len(stable) else pd.DataFrame()
        )
        spectrum = api._combined_for_fitting(filters)
        with matched_inventory(adapter):
            rows = [
                api.attempt_fit(
                    dict(h, initial_fwhm_pix=api.INITIAL_FIT_FWHM_PIX),
                    spectrum,
                    adapter.run_conditional_fit,
                )
                for h in hypotheses.to_dict("records")
            ]
        if rows and all(row["outcome"] == "failure" for row in rows):
            raise RuntimeError(
                "Every CWT seed fit raised an error: " + str(rows[0]["error_message"])
            )
        fits = pd.DataFrame(rows, columns=api.FIT_COLUMNS)
        summary = api.rank_solutions(
            api.distinct_solutions(fits),
            object_id=str(data.object_id.iloc[0]),
            n_candidates=len(stable),
        )
        restricted = api.rank_passage_single_feature(
            fits, object_id=str(data.object_id.iloc[0]), n_candidates=len(stable)
        )
        if summary["best_hypothesis_id"] is not None:
            best_row = fits[fits.hypothesis_id == summary["best_hypothesis_id"]].iloc[0]
            import json

            parameters = np.asarray(json.loads(best_row.fit_parameters))
            curve = (
                adapter._released_fitting.emissionline_model(
                    parameters, data.wavelength.to_numpy() * 1e4, False, False, False
                )
                * 1e-5
            )
            pd.DataFrame({"wavelength": data.wavelength, "model": curve}).to_csv(
                output / "model.csv", index=False
            )
        fits.to_csv(output / "seed_fits.csv", index=False)
        stable.to_csv(output / "candidates.csv", index=False)
        value = summary["best_z"]
        record = {
            "z_map": float(value) if pd.notna(value) else None,
            "detected": bool(len(stable) and pd.notna(value)),
            "n_candidates": len(stable),
            "n_any_width_candidates": len(any_width),
            "n_failed_seed_fits": sum(row["outcome"] == "failure" for row in rows),
            "restricted_z_map": (
                float(restricted["best_z"]) if pd.notna(restricted["best_z"]) else None
            ),
            "status": summary["status"],
        }
    else:
        raise ValueError("method must be template or cwt")
    record.update(
        object_id=str(data.object_id.iloc[0]),
        method=method,
        input_configuration_sha256=fingerprint,
        settings=settings,
        workers=workers if method == "template" else 1,
        fit_seconds=time.perf_counter() - started,
    )
    write_json(marker, record)
    return record
