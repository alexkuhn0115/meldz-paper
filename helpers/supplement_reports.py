"""Remaining supplementary tables and text counts from clean stage outputs."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import meldz
from .common import read_json, contains, compatible


def additional_reports(args, primary, output):
    if args.prepared:
        data = pd.read_csv(
            Path(args.prepared) / (primary.object_id.iloc[0] + ".csv"),
            dtype={"object_id": str},
        )
        hp = meldz.build_jwst_setup(data).hyperparams
        pd.DataFrame(
            {
                "line": hp.lines,
                "rest_um": hp.lab,
                "prior_mean": hp.a2_vec,
                "prior_sd": hp.b2_vec,
                "exact_parent": hp.eta_parent_ind,
                "exact_ratio": hp.eta_fac,
            }
        ).to_csv(output / "intensity_priors.csv", index=False)
    if args.external:
        matched = pd.read_csv(args.external, dtype={"object_id": str})
        matches = primary.merge(
            matched, on="object_id", how="left", validate="one_to_many"
        )
        matches["map_agreement_external"] = abs(
            matches.z_map - matches.z_spec
        ) < 0.01 * (1 + matches.z_spec)
        matches.to_csv(output / "external_matches.csv", index=False)
        chosen = matches[matches.evaluable.eq(True)]
        chosen.groupby(["expert_selected", "detected"]).agg(
            n_matched=("object_id", "count"), n_agree=("map_agreement_external", "sum")
        ).to_csv(output / "external_summary.csv")
    if args.competitors:
        rows = []
        for row in primary.itertuples():
            record = read_json(
                Path(args.competitors) / "cwt" / row.object_id / "summary.json"
            )
            z = record.get("restricted_z_map")
            rows.append(
                dict(
                    object_id=row.object_id,
                    expert_selected=row.expert_selected,
                    flag=row.flag,
                    n_candidates=record["n_candidates"],
                    any_width_candidates=record["n_any_width_candidates"],
                    restricted_z_map=z,
                    restricted_map_agreement=bool(
                        z is not None
                        and abs(z - row.z_reference) < 0.01 * (1 + row.z_reference)
                    ),
                )
            )
        pd.DataFrame(rows).to_csv(output / "cwt_candidate_sensitivity.csv", index=False)
    if args.benchmarks:
        records = []
        for path in Path(args.benchmarks).rglob("summary.csv"):
            record = pd.read_csv(path)
            resources = path.parent / "resources.json"
            if resources.exists():
                record["peak_memory_bytes"] = read_json(resources)["peak_memory_bytes"]
            record["result_path"] = str(path.relative_to(args.benchmarks))
            records.append(record)
        if records:
            pd.concat(records).to_csv(
                output / "integration_comparison.csv", index=False
            )
    if args.variance:
        records = []
        for path in Path(args.variance).rglob("summary.json"):
            metadata = read_json(path)
            if "calculation" not in metadata:
                continue
            hpd_path = path.parent / "hpd_summary.csv"
            table = (
                pd.read_csv(hpd_path)
                if hpd_path.exists()
                else pd.DataFrame([{"mass": None, "width": None, "components": None}])
            )
            for key in (
                "object_id",
                "log_evidence",
                "log_evidence_error",
                "runtime_seconds",
                "n_likelihood_calls",
                "variance_nodes",
                "seed",
            ):
                table[key] = metadata.get(key)
            table["calculation"] = str(path.parent.parent.relative_to(args.variance))
            records.append(table)
        # The primary fit supplies the plug-in posterior, without a variance refit.
        for row in primary.itertuples():
            saved = read_json(Path(args.primary) / row.object_id / "summary.json")
            for mass, info in saved["hpd"].items():
                records.append(
                    pd.DataFrame(
                        [
                            dict(
                                object_id=row.object_id,
                                calculation="plug-in",
                                mass=float(mass),
                                width=info["width"],
                                components=info["components"],
                                log_evidence=saved["log_evidences"]["MZ"],
                                runtime_seconds=None,
                                n_likelihood_calls=None,
                            )
                        ]
                    )
                )
        if records:
            pd.concat(records).to_csv(output / "variance_integration.csv", index=False)
    if args.timings:
        table = pd.read_csv(args.timings, dtype={"object_id": str})
        table.groupby(["method", "detected"], dropna=False).fit_seconds.agg(
            ["count", "median", lambda x: x.quantile(0.25), lambda x: x.quantile(0.75)]
        ).to_csv(output / "runtime_summary.csv")
    if args.reweighted:
        priors = []
        redshift = []
        for row in primary.itertuples():
            folder = Path(args.reweighted) / row.object_id
            record = pd.read_csv(folder / "model_priors.csv")
            record["object_id"] = row.object_id
            record["expert_selected"] = row.expert_selected
            priors.append(record)
            for name in ("uniform", "concentrated", "high_redshift"):
                p = pd.read_csv(folder / (name + "_posterior.csv"))
                prob = read_json(folder / (name + ".json"))["model_probabilities"]["MZ"]
                h = meldz.hpd_grid_multimodal(
                    p.zeta.to_numpy(),
                    p.post_weight.to_numpy(),
                    cred_mass=0.9973002039367398,
                    cell_width=0.001,
                )
                z = float(p.loc[p.post_weight.idxmax(), "zeta"])
                redshift.append(
                    dict(
                        object_id=row.object_id,
                        setting=name,
                        expert_selected=row.expert_selected,
                        z_map=z,
                        primary_map=row.z_map,
                        detected=prob > 0.9973,
                        primary_detected=row.detected,
                        hpd_width=float((h.upper - h.lower).sum()),
                        primary_width=row.hpd_width,
                        map_agreement=bool(
                            abs(z - row.z_reference) < 0.01 * (1 + row.z_reference)
                        ),
                        hpd_agreement=compatible(h, row.z_reference),
                        exact_containment=contains(h, row.z_reference),
                    )
                )
        if priors:
            pd.concat(priors).to_csv(
                output / "model_prior_sensitivity.csv", index=False
            )
            pd.DataFrame(redshift).to_csv(
                output / "redshift_prior_sensitivity.csv", index=False
            )
        rows = []
        for cutoff in [0.5, 0.9, 0.95, 0.99, 0.9973]:
            for expert, g in primary.groupby("expert_selected"):
                selected = g[g.pMZ > cutoff]
                rows.append(
                    dict(
                        cutoff=cutoff,
                        expert_selected=bool(expert),
                        n_detected=len(selected),
                        n_agree=int(selected.map_agreement.sum()),
                        median_width=float(selected.hpd_width.median()),
                        n_disconnected=int((selected.hpd_components > 1).sum()),
                    )
                )
        pd.DataFrame(rows).to_csv(output / "cutoff_sensitivity.csv", index=False)
    for path in output.glob("*.csv"):
        table = pd.read_csv(path)
        (output / (path.stem + ".tex")).write_text(
            table.to_latex(index=False, float_format="%.4g", na_rep="---")
        )
