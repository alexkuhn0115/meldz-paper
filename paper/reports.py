"""Derive manuscript numbers from complete, clean-format results."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import norm
from .common import cohort, compatible, complete, contains, read_json, write_json


def primary_table(primary, allow_partial=False):
    primary = Path(primary)
    rows = []
    missing = []
    for ref in cohort().itertuples():
        folder = primary / ref.object_id
        if not complete(folder):
            missing.append(ref.object_id)
            continue
        result = read_json(folder / "summary.json")
        hpd_info = max(result["hpd"].items(), key=lambda item: float(item[0]))[1]
        hpd = pd.read_csv(folder / hpd_info["file"])
        row = dict(
            object_id=ref.object_id,
            expert_selected=bool(ref.expert_selected),
            flag=ref.emline_flag,
            z_reference=ref.z_best,
            z_map=result["z_map"],
            detected=result["detected"],
            selected_model=result["selected_model"],
            sigma2=result["sigma2"],
            hpd_width=hpd_info["width"],
            hpd_components=hpd_info["components"],
            fit_seconds=result["fit_seconds"],
            hpd_intervals=json.dumps(hpd[["lower", "upper"]].values.tolist()),
            map_agreement=bool(
                abs(result["z_map"] - ref.z_best) < 0.01 * (1 + ref.z_best)
            ),
            hpd_agreement=compatible(hpd, ref.z_best),
            exact_containment=contains(hpd, ref.z_best),
            **{
                "p" + key: value for key, value in result["model_probabilities"].items()
            },
        )
        rows.append(row)
    if missing and not allow_partial:
        raise ValueError(f"Missing {len(missing)} primary fits; first: {missing[:5]}")
    return pd.DataFrame(rows), missing


def wilson(k, n):
    if not n:
        return (np.nan, np.nan)
    z = norm.ppf(0.975)
    p = k / n
    den = 1 + z * z / n
    center = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, center - half), min(1.0, center + half)


def simulation_tables(cases_file, fits, output):
    design = read_json(Path(cases_file).parent / "design.json")
    if not design["full_study"]:
        raise ValueError(
            "Simulation reporting requires the full declared source design, not a preview"
        )
    cases = pd.read_csv(cases_file, dtype={"case_id": str, "source_id": str})
    if (
        len(cases) != 60 * 274
        or cases.case_id.duplicated().any()
        or cases.source_id.nunique() != 274
    ):
        raise ValueError("Incomplete or duplicated simulation design")
    rows = []
    missing = []
    for case in cases.itertuples():
        methods = (
            ["meldz", "cwt", "template"] if case.truth == "MZ" else ["meldz", "cwt"]
        )
        for method in methods:
            marker = Path(fits) / method / case.case_id / "summary.json"
            if not marker.exists():
                missing.append(str(marker))
                continue
            record = read_json(marker)
            z = record["z_map"]
            selected = record["detected"] if method != "template" else True
            correct = bool(
                selected
                and z is not None
                and abs(z - case.true_redshift) < 0.01 * (1 + case.true_redshift)
            )
            row = dict(
                case_id=case.case_id,
                scenario=case.scenario,
                truth=case.truth,
                method=method,
                detected=selected,
                correct=correct,
                true_redshift=case.true_redshift,
                z_map=z,
            )
            if method == "meldz":
                folder = marker.parent
                for mass, info in record["hpd"].items():
                    h = pd.read_csv(folder / info["file"])
                    row["containment_" + mass] = contains(h, case.true_redshift)
                    row["width_" + mass] = info["width"]
            rows.append(row)
    if missing:
        raise ValueError(
            f"Missing {len(missing)} simulation results; first: {missing[0]}"
        )
    values = pd.DataFrame(rows)
    values.to_csv(output / "simulation_cases.csv", index=False)
    summary = []
    coverage = []
    for (scenario, truth, method), g in values.groupby(["scenario", "truth", "method"]):
        selected = g[g.detected]
        k = int(g.correct.sum()) if truth == "MZ" else int(g.detected.sum())
        n = len(selected) if truth == "MZ" else len(g)
        lo, hi = wilson(k, n)
        summary.append(
            dict(
                scenario=scenario,
                truth=truth,
                method=method,
                n_simulated=len(g),
                n_detected=None if method == "template" else len(selected),
                n_correct=k if truth == "MZ" else None,
                rate=100 * k / n if n else None,
                lower=100 * lo,
                upper=100 * hi,
                mcse=100 * np.sqrt(k / n * (1 - k / n) / n) if n else None,
            )
        )
        if truth == "MZ" and method == "meldz":
            for column in [c for c in g if c.startswith("containment_")]:
                mass = column.removeprefix("containment_")
                coverage.append(
                    dict(
                        scenario=scenario,
                        mass=float(mass),
                        n_detected=len(selected),
                        containment=float(selected[column].mean()),
                        median_width=float(selected["width_" + mass].median()),
                    )
                )
    pd.DataFrame(summary).to_csv(output / "simulation_performance.csv", index=False)
    pd.DataFrame(coverage).to_csv(output / "simulation_hpd.csv", index=False)


def sensitivity_tables(primary, alternative_root, output):
    rows = []
    pairs = []
    for variant in sorted(Path(alternative_root).iterdir()):
        if not variant.is_dir():
            continue
        alternative, missing = primary_table(variant)
        joined = primary.merge(
            alternative,
            on="object_id",
            suffixes=("_primary", "_alternative"),
            validate="one_to_one",
        )
        joined["variant"] = variant.name
        pairs.append(joined)
        for expert, g in joined.groupby("expert_selected_primary"):
            selected = g[g.detected_alternative]
            joint = g[g.detected_primary & g.detected_alternative]
            rows.append(
                dict(
                    variant=variant.name,
                    expert_selected=bool(expert),
                    n_detected=len(selected),
                    lost=int((g.detected_primary & ~g.detected_alternative).sum()),
                    gained=int((~g.detected_primary & g.detected_alternative).sum()),
                    joint=len(joint),
                    map_changes=int(
                        (
                            abs(joint.z_map_primary - joint.z_map_alternative)
                            >= 0.01 * (1 + joint.z_map_primary)
                        ).sum()
                    ),
                    map_agreement=int(selected.map_agreement_alternative.sum()),
                    exact_containment=int(selected.exact_containment_alternative.sum()),
                    hpd_agreement=int(selected.hpd_agreement_alternative.sum()),
                    median_paired_width_ratio=float(
                        (joint.hpd_width_alternative / joint.hpd_width_primary).median()
                    ),
                )
            )
    pd.DataFrame(rows).to_csv(output / "sensitivity_summary.csv", index=False)
    if pairs:
        pd.concat(pairs).to_csv(output / "sensitivity_pairs.csv", index=False)


def report(args):
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    frame, missing = primary_table(args.primary, args.allow_partial)
    frame.to_csv(output / "catalog.csv", index=False)
    frame[frame.detected].to_csv(output / "reported_catalog.csv", index=False)
    frame[frame.detected & frame.expert_selected & ~frame.map_agreement].to_csv(
        output / "disagreements.csv", index=False
    )
    detection = []
    for expert, g in frame.groupby("expert_selected"):
        for flag, q in [("all", g), ("1", g[g.flag == 1]), ("2", g[g.flag == 2])]:
            selected = q[q.detected]
            detection.append(
                dict(
                    expert_selected=bool(expert),
                    flag=flag,
                    n_spectra=len(q),
                    n_detected=len(selected),
                    map_agreement=int(selected.map_agreement.sum()),
                    hpd_agreement=int(selected.hpd_agreement.sum()),
                    exact_containment=int(selected.exact_containment.sum()),
                    median_hpd_width=(
                        float(selected.hpd_width.median()) if len(selected) else None
                    ),
                    disconnected=int((selected.hpd_components > 1).sum()),
                )
            )
    pd.DataFrame(detection).to_csv(output / "detection_summary.csv", index=False)
    frame.groupby(["expert_selected", "selected_model"]).size().rename("n").to_csv(
        output / "model_preferences.csv"
    )
    if args.competitors:
        rows = []
        for method in ["cwt", "cwt_snr7", "cwt_snr10", "template"]:
            records = []
            for object_id in frame.object_id:
                marker = Path(args.competitors) / method / object_id / "summary.json"
                if not marker.exists():
                    raise ValueError(f"Missing competitor result {marker}")
                record = read_json(marker)
                records.append(record)
            g = frame.merge(
                pd.DataFrame(records), on="object_id", suffixes=("_ours", "_competitor")
            )
            for expert, q in g.groupby("expert_selected"):
                selected = q if method == "template" else q[q.detected_competitor]
                agreeing = (
                    abs(selected.z_map_competitor - selected.z_reference)
                    < 0.01 * (1 + selected.z_reference)
                ).sum()
                rows.append(
                    dict(
                        method=method,
                        expert_selected=bool(expert),
                        n_detected=None if method == "template" else len(selected),
                        n_compared=len(selected),
                        n_agree=int(agreeing),
                    )
                )
        pd.DataFrame(rows).to_csv(output / "competitor_comparison.csv", index=False)
    if args.sensitivity:
        sensitivity_tables(frame, args.sensitivity, output)
    if args.simulation_fits:
        simulation_tables(args.simulation_cases, args.simulation_fits, output)
    if args.ppc:
        rows = []
        for object_id in frame.object_id:
            marker = Path(args.ppc) / object_id / "summary.json"
            if not marker.exists():
                raise ValueError(f"Missing predictive check {marker}")
            rows.append(read_json(marker))
        pd.DataFrame(rows).to_csv(output / "predictive_diagnostics.csv", index=False)
    for path in output.glob("*.csv"):
        table = pd.read_csv(path)
        (output / (path.stem + ".tex")).write_text(
            table.to_latex(index=False, float_format="%.4g", na_rep="---")
        )
    from .supplement_reports import additional_reports

    additional_reports(args, frame, output)
    if args.prepared:
        from .figures import primary_figures, catalog_pdf

        catalog_pdf(frame, output / "redshift-catalog.pdf")
        primary_figures(
            frame, args.primary, args.prepared, output, args.ppc, args.competitors
        )
        from .supplement_figures import additional_figures

        additional_figures(args, frame, output)
    write_json(
        output / "report.json",
        {
            "n_spectra": len(frame),
            "missing": missing,
            "partial": bool(missing),
            "files": sorted(p.name for p in output.iterdir() if p.is_file()),
        },
    )
