"""Label incomplete optional computational results without hiding useful runs."""

from pathlib import Path
import runpy
import pandas as pd
from .common import ROOT, read_json


def computational_coverage(benchmarks, variance, timing):
    choices = runpy.run_path(str(ROOT / "scripts/07_computational_comparisons.py"))
    examples, seeds = choices["EXAMPLES"], choices["SEEDS"]
    rows = []

    def record(study, setting, expected, completed):
        rows.append(
            dict(
                study=study,
                setting=setting,
                expected=expected,
                completed=completed,
                complete=(completed == expected),
            )
        )

    if benchmarks.exists():
        methods = dict(choices["INTEGRATION"], pigeons={"method": "pigeons"})
        for name, spec in methods.items():
            run_seeds = [101] if spec["method"] in ["grid", "gauss"] else seeds
            completed = 0
            for oid in examples:
                for seed in run_seeds:
                    path = benchmarks / name / f"seed-{seed}" / oid / "summary.csv"
                    if path.exists():
                        table = pd.read_csv(path)
                        completed += int(
                            len(table) == 1
                            and table.status.eq("complete").all()
                            and (path.parent / "native.npz").exists()
                        )
            record("integration", name, len(examples) * len(run_seeds), completed)
    if variance.exists():
        for name, method, _, _ in choices["VARIANCE_SETTINGS"]:
            completed = 0
            for oid in examples:
                folder = variance / name / oid
                marker = folder / "summary.json"
                if marker.exists():
                    summary = read_json(marker)
                    payloads = (
                        ["posterior_3d.npz"]
                        if method == "dynesty"
                        else [
                            "posterior.csv",
                            "variance_posterior.npz",
                            "hpd_summary.csv",
                        ]
                    )
                    completed += int(
                        summary.get("calculation") == method
                        and all((folder / p).exists() for p in payloads)
                    )
            record("variance", name, len(examples), completed)
    if timing.exists():
        panel = set(pd.read_csv(ROOT / "data/timing_panel.csv", dtype=str).object_id)
        for method in ["meldz", "template", "cwt"]:
            path = timing / (method + "_timings.csv")
            completed = 0
            if path.exists():
                table = pd.read_csv(path, dtype={"object_id": str})
                valid = table.object_id.isin(panel) & ~table.object_id.duplicated(
                    keep=False
                )
                completed = int(valid.sum())
                if not valid.all():
                    completed = -1  # Unexpected/duplicated IDs are not a full panel.
            record("timing", method, len(panel), completed)
    return pd.DataFrame(
        rows, columns=["study", "setting", "expected", "completed", "complete"]
    )
