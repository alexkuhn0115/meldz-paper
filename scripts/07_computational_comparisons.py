"""Compare integration methods, variance integration and matched fitting runtimes."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse

EXAMPLES = ["02896", "01675", "02263"]
SEEDS = [101, 202, 303]
# Every method uses the same finalized, analytically marginalized MZ likelihood.
INTEGRATION = {
    "primary_grid": {"method": "grid", "options": {"dz": 0.001, "n_delta": 5}},
    "coarse_grid": {"method": "grid", "options": {"dz": 0.002, "n_delta": 5}},
    "gauss_coarse": {
        "method": "gauss",
        "options": {"n_panels": 500, "n_z": 4, "n_delta": 8},
    },
    "gauss_fine": {
        "method": "gauss",
        "options": {"n_panels": 1000, "n_z": 4, "n_delta": 16},
    },
    "dynesty_static": {"method": "dynesty", "options": {}},
    "dynesty_dynamic": {
        "method": "dynesty_dynamic",
        "options": {
            "wt_kwargs": {"pfrac": 0.0},
            "stop_kwargs": {"pfrac": 0.0, "evid_thresh": 0.05},
        },
    },
    "particles_100": {"method": "particles", "options": {"N": 100, "len_chain": 10}},
    "particles_1000": {"method": "particles", "options": {"N": 1000, "len_chain": 10}},
    "particles_long": {"method": "particles", "options": {"N": 1000, "len_chain": 100}},
}
VARIANCE_SETTINGS = [
    ("grid48", "grid", 48, 101),
    ("grid96", "grid", 96, 101),
    ("fine_gauss", "fine_gauss", 48, 101),
    *[(f"dynesty-{seed}", "dynesty", 48, seed) for seed in SEEDS],
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--part",
        choices=["integration", "variance", "pigeons", "timing"],
        required=True,
    )
    parser.add_argument("--objects", nargs="+")
    parser.add_argument("--methods", nargs="+", choices=list(INTEGRATION))
    parser.add_argument(
        "--method",
        choices=["meldz", "template", "cwt"],
        default="meldz",
        help="Method for the timing panel",
    )
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    from helpers.common import configuration, read_spectrum, ROOT, select_ids

    config = configuration()
    if args.part == "timing":
        import pandas as pd
        from helpers.timing import time_panel

        panel = pd.read_csv(ROOT / "data/timing_panel.csv", dtype=str).object_id
        ids = select_ids(panel, args.objects)
        # One fresh process per spectrum; eight workers for MELDz/template, one
        # for CWT. Reject resumed fits and split CWT times by detection afterward.
        time_panel(
            ids,
            args.method,
            settings.PREPARED,
            settings.TIMING,
            config,
            1 if args.method == "cwt" else args.workers,
        )
        return

    for oid in args.objects or EXAMPLES:
        data = read_spectrum(settings.PREPARED, oid)
        if args.part == "integration":
            from helpers.benchmark import integration_fresh_process

            for name in args.methods or INTEGRATION:
                spec = INTEGRATION[name]
                for seed in ([101] if spec["method"] in ["grid", "gauss"] else SEEDS):
                    integration_fresh_process(
                        data,
                        settings.PRIMARY / oid,
                        settings.BENCHMARKS / name / f"seed-{seed}" / oid,
                        spec["method"],
                        config,
                        seed,
                        spec["options"],
                    )
        elif args.part == "variance":
            from helpers.variance import variance_integration

            # Proper log-uniform variance prior; these are conditional MZ checks,
            # not a complete four-model detection analysis with a variance prior.
            for name, method, nodes, seed in VARIANCE_SETTINGS:
                variance_integration(
                    data,
                    settings.PRIMARY / oid,
                    settings.VARIANCE / name / oid,
                    config,
                    nodes,
                    args.workers,
                    method,
                    seed,
                )
        else:
            import os, subprocess

            env = dict(
                os.environ,
                JULIA_PYTHONCALL_EXE=sys.executable,
                JULIA_CONDAPKG_BACKEND="Null",
            )
            env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
            project = ROOT / "helpers/integration/julia"
            for seed in SEEDS:
                output = settings.BENCHMARKS / "pigeons" / f"seed-{seed}" / oid
                subprocess.run(
                    [
                        "julia",
                        f"--project={project}",
                        str(ROOT / "helpers/integration/pigeons.jl"),
                        str(settings.PREPARED / (oid + ".csv")),
                        str(settings.PRIMARY / oid),
                        str(output),
                        str(seed),
                        "10",
                    ],
                    env=env,
                    check=True,
                )
        print(args.part, oid, "complete", flush=True)


if __name__ == "__main__":
    main()
