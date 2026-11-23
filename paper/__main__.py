"""Run the paper in documented order; no scheduler jobs are submitted implicitly."""

import argparse
import os
from pathlib import Path

# Set before importing NumPy/SciPy or creating worker processes.
for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"


def main(argv=None):
    import pandas as pd
    from .common import cohort, configuration, read_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in (
        "prepare",
        "fit",
        "competitor",
        "simulate",
        "sensitivity",
        "reweight",
        "ppc",
        "benchmark",
        "variance",
        "prior-profiles",
        "illustration",
    ):
        p = commands.add_parser(name)
        p.add_argument("--output", type=Path, required=True)
        p.add_argument("--objects", nargs="+")
        p.add_argument("--all", action="store_true")
        p.add_argument("--task-index", type=int)
        p.add_argument("--workers", type=int, default=8)
        if name == "prepare":
            p.add_argument("--data-dir", type=Path, required=True)
        else:
            p.add_argument("--prepared", type=Path, required=True)
        if name in ("sensitivity", "reweight", "ppc", "benchmark", "variance"):
            p.add_argument("--primary", type=Path, required=True)
        if name == "fit":
            p.add_argument("--cases", type=Path)
        if name == "competitor":
            p.add_argument("--method", choices=["cwt", "template"], required=True)
            p.add_argument("--snr", type=float, choices=[5.0, 7.0, 10.0], default=5.0)
            p.add_argument("--cases", type=Path)
        if name == "sensitivity":
            p.add_argument("--variant", required=True)
        if name == "ppc":
            p.add_argument(
                "--component",
                choices=["modal", "MB", "MF", "MD", "MZ"],
                default="modal",
            )
        if name == "benchmark":
            p.add_argument(
                "--method",
                choices=[
                    "grid",
                    "fine_grid",
                    "gauss",
                    "dynesty",
                    "dynesty_dynamic",
                    "particles",
                ],
                required=True,
            )
            p.add_argument("--seed", type=int, default=101)
            p.add_argument(
                "--options", default="{}", help="JSON sampler or grid options"
            )
        if name == "variance":
            p.add_argument("--nodes", type=int, default=48)
            p.add_argument(
                "--method", choices=["grid", "fine_gauss", "dynesty"], default="grid"
            )
            p.add_argument("--seed", type=int, default=101)
    p = commands.add_parser("report")
    p.add_argument("--primary", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--prepared", type=Path)
    p.add_argument("--competitors", type=Path)
    p.add_argument("--sensitivity", type=Path)
    p.add_argument("--simulation-fits", type=Path)
    p.add_argument("--simulation-cases", type=Path)
    p.add_argument("--ppc", type=Path)
    p.add_argument("--allow-partial", action="store_true")
    for option in ("external", "benchmarks", "variance", "timings", "reweighted"):
        p.add_argument("--" + option, type=Path)
    p = commands.add_parser("atlas")
    p.add_argument("--prepared", type=Path, required=True)
    p.add_argument("--primary", type=Path, required=True)
    p.add_argument("--ppc", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--objects", nargs="+")
    p = commands.add_parser("match")
    p.add_argument("--targets", type=Path, required=True)
    p.add_argument("--catalog", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    config = configuration(args.config)
    if args.command not in ("competitor", "match", "simulate"):
        from .common import verify_package

        verify_package()
    if args.command == "match":
        from .external import match

        return match(args.targets, args.catalog, args.output)
    if args.command == "atlas":
        from .figures import atlas

        return atlas(args.prepared, args.primary, args.ppc, args.output, args.objects)
    if args.command == "report":
        from .reports import report

        return report(args)
    if not (args.all or args.objects or args.task_index is not None):
        parser.error("Choose --objects, --task-index, or --all explicitly")
    manifest = cohort()
    if args.command == "simulate":
        from .common import ROOT

        if args.task_index is not None:
            parser.error("Generate simulations once; task-index is for fitting stages")
        manifest = pd.read_csv(
            ROOT / "data/simulation_sources.csv", dtype={"object_id": str}
        )
    if getattr(args, "cases", None):
        manifest = pd.read_csv(args.cases, dtype={"case_id": str})
        if args.command == "competitor" and args.method == "template":
            manifest = manifest[manifest.truth == "MZ"]
        manifest = manifest.rename(columns={"case_id": "object_id"})
    ids = manifest.object_id.tolist()
    if args.objects:
        missing = set(args.objects) - set(ids)
        if missing:
            parser.error(f"IDs outside the requested study: {sorted(missing)}")
        ids = [value for value in ids if value in args.objects]
    if args.task_index is not None:
        ids = [ids[args.task_index]]
    if args.command == "prepare":
        from .data import prepare

        return prepare(args.data_dir, args.output, ids)
    if args.command == "simulate":
        from .simulations import generate

        return generate(args.prepared, args.output, config, ids)
    if args.command == "prior-profiles":
        from .figures import prior_profiles

        data = pd.read_csv(args.prepared / (ids[0] + ".csv"), dtype={"object_id": str})
        return prior_profiles(data, args.output)
    if args.command == "illustration":
        from .illustration import run

        data = pd.read_csv(args.prepared / (ids[0] + ".csv"), dtype={"object_id": str})
        return run(data, args.output, config, args.workers)
    for object_id in ids:
        data = pd.read_csv(
            args.prepared / (object_id + ".csv"),
            dtype={"object_id": str},
            float_precision="round_trip",
        )
        dest = args.output / object_id
        if args.command == "fit":
            from .primary import fit_one

            fit_one(data, dest, config, workers=args.workers)
        elif args.command == "competitor":
            from .competitors.fit import fit_competitor

            fit_competitor(data, dest, args.method, args.workers, args.snr)
        elif args.command == "sensitivity":
            from .sensitivity import run_variant

            run_variant(
                data,
                args.primary / object_id,
                args.output / args.variant / object_id,
                args.variant,
                config,
                args.workers,
            )
        elif args.command == "reweight":
            from .sensitivity import reweight

            reweight(args.primary / object_id, dest)
        elif args.command == "ppc":
            from .predictive import run

            run(
                data,
                args.primary / object_id,
                dest,
                config,
                args.component,
                config["ppc"]["seed"] + int(object_id),
            )
        elif args.command == "benchmark":
            import json
            from .benchmark import integration

            integration(
                data,
                args.primary / object_id,
                dest,
                args.method,
                config,
                args.seed,
                json.loads(args.options),
            )
        elif args.command == "variance":
            from .benchmark import variance_integration

            variance_integration(
                data,
                args.primary / object_id,
                dest,
                config,
                args.nodes,
                args.workers,
                args.method,
                args.seed,
            )
        print(args.command, object_id, "complete", flush=True)


if __name__ == "__main__":
    main()
