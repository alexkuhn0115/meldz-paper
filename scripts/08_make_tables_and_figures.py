"""Read saved results and rebuild tables, figures, the redshift catalog and atlas."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--partial",
        action="store_true",
        help="Explicitly allow a small primary preview",
    )
    args = parser.parse_args()
    from types import SimpleNamespace
    import pandas as pd
    from helpers.reports import report, primary_table
    from helpers.figures import atlas

    def available(path):
        if path.exists():
            return path
        print("Not included (results not present):", path)
        return None

    # Primary/cohort studies require their stated inputs. Optional computing
    # studies may be partial; record their expected method/object/seed coverage.
    from helpers.study_coverage import computational_coverage

    coverage = computational_coverage(
        settings.BENCHMARKS, settings.VARIANCE, settings.TIMING
    )
    settings.REPORT.mkdir(parents=True, exist_ok=True)
    coverage.to_csv(settings.REPORT / "computational_coverage.csv", index=False)
    if len(coverage) and not coverage.complete.all():
        print("Partial computational results: see computational_coverage.csv")
    timing_files = [
        settings.TIMING / (method + "_timings.csv")
        for method in ["meldz", "template", "cwt"]
    ]
    timings = None
    if all(path.exists() for path in timing_files):
        timings = settings.TIMING / "all_timings.csv"
        pd.concat(
            [pd.read_csv(path, dtype={"object_id": str}) for path in timing_files]
        ).to_csv(timings, index=False)
    inputs = SimpleNamespace(
        primary=settings.PRIMARY,
        prepared=settings.PREPARED,
        output=settings.REPORT,
        allow_partial=args.partial,
        competitors=available(settings.COMPETITORS),
        external=available(settings.RESULTS / "external.csv"),
        sensitivity=available(settings.SENSITIVITY),
        reweighted=available(settings.REWEIGHTED),
        simulation_fits=available(settings.SIMULATION_FITS),
        simulation_cases=settings.SIMULATED / "cases.csv",
        ppc=available(settings.PPC),
        benchmarks=available(settings.BENCHMARKS),
        variance=available(settings.VARIANCE),
        timings=timings,
    )
    report(inputs)
    if inputs.ppc:
        frame, _ = primary_table(settings.PRIMARY, allow_partial=args.partial)
        atlas(
            settings.PREPARED,
            settings.PRIMARY,
            settings.PPC,
            settings.REPORT / "spectrum-atlas.pdf",
            frame.object_id.tolist() if args.partial else None,
        )
    print("Tables, figures and catalogs:", settings.REPORT)


if __name__ == "__main__":
    main()
