"""Generate paired simulations, then fit the declared methods to the same cases."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=["generate", "fit"], required=True)
    parser.add_argument(
        "--method", choices=["meldz", "template", "cwt"], default="meldz"
    )
    parser.add_argument(
        "--objects", nargs="+", help="Source-galaxy IDs for an optional preview"
    )
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    import pandas as pd
    from helpers.common import ROOT, configuration, read_spectrum, select_ids

    config = configuration()
    sources = pd.read_csv(ROOT / "data/simulation_sources.csv", dtype=str).object_id
    selected = select_ids(sources, args.objects)
    if args.part == "generate":
        from helpers.simulations import generate

        # Ten line-containing and ten background-only cases per source.
        # The generating means come from template fits at the reference redshift,
        # not from MELDz priors. Fixed seeds pair the noise across departures.
        # Mild/strong artifacts, combined artifacts and t3 errors are included.
        generate(settings.PREPARED, settings.SIMULATED, config, selected)
        return

    cases = pd.read_csv(
        settings.SIMULATED / "cases.csv", dtype={"case_id": str, "source_id": str}
    )
    cases = cases[cases.source_id.isin(selected)]
    if args.method == "template":
        cases = cases[cases.truth == "MZ"]  # Controls have no template detection rule.
    for case in cases.itertuples():
        data = read_spectrum(settings.SIMULATED, case.case_id)
        folder = settings.SIMULATION_FITS / args.method / case.case_id
        if args.method == "meldz":
            from helpers.primary import fit_one

            fit_one(data, folder, config, workers=args.workers)
        else:
            from helpers.competitors.fit import fit_competitor

            fit_competitor(
                data, folder, args.method, 1 if args.method == "cwt" else args.workers
            )
        print(args.method, case.case_id, "complete", flush=True)


if __name__ == "__main__":
    main()
