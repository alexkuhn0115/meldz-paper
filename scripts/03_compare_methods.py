"""Fit competitors on the same spectra, or prepare independent redshift matches."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--method", choices=["template", "cwt", "external"], required=True
    )
    parser.add_argument("--objects", nargs="+")
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    from helpers.common import cohort, select_ids, read_spectrum

    if args.method == "external":
        from helpers.external_inputs import prepare_external
        from helpers.external import match

        # Read coordinates and catalog provenance; do not redistribute either input.
        folder = settings.RESULTS / "external-inputs"
        prepare_external(
            settings.RAW_SPECTRA,
            settings.COSMOS_CATALOG,
            settings.COSMOS_SURVEYS,
            folder,
        )
        match(
            folder / "positions.csv",
            folder / "cosmos.csv",
            settings.RESULTS / "external.csv",
        )
        return

    from helpers.competitors.fit import fit_competitor

    for oid in select_ids(cohort().object_id, args.objects):
        data = read_spectrum(settings.PREPARED, oid)
        if args.method == "template":
            # Every spectrum receives a fitted redshift; there is no detection rule.
            fit_competitor(
                data, settings.COMPETITORS / "template" / oid, "template", args.workers
            )
        else:
            # Run this part in environment-cwt.yml. The released fast fitter is serial.
            # Rerun CWT detection at each SNR threshold, rather than filtering old fits.
            for snr, name in [(5, "cwt"), (7, "cwt_snr7"), (10, "cwt_snr10")]:
                fit_competitor(data, settings.COMPETITORS / name / oid, "cwt", 1, snr)
        print(args.method, oid, "complete", flush=True)


if __name__ == "__main__":
    main()
