"""Fit the four models and save redshift posteriors and HPD sets."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--objects", nargs="+")
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    from helpers.common import cohort, select_ids, read_spectrum, configuration
    from helpers.primary import fit_one

    config = configuration()  # The primary choices are visible in settings.py.
    for oid in select_ids(cohort().object_id, args.objects):
        data = read_spectrum(settings.PREPARED, oid)
        # MELDz builds the regional background and constrained line priors,
        # estimates one shared variance, then compares MB, MF, MD and MZ.
        # fit_one saves the four evidences, probabilities, conditional z posterior,
        # free-feature grids and 90%, 95%, 99.73% HPD sets for later scripts.
        result = fit_one(data, settings.PRIMARY / oid, config, workers=args.workers)
        print(oid, "detected:", result["detected"], "MAP:", result["z_map"], flush=True)


if __name__ == "__main__":
    main()
