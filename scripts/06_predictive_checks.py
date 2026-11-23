"""Compute predictive checks, prior-profile draws and the simulated illustration."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse

CONDITIONAL_EXAMPLES = ["00004", "00018", "01168", "02263", "02585"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--part",
        choices=["modal", "conditional", "priors", "illustration"],
        default="modal",
    )
    parser.add_argument("--objects", nargs="+")
    parser.add_argument("--workers", type=int, default=settings.WORKERS)
    args = parser.parse_args()
    from helpers.common import cohort, select_ids, read_spectrum, configuration

    config = configuration()
    if args.part in ["priors", "illustration"]:
        oid = (args.objects or ["02169" if args.part == "priors" else "02896"])[0]
        data = read_spectrum(settings.PREPARED, oid)
        if args.part == "priors":
            from helpers.figures import prior_profiles

            # 1,000 constrained-prior draws, with and without Balmer constraints.
            prior_profiles(data, settings.RESULTS / "prior-profiles")
        else:
            from helpers.illustration import run

            run(data, settings.RESULTS / "illustration", config, args.workers)
        return

    from helpers.predictive import run

    ids = select_ids(
        cohort().object_id,
        (
            args.objects
            if args.objects
            else (CONDITIONAL_EXAMPLES if args.part == "conditional" else None)
        ),
    )
    for oid in ids:
        data = read_spectrum(settings.PREPARED, oid)
        component = "MZ" if args.part == "conditional" else "modal"
        output = (
            settings.CONDITIONAL_PPC if args.part == "conditional" else settings.PPC
        )
        # Highest-probability model for field-wide checks, independently of cutoff.
        # The helper starts at 5,000 draws and retries at 20,000 if ESS is too low.
        run(
            data,
            settings.PRIMARY / oid,
            output / oid,
            config,
            component,
            config["ppc"]["seed"] + int(oid),
        )
        print(args.part, oid, "complete", flush=True)


if __name__ == "__main__":
    main()
