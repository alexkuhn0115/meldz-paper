"""Read the extracted Grizli spectra and retain the fixed study cohort."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import settings
import argparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--objects", nargs="+", help="Optional small subset; default is all 3,392"
    )
    args = parser.parse_args()
    from helpers.common import cohort, select_ids
    from helpers.data import prepare

    # Checksums, PASSAGE wavelength windows, contamination-subtracted flux and errors.
    ids = select_ids(cohort().object_id, args.objects)
    prepare(settings.RAW_SPECTRA, settings.PREPARED, ids)
    print(f"Prepared {len(ids)} spectra in {settings.PREPARED}")


if __name__ == "__main__":
    main()
