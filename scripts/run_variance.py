"""Run the conditional variance comparisons at the stated resolutions."""

import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("prepared", "primary", "output"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--objects", nargs="+", default=["02896", "01675", "02263"])
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    settings = [
        ("grid48", "grid", 48, 101),
        ("grid96", "grid", 96, 101),
        ("fine_gauss", "fine_gauss", 48, 101),
    ]
    settings += [(f"dynesty-{seed}", "dynesty", 48, seed) for seed in [101, 202, 303]]
    for oid in args.objects:
        for name, method, nodes, seed in settings:
            subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "paper",
                    "variance",
                    "--prepared",
                    args.prepared,
                    "--primary",
                    args.primary,
                    "--output",
                    str(Path(args.output) / name),
                    "--method",
                    method,
                    "--nodes",
                    str(nodes),
                    "--seed",
                    str(seed),
                    "--workers",
                    str(args.workers),
                    "--objects",
                    oid,
                ],
                cwd=root,
                check=True,
            )


if __name__ == "__main__":
    main()
