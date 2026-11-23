"""Run the declared alternatives sequentially; use arrays for large deployments."""

import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("prepared", "primary", "output"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--all", action="store_true")
    p.add_argument("--objects", nargs="+")
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()
    if not args.all and not args.objects:
        p.error("Choose --all or --objects")
    root = Path(__file__).resolve().parents[1]
    for variant in json.loads((root / "config/sensitivity.json").read_text()):
        command = [
            sys.executable,
            "-m",
            "paper",
            "sensitivity",
            "--prepared",
            args.prepared,
            "--primary",
            args.primary,
            "--output",
            args.output,
            "--variant",
            variant,
            "--workers",
            str(args.workers),
        ]
        command += ["--all"] if args.all else ["--objects", *args.objects]
        subprocess.run(command, cwd=root, check=True)


if __name__ == "__main__":
    main()
