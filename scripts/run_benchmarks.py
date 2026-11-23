"""One current target for every method, object and declared random seed."""

import argparse
import json
import subprocess
import sys
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("prepared", "primary", "output"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--objects", nargs="+", default=["02896", "01675", "02263"])
    p.add_argument("--methods", nargs="+", default=None)
    args = p.parse_args()
    root = Path(__file__).resolve().parents[1]
    matrix = json.loads((root / "config/benchmarks.json").read_text())
    for oid in args.objects:
        for name, spec in matrix.items():
            if args.methods and name not in args.methods:
                continue
            method = spec["method"]
            for seed in ([101] if method in ["grid", "gauss"] else [101, 202, 303]):
                out = Path(args.output) / name / f"seed-{seed}"
                subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "paper",
                        "benchmark",
                        "--prepared",
                        args.prepared,
                        "--primary",
                        args.primary,
                        "--output",
                        str(out),
                        "--method",
                        method,
                        "--seed",
                        str(seed),
                        "--options",
                        json.dumps(spec["options"]),
                        "--objects",
                        oid,
                    ],
                    cwd=root,
                    check=True,
                )


if __name__ == "__main__":
    main()
