"""Time one method on the fixed shared panel using fresh worker processes."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--method", choices=["meldz", "template", "cwt"], required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(root / "data/timing_panel.csv", dtype=str)
    rows = []
    for oid in panel.object_id:
        destination = output / args.method
        command = [
            sys.executable,
            "-m",
            "paper",
            "fit" if args.method == "meldz" else "competitor",
            "--prepared",
            args.prepared,
            "--output",
            str(destination),
            "--objects",
            oid,
            "--workers",
            str(args.workers),
        ]
        if args.method != "meldz":
            command += ["--method", args.method]
        if (destination / oid / "summary.json").exists():
            raise ValueError("Timing requires fresh output; do not time resumed fits")
        subprocess.run(command, cwd=root, check=True)
        record = json.loads((destination / oid / "summary.json").read_text())
        rows.append(
            {
                "object_id": oid,
                "method": args.method,
                "workers": record["workers"],
                "detected": record["detected"],
                "fit_seconds": record["fit_seconds"],
            }
        )
        pd.DataFrame(rows).to_csv(output / (args.method + "_timings.csv"), index=False)


if __name__ == "__main__":
    main()
