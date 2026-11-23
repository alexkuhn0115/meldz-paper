"""One fresh Python process per object in the shared runtime panel."""

import multiprocessing
import pandas as pd
from .common import read_spectrum, read_json, ROOT


def time_one(object_id, method, prepared, output, config, workers):
    data = read_spectrum(prepared, object_id)
    if method == "meldz":
        from .primary import fit_one

        fit_one(data, output, config, workers=workers)
    else:
        from .competitors.fit import fit_competitor

        fit_competitor(data, output, method, workers=workers)


def time_panel(ids, method, prepared, output, config, workers):
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    for oid in ids:
        folder = output / method / oid
        if (folder / "summary.json").exists():
            raise ValueError("Timing needs fresh output; change TIMING in settings.py")
        process = multiprocessing.get_context("spawn").Process(
            target=time_one, args=(oid, method, prepared, folder, config, workers)
        )
        process.start()
        process.join()
        if process.exitcode != 0:
            raise RuntimeError(f"Timing failed for {method}, {oid}")
        record = read_json(folder / "summary.json")
        rows.append(
            dict(
                object_id=oid,
                method=method,
                workers=record["workers"],
                detected=record["detected"],
                fit_seconds=record["fit_seconds"],
            )
        )
        pd.DataFrame(rows).to_csv(output / (method + "_timings.csv"), index=False)
