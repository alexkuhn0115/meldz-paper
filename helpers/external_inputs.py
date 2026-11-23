"""Normalize the COSMOS unique-source release and PASSAGE target positions."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table


def prepare_external(data_dir, catalog, survey_list, output):
    from types import SimpleNamespace

    args = SimpleNamespace(
        data_dir=Path(data_dir),
        catalog=Path(catalog),
        survey_list=Path(survey_list),
        output=Path(output),
    )
    root = Path(__file__).resolve().parents[1]
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(root / "data/cohort.csv", dtype={"object_id": str})
    rows = []
    for row in manifest.itertuples():
        header = fits.getheader(args.data_dir / row.spectrum_filename)
        rows.append(dict(object_id=row.object_id, ra=header["RA"], dec=header["DEC"]))
    pd.DataFrame(rows).to_csv(args.output / "positions.csv", index=False)
    source = Table.read(args.catalog).to_pandas()
    survey_names = [
        "survey",
        "source",
        "reference",
        "status",
        "contact",
        "n",
        "z_siglow",
        "z_median",
        "z_sigupp",
        "z_min",
        "z_max",
    ]
    surveys = pd.read_csv(args.survey_list, sep=r"\s+", comment="#", names=survey_names)
    source = source.merge(surveys, on="survey", how="left", validate="many_to_one")
    result = pd.DataFrame(
        {
            "catalog_id": source.Id_specz.astype(str),
            "ra": source.ra_corrected,
            "dec": source.dec_corrected,
            "z_spec": source.specz,
            "quality_flag": source.flag,
            "source": source.source.fillna("").astype(str)
            + " "
            + source.reference.fillna("").astype(str),
        }
    )
    result["reliable"] = pd.to_numeric(result.quality_flag, errors="coerce").isin(
        [3, 4]
    )
    result["independent"] = ~result.source.str.contains(
        "PASSAGE|NIRISS", case=False, regex=True
    )
    result.to_csv(args.output / "cosmos.csv", index=False)
