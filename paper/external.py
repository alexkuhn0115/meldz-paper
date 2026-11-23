"""Independent spectroscopic matches with published quality and ambiguity screens."""

from pathlib import Path
import numpy as np
import pandas as pd
from .matching import crossmatch_coordinates


def match(targets_file, catalog_file, output):
    targets = pd.read_csv(targets_file, dtype={"object_id": str})
    catalog = pd.read_csv(catalog_file, dtype={"catalog_id": str})
    if targets.object_id.duplicated().any() or catalog.catalog_id.duplicated().any():
        raise ValueError("Target and catalog identifiers must be unique")
    for column in ["reliable", "independent"]:
        values = catalog[column].astype(str).str.lower()
        if not values.isin(["true", "false"]).all():
            raise ValueError(f"{column} must contain explicit Boolean values")
        catalog[column] = values.eq("true")
    result = crossmatch_coordinates(
        targets, catalog, right_id_column="catalog_id", radius_arcsec=0.3
    )
    result = result.rename(
        columns={
            "matched_id": "catalog_id",
            "match_separation_arcsec": "separation_arcsec",
        }
    )
    result = result.merge(
        catalog.drop(columns=["ra", "dec"]),
        on="catalog_id",
        how="left",
        validate="many_to_one",
    )
    independent = result.independent.eq(True) & ~result.source.fillna("").str.contains(
        "PASSAGE|NIRISS", case=False, regex=True
    )
    valid = np.isfinite(result.z_spec) & result.z_spec.gt(0) & result.z_spec.le(4)
    result["evaluable"] = (
        result.clean_unique_match & result.reliable.eq(True) & independent & valid
    )
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
