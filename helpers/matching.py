"""Auditable spherical-coordinate matching utilities."""

from __future__ import annotations

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, search_around_sky


def is_high_quality_khostovan(flags: pd.Series) -> pd.Series:
    """Return the strict quality subset used in the PASSAGE comparison."""

    return pd.to_numeric(flags, errors="coerce").isin([3, 4])


def crossmatch_coordinates(
    left: pd.DataFrame,
    right: pd.DataFrame,
    *,
    right_id_column: str,
    radius_arcsec: float = 0.3,
) -> pd.DataFrame:
    """Nearest-neighbor match with explicit ambiguity and duplication flags."""

    required_left = {"ra", "dec"}
    required_right = {"ra", "dec", right_id_column}
    if not required_left.issubset(left.columns):
        raise ValueError(f"left table must contain {sorted(required_left)}")
    if not required_right.issubset(right.columns):
        raise ValueError(f"right table must contain {sorted(required_right)}")
    if radius_arcsec <= 0:
        raise ValueError("radius_arcsec must be positive")
    if right.empty:
        raise ValueError("right table must not be empty")

    observed = SkyCoord(left["ra"].to_numpy() * u.deg, left["dec"].to_numpy() * u.deg)
    catalog = SkyCoord(right["ra"].to_numpy() * u.deg, right["dec"].to_numpy() * u.deg)
    nearest_indices, separation, _ = observed.match_to_catalog_sky(catalog)
    source_indices, _, _, _ = search_around_sky(
        observed, catalog, radius_arcsec * u.arcsec
    )
    candidate_counts = np.bincount(source_indices, minlength=len(left))
    nearest_separations = separation.arcsec
    within_radius = nearest_separations <= radius_arcsec

    matched_ids = pd.Series(pd.NA, index=left.index, dtype="object")
    matched_ids.loc[within_radius] = right.iloc[nearest_indices[within_radius]][
        right_id_column
    ].to_numpy()

    second_separations = np.full(len(left), np.nan)
    if len(right) > 1:
        _, second_separation, _ = observed.match_to_catalog_sky(catalog, nthneighbor=2)
        second_separations = second_separation.arcsec

    duplicate_assignment = np.zeros(len(left), dtype=bool)
    accepted_indices = np.flatnonzero(within_radius)
    if len(accepted_indices):
        accepted_targets = nearest_indices[accepted_indices]
        duplicate_targets = (
            pd.Series(accepted_targets).duplicated(keep=False).to_numpy()
        )
        duplicate_assignment[accepted_indices] = duplicate_targets

    result = left.copy()
    result["matched_id"] = matched_ids.to_numpy()
    result["match_separation_arcsec"] = np.where(
        within_radius, nearest_separations, np.nan
    )
    result["second_neighbor_separation_arcsec"] = second_separations
    result["match_candidate_count"] = candidate_counts
    result["within_match_radius"] = within_radius
    result["ambiguous_within_radius"] = candidate_counts > 1
    result["duplicate_target_assignment"] = duplicate_assignment
    result["clean_unique_match"] = (
        within_radius & (candidate_counts == 1) & ~duplicate_assignment
    )
    return result
