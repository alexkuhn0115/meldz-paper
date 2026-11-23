"""Auditable spherical-coordinate matching utilities."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def _unit_vectors(ra_degrees, dec_degrees) -> np.ndarray:
    ra = np.deg2rad(np.asarray(ra_degrees, dtype=float))
    dec = np.deg2rad(np.asarray(dec_degrees, dtype=float))
    cos_dec = np.cos(dec)
    return np.column_stack((cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)))


def _arcsec_from_chord(chord_distance):
    chord = np.clip(np.asarray(chord_distance, dtype=float), 0.0, 2.0)
    return np.rad2deg(2.0 * np.arcsin(chord / 2.0)) * 3600.0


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

    left_vectors = _unit_vectors(left["ra"], left["dec"])
    right_vectors = _unit_vectors(right["ra"], right["dec"])
    tree = cKDTree(right_vectors)

    angular_radius = np.deg2rad(radius_arcsec / 3600.0)
    chord_radius = 2.0 * np.sin(angular_radius / 2.0)
    candidates = tree.query_ball_point(left_vectors, r=chord_radius)
    candidate_counts = np.fromiter(
        (len(indices) for indices in candidates), dtype=int, count=len(left)
    )

    k = min(2, len(right))
    distances, indices = tree.query(left_vectors, k=k)
    if k == 1:
        distances = np.asarray(distances)[:, None]
        indices = np.asarray(indices)[:, None]

    nearest_separations = _arcsec_from_chord(distances[:, 0])
    within_radius = nearest_separations <= radius_arcsec
    nearest_indices = indices[:, 0]

    matched_ids = pd.Series(pd.NA, index=left.index, dtype="object")
    matched_ids.loc[within_radius] = right.iloc[nearest_indices[within_radius]][
        right_id_column
    ].to_numpy()

    second_separations = np.full(len(left), np.nan)
    if k == 2:
        second_separations = _arcsec_from_chord(distances[:, 1])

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
