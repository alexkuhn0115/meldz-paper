"""Candidate fitting and ranking for the matched PASSAGE comparison."""

from __future__ import annotations
import json
import numpy as np
import pandas as pd
from typing import Any, Callable
from .passage_surrogate import Spectrum, run_conditional_fit

CWT_WIDTHS = (2.0, 3.0, 4.0, 5.0, 6.0)

MINIMUM_STABLE_WIDTHS = 3

# Initial line FWHM for the least-squares fitter, in pixels.
# The optimizer still estimates the width within the released fitter bounds.
INITIAL_FIT_FWHM_PIX = 4.7

SOLUTION_TOLERANCE = 1e-4

FIT_COLUMNS = [
    "object_id",
    "hypothesis_id",
    "z_initial",
    "provenance",
    "initial_fwhm_pix",
    "outcome",
    "fit_status",
    "z_fitted",
    "reduced_chi_square",
    "upstream_reduced_chi_square",
    "chi_square",
    "n_fitted_cells",
    "n_free_parameters",
    "degrees_of_freedom",
    "fwhm_fitted",
    "n_iterations",
    "optimizer_seconds",
    "wall_seconds",
    "fit_parameters",
    "line_summaries",
    "error_type",
    "error_message",
    "upstream_stdout",
]


def attempt_fit(
    hypothesis: dict[str, Any],
    spectrum: Spectrum,
    fit_function: Callable[..., Any] = run_conditional_fit,
) -> dict[str, Any]:
    """Convert one optimizer result or exception into an auditable row."""
    base = {
        "object_id": str(hypothesis["object_id"]),
        "hypothesis_id": str(hypothesis["hypothesis_id"]),
        "z_initial": float(hypothesis["z_initial"]),
        "provenance": hypothesis["provenance"],
        "initial_fwhm_pix": float(
            hypothesis.get("initial_fwhm_pix", INITIAL_FIT_FWHM_PIX)
        ),
    }
    try:
        result = fit_function(
            spectrum,
            z_initial=base["z_initial"],
            initial_fwhm_pix=base["initial_fwhm_pix"],
        )
        converged = 1 <= int(result.fit_status) <= 4
        return {
            **base,
            "outcome": "success" if converged else "nonconverged",
            "fit_status": int(result.fit_status),
            "z_fitted": float(result.z_fitted),
            "reduced_chi_square": float(result.reduced_chi_square),
            "upstream_reduced_chi_square": float(
                result.upstream_reduced_chi_square
                if result.upstream_reduced_chi_square is not None
                else result.reduced_chi_square
            ),
            "chi_square": result.chi_square,
            "n_fitted_cells": result.n_fitted_cells,
            "n_free_parameters": result.n_free_parameters,
            "degrees_of_freedom": result.degrees_of_freedom,
            "fwhm_fitted": float(result.fwhm_fitted),
            "n_iterations": result.n_iterations,
            "optimizer_seconds": result.optimizer_seconds,
            "wall_seconds": float(result.wall_seconds),
            "fit_parameters": json.dumps(
                result.fit_parameters.tolist(), separators=(",", ":")
            ),
            "line_summaries": json.dumps(
                result.line_summaries, sort_keys=True, separators=(",", ":")
            ),
            "error_type": None,
            "error_message": None if converged else f"MPFIT status {result.fit_status}",
            "upstream_stdout": result.upstream_stdout.strip(),
        }
    except Exception as error:  # the experiment boundary intentionally records failures
        return {
            **base,
            "outcome": "failure",
            "fit_status": np.nan,
            "z_fitted": np.nan,
            "reduced_chi_square": np.nan,
            "upstream_reduced_chi_square": np.nan,
            "chi_square": np.nan,
            "n_fitted_cells": np.nan,
            "n_free_parameters": np.nan,
            "degrees_of_freedom": np.nan,
            "fwhm_fitted": np.nan,
            "n_iterations": np.nan,
            "optimizer_seconds": np.nan,
            "wall_seconds": np.nan,
            "fit_parameters": "[]",
            "line_summaries": "{}",
            "error_type": type(error).__name__,
            "error_message": str(error),
            "upstream_stdout": "",
        }


def distinct_solutions(
    fits: pd.DataFrame,
    tolerance: float = SOLUTION_TOLERANCE,
) -> pd.DataFrame:
    """Collapse converged fits returning numerically equivalent redshifts."""
    columns = [
        "object_id",
        "solution_id",
        "n_contributing_fits",
        "best_hypothesis_id",
        "best_start",
        "best_z",
        "best_reduced_chi_square",
        "fit_status",
    ]
    if fits.empty:
        return pd.DataFrame(columns=columns)
    status = pd.to_numeric(fits["fit_status"], errors="coerce")
    redshift = pd.to_numeric(fits["z_fitted"], errors="coerce")
    reduced_chi = pd.to_numeric(fits["reduced_chi_square"], errors="coerce")
    valid = fits.loc[
        status.between(1, 4) & np.isfinite(redshift) & np.isfinite(reduced_chi)
    ].copy()
    output = []
    for object_id, frame in valid.groupby("object_id", sort=True):
        groups = []
        for _, row in frame.sort_values("z_fitted").iterrows():
            if (
                not groups
                or float(row["z_fitted"]) - float(groups[-1][-1]["z_fitted"])
                > tolerance
            ):
                groups.append([row])
            else:
                groups[-1].append(row)
        for index, group in enumerate(groups):
            best = min(group, key=lambda row: float(row["reduced_chi_square"]))
            output.append(
                {
                    "object_id": str(object_id),
                    "solution_id": f"{object_id}-s{index:03d}",
                    "n_contributing_fits": len(group),
                    "best_hypothesis_id": str(best["hypothesis_id"]),
                    "best_start": float(best["z_initial"]),
                    "best_z": float(best["z_fitted"]),
                    "best_reduced_chi_square": float(best["reduced_chi_square"]),
                    "fit_status": int(best["fit_status"]),
                }
            )
    return pd.DataFrame(output, columns=columns)


def rank_solutions(
    solutions: pd.DataFrame,
    *,
    object_id: str,
    n_candidates: int = 1,
) -> dict[str, Any]:
    """Choose the minimum reduced-chi-square distinct solution."""
    ranked = (
        solutions.sort_values("best_reduced_chi_square")
        if not solutions.empty
        else solutions
    )
    best = ranked.iloc[0] if len(ranked) else None
    second = ranked.iloc[1] if len(ranked) > 1 else None
    if n_candidates == 0:
        status = "no_cwt_candidate"
    elif best is None:
        status = "no_converged_fit"
    else:
        status = "complete"
    return {
        "object_id": str(object_id),
        "status": status,
        "n_distinct_solutions": int(len(ranked)),
        "best_z": float(best["best_z"]) if best is not None else np.nan,
        "best_reduced_chi_square": (
            float(best["best_reduced_chi_square"]) if best is not None else np.nan
        ),
        "best_hypothesis_id": (
            str(best["best_hypothesis_id"]) if best is not None else None
        ),
        "second_z": float(second["best_z"]) if second is not None else np.nan,
        "second_reduced_chi_square": (
            float(second["best_reduced_chi_square"]) if second is not None else np.nan
        ),
        "delta_reduced_chi_square": (
            float(second["best_reduced_chi_square"] - best["best_reduced_chi_square"])
            if second is not None
            else np.nan
        ),
    }


def _hypothesis_line_identities(value: Any) -> set[str]:
    provenance = json.loads(value) if isinstance(value, str) else value
    if not isinstance(provenance, list):
        raise ValueError("hypothesis provenance must be a JSON list")
    return {
        str(item["line_identity"])
        for item in provenance
        if isinstance(item, dict) and "line_identity" in item
    }


def rank_passage_single_feature(
    fits: pd.DataFrame,
    *,
    object_id: str,
    n_candidates: int,
) -> dict[str, Any]:
    """Use Halpha/[O III] only for one-feature redshift identification."""
    if n_candidates == 1:
        if "provenance" not in fits:
            raise ValueError("conditional fits missing provenance")
        allowed = fits["provenance"].map(
            lambda value: bool(_hypothesis_line_identities(value) & {"Halpha", "OIII"})
        )
        selected_fits = fits.loc[allowed].copy()
        ranking_rule = "single_feature_halpha_oiii"
    else:
        selected_fits = fits
        ranking_rule = "unrestricted_multifeature"

    result = rank_solutions(
        distinct_solutions(selected_fits),
        object_id=object_id,
        n_candidates=n_candidates,
    )
    result["ranking_rule"] = ranking_rule
    return result


def _combined_for_fitting(filters: dict[str, Spectrum]) -> Spectrum:
    ordered = [filters[name] for name in ("F115W", "F150W", "F200W") if name in filters]
    return Spectrum(
        wave=np.concatenate([item.wave for item in ordered]),
        flux=np.concatenate([item.flux for item in ordered]),
        error=np.concatenate([item.error for item in ordered]),
    )
