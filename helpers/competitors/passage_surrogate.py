"""Adapters for the isolated PASSAGE automatic surrogate.

The detection and least-squares algorithms are unchanged upstream code.  This
module owns only auditable data adaptation and experiment-level bookkeeping.
"""

from __future__ import annotations

import contextlib
from dataclasses import dataclass
import io
import json
from pathlib import Path
import re
import time
from typing import Any, Callable, Iterable

import numpy as np
import pandas as pd
from astropy.io import fits

try:
    from .vendor.passage_analysis import fitting as _released_fitting
except ImportError:  # direct execution from the self-contained directory
    from vendor.passage_analysis import fitting as _released_fitting


HERE = Path(__file__).resolve().parent
CONFIG_PATH = HERE / "vendor" / "passage_analysis" / "default.config"
PASSAGE_FILTER_INTERVALS = {
    "F115W": (10100.0, 12830.0),
    "F150W": (13300.0, 16700.0),
    "F200W": (17510.0, 22400.0),
}
LOCAL_FIT_RADIUS = 0.00334
Z_MIN = 0.0
Z_MAX = 5.03


@dataclass(frozen=True)
class Spectrum:
    wave: np.ndarray
    flux: np.ndarray
    error: np.ndarray


@dataclass(frozen=True)
class CWTResult:
    accepted_wave: np.ndarray
    accepted_flux: np.ndarray
    contiguous_pixels: np.ndarray
    approximate_snr: np.ndarray
    cwt_matrix: np.ndarray
    continuum: np.ndarray
    proposed_wave: np.ndarray
    proposed_flux: np.ndarray


@dataclass(frozen=True)
class FitResult:
    z_initial: float
    z_fitted: float
    initial_fwhm_pix: float
    fit_status: int
    reduced_chi_square: float
    fwhm_fitted: float
    n_iterations: int | None
    optimizer_seconds: float | None
    wall_seconds: float
    fit_parameters: np.ndarray
    line_summaries: dict[str, float]
    upstream_stdout: str
    upstream_reduced_chi_square: float | None = None
    chi_square: float | None = None
    n_fitted_cells: int | None = None
    n_free_parameters: int | None = None
    degrees_of_freedom: int | None = None


def load_combined_spectrum(path: str | Path) -> dict[str, Spectrum]:
    """Read available unversioned, contamination-corrected Grizli spectra."""
    path = Path(path)
    combined: dict[str, Spectrum] = {}
    with fits.open(path) as hdul:
        for hdu in hdul[1:]:
            if (
                hdu.name not in PASSAGE_FILTER_INTERVALS
                or not hasattr(hdu, "columns")
                or hdu.header.get("EXTVER") is not None
            ):
                continue
            if hdu.name in combined:
                raise ValueError(
                    f"duplicate combined {hdu.name} extension in {path.name}"
                )
            required = {"wave", "flux", "ferr", "contam", "npix"}
            names = set(hdu.columns.names or ())
            missing = required - names
            if missing:
                raise ValueError(
                    f"{path.name} {hdu.name} missing columns: {sorted(missing)}"
                )

            wave = np.asarray(hdu.data["wave"], dtype=float)
            flux = np.asarray(hdu.data["flux"], dtype=float)
            error = np.asarray(hdu.data["ferr"], dtype=float)
            contam = np.asarray(hdu.data["contam"], dtype=float)
            npix = np.asarray(hdu.data["npix"], dtype=float)
            lower, upper = PASSAGE_FILTER_INTERVALS[hdu.name]
            keep = (
                np.isfinite(wave)
                & np.isfinite(flux)
                & np.isfinite(error)
                & np.isfinite(contam)
                & (error > 0)
                & (npix > 0)
                & (wave > lower)
                & (wave < upper)
            )
            combined[hdu.name] = Spectrum(
                wave=wave[keep].copy(),
                flux=((flux[keep] - contam[keep]) * 1e20),
                error=(error[keep] * 1e20),
            )

    if not combined:
        raise ValueError(f"no combined filter extensions in {path.name}")
    return combined


def _parse_config_value(value: str) -> Any:
    if value == "True":
        return True
    if value == "False":
        return False
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def load_passage_config(path: str | Path = CONFIG_PATH) -> dict[str, Any]:
    config = {}
    for line in Path(path).read_text().splitlines():
        fields = line.strip().split()
        if fields and not fields[0].startswith("#"):
            config[fields[0]] = _parse_config_value(fields[1])
    return config


def run_cwt_filter(
    spectrum: Spectrum,
    fwhm_est_pix: float,
    beam_name: str,
    config: dict[str, Any] | None = None,
) -> CWTResult:
    """Call the unmodified released detector on one filter spectrum."""
    try:
        from .vendor.passage_analysis.find_cwt import find_cwt
    except ImportError:  # direct execution from the self-contained directory
        from vendor.passage_analysis.find_cwt import find_cwt

    raw = find_cwt(
        spectrum.wave,
        spectrum.flux,
        spectrum.error,
        np.zeros_like(spectrum.wave),
        float(fwhm_est_pix),
        beam_name,
        load_passage_config() if config is None else config,
        plotflag=False,
    )
    return CWTResult(*(np.asarray(value).copy() for value in raw))


def run_cwt_width_grid(
    filters: dict[str, Spectrum],
    object_id: str,
    widths: Iterable[float] = (2, 3, 4, 5, 6),
    *,
    config_overrides: dict[str, Any] | None = None,
    cwt_callable: Callable[..., CWTResult] = run_cwt_filter,
) -> pd.DataFrame:
    """Retain every accepted combined-spectrum CWT candidate."""
    config = load_passage_config()
    if config_overrides:
        config.update(config_overrides)
    rows = []
    for filter_name, spectrum in filters.items():
        if spectrum.wave.size < 2:
            continue
        increment = float(np.max(np.diff(spectrum.wave)))
        for width in widths:
            result = cwt_callable(
                spectrum,
                float(width),
                f"{object_id}-combined-{filter_name}",
                config,
            )
            for index, (wave, flux, pixels, snr) in enumerate(
                zip(
                    result.accepted_wave,
                    result.accepted_flux,
                    result.contiguous_pixels,
                    result.approximate_snr,
                )
            ):
                rows.append(
                    {
                        "object_id": str(object_id),
                        "filter": filter_name,
                        "fwhm_est_pix": float(width),
                        "candidate_index": index,
                        "wavelength": float(wave),
                        "flux": float(flux),
                        "contiguous_pixels": int(pixels),
                        "approximate_snr": float(snr),
                        "local_wavelength_increment": increment,
                    }
                )
    return pd.DataFrame(
        rows,
        columns=[
            "object_id",
            "filter",
            "fwhm_est_pix",
            "candidate_index",
            "wavelength",
            "flux",
            "contiguous_pixels",
            "approximate_snr",
            "local_wavelength_increment",
        ],
    )


def _candidate_groups(candidates: pd.DataFrame) -> list[list[Any]]:
    groups: list[list[Any]] = []
    for row in candidates.sort_values("wavelength").itertuples(index=False):
        if not groups:
            groups.append([row])
            continue
        previous = groups[-1][-1]
        tolerance = max(
            float(previous.local_wavelength_increment),
            float(row.local_wavelength_increment),
        )
        if float(row.wavelength) - float(previous.wavelength) <= tolerance:
            groups[-1].append(row)
        else:
            groups.append([row])
    return groups


def stable_candidates(
    candidates: pd.DataFrame, minimum_widths: int = 3
) -> pd.DataFrame:
    """Group adjacent peaks and retain features found at distinct widths."""
    columns = [
        "object_id",
        "filter",
        "group_index",
        "wavelength_mean",
        "wavelength_min",
        "wavelength_max",
        "n_fwhm_values",
        "fwhm_values",
        "max_contiguous_pixels",
        "max_approximate_snr",
    ]
    if candidates.empty:
        return pd.DataFrame(columns=columns)
    rows = []
    for (object_id, filter_name), frame in candidates.groupby(
        ["object_id", "filter"], sort=True
    ):
        for group_index, group in enumerate(_candidate_groups(frame)):
            widths = sorted({float(row.fwhm_est_pix) for row in group})
            if len(widths) < minimum_widths:
                continue
            wavelengths = np.asarray([row.wavelength for row in group], dtype=float)
            rows.append(
                {
                    "object_id": str(object_id),
                    "filter": filter_name,
                    "group_index": group_index,
                    "wavelength_mean": float(wavelengths.mean()),
                    "wavelength_min": float(wavelengths.min()),
                    "wavelength_max": float(wavelengths.max()),
                    "n_fwhm_values": len(widths),
                    "fwhm_values": ";".join(f"{width:g}" for width in widths),
                    "max_contiguous_pixels": max(
                        row.contiguous_pixels for row in group
                    ),
                    "max_approximate_snr": max(row.approximate_snr for row in group),
                }
            )
    return pd.DataFrame(rows, columns=columns)


def principal_lines() -> dict[str, float]:
    """Seven principal lines used to seed PASSAGE redshift fits."""
    return {
        "Halpha": 6564.610,
        "OIII": 5008.240,
        "OII": (3727.092 + 3729.875) / 2.0,
        "Hbeta": 4862.683,
        "SIII": 9533.200,
        "Pabeta": 12821.6,
        "Paalpha": 18756.1,
    }


def seeded_hypotheses(
    candidates: pd.DataFrame,
    *,
    merge_radius: float = LOCAL_FIT_RADIUS,
    z_min: float = Z_MIN,
    z_max: float = Z_MAX,
) -> pd.DataFrame:
    """Interpret each stable feature as every in-range principal line."""
    wavelength_column = (
        "wavelength_mean" if "wavelength_mean" in candidates else "wavelength"
    )
    required = {"object_id", "filter", wavelength_column}
    missing = required - set(candidates)
    if missing:
        raise ValueError(f"candidate table missing columns: {sorted(missing)}")
    if not (z_max > z_min and merge_radius > 0):
        raise ValueError("require z_max > z_min and a positive merge radius")

    raw = []
    for row in candidates.sort_values(
        ["object_id", "filter", wavelength_column]
    ).itertuples(index=False):
        wavelength = float(getattr(row, wavelength_column))
        for line_identity, rest_wavelength in principal_lines().items():
            z_initial = wavelength / rest_wavelength - 1.0
            if z_min < z_initial < z_max:
                raw.append(
                    {
                        "object_id": str(row.object_id),
                        "filter": str(row.filter),
                        "group_index": int(getattr(row, "group_index", -1)),
                        "cwt_wavelength": wavelength,
                        "line_identity": line_identity,
                        "rest_wavelength": rest_wavelength,
                        "z_initial": z_initial,
                    }
                )

    columns = ["object_id", "hypothesis_id", "z_initial", "provenance"]
    if not raw:
        return pd.DataFrame(columns=columns)
    output = []
    for object_id, frame in pd.DataFrame(raw).groupby("object_id", sort=True):
        groups: list[list[dict[str, Any]]] = []
        ordered = frame.sort_values(
            ["z_initial", "filter", "cwt_wavelength", "line_identity"]
        )
        for row in ordered.to_dict("records"):
            if (
                not groups
                or row["z_initial"] - groups[-1][-1]["z_initial"] > merge_radius
            ):
                groups.append([row])
            else:
                groups[-1].append(row)
        for index, group in enumerate(groups):
            provenance = [
                {
                    "filter": row["filter"],
                    "group_index": row["group_index"],
                    "cwt_wavelength": row["cwt_wavelength"],
                    "line_identity": row["line_identity"],
                    "rest_wavelength": row["rest_wavelength"],
                    "z_initial": row["z_initial"],
                }
                for row in group
            ]
            output.append(
                {
                    "object_id": object_id,
                    "hypothesis_id": f"{object_id}-h{index:03d}",
                    "z_initial": float(np.mean([row["z_initial"] for row in group])),
                    "provenance": json.dumps(
                        provenance, sort_keys=True, separators=(",", ":")
                    ),
                }
            )
    return (
        pd.DataFrame(output, columns=columns)
        .sort_values(["object_id", "z_initial"])
        .reset_index(drop=True)
    )


def _parse_fitter_value(token: str) -> Any:
    if token == "True":
        return True
    if token == "False":
        return False
    try:
        return float(token)
    except ValueError:
        return token


def load_fitter_config(path: str | Path = CONFIG_PATH) -> dict[str, Any]:
    """Parse vector-valued fitter fields without altering released values."""
    config = {}
    vector_names = {"node_wave", *(f"mask_region{index}" for index in range(1, 9))}
    for line in Path(path).read_text().splitlines():
        fields = line.strip().split()
        if not fields or fields[0].startswith("#"):
            continue
        name = fields[0]
        if name in vector_names:
            values = fields[1:] if name == "node_wave" else fields[1:3]
            config[name] = [float(value) for value in values]
        else:
            config[name] = _parse_fitter_value(fields[1])
    return config


def fitter_width_inputs(
    initial_fwhm_pix: float, dispersion_red: float
) -> tuple[float, float]:
    """Convert initial FWHM in pixels to the released fitter size/width inputs."""
    if initial_fwhm_pix <= 0 or dispersion_red <= 0:
        raise ValueError("width and dispersion must be positive")
    a_image = float(initial_fwhm_pix) / 2.35
    return a_image, float(initial_fwhm_pix) * float(dispersion_red)


def run_conditional_fit(
    spectrum: Spectrum,
    z_initial: float,
    initial_fwhm_pix: float = 4.7,
    config: dict[str, Any] | None = None,
) -> FitResult:
    """Run one unchanged released fit at a supplied redshift hypothesis.

    ``Spectrum`` values use the CWT-friendly ``1e20`` scale.  Undoing that
    scale at this boundary reproduces the physical units expected by the
    released fitter, which applies its own internal ``1e-25`` scaling.
    """
    config = load_fitter_config() if config is None else config
    a_image, fwhm_guess = fitter_width_inputs(
        initial_fwhm_pix, config["dispersion_red"]
    )
    stream = io.StringIO()
    start = time.perf_counter()
    optimizer_calls: list[dict[str, Any]] = []
    original_mpfit = _released_fitting.mpfit

    def recording_mpfit(*args: Any, **kwargs: Any) -> Any:
        result = original_mpfit(*args, **kwargs)
        parinfo = kwargs["parinfo"]
        n_free = sum(
            not bool(parameter.get("fixed", 0))
            and not str(parameter.get("tied", "")).strip()
            for parameter in parinfo
        )
        optimizer_calls.append(
            {
                "result": result,
                "n_fitted_cells": len(kwargs["functkw"]["lam"]),
                "n_free_parameters": n_free,
            }
        )
        return result

    _released_fitting.mpfit = recording_mpfit
    try:
        with contextlib.redirect_stdout(stream):
            raw = _released_fitting.fit_obj(
                [
                    np.asarray(spectrum.wave, dtype=float),
                    np.asarray(spectrum.flux, dtype=float) / 1e20,
                    np.asarray(spectrum.error, dtype=float) / 1e20,
                    config,
                    float(z_initial),
                    fwhm_guess,
                    "conditional-fit",
                    a_image,
                    True,
                    False,
                    False,
                    False,
                ]
            )
    finally:
        _released_fitting.mpfit = original_mpfit
    wall_seconds = time.perf_counter() - start
    if not optimizer_calls:
        raise RuntimeError("released fitter did not call MPFIT")
    final_call = optimizer_calls[-1]
    optimizer_result = final_call["result"]
    n_fitted_cells = int(final_call["n_fitted_cells"])
    n_free_parameters = int(final_call["n_free_parameters"])
    degrees_of_freedom = int(optimizer_result.dof)
    expected_dof = n_fitted_cells - n_free_parameters
    if degrees_of_freedom != expected_dof:
        raise RuntimeError(
            f"MPFIT degrees of freedom {degrees_of_freedom} != "
            f"n_fitted_cells - n_free_parameters ({expected_dof})"
        )
    if degrees_of_freedom <= 0:
        raise ValueError(f"nonpositive fit degrees of freedom: {degrees_of_freedom}")
    chi_square = float(optimizer_result.fnorm)
    reduced_chi_square = chi_square / degrees_of_freedom
    stdout = stream.getvalue()
    timing = re.search(
        r"MPFIT completed\s+(\d+)\s+iterations in\s+([0-9.eE+-]+)\s+seconds",
        stdout,
    )
    line_summaries = {
        key: float(value)
        for key, value in raw.items()
        if (key.endswith("_flux") or key.endswith("_error")) and np.isscalar(value)
    }
    return FitResult(
        z_initial=float(z_initial),
        z_fitted=float(raw["redshift"]),
        initial_fwhm_pix=float(initial_fwhm_pix),
        fit_status=int(raw["fit_status"]),
        reduced_chi_square=reduced_chi_square,
        fwhm_fitted=float(raw["fwhm_g141"]),
        n_iterations=int(timing.group(1)) if timing else None,
        optimizer_seconds=float(timing.group(2)) if timing else None,
        wall_seconds=wall_seconds,
        fit_parameters=np.asarray(raw["fit_parameters"]).copy(),
        line_summaries=line_summaries,
        upstream_stdout=stdout,
        upstream_reduced_chi_square=float(raw["chisq"]),
        chi_square=chi_square,
        n_fitted_cells=n_fitted_cells,
        n_free_parameters=n_free_parameters,
        degrees_of_freedom=degrees_of_freedom,
    )
