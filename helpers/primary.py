"""Construct, fit, and save the same finalized model for every experiment."""

from dataclasses import replace
from pathlib import Path
import time
import numpy as np
import pandas as pd
import meldz
from meldz.model import average_line_profiles_over_cells
from .common import (
    complete,
    configuration,
    environment,
    identity,
    read_json,
    sha,
    write_json,
    verify_package,
)


def setup_model(data, settings=None):
    """Intentional experimental changes are explicit; defaults live in meldz."""
    settings = {} if settings is None else dict(settings)
    arguments = {
        key: settings[key]
        for key in (
            "weak_location",
            "weak_scale",
            "strong_location",
            "strong_scale",
            "background_bases_by_filter",
            "boundary_knot_cells",
            "extra_interior_knots_by_filter",
        )
        if key in settings
    }
    setup = meldz.build_jwst_setup(data, **arguments)
    hp = setup.hyperparams
    changes = {
        key: settings[key]
        for key in (
            "a0",
            "b0",
            "a1",
            "b1",
            "a4",
            "b4",
            "smooth_line_width_fractional_change",
        )
        if key in settings
    }
    if settings.get("no_balmer"):
        changes["minimum_ratio_constraints"] = ()
    if settings.get("global_background"):
        changes.update(
            background_region_labels=None,
            background_bases_by_region=(),
            background_knots_by_region=(),
            n_bases=settings["global_background"],
        )
    hp = replace(hp, **changes)
    if settings.get("cell_averaged"):
        hp = average_line_profiles_over_cells(hp)
    return setup, hp


def fit_one(data, output, config=None, settings=None, sigma2=None, workers=None):
    config = configuration() if config is None else config
    settings = {} if settings is None else settings
    effective = {
        "analysis": config,
        "settings": settings,
        "fixed_sigma2": sigma2,
        "model_source_sha256": verify_package(),
    }
    fingerprint = identity(data, effective)
    output = Path(output)
    if complete(output, fingerprint):
        return read_json(output / "summary.json")
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    setup, hp = setup_model(data, settings)
    step = settings.get("redshift_step", config["redshift_step"])
    z = np.arange(1, round(4 / step)) * step
    result = meldz.fit(
        data.flux.to_numpy(),
        hp,
        z,
        setup.delta_grid,
        delta_prior_weights=setup.delta_prior_weights,
        sigma2=sigma2,
        zeta_resolution=step,
        n_jobs=workers or config["workers"],
        blas_threads=1,
        mvn_cdf_options=config["mvn_cdf"],
        model_priors=config["model_priors"],
        nuisance_location_step_um=settings.get("feature_step", config["feature_step"]),
        nuisance_amplitude_location=settings.get("strong_location", 0.1),
        nuisance_amplitude_scale=settings.get("strong_scale", 0.05),
        detection_threshold=config["detection_threshold"],
    )
    seconds = time.perf_counter() - started
    result["zeta_posterior"].to_csv(output / "posterior.csv", index=False)
    result["positive_feature"]["parameter_grid"].to_csv(
        output / "MF_grid.csv.gz", index=False
    )
    result["dip_feature"]["parameter_grid"].to_csv(
        output / "MD_grid.csv.gz", index=False
    )
    intervals = {}
    files = ["posterior.csv", "MF_grid.csv.gz", "MD_grid.csv.gz"]
    for level in config["hpd_levels"]:
        name = f"hpd_{level:.8f}.csv"
        hpd = meldz.hpd_grid_multimodal(
            result["zeta_posterior"].zeta.to_numpy(),
            result["zeta_posterior"].post_weight.to_numpy(),
            cred_mass=level,
            cell_width=step,
        )
        hpd.to_csv(output / name, index=False)
        intervals[str(level)] = {
            "file": name,
            "width": float((hpd.upper - hpd.lower).sum()),
            "components": len(hpd),
        }
        files.append(name)
    record = {
        "object_id": str(data.object_id.iloc[0]),
        "status": "complete",
        "input_configuration_sha256": fingerprint,
        "environment": environment(),
        "configuration": effective,
        "sigma2": result["sigma2"],
        "z_map": float(result["zeta_hat"]),
        "log_evidences": result["log_evidences"],
        "model_probabilities": result["model_probabilities"],
        "detected": bool(result["detected"]),
        "selected_model": result["selected_model"],
        "hpd": intervals,
        "fit_seconds": seconds,
        "workers": workers or config["workers"],
        "files": {name: sha(output / name) for name in files},
    }
    write_json(output / "summary.json", record)
    return record


def load_fit(folder):
    folder = Path(folder)
    if not complete(folder):
        raise ValueError(f"No completed fit in {folder}")
    record = read_json(folder / "summary.json")
    return dict(
        record,
        zeta_posterior=pd.read_csv(folder / "posterior.csv"),
        sigma2_alt=record["sigma2"],
        sigma2_null=record["sigma2"],
        positive_feature={"parameter_grid": pd.read_csv(folder / "MF_grid.csv.gz")},
        dip_feature={"parameter_grid": pd.read_csv(folder / "MD_grid.csv.gz")},
        nuisance_amplitude_location=record["configuration"]["settings"].get(
            "strong_location", 0.1
        ),
        nuisance_amplitude_scale=record["configuration"]["settings"].get(
            "strong_scale", 0.05
        ),
    )
