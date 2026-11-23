"""Modal-model checks and separately requested conditional emission-line checks."""

from pathlib import Path
import numpy as np
import meldz
from .common import write_json, sha
from .primary import load_fit, setup_model


def run(data, primary, output, config, component="modal", seed=1):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    fit = load_fit(primary)
    setup, hp = setup_model(data, fit["configuration"]["settings"])
    last = None
    for draws in (config["ppc"]["draws"], config["ppc"]["recovery_draws"]):
        try:
            sampled = meldz.sample_four_model_predictive(
                data.flux.to_numpy(),
                hp,
                fit,
                component=component,
                delta_grid=setup.delta_grid,
                delta_prior_weights=setup.delta_prior_weights,
                n_draws=draws,
                seed=seed,
                minimum_effective_draws=config["ppc"]["minimum_effective_draws"],
                mvn_cdf_options=config["mvn_cdf"],
            )
            break
        except RuntimeError as error:
            if "effective draws" not in str(error):
                raise
            last = error
    else:
        raise last
    diagnostic = meldz.summarize_posterior_predictive(
        data.flux.to_numpy(),
        sampled["m"],
        sampled["y_tilde"],
        sampled["predictive_sd"],
        wavelengths=hp.lambdas,
        segment_labels=hp.background_region_labels,
        local_threshold=0.01,
        required_run_length=5,
    )
    diagnostic["wavelength"].to_csv(output / "wavelength.csv", index=False)
    np.savez_compressed(
        output / "predictive.npz",
        mean=sampled["m"].mean(axis=0),
        median=np.median(sampled["y_tilde"], axis=0),
        lower=np.quantile(sampled["y_tilde"], 0.025, axis=0),
        upper=np.quantile(sampled["y_tilde"], 0.975, axis=0),
        standardized_residual=(data.flux.to_numpy() - sampled["m"].mean(axis=0))
        / sampled["predictive_sd"],
    )
    write_json(
        output / "summary.json",
        dict(
            diagnostic["summary"],
            component=sampled["component"],
            object_id=str(data.object_id.iloc[0]),
            seed=seed,
            n_draws=draws,
            effective_draws=sampled["eta_effective_draws"],
            primary_input_configuration_sha256=fit["input_configuration_sha256"],
            files={
                name: sha(output / name)
                for name in ("predictive.npz", "wavelength.csv")
            },
        ),
    )
