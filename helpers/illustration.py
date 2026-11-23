"""Two fixed-seed examples illustrating detection versus conditional redshift UQ."""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from .primary import fit_one, setup_model
from .figures import save
from .common import read_json
from meldz import model


def run(data, output, config, workers):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    data = data.copy()
    data["flux"] = 0.0
    setup, hp = setup_model(data)
    rng = np.random.default_rng(17)
    z = 0.5
    phi = model.compute_phi_matrix(z, 2.0, hp)
    eta = np.full(phi.shape[1], 0.05)
    signal = phi @ eta
    # Fix scale before fitting; no search over seeds or detection outcomes.
    signal *= 8.0 / max(np.max(signal / data.err.to_numpy()), 1e-20)
    noise = rng.normal(scale=data.err.to_numpy())
    fig, axes = plt.subplots(1, 2, figsize=(8, 3))
    for ax, name, mean in zip(
        axes, ["emission_lines", "background_only"], [signal, np.zeros(len(data))]
    ):
        observed = data.copy()
        observed["flux"] = mean + noise
        record = fit_one(observed, output / name, config, workers=workers)
        import pandas as pd

        posterior = pd.read_csv(output / name / "posterior.csv")
        ax.plot(posterior.zeta, posterior.post_weight, c="black")
        ax.set(
            xlabel="Redshift",
            ylabel="Conditional probability",
            title=(
                "Emission lines present"
                if name == "emission_lines"
                else "No emission lines present"
            ),
        )
        ax.text(
            0.98,
            0.95,
            f"p(MZ)={record['model_probabilities']['MZ']:.4g}",
            transform=ax.transAxes,
            ha="right",
            va="top",
        )
    fig.tight_layout()
    save(fig, output, "simulated_redshift_posterior_current")
