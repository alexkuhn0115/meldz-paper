"""Explicit refits and algebraic reweighting from the single primary analysis."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import beta
from .common import ROOT, read_json, write_json
from .primary import fit_one


def run_variant(data, primary, output, name, config, workers):
    settings = read_json(ROOT / "config/sensitivity.json")[name]
    # Priors and numerical grids hold the primary variance fixed. Background
    # and line-profile checks re-estimate it under the modified likelihood.
    refit = any(
        key in settings
        for key in (
            "global_background",
            "background_bases_by_filter",
            "boundary_knot_cells",
            "extra_interior_knots_by_filter",
            "smooth_line_width_fractional_change",
            "cell_averaged",
        )
    )
    sigma2 = None if refit else read_json(Path(primary) / "summary.json")["sigma2"]
    return fit_one(data, output, config, settings, sigma2=sigma2, workers=workers)


def reweight(primary, output):
    primary, output = Path(primary), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    record = read_json(primary / "summary.json")
    posterior = pd.read_csv(primary / "posterior.csv")
    names = ["MB", "MF", "MD", "MZ"]
    logs = np.array([record["log_evidences"][key] for key in names])
    rows = []
    choices = {
        "primary": [7, 1, 1, 1],
        "equal": [1, 1, 1, 1],
        "favor_features": [10, 9, 9, 1],
        "rare_features": [98, 1, 1, 1],
        "favor_lines": [1, 1, 1, 8],
        "no_free_features": [9, 0, 0, 1],
        "no_positive_feature": [8, 0, 1, 1],
        "no_dip": [8, 1, 0, 1],
    }
    for name, prior in choices.items():
        with np.errstate(divide="ignore"):
            terms = logs + np.log(prior)
        p = np.exp(terms - logsumexp(terms))
        rows.append(
            {"setting": name, **dict(zip(names, p)), "detected": bool(p[-1] > 0.9973)}
        )
    pd.DataFrame(rows).to_csv(output / "model_priors.csv", index=False)
    for name, shape in {
        "uniform": (1, 1),
        "concentrated": (10, 10),
        "high_redshift": (3, 1),
    }.items():
        z = posterior.zeta.to_numpy()
        with np.errstate(divide="ignore"):
            weights = (
                np.log(posterior.post_weight.to_numpy())
                + beta.logpdf(z / 4, *shape)
                - beta.logpdf(z / 4, 3, 3)
            )
        adjustment = logsumexp(weights)
        pd.DataFrame({"zeta": z, "post_weight": np.exp(weights - adjustment)}).to_csv(
            output / (name + "_posterior.csv"), index=False
        )
        terms = logs + np.log([7, 1, 1, 1])
        terms[-1] += adjustment
        probabilities = np.exp(terms - logsumexp(terms))
        write_json(
            output / (name + ".json"),
            {
                "MZ_log_evidence_adjustment": float(adjustment),
                "model_probabilities": dict(zip(names, map(float, probabilities))),
            },
        )
    pd.DataFrame(
        {
            "cutoff": [0.5, 0.9, 0.95, 0.99, 0.9973],
            "detected": [
                record["model_probabilities"]["MZ"] > x
                for x in [0.5, 0.9, 0.95, 0.99, 0.9973]
            ],
        }
    ).to_csv(output / "cutoffs.csv", index=False)
