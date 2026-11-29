"""Record Julia parallel-tempering output; sampling is in helpers/integration/pigeons.jl."""

from pathlib import Path
import numpy as np
from .results import RunResult, write_run_result
from .summaries import weighted_summary


def finish(target, folder, units, pair, elapsed, seed, rounds, round_trips):
    units = np.asarray(units, float)
    pair = np.asarray(pair, float)
    if units.ndim != 2 or units.shape[1] != 2 or not len(units):
        raise ValueError("Parallel tempering returned no two-dimensional samples")
    if (
        not np.isfinite(units).all()
        or (units < 0).any()
        or (units > 1).any()
        or not np.isfinite(pair).all()
    ):
        raise ValueError("Invalid parallel-tempering samples or evidence estimates")
    samples = np.array([target.prior_transform(u) for u in units])
    summary = weighted_summary(samples, np.zeros(len(samples)))
    record = RunResult(
        "final-model",
        "pigeons",
        target.spectrum,
        int(seed),
        log_evidence=float(pair.mean()),
        runtime_seconds=float(elapsed),
        n_likelihood_calls=target.n_likelihood_calls,
        n_posterior_samples=len(samples),
        zeta_mean=summary["zeta_mean"],
        delta_mean=summary["delta_mean"],
        diagnostics={
            "round_trips": int(round_trips),
            "stepping_stone_pair": pair.tolist(),
            "rounds": int(rounds),
            "stopping_rule": "fixed rounds; inspect convergence",
        },
    )
    write_run_result(
        record,
        Path(folder),
        {
            "samples": samples,
            "posterior_weights": np.full(len(samples), 1 / len(samples)),
        },
    )
