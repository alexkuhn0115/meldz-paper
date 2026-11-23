"""Manuscript redshift-node and midpoint-width quadrature, also at finer levels."""

import time
import numpy as np
from scipy.special import logsumexp
from scipy.stats import beta
from .results import RunResult
from .summaries import normalized_weights, weighted_summary


def run_grid(target, *, seed, run_id, options):
    """Evaluate the rule and sum likelihood times prior/quadrature weights."""
    started = time.perf_counter()
    points, log_mass = grid_rule(target, **options)
    logl = np.array([target.log_likelihood(point) for point in points])
    terms = logl + log_mass
    log_evidence = float(logsumexp(terms))
    return _summarize_result(
        target,
        points,
        logl,
        log_mass,
        terms,
        log_evidence,
        seed=seed,
        run_id=run_id,
        options=options,
        started=started,
    )


# The quadrature nodes and weights are constructed below, followed by output records.
def grid_rule(target, *, dz, n_delta):
    if (
        not np.isfinite(dz)
        or dz <= 0
        or not np.isfinite(n_delta)
        or n_delta < 1
        or int(n_delta) != n_delta
    ):
        raise ValueError("invalid grid resolution")
    count = int(round((target.zmax - target.zmin) / dz))
    if count < 2 or not np.isclose(
        count * dz, target.zmax - target.zmin, rtol=0, atol=1e-10
    ):
        raise ValueError("invalid grid resolution")
    z = target.zmin + np.arange(1, count) * dz
    width = (target.delta_max - target.delta_min) / n_delta
    d = target.delta_min + (np.arange(n_delta) + 0.5) * width
    zz, dd = np.meshgrid(z, d, indexing="ij")
    points = np.column_stack([zz.ravel(), dd.ravel()])
    log_z = beta.logpdf(
        (z - target.zmin) / (target.zmax - target.zmin),
        target.zeta_shape1,
        target.zeta_shape2,
    )
    log_z -= np.log(target.zmax - target.zmin)
    # Exactly the operational package rule; no discrete-prior renormalization.
    weights = np.repeat(log_z + np.log(dz) - np.log(n_delta), n_delta)
    return points, weights


def _summarize_result(
    target,
    points,
    logl,
    log_mass,
    terms,
    log_evidence,
    *,
    seed,
    run_id,
    options,
    started
):
    weights = normalized_weights(terms)
    summary = weighted_summary(points, terms)
    result = RunResult(
        run_id,
        "grid",
        target.spectrum,
        seed,
        configuration=options,
        log_evidence=log_evidence,
        zeta_mean=summary["zeta_mean"],
        delta_mean=summary["delta_mean"],
        runtime_seconds=time.perf_counter() - started,
        n_likelihood_calls=target.n_likelihood_calls,
        likelihood_seconds=target.likelihood_seconds,
        n_posterior_samples=len(points),
    )
    return result, dict(
        samples=points,
        log_likelihood=logl,
        log_cell_mass=log_mass,
        posterior_weights=weights,
    )
