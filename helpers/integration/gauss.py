"""Composite Gauss-Legendre integration over redshift and line width."""

import time
import numpy as np
from scipy.special import roots_legendre, logsumexp
from .results import RunResult
from .summaries import normalized_weights, weighted_summary


def run_gauss(target, *, seed, run_id, options):
    """Evaluate the rule and sum likelihood times prior/quadrature weights."""
    started = time.perf_counter()
    points, log_mass = gauss_rule(target, **options)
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
def gauss_rule(target, *, n_panels, n_z, n_delta):
    for value in (n_panels, n_z, n_delta):
        if (
            isinstance(value, (bool, np.bool_))
            or not np.isfinite(value)
            or value < 1
            or int(value) != value
        ):
            raise ValueError("quadrature counts must be positive integers")
    n_panels, n_z, n_delta = map(int, (n_panels, n_z, n_delta))
    x, w = roots_legendre(n_z)
    edges = np.linspace(target.zmin, target.zmax, n_panels + 1)
    half = np.diff(edges) / 2
    z = ((edges[:-1] + half)[:, None] + half[:, None] * x).ravel()
    wz = (half[:, None] * w).ravel()
    x, w = roots_legendre(n_delta)
    half_d = (target.delta_max - target.delta_min) / 2
    d = target.delta_min + half_d * (x + 1)
    wd = half_d * w
    zz, dd = np.meshgrid(z, d, indexing="ij")
    points = np.column_stack([zz.ravel(), dd.ravel()])
    log_volume = (np.log(wz)[:, None] + np.log(wd)[None, :]).ravel()
    # Include normalized continuous prior densities; do not renormalize the rule.
    log_mass = log_volume + np.array([target.log_prior(p) for p in points])
    return points, log_mass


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
        "gauss",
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
        diagnostics={"quadrature_nodes": len(points)},
    )
    return result, dict(
        samples=points,
        log_likelihood=logl,
        log_cell_mass=log_mass,
        posterior_weights=weights,
    )
