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
    """Build quadrature points and their prior-weighted integration factors.

    Redshift uses n_panels equal subintervals with n_z nodes in each.
    Line width uses n_delta nodes over its entire prior range.
    Each returned row is a (redshift, width) pair. The second output is
    log(prior density times quadrature weight), before any likelihood is added.
    """
    n_panels, n_z, n_delta = _validate_counts(n_panels, n_z, n_delta)

    # 1. Map SciPy's nodes on [-1, 1] into each redshift subinterval.
    reference_z_nodes, reference_z_weights = roots_legendre(n_z)
    panel_edges = np.linspace(target.zmin, target.zmax, n_panels + 1)
    z_nodes, z_weights = [], []
    for left, right in zip(panel_edges[:-1], panel_edges[1:]):
        half_width = (right - left) / 2
        midpoint = left + half_width
        z_nodes.extend(midpoint + half_width * reference_z_nodes)
        z_weights.extend(half_width * reference_z_weights)
    z_nodes = np.asarray(z_nodes)
    z_weights = np.asarray(z_weights)

    # 2. Map a separate rule into the full line-width interval.
    reference_width_nodes, reference_width_weights = roots_legendre(n_delta)
    width_half_range = (target.delta_max - target.delta_min) / 2
    width_nodes = target.delta_min + width_half_range * (reference_width_nodes + 1)
    width_weights = width_half_range * reference_width_weights

    # 3. Form every redshift/width pair and combine the two integration weights.
    redshift_grid, width_grid = np.meshgrid(z_nodes, width_nodes, indexing="ij")
    points = np.column_stack([redshift_grid.ravel(), width_grid.ravel()])
    # Each redshift is paired with all widths before moving to the next redshift.
    log_z_weights = np.repeat(np.log(z_weights), n_delta)
    log_width_weights = np.tile(np.log(width_weights), len(z_nodes))
    log_quadrature_weights = log_z_weights + log_width_weights
    log_prior_density = np.array([target.log_prior(point) for point in points])
    log_mass = log_quadrature_weights + log_prior_density
    return points, log_mass


def _validate_counts(n_panels, n_z, n_delta):
    for value in (n_panels, n_z, n_delta):
        if (
            isinstance(value, (bool, np.bool_))
            or not np.isfinite(value)
            or value < 1
            or int(value) != value
        ):
            raise ValueError("quadrature counts must be positive integers")
    return tuple(map(int, (n_panels, n_z, n_delta)))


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
