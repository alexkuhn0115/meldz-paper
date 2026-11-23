"""Comparable weighted posterior summaries; sample mass is not a MAP density."""

import numpy as np
from scipy.special import logsumexp


def normalized_weights(log_weights):
    values = np.asarray(log_weights, float)
    normalizer = logsumexp(values)
    if values.ndim != 1 or not np.isfinite(normalizer):
        raise ValueError("no finite posterior mass")
    return np.exp(values - normalizer)


def weighted_summary(samples, log_weights):
    samples = np.asarray(samples, float)
    weights = normalized_weights(log_weights)
    if samples.shape != (len(weights), 2):
        raise ValueError("samples must be n by 2")
    return dict(
        zeta_mean=float(weights @ samples[:, 0]),
        delta_mean=float(weights @ samples[:, 1]),
        effective_sample_size=float(1 / (weights @ weights)),
    )


def mode_masses(zeta, weights, regions):
    zeta = np.asarray(zeta, float)
    w = np.asarray(weights, float)
    w = w / w.sum()
    return np.array([w[(zeta >= lo) & (zeta < hi)].sum() for lo, hi in regions])


def weighted_cdf_distance(zeta_a, weight_a, zeta_b, weight_b):
    points = np.union1d(zeta_a, zeta_b)

    def cdf(zeta, weights):
        zeta = np.asarray(zeta, float)
        weights = np.asarray(weights, float)
        order = np.argsort(zeta)
        index = np.searchsorted(zeta[order], points, side="right")
        return np.r_[0.0, np.cumsum(weights[order] / weights.sum())][index]

    return float(np.max(np.abs(cdf(zeta_a, weight_a) - cdf(zeta_b, weight_b))))
