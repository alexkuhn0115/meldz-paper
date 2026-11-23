"""Thin dynesty adapter for the shared marginalized target."""

from __future__ import annotations

import time
from typing import Any

import dynesty
import numpy as np

from .results import RunResult
from .summaries import normalized_weights, weighted_summary
from .target import MeldzTarget

_CONSTRUCTOR_OPTIONS = {"nlive", "bound", "sample"}
# Use only the common target's hard budget: native limits may return truncated
# results as an ordinary completed run and would be misleading here.
_RUN_OPTIONS = {"dlogz"}


def run_dynesty(
    target: MeldzTarget,
    *,
    seed: int,
    run_id: str,
    options: dict[str, Any] | None = None,
) -> tuple[RunResult, dict[str, Any]]:
    """Run static nested sampling, retaining dynesty defaults unless overridden."""

    options = dict(options or {})
    unknown = set(options).difference(_CONSTRUCTOR_OPTIONS | _RUN_OPTIONS)
    if unknown:
        raise ValueError(f"unsupported dynesty options: {sorted(unknown)}")
    constructor_options = {
        key: options[key] for key in _CONSTRUCTOR_OPTIONS if key in options
    }
    run_options = {key: options[key] for key in _RUN_OPTIONS if key in options}
    rng = np.random.default_rng(seed)

    started = time.perf_counter()
    sampler = dynesty.NestedSampler(
        target.log_likelihood,
        target.prior_transform,
        ndim=2,
        rstate=rng,
        **constructor_options,
    )
    sampler.run_nested(print_progress=False, **run_options)
    runtime_seconds = time.perf_counter() - started
    native_result = sampler.results

    samples = np.asarray(native_result.samples, dtype=float)
    log_posterior_weights = np.asarray(native_result.logwt, dtype=float) - float(
        native_result.logz[-1]
    )
    posterior_weights = normalized_weights(log_posterior_weights)
    summary = weighted_summary(samples, log_posterior_weights)
    ncall = int(np.sum(native_result.ncall))
    diagnostics = {
        "efficiency_percent": float(native_result.eff),
        "iterations": int(native_result.niter),
        "reported_likelihood_calls": ncall,
    }
    result = RunResult(
        run_id=run_id,
        method="dynesty",
        spectrum=target.spectrum,
        seed=seed,
        package_version=dynesty.__version__,
        configuration=options,
        log_evidence=float(native_result.logz[-1]),
        log_evidence_error=float(native_result.logzerr[-1]),
        zeta_mean=summary["zeta_mean"],
        delta_mean=summary["delta_mean"],
        runtime_seconds=runtime_seconds,
        n_likelihood_calls=target.n_likelihood_calls,
        likelihood_seconds=target.likelihood_seconds,
        n_posterior_samples=len(samples),
        diagnostics=diagnostics,
    )
    native_payload = {
        "samples": samples,
        "log_likelihood": np.asarray(native_result.logl, dtype=float),
        "posterior_weights": posterior_weights,
        "log_evidence_sequence": np.asarray(native_result.logz, dtype=float),
        "log_evidence_error_sequence": np.asarray(native_result.logzerr, dtype=float),
        "ncall_sequence": np.asarray(native_result.ncall, dtype=int),
    }
    return result, native_payload
