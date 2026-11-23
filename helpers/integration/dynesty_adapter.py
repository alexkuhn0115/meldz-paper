"""Static Dynesty sampling of the marginalized redshift/width likelihood."""

import time
import numpy as np
from .results import RunResult
from .summaries import normalized_weights, weighted_summary


def run_dynesty(target, *, seed, run_id, options=None):
    """Run Dynesty, then record its evidence and weighted posterior."""
    import dynesty

    options, sampler_options, stopping_options = _sampler_options(options)
    started = time.perf_counter()

    # Only redshift and line width remain after analytic marginalization.
    sampler = dynesty.NestedSampler(
        target.log_likelihood,
        target.prior_transform,
        ndim=2,
        rstate=np.random.default_rng(seed),
        **sampler_options,
    )
    sampler.run_nested(print_progress=False, **stopping_options)

    return _summarize_result(
        sampler.results,
        target,
        seed=seed,
        run_id=run_id,
        options=options,
        package_version=dynesty.__version__,
        runtime_seconds=time.perf_counter() - started,
    )


# Supporting details: option validation and comparison-table bookkeeping.
def _sampler_options(options):
    options = dict(options or {})
    sampler_keys = {"nlive", "bound", "sample"}
    unknown = set(options) - sampler_keys - {"dlogz"}
    if unknown:
        raise ValueError(f"unsupported dynesty options: {sorted(unknown)}")
    # Leave unspecified settings at Dynesty defaults. The shared target raises
    # on budget exhaustion so a truncated run is not recorded as complete.
    sampler = {key: options[key] for key in sampler_keys if key in options}
    stopping = {"dlogz": options["dlogz"]} if "dlogz" in options else {}
    return options, sampler, stopping


def _summarize_result(
    native_result, target, *, seed, run_id, options, package_version, runtime_seconds
):
    """Translate native results into the shared table and saved-array formats."""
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
        package_version=package_version,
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
