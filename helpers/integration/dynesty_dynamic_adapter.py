"""Evidence-focused dynamic Dynesty sampling of the same marginalized target."""

import time
import warnings
import dynesty
from dynesty.dynamicsampler import stopping_function
import numpy as np
from .results import RunResult
from .summaries import normalized_weights, weighted_summary


def run_dynamic(target, *, seed, run_id, options=None):
    """Allocate samples to evidence until the native error target is reached."""
    options, sampler_options, weights, stopping = _sampler_options(options)
    started = time.perf_counter()
    report_progress = _progress_reporter(started)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sampler = dynesty.DynamicNestedSampler(
            target.log_likelihood,
            target.prior_transform,
            ndim=getattr(target, "ndim", 2),
            rstate=np.random.default_rng(seed),
            **sampler_options,
        )
        sampler.run_nested(
            wt_kwargs=weights,
            stop_kwargs=stopping,
            print_progress=True,
            print_func=report_progress,
        )

    return _summarize_result(
        sampler.results,
        target,
        seed=seed,
        run_id=run_id,
        options=options,
        weights=weights,
        stopping=stopping,
        caught=caught,
        runtime=time.perf_counter() - started,
    )


# Supporting details: validation, occasional progress messages and saved output.
def _sampler_options(options):
    options = dict(options or {})
    constructor_keys = {"nlive", "bound", "sample"}
    unknown = set(options) - constructor_keys - {"wt_kwargs", "stop_kwargs"}
    if unknown:
        raise ValueError(f"Unsupported dynamic Dynesty options: {sorted(unknown)}")
    weights = dict(options.get("wt_kwargs", {"pfrac": 0.0}))
    stopping = dict(options.get("stop_kwargs", {"pfrac": 0.0, "evid_thresh": 0.05}))
    if weights.get("pfrac") != 0.0 or stopping.get("pfrac") != 0.0:
        raise ValueError("This comparison uses evidence-only allocation and stopping")
    if stopping.get("evid_thresh", 0.0) <= 0.0:
        raise ValueError("Positive log-evidence error target required")
    sampler = {key: options[key] for key in constructor_keys if key in options}
    return options, sampler, weights, stopping


def _progress_reporter(started):
    last_report = started

    def report_progress(results, niter, ncall, **kwargs):
        nonlocal last_report
        now = time.perf_counter()
        if now - last_report >= 60.0:
            print(
                f"Dynamic Dynesty: iterations={niter}, calls={ncall}, "
                f"elapsed={now-started:.0f}s",
                flush=True,
            )
            last_report = now

    return report_progress


def _summarize_result(
    native, target, *, seed, run_id, options, weights, stopping, caught, runtime
):
    met, stop_values = stopping_function(native, args=stopping, return_vals=True)
    log_weights = np.asarray(native.logwt) - native.logz[-1]
    samples = np.asarray(native.samples, dtype=float)
    summary = weighted_summary(samples, log_weights)
    result = RunResult(
        run_id=run_id,
        method="dynesty_dynamic",
        spectrum=target.spectrum,
        seed=seed,
        package_version=dynesty.__version__,
        configuration=options,
        status="complete" if met else "incomplete",
        error="" if met else "Native evidence-error target not reached",
        log_evidence=float(native.logz[-1]),
        log_evidence_error=float(native.logzerr[-1]),
        zeta_mean=summary["zeta_mean"],
        delta_mean=summary["delta_mean"],
        runtime_seconds=runtime,
        n_likelihood_calls=target.n_likelihood_calls,
        likelihood_seconds=target.likelihood_seconds,
        n_posterior_samples=len(samples),
        diagnostics={
            "native_return": "run_nested returned without native call/iteration/batch caps",
            "warnings": [str(w.message) for w in caught],
            "evidence_target_met": bool(met),
            "requested_logZ_standard_error": float(stopping["evid_thresh"]),
            "weight_options": weights,
            "stopping_options": stopping,
            "stopping_values": [float(v) for v in stop_values],
            "initial_live_points": int(native.batch_nlive[0]),
            "added_batches": int(len(native.batch_nlive) - 1),
            "effective_sample_size": summary["effective_sample_size"],
            "efficiency_percent": float(native.eff),
            "iterations": int(native.niter),
            "reported_likelihood_calls": int(np.sum(native.ncall)),
        },
    )
    payload = {
        "samples": samples,
        "posterior_weights": normalized_weights(log_weights),
        "log_likelihood": np.asarray(native.logl),
        "log_evidence_sequence": np.asarray(native.logz),
        "log_evidence_error_sequence": np.asarray(native.logzerr),
        "ncall_sequence": np.asarray(native.ncall),
        "samples_n": np.asarray(native.samples_n),
        "samples_batch": np.asarray(native.samples_batch),
        "batch_nlive": np.asarray(native.batch_nlive),
        "batch_logl_bounds": np.asarray(native.batch_logl_bounds),
    }
    return result, payload
