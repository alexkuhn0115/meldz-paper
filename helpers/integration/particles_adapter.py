"""Adaptive-tempering SMC with Particles, using the marginalized likelihood."""

import time
import numpy as np
import particles
from particles import distributions as dists
from particles import smc_samplers as ssp
from .results import RunResult
from .summaries import weighted_summary
from .target import MeldzTarget


def run_particles(target, *, seed, run_id, options=None):
    """Build the tempering model, run SMC and record the weighted particles."""
    options, smc_options, tempering_options = _sampler_options(options)
    model = _UnitCubeModel(target)
    fk = ssp.AdaptiveTempering(model=model, **tempering_options)
    random_state = np.random.get_state()
    np.random.seed(seed)
    try:
        started = time.perf_counter()
        algorithm = particles.SMC(fk=fk, verbose=False, **smc_options)
        algorithm.run()
        runtime_seconds = time.perf_counter() - started
    finally:
        np.random.set_state(random_state)

    return _summarize_result(
        algorithm,
        target,
        seed=seed,
        run_id=run_id,
        options=options,
        runtime_seconds=runtime_seconds,
    )


# Supporting details: prior coordinates, option validation and saved output.
class _UnitCubeModel(ssp.StaticModel):
    def __init__(self, target: MeldzTarget):
        prior = dists.StructDist(
            {"u_zeta": dists.Uniform(), "u_delta": dists.Uniform()}
        )
        super().__init__(data=np.array([0.0]), prior=prior)
        self.target = target

    def logpyt(self, theta, t):
        unit = np.column_stack([theta["u_zeta"], theta["u_delta"]])
        values = np.full(unit.shape[0], -np.inf)
        inside = np.all((unit >= 0.0) & (unit <= 1.0), axis=1)
        values[inside] = [self.target.unit_log_likelihood(row) for row in unit[inside]]
        return values


def _sampler_options(options):
    options = dict(options or {})
    smc_keys = {"N", "qmc", "resampling", "smc_ESSrmin"}
    tempering_keys = {"wastefree", "len_chain", "tempering_ESSrmin", "max_iter"}
    unknown = set(options).difference(smc_keys | tempering_keys)
    if unknown:
        raise ValueError(f"unsupported particles options: {sorted(unknown)}")
    smc_options = {
        key: options[key] for key in ("N", "qmc", "resampling") if key in options
    }
    if "smc_ESSrmin" in options:
        smc_options["ESSrmin"] = options["smc_ESSrmin"]
    tempering_options = {
        key: options[key]
        for key in ("wastefree", "len_chain", "max_iter")
        if key in options
    }
    if "tempering_ESSrmin" in options:
        tempering_options["ESSrmin"] = options["tempering_ESSrmin"]

    return options, smc_options, tempering_options


def _summarize_result(algorithm, target, *, seed, run_id, options, runtime_seconds):
    unit_samples = np.column_stack(
        [algorithm.X.theta["u_zeta"], algorithm.X.theta["u_delta"]]
    )
    samples = np.array([target.prior_transform(row) for row in unit_samples])
    posterior_weights = np.asarray(algorithm.W, dtype=float)
    posterior_weights = posterior_weights / np.sum(posterior_weights)
    log_weights = np.full(posterior_weights.shape, -np.inf)
    positive = posterior_weights > 0.0
    log_weights[positive] = np.log(posterior_weights[positive])
    summary = weighted_summary(samples, log_weights)

    exponents = np.asarray(algorithm.X.shared["exponents"], dtype=float)
    ess_history = np.asarray(algorithm.summaries.ESSs, dtype=float)
    resampling_flags = np.asarray(algorithm.summaries.rs_flags, dtype=bool)
    diagnostics = {
        "effective_sample_size": summary["effective_sample_size"],
        "tempering_stages": int(len(exponents) - 1),
        "resampling_count": int(np.sum(resampling_flags)),
        "final_exponent": float(exponents[-1]),
    }
    result = RunResult(
        run_id=run_id,
        method="particles",
        spectrum=target.spectrum,
        seed=seed,
        package_version=getattr(particles, "__version__", "unknown"),
        configuration=options,
        log_evidence=float(algorithm.logLt),
        zeta_mean=summary["zeta_mean"],
        delta_mean=summary["delta_mean"],
        runtime_seconds=runtime_seconds,
        n_likelihood_calls=target.n_likelihood_calls,
        likelihood_seconds=target.likelihood_seconds,
        n_posterior_samples=len(samples),
        diagnostics=diagnostics,
    )
    native_payload = {
        "unit_samples": unit_samples,
        "samples": samples,
        "posterior_weights": posterior_weights,
        "tempering_exponents": exponents,
        "ess_history": ess_history,
        "resampling_flags": resampling_flags,
        "path_sampling_sequence": np.asarray(
            algorithm.X.shared.get("path_sampling", []), dtype=float
        ),
    }
    return result, native_payload
