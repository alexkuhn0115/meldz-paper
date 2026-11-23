"""Conditional MZ comparisons integrating the same proper log-variance prior."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time
import numpy as np
import pandas as pd
from scipy.special import roots_legendre, logsumexp
import meldz
from .common import write_json, read_json
from .primary import load_fit
from .integration.target import MeldzTarget
from .integration.grid import grid_rule
from .integration.gauss import gauss_rule

LOWER, UPPER = 1e-4, 1e4


def variance_rule(center, nodes=48):
    """Full log-prior support, with finer panels near the plug-in variance."""
    if nodes < 12 or nodes % 12:
        raise ValueError("Use a multiple of 12 nodes (48 or 96 for the paper checks)")
    center = np.clip(float(center), LOWER, UPPER)
    offsets = np.array([-4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 4])
    edges = np.unique(
        np.clip(
            np.r_[np.log(LOWER), np.log(center) + offsets, np.log(UPPER)],
            np.log(LOWER),
            np.log(UPPER),
        )
    )
    x, w = roots_legendre(nodes // 12)
    values = []
    weights = []
    for a, b in zip(edges[:-1], edges[1:]):
        values.extend(np.exp((a + b) / 2 + (b - a) * x / 2))
        weights.extend(w * (b - a) / (2 * np.log(UPPER / LOWER)))
    return np.array(values), np.array(weights)


def _variance_node(job):
    data, variance, method, config = job
    target = MeldzTarget.from_data(
        data, variance, config["mvn_cdf"], max_calls=4000000, max_seconds=21600.0
    )
    if method == "grid":
        points, log_mass = grid_rule(target, dz=config["redshift_step"], n_delta=5)
        n_delta = 5
        z_volume = np.full(len(points) // n_delta, config["redshift_step"])
    else:
        points, log_mass = gauss_rule(target, n_panels=1000, n_z=4, n_delta=16)
        n_delta = 16
        _, w = roots_legendre(4)
        z_volume = np.tile(w * 4 / (2 * 1000), 1000)
    logl = np.array([target.log_likelihood(point) for point in points])
    terms = logl + log_mass
    logz = float(logsumexp(terms))
    mass = np.exp(terms - logz).reshape(-1, n_delta).sum(axis=1)
    return points[::n_delta, 0], z_volume, logz, mass, target.n_likelihood_calls


class VarianceTarget:
    def __init__(self, fixed, cdf_options):
        self.fixed = fixed
        self.options = cdf_options
        self.calls = 0
        self.last = None
        self.null = None
        self.context = None

    def prior_transform(self, unit):
        z, delta = self.fixed.prior_transform(np.asarray(unit)[:2])
        return np.array(
            [z, delta, np.exp(np.log(LOWER) + unit[2] * np.log(UPPER / LOWER))]
        )

    def log_likelihood(self, theta):
        z, delta, variance = map(float, theta)
        if self.calls >= 4000000:
            raise RuntimeError("Variance sampler likelihood budget exhausted")
        self.calls += 1
        if variance != self.last:
            self.null = meldz.compute_null_model(
                self.fixed.y, self.fixed.hp, sigma2=variance, cov_case=1
            )
            self.context = meldz.make_alt_context(
                self.fixed.y, self.fixed.hp, self.null, variance
            )
            self.last = variance
        return meldz.compute_alt_loge_point(
            self.fixed.y,
            self.fixed.hp,
            zeta=z,
            delta=delta,
            null_model=self.null,
            sigma2=variance,
            alt_context=self.context,
            mvn_cdf_options=self.options,
        )["loge"]


def variance_integration(
    data, primary, output, config, nodes=48, workers=8, method="grid", seed=101
):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    primary_fit = load_fit(primary)
    started = time.perf_counter()
    if method == "dynesty":
        import dynesty

        fixed = MeldzTarget.from_data(data, primary_fit["sigma2"], config["mvn_cdf"])
        target = VarianceTarget(fixed, config["mvn_cdf"])
        sampler = dynesty.NestedSampler(
            target.log_likelihood,
            target.prior_transform,
            ndim=3,
            nlive=500,
            rstate=np.random.default_rng(seed),
        )
        sampler.run_nested(dlogz=0.5, print_progress=False)
        native = sampler.results
        weights = np.exp(native.logwt - logsumexp(native.logwt))
        np.savez_compressed(
            output / "posterior_3d.npz",
            samples=native.samples,
            posterior_weights=weights,
        )
        write_json(
            output / "summary.json",
            {
                "object_id": str(data.object_id.iloc[0]),
                "calculation": "dynesty",
                "seed": seed,
                "log_evidence": float(native.logz[-1]),
                "log_evidence_error": float(native.logzerr[-1]),
                "runtime_seconds": time.perf_counter() - started,
                "n_likelihood_calls": target.calls,
                "hpd_width": None,
                "conditional_on": "MZ",
                "prior": "log-uniform variance 1e-4 to 1e4",
            },
        )
        return
    if method not in ("grid", "fine_gauss"):
        raise ValueError("Unknown variance-integration method")
    variances, prior_weights = variance_rule(primary_fit["sigma2"], nodes)
    jobs = [(data, float(variance), method, config) for variance in variances]
    if workers == 1:
        answers = list(map(_variance_node, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            answers = list(pool.map(_variance_node, jobs))
    z, volumes = answers[0][:2]
    terms = np.array([answer[2] for answer in answers]) + np.log(prior_weights)
    logz = float(logsumexp(terms))
    weights = np.exp(terms - logz)
    native_mass = weights @ np.array([answer[3] for answer in answers])
    step = config["redshift_step"] if method == "grid" else 0.00025
    grid = np.arange(1, round(4 / step)) * step
    if method == "grid":
        probability = native_mass
    else:
        density = native_mass / volumes
        probability = (
            np.interp(grid, np.r_[0.0, z, 4.0], np.r_[0.0, density, 0.0]) * step
        )
        probability /= probability.sum()
    pd.DataFrame({"zeta": grid, "post_weight": probability}).to_csv(
        output / "posterior.csv", index=False
    )
    np.savez_compressed(
        output / "variance_posterior.npz",
        variance_nodes=variances,
        prior_weights=prior_weights,
        posterior_weights=weights,
        native_z=z,
        native_z_mass=native_mass,
    )
    rows = []
    for mass in config["hpd_levels"]:
        hpd = meldz.hpd_grid_multimodal(
            grid, probability, cred_mass=mass, cell_width=step
        )
        hpd.to_csv(output / f"hpd_{mass:.8f}.csv", index=False)
        rows.append(
            {
                "mass": mass,
                "width": float((hpd.upper - hpd.lower).sum()),
                "components": len(hpd),
            }
        )
    pd.DataFrame(rows).to_csv(output / "hpd_summary.csv", index=False)
    write_json(
        output / "summary.json",
        {
            "object_id": str(data.object_id.iloc[0]),
            "calculation": method,
            "log_evidence": logz,
            "runtime_seconds": time.perf_counter() - started,
            "n_likelihood_calls": sum(answer[4] for answer in answers),
            "workers": workers,
            "variance_nodes": len(variances),
            "prior": "log-uniform variance 1e-4 to 1e4",
            "conditional_on": "MZ",
            "detection_comparison": False,
        },
    )
