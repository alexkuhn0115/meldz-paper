"""Shared marginalized MELDz target, with no variance fitting or model selection."""

from dataclasses import dataclass, field, replace
import json
from pathlib import Path
import time
import numpy as np
import pandas as pd
from scipy.special import betaincinv
from scipy.stats import beta


class EvaluationBudgetExceeded(RuntimeError):
    pass


@dataclass
class MeldzTarget:
    spectrum: str
    zmin: float
    zmax: float
    zeta_shape1: float
    zeta_shape2: float
    delta_min: float
    delta_max: float
    sigma2: float
    likelihood_fn: object = field(repr=False)
    max_calls: int = 100000
    max_seconds: float = 1800.0
    n_likelihood_calls: int = 0
    likelihood_seconds: float = 0.0
    provenance: dict = field(default_factory=dict)
    started: float = field(default_factory=time.perf_counter)

    @classmethod
    def from_data(cls, data, sigma2, cdf_options=None, **limits):
        import meldz

        setup = meldz.build_jwst_setup(data)
        hp = setup.hyperparams
        y = data.flux.to_numpy(float)
        null = meldz.compute_null_model(y, hp, sigma2=sigma2, cov_case=1)
        context = meldz.make_alt_context(y, hp, null, sigma2)

        def likelihood(theta):
            return meldz.compute_alt_loge_point(
                y,
                hp,
                zeta=float(theta[0]),
                delta=float(theta[1]),
                null_model=null,
                sigma2=sigma2,
                alt_context=context,
                mvn_cdf_options=cdf_options,
            )["loge"]

        result = cls(
            str(data.object_id.iloc[0]),
            0.0,
            4.0,
            hp.a4,
            hp.b4,
            1.0,
            3.0,
            float(sigma2),
            likelihood,
            **limits,
        )
        result.hp, result.y = hp, y
        return result

    def prior_transform(self, unit):
        u = np.asarray(unit, dtype=float)
        if (
            u.shape != (2,)
            or not np.isfinite(u).all()
            or (u < 0).any()
            or (u > 1).any()
        ):
            raise ValueError("two unit coordinates in [0,1] required")
        return np.array(
            [
                self.zmin
                + (self.zmax - self.zmin)
                * betaincinv(self.zeta_shape1, self.zeta_shape2, u[0]),
                self.delta_min + (self.delta_max - self.delta_min) * u[1],
            ]
        )

    def log_prior(self, theta):
        z, d = np.asarray(theta, float)
        if not (self.zmin <= z <= self.zmax and self.delta_min <= d <= self.delta_max):
            return -np.inf
        return float(
            beta.logpdf(
                (z - self.zmin) / (self.zmax - self.zmin),
                self.zeta_shape1,
                self.zeta_shape2,
            )
            - np.log(self.zmax - self.zmin)
            - np.log(self.delta_max - self.delta_min)
        )

    def log_likelihood(self, theta):
        if (
            self.n_likelihood_calls >= self.max_calls
            or time.perf_counter() - self.started >= self.max_seconds
        ):
            raise EvaluationBudgetExceeded(
                "likelihood evaluation or elapsed-time budget reached"
            )
        theta = np.asarray(theta, float)
        if theta.shape != (2,) or not np.isfinite(theta).all():
            raise ValueError("invalid parameter pair")
        if not (
            self.zmin <= theta[0] <= self.zmax
            and self.delta_min <= theta[1] <= self.delta_max
        ):
            return -np.inf
        self.n_likelihood_calls += 1
        start = time.perf_counter()
        try:
            value = float(self.likelihood_fn(theta))
        finally:
            self.likelihood_seconds += time.perf_counter() - start
        return value if np.isfinite(value) else -np.inf

    def unit_log_likelihood(self, unit):
        return self.log_likelihood(self.prior_transform(unit))
