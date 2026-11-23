"""Posterior weights and comparison records survive the readability refactor."""

from types import SimpleNamespace
import unittest
import numpy as np


class DynestyOutputTests(unittest.TestCase):
    def test_native_results_keep_evidence_weights_and_diagnostics(self):
        from helpers.integration.dynesty_adapter import (
            _summarize_result as summarize_dynesty,
        )

        native = SimpleNamespace(
            samples=np.array([[1.0, 2.0], [3.0, 4.0]]),
            logwt=np.log([0.2, 0.3]),
            logz=np.log([0.2, 0.5]),
            logzerr=np.array([0.3, 0.1]),
            ncall=np.array([2, 3]),
            eff=50.0,
            niter=2,
            logl=np.array([-2.0, -1.0]),
        )
        target = SimpleNamespace(
            spectrum="toy", n_likelihood_calls=5, likelihood_seconds=0.1
        )
        record, payload = summarize_dynesty(
            native,
            target,
            seed=101,
            run_id="check",
            options={"nlive": 30},
            package_version="test",
            runtime_seconds=1.5,
        )
        self.assertEqual(record.log_evidence, float(np.log(0.5)))
        self.assertEqual(record.log_evidence_error, 0.1)
        self.assertEqual(record.configuration, {"nlive": 30})
        self.assertEqual(record.n_likelihood_calls, 5)
        self.assertEqual(record.diagnostics["reported_likelihood_calls"], 5)
        self.assertAlmostEqual(record.zeta_mean, 2.2)
        self.assertAlmostEqual(record.delta_mean, 3.2)
        np.testing.assert_allclose(payload["posterior_weights"], [0.4, 0.6])
        self.assertEqual(
            set(payload),
            {
                "samples",
                "log_likelihood",
                "posterior_weights",
                "log_evidence_sequence",
                "log_evidence_error_sequence",
                "ncall_sequence",
            },
        )


if __name__ == "__main__":
    unittest.main()
