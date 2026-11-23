"""Clarify fitter width units without changing its numerical inputs."""

import unittest
from unittest.mock import Mock
import numpy as np
from helpers.competitors import cwt_run, passage_surrogate


class CwtWidthTests(unittest.TestCase):
    def test_initial_fwhm_preserves_previous_fitter_inputs(self):
        config = passage_surrogate.load_fitter_config()
        expected_size = 4.0 / 2.0
        expected_fwhm = 2.35 * expected_size * config["dispersion_red"]
        size, fwhm = passage_surrogate.fitter_width_inputs(
            cwt_run.INITIAL_FIT_FWHM_PIX, config["dispersion_red"]
        )
        self.assertEqual(size, expected_size)
        self.assertEqual(fwhm, expected_fwhm)
        for key in ["min_fwhm_scl", "max_fwhm_scl"]:
            self.assertEqual(config[key] * fwhm, config[key] * expected_fwhm)

    def test_attempt_fit_passes_explicit_fwhm_keyword(self):
        callback = Mock(side_effect=RuntimeError("stop before optimization"))
        spectrum = passage_surrogate.Spectrum(
            np.array([10000.0, 10001.0]), np.zeros(2), np.ones(2)
        )
        row = cwt_run.attempt_fit(
            dict(
                object_id="test",
                hypothesis_id="test-h0",
                z_initial=1.0,
                provenance="[]",
            ),
            spectrum,
            callback,
        )
        self.assertEqual(callback.call_args.kwargs["initial_fwhm_pix"], 4.7)
        self.assertEqual(row["initial_fwhm_pix"], 4.7)
        self.assertFalse(hasattr(cwt_run, "FIXED_CWT_WIDTH"))


if __name__ == "__main__":
    unittest.main()
