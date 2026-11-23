"""Checks for meaningful failures found during review of the simpler workflow."""

import os
from pathlib import Path
import tempfile
import unittest
import pandas as pd
from test_workflow import spectrum
from helpers.common import configuration, write_json, read_json


class ReviewFixTests(unittest.TestCase):
    def test_cwt_nondetection_does_not_require_a_curve_or_numeric_redshift(self):
        from helpers.figures import plot_automated_fit
        import matplotlib.pyplot as plt

        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            write_json(folder / "summary.json", {"detected": False, "z_map": None})
            fig, ax = plt.subplots()
            plot_automated_fit(ax, spectrum(), folder, "cwt")
            self.assertIn("No CWT-LS detection", ax.get_title())
            plt.close(fig)

    def test_subset_runtime_panel_is_marked_partial(self):
        from helpers.study_coverage import computational_coverage

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            timing = root / "timing"
            timing.mkdir()
            for method in ["meldz", "template", "cwt"]:
                pd.DataFrame([{"object_id": "00004", "fit_seconds": 1.0}]).to_csv(
                    timing / (method + "_timings.csv"), index=False
                )
            rows = computational_coverage(
                root / "benchmarks", root / "variance", timing
            )
            timing_rows = rows[rows.study == "timing"]
            self.assertEqual(len(timing_rows), 3)
            self.assertFalse(timing_rows.complete.any())

    def test_integration_memory_is_measured_in_a_fresh_process(self):
        from helpers.primary import fit_one
        from helpers.benchmark import integration_fresh_process

        cfg = configuration()
        cfg.update(redshift_step=0.5, feature_step=0.1, workers=1)
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fit_one(spectrum(), directory / "primary", cfg, sigma2=1.0)
            integration_fresh_process(
                spectrum(),
                directory / "primary",
                directory / "integration",
                "grid",
                cfg,
                options={"dz": 0.5, "n_delta": 2},
            )
            resources = read_json(directory / "integration/resources.json")
            self.assertNotEqual(resources["process_id"], os.getpid())
            self.assertEqual(
                pd.read_csv(
                    directory / "integration/summary.csv"
                ).n_likelihood_calls.iloc[0],
                14,
            )


if __name__ == "__main__":
    unittest.main()
