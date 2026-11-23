"""The public workflow is eight directly runnable scripts, not a dispatcher."""

from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = [
    "01_prepare_data.py",
    "02_fit_models.py",
    "03_compare_methods.py",
    "04_run_simulations.py",
    "05_check_sensitivity.py",
    "06_predictive_checks.py",
    "07_computational_comparisons.py",
    "08_make_tables_and_figures.py",
]


class NumberedScriptsTests(unittest.TestCase):
    def test_each_analysis_has_a_direct_safe_help_command(self):
        for name in SCRIPTS:
            with self.subTest(script=name):
                result = subprocess.run(
                    [sys.executable, str(ROOT / "scripts" / name), "--help"],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("usage:", result.stdout)

    def test_shared_settings_are_available_without_reading_configuration_files(self):
        import settings

        self.assertEqual(
            settings.ANALYSIS["model_priors"],
            {"MB": 0.7, "MF": 0.1, "MD": 0.1, "MZ": 0.1},
        )
        self.assertEqual(settings.ANALYSIS["redshift_step"], 0.001)


if __name__ == "__main__":
    unittest.main()
