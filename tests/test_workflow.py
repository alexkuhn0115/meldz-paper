import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from paper.common import cohort, configuration, complete, read_json
from paper.primary import fit_one, load_fit
from paper.sensitivity import reweight
from paper.reports import wilson
from paper.simulation_noise import generate_case


def spectrum():
    return pd.concat(
        [
            pd.DataFrame(
                {
                    "object_id": "00004",
                    "filter": f,
                    "wavelength": np.linspace(a, b, n),
                    "flux": 0.0,
                    "err": 1.0,
                }
            )
            for f, a, b, n in [
                ("F115W", 1.014, 1.28, 20),
                ("F150W", 1.331, 1.67, 24),
                ("F200W", 1.752, 2.239, 30),
            ]
        ],
        ignore_index=True,
    )


class WorkflowTests(unittest.TestCase):
    def test_study_manifest_has_final_cohort(self):
        data = cohort()
        self.assertEqual(len(data), 3392)
        self.assertEqual(int(data.expert_selected.sum()), 279)
        self.assertEqual(data.object_id.nunique(), 3392)
        self.assertEqual(data.object_id.iloc[0], "00004")

    def test_fit_resume_and_reweight_use_one_self_contained_format(self):
        config = configuration()
        config.update(redshift_step=0.5, feature_step=0.1, workers=1)
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name) / "fit"
            record = fit_one(spectrum(), folder, config, sigma2=1.0)
            self.assertEqual(
                set(record["model_probabilities"]), {"MB", "MF", "MD", "MZ"}
            )
            self.assertTrue(complete(folder))
            self.assertEqual(load_fit(folder)["zeta_posterior"].shape[0], 7)
            repeated = fit_one(spectrum(), folder, config, sigma2=1.0)
            self.assertEqual(record, repeated)
            reweight(folder, Path(name) / "reweighted")
            priors = pd.read_csv(Path(name) / "reweighted/model_priors.csv")
            self.assertTrue(
                np.allclose(priors[["MB", "MF", "MD", "MZ"]].sum(axis=1), 1)
            )
            changed = spectrum()
            changed.loc[0, "flux"] = 1.0
            with self.assertRaisesRegex(ValueError, "Different inputs"):
                fit_one(changed, folder, config, sigma2=1.0)
            (folder / "posterior.csv").write_text("corrupt")
            with self.assertRaisesRegex(ValueError, "changed result"):
                complete(folder)

    def test_paired_departures_preserve_noise_and_seed(self):
        data = spectrum()
        bank = {
            "wavelength": data.wavelength.to_numpy(),
            "filter": data["filter"].to_numpy(),
            "err": data.err.to_numpy(),
            "mean": np.ones(len(data)),
            "continuum": np.zeros(len(data)),
            "delta": 2.0,
        }
        values, _ = generate_case(bank, "MZ", 27)
        other, _ = generate_case(bank, "MZ", 27)
        for setting in values:
            np.testing.assert_array_equal(
                values[setting]["flux"], other[setting]["flux"]
            )
        np.testing.assert_array_equal(
            values["baseline"]["noise"], values["stray"]["noise"]
        )

    def test_zero_event_interval_is_not_zero_width(self):
        lo, hi = wilson(0, 548)
        self.assertAlmostEqual(lo, 0.0)
        self.assertGreater(hi, 0.0)


class IntegrationContractTests(unittest.TestCase):
    def test_grid_options_override_defaults(self):
        from paper.benchmark import integration

        config = configuration()
        config.update(redshift_step=0.5, feature_step=0.1, workers=1)
        with tempfile.TemporaryDirectory() as directory:
            primary = Path(directory) / "primary"
            fit_one(spectrum(), primary, config, sigma2=1.0)
            output = Path(directory) / "integration"
            integration(
                spectrum(),
                primary,
                output,
                "grid",
                config,
                options={"dz": 0.5, "n_delta": 2},
            )
            result = pd.read_csv(output / "summary.csv").iloc[0]
            self.assertEqual(result.n_likelihood_calls, 14)


class CliContractTests(unittest.TestCase):
    def test_prior_and_illustration_commands_do_not_require_fitted_results(self):
        from paper.__main__ import main

        with tempfile.TemporaryDirectory() as directory:
            for command in ["prior-profiles", "illustration"]:
                with (
                    self.subTest(command=command),
                    self.assertRaises(FileNotFoundError),
                ):
                    main(
                        [
                            command,
                            "--prepared",
                            directory,
                            "--output",
                            directory,
                            "--objects",
                            "02169",
                        ]
                    )

    def test_external_matches_preserve_shared_target_and_independence_screen(self):
        from paper.external import match

        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            pd.DataFrame(
                {
                    "object_id": ["a", "b", "c", "d"],
                    "ra": [0.0, 0.00005, 1.0, 2.0],
                    "dec": 0.0,
                }
            ).to_csv(directory / "targets.csv", index=False)
            pd.DataFrame(
                {
                    "catalog_id": ["one", "two", "three"],
                    "ra": [0.000025, 1.0, 2.0],
                    "dec": 0.0,
                    "z_spec": 1.0,
                    "reliable": True,
                    "independent": True,
                    "source": ["FMOS", "DESI", "NIRISS"],
                }
            ).to_csv(directory / "catalog.csv", index=False)
            match(
                directory / "targets.csv",
                directory / "catalog.csv",
                directory / "matches.csv",
            )
            result = pd.read_csv(directory / "matches.csv").set_index("object_id")
            self.assertFalse(result.loc["a", "evaluable"])
            self.assertFalse(result.loc["b", "evaluable"])
            self.assertTrue(result.loc["c", "evaluable"])
            self.assertFalse(result.loc["d", "evaluable"])


class SimulationScopeTests(unittest.TestCase):
    def test_generation_cannot_truncate_existing_case_registry(self):
        from paper.simulations import generate

        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            prepared = directory / "prepared"
            prepared.mkdir()
            data = spectrum()
            data["object_id"] = "02896"
            data.to_csv(prepared / "02896.csv", index=False)
            output = directory / "simulations"
            generate(prepared, output, configuration(), ["02896"])
            before = (output / "cases.csv").read_bytes()
            with self.assertRaisesRegex(ValueError, "empty output"):
                generate(prepared, output, configuration(), ["02896"])
            self.assertEqual(before, (output / "cases.csv").read_bytes())

    def test_non_source_object_is_not_an_empty_successful_study(self):
        from paper.simulations import generate

        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "simulation source"):
                generate(directory, Path(directory) / "out", configuration(), ["00005"])


class VarianceRuleTests(unittest.TestCase):
    def test_log_variance_rule_covers_proper_prior(self):
        from paper.variance import variance_rule, LOWER, UPPER

        for center in [LOWER, 0.5, UPPER]:
            for nodes in [48, 96]:
                points, weights = variance_rule(center, nodes)
                self.assertTrue(np.all((points > LOWER) & (points < UPPER)))
                self.assertTrue(np.all(weights > 0))
                self.assertAlmostEqual(weights.sum(), 1.0)
                self.assertAlmostEqual(np.dot(np.log(points), weights), 0.0, places=10)

    def test_variance_integration_exports_normalized_redshift_posterior(self):
        from paper.variance import variance_integration

        config = configuration()
        config.update(redshift_step=0.5, feature_step=0.1, workers=1)
        with tempfile.TemporaryDirectory() as directory:
            primary = Path(directory) / "primary"
            fit_one(spectrum(), primary, config, sigma2=1.0)
            output = Path(directory) / "variance"
            variance_integration(
                spectrum(), primary, output, config, nodes=12, workers=1
            )
            values = pd.read_csv(output / "posterior.csv")
            self.assertAlmostEqual(values.post_weight.sum(), 1.0)
            self.assertTrue(
                np.isfinite(read_json(output / "summary.json")["log_evidence"])
            )


class RepositoryContractTests(unittest.TestCase):
    def test_owned_python_files_parse(self):
        import ast
        from paper.common import ROOT

        for folder in ["paper", "scripts", "tests"]:
            for path in (ROOT / folder).rglob("*.py"):
                if "vendor" not in path.parts:
                    with self.subTest(path=str(path.relative_to(ROOT))):
                        ast.parse(path.read_text(), filename=str(path))

    def test_declared_panels_and_benchmark_methods(self):
        from paper.common import ROOT

        sources = pd.read_csv(ROOT / "data/simulation_sources.csv", dtype=str)
        panel = pd.read_csv(ROOT / "data/timing_panel.csv", dtype=str)
        self.assertEqual(sources.object_id.nunique(), 274)
        self.assertEqual(panel.object_id.nunique(), 20)
        self.assertTrue(set(sources.object_id).issubset(set(cohort().object_id)))
        self.assertTrue(set(panel.object_id).issubset(set(cohort().object_id)))
        matrix = read_json(ROOT / "config/benchmarks.json")
        self.assertEqual(
            {v["method"] for v in matrix.values()},
            {"grid", "gauss", "dynesty", "dynesty_dynamic", "particles"},
        )


if __name__ == "__main__":
    unittest.main()
