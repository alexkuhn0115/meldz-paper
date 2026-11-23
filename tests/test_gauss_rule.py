"""Check the numerical meaning of the Gauss-Legendre nodes and weights."""

import unittest
import numpy as np
from helpers.integration.gauss import gauss_rule
from helpers.integration.target import MeldzTarget


def target():
    return MeldzTarget("test", 0.0, 4.0, 3.0, 3.0, 1.0, 3.0, 1.0, lambda point: 0.0)


class GaussRuleTests(unittest.TestCase):
    def test_pair_count_order_and_interior_nodes(self):
        points, _ = gauss_rule(target(), n_panels=2, n_z=3, n_delta=4)
        self.assertEqual(points.shape, (24, 2))
        self.assertEqual(len(np.unique(points[:, 0])), 6)
        self.assertEqual(len(np.unique(points[:, 1])), 4)
        self.assertTrue(np.all((points[:, 0] > 0) & (points[:, 0] < 4)))
        self.assertTrue(np.all((points[:, 1] > 1) & (points[:, 1] < 3)))
        np.testing.assert_array_equal(points[:4, 0], np.repeat(points[0, 0], 4))

    def test_integrates_normalized_prior_and_known_polynomial(self):
        points, log_mass = gauss_rule(target(), n_panels=2, n_z=4, n_delta=2)
        mass = np.exp(log_mass)
        self.assertAlmostEqual(mass.sum(), 1.0)
        # z=4*Beta(3,3) and delta=Uniform(1,3): E[z^2*delta]=64/7.
        self.assertAlmostEqual(np.dot(mass, points[:, 0] ** 2 * points[:, 1]), 64 / 7)

    def test_invalid_counts_are_rejected(self):
        for value in [True, 0, -1, 1.5, np.inf]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                gauss_rule(target(), n_panels=value, n_z=4, n_delta=2)


if __name__ == "__main__":
    unittest.main()
