"""Sky matching keeps ambiguous and shared associations out of the clean sample."""
import unittest
import numpy as np
import pandas as pd
from helpers.matching import crossmatch_coordinates

class MatchingTests(unittest.TestCase):
    def test_ambiguity_shared_targets_and_ra_wrap(self):
        left = pd.DataFrame({'ra': [0., 10., 20., 20.00001, 30., 359.99998], 'dec': [0.]*6})
        right = pd.DataFrame({'ra': [0., 10., 10.00002, 20., .00002], 'dec': [0.]*5, 'id': list('abcde')})
        result = crossmatch_coordinates(left, right, right_id_column='id')
        self.assertEqual(result.match_candidate_count.tolist(), [2, 2, 1, 1, 0, 2])
        self.assertEqual(result.duplicate_target_assignment.tolist(), [True, False, True, True, False, True])
        self.assertFalse(result.clean_unique_match.any())
        self.assertAlmostEqual(result.match_separation_arcsec.iloc[-1], .072, places=7)

    def test_single_catalog_entry(self):
        left = pd.DataFrame({'ra': [10., 11.], 'dec': [2., 2.]}, index=[7, 9])
        right = pd.DataFrame({'ra': [10.], 'dec': [2.], 'id': ['a']})
        result = crossmatch_coordinates(left, right, right_id_column='id')
        self.assertEqual(result.clean_unique_match.tolist(), [True, False])
        self.assertEqual(result.matched_id.iloc[0], 'a')
        self.assertTrue(np.isnan(result.second_neighbor_separation_arcsec).all())
        self.assertEqual(result.index.tolist(), [7, 9])

if __name__ == '__main__':
    unittest.main()
