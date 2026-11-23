"""
Author: Alexander Rahman
Purpose: Check receptor-complex expression, donor contrasts and group normalization.
Inputs: Synthetic sparse counts, membership matrices and donor groups.
Outputs: unittest pass/fail results.
"""

import importlib
import sys
from pathlib import Path
import unittest
import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
annotation = importlib.import_module("16_annotate_states")
signaling = importlib.import_module("17_donor_signaling")
target = importlib.import_module("18_target_prioritization")


class BiologyTests(unittest.TestCase):
    # A receptor complex requires both subunits in the same cell.
    def test_separate_cells_do_not_create_a_receptor_complex(self):
        m, d = signaling.joint_complex(np.array([[3.0, 0.0], [0.0, 4.0], [2.0, 5.0]]))
        np.testing.assert_array_equal(m, [0.0, 0.0, 2.0])
        np.testing.assert_array_equal(d, [0.0, 0.0, 1.0])

    def test_missing_donor_pair_is_not_zero_signaling(self):
        x = np.array([[[np.nan, 0.0], [2.0, 0.0]], [[np.nan, 0.0], [4.0, 0.0]]])
        median, _, _, n, positive = signaling.summarize_scores(x)
        self.assertTrue(np.isnan(median[0, 0]))
        self.assertEqual(median[0, 1], 0.0)
        self.assertEqual(n[0, 0], 0)
        self.assertEqual(n[0, 1], 2)
        self.assertEqual(positive[0, 1], 0)

    def test_comparator_excludes_state_counts(self):
        difference, valid = target.donor_contrast(
            np.array([[10.0, 90.0]]),
            np.array([[100.0, 100.0]]),
            np.array([100.0]),
            np.array([200.0]),
            np.array([5]),
            np.array([10]),
            5,
        )
        self.assertTrue(valid[0])
        self.assertLess(difference[0, 0], 0)
        self.assertGreater(difference[0, 1], 0)
        self.assertAlmostEqual(difference[0, 0], -difference[0, 1])

    def test_group_normalization_uses_full_library_and_preserves_missing(self):
        counts = sparse.csr_matrix([[10.0, 0.0], [0.0, 5.0]])
        membership = sparse.csr_matrix([[1.0, 1.0], [0.0, 0.0]])
        raw, mean, fraction, _, _ = annotation.aggregate(
            counts, np.array([100.0, 50.0]), membership, np.array([2, 0])
        )
        np.testing.assert_allclose(mean[0], [np.log1p(1000) / 2, np.log1p(1000) / 2])
        np.testing.assert_allclose(fraction[0], [0.5, 0.5])
        self.assertTrue(np.isnan(mean[1]).all())


if __name__ == "__main__":
    unittest.main()
