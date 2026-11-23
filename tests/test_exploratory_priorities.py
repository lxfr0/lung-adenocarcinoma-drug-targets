"""
Author: Alexander Rahman
Purpose: Check how exploratory marker summaries weight donors and handle missing measurements.
Inputs: Synthetic donor-level counts with unequal cell coverage.
Outputs: unittest pass/fail results.
"""

import importlib
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
explore = importlib.import_module("15_exploratory_priorities")


class ExploratorySummaryTests(unittest.TestCase):
    # The largest library belongs to the donor with the opposing effect.
    def test_high_coverage_donor_does_not_swamp_two_opposing_donors(self):
        table, valid = explore.summarize_markers(
            np.array([[1.0, 99.0], [1.0, 99.0], [9999.0, 1.0]]),
            np.array([[50.0, 50.0], [50.0, 50.0], [5000.0, 5000.0]]),
            np.array([10, 10, 10000]),
            np.array([10, 10, 10000]),
            np.array([0.9, 0.9]),
            np.array(["A", "B"]),
            np.array([False, False]),
            5,
        )
        self.assertTrue(valid.all())
        self.assertLess(table.loc[0, "median_log2cpm_difference"], 0)
        self.assertAlmostEqual(table.loc[0, "positive_donor_fraction"], 1 / 3)
        self.assertEqual(table.loc[0, "marker_score"], 0)

    def test_no_eligible_pairs_are_missing_not_zero(self):
        table, valid = explore.summarize_markers(
            np.array([[1.0, 2.0]]),
            np.array([[3.0, 4.0]]),
            np.array([1]),
            np.array([8]),
            np.array([0.5, 0.5]),
            np.array(["A", "B"]),
            np.array([False, False]),
            5,
        )
        self.assertFalse(valid.any())
        self.assertTrue(table.median_log2cpm_difference.isna().all())
        self.assertTrue(table.marker_score.isna().all())


if __name__ == "__main__":
    unittest.main()
