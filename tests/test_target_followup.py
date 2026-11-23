"""
Author: Alexander Rahman
Purpose: Check donor pairing, sparse expression summaries, ranking evidence and drug aliases.
Inputs: Synthetic tumor and adjacent lung counts, ranks and drug names.
Outputs: unittest pass/fail results.
"""

import importlib
from pathlib import Path
import sys
import unittest
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
normal = importlib.import_module("20_normal_lung_specificity")
rank = importlib.import_module("22_finalize_drug_shortlist")
curate = importlib.import_module("21_curate_drug_targets")


class TargetFollowupTests(unittest.TestCase):
    # Compute the reference expression using the full library size, including unlisted genes.
    def test_normalization_uses_entire_library_not_target_panel(self):
        meta = pd.DataFrame(
            {
                "study": ["s", "s"],
                "donor_id": ["d", "d"],
                "origin": ["tumor_primary"] * 2,
                "cell_type_major": ["T"] * 2,
            }
        )
        groups, arrays = normal.aggregate(
            meta,
            sparse.csr_matrix([[2, 0], [0, 2]]),
            np.array([100.0, 100.0]),
            ["A", "B"],
        )
        np.testing.assert_allclose(arrays["log2_cpm"], [[np.log2(10001), np.log2(10001)]])
        np.testing.assert_allclose(arrays["detection_fraction"], [[0.5, 0.5]])
        self.assertEqual(groups.iloc[0].shared_gene_library_total, 200)

    def test_pairs_align_by_donor_not_input_order(self):
        groups = pd.DataFrame(
            {
                "study": ["s"] * 4,
                "cell_type_major": ["T"] * 4,
                "cells": [5] * 4,
                "donor_id": ["b", "a", "a", "b"],
                "origin": [
                    "tumor_primary",
                    "normal_adjacent",
                    "tumor_primary",
                    "normal_adjacent",
                ],
            }
        )
        donors, ti, ni, diff = normal.matched_differences(
            groups, np.array([[20.0], [2.0], [5.0], [7.0]]), "s", "T"
        )
        self.assertEqual(dict(zip(donors, diff.ravel())), {"b": 13.0, "a": 3.0})

    def test_float32_input_detection_cannot_exceed_one(self):
        meta = pd.DataFrame(
            {
                "study": ["s"] * 52,
                "donor_id": ["d"] * 52,
                "origin": ["tumor_primary"] * 52,
                "cell_type_major": ["T"] * 52,
            }
        )
        _, arrays = normal.aggregate(
            meta,
            sparse.csr_matrix(np.ones((52, 1), dtype=np.float32)),
            np.full(52, 100.0),
            ["A"],
        )
        self.assertEqual(arrays["detection_fraction"][0, 0], 1.0)

    def test_missing_or_low_cell_normal_is_not_zero(self):
        groups = pd.DataFrame(
            {
                "study": ["s"] * 3,
                "cell_type_major": ["T"] * 3,
                "cells": [10, 10, 4],
                "donor_id": ["a", "b", "a"],
                "origin": ["tumor_primary", "tumor_primary", "normal_adjacent"],
            }
        )
        donors, ti, ni, diff = normal.matched_differences(
            groups, np.array([[5.0], [6.0], [1.0]]), "s", "T"
        )
        self.assertEqual(len(donors), 0)
        self.assertEqual(diff.shape, (0, 1))

    def test_cell_types_cannot_be_paired_with_each_other(self):
        groups = pd.DataFrame(
            {
                "study": ["s", "s"],
                "cell_type_major": ["T", "B"],
                "cells": [20, 20],
                "donor_id": ["a", "a"],
                "origin": ["tumor_primary", "normal_adjacent"],
            }
        )
        self.assertEqual(
            len(normal.matched_differences(groups, np.array([[5.0], [1.0]]), "s", "T")[0]),
            0,
        )

    def test_one_donor_has_no_bootstrap_precision_claim(self):
        self.assertTrue(all(np.isnan(x) for x in rank.bootstrap([4.0])))

    def test_leave_one_out_exposes_outlier_dependence(self):
        lo, hi, loo_min, loo_max = rank.bootstrap([1.0, 2.0, 100.0])
        self.assertEqual(loo_min, 1.5)
        self.assertEqual(loo_max, 51.0)
        self.assertLessEqual(lo, 2)
        self.assertGreaterEqual(hi, 2)

    def test_negative_and_missing_evidence_add_no_positive_support(self):
        self.assertEqual(rank.support(-2.0, 0.0, 10), 0.0)
        self.assertEqual(rank.support(np.nan, np.nan, 0), 0.0)
        self.assertAlmostEqual(rank.support(1.0, 1.0, 3), 0.25)

    def test_salt_alias_does_not_merge_distinct_agents(self):
        self.assertEqual(curate.canonical("PEXIDARTINIB HYDROCHLORIDE"), "PEXIDARTINIB")
        self.assertNotEqual(
            curate.canonical("GLEMBATUMUMAB"), curate.canonical("GLEMBATUMUMAB VEDOTIN")
        )


if __name__ == "__main__":
    unittest.main()
