"""
Author: Alexander Rahman
Purpose: Check multiplicity correction and transfer to fixed cell-state centroids.
Inputs: Synthetic P values, cells, centroids and distance thresholds.
Outputs: unittest pass/fail results.
"""

import importlib
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
rep = importlib.import_module("13_frozen_state_replication")


class ReplicationTests(unittest.TestCase):
    # Use an independent Benjamini–Hochberg implementation as the numerical reference.
    def test_bh_matches_independent_scipy_implementation(self):
        values = np.array([0.2, 0.001, 1, 0.04, 0.001, 0.07, 1, 0])
        np.testing.assert_allclose(rep.bh(values), false_discovery_control(values), atol=1e-14)

    def test_transfer_rejects_distant_cells_without_moving_centroids(self):
        model = {
            "mean": np.array([0.0, 0.0]),
            "sd": np.array([1.0, 1.0]),
            "classes": np.array(["a", "b"]),
            "centroids": np.array([[0.0, 0.0], [5.0, 5.0]]),
            "radius": np.array([0.1, 0.1]),
        }
        before = model["centroids"].copy()
        labels, d = rep.assign(np.array([[0.0, 0.1], [5.0, 5.1], [100.0, 100.0]]), model)
        self.assertEqual(labels.tolist(), ["a", "b", "unassigned_distance"])
        np.testing.assert_array_equal(before, model["centroids"])
        self.assertTrue(np.isfinite(d).all())


if __name__ == "__main__":
    unittest.main()
