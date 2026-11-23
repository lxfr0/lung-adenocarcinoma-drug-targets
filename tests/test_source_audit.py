"""
Author: Alexander Rahman
Purpose: Check whether count audits recognize integer, normalized and invalid values.
Inputs: Temporary HDF5 datasets containing small numerical examples.
Outputs: unittest pass/fail results.
"""

import importlib
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
audit = importlib.import_module("01_source_audit")


class CountAuditTests(unittest.TestCase):
    # Exercise the HDF5 reader with each kind of count-like and invalid input.
    def check(self, values):
        with tempfile.TemporaryDirectory() as temp:
            with h5py.File(Path(temp) / "values.h5", "w") as f:
                return audit.scan_values(f.create_dataset("X", data=np.array(values)))

    def test_integer_float_storage_is_accepted(self):
        self.assertTrue(self.check([0.0, 2.0, 1000.0])["all_nonnegative_integer_like"])

    def test_normalized_values_are_rejected(self):
        self.assertFalse(self.check([0.0, 0.6931, 1.0986])["all_nonnegative_integer_like"])

    def test_negative_or_nonfinite_counts_are_rejected(self):
        for values in [[0, -1], [0, float("nan")], [0, float("inf")]]:
            self.assertFalse(self.check(values)["all_nonnegative_integer_like"])


if __name__ == "__main__":
    unittest.main()
