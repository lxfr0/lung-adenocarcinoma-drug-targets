"""
Author: Alexander Rahman
Purpose: Check sparse count extraction for disjoint cell selections.
Inputs: A temporary HDF5 matrix with one empty row.
Outputs: unittest pass/fail results.
"""

import importlib
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
prep = importlib.import_module("03_prepare_discovery")


class SelectedRowsTests(unittest.TestCase):
    # Compare the on-disk selection with direct SciPy indexing, including the empty row.
    def test_disjoint_rows_preserve_order_values_and_empty_row(self):
        x = sparse.csr_matrix([[1, 0, 3], [0, 9, 0], [0, 0, 0], [4, 0, 5], [0, 2, 0]])
        with tempfile.TemporaryDirectory() as tmp:
            with h5py.File(Path(tmp) / "counts.h5", "w") as f:
                g = f.create_group("X")
                g.attrs["encoding-type"] = "csr_matrix"
                g.attrs["shape"] = x.shape
                for k in ["data", "indices", "indptr"]:
                    g.create_dataset(k, data=getattr(x, k))
                np.testing.assert_array_equal(
                    prep.read_csr_rows(g, [0, 2, 3]).toarray(), x[[0, 2, 3]].toarray()
                )
                with self.assertRaises(ValueError):
                    prep.read_csr_rows(g, [3, 1])
                with self.assertRaises(ValueError):
                    prep.read_csr_rows(g, [1, 1])


if __name__ == "__main__":
    unittest.main()
