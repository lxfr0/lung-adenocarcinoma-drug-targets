"""
Author: Alexander Rahman
Purpose: Localize fractional and invalid count-layer values to their contributing datasets.
Inputs: LuCA H5AD sparse count layer and dataset labels.
Outputs: results/tables/02_count_layer_by_dataset.csv.
"""

from pathlib import Path
import importlib
import h5py
import numpy as np
import pandas as pd

base = importlib.import_module("00_inventory_and_cohorts")


def main():
    with h5py.File(base.SOURCE / "data/raw/lung_cancer_raw.h5ad") as f:
        datasets = base.read_column(f["obs/dataset"])
        labels, codes = np.unique(datasets, return_inverse=True)
        g = f["layers/count"]
        if g.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected CSR count layer")
        ptr = g["indptr"][()]
        values = g["data"]
        totals = np.bincount(codes, weights=np.diff(ptr), minlength=len(labels)).astype(np.int64)
        fractions = np.zeros(len(labels), dtype=np.int64)
        invalid = np.zeros(len(labels), dtype=np.int64)
        for start in range(0, len(values), 4_000_000):
            a = values[start : start + 4_000_000]
            finite = np.isfinite(a)
            with np.errstate(invalid="ignore"):
                fractional = finite & (abs(a - np.rint(a)) > 1e-5)
            for mask, destination in [(fractional, fractions), (~finite | (a < 0), invalid)]:
                # Map offsets in CSR storage to cell rows, then aggregate by study dataset.
                positions = start + np.flatnonzero(mask)
                rows = np.searchsorted(ptr, positions, side="right") - 1
                destination += np.bincount(codes[rows], minlength=len(labels))
        table = pd.DataFrame(
            {
                "dataset": labels,
                "stored_values": totals,
                "fractional_values": fractions,
                "invalid_values": invalid,
            }
        )
        table["integer_like_numeric_check_passed"] = (fractions == 0) & (invalid == 0)
        table["raw_count_provenance_verified"] = False
        table.to_csv(base.ROOT / "results/tables/02_count_layer_by_dataset.csv", index=False)
        assert int(fractions.sum()) == 11866042, (
            "Full audit total differs; investigate source changes"
        )
        print(table.to_string(index=False))


if __name__ == "__main__":
    main()
