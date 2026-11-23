"""
Author: Alexander Rahman
Purpose: Independently check recovered Kim counts, mitochondrial QC and normalization.
Inputs: Stage 05 original-count H5AD, cell crosswalk, QC and count comparison tables.
Outputs: results/reports/05_output_verification.json with digest, shape and verification flags.
"""

from pathlib import Path
import hashlib
import json
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main():
    report = json.loads((ROOT / "results/reports/05_original_count_recovery.json").read_text())
    cross = pd.read_csv(ROOT / "results/tables/05_cell_crosswalk.csv")
    qc = pd.read_csv(ROOT / "results/tables/05_original_cell_qc.csv", index_col=0)
    comp = pd.read_csv(ROOT / "results/tables/05_shared_gene_count_comparison.csv")
    cfg = json.loads((ROOT / "configs/cohort_selection_v1.json").read_text())
    assert len(cross) == len(qc) == 39030
    assert cross.atlas_cell_id.is_unique and cross.original_cell_id.is_unique
    # Recalculate the acceptance mask from source metrics before checking the saved H5AD.
    keep = (
        (qc.original_n_genes >= cfg["qc"]["min_genes"])
        & (qc.original_total_counts > 0)
        & (qc.original_mito_fraction <= cfg["qc"]["max_mito_fraction"])
    )
    np.testing.assert_array_equal(keep, qc.original_basic_qc_pass)
    p = ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad"
    data = ad.read_h5ad(p)
    assert data.obs_names.equals(qc.index[keep])
    assert data.n_obs == report["selected_cells_after"] and data.n_vars == report["original_genes"]
    counts = data.layers["counts"]
    assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
    assert (counts.data == np.rint(counts.data)).all()
    np.testing.assert_allclose(
        np.asarray(counts.sum(axis=1)).ravel(), data.obs.original_total_counts
    )
    mito = data.var_names.str.startswith("MT-")
    np.testing.assert_allclose(
        np.asarray(counts[:, mito].sum(axis=1)).ravel(), data.obs.original_mito_counts
    )
    for i in [0, data.n_obs // 2, data.n_obs - 1]:
        row = counts[i].toarray().ravel()
        np.testing.assert_allclose(
            data.X[i].toarray().ravel(), np.log1p(row * 10000 / row.sum()), rtol=1e-5
        )
    assert len(comp) == report["shared_genes_compared"]
    assert int(comp.mismatched_cells.sum()) == report["shared_gene_cell_mismatches"]
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(chunk)
    result = {
        "checks_passed": True,
        "output_sha256": h.hexdigest(),
        "shape": list(data.shape),
        "counts_mito_totals_verified": True,
        "normalization_sample_checks": 3,
        "shared_counts_exact_match": bool((comp.mismatched_cells == 0).all()),
        "production_discovery_released": False,
    }
    (ROOT / "results/reports/05_output_verification.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
