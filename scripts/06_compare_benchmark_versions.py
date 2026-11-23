"""
Author: Alexander Rahman
Purpose: Compare benchmarks using atlas gene counts and original Kim counts on the same cells.
Inputs: Completed exploratory_v1 and original_counts_v2 benchmark folders.
Outputs: Matched comparison and verification in original_counts_v2, plus a Markdown report.
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[1]


# Use the two completed runs so count-source effects can be examined without refitting.
def main():
    prior = ROOT / "results/benchmarks/exploratory_v1"
    current = ROOT / "results/benchmarks/original_counts_v2"
    summary = json.loads((current / "run_summary.json").read_text())
    assert summary["status"] == "completed_exploratory"
    old_meta = pd.read_csv(prior / "cell_metadata.csv", index_col=0)
    meta = pd.read_csv(current / "cell_metadata.csv", index_col=0)
    assert meta.index.equals(old_meta.index) and meta.index.is_unique
    assert len(meta) == 39030 and meta.donor_id.nunique() == 11
    sample = np.load(current / "metric_sample_indices.npy")
    np.testing.assert_array_equal(sample, np.load(prior / "metric_sample_indices.npy"))
    rows = []
    for method in ["PCA", "Harmony"]:
        name = method.lower()
        embedding = np.load(current / f"{name}.npy")
        assert embedding.shape == (39030, 30) and np.isfinite(embedding).all()
        labels = pd.read_csv(current / f"{name}_clusters.csv", index_col=0).iloc[:, 0].astype(str)
        old_labels = pd.read_csv(prior / f"{name}_clusters.csv", index_col=0).iloc[:, 0].astype(str)
        assert labels.index.equals(meta.index) and old_labels.index.equals(meta.index)
        ari = adjusted_rand_score(old_labels, labels)
        rows.append({"method": method, "cross_version_cluster_ari": ari})
        counts = pd.crosstab(labels, meta.donor_id)
        counts.to_csv(current / f"{name}_cluster_donor_counts.csv")
        types = pd.crosstab(labels, meta.cell_type_major)
        desc = pd.DataFrame(
            {
                "cells": counts.sum(axis=1),
                "donors_present": (counts > 0).sum(axis=1),
                "largest_donor_fraction": counts.max(axis=1) / counts.sum(axis=1),
                "dominant_reference_type": types.idxmax(axis=1),
                "dominant_reference_type_fraction": types.max(axis=1) / types.sum(axis=1),
            }
        )
        desc.to_csv(current / f"{name}_cluster_composition.csv")
    old = pd.read_csv(prior / "metrics.csv")
    new = pd.read_csv(current / "metrics.csv")
    comparison = new.merge(old, on="method", suffixes=("_original_counts", "_atlas")).merge(
        pd.DataFrame(rows), on="method"
    )
    comparison.to_csv(current / "comparison_with_atlas.csv", index=False)
    old_genes = pd.read_csv(prior / "gene_selection.csv")
    new_genes = pd.read_csv(current / "gene_selection.csv")
    a = set(old_genes.loc[old_genes.highly_variable, "gene_symbol"])
    b = set(new_genes.loc[new_genes.highly_variable, "gene_symbol"])
    result = {
        "checks_passed": True,
        "same_cells_and_order": True,
        "same_metric_sample": True,
        "cells": 39030,
        "donors": 11,
        "hvg_overlap": len(a & b),
        "hvg_atlas": len(a),
        "hvg_original_counts": len(b),
        "validation_used": False,
        "final_method_selected": False,
        "production_released": False,
    }
    (current / "verification.json").write_text(json.dumps(result, indent=2))
    text = [
        "# Original-count benchmark results",
        "",
        "PCA and Harmony were rerun on the original-count dataset using the same 39,030 cells, 11 donors, and fixed 3,000-cell metric sample. Basic and mitochondrial QC are verified for these atlas-preselected cells.",
        "",
        "| Method | Clusters | Reference ARI | Cell-type silhouette | Donor silhouette |",
        "|---|---:|---:|---:|---:|",
    ]
    for _, r in new.iterrows():
        text.append(
            f"| {r['method']} | {int(r['clusters'])} | {r['annotation_ari']:.4f} | {r['annotation_silhouette_sampled']:.4f} | {r['donor_silhouette_sampled']:.4f} |"
        )
    text += [
        "",
        f"HVG overlap with the prior atlas-derived run: {len(a & b)} of {len(b)} selected genes.",
        "",
        "Differences from the earlier run reflect the full gene universe and normalization as well as count corrections; they cannot be attributed solely to the eleven discrepant genes.",
        "",
        "Reference labels come from the atlas and are not independent truth. Donor correction can remove real patient biology. No final method is selected, and no resistance niche or drug candidate is validated.",
        "",
        "Remaining work: additional integration/refinement comparators, donor robustness and lineage-aware analyses, gene-identifier reconciliation, and frozen external validation. The original published matrix is already filtered; fresh doublet detection and the extra 6,119 cells excluded by the atlas remain outside this run.",
        "",
        "Reproduce with `python scripts/04_exploratory_benchmark.py --config configs/exploratory_benchmark_v2.json`, then `python scripts/06_compare_benchmark_versions.py`. The benchmark refuses to overwrite a completed run.",
    ]
    (ROOT / "docs/original_count_benchmark_v2.md").write_text("\n".join(text) + "\n")
    print(new.to_string(index=False))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
