"""
Author: Alexander Rahman
Purpose: Measure how Leiden assignments change when each donor is omitted from a fitted graph.
Inputs: Stage 08 neighbor graphs and cluster assignments with donor metadata.
Outputs: Donor-removal ARI, cluster matches, summary and verification tables.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ["NUMBA_CACHE_DIR"] = str(ROOT / "tmp/numba_cache")
import json
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy.sparse import load_npz
from sklearn.metrics import adjusted_rand_score


def main():
    run = ROOT / "results/benchmarks/scanorama_genorefine_v1"
    out = run / "donor_removal"
    out.mkdir(exist_ok=True)
    meta = pd.read_csv(run / "cell_metadata.csv", index_col=0)
    summary = []
    matched = []
    for method in ["pca", "harmony", "scanorama", "scanorama_genorefine"]:
        graph = load_npz(run / "evaluation" / f"{method}_connectivities.npz")
        baseline = (
            pd.read_csv(run / "evaluation" / f"{method}_clusters.csv", index_col=0)
            .iloc[:, 0]
            .astype(str)
        )
        assert baseline.index.equals(meta.index) and graph.shape == (len(meta), len(meta))
        for donor in meta.donor_id.unique():
            keep = meta.donor_id.ne(donor).to_numpy()
            a = ad.AnnData(X=np.empty((int(keep.sum()), 0), dtype=np.float32))
            # Subgraph sensitivity holds the fitted embedding and retained edge
            # weights fixed. It is not a full neighbor/integration refit.
            sc.tl.leiden(
                a,
                adjacency=graph[keep][:, keep],
                resolution=0.5,
                random_state=42,
                flavor="igraph",
                n_iterations=2,
                directed=False,
            )
            new = a.obs.leiden.astype(str).to_numpy()
            old = baseline.to_numpy()[keep]
            # Compare the full-run and reduced-graph partitions on the same retained cells.
            table = pd.crosstab(old, new)
            jaccard = table / (
                table.sum(axis=1).to_numpy()[:, None]
                + table.sum(axis=0).to_numpy()[None, :]
                - table
            )
            best = jaccard.max(axis=1)
            summary.append(
                {
                    "method": method,
                    "removed_donor": donor,
                    "retained_cells": int(keep.sum()),
                    "new_clusters": len(set(new)),
                    "cluster_ari": adjusted_rand_score(old, new),
                    "median_best_cluster_jaccard": best.median(),
                    "minimum_best_cluster_jaccard": best.min(),
                }
            )
            matched.extend(
                {
                    "method": method,
                    "removed_donor": donor,
                    "baseline_cluster": cl,
                    "retained_cluster_cells": int(table.loc[cl].sum()),
                    "best_jaccard": float(best.loc[cl]),
                }
                for cl in table.index
            )
            pd.DataFrame(summary).to_csv(out / "donor_removal_metrics.csv", index=False)
            print(method, donor, "ARI", summary[-1]["cluster_ari"], flush=True)
        print("Finished donor removal: " + method, flush=True)
    pd.DataFrame(matched).to_csv(out / "cluster_jaccard.csv", index=False)
    pd.DataFrame(summary).groupby("method").agg(
        median_cluster_ari=("cluster_ari", "median"),
        minimum_cluster_ari=("cluster_ari", "min"),
        maximum_cluster_ari=("cluster_ari", "max"),
        median_cluster_jaccard=("median_best_cluster_jaccard", "median"),
    ).to_csv(out / "summary.csv")
    (out / "verification.json").write_text(
        json.dumps(
            {
                "complete": True,
                "methods": 4,
                "donor_removals_per_method": 11,
                "fits": len(summary),
                "embedding_refitted": False,
                "neighbors_recomputed": False,
                "edge_weights_fixed": True,
                "validation_used": False,
                "interpretation": "Discovery graph clustering sensitivity; not held-out donor validation.",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
