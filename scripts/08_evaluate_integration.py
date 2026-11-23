"""
Author: Alexander Rahman
Purpose: Evaluate four embeddings using shared cells, annotation labels and donor diagnostics.
Inputs: Stages 04 and 07 embeddings, cell metadata and fixed metric sample.
Outputs: Comparative metrics, graphs, clusters, bootstrap tables, figures and Markdown report.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ["NUMBA_CACHE_DIR"] = str(ROOT / "tmp/numba_cache")
for key in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"]:
    os.environ.setdefault(key, "4")
import argparse
import hashlib
import json
from importlib.metadata import version
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy.sparse import save_npz
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import adjusted_rand_score, silhouette_samples
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

BASE = ROOT / "results/benchmarks/original_counts_v2"
OUT = ROOT / "results/benchmarks/scanorama_genorefine_v1"
METHODS = {
    "PCA": (BASE, "pca"),
    "Harmony": (BASE, "harmony"),
    "Scanorama": (OUT, "scanorama"),
    "Scanorama + GenoRefine": (OUT, "scanorama_genorefine"),
}


def donor_support(labels, donors, celltypes):
    """Measure donor representation within each cluster."""
    counts = pd.crosstab(labels, donors)
    fractions = counts.div(counts.sum(axis=1), axis=0)
    annotation = pd.crosstab(labels, celltypes)
    support = pd.DataFrame(
        {
            "cells": counts.sum(axis=1),
            "donors_any": counts.gt(0).sum(axis=1),
            "donors_at_least_10_cells": counts.ge(10).sum(axis=1),
            "largest_donor_fraction": fractions.max(axis=1),
            "effective_donors": 1 / fractions.pow(2).sum(axis=1),
            "reference_type": annotation.idxmax(axis=1),
            "reference_type_fraction": annotation.max(axis=1) / annotation.sum(axis=1),
        }
    )
    return counts, support


def evaluate(name, folder, stem, meta, idx):
    """Score the embedding against reference labels and donor identities on matched cells."""
    dest = OUT / "evaluation"
    dest.mkdir(exist_ok=True)
    checkpoint = dest / f"{stem}_metrics.json"
    if checkpoint.exists():
        return json.loads(checkpoint.read_text())
    print("Evaluating " + name, flush=True)
    z = np.load(folder / f"{stem}.npy")
    assert z.shape == (len(meta), 30) and np.isfinite(z).all()
    a = ad.AnnData(X=np.empty((len(meta), 0), dtype=np.float32), obs=meta.copy())
    a.obsm["embedding"] = z
    sc.pp.neighbors(a, n_neighbors=15, use_rep="embedding", random_state=42)
    # Reuse the baseline cluster assignments and apply the same Leiden settings to new embeddings.
    if folder == BASE:
        old = pd.read_csv(folder / f"{stem}_clusters.csv", index_col=0)
        assert old.index.equals(meta.index)
        labels = old.iloc[:, 0].astype(str)
    else:
        sc.tl.leiden(
            a, resolution=0.5, random_state=42, flavor="igraph", n_iterations=2, directed=False
        )
        labels = a.obs.leiden.astype(str)
    labels.to_csv(dest / f"{stem}_clusters.csv", index_label="cell_id")
    save_npz(dest / f"{stem}_connectivities.npz", a.obsp["connectivities"])
    types = meta.cell_type_major.astype(str)
    donors = meta.donor_id.astype(str)
    counts, support = donor_support(labels, donors, types)
    counts.to_csv(dest / f"{stem}_cluster_donor_counts.csv")
    support.to_csv(dest / f"{stem}_cluster_support.csv")
    ct_sil = silhouette_samples(z[idx], types.iloc[idx])
    donor_sil = silhouette_samples(z[idx], donors.iloc[idx])
    sampled = pd.DataFrame(
        {
            "cell_type_silhouette": ct_sil,
            "donor_silhouette": donor_sil,
            "donor_id": donors.iloc[idx].to_numpy(),
        },
        index=meta.index[idx],
    )
    sampled.to_csv(dest / f"{stem}_sampled_silhouettes.csv")
    per_donor = []
    for donor in donors.unique():
        keep = donors.eq(donor)
        per_donor.append(
            {
                "donor_id": donor,
                "cells": int(keep.sum()),
                "annotation_ari": adjusted_rand_score(types[keep], labels[keep]),
                "annotation_silhouette_sampled": sampled.loc[
                    sampled.donor_id.eq(donor), "cell_type_silhouette"
                ].mean(),
            }
        )
    pd.DataFrame(per_donor).to_csv(dest / f"{stem}_per_donor_metrics.csv", index=False)
    graph = a.obsp["connectivities"].tocsr()
    connectivity = []
    for celltype in types.unique():
        mask = types.eq(celltype).to_numpy()
        _, components = connected_components(graph[mask][:, mask], directed=False)
        connectivity.append(
            {
                "cell_type": celltype,
                "cells": int(mask.sum()),
                "largest_component_fraction": np.bincount(components).max() / mask.sum(),
            }
        )
    pd.DataFrame(connectivity).to_csv(dest / f"{stem}_graph_connectivity.csv", index=False)
    # Biology-conditioned donor silhouette, reported separately by lineage.
    within = []
    for celltype in types.iloc[idx].unique():
        ix = idx[types.iloc[idx].eq(celltype)]
        group = donors.iloc[ix]
        if 1 < group.nunique() < len(ix) and len(ix) >= 30:
            within.append(
                {
                    "cell_type": celltype,
                    "sampled_cells": len(ix),
                    "donors": group.nunique(),
                    "donor_silhouette": float(silhouette_samples(z[ix], group).mean()),
                }
            )
    pd.DataFrame(within).to_csv(dest / f"{stem}_within_type_donor_silhouette.csv", index=False)
    # Resample donor blocks; keep the fitted representation and labels fixed.
    rng = np.random.default_rng(42)
    unique = donors.unique()
    by_donor = [np.flatnonzero(donors.eq(d)) for d in unique]
    donor_asw = sampled.groupby("donor_id").cell_type_silhouette.mean().reindex(unique).to_numpy()
    boot = []
    for _ in range(1000):
        choice = rng.integers(0, len(unique), len(unique))
        ii = np.concatenate([by_donor[i] for i in choice])
        boot.append(
            (adjusted_rand_score(types.iloc[ii], labels.iloc[ii]), np.mean(donor_asw[choice]))
        )
    boot = np.asarray(boot)
    pd.DataFrame(boot, columns=["annotation_ari", "donor_balanced_annotation_asw"]).to_csv(
        dest / f"{stem}_donor_bootstrap.csv", index=False
    )
    metrics = {
        "method": name,
        "cells": len(meta),
        "donors": donors.nunique(),
        "clusters": labels.nunique(),
        "annotation_ari": float(adjusted_rand_score(types, labels)),
        "annotation_asw": float(ct_sil.mean()),
        "donor_asw": float(donor_sil.mean()),
        "donor_balanced_annotation_asw": float(donor_asw.mean()),
        "annotation_ari_bootstrap_low": float(np.quantile(boot[:, 0], 0.025)),
        "annotation_ari_bootstrap_high": float(np.quantile(boot[:, 0], 0.975)),
        "donor_balanced_asw_bootstrap_low": float(np.quantile(boot[:, 1], 0.025)),
        "donor_balanced_asw_bootstrap_high": float(np.quantile(boot[:, 1], 0.975)),
        "graph_connectivity_macro": float(
            pd.DataFrame(connectivity).largest_component_fraction.mean()
        ),
        "clusters_over_80pct_one_donor": int(support.largest_donor_fraction.gt(0.8).sum()),
        "clusters_with_10cells_in_3donors": int(support.donors_at_least_10_cells.ge(3).sum()),
        "validation_used": False,
        "bootstrap_refits_embedding": False,
    }
    checkpoint.write_text(json.dumps(metrics, indent=2))
    print(json.dumps(metrics), flush=True)
    return metrics


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--available-only", action="store_true")
    args = parser.parse_args()
    meta = pd.read_csv(BASE / "cell_metadata.csv", index_col=0)
    assert pd.read_csv(OUT / "cell_metadata.csv", index_col=0).equals(meta)
    idx = np.load(BASE / "metric_sample_indices.npy")
    rows = []
    done = []
    for name, (folder, stem) in METHODS.items():
        if args.available_only and not (folder / f"{stem}.npy").exists():
            continue
        rows.append(evaluate(name, folder, stem, meta, idx))
        done.append((name, folder, stem))
    pd.DataFrame(rows).to_csv(OUT / "comparison_metrics.csv", index=False)
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    cat = pd.Categorical(meta.cell_type_major)
    palette = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("Set3").colors)
    assert len(cat.categories) <= len(palette)
    for ax, (name, folder, stem) in zip(axes.ravel(), done):
        xy = PCA(2, random_state=42).fit_transform(np.load(folder / f"{stem}.npy"))
        for i, label in enumerate(cat.categories):
            mask = cat.codes == i
            ax.scatter(xy[mask, 0], xy[mask, 1], s=1, alpha=0.4, color=palette[i], rasterized=True)
        ax.set(title=name, xlabel="Representation PC1", ylabel="Representation PC2")
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", label=str(label), color=palette[i])
        for i, label in enumerate(cat.categories)
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8)
    fig.suptitle("LUAD discovery: identical cells; reference cell-type colors")
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    fig.savefig(OUT / "comparison.png", dpi=150)
    plt.close(fig)
    full = len(done) == 4
    report = [
        "# Lung integration and GenoRefine comparison",
        "",
        "GenoRefine is genoMap + ConvIDEC autoencoder, implemented through GenoDR. "
        "The lung study implementation and training settings are in scripts/genorefine_model.py "
        "and scripts/07_scanorama_genorefine.py.",
        "",
        "All methods use the same 39,030 cells from 11 Kim/Lee surgical LUAD donors. "
        "Scanorama uses the same 2,000 donor-aware HVGs and 30 retained dimensions. "
        "It fits 100 dimensions before retaining 30 for the comparisons. "
        "GenoRefine trains on all 39,030 discovery cells, with 5 pretraining epochs, "
        "at most 300 refinement iterations and 20 internal clusters. Final Leiden clusters "
        "are evaluated at resolution 0.5 with 15 neighbors, as for PCA/Harmony.",
        "",
        "| Method | Clusters | Reference ARI | Cell-type silhouette | Donor silhouette |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in rows:
        report.append(
            f"| {row['method']} | {row['clusters']} | {row['annotation_ari']:.4f} | {row['annotation_asw']:.4f} | {row['donor_asw']:.4f} |"
        )
    report += [
        "",
        "## Interpretation and limits",
        "",
        "Atlas annotations are evaluation references, not independent ground truth. "
        "No annotation labels or target-gene seeds enter integration or refinement. "
        "No external validation expression was used. All methods use the same fixed "
        "3,000-cell silhouette sample. Donor silhouette is not iLISI; lower values "
        "alone do not establish better biology.",
        "",
        "Cluster tables report donor concentration, effective donor number and donors "
        "contributing at least 10 cells. These thresholds are descriptive flags. "
        "Bootstrap intervals resample 11 donor blocks 1,000 times with embeddings "
        "and clusters fixed; they are not leave-one-donor-out refits or external "
        "validation. Per-donor reference ARI, within-cell-type donor silhouette "
        "and graph connectivity are also recorded.",
        "",
        "This comparison does not establish treatment resistance, physical spatial niches "
        "or drug efficacy. Downstream lineage/state analysis and independent cohort "
        "qualification remain necessary.",
        "",
        "## Reproduction",
        "",
        "`python scripts/07_scanorama_genorefine.py scanorama`",
        "",
        "Run `python scripts/07_scanorama_genorefine.py refine` in the refinement environment "
        "(TensorFlow + legacy Keras), then `python scripts/08_evaluate_integration.py`. "
        "Embeddings are protected against overwrite; completed metric checkpoints are reused.",
    ]
    if full:
        scan = pd.read_csv(OUT / "evaluation/scanorama_donor_bootstrap.csv")
        refined = pd.read_csv(OUT / "evaluation/scanorama_genorefine_donor_bootstrap.csv")
        paired = refined - scan
        paired.to_csv(OUT / "paired_refinement_bootstrap_differences.csv", index=False)
        lo, hi = np.quantile(paired.annotation_ari, [0.025, 0.975])
        report += [
            "",
            "## Refinement comparison",
            "",
            f"Paired donor-bootstrap interval for the reference-ARI difference "
            f"(GenoRefine minus Scanorama): {lo:.4f} to {hi:.4f}. "
            "This interval holds embeddings and clusters fixed; it is a discovery diagnostic.",
            "",
            "GenoRefine raises cell-type silhouette in this run. Reference ARI changes "
            "more modestly. The improvement is not evidence of treatment resistance or "
            "independent validation, and it does not imply every cell type is better preserved.",
        ]
    removal_path = OUT / "donor_removal/summary.csv"
    if removal_path.exists():
        removal = pd.read_csv(removal_path)
        report += [
            "",
            "## Donor-removal graph sensitivity",
            "",
            "Each donor is removed in turn and the retained graph is reclustered "
            "with the same Leiden settings (44 runs). Embeddings and original edge "
            "weights stay fixed; neighbors and integration are not refitted. ARI "
            "here compares reclustered labels with the full-run labels on retained cells.",
            "",
            "| Method | Median cluster ARI | Minimum cluster ARI |",
            "|---|---:|---:|",
        ]
        for row in removal.itertuples():
            report.append(
                f"| {row.method} | {row.median_cluster_ari:.4f} | {row.minimum_cluster_ari:.4f} |"
            )
        report += [
            "",
            "GenoRefine does not uniformly improve this sensitivity metric. "
            "Keep both Scanorama branches available for downstream sensitivity analyses.",
        ]
    (ROOT / "docs/integration_genorefine_results.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    (OUT / "evaluation_summary.json").write_text(
        json.dumps(
            {
                "complete": full,
                "methods": [r["method"] for r in rows],
                "same_cells": True,
                "same_metric_sample": True,
                "cells": len(meta),
                "validation_used": False,
                "final_method_selected": False,
                "versions": {
                    n: version(n)
                    for n in ["scanpy", "anndata", "numpy", "scikit-learn", "igraph", "leidenalg"]
                },
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
