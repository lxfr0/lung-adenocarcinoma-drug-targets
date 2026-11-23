"""
Author: Alexander Rahman
Purpose: Compare PCA and Harmony on matched Kim cells and genes.
Inputs: Verified Kim H5AD and an exploratory_benchmark configuration (v1 or v2).
Outputs: Cell metadata, highly variable genes, embeddings, Leiden assignments and metrics.
"""

import os
from pathlib import Path

_cache = Path(__file__).resolve().parents[1] / "tmp/numba_cache"
_cache.mkdir(parents=True, exist_ok=True)
os.environ["NUMBA_CACHE_DIR"] = str(_cache)
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import hashlib
import argparse
import json
import time
from importlib.metadata import version

import anndata as ad
import harmonypy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, silhouette_score

ROOT = Path(__file__).resolve().parents[1]


def align_harmony(matrix, expected_shape):
    matrix = np.asarray(matrix, dtype=np.float32)
    if matrix.shape == expected_shape:
        return matrix
    if matrix.T.shape == expected_shape:
        return matrix.T
    raise ValueError(f"Harmony shape {matrix.shape} differs from {expected_shape}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/exploratory_benchmark_v1.json")
    args = parser.parse_args()
    cfg = json.loads((ROOT / args.config).read_text())
    out = ROOT / cfg.get("output", "results/benchmarks/exploratory_v1")
    out.mkdir(parents=True, exist_ok=True)
    if (out / "run_summary.json").exists():
        raise FileExistsError("Completed benchmark exists")
    status = {"status": "running", "production_released": False, "validation_used": False}
    (out / "status.json").write_text(json.dumps(status, indent=2))
    started = time.perf_counter()
    # Tie the analysis to the verified H5AD before fitting either embedding.
    verification = json.loads(
        (
            ROOT / cfg.get("input_verification", "results/reports/03_output_verification.json")
        ).read_text()
    )
    digest = hashlib.sha256()
    with (ROOT / cfg["input"]).open("rb") as handle:
        for block in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != verification["output_sha256"]:
        raise ValueError("Input checksum differs")
    print("Loading exploratory discovery data...", flush=True)
    data = ad.read_h5ad(ROOT / cfg["input"])
    if data.obs.production_qc_complete.any():
        raise ValueError("Unexpected release state")
    assert data.obs.study.eq("Kim_Lee_2020").all() and data.obs.donor_id.nunique() == 11
    metadata = data.obs[["sample", "donor_id", "cell_type_major", "uicc_stage"]].copy()
    if cfg.get("comparison_run"):
        prior = pd.read_csv(ROOT / cfg["comparison_run"] / "cell_metadata.csv", index_col=0)
        if not metadata.index.equals(prior.index):
            raise ValueError("Comparison cell order differs")
    if cfg.get("require_mito_qc"):
        if (
            not data.obs.mitochondrial_qc_available.all()
            or not data.obs.original_basic_qc_pass.all()
        ):
            raise ValueError("Original basic/mitochondrial QC missing")
    metadata.to_csv(out / "cell_metadata.csv", index_label="cell_id")
    print("Selecting donor-aware HVGs and fitting PCA...", flush=True)
    sc.pp.highly_variable_genes(
        data,
        n_top_genes=cfg["n_highly_variable_genes"],
        flavor=cfg["hvg_flavor"],
        batch_key=cfg["hvg_batch_key"],
    )
    data.var[["gene_symbol", "highly_variable"]].to_csv(out / "gene_selection.csv")
    hv = data[:, data.var.highly_variable].copy()
    # Use unscaled log-normalized expression for both branches; preserve counts upstream.
    sc.pp.pca(hv, n_comps=cfg["n_pcs"], svd_solver="arpack", random_state=cfg["seed"])
    pca = np.asarray(hv.obsm["X_pca"], dtype=np.float32)
    np.save(out / "pca.npy", pca)
    pca_elapsed = time.perf_counter() - started
    del hv, data
    rng = np.random.default_rng(cfg["seed"])
    idx = np.sort(
        rng.choice(len(metadata), min(cfg["silhouette_sample_size"], len(metadata)), replace=False)
    )
    np.save(out / "metric_sample_indices.npy", idx)
    metrics = []

    def evaluate(name, embedding, elapsed):
        assert embedding.shape == pca.shape and np.isfinite(embedding).all()
        a = ad.AnnData(X=np.empty((len(metadata), 0), dtype=np.float32), obs=metadata.copy())
        a.obsm["embedding"] = embedding
        sc.pp.neighbors(
            a, n_neighbors=cfg["n_neighbors"], use_rep="embedding", random_state=cfg["seed"]
        )
        sc.tl.leiden(
            a,
            resolution=cfg["leiden_resolution"],
            random_state=cfg["seed"],
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )
        labels = a.obs.leiden.astype(str)
        labels.to_csv(out / f"{name.lower()}_clusters.csv", index_label="cell_id")
        cell_type = metadata.cell_type_major.astype(str)
        scores = {
            "method": name,
            "cells": len(metadata),
            "clusters": labels.nunique(),
            "annotation_ari": adjusted_rand_score(cell_type, labels),
            "annotation_silhouette_sampled": silhouette_score(embedding[idx], cell_type.iloc[idx]),
            "donor_silhouette_sampled": silhouette_score(
                embedding[idx], metadata.donor_id.astype(str).iloc[idx]
            ),
            "representation_seconds": elapsed,
            "metric_sample_cells": len(idx),
        }
        metrics.append(scores)
        pd.DataFrame(metrics).to_csv(out / "metrics.csv", index=False)
        # PCA2 is a common plotting projection of each representation, not UMAP.
        plot = ad.AnnData(X=embedding.copy())
        sc.pp.pca(plot, n_comps=2, random_state=cfg["seed"])
        xy = plot.obsm["X_pca"]
        fig, axes = plt.subplots(1, 2, figsize=(16, 6))
        for ax, key in zip(axes, ["cell_type_major", "donor_id"]):
            cat = pd.Categorical(metadata[key])
            ax.scatter(
                xy[:, 0], xy[:, 1], c=cat.codes, s=1, cmap="tab20", alpha=0.5, rasterized=True
            )
            ax.set(title=f"{name}: {key}", xlabel="Representation PC1", ylabel="Representation PC2")
            cmap = plt.get_cmap("tab20")
            handles = [
                plt.Line2D(
                    [],
                    [],
                    marker="o",
                    linestyle="",
                    markersize=3,
                    color=cmap(j / max(1, len(cat.categories) - 1)),
                    label=str(label),
                )
                for j, label in enumerate(cat.categories)
            ]
            ax.legend(
                handles=handles, loc="upper left", bbox_to_anchor=(1, 1), fontsize=5, frameon=False
            )
        fig.suptitle(cfg.get("plot_title", "Exploratory only - mitochondrial QC unavailable"))
        fig.tight_layout()
        fig.savefig(out / f"{name.lower()}_diagnostic.png", dpi=160)
        plt.close(fig)
        print(json.dumps(scores), flush=True)

    print("Evaluating PCA...", flush=True)
    evaluate("PCA", pca, pca_elapsed)
    print("Fitting donor-adjusted Harmony...", flush=True)
    begin = time.perf_counter()
    harmony = harmonypy.run_harmony(
        pca,
        metadata,
        vars_use="donor_id",
        max_iter_harmony=cfg["harmony_max_iter"],
        random_state=cfg["seed"],
        verbose=True,
    )
    corrected = align_harmony(harmony.Z_corr, pca.shape)
    np.save(out / "harmony.npy", corrected)
    evaluate("Harmony", corrected, time.perf_counter() - begin)
    report = {
        **status,
        "status": "completed_exploratory",
        "cells": len(metadata),
        "donors": 11,
        "methods_completed": ["PCA", "Harmony"],
        "methods_not_run": ["Scanorama", "GenoRefine_GenoDR", "scVI", "Seurat_RPCA"],
        "input_verification": verification,
        "configuration": cfg,
        "elapsed_seconds": time.perf_counter() - started,
        "versions": {
            n: version(n)
            for n in [
                "scanpy",
                "anndata",
                "harmonypy",
                "numpy",
                "scikit-learn",
                "igraph",
                "leidenalg",
            ]
        },
    }
    (out / "run_summary.json").write_text(json.dumps(report, indent=2))
    (out / "status.json").write_text(
        json.dumps({"status": "completed_exploratory", "production_released": False}, indent=2)
    )
    print("Completed exploratory PCA/Harmony benchmark.", flush=True)


if __name__ == "__main__":
    main()
