"""
Author: Alexander Rahman
Purpose: Compare Kim integrations using cell-type ARI, silhouette width and donor iLISI.
Inputs: Fixed Kim annotations, silhouette sample indices, stage 41 fits, seed-42 baseline fits and evaluation settings.
Outputs: Per-fit scores, method summaries and paired seed differences under results/benchmarks/kim_seed_benchmark_v1.
"""

import argparse
import importlib.util
import json
import os
from importlib.metadata import version
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "4")
os.environ.setdefault("JAX_PLATFORMS", "cpu")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scib_metrics import ilisi_knn
from scib_metrics.nearest_neighbors import NeighborsResults
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.neighbors import NearestNeighbors


spec = importlib.util.spec_from_file_location(
    "kim_benchmark_runner", Path(__file__).with_name("41_kim_seed_benchmark.py")
)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
METHODS = {
    "pca": "PCA",
    "harmony": "Harmony",
    "scanorama": "Scanorama",
    "scanorama_genorefine": "Scanorama + GenoRefine",
    "scvi": "scVI",
}
METRICS = ("annotation_ari", "annotation_asw", "donor_ilisi")


def embedding_path(method, seed, archived_seed):
    if seed == archived_seed and method != "scvi":
        folder = runner.BASE if method in ("pca", "harmony") else runner.ARCHIVE
        path = folder / f"{method}.npy"
        if method in ("scanorama", "scanorama_genorefine"):
            name = "genorefine" if method == "scanorama_genorefine" else method
            if runner.read_json(folder / f"{name}_run.json")["output_sha256"] != runner.digest(
                path
            ):
                raise ValueError(f"Archived input does not match its run manifest: {path}")
        return path
    folder = runner.OUT / f"seed_{seed}"
    path = folder / f"{method}.npy"
    manifest = folder / f"{method}_run.json"
    if method == "scanorama_genorefine":
        manifest = folder / "genorefine_run.json"
    if manifest.exists() and path.exists():
        record = runner.read_json(manifest)
        recorded_seed = record.get("seed", record.get("settings", {}).get("seed"))
        if recorded_seed != seed or record["output_sha256"] != runner.digest(path):
            raise ValueError(f"Embedding failed the seed or hash check: {path}")
        return path
    return None


def evaluate(method, seed, source, meta, indices, settings, destination):
    """Compute label agreement, silhouette and donor mixing for a common cell set."""
    checkpoint = destination / f"{method}_{seed}.json"
    signature = {
        "embedding_sha256": runner.digest(source),
        "configuration_sha256": runner.digest(runner.CONFIG),
        "evaluator_sha256": runner.digest(Path(__file__)),
        "sample_sha256": runner.digest(runner.BASE / "metric_sample_indices.npy"),
        "metadata_sha256": runner.digest(runner.BASE / "cell_metadata.csv"),
    }
    if checkpoint.exists():
        existing = runner.read_json(checkpoint)
        if existing["input_hashes"] != signature:
            raise ValueError(f"Existing metric checkpoint differs from this run: {checkpoint}")
        return existing
    print(f"Evaluating {method} seed {seed}.", flush=True)
    embedding = np.load(source)
    if embedding.shape != (len(meta), 30) or not np.isfinite(embedding).all():
        raise ValueError(f"Invalid embedding: {source}")
    annotated = ad.AnnData(obs=meta.copy(), shape=(len(meta), 0))
    annotated.obsm["embedding"] = embedding
    sc.pp.neighbors(
        annotated,
        n_neighbors=settings["leiden_neighbors"],
        use_rep="embedding",
        random_state=settings["graph_seed"],
    )
    sc.tl.leiden(
        annotated,
        resolution=settings["leiden_resolution"],
        random_state=settings["graph_seed"],
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )
    knn = NearestNeighbors(
        n_neighbors=settings["ilisi_neighbors_excluding_self"],
        algorithm="brute",
        metric="euclidean",
        n_jobs=4,
    )
    knn.fit(embedding)
    distances, neighbors = knn.kneighbors()
    # Scikit-learn omits self when no query matrix is supplied. The scIB object
    # receives it as the first entry, leaving 90 other cells for perplexity 30.
    lisi_neighborhoods = NeighborsResults(
        indices=np.column_stack((np.arange(len(embedding)), neighbors)),
        distances=np.column_stack((np.zeros(len(embedding)), distances)),
    )
    ilisi = ilisi_knn(
        lisi_neighborhoods,
        meta.donor_id.to_numpy(),
        perplexity=settings["ilisi_perplexity"],
        scale=settings["ilisi_scaled"],
    )
    labels = annotated.obs.leiden
    row = {
        "method": METHODS[method],
        "seed": seed,
        "cells": len(meta),
        "donors": int(meta.donor_id.nunique()),
        "clusters": int(labels.nunique()),
        "annotation_ari": float(adjusted_rand_score(meta.cell_type_major, labels)),
        "annotation_asw": float(
            silhouette_score(embedding[indices], meta.cell_type_major.iloc[indices])
        ),
        "donor_ilisi": float(ilisi),
        "input_hashes": signature,
    }
    if not np.isfinite([row[m] for m in METRICS]).all() or not 0 <= row["donor_ilisi"] <= 1:
        raise ValueError(f"Invalid metrics for {method} seed {seed}.")
    runner.write_json(checkpoint, row)
    print({k: row[k] for k in ("method", "seed", *METRICS)}, flush=True)
    return row


def summarize(scores, seeds):
    destination = runner.OUT
    scores.to_csv(destination / "seed_metrics.csv", index=False)
    summary = scores.groupby("method", sort=False)[list(METRICS)].agg(["mean", "std", "min", "max"])
    summary.columns = [f"{name}_{stat}" for name, stat in summary.columns]
    summary.insert(0, "n_seeds", scores.groupby("method").size())
    summary.to_csv(destination / "method_summary.csv")
    pairs = scores[scores.method.isin(("Scanorama", "Scanorama + GenoRefine"))]
    left = pairs[pairs.method.eq("Scanorama")].set_index("seed")
    right = pairs[pairs.method.eq("Scanorama + GenoRefine")].set_index("seed")
    contrasts = right[list(METRICS)].subtract(left[list(METRICS)]).reindex(seeds).dropna()
    contrasts.to_csv(destination / "paired_refinement_differences.csv")
    expected = 1 + (len(METHODS) - 1) * len(seeds)
    runner.write_json(
        destination / "summary.json",
        {
            "complete": len(scores) == expected,
            "fits_evaluated": len(scores),
            "expected_fits": expected,
            "seed_counts": scores.groupby("method").size().to_dict(),
            "paired_refinement_seeds": len(contrasts),
            "evaluator_versions": {
                name: version(name)
                for name in (
                    "scib-metrics",
                    "scanpy",
                    "numpy",
                    "scikit-learn",
                    "igraph",
                    "leidenalg",
                )
            },
            "interpretation": "Training-seed variation in the Kim discovery cohort.",
        },
    )
    print(summary.to_string(float_format=lambda value: f"{value:.4f}"))
    print(contrasts.to_string(float_format=lambda value: f"{value:+.4f}"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--available-only", action="store_true")
    args = parser.parse_args()
    cfg = runner.read_json(runner.CONFIG)
    meta = runner.load_metadata()
    indices = np.load(runner.BASE / "metric_sample_indices.npy")
    if len(indices) != 3000 or len(np.unique(indices)) != len(indices):
        raise ValueError("Expected the original 3,000-cell silhouette sample.")
    folder = runner.OUT / "evaluation"
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    missing = []
    # PCA is a fixed baseline. The other methods are evaluated on every training seed.
    for method in METHODS:
        seeds = [cfg["archived_seed"]] if method == "pca" else cfg["seeds"]
        for seed in seeds:
            source = embedding_path(method, seed, cfg["archived_seed"])
            if source is None:
                missing.append((method, seed))
                continue
            row = evaluate(method, seed, source, meta, indices, cfg["evaluation"], folder)
            rows.append({key: value for key, value in row.items() if key != "input_hashes"})
    if missing:
        print(f"Awaiting fits: {missing}.", flush=True)
        if not args.available_only:
            raise ValueError("The complete benchmark requires all five seeds.")
    summarize(pd.DataFrame(rows), cfg["seeds"])


if __name__ == "__main__":
    main()
