"""
Author: Alexander Rahman
Purpose: Prepare ten LUAD cohorts under a common QC protocol and compare matched integrations.
Inputs: Public source matrices, cohort selection and benchmark settings, stage 07 refinement source and Kim/Zilionis reference fits.
Outputs: QC counts, donor labels, eligible/fit-cell inventory and matched metrics in results/benchmarks/luad_multicohort_v1/<cohort>/.
"""

import argparse
import importlib
import os
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "TF_NUM_INTRAOP_THREADS",
    "TF_NUM_INTEROP_THREADS",
):
    os.environ.setdefault(variable, "3")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


base = importlib.import_module("41_kim_seed_benchmark")
ROOT = base.ROOT
PROTOCOL = ROOT / "configs/luad_multicohort_validation_v1.json"
SOURCES = ROOT / "configs/luad_multicohort_sources_v1.json"
OUT = ROOT / "results/benchmarks/luad_multicohort_v1"


def h5ad_source(spec):
    path = ROOT / spec["path"]
    data = ad.read_h5ad(path, backed="r")
    try:
        selected = np.ones(len(data.obs), dtype=bool)
        for field, values in spec.get("filters", {}).items():
            selected &= data.obs[field].astype(str).isin(values).to_numpy()
        if "selection_file" in spec:
            selection = pd.read_csv(ROOT / spec["selection_file"])
            selected &= data.obs[spec["sample"]].astype(str).isin(selection.sample_id).to_numpy()
        obs = data.obs.loc[selected].copy()
        if spec["matrix"] == "raw":
            if data.raw is None:
                raise ValueError(f"Missing raw count slot in {path}")
            var = data.raw.var
            matrix = data.raw.X[selected]
        else:
            var = data.var
            source = data.X if spec["matrix"] == "X" else data.layers[spec["matrix"]]
            matrix = source[selected]
        genes = var[spec["gene"]].astype(str) if "gene" in spec else var.index.astype(str)
        return sparse.csr_matrix(matrix), obs, pd.Index(genes), path
    finally:
        data.file.close()


def atlas_source(spec):
    """Select the study and eligible tumor samples from the registered LuCA count layer."""
    structure = importlib.import_module("00_inventory_and_cohorts")
    extract = importlib.import_module("03_prepare_discovery")
    sources = base.read_json(ROOT / "configs/source_manifest.json")
    entry = next(record for record in sources if record["path"].endswith("lung_cancer_raw.h5ad"))
    path = ROOT / entry["path"]
    # Downloads retain their contents across machines, but modification times can change.
    if path.stat().st_size != entry["bytes"] or base.digest(path) != entry["sha256"]:
        raise ValueError("LuCA raw counts do not match the source manifest.")
    with h5py.File(path) as source:
        field = structure.read_column
        study = field(source["obs/study"])
        available = study == spec["study"]
        if not np.any(available):
            raise ValueError(f"Unmatched atlas study {spec['study']}")
        sample = field(source["obs/sample"])
        origin = field(source["obs/origin"])
        disease = field(source["obs/disease"])
        tissue = field(source["obs/tissue"])
        keep = (
            available
            & (origin == "tumor_primary")
            & (disease == "lung adenocarcinoma")
            & (tissue == "lung")
        )
        if "samples_from" in spec:
            conf = base.read_json(ROOT / "configs/validation_metadata_v1.json")
            allowed = [spec["study"] + "_" + value for value in conf[spec["samples_from"]]]
            keep &= np.isin(sample, allowed)
        ids = field(source["obs/_index"])
        obs = pd.DataFrame(
            {
                "donor_id": field(source["obs/donor_id"])[keep],
                "sample": sample[keep],
                "cell_type_major": field(source["obs/cell_type_major"])[keep],
            },
            index=ids[keep],
        )
        genes = pd.Index(field(source["var/feature_name"]).astype(str))
        matrix = extract.read_csr_rows(source["layers/count"], np.flatnonzero(keep))
    return matrix, obs, genes, path


def checked_counts(matrix, genes):
    """Validate count values before converting them into the matrix used by the benchmark."""
    matrix = matrix.tocsr()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    values = matrix.data
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or not np.allclose(values, np.rint(values), atol=1e-5, rtol=0)
    ):
        raise ValueError("Count input includes nonfinite, negative, or fractional values.")
    keep_gene = (~genes.duplicated(keep=False)) & (genes.str.len() > 0)
    return matrix, keep_gene


def prepare(spec, cfg, folder):
    destination = folder / "counts.h5ad"
    if (folder / "cohort.json").exists():
        record = base.read_json(folder / "cohort.json")
        if base.digest(destination) != record["output_sha256"]:
            raise ValueError("Prepared cohort checksum differs from its manifest.")
        return
    loader = atlas_source if spec["kind"] == "atlas" else h5ad_source
    counts, obs, genes, source = loader(spec)
    counts, gene_keep = checked_counts(counts, genes)
    label = spec.get("label", "cell_type_major")
    donor = spec.get("donor", "donor_id")
    sample = spec.get("sample", "sample")
    meta = pd.DataFrame(
        {
            "donor_id": obs[donor].astype(str),
            "cell_type_major": obs[label].astype(str),
            "sample": obs[sample].astype(str) if sample in obs else obs[donor].astype(str),
        },
        index=obs.index.astype(str),
    )
    if not meta.index.is_unique:
        raise ValueError("Cell identifier collision within a cohort.")
    source_n = len(meta)
    mito = np.asarray(genes.str.upper().str.startswith("MT-"))
    total = np.asarray(counts.sum(axis=1)).ravel()
    keep = (total > 0) & (np.diff(counts.indptr) >= cfg["minimum_detected_genes"])
    if mito.any():
        mt = np.asarray(counts[:, mito].sum(axis=1)).ravel()
        keep &= mt <= total * cfg["maximum_mitochondrial_fraction"]
    keep &= ~meta.donor_id.str.lower().isin({"unknown", "nan", "none", "not available"}).to_numpy()
    qc = meta.loc[keep]
    donor_n = qc.donor_id.value_counts()
    # Apply donor coverage after cell-level QC so each retained donor has enough usable cells.
    valid = donor_n[donor_n >= cfg["minimum_cells_per_donor"]].index
    keep &= meta.donor_id.isin(valid).to_numpy()
    obs = meta.loc[keep]
    counts = counts[keep][:, gene_keep]
    if len(obs) < cfg["minimum_cells_per_cohort"] or obs.donor_id.nunique() < cfg["minimum_donors"]:
        raise ValueError(
            f"Only {len(obs)} cells and {obs.donor_id.nunique()} donors after coverage filters."
        )
    if len(obs.cell_type_major.value_counts().loc[lambda counts: counts >= 20]) < 3:
        raise ValueError("Fewer than three sufficiently represented reference cell types.")
    dataset = ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=genes[gene_keep]))
    tmp = destination.with_suffix(".tmp.h5ad")
    dataset.write_h5ad(tmp, compression="lzf")
    tmp.replace(destination)
    base.write_json(
        folder / "cohort.json",
        {
            "source": str(source),
            "source_url": spec["source_url"],
            "label": label,
            "count_provenance": spec["count_provenance"],
            "role": spec["role"],
            "source_cells": source_n,
            "eligible_cells": len(obs),
            "donors": int(obs.donor_id.nunique()),
            "treatment": spec["treatment"],
            "mitochondrial_qc": bool(mito.any()),
            "mt_genes": int(mito.sum()),
            "unique_gene_count": int(gene_keep.sum()),
            "output_sha256": base.digest(destination),
        },
    )
    print(f"{folder.name}: {len(obs):,} cells from {obs.donor_id.nunique()} donors.", flush=True)


def scanorama_fit(cfg, folder):
    import scanorama
    import scanpy as sc
    from importlib.metadata import version

    target = folder / "scanorama.npy"
    if target.exists() and (folder / "scanorama_run.json").exists():
        if base.digest(target) != base.read_json(folder / "scanorama_run.json")["output_sha256"]:
            raise ValueError("Existing Scanorama checkpoint differs from manifest.")
        return
    data = ad.read_h5ad(folder / "counts.h5ad")
    rng = np.random.default_rng(cfg["seed"])
    if len(data) > cfg["max_cells_for_embedding"]:
        take = np.sort(rng.choice(len(data), cfg["max_cells_for_embedding"], replace=False))
        data = data[take].copy()
    data.obs.to_csv(folder / "cell_metadata.csv", index_label="cell_id")
    indices = np.sort(
        rng.choice(len(data), min(cfg["silhouette_sample_size"], len(data)), replace=False)
    )
    np.save(folder / "metric_sample_indices.npy", indices)
    data.X = data.X.astype(np.float32)
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    sc.pp.highly_variable_genes(
        data, n_top_genes=cfg["n_highly_variable_genes"], flavor="seurat", batch_key="donor_id"
    )
    gene_mask = data.var.highly_variable
    names = data.var_names[gene_mask].to_numpy()
    donors = [np.flatnonzero(data.obs.donor_id.eq(d)) for d in data.obs.donor_id.unique()]
    matrices = [data[idx, gene_mask].X.copy() for idx in donors]
    settings = base.read_json(base.ARCHIVE / "scanorama_run.json")["settings"]
    if settings["seed"] != cfg["seed"]:
        raise ValueError("Mismatch with the archived Scanorama seed.")
    scores, _, genes = scanorama.correct(matrices, [names] * len(donors), **settings)
    if set(genes) != set(names):
        raise ValueError("Scanorama returned a different gene panel.")
    embedding = np.empty((len(data), 30), dtype=np.float32)
    for order, coordinates in zip(donors, scores):
        embedding[order] = coordinates[:, :30]
    if not np.isfinite(embedding).all():
        raise ValueError("The fitted Scanorama embedding contains nonfinite values.")
    np.save(target, embedding)
    base.write_json(
        folder / "scanorama_run.json",
        {
            "settings": settings,
            "output_sha256": base.digest(target),
            "cells": len(data),
            "donors": len(donors),
            "reference_used_for_model_fitting": False,
            "versions": {
                name: version(name) for name in ("scanorama", "scanpy", "numpy", "anndata")
            },
        },
    )
    pd.DataFrame({"hvg": names}).to_csv(folder / "highly_variable_genes.csv", index=False)


def refine(cfg, folder):
    old = importlib.import_module("07_scanorama_genorefine")
    old.OUT, old.SEED = folder, cfg["seed"]
    old.SOURCE = base.ARCHIVE / "colon_genodr_functions.py"
    if (
        base.digest(old.SOURCE)
        != base.read_json(base.ARCHIVE / "genorefine_run.json")["extracted_functions_sha256"]
    ):
        raise ValueError("Archived refinement source hash changed.")
    old.prepare = lambda: pd.read_csv(folder / "cell_metadata.csv", index_col=0)
    existing = folder / "genorefine_run.json"
    if existing.exists():
        if (
            base.digest(folder / "scanorama_genorefine.npy")
            != base.read_json(existing)["output_sha256"]
        ):
            raise ValueError("The current GenoRefine checkpoint differs from its manifest.")
        return
    old.refine_run()


def evaluate(spec, cfg, folder):
    if spec.get("reuse") == "kim":
        score = pd.read_csv(base.OUT / "seed_metrics.csv")
        score = score.loc[
            score.seed.eq(42) & score.method.isin(["Scanorama", "Scanorama + GenoRefine"])
        ]
    elif spec.get("reuse") == "zilionis":
        score = pd.read_csv(
            ROOT / "results/benchmarks/zilionis_external_pilot_v1/pilot_metrics.csv"
        )
    else:
        ev = importlib.import_module("42_evaluate_kim_seed_benchmark")
        ev.runner.BASE, ev.runner.CONFIG = folder, PROTOCOL
        graph = base.read_json(base.CONFIG)["evaluation"]
        obs = pd.read_csv(folder / "cell_metadata.csv", index_col=0)
        indices = np.load(folder / "metric_sample_indices.npy")
        target = folder / "evaluation"
        target.mkdir(exist_ok=True)
        metrics = []
        for method, tag in (("scanorama", "scanorama"), ("scanorama_genorefine", "genorefine")):
            file = folder / f"{method}.npy"
            run = base.read_json(folder / f"{tag}_run.json")
            if run["output_sha256"] != base.digest(file):
                raise ValueError(f"Unverified embedding: {file}")
            row = ev.evaluate(method, cfg["seed"], file, obs, indices, graph, target)
            metrics.append({key: val for key, val in row.items() if key != "input_hashes"})
        score = pd.DataFrame(metrics)
    assert len(score) == 2 and set(score.seed) == {cfg["seed"]}
    score.to_csv(folder / "metrics.csv", index=False)
    print(folder.name, score.to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort")
    parser.add_argument("stage", choices=("prepare", "scan", "refine", "evaluate"))
    args = parser.parse_args()
    spec = base.read_json(SOURCES)[args.cohort]
    cfg = base.read_json(PROTOCOL)
    folder = OUT / args.cohort
    folder.mkdir(parents=True, exist_ok=True)
    if args.stage == "prepare":
        prepare(spec, cfg, folder)
    elif args.stage == "scan":
        scanorama_fit(cfg, folder)
    elif args.stage == "refine":
        refine(cfg, folder)
    else:
        evaluate(spec, cfg, folder)


if __name__ == "__main__":
    main()
