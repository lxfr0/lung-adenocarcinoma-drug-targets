"""
Author: Alexander Rahman
Purpose: Prepare original Zilionis LUAD counts, fit the discovery integration and evaluate the independent pilot.
Inputs: Published GSE127465 metadata, twelve tumor library count files, stage 07 functions/settings and pilot configuration.
Outputs: Aligned counts, provenance, embeddings and pilot_metrics.csv under results/benchmarks/zilionis_external_pilot_v1.
"""

import argparse
import gzip
import importlib.util
import os
import re
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "4")

import numpy as np
import pandas as pd


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


runner = load_script("41_kim_seed_benchmark")
CONFIG = runner.ROOT / "configs/zilionis_external_pilot_v1.json"
OUT = runner.ROOT / "results/benchmarks/zilionis_external_pilot_v1"
RAW = runner.ROOT / "data/raw/GSE127465"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"


def read_counts(path, reference, cfg, expected_genes):
    """Read integer counts and match each library to study-supplied cell annotations."""
    from scipy import sparse

    cells, columns, values, offsets = [], [], [], [0]
    matched = set()
    with gzip.open(path, "rb") as stream:
        genes = stream.readline().decode().strip().split("\t")[1:]
        if len(set(genes)) != len(genes) or (expected_genes and genes != expected_genes):
            raise ValueError(f"Invalid gene order or duplicates in {path}")
        mitochondrial = np.flatnonzero(np.char.startswith(genes, "MT-"))
        if len(mitochondrial) == 0:
            raise ValueError(f"Missing mitochondrial features in {path}")
        for row in stream:
            barcode, raw_counts = row.split(b"\t", 1)
            barcode = barcode.decode()
            if barcode not in reference:
                continue
            if barcode in matched:
                raise ValueError(f"Duplicate matched barcode in {path}: {barcode}")
            matched.add(barcode)
            counts = np.fromstring(raw_counts, dtype=np.int32, sep="\t")
            if len(counts) != len(genes) or (counts < 0).any():
                raise ValueError(f"Invalid original count row in {path}")
            nonzero = np.flatnonzero(counts)
            if (
                len(nonzero) < cfg["min_detected_genes"]
                or counts[mitochondrial].sum() / counts.sum() > cfg["max_mitochondrial_fraction"]
            ):
                continue
            cells.append(barcode)
            columns.append(nonzero.astype(np.int32))
            values.append(counts[nonzero])
            offsets.append(offsets[-1] + len(nonzero))
    if len(matched) != len(reference) or not cells:
        raise ValueError(f"Source annotation alignment or QC failed in {path}")
    matrix = sparse.csr_matrix(
        (np.concatenate(values), np.concatenate(columns), offsets), shape=(len(cells), len(genes))
    )
    return matrix, genes, cells


def prepare(cfg):
    import anndata as ad
    import scanorama
    import scanpy as sc

    counts_file = OUT / "counts_and_labels.h5ad"
    metadata_file = RAW / cfg["metadata"]
    meta = pd.read_csv(metadata_file, sep="\t", low_memory=False)
    meta = meta.loc[meta.Tissue.eq("tumor") & meta.Library.isin(cfg["untreated_luad_libraries"])]
    sources = {
        metadata_file.name: {
            "url": f"{FTP}/series/GSE127nnn/GSE127465/suppl/{metadata_file.name}",
            "sha256": runner.digest(metadata_file),
        }
    }
    if not counts_file.exists():
        groups, genes = [], None
        for lib, accession in cfg["untreated_luad_libraries"].items():
            # Library-specific barcode joins prevent collisions between independent sequencing libraries.
            labels = meta.loc[meta.Library.eq(lib)].set_index("Barcode", verify_integrity=True)
            name = f"{accession}_human_{lib}_raw_counts.tsv.gz"
            path = RAW / name
            print(f"Matching and checking {lib} source counts.", flush=True)
            matrix, genes, cells = read_counts(path, labels.index, cfg, genes)
            rows = labels.loc[cells, ["Patient", "Major cell type"]].rename(
                columns={"Patient": "donor_id", "Major cell type": "cell_type_major"}
            )
            rows.cell_type_major = rows.cell_type_major.str.replace(
                r"^Patient\d+-specific$", "Patient-specific", regex=True
            )
            rows.index = [f"{lib}:{barcode}" for barcode in rows.index]
            rows["library"] = lib
            rows["sample_accession"] = accession
            groups.append(ad.AnnData(X=matrix, obs=rows, var=pd.DataFrame(index=genes)))
            sources[name] = {
                "url": f"{FTP}/samples/{accession[:-3]}nnn/{accession}/suppl/{name}",
                "sha256": runner.digest(path),
                "labeled_cells": len(labels),
                "cells_after_qc": len(rows),
            }
        data = ad.concat(groups)
        if data.obs.donor_id.nunique() != 5 or not data.obs_names.is_unique:
            raise ValueError("Unexpected independent donor or cell inventory.")
        data.write_h5ad(counts_file, compression="lzf")
        runner.write_json(
            OUT / "source_audit.json",
            {
                "sources": sources,
                "input_cells": len(meta),
                "cells_after_qc": len(data),
                "donors": 5,
                "matrix_sha256": runner.digest(counts_file),
            },
        )
    else:
        audit = runner.read_json(OUT / "source_audit.json")
        if audit["matrix_sha256"] != runner.digest(counts_file):
            raise ValueError("Existing source counts differ from the audit.")
        data = ad.read_h5ad(counts_file)
    data.obs.to_csv(OUT / "cell_metadata.csv", index_label="cell_id")
    coverage = pd.crosstab(data.obs.donor_id, data.obs.cell_type_major)
    coverage.to_csv(OUT / "source_cell_type_coverage.csv")
    np.save(
        OUT / "metric_sample_indices.npy",
        np.sort(
            np.random.default_rng(cfg["seed"]).choice(
                len(data), cfg["silhouette_sample_size"], replace=False
            )
        ),
    )
    data.X = data.X.astype(np.float32)
    sc.pp.normalize_total(data, target_sum=10000)
    sc.pp.log1p(data)
    sc.pp.highly_variable_genes(
        data, n_top_genes=cfg["n_highly_variable_genes"], flavor="seurat", batch_key="donor_id"
    )
    mask = data.var.highly_variable
    genes = data.var_names[mask].to_numpy()
    rows = [np.flatnonzero(data.obs.donor_id.eq(donor)) for donor in data.obs.donor_id.unique()]
    matrices = [data[indices, mask].X.copy() for indices in rows]
    settings = runner.read_json(runner.ARCHIVE / "scanorama_run.json")["settings"]
    embeddings, _, common = scanorama.correct(matrices, [genes] * len(rows), **settings)
    if set(common) != set(genes) or settings["seed"] != cfg["seed"]:
        raise ValueError("The pilot does not match the locked Scanorama settings.")
    embedding = np.empty((len(data), 30), dtype=np.float32)
    for indices, fitted in zip(rows, embeddings):
        embedding[indices] = fitted[:, :30]
    if not np.isfinite(embedding).all():
        raise ValueError("Nonfinite external Scanorama embedding.")
    np.save(OUT / "scanorama.npy", embedding)
    runner.write_json(
        OUT / "scanorama_run.json",
        {
            "settings": settings,
            "output_sha256": runner.digest(OUT / "scanorama.npy"),
            "reference_labels_used_in_fitting": False,
        },
    )
    print(f"Prepared Scanorama for {len(data):,} cells from five donors.", flush=True)


def refine(cfg):
    module = load_script("07_scanorama_genorefine")
    module.OUT, module.SEED = OUT, cfg["seed"]
    module.SOURCE = runner.ARCHIVE / "colon_genodr_functions.py"
    if (
        runner.digest(module.SOURCE)
        != runner.read_json(runner.ARCHIVE / "genorefine_run.json")["extracted_functions_sha256"]
    ):
        raise ValueError("Archived GenoRefine source differs from the Kim run.")
    module.prepare = lambda: pd.read_csv(OUT / "cell_metadata.csv", index_col=0)
    module.refine_run()


def evaluate(cfg):
    metrics = load_script("42_evaluate_kim_seed_benchmark")
    settings = runner.read_json(runner.CONFIG)["evaluation"]
    metrics.runner.BASE, metrics.runner.CONFIG = OUT, CONFIG
    meta = pd.read_csv(OUT / "cell_metadata.csv", index_col=0)
    indices = np.load(OUT / "metric_sample_indices.npy")
    folder = OUT / "evaluation"
    folder.mkdir(exist_ok=True)
    rows = []
    for method, manifest in (("scanorama", "scanorama"), ("scanorama_genorefine", "genorefine")):
        path = OUT / f"{method}.npy"
        if runner.digest(path) != runner.read_json(OUT / f"{manifest}_run.json")["output_sha256"]:
            raise ValueError(f"Unverified external fit: {method}")
        row = metrics.evaluate(method, cfg["seed"], path, meta, indices, settings, folder)
        rows.append({key: value for key, value in row.items() if key != "input_hashes"})
    comparison = pd.DataFrame(rows)
    comparison.to_csv(OUT / "pilot_metrics.csv", index=False)
    print(comparison.to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "refine", "evaluate"))
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    {"prepare": prepare, "refine": refine, "evaluate": evaluate}[args.stage](
        runner.read_json(CONFIG)
    )
