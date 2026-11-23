"""
Author: Alexander Rahman
Purpose: Refit four integration methods across specified seeds on matched Kim cells.
Inputs: Original-count Kim H5AD, stage 04 gene panel and cell order, seed-42 PCA/Scanorama inputs and stage 07 refinement functions.
Outputs: Per-seed embeddings, checksums and training metadata in results/benchmarks/kim_seed_benchmark_v1.
"""

import argparse
import importlib.util
import json
import os
import time
from hashlib import file_digest, sha256
from importlib.metadata import version
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "4")

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/benchmarks/original_counts_v2"
ARCHIVE = ROOT / "results/benchmarks/scanorama_genorefine_v1"
OUT = ROOT / "results/benchmarks/kim_seed_benchmark_v1"
CONFIG = ROOT / "configs/kim_seed_benchmark_v1.json"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def load_metadata():
    meta = pd.read_csv(BASE / "cell_metadata.csv", index_col=0)
    if len(meta) != 39030 or meta.donor_id.nunique() != 11 or not meta.index.is_unique:
        raise ValueError("Unexpected discovery cell inventory.")
    return meta


def seed_dir(seed):
    folder = OUT / f"seed_{seed}"
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def saved_embedding(folder, method):
    """Check the stored digest before reusing a completed seed run."""
    target = folder / f"{method}.npy"
    manifest_name = "genorefine" if method == "scanorama_genorefine" else method
    manifest = folder / f"{manifest_name}_run.json"
    if target.exists() and manifest.exists():
        if read_json(manifest)["output_sha256"] != digest(target):
            raise ValueError(f"Embedding does not match its provenance record: {target}")
        return True
    if target.exists() or manifest.exists():
        raise ValueError(f"Incomplete checkpoint at {target}. Inspect the run before retrying.")
    return False


def save_embedding(folder, method, embedding, record):
    if embedding.shape != (39030, 30) or not np.isfinite(embedding).all():
        raise ValueError(f"Invalid embedding shape or values for {method}.")
    target = folder / f"{method}.npy"
    np.save(target, embedding.astype(np.float32, copy=False))
    write_json(
        folder / f"{method}_run.json",
        {
            "status": "complete",
            "cells": 39030,
            "dimensions": 30,
            "output_sha256": digest(target),
            **record,
        },
    )


def scanorama_or_refine(method, seed):
    folder = seed_dir(seed)
    if saved_embedding(folder, method):
        print(f"Reused verified {method} at seed {seed}.", flush=True)
        return
    path = Path(__file__).with_name("07_scanorama_genorefine.py")
    spec = importlib.util.spec_from_file_location("kim_archived_runner", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.OUT, module.SEED = folder, seed
    archived_functions = ARCHIVE / "colon_genodr_functions.py"
    original = read_json(ARCHIVE / "genorefine_run.json")
    if digest(archived_functions) != original["extracted_functions_sha256"]:
        raise ValueError("Archived GenoRefine functions failed the provenance check.")
    module.SOURCE = archived_functions
    if method == "scanorama":
        module.scanorama_run()
    else:
        module.refine_run()


def run_harmony(seed):
    import harmonypy

    folder = seed_dir(seed)
    if saved_embedding(folder, "harmony"):
        return
    meta = load_metadata()
    pca_file = BASE / "pca.npy"
    pca = np.load(pca_file)
    start = time.perf_counter()
    fitted = harmonypy.run_harmony(
        pca, meta, vars_use="donor_id", max_iter_harmony=20, random_state=seed, verbose=True
    )
    corrected = np.asarray(fitted.Z_corr, dtype=np.float32)
    if corrected.shape == pca.T.shape:
        corrected = corrected.T
    save_embedding(
        folder,
        "harmony",
        corrected,
        {
            "seed": seed,
            "batch_key": "donor_id",
            "pca_sha256": digest(pca_file),
            "settings": {"max_iter_harmony": 20},
            "versions": {"harmonypy": version("harmonypy")},
            "elapsed_seconds": time.perf_counter() - start,
        },
    )


def panel_fingerprint(data):
    """Identify the scVI training matrix independently of HDF5 and CSV serialization."""
    matrix = data.X.tocsr(copy=True)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    digestor = sha256()
    for names in (data.obs_names, data.obs["donor_id"], data.var_names):
        encoded = json.dumps(
            list(map(str, names)), ensure_ascii=False, separators=(",", ":")
        ).encode()
        digestor.update(len(encoded).to_bytes(8, "little"))
        digestor.update(encoded)
    for values in (matrix.shape, matrix.indptr, matrix.indices, matrix.data):
        digestor.update(np.asarray(values, dtype="<i8").tobytes())
    return digestor.hexdigest()


def scvi_counts(cfg):
    """Select the same genes and count rows for each independent scVI fit."""
    import anndata as ad

    input_file = ROOT / cfg["input"]
    selection_file = BASE / "gene_selection.csv"
    data = ad.read_h5ad(input_file)
    meta = load_metadata()
    selected = pd.read_csv(selection_file, index_col=0)
    same_cells = np.array_equal(data.obs_names.to_numpy(dtype=str), meta.index.to_numpy(dtype=str))
    same_genes = np.array_equal(
        data.var_names.to_numpy(dtype=str), selected.index.to_numpy(dtype=str)
    )
    if not same_cells or not same_genes:
        raise ValueError("Cell or gene identifiers differ from the original benchmark.")
    genes = selected.index[selected.highly_variable]
    counts = data[:, genes].layers["counts"].tocsr().copy()
    if counts.shape != (39030, 2000) or not np.isfinite(counts.data).all():
        raise ValueError("Unexpected scVI count matrix.")
    if (counts.data < 0).any() or (counts.data != np.rint(counts.data)).any():
        raise ValueError("scVI input must contain nonnegative integer-valued counts.")
    panel = ad.AnnData(X=counts, obs=meta[["donor_id"]].copy(), var=pd.DataFrame(index=genes))
    if panel_fingerprint(panel) != cfg["scvi_training_panel_sha256"]:
        raise ValueError(
            "The selected counts, cell order, donor identities or genes differ from the study."
        )
    return panel


def run_scvi(seeds, cfg):
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    import scvi
    import torch
    from lightning.pytorch import Callback

    class Progress(Callback):
        def on_train_epoch_end(self, trainer, pl_module):
            epoch = trainer.current_epoch + 1
            if epoch % 20 == 0:
                print(f"Completed scVI epoch {epoch} of {trainer.max_epochs}.", flush=True)

    device = "gpu" if torch.cuda.is_available() else "cpu"
    torch.set_float32_matmul_precision("high")
    if device == "cpu":
        torch.set_num_threads(6)
    print(f"scVI device {device}; five-run settings {cfg['scvi']}", flush=True)
    data = scvi_counts(cfg)
    scvi.model.SCVI.setup_anndata(data, batch_key="donor_id")
    options = cfg["scvi"]
    input_digest = digest(ROOT / cfg["input"])
    selection_digest = digest(BASE / "gene_selection.csv")
    # Fix model size and likelihood while changing the training seed across runs.
    model_args = {
        key: options[key] for key in ("n_latent", "n_hidden", "n_layers", "gene_likelihood")
    }
    for seed in seeds:
        folder = seed_dir(seed)
        if saved_embedding(folder, "scvi"):
            continue
        print(f"Training scVI at seed {seed}.", flush=True)
        scvi.settings.seed = seed
        start = time.perf_counter()
        model = scvi.model.SCVI(data, **model_args)
        model.train(
            max_epochs=options["max_epochs"],
            batch_size=options["batch_size"],
            train_size=options["train_size"],
            accelerator=device,
            devices=1,
            enable_progress_bar=False,
            enable_checkpointing=False,
            deterministic=True,
            benchmark=False,
            callbacks=[Progress()],
        )
        embedding = model.get_latent_representation()
        history = {
            name: np.asarray(values).reshape(-1).tolist() for name, values in model.history.items()
        }
        if any(not np.isfinite(values).all() for values in history.values()):
            raise ValueError(f"Nonfinite scVI training history at seed {seed}.")
        save_embedding(
            folder,
            "scvi",
            embedding,
            {
                "seed": seed,
                "batch_key": "donor_id",
                "input_sha256": input_digest,
                "gene_selection_sha256": selection_digest,
                "training_panel_sha256": cfg["scvi_training_panel_sha256"],
                "settings": options,
                "device": torch.cuda.get_device_name(0) if device == "gpu" else device,
                "deterministic_training": True,
                "cudnn_benchmark": False,
                "versions": {"scvi-tools": version("scvi-tools"), "torch": torch.__version__},
                "history": history,
                "elapsed_seconds": time.perf_counter() - start,
            },
        )
        print(f"Completed scVI at seed {seed}.", flush=True)


def main():
    cfg = read_json(CONFIG)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("scanorama", "scanorama_genorefine", "harmony", "scvi"))
    parser.add_argument("seeds", nargs="+", choices=cfg["seeds"], type=int)
    args = parser.parse_args()
    if args.method == "scvi":
        run_scvi(args.seeds, cfg)
        return
    for seed in args.seeds:
        if seed == cfg["archived_seed"]:
            raise ValueError("Use the verified original fit at the archived seed.")
        if args.method == "harmony":
            run_harmony(seed)
        else:
            scanorama_or_refine(args.method, seed)


if __name__ == "__main__":
    main()
