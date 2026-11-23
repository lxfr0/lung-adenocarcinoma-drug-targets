"""
Author: Alexander Rahman
Purpose: Integrate Kim donors with Scanorama and fit the archived GenoRefine model on the embedding.
Inputs: Stage 04 original-count gene selection, cell order, Kim H5AD and study model functions.
Outputs: Scanorama and refined embeddings, model weights, training configuration and source digests.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ["NUMBA_CACHE_DIR"] = str(ROOT / "tmp/numba_cache")
os.environ["TF_USE_LEGACY_KERAS"] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["PYTHONHASHSEED"] = "42"
os.environ.setdefault("TF_DETERMINISTIC_OPS", "1")
for key in [
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "TF_NUM_INTRAOP_THREADS",
    "TF_NUM_INTEROP_THREADS",
]:
    os.environ.setdefault(key, "4")
import argparse
import importlib.util
import hashlib
import json
import random
import time
from importlib.metadata import version
import numpy as np
import pandas as pd

BASE = ROOT / "results/benchmarks/original_counts_v2"
OUT = ROOT / "results/benchmarks/scanorama_genorefine_v1"
SOURCE = Path(__file__).with_name("genorefine_model.py")
SEED = 42


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2), encoding="utf-8")


def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(BASE / "cell_metadata.csv", index_col=0)
    assert meta.index.is_unique and len(meta) == 39030 and meta.donor_id.nunique() == 11
    if (OUT / "cell_metadata.csv").exists():
        assert pd.read_csv(OUT / "cell_metadata.csv", index_col=0).equals(meta)
    else:
        meta.to_csv(OUT / "cell_metadata.csv", index_label="cell_id")
    return meta


def scanorama_run():
    import anndata as ad
    import scanorama

    meta = prepare()
    target = OUT / "scanorama.npy"
    if target.exists():
        raise FileExistsError(target)
    start = time.perf_counter()
    cfg = json.loads((ROOT / "configs/exploratory_benchmark_v2.json").read_text())
    expected = json.loads((ROOT / cfg["input_verification"]).read_text())["output_sha256"]
    assert sha(ROOT / cfg["input"]) == expected
    data = ad.read_h5ad(ROOT / cfg["input"])
    assert data.obs_names.equals(meta.index)
    selected = pd.read_csv(BASE / "gene_selection.csv", index_col=0)
    assert selected.index.equals(data.var_names)
    genes = selected.index[selected.highly_variable]
    matrices, gene_lists, indices = [], [], []
    for donor in meta.donor_id.astype(str).unique():
        idx = np.flatnonzero(meta.donor_id.astype(str).eq(donor))
        matrices.append(data[idx, genes].X.copy())
        gene_lists.append(genes.to_numpy())
        indices.append(idx)
    del data
    # Fit 100 dimensions and retain the first 30. Place each donor's coordinates
    # back into the original cell order for the downstream comparisons.
    settings = dict(
        return_dimred=True,
        dimred=100,
        hvg=None,
        seed=SEED,
        knn=20,
        sigma=15,
        alpha=0.1,
        batch_size=5000,
        approx=True,
        verbose=2,
    )
    print("Running Scanorama across 11 discovery donors...", flush=True)
    embeddings, _, common = scanorama.correct(matrices, gene_lists, **settings)
    assert len(common) == 2000 and set(common) == set(genes)
    result = np.empty((len(meta), 30), dtype=np.float32)
    for idx, values in zip(indices, embeddings):
        assert values.shape[0] == len(idx) and values.shape[1] >= 30
        result[idx] = values[:, :30]
    assert np.isfinite(result).all()
    np.save(target, result)
    save_json(
        OUT / "scanorama_run.json",
        dict(
            status="complete",
            input_sha256=expected,
            cells=len(meta),
            donors=11,
            dimensions=30,
            fit_dimensions=100,
            hvg_selection_sha256=sha(BASE / "gene_selection.csv"),
            settings=settings,
            output_sha256=sha(target),
            elapsed_seconds=time.perf_counter() - start,
            versions={n: version(n) for n in ["scanorama", "numpy", "scipy", "anndata"]},
            validation_used=False,
            labels_used_for_fitting=False,
        ),
    )
    print("Scanorama embedding saved.", flush=True)


def refine_run():
    meta = prepare()
    target = OUT / "scanorama_genorefine.npy"
    if target.exists():
        raise FileExistsError(target)
    original = json.loads((OUT / "scanorama_run.json").read_text())
    assert sha(OUT / "scanorama.npy") == original["output_sha256"]
    matrix = np.load(OUT / "scanorama.npy")
    assert matrix.shape == (len(meta), 30) and np.isfinite(matrix).all()
    # External cohort runs reuse this same source snapshot after checking its digest.
    snapshot = OUT / "colon_genodr_functions.py"
    snapshot.write_bytes(SOURCE.read_bytes())
    spec = importlib.util.spec_from_file_location("lung_genorefine_model", snapshot)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    # Record upstream source files in their actual training environment. Evaluation can then
    # verify the manifest even when it runs under a separate scientific Python environment.
    from importlib.metadata import distribution

    package = distribution("genomap").locate_file("genomap")
    dependencies = [
        "genomap.py",
        "utils/ConvIDEC.py",
        "utils/ConvDEC.py",
        "utils/FcDEC.py",
        "utils/gTraj_utils.py",
    ]
    save_json(
        OUT / "dependency_source_hashes.json",
        [{"path": "genomap/" + name, "sha256": sha(package / name)} for name in dependencies],
    )
    import tensorflow as tf

    random.seed(SEED)
    np.random.seed(SEED)
    tf.random.set_seed(SEED)
    tf.config.experimental.enable_op_determinism()
    # Use the lung study training settings and retain the learned transfer matrix for inspection.
    params = dict(
        GENODR_NDIM=32,
        GENODR_NCLUST=20,
        GENODR_TRAIN_MAX=50000,
        GENODR_PRETRAIN_EPOCHS=5,
        GENODR_MAXITER=300,
        GENODR_BATCH_SIZE=256,
        GENODR_MAP_CHUNK=5000,
    )
    save_json(
        OUT / "genorefine_configuration.json",
        dict(
            settings=params,
            seed=SEED,
            implementation="GenoRefine = genoMap + ConvIDEC autoencoder (GenoDR)",
            colon_source=SOURCE.relative_to(ROOT).as_posix(),
            colon_source_sha256=sha(SOURCE),
            extracted_functions_sha256=sha(snapshot),
            training_cells=len(meta),
            validation_used=False,
            labels_used_for_fitting=False,
        ),
    )
    start = time.perf_counter()
    result = model.run_genodr_on_matrix(matrix, params, SEED, OUT)
    assert result.shape == (len(meta), 30) and np.isfinite(result).all()
    np.save(target, result)
    save_json(
        OUT / "genorefine_run.json",
        dict(
            status="complete",
            implementation="GenoRefine = genoMap + ConvIDEC autoencoder (GenoDR)",
            colon_source=SOURCE.relative_to(ROOT).as_posix(),
            colon_source_sha256=sha(SOURCE),
            extracted_functions_sha256=sha(snapshot),
            settings=params,
            seed=SEED,
            input_sha256=sha(OUT / "scanorama.npy"),
            output_sha256=sha(target),
            cells=len(meta),
            training_cells=len(meta),
            dimensions=30,
            elapsed_seconds=time.perf_counter() - start,
            versions={n: version(n) for n in ["tensorflow", "tf-keras", "genomap", "numpy"]},
            validation_used=False,
            labels_used_for_fitting=False,
        ),
    )
    print("GenoRefine embedding saved.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["scanorama", "refine"])
    args = parser.parse_args()
    {"scanorama": scanorama_run, "refine": refine_run}[args.stage]()
