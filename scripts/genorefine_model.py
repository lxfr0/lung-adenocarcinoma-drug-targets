"""
Author: Alexander Rahman
Purpose: Apply the lung study's GenoMap transformation and ConvIDEC refinement.
Inputs: A cells-by-dimensions Scanorama embedding, run settings, seed and output directory.
Outputs: Refined embedding, transfer matrix, training-cell indices and model checkpoints.

This study adapter follows the archived lung training functions. GenoRefine is
credited to Ariana Rahman (https://github.com/arianarahman/GenoRefine). The
GenoMap and ConvIDEC implementations are imported from the genoMap package.
"""

from pathlib import Path

import numpy as np
import pandas as pd


def metric_sample_indices(n_cells, maximum, seed):
    """Retain source order even when fitting requires a subsample."""
    if n_cells <= maximum:
        return np.arange(n_cells, dtype=int)
    rng = np.random.default_rng(seed)
    return np.sort(rng.choice(n_cells, size=maximum, replace=False))


def _project_genomaps(data, transfer, row_count, column_count):
    """Apply the fitted transfer using the pixel order of the training implementation."""
    projected = np.asarray(data) @ (np.asarray(transfer) * row_count * column_count)
    flat = np.zeros((len(projected), row_count * column_count), dtype=np.float32)
    flat[:, : projected.shape[1]] = projected.astype(np.float32, copy=False)
    maps = flat.reshape(len(flat), column_count, row_count).transpose(0, 2, 1)
    return maps[..., np.newaxis]


def run_genodr_on_matrix(matrix, settings, seed, output):
    """Fit on the recorded sample and encode the complete embedding in cell order."""
    from genomap.genomap import construct_genomap_returnT
    from genomap.utils.ConvIDEC import ConvIDEC
    from genomap.utils.gTraj_utils import nearest_divisible_by_four
    from tensorflow.keras.optimizers import Adam

    matrix = np.asarray(matrix, dtype=np.float32)
    n_dim = min(settings["GENODR_NDIM"], matrix.shape[1])
    indices = metric_sample_indices(len(matrix), settings["GENODR_TRAIN_MAX"], seed)
    train_matrix = matrix[indices]
    rows = columns = nearest_divisible_by_four(30)

    # Learn one map on the training rows. Every later cell uses this same layout.
    _, transfer = construct_genomap_returnT(train_matrix, rows, columns, epsilon=0.0, num_iter=200)
    output = Path(output)
    model_dir = output / "models"
    model_dir.mkdir(parents=True, exist_ok=True)
    np.save(output / "genomap_transfer.npy", np.asarray(transfer))
    pd.DataFrame({"cell_index": indices}).to_csv(
        model_dir / "training_cell_indices.csv", index=False
    )
    train_maps = _project_genomaps(train_matrix, transfer, rows, columns)

    # Pretrain the autoencoder, then jointly minimize clustering and reconstruction losses.
    model = ConvIDEC(
        input_shape=train_maps.shape[1:],
        filters=[32, 64, 128, n_dim],
        n_clusters=settings["GENODR_NCLUST"],
    )
    model.compile(optimizer=Adam(), loss=["kld", "mse"], loss_weights=[0.1, 1.0])
    model.pretrain(
        train_maps,
        optimizer="adam",
        epochs=settings["GENODR_PRETRAIN_EPOCHS"],
        batch_size=settings["GENODR_BATCH_SIZE"],
        verbose=1,
        save_dir=str(model_dir),
    )
    model.fit(
        train_maps,
        maxiter=settings["GENODR_MAXITER"],
        batch_size=settings["GENODR_BATCH_SIZE"],
        update_interval=50,
        save_dir=str(model_dir),
    )

    # Encode in bounded batches while retaining the exact input cell order.
    result = np.empty((len(matrix), n_dim), dtype=np.float32)
    chunk_size = settings["GENODR_MAP_CHUNK"]
    for start in range(0, len(matrix), chunk_size):
        stop = min(start + chunk_size, len(matrix))
        maps = _project_genomaps(matrix[start:stop], transfer, rows, columns)
        result[start:stop] = model.encoder.predict(
            maps, batch_size=settings["GENODR_BATCH_SIZE"], verbose=0
        )
        print(f"Encoded {stop:,}/{len(matrix):,} cells", flush=True)
    return result
