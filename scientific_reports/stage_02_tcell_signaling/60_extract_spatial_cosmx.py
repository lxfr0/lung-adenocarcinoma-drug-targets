"""
Author: Alexander Rahman
Purpose: Extract focal counts, cell types, niches and coordinates for the published seven CosMx LUAD sections.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import fsspec
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


ROOT = Path(__file__).resolve().parents[1]


SNAPSHOT = "5494a62f93d612cbc8a4ef773dc82f6b1e7a1218"
FILE = "nanostring_lung_annotated_filtered.h5ad"
URL = f"https://huggingface.co/datasets/theislab/SpatialCorpus-110M/resolve/{SNAPSHOT}/{FILE}"
LAYER = "layers/raw"
GENES = ("CXCL12", "CXCR4", "APP", "CD74")
SECTION_NAMES = {
    0: "Lung5_Rep1", 1: "Lung5_Rep2", 2: "Lung5_Rep3", 3: "Lung6",
    4: "Lung9_Rep1", 5: "Lung9_Rep2", 6: "Lung12", 7: "Lung13",
}
LUAD_DONORS = {"Lung5", "Lung9", "Lung12", "Lung13"}
UM_PER_PIXEL = 0.18


def open_source(path, metadata=False):
    if path:
        return Path(path).open("rb")
    block_mb = 2 if metadata else 8
    return fsspec.open(
        URL, block_size=block_mb * 1024**2, cache_type="blockcache",
        cache_options={"maxblocks": 48 if metadata else 12}, timeout=90,
    ).open()


def annotation(dataset):
    if isinstance(dataset, h5py.Group):
        values = dataset["categories"]
        categories = values.asstr()[:] if h5py.check_string_dtype(values.dtype) else values[:]
        codes = dataset["codes"][:]
        if np.any(codes < 0):
            raise ValueError(f"Missing required labels in {dataset.name}")
        return categories[codes]
    return dataset.asstr()[:] if h5py.check_string_dtype(dataset.dtype) else dataset[:]


def read_counts(path, name, begin, end, features, n_features):
    print(f"Reading counts for {name}", flush=True)
    with open_source(path) as stream, h5py.File(stream, "r") as source:
        counts = source[LAYER]
        pointers = counts["indptr"][begin:end + 1]
        left, right = int(pointers[0]), int(pointers[-1])
        indices = counts["indices"][left:right]
        values = counts["data"][left:right]
        matrix = csr_matrix(
            (values, indices, pointers - left), shape=(end - begin, n_features)
        )
        selected = matrix[:, features].toarray()
    if not np.isfinite(selected).all() or np.any(selected < 0) or np.any(selected != np.rint(selected)):
        raise ValueError(f"Expected nonnegative integer raw counts for {name}")
    print(f"Extracted {name}: {end - begin:,} cells", flush=True)
    return name, selected.astype(np.int32)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--h5ad", help="Optional local copy of the pinned H5AD")
    args.add_argument("--workers", type=int, default=4)
    args.add_argument("--output", type=Path, default=ROOT / "data/spatial/he_cosmx/focal_cells.csv.gz")
    options = args.parse_args()
    print("Reading published section, cell-type and niche annotations", flush=True)
    with open_source(options.h5ad, metadata=True) as stream, h5py.File(stream, "r") as source:
        obs = source["obs"]
        symbols = annotation(source["var/index"])
        features = []
        for gene in GENES:
            matches = np.flatnonzero(symbols == gene)
            if len(matches) != 1:
                raise ValueError(f"Expected one panel feature for {gene}, found {len(matches)}")
            features.append(matches[0])
        library = annotation(obs["library_key"])
        if set(library) != set(SECTION_NAMES):
            raise ValueError("Unexpected library keys in the pinned data")
        frame = pd.DataFrame({
            "cell_id": np.arange(len(library)),
            "donor": annotation(obs["donor_id"]),
            "section": pd.Series(library).map(SECTION_NAMES),
            "x_um": annotation(obs["CenterX_global_px"]) * UM_PER_PIXEL,
            "y_um": annotation(obs["CenterY_global_px"]) * UM_PER_PIXEL,
            "cell_type": annotation(obs["author_cell_type"]),
            "niche": annotation(obs["niche"]),
            "n_genes": annotation(obs["n_genes"]),
        })

    chunks = {}
    for key, name in SECTION_NAMES.items():
        idx = np.flatnonzero(library == key)
        donor = name.split("_")[0]
        if not frame.iloc[idx]["donor"].eq(donor).all() or len(idx) != idx[-1] - idx[0] + 1:
            raise ValueError(f"Unexpected donor or noncontiguous rows for {name}")
        if donor in LUAD_DONORS:
            chunks[name] = (int(idx[0]), int(idx[-1]) + 1)

    print(f"Found {len(chunks)} LUAD sections. Reading selected row ranges.", flush=True)
    with ProcessPoolExecutor(max_workers=options.workers) as executor:
        pending = [
            executor.submit(read_counts, options.h5ad, name, first, last, features, len(symbols))
            for name, (first, last) in chunks.items()
        ]
        sections = []
        for future in pending:
            name, counts = future.result()
            first, last = chunks[name]
            subset = frame.iloc[first:last].copy()
            for column, values in zip(GENES, counts.T):
                subset[column] = values
            sections.append(subset)
    cells = pd.concat(sections, ignore_index=True)
    if cells.duplicated(["section", "cell_id"]).any() or not np.isfinite(cells[["x_um", "y_um"]]).all().all():
        raise ValueError("Duplicate within-section IDs or invalid spatial coordinates")
    options.output.parent.mkdir(parents=True, exist_ok=True)
    partial = options.output.with_name(options.output.name + ".tmp")
    cells.to_csv(partial, index=False, compression={"method": "gzip", "mtime": 0})
    partial.replace(options.output)
    summary = {
        "source_url": URL,
        "source_snapshot": SNAPSHOT,
        "raw_count_layer": LAYER,
        "pixel_to_um": UM_PER_PIXEL,
        "coordinate_fields": ["CenterX_global_px", "CenterY_global_px"],
        "subtype_evidence": "https://doi.org/10.1038/s41587-022-01483-z",
        "subtype_table": "Table S6",
        "cell_id": "Zero-based row index in the pinned H5AD",
        "section_counts": cells.groupby(["donor", "section"]).size().reset_index(name="cells").to_dict("records"),
        "extract_sha256": hashlib.sha256(options.output.read_bytes()).hexdigest(),
    }
    options.output.with_name("source_manifest.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {len(cells):,} cells to {options.output}", flush=True)


if __name__ == "__main__":
    main()
