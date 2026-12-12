"""Prepare measured Xenium targets and centroids for one documented LUAD patient.

Author: Alexander Rahman
Purpose: Convert a public Xenium cell matrix and centroid table to the common
spatial-analysis schema with marker-based broad cell labels.
"""

import argparse
import gzip
import hashlib
from importlib import import_module
import json
from pathlib import Path

import h5py
import pandas as pd
from scipy.sparse import csc_matrix


markers = import_module("60_extract_qiao_spatial")
SUPPLEMENTAL_MARKERS = {
    "Fibroblast": ("DPT", "PI16", "CCDC80", "MFAP5", "FBLN2", "FAP"),
    "Epithelial": ("MUC1", "CLDN4", "KRT17", "NKX2-1", "SCGB3A2"),
    "Myeloid": ("LST1", "CSF1R", "FCGR3A", "MSR1", "CD163"),
    "Endothelial": ("KDR", "EMCN", "CLDN5", "FLT1", "ESAM"),
}


def load_features(path):
    requested = {*markers.FOCAL, *(gene for group in markers.MARKERS.values() for gene in group)}
    requested.update(gene for group in SUPPLEMENTAL_MARKERS.values() for gene in group)
    with h5py.File(path) as stream:
        matrix = stream["matrix"]
        names = matrix["features/name"].asstr()[:]
        types = matrix["features/feature_type"].asstr()[:]
        features = [i for i, name in enumerate(names) if name in requested and types[i] == "Gene Expression"]
        data = csc_matrix((matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
                          shape=tuple(matrix["shape"][:]))
        counts = pd.DataFrame(data[features].T.toarray(), columns=names[features], index=matrix["barcodes"].asstr()[:])
    if counts.columns.duplicated().any() or counts.index.duplicated().any():
        raise ValueError("Xenium counts contain duplicate feature symbols or cell barcodes")
    if not {"CXCL12", "CXCR4"} <= set(counts.columns) or not {"CD3D", "CD3E"} & set(counts.columns):
        raise ValueError("The primary targets and T-cell markers must be measured")
    return counts.rename_axis("cell_id").reset_index()


def label_xenium(cells):
    # Use the original panel if it measures a usable marker set. Supplement
    # targeted panels with fewer than two of the original lineage markers.
    available = {}
    for lineage, original in markers.MARKERS.items():
        measured = [gene for gene in original if gene in cells]
        if len(measured) < 2:
            measured.extend(gene for gene in SUPPLEMENTAL_MARKERS.get(lineage, ()) if gene in cells)
        available[lineage] = measured
    gates = pd.DataFrame({label: cells[genes].gt(0).sum(axis=1).ge(2) for label, genes in available.items()})
    gates["T cell"] &= cells[[gene for gene in ("CD3D", "CD3E") if gene in cells]].gt(0).any(axis=1)
    number = gates.sum(axis=1)
    cells["cell_type"] = "Unassigned"
    for lineage in available:
        cells.loc[gates[lineage] & number.eq(1), "cell_type"] = lineage
    cells.loc[number.gt(1), "cell_type"] = "Mixed markers"
    return cells, available


def extract(args):
    counts = load_features(args.matrix)
    columns = ["cell_id", "x_centroid", "y_centroid", "transcript_counts"]
    opener = gzip.open if args.cells.suffix == ".gz" else open
    with opener(args.cells, "rb") as stream:
        positions = pd.read_parquet(stream, columns=columns)
    positions["cell_id"] = positions["cell_id"].astype(str)
    cells = counts.merge(positions, on="cell_id", validate="one_to_one", how="outer", indicator=True)
    if not cells["_merge"].eq("both").all():
        raise ValueError("Xenium count and centroid cell IDs differ")
    cells = cells.loc[cells["transcript_counts"].ge(10)].copy()
    cells, available = label_xenium(cells)
    cells = cells.rename(columns={"x_centroid": "x_um", "y_centroid": "y_um"})
    cells = cells.assign(study=args.study, platform="Xenium", donor=args.donor, section=args.section,
                         niche="unclassified")
    ids = ["study", "platform", "donor", "section", "cell_id", "x_um", "y_um", "cell_type", "niche"]
    genes = [gene for gene in markers.FOCAL if gene in cells]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    cells[ids + genes].to_csv(args.output, index=False, compression={"method": "gzip", "mtime": 0})
    manifest = {"study": args.study, "donor": args.donor, "section": args.section,
                "source": args.source, "focal_genes_measured": genes,
                "label_method": "Two observed markers, CD3D/E for T cells, no ambiguous coassignments, >=10 total Xenium transcripts",
                "measured_lineage_markers": available,
                "cell_type_counts": cells["cell_type"].value_counts().to_dict()}
    with args.output.open("rb") as f:
        manifest["output_sha256"] = hashlib.file_digest(f, "sha256").hexdigest()
    args.output.with_name(f"{args.output.name}.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--cells", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--study", required=True)
    parser.add_argument("--donor", required=True)
    parser.add_argument("--section", required=True)
    parser.add_argument("--source", required=True)
    extract(parser.parse_args())


if __name__ == "__main__":
    main()
