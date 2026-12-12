"""Extract Qiao's deposited LUAD biopsy and assign broad marker labels.

Author: Alexander Rahman
Purpose: Prepare focal counts, coordinates, and marker-based cell labels for
the GSE287472 CosMx biopsy used by the spatial proximity analysis.
"""

import argparse
import io
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd


FOCAL = ("CXCL12", "CXCR4", "APP", "CD74")
MARKERS = {
    "T cell": ("CD3D", "CD3E", "CD2", "CD8A", "CD4", "LCK"),
    "Fibroblast": ("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
    "Epithelial": ("EPCAM", "KRT7", "KRT8", "KRT18", "KRT19"),
    "Myeloid": ("CD68", "LYZ", "C1QC", "TYROBP"),
    "B cell": ("CD79A", "MS4A1", "CD19"),
    "Endothelial": ("PECAM1", "VWF", "CD93"),
}
PACKAGE = Path(__file__).resolve().parents[1]
R_PROGRAM = """
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
con <- gzcon(gzfile(args[[1]], "rb"))
object <- readRDS(con)
close(con)
metadata <- attr(object, "meta.data")
assay <- attr(object, "assays")$Nanostring
rna <- attr(assay, "layers")$counts
layer_members <- function(map) rownames(map)[as.vector(map[, "counts"])]
features <- layer_members(attr(assay, "features"))
cells <- layer_members(attr(assay, "cells"))
centroids <- attr(attr(object, "images")[[1]], "boundaries")$centroids
centroid_rows <- match(cells, attr(centroids, "cells"))
stopifnot(length(cells) == ncol(rna), length(features) == nrow(rna))
stopifnot(identical(cells, rownames(metadata)), !anyNA(centroid_rows))
xys <- attr(centroids, "coords")[centroid_rows, , drop = FALSE]
selected <- intersect(strsplit(args[[2]], ",", fixed = TRUE)[[1]], features)
counts <- as.matrix(t(rna[match(selected, features), , drop = FALSE]))
colnames(counts) <- selected
out <- data.frame(cell_id = cells, donor = metadata$donor, section = metadata$sample.id,
                  fov = as.integer(sub("^FOV", "", metadata$fov)),
                  x_px = xys[, 1], y_px = xys[, 2], n_genes = metadata$nFeature_Nanostring)
write.csv(cbind(out, counts), stdout(), row.names = FALSE)
"""


def pixel_scale(source):
    raw = pd.read_csv(next(source.glob("*_metadata_file.csv.gz")), usecols=["Area", "Area.um2"])
    scale = np.sqrt(raw["Area.um2"] / raw["Area"])
    scale = scale[np.isfinite(scale)]
    if scale.empty or not np.allclose(scale, scale.median(), rtol=1e-4):
        raise ValueError("Pixel areas do not define one consistent conversion")
    return float(scale.median())


def extract_biopsy(source, rscript):
    genes = (*FOCAL, *(gene for group in MARKERS.values() for gene in group))
    run = subprocess.run(
        [rscript, "--vanilla", "-", str(source / "GSM8746298_SMI_LCO.RDS.gz"), ",".join(genes)],
        input=R_PROGRAM,
        text=True,
        capture_output=True,
    )
    if run.returncode:
        raise RuntimeError(run.stderr.strip() or f"Rscript exited with status {run.returncode}")
    cells = pd.read_csv(io.StringIO(run.stdout))
    if set(cells["section"]) != {"LCO_ca"} or cells["cell_id"].duplicated().any():
        raise ValueError("Unexpected sample membership or duplicated cells in the RDS")
    if any(gene not in cells for gene in FOCAL):
        raise ValueError("One or more focal genes are missing from the RDS")
    scale = pixel_scale(source)
    cells["x_um"] = cells["x_px"] * scale
    cells["y_um"] = cells["y_px"] * scale
    return cells, scale


def label_cells(cells):
    marker_counts = pd.DataFrame({
        label: cells[[gene for gene in genes if gene in cells]].gt(0).sum(axis=1)
        for label, genes in MARKERS.items()
    })
    qualified = marker_counts.ge(2)
    qualified["T cell"] &= cells[["CD3D", "CD3E"]].gt(0).any(axis=1)
    cells["cell_type"] = "Unassigned"
    for label in MARKERS:
        unique = qualified[label] & qualified.sum(axis=1).eq(1)
        cells.loc[unique, "cell_type"] = label
    cells.loc[qualified.sum(axis=1).gt(1), "cell_type"] = "Mixed markers"
    return cells


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=PACKAGE / "data/spatial/GSE287472")
    parser.add_argument("--output", type=Path, default=PACKAGE / "data/spatial/qiao")
    parser.add_argument("--rscript", default=shutil.which("Rscript"))
    args = parser.parse_args()
    if not args.rscript:
        parser.error("Rscript must be on PATH or supplied via --rscript")
    cells, scale = extract_biopsy(args.source, args.rscript)
    cells = label_cells(cells)
    args.output.mkdir(parents=True, exist_ok=True)
    cells.to_csv(args.output / "focal_cells.csv.gz", compression={"method": "gzip", "mtime": 0}, index=False)
    manifest = {
        "accession": "GSE287472 / GSM8746298",
        "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287472",
        "object": "GSM8746298_SMI_LCO.RDS.gz",
        "sample": "LCO_ca",
        "cells": len(cells),
        "fields": int(cells["fov"].nunique()),
        "pixel_to_um": scale,
        "pixel_scale_basis": "sqrt(Area.um2 / Area) in the submitted modern CosMx run metadata",
        "label_basis": "Independently assigned from at least two detected markers, with a CD3D/E requirement for T cells and ambiguous calls retained as mixed.",
        "epithelial_scope": "Epithelial markers identify a tumor-rich-neighborhood proxy within the malignant biopsy.",
        "markers": {label: [gene for gene in genes if gene in cells] for label, genes in MARKERS.items()},
        "cell_type_counts": cells["cell_type"].value_counts().to_dict(),
    }
    (args.output / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
