"""
Author: Alexander Rahman
Purpose: Recover original Kim UMI counts and recompute whole-transcriptome quality control.
Inputs: GSE131907 gzipped UMI matrix and Kim atlas subset from stage 03.
Outputs: Full-gene Kim H5AD, barcode crosswalk, shared-count comparisons and QC tables.
"""

from pathlib import Path
import gzip
import hashlib
import json
import re
import time
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]


def main():
    start = time.perf_counter()
    source = ROOT / "data/raw/GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"
    output = ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad"
    if output.exists():
        raise FileExistsError("Versioned output exists")
    cfg = json.loads((ROOT / "configs/cohort_selection_v1.json").read_text())
    old = ad.read_h5ad(ROOT / "data/interim/kim_luad_discovery_qc_v1.h5ad")
    obs = old.obs.copy()
    # LuCA appends a dataset suffix to these Kim cell IDs. Check uniqueness after removal.
    normalized_ids = [re.sub(r"-5$", "", str(x)) for x in obs.index]
    if len(set(normalized_ids)) != len(normalized_ids):
        raise ValueError("Nonunique cell mapping")
    original = old.layers["counts"].tocsc()
    symbols = old.var.gene_symbol.astype(str)
    if symbols.duplicated().any():
        raise ValueError("Ambiguous atlas gene symbols")
    lookup = {s: i for i, s in enumerate(symbols)}
    ids = {s: str(i) for s, i in zip(symbols, old.var_names)}
    totals = np.zeros(old.n_obs, dtype=np.float64)
    mito = np.zeros(old.n_obs, dtype=np.float64)
    detected = np.zeros(old.n_obs, dtype=np.int64)
    genes = []
    values = []
    columns = []
    ptr = [0]
    comparison = []
    seen = set()
    print("Matching cell barcodes and streaming full-gene matrix...", flush=True)
    with gzip.open(source, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n\r").split("\t")
        source_cells = header[1:]
        if len(set(source_cells)) != len(source_cells):
            raise ValueError("Duplicate source cells")
        mapping = {x: i for i, x in enumerate(source_cells)}
        missing = [x for x in normalized_ids if x not in mapping]
        if missing:
            raise ValueError(f"Missing original cells: {missing[:5]}")
        select = np.array([mapping[x] for x in normalized_ids])
        pd.DataFrame(
            {
                "atlas_cell_id": obs.index,
                "original_cell_id": normalized_ids,
                "source_column_zero_based": select,
            }
        ).to_csv(ROOT / "results/tables/05_cell_crosswalk.csv", index=False)
        for line in handle:
            gene, raw = line.split("\t", 1)
            if gene in seen:
                raise ValueError("Duplicate original gene: " + gene)
            seen.add(gene)
            row = np.fromstring(raw, sep="\t", dtype=np.float32)
            if len(row) != len(source_cells):
                raise ValueError("Malformed matrix row: " + gene)
            chosen = row[select]
            if (
                not np.isfinite(chosen).all()
                or (chosen < 0).any()
                or (chosen != np.rint(chosen)).any()
            ):
                raise ValueError("Invalid selected counts for " + gene)
            nz = np.flatnonzero(chosen)
            values.append(chosen[nz])
            columns.append(nz.astype(np.int32))
            ptr.append(ptr[-1] + len(nz))
            genes.append(gene)
            totals += chosen
            detected += chosen > 0
            if gene.startswith("MT-"):
                mito += chosen
            if gene in lookup:
                j = lookup[gene]
                a, b = original.indptr[j : j + 2]
                diff = chosen.copy()
                diff[original.indices[a:b]] -= original.data[a:b]
                comparison.append(
                    {
                        "gene_symbol": gene,
                        "mismatched_cells": int(np.count_nonzero(diff)),
                        "max_absolute_difference": float(np.max(abs(diff))),
                    }
                )
            if len(genes) % 2000 == 0:
                print(f"Processed {len(genes)} genes", flush=True)
    # Reaching EOF verifies gzip CRC as part of the same pass.
    comp = pd.DataFrame(comparison)
    comp.to_csv(ROOT / "results/tables/05_shared_gene_count_comparison.csv", index=False)
    counts = sparse.csr_matrix(
        (np.concatenate(values), np.concatenate(columns), np.array(ptr)),
        shape=(len(genes), len(obs)),
    ).T.tocsr()
    del values, columns, original, old
    obs["original_cell_id"] = normalized_ids
    obs["original_total_counts"] = totals
    obs["original_n_genes"] = detected
    obs["original_mito_counts"] = mito
    obs["original_mito_fraction"] = np.divide(
        mito, totals, out=np.zeros_like(mito), where=totals > 0
    )
    n_mito = sum(g.startswith("MT-") for g in genes)
    if n_mito == 0:
        raise ValueError("Original matrix also lacks mitochondrial genes")
    obs["original_basic_qc_pass"] = (
        (detected >= cfg["qc"]["min_genes"])
        & (totals > 0)
        & (obs.original_mito_fraction <= cfg["qc"]["max_mito_fraction"])
    )
    obs["mitochondrial_qc_available"] = True
    obs["production_qc_complete"] = False  # Further doublet/robustness review remains distinct.
    obs.to_csv(ROOT / "results/tables/05_original_cell_qc.csv")
    obs.groupby(["sample", "donor_id"]).agg(
        cells_before=("original_basic_qc_pass", "size"),
        cells_after=("original_basic_qc_pass", "sum"),
        median_mito=("original_mito_fraction", "median"),
        max_mito=("original_mito_fraction", "max"),
        median_genes=("original_n_genes", "median"),
    ).to_csv(ROOT / "results/tables/05_original_sample_qc.csv")
    keep = obs.original_basic_qc_pass.to_numpy()
    counts = counts[keep]
    norm = sparse.diags(10000 / np.asarray(counts.sum(axis=1)).ravel()).dot(counts).tocsr()
    np.log1p(norm.data, out=norm.data)
    norm.sort_indices()
    var = pd.DataFrame(
        {"gene_symbol": genes, "atlas_ensembl_id": [ids.get(g, "") for g in genes]},
        index=pd.Index(genes, name="gene_symbol_index"),
    )
    h = hashlib.sha256()
    with source.open("rb") as f:
        for block in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(block)
    report = {
        "source": str(source),
        "source_sha256": h.hexdigest(),
        "gzip_crc_verified": True,
        "source_cells": len(source_cells),
        "selected_cells_before": len(obs),
        "selected_cells_after": int(keep.sum()),
        "donors_after": int(obs.loc[keep, "donor_id"].nunique()),
        "original_genes": len(genes),
        "mitochondrial_genes": n_mito,
        "shared_genes_compared": len(comp),
        "shared_gene_cell_mismatches": int(comp.mismatched_cells.sum()),
        "mitochondrial_qc_resolved": True,
        "validation_used": False,
        "discovery_rerun": False,
        "limitations": "Source is published filtered matrix, not unfiltered droplets. Atlas-preselected cells only. No fresh doublet detection.",
        "elapsed_seconds": time.perf_counter() - start,
    }
    new = ad.AnnData(X=norm, obs=obs.loc[keep].copy(), var=var)
    new.layers["counts"] = counts
    new.uns["original_count_recovery"] = report
    print("Writing full-gene count-preserving object...", flush=True)
    new.write_h5ad(output, compression="gzip")
    (ROOT / "results/reports/05_original_count_recovery.json").write_text(
        json.dumps(report, indent=2)
    )
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
