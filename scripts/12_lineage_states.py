"""
Author: Alexander Rahman
Purpose: Define lineage-specific Leiden states and freeze discovery signatures.
Inputs: Kim counts, atlas gene map, count concordance and the two Scanorama embeddings.
Outputs: Cell assignments, shared gene universe, signatures and checksummed freeze.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ["NUMBA_CACHE_DIR"] = str(ROOT / "tmp/numba_cache")
for k in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"]:
    os.environ.setdefault(k, "4")
import json
import hashlib
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

RUN = ROOT / "results/benchmarks/scanorama_genorefine_v1"
OUT = ROOT / "results/discovery/lineage_states_v1"
GROUPS = {
    "T_NK": ["T cell CD4", "T cell CD8", "T cell regulatory", "NK cell"],
    "Myeloid": [
        "Macrophage",
        "Macrophage alveolar",
        "Monocyte",
        "cDC1",
        "cDC2",
        "pDC",
        "DC mature",
    ],
    "B_plasma": ["B cell", "Plasma cell"],
    "Epithelial": [
        "Tumor cells",
        "Alveolar cell type 1",
        "Alveolar cell type 2",
        "Club",
        "Ciliated",
        "transitional club/AT2",
    ],
    "Stromal": ["Stromal"],
    "Endothelial": ["Endothelial cell"],
    "Mast": ["Mast cell"],
}
CFG = {
    "seed": 42,
    "neighbors": 15,
    "resolution": 0.5,
    "lineages": GROUPS,
    "minimum_lineage_cells": 300,
    "minimum_paired_donors": 5,
    "minimum_group_cells_per_donor": 10,
    "minimum_detection": 0.1,
    "minimum_median_log2cpm_difference": 0.5,
    "minimum_positive_donor_fraction": 0.8,
    "signature_genes": 20,
    "minimum_genes_each_anchor_and_test": 5,
    "exclude_discrepant_source_genes": True,
    "primary_method": "scanorama_genorefine",
    "sensitivity_method": "scanorama",
    "validation_expression_used": False,
    "annotation_role": "Atlas major labels define broad subsets only; state clusters are unsupervised within each subset.",
    "anchor_test_split": "SHA256(gene symbol), last hex digit even = anchor; odd = test. Globally disjoint.",
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "freeze.json").exists():
        raise FileExistsError("Frozen signatures already exist")
    (OUT / "configuration.json").write_text(json.dumps(CFG, indent=2))
    data = ad.read_h5ad(ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad")
    meta = pd.read_csv(RUN / "cell_metadata.csv", index_col=0)
    assert data.obs_names.equals(meta.index)
    assert data.obs.study.eq("Kim_Lee_2020").all()
    # Gene identity is metadata, read without any held-out expression.
    gm = pd.read_csv(ROOT / "results/tables/01_atlas_gene_map.csv")
    print("Atlas map columns", gm.columns.tolist(), flush=True)
    symbol_col = "symbol"
    available = set(gm.loc[~gm[symbol_col].duplicated(keep=False), symbol_col])
    comparison = pd.read_csv(ROOT / "results/tables/05_shared_gene_count_comparison.csv")
    print("Count comparison columns", comparison.columns.tolist(), flush=True)
    # Exclude ambiguous symbols and genes whose shared counts differ between sources.
    discrepant = set(comparison.loc[comparison["mismatched_cells"].gt(0), "gene_symbol"])
    genes = data.var.gene_symbol.astype(str).to_numpy()
    common = np.array([g in available and g not in discrepant for g in genes])
    assert common.sum() > 15000
    counts = data.layers["counts"][:, common].tocsr()
    symbols = genes[common]
    pd.Series(symbols, name="gene_symbol").to_csv(OUT / "shared_gene_universe.csv", index=False)
    counts = sparse.csr_matrix(counts, dtype=np.float64)
    excluded = pd.Series(symbols).str.match(r"^(MT-|RPL|RPS|IG[HKL][VDJ])").to_numpy()
    excluded = excluded | np.isin(symbols, ["XIST", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY"])
    donors = meta.donor_id.astype(str).to_numpy()
    lineages = meta.cell_type_major.map({t: g for g, ts in GROUPS.items() for t in ts}).fillna(
        "unassigned"
    )
    lineages.to_csv(OUT / "cell_lineages.csv", index_label="cell_id")
    states = []
    signature_rows = []
    assignments = meta.copy()
    assignments["lineage"] = lineages
    for method in ["scanorama", "scanorama_genorefine"]:
        z = np.load(RUN / f"{method}.npy")
        assert z.shape == (len(meta), 30)
        assignments[method + "_state"] = "unassigned"
        for lineage in GROUPS:
            select = lineages.eq(lineage).to_numpy()
            idx = np.flatnonzero(select)
            if len(idx) < CFG["minimum_lineage_cells"]:
                continue
            print(method, lineage, len(idx), flush=True)
            a = ad.AnnData(X=np.empty((len(idx), 0), dtype=np.float32), obs=meta.iloc[idx].copy())
            a.obsm["z"] = z[idx]
            sc.pp.neighbors(a, n_neighbors=CFG["neighbors"], use_rep="z", random_state=42)
            sc.tl.leiden(
                a,
                resolution=CFG["resolution"],
                random_state=42,
                flavor="igraph",
                n_iterations=2,
                directed=False,
            )
            labels = a.obs.leiden.astype(str).to_numpy()
            assignments.loc[select, method + "_state"] = [lineage + "_" + c for c in labels]
            for cluster in sorted(set(labels)):
                state = lineage + "_" + cluster
                inside = np.zeros(len(meta), dtype=bool)
                inside[idx[labels == cluster]] = True
                outside = select & ~inside
                diff = []
                paired = []
                for donor in np.unique(donors):
                    x = inside & (donors == donor)
                    y = outside & (donors == donor)
                    if min(x.sum(), y.sum()) < CFG["minimum_group_cells_per_donor"]:
                        continue
                    cx = np.asarray(counts[x].sum(axis=0)).ravel()
                    cy = np.asarray(counts[y].sum(axis=0)).ravel()
                    diff.append(np.log2(1 + 1e6 * cx / cx.sum()) - np.log2(1 + 1e6 * cy / cy.sum()))
                    paired.append(donor)
                dc = pd.Series(donors[inside]).value_counts()
                row = {
                    "method": method,
                    "state": state,
                    "lineage": lineage,
                    "cells": int(inside.sum()),
                    "donors": len(dc),
                    "largest_donor_fraction": float(dc.max() / dc.sum()),
                    "paired_donors": len(paired),
                }
                if len(paired) < CFG["minimum_paired_donors"]:
                    states.append({**row, "status": "insufficient_donor_pairs"})
                    continue
                diff = np.asarray(diff)
                detect = np.asarray((counts[inside] > 0).mean(axis=0)).ravel()
                table = pd.DataFrame(
                    {
                        "gene_symbol": symbols,
                        "median_log2cpm_difference": np.median(diff, axis=0),
                        "positive_donor_fraction": (diff > 0).mean(axis=0),
                        "detection_fraction": detect,
                        "excluded": excluded,
                    }
                )
                table["candidate"] = (
                    table.median_log2cpm_difference.ge(0.5)
                    & table.positive_donor_fraction.ge(0.8)
                    & table.detection_fraction.ge(0.1)
                    & ~excluded
                )
                table = table.sort_values(
                    [
                        "candidate",
                        "positive_donor_fraction",
                        "median_log2cpm_difference",
                        "gene_symbol",
                    ],
                    ascending=[False, False, False, True],
                )
                table.to_csv(OUT / f"{method}_{state}_markers.csv", index=False)
                selected = table[table.candidate].head(CFG["signature_genes"]).copy()
                selected["partition"] = selected.gene_symbol.map(
                    lambda g: (
                        "anchor"
                        if int(hashlib.sha256(g.encode()).hexdigest()[-1], 16) % 2 == 0
                        else "test"
                    )
                )
                n_anchor = int(selected.partition.eq("anchor").sum())
                n_test = int(selected.partition.eq("test").sum())
                eligible = min(n_anchor, n_test) >= CFG["minimum_genes_each_anchor_and_test"]
                states.append(
                    {
                        **row,
                        "status": "frozen_candidate"
                        if eligible
                        else "insufficient_split_signature",
                        "candidate_genes": int(table.candidate.sum()),
                        "anchor_genes": n_anchor,
                        "test_genes": n_test,
                        "top_genes": ";".join(selected.gene_symbol.head(6)),
                    }
                )
                if eligible:
                    selected.insert(0, "state", state)
                    selected.insert(0, "method", method)
                    selected["lineage"] = lineage
                    signature_rows.append(selected)
            assignments.to_csv(OUT / "cell_state_assignments.csv", index_label="cell_id")
            pd.DataFrame(states).to_csv(OUT / "state_summary.csv", index=False)
    signatures = pd.concat(signature_rows, ignore_index=True)
    signatures.to_csv(OUT / "frozen_signatures.csv", index=False)
    assert not set(signatures.loc[signatures.partition.eq("anchor"), "gene_symbol"]) & set(
        signatures.loc[signatures.partition.eq("test"), "gene_symbol"]
    )
    branch = []
    for lineage in GROUPS:
        ix = assignments.lineage.eq(lineage)
        if not ix.any():
            continue
        branch.append(
            {
                "lineage": lineage,
                "cells": int(ix.sum()),
                "cross_method_state_ari": adjusted_rand_score(
                    assignments.loc[ix, "scanorama_state"],
                    assignments.loc[ix, "scanorama_genorefine_state"],
                ),
            }
        )
    pd.DataFrame(branch).to_csv(OUT / "method_state_agreement.csv", index=False)
    freeze = {
        "status": "frozen_before_validation_expression",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "discovery_study": "Kim_Lee_2020",
        "donors": 11,
        "cells": len(meta),
        "validation_expression_used": False,
        "configuration_sha256": sha(OUT / "configuration.json"),
        "signatures_sha256": sha(OUT / "frozen_signatures.csv"),
        "assignments_sha256": sha(OUT / "cell_state_assignments.csv"),
        "gene_universe_sha256": sha(OUT / "shared_gene_universe.csv"),
        "candidate_states": signatures.groupby("method").state.nunique().to_dict(),
        "claim": "Lineage-informed candidate states; no resistance or spatial claims.",
    }
    (OUT / "freeze.json").write_text(json.dumps(freeze, indent=2))
    print(json.dumps(freeze, indent=2), flush=True)


if __name__ == "__main__":
    main()
