"""
Author: Alexander Rahman
Purpose: Identify descriptive cluster markers using within-lineage, donor-paired comparisons.
Inputs: Original Kim count H5AD and stage 08 cluster assignments.
Outputs: Donor effects, support summaries and ranked descriptive markers for each method.
"""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import anndata as ad

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "results/benchmarks/scanorama_genorefine_v1"
OUT = ROOT / "results/discovery/descriptive_markers_v1"
CFG = {
    "minimum_cluster_lineage_purity": 0.7,
    "minimum_cells_each_group_per_donor": 10,
    "minimum_paired_donors": 3,
    "minimum_cluster_detection_fraction": 0.1,
    "minimum_median_paired_log2cpm_difference": 0.5,
    "minimum_donor_direction_fraction": 0.7,
    "top_genes_per_cluster": 20,
    "labels_for_comparison": "atlas cell_type_major",
    "inferential_p_values": False,
    "validation_used": False,
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "summary.json").exists():
        raise FileExistsError("Descriptive markers already complete")
    (OUT / "configuration.json").write_text(json.dumps(CFG, indent=2))
    print("Reading original counts for descriptive donor-paired markers...", flush=True)
    path = ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad"
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(block)
    assert (
        h.hexdigest()
        == json.loads((ROOT / "results/reports/05_output_verification.json").read_text())[
            "output_sha256"
        ]
    )
    data = ad.read_h5ad(path)
    meta = pd.read_csv(RUN / "cell_metadata.csv", index_col=0)
    assert data.obs_names.equals(meta.index)
    counts = data.layers["counts"].tocsr()
    types = meta.cell_type_major.astype(str).to_numpy()
    donors = meta.donor_id.astype(str).to_numpy()
    genes = data.var.gene_symbol.astype(str).to_numpy()
    geneids = data.var_names.to_numpy()
    # Remove mitochondrial and ribosomal genes from the candidate marker set.
    excluded = pd.Series(genes).str.match(r"^(MT-|RPL|RPS)").to_numpy()
    summaries = []
    for method in ["scanorama", "scanorama_genorefine"]:
        labels = pd.read_csv(RUN / "evaluation" / f"{method}_clusters.csv", index_col=0)
        assert labels.index.equals(meta.index)
        labels = labels.iloc[:, 0].astype(str).to_numpy()
        tops = []
        for cluster in sorted(set(labels)):
            member = labels == cluster
            lineage, frequency = np.unique(types[member], return_counts=True)
            major = lineage[np.argmax(frequency)]
            purity = max(frequency) / member.sum()
            row = {
                "method": method,
                "cluster": cluster,
                "cluster_cells": int(member.sum()),
                "major_lineage": major,
                "lineage_purity": float(purity),
            }
            if purity < CFG["minimum_cluster_lineage_purity"]:
                summaries.append({**row, "status": "mixed_lineage", "paired_donors": 0})
                continue
            inside = member & (types == major)
            outside = (~member) & (types == major)
            differences = []
            paired = []
            for donor in np.unique(donors):
                a = inside & (donors == donor)
                b = outside & (donors == donor)
                if min(a.sum(), b.sum()) < CFG["minimum_cells_each_group_per_donor"]:
                    continue
                x = np.asarray(counts[a].sum(axis=0), dtype=np.float64).ravel()
                y = np.asarray(counts[b].sum(axis=0), dtype=np.float64).ravel()
                if min(x.sum(), y.sum()) <= 0:
                    continue
                differences.append(np.log2(1 + x / x.sum() * 1e6) - np.log2(1 + y / y.sum() * 1e6))
                paired.append(
                    {
                        "donor_id": donor,
                        "cluster_cells": int(a.sum()),
                        "comparator_cells": int(b.sum()),
                    }
                )
            if len(paired) < CFG["minimum_paired_donors"]:
                summaries.append(
                    {
                        **row,
                        "status": "insufficient_within_lineage_pairs",
                        "paired_donors": len(paired),
                    }
                )
                continue
            difference = np.asarray(differences)
            detect = np.asarray((counts[inside] > 0).mean(axis=0)).ravel()
            tab = pd.DataFrame(
                {
                    "gene_id": geneids,
                    "gene_symbol": genes,
                    "median_paired_log2cpm_difference": np.median(difference, axis=0),
                    "donor_direction_fraction": (difference > 0).mean(axis=0),
                    "cluster_detection_fraction": detect,
                    "excluded_housekeeping": excluded,
                }
            )
            tab["candidate"] = (
                tab.median_paired_log2cpm_difference.ge(
                    CFG["minimum_median_paired_log2cpm_difference"]
                )
                & tab.donor_direction_fraction.ge(CFG["minimum_donor_direction_fraction"])
                & tab.cluster_detection_fraction.ge(CFG["minimum_cluster_detection_fraction"])
                & ~excluded
            )
            tab = tab.sort_values(
                ["candidate", "donor_direction_fraction", "median_paired_log2cpm_difference"],
                ascending=False,
            )
            tab.to_csv(OUT / f"{method}_cluster_{cluster}_gene_effects.csv", index=False)
            pd.DataFrame(
                difference.T, index=geneids, columns=[p["donor_id"] for p in paired]
            ).to_csv(OUT / f"{method}_cluster_{cluster}_donor_effects.csv", index_label="gene_id")
            pd.DataFrame(paired).to_csv(OUT / f"{method}_cluster_{cluster}_pairs.csv", index=False)
            top = tab[tab.candidate].head(CFG["top_genes_per_cluster"]).copy()
            top.insert(0, "cluster", cluster)
            top.insert(0, "method", method)
            top["major_lineage"] = major
            top["paired_donors"] = len(paired)
            tops.append(top)
            summaries.append(
                {
                    **row,
                    "status": "descriptive_candidates",
                    "paired_donors": len(paired),
                    "candidate_genes": int(tab.candidate.sum()),
                }
            )
        if tops:
            pd.concat(tops, ignore_index=True).to_csv(
                OUT / f"{method}_top_markers.csv", index=False
            )
        print("Finished " + method, flush=True)
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / "cluster_status.csv", index=False)
    result = {
        "complete": True,
        "cells": len(meta),
        "donors": 11,
        "input_sha256": h.hexdigest(),
        "config": CFG,
        "cluster_status": summary.groupby(["method", "status"])
        .size()
        .reset_index(name="clusters")
        .to_dict("records"),
        "claims": "Descriptive discovery only; no resistance, drug-efficacy or validated cell-state claims.",
    }
    (OUT / "summary.json").write_text(json.dumps(result, indent=2))
    (ROOT / "docs/descriptive_marker_results.md").write_text(
        "# Donor-paired descriptive cluster markers\n\n"
        "For each Scanorama and Scanorama + GenoRefine cluster, compare its dominant "
        "atlas lineage with other cells of the same lineage within each donor. "
        "Require lineage purity >=70%, >=10 cells in each group and >=3 paired donors. "
        "Use original-count pseudobulk log2(1+CPM) differences, with donors equally weighted. "
        "Candidate genes require median difference >=0.5, positive difference in >=70% "
        "of paired donors and expression in >=10% of cluster/lineage cells. "
        "Mitochondrial and ribosomal genes are excluded from the candidate list.\n\n"
        "These thresholds define descriptive candidates; no P values are calculated. "
        "Genes and clusters were selected in the same discovery cohort. Marker "
        "patterns require independent replication and do not establish resistance "
        "or drug efficacy. Mixed-lineage or insufficiently paired clusters are reported "
        "explicitly rather than assigned unsupported markers.\n\n"
        "Results: `results/discovery/descriptive_markers_v1/cluster_status.csv`, "
        "`scanorama_top_markers.csv`, and `scanorama_genorefine_top_markers.csv`. "
        "Per-cluster gene tables and per-donor effects are retained.\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
