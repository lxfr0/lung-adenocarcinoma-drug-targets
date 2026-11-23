"""
Author: Alexander Rahman
Purpose: Screen Kim tumor T-cell states for candidate ligand-receptor interactions with CellPhoneDB.
Inputs: Kim normalized expression, frozen Leiden assignments, stage 17 signaling panel and CellPhoneDB v5 database files.
Outputs: Pooled permutation tables, sampled cell and donor counts, nominal calls and panel comparisons under results/biology/cellphonedb_v5_discovery_v1.
"""

from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path

import anndata as ad
from cellphonedb.src.core.methods import cpdb_statistical_analysis_method
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad"
STATES = ROOT / "results/discovery/lineage_states_v1/cell_state_assignments.csv"
DATABASE = ROOT / "data/external/cellphonedb_v5"
OUT = ROOT / "results/biology/cellphonedb_v5_discovery_v1"
SEED = 42
ITERATIONS = 1000
MIN_CELLS = 5
MIN_DONORS = 3
CAP = 100
PANEL_AXES = ("CXCL12_CXCR4", "CCL3_CCR5", "CCL5_CCR5", "CD274_PDCD1", "TNFSF4_TNFRSF4")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def labels(data):
    """Assign discovery states to annotated T cells and keep other lineages as broader groups."""
    meta = pd.read_csv(STATES, index_col="cell_id")
    if not data.obs_names.equals(meta.index) or not data.obs.donor_id.eq(meta.donor_id).all():
        raise ValueError("Frozen labels and original-count cells must be aligned.")
    is_t_cell = meta.cell_type_major.isin(["T cell CD4", "T cell CD8", "T cell regulatory"])
    meta["cell_type"] = meta.lineage
    meta.loc[is_t_cell & meta.lineage.eq("T_NK"), "cell_type"] = meta.scanorama_genorefine_state
    meta.loc[meta.cell_type_major.eq("NK cell"), "cell_type"] = "NK"
    return meta[~meta.cell_type.isin(["unassigned", "T_NK"])]


def select_cells(meta):
    """Limit each donor’s contribution within a group, then retain groups represented by several donors."""
    counts = meta.groupby(["cell_type", "donor_id"]).size().rename("available")
    # Cap each group within each donor so abundant tumors do not dominate the pooled sample.
    usable = counts[counts >= MIN_CELLS]
    groups = usable.groupby(level=0).size()
    qualified = set(groups[groups >= MIN_DONORS].index)
    rng = np.random.default_rng(SEED)
    selected = []
    for (group, donor), part in meta.groupby(["cell_type", "donor_id"]):
        if group in qualified and len(part) >= MIN_CELLS:
            selected.extend(
                rng.choice(np.sort(part.index.to_numpy()), min(CAP, len(part)), replace=False)
            )
    sampled = meta.loc[sorted(selected), ["cell_type", "donor_id"]]
    sample_counts = sampled.groupby(["cell_type", "donor_id"]).size().rename("selected")
    pd.concat([counts, sample_counts], axis=1).fillna(0).astype(int).to_csv(
        OUT / "donor_group_coverage.csv"
    )
    return sampled


def summarize(results):
    """Extract nominal calls involving a T-cell state and compare them with the prespecified signaling panel."""
    pvalues = results["pvalues"]
    means = results["means"].set_index("id_cp_interaction")
    if not means.index.is_unique or not pvalues.id_cp_interaction.is_unique:
        raise ValueError("CellPhoneDB interaction IDs must be unique.")
    pair_columns = [
        c
        for c in pvalues.columns
        if "|" in c and any(group.startswith("T_NK_") for group in c.split("|"))
    ]
    p = pvalues.set_index("id_cp_interaction")[pair_columns]
    m = means.loc[p.index, pair_columns]
    annotations = pvalues.set_index("id_cp_interaction")[["interacting_pair", "gene_a", "gene_b"]]
    rows = []
    for column in pair_columns:
        for interaction in p.index[(m[column] > 0) & (p[column] < 0.05)]:
            row = annotations.loc[interaction].to_dict()
            rows.append(
                {
                    "id_cp_interaction": interaction,
                    **row,
                    "cell_groups": column,
                    "mean": float(m.loc[interaction, column]),
                    "pooled_p": float(p.loc[interaction, column]),
                }
            )
    calls = pd.DataFrame(rows)
    calls.to_csv(OUT / "t_cell_exploratory_calls.csv", index=False)
    panel = pd.read_csv(ROOT / "results/biology/signaling_v1/discovery_selected_axis_leads.csv")
    panel = panel[(panel.method == "scanorama_genorefine") & panel.axis.isin(PANEL_AXES)]
    comparisons = []
    for edge in panel.itertuples():
        ligand, receptor = edge.axis.split("_")
        sender = edge.sender if edge.sender_lineage == "T_NK" else edge.sender_lineage
        receiver = edge.receiver if edge.receiver_lineage == "T_NK" else edge.receiver_lineage
        forward = annotations.gene_a.eq(ligand) & annotations.gene_b.eq(receptor)
        reverse = annotations.gene_a.eq(receptor) & annotations.gene_b.eq(ligand)
        candidates = [
            (interaction, f"{sender}|{receiver}") for interaction in annotations.index[forward]
        ]
        candidates += [
            (interaction, f"{receiver}|{sender}") for interaction in annotations.index[reverse]
        ]
        entry = dict(
            axis=edge.axis,
            original_sender=edge.sender,
            original_receiver=edge.receiver,
            cpdb_ligand_group=sender,
            cpdb_receptor_group=receiver,
        )
        matched = [(i, x) for i, x in candidates if x in p]
        if not matched:
            comparisons.append(
                {
                    **entry,
                    "status": "group_unavailable" if candidates else "interaction_unavailable",
                }
            )
        for interaction, column in matched:
            comparisons.append(
                {
                    **entry,
                    "status": "reported",
                    "id_cp_interaction": interaction,
                    "mean": m.loc[interaction, column],
                    "pooled_p": p.loc[interaction, column],
                }
            )
    pd.DataFrame(comparisons).to_csv(OUT / "panel_comparison.csv", index=False)
    return {
        "database_interaction_rows": len(p),
        "ordered_t_cell_group_pairs": len(pair_columns),
        "t_cell_positive_mean_entries": int((m > 0).to_numpy().sum()),
        "t_cell_unadjusted_p_lt_005_entries": len(calls),
        "distinct_interactions_with_unadjusted_support": calls.id_cp_interaction.nunique()
        if len(calls)
        else 0,
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "summary.json").exists():
        raise FileExistsError("This CellPhoneDB version is already complete.")
    data = ad.read_h5ad(SOURCE)
    sampled = select_cells(labels(data))
    sampled.index.name = "Cell"
    sampled[["cell_type"]].to_csv(OUT / "meta.tsv", sep="\t")
    sampled.to_csv(OUT / "sampled_cells.csv")
    db_genes = pd.read_csv(DATABASE / "gene_input.csv").hgnc_symbol.dropna()
    symbols = data.var.gene_symbol
    subset = data[sampled.index, symbols.isin(db_genes) & ~symbols.duplicated(keep=False)].copy()
    subset.var_names = subset.var.gene_symbol
    # X contains original-count log1p library-size-normalized expression.
    del subset.layers["counts"]
    counts_path = OUT / "normalized_counts.h5ad"
    obs = pd.DataFrame(index=pd.Index(subset.obs_names.to_list(), dtype=object))
    var = pd.DataFrame(index=pd.Index(subset.var_names.to_list(), dtype=object))
    ad.AnnData(X=subset.X.astype(np.float32), obs=obs, var=var).write_h5ad(counts_path)
    settings = {
        "cellphonedb": version("cellphonedb"),
        "database": "v5.0.0",
        "anndata": version("anndata"),
        "pandas": version("pandas"),
        "numpy": version("numpy"),
        "seed": SEED,
        "iterations": ITERATIONS,
        "threshold": 0.1,
        "threads": 1,
        "min_cells_per_donor_group": MIN_CELLS,
        "min_donors_per_group": MIN_DONORS,
        "max_cells_per_donor_group": CAP,
        "cells": len(sampled),
        "genes": subset.n_vars,
        "donors": sampled.donor_id.nunique(),
        "groups": sorted(sampled.cell_type.unique()),
        "input_sha256": {
            str(path.relative_to(ROOT)): digest(path)
            for path in (SOURCE, STATES, DATABASE / "cellphonedb.zip", DATABASE / "gene_input.csv")
        },
        "interpretation": "Pooled label-shuffle screen, without donor inference or multiplicity adjustment.",
    }
    (OUT / "settings.json").write_text(json.dumps(settings, indent=2))
    print(settings, flush=True)
    results = cpdb_statistical_analysis_method.call(
        cpdb_file_path=str(DATABASE / "cellphonedb.zip"),
        meta_file_path=str(OUT / "meta.tsv"),
        counts_file_path=str(counts_path),
        counts_data="hgnc_symbol",
        output_path=str(OUT),
        threshold=0.1,
        iterations=ITERATIONS,
        threads=1,
        debug_seed=SEED,
        result_precision=6,
        output_suffix="kim_luad",
        score_interactions=False,
    )
    numbers = summarize(results)
    (OUT / "summary.json").write_text(json.dumps({**settings, **numbers}, indent=2))
    print(numbers, flush=True)


if __name__ == "__main__":
    main()
