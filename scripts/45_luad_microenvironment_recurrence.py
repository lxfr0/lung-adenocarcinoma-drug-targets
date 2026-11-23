"""
Author: Alexander Rahman
Purpose: Test recurrence of two prespecified communication routes by donor and transfer frozen discovery states.
Inputs: Stage 44 retained counts, shared genes and signatures from stage 12, transfer models from stage 13 and the fixed edge configuration.
Outputs: Donor endpoint detection, cohort recurrence and frozen-state marker checks under results/validation/luad_multicohort_v1/<cohort>/.
"""

import argparse
import importlib
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


pipeline = importlib.import_module("44_luad_multicohort_benchmark")
base = pipeline.base
OUT = pipeline.ROOT / "results/validation/luad_multicohort_v1"
DISC = pipeline.ROOT / "results/discovery/lineage_states_v1"
TRANSFER = pipeline.ROOT / "results/validation/frozen_state_replication_v1"


def compartment(label):
    """Map each study's original label to a common cell compartment for cross-study comparisons."""
    s = re.sub(r"[^a-z0-9]+", " ", label.lower()).strip()
    if (
        "t nk" in s
        or "nk t cell" in s
        or "t and nk" in s
        or "lymphoid" == s
        or "natural killer t" in s
        or s in {"nkt", "nk t", "nkt cells"}
    ):
        return "T_NK_unspecified"
    if (
        re.search(r"\b(t|tt|cd4|cd8|treg|gd t|cd3) (?:cells?|lymphocytes?)\b", s)
        or s.startswith(("cd4 ", "cd8 ", "cd4t", "cd8t", "treg", "t cell", "tt cell", "gd t"))
        or s in {"cd4", "cd8", "t", "tt", "proliferating t"}
    ):
        return "T"
    if re.search(r"\b(nk|tnk)\b", s) or "natural killer" in s:
        return "NK"
    if re.search(r"\b(b|tb) (?:cells?|lymphocytes?)\b", s) or "plasma" in s or s in {"b", "tb"}:
        return "B_plasma"
    if re.search(r"(fibroblast|pericyt|smooth muscle|stromal|mesenchymal|myofibro)", s) or s in {
        "caf",
        "smc",
    }:
        return "Stromal"
    if "endothelial" in s or s in {"vasculature", "vascular", "endothelium"}:
        return "Endothelial"
    if "mast" in s:
        return "Mast"
    if re.search(
        r"(macropha|myeloid|monocyte|dendritic|neutrophil|tactam|momacdc|mono macro|mononuclear phagocyte)",
        s,
    ) or re.match(r"^(t?pdcs?|t?macrophages?|t?monocytes?|c?dc[12]?)(?: |$)", s):
        return "Myeloid"
    if re.search(
        r"(epithelial|alveolar|ciliated|malignant|tumou?r|club|pneumocyte|cancer)", s
    ) or s in {"at1", "at2"}:
        return "Epithelial"
    return "Other"


def frozen_transfer(data, meta, cfg, folder):
    """Apply the discovery-state definition to external cells using the shared measured genes."""
    assignment = importlib.import_module("13_frozen_state_replication")
    frozen = base.read_json(TRANSFER / "model_freeze.json")
    genes = pd.read_csv(DISC / "shared_gene_universe.csv")["gene_symbol"].to_numpy()
    signatures = pd.read_csv(DISC / "frozen_signatures.csv")
    if (
        base.digest(DISC / "frozen_signatures.csv")
        != base.read_json(DISC / "freeze.json")["signatures_sha256"]
    ):
        raise ValueError("Frozen state signature hash mismatch.")
    selected = data.var_names.get_indexer(genes)
    coverage = float(np.mean(selected >= 0))
    state = np.full(len(meta), "unassigned", dtype=object)
    method = "scanorama_genorefine"
    diagnostics = {
        "shared_gene_coverage": coverage,
        "frozen_gene_count": len(genes),
        "normalization": "exact_frozen_gene_universe"
        if coverage == 1
        else "observed_part_of_frozen_gene_universe",
    }
    if coverage < cfg["minimum_frozen_gene_universe_coverage"]:
        base.write_json(
            folder / "frozen_transfer.json", {**diagnostics, "status": "insufficient_gene_coverage"}
        )
        return state
    counts = data.X[:, selected[selected >= 0]].tocsr()
    total = np.asarray(counts.sum(axis=1)).ravel()
    within = pd.Index(genes[selected >= 0])
    lineage = meta.compartment.replace({"T": "T_NK", "NK": "T_NK", "T_NK_unspecified": "T_NK"})
    target_genes = {
        gene for edge in cfg["fixed_edges"] for gene in [edge["ligand"], *edge["receptor"]]
    }
    anchors = {}
    for group in signatures.loc[signatures.method.eq(method), "lineage"].unique():
        filename = f"{method}_{group}.npz"
        path = TRANSFER / "models" / filename
        if not path.is_file() or base.digest(path) != frozen["models"][filename]:
            raise ValueError(f"Frozen model hash mismatch: {path.name}")
        with np.load(path, allow_pickle=True) as handle:
            model = {key: handle[key] for key in handle.files}
        features = within.get_indexer(model["features"])
        anchors[group] = sorted(target_genes.intersection(model["features"]))
        rows = np.flatnonzero(lineage.eq(group).to_numpy() & (total > 0))
        if not len(rows) or (features < 0).any():
            continue
        value = counts[rows][:, features].toarray()
        value = np.log1p(value * (10000 / total[rows])[:, None])
        state[rows], _ = assignment.assign(value, model)
    donor_values, results = [], []
    for cluster, sig in signatures[signatures.method.eq(method)].groupby("state"):
        group = sig.lineage.iloc[0]
        test = sig.loc[sig.partition.eq("test"), "gene_symbol"]
        cols = within.get_indexer(test)
        values = []
        if (cols >= 0).all():
            rows = lineage.eq(group).to_numpy() & (total > 0) & (state != "unassigned")
            for donor, positions in meta.groupby("donor_id", sort=True).indices.items():
                eligible = positions[rows[positions]]
                inside = eligible[state[eligible] == cluster]
                outside = eligible[state[eligible] != cluster]
                if min(len(inside), len(outside)) < cfg["minimum_cells_per_communication_group"]:
                    continue
                a = np.asarray(counts[inside][:, cols].sum(axis=0)).ravel()
                b = np.asarray(counts[outside][:, cols].sum(axis=0)).ravel()
                effect = float(
                    np.mean(
                        np.log2(1 + a * 1e6 / total[inside].sum())
                        - np.log2(1 + b * 1e6 / total[outside].sum())
                    )
                )
                donor_values.append(
                    {"state": cluster, "lineage": group, "donor_id": donor, "delta": effect}
                )
                values.append(effect)
        n = len(values)
        p = (
            float(wilcoxon(values, alternative="greater", method="exact").pvalue)
            if n >= 3 and np.any(values)
            else 1.0
        )
        results.append(
            {
                "state": cluster,
                "lineage": group,
                "test_genes_observed": int((cols >= 0).sum()),
                "test_genes": len(test),
                "assigned_cells": int((state == cluster).sum()),
                "evaluable_donors": n,
                "median_delta": float(np.median(values)) if n else np.nan,
                "positive_donor_fraction": float(np.mean(np.asarray(values) > 0)) if n else np.nan,
                "p": p,
            }
        )
    table = pd.DataFrame(results)
    table["q"] = assignment.bh(table.p)
    table["met_marker_rule"] = (
        table.evaluable_donors.ge(3)
        & table.q.le(0.05)
        & table.median_delta.ge(0.5)
        & table.positive_donor_fraction.ge(0.8)
    )
    table.to_csv(folder / "frozen_marker_summary.csv", index=False)
    pd.DataFrame(donor_values, columns=["state", "lineage", "donor_id", "delta"]).to_csv(
        folder / "frozen_marker_donor_effects.csv", index=False
    )
    base.write_json(
        folder / "frozen_transfer.json",
        {
            **diagnostics,
            "status": "complete",
            "n_assigned": int(np.sum(~np.isin(state, ["unassigned", "unassigned_distance"]))),
            "frozen_states": len(table),
            "evaluable_states": int(table.evaluable_donors.ge(3).sum()),
            "supported_states": int(table.met_marker_rule.sum()),
            "communication_genes_in_anchors": anchors,
        },
    )
    return state


def recurrence(data, meta, states, cfg):
    """Check the ligand in the sender and all receptor subunits in the receiver within each donor."""
    min_cells = cfg["minimum_cells_per_communication_group"]
    threshold = cfg["minimum_endpoint_detection_fraction"]
    donors, groups = meta.donor_id.to_numpy(), meta.compartment.to_numpy()
    for edge in cfg["fixed_edges"]:
        genes = [edge["ligand"], *edge["receptor"]]
        ix = data.var_names.get_indexer(genes)
        levels = [None, *edge["t_states"]]
        if (ix < 0).any():
            levels = [None]
        observed = (data.X[:, ix].toarray() > 0) if (ix >= 0).all() else None
        for level in levels:
            for donor in np.unique(donors):
                sender = (donors == donor) & (groups == edge["sender"])
                receiver = (donors == donor) & (groups == edge["receiver"])
                # For the state-specific analysis, restrict just the T-cell side of the edge.
                if level is not None:
                    if edge["sender"] == "T":
                        sender &= states == f"T_NK_{level}"
                    else:
                        receiver &= states == f"T_NK_{level}"
                s, r = int(sender.sum()), int(receiver.sum())
                row = {
                    "edge": edge["edge"],
                    "scope": "broad" if level is None else f"T_NK_{level}",
                    "donor_id": donor,
                    "sender_cells": s,
                    "receiver_cells": r,
                    "genes_measured": observed is not None,
                    "evaluable": observed is not None and min(s, r) >= min_cells,
                    "target_evaluable": edge["target"] in data.var_names and r >= min_cells,
                    "target_detection": np.nan,
                    "observed_support": False,
                    "receptor_joint_detection": np.nan,
                    "ligand_detection": np.nan,
                }
                if row["target_evaluable"]:
                    target_col = data.var_names.get_loc(edge["target"])
                    row["target_detection"] = float(data.X[receiver, target_col].getnnz() / r)
                if row["evaluable"]:
                    ligand = float(observed[sender, 0].mean())
                    receptor = observed[receiver, 1:]
                    row["ligand_detection"] = ligand
                    row["receptor_joint_detection"] = float(receptor.all(axis=1).mean())
                    row["observed_support"] = bool(
                        ligand >= threshold and (receptor.mean(axis=0) >= threshold).all()
                    )
                    row.update(
                        {
                            f"detection_{gene}": float(v)
                            for gene, v in zip(edge["receptor"], receptor.mean(axis=0))
                        }
                    )
                yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort")
    args = parser.parse_args()
    cohort = args.cohort
    cfg = base.read_json(pipeline.PROTOCOL)
    source = pipeline.OUT / cohort
    path = source / "counts.h5ad"
    if base.digest(path) != base.read_json(source / "cohort.json")["output_sha256"]:
        raise ValueError(f"Unverified count input for {cohort}.")
    out = OUT / cohort
    out.mkdir(parents=True, exist_ok=True)
    data = ad.read_h5ad(path)
    meta = data.obs.copy()
    meta["compartment"] = meta.cell_type_major.astype(str).map(compartment)
    meta.groupby(["cell_type_major", "compartment"], observed=True).size().rename(
        "cells"
    ).reset_index().to_csv(out / "label_mapping.csv", index=False)
    meta.groupby(["donor_id", "compartment"], observed=True).size().rename(
        "cells"
    ).reset_index().to_csv(out / "donor_cell_coverage.csv", index=False)
    if base.read_json(source / "cohort.json")["role"] == "discovery_anchor":
        assignments = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
        state = (
            assignments.reindex(meta.index)
            .scanorama_genorefine_state.fillna("unassigned")
            .to_numpy()
        )
    else:
        state = frozen_transfer(data, meta, cfg, out)
    per_donor = pd.DataFrame(recurrence(data, meta, state, cfg))
    per_donor.to_csv(out / "donor_edge_detection.csv", index=False)
    t = (
        per_donor.groupby(["edge", "scope"], sort=True)
        .agg(
            donors=("donor_id", "size"),
            evaluable_donors=("evaluable", "sum"),
            supporting_donors=("observed_support", "sum"),
            median_target_detection=("target_detection", "median"),
            target_evaluable_donors=("target_evaluable", "sum"),
            median_receptor_joint_detection=("receptor_joint_detection", "median"),
            genes_measured=("genes_measured", "all"),
        )
        .reset_index()
    )
    t["support_fraction"] = t.supporting_donors / t.evaluable_donors.replace(0, np.nan)
    t["cohort_support"] = t.evaluable_donors.ge(cfg["minimum_donors"]) & t.support_fraction.ge(
        cfg["minimum_donor_recurrence_fraction"]
    )
    t.to_csv(out / "cohort_edge_detection.csv", index=False)
    print(cohort, t[t.scope.eq("broad")].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
