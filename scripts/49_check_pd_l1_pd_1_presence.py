"""
Author: Alexander Rahman
Purpose: Measure donor-level PD-L1 and PD-1 RNA presence across cohorts and inspect the Kim CellPhoneDB entry.
Inputs: Retained stage 44 counts and labels, stage 37 interaction means, P values, subunit fractions and detection thresholds.
Outputs: Sender and receiver detection summaries plus the Kim CD274–PDCD1 interaction table in results/validation/pd_l1_pd_1_presence_v1.
"""

import importlib

import anndata as ad
import pandas as pd


communication = importlib.import_module("45_luad_microenvironment_recurrence")
pipeline = communication.pipeline
base = pipeline.base
OUT = pipeline.ROOT / "results/validation/pd_l1_pd_1_presence_v1"
CPDB = pipeline.ROOT / "results/biology/cellphonedb_v5_discovery_v1"
INTERACTION = "CPI-SS09D4B2070"
GENES = ("CD274", "PDCD1")
SENDERS = (
    "Myeloid",
    "Epithelial",
    "Tumor-labeled",
    "Stromal",
    "Endothelial",
    "B_plasma",
    "Mast",
    "NK",
    "T",
)
RECEIVERS = ("T", "CD8 T", "CD4 T", "Treg")


def endpoint_detection(path, manifest):
    if base.digest(path) != manifest["output_sha256"]:
        raise ValueError(f"Unverified count input for {path.parent.name}")
    backed = ad.read_h5ad(path, backed="r")
    measured = [gene for gene in GENES if gene in backed.var_names]
    try:
        data = backed[:, measured].to_memory()
    finally:
        backed.file.close()
    if (
        data.n_obs != manifest["eligible_cells"]
        or data.obs.donor_id.nunique() != manifest["donors"]
    ):
        raise ValueError(f"Unexpected retained inventory for {path.parent.name}")

    labels = data.obs.cell_type_major.astype(str)
    broad = labels.map(communication.compartment)
    # Restrict subtype summaries to cells with explicit CD4, CD8, Treg or malignant labels.
    detailed = pd.Series(index=labels.index, dtype="string")
    t_cells = broad.eq("T")
    detailed.loc[t_cells & labels.str.contains(r"\bcd4", case=False)] = "CD4 T"
    detailed.loc[t_cells & labels.str.contains(r"\bcd8", case=False)] = "CD8 T"
    detailed.loc[t_cells & labels.str.contains(r"\btreg|regulatory", case=False)] = "Treg"
    tumor_label = labels.str.casefold().isin(["tumor cells", "malignant", "cancer"])
    detailed.loc[broad.eq("Epithelial") & tumor_label] = "Tumor-labeled"

    detection = pd.DataFrame(data.X.toarray() > 0, index=data.obs_names, columns=measured).astype(
        float
    )
    detection = detection.reindex(columns=GENES)
    detection["donor_id"] = data.obs.donor_id.astype(str)
    observed_groups = pd.concat(
        [detection.assign(cell_group=groups) for groups in (broad, detailed)]
    )
    endpoints = (
        observed_groups.groupby(["donor_id", "cell_group"], observed=True)
        .agg(
            cells=("cell_group", "size"),
            cd274_fraction=("CD274", "mean"),
            pdcd1_fraction=("PDCD1", "mean"),
        )
        .reset_index()
    )
    return endpoints, measured


def pair_endpoints(endpoints, cfg):
    """Match potential ligand and receptor compartments from the same cohort and donor before thresholding."""
    keys = ["cohort", "role", "donor_id"]
    sender = endpoints.loc[
        endpoints.cell_group.isin(SENDERS), keys + ["cell_group", "cells", "cd274_fraction"]
    ]
    receiver = endpoints.loc[
        endpoints.cell_group.isin(RECEIVERS), keys + ["cell_group", "cells", "pdcd1_fraction"]
    ]
    sender = sender.rename(columns={"cell_group": "sender", "cells": "sender_cells"})
    receiver = receiver.rename(columns={"cell_group": "receiver", "cells": "receiver_cells"})
    paired = sender.merge(receiver, on=keys, validate="many_to_many")
    minimum = cfg["minimum_cells_per_communication_group"]
    fractions = paired[["cd274_fraction", "pdcd1_fraction"]]
    paired["evaluable"] = fractions.notna().all(axis=1) & paired[
        ["sender_cells", "receiver_cells"]
    ].ge(minimum).all(axis=1)
    paired["co_detected"] = paired.evaluable & fractions.gt(0).all(axis=1)
    for name, threshold in (
        ("1pct", 0.01),
        ("5pct", 0.05),
        ("primary", cfg["minimum_endpoint_detection_fraction"]),
    ):
        paired[f"meets_{name}"] = paired.evaluable & fractions.ge(threshold).all(axis=1)
    return paired


def summarize(paired, cfg):
    eligible = paired.loc[paired.evaluable]
    column_names = {
        "co_detected": "present",
        "meets_1pct": "1pct",
        "meets_5pct": "5pct",
        "meets_primary": "primary",
    }
    cohort = (
        eligible.groupby(["cohort", "role", "sender", "receiver"])
        .agg(
            evaluable_donors=("donor_id", "size"),
            median_ligand_fraction=("cd274_fraction", "median"),
            median_receptor_fraction=("pdcd1_fraction", "median"),
            **{f"donors_{name}": (column, "sum") for column, name in column_names.items()},
        )
        .reset_index()
    )
    cohort["evaluable_cohort"] = cohort.evaluable_donors.ge(cfg["minimum_donors"])
    for name in column_names.values():
        cohort[f"supports_{name}"] = cohort.evaluable_cohort & cohort[f"donors_{name}"].div(
            cohort.evaluable_donors
        ).ge(cfg["minimum_donor_recurrence_fraction"])
    external = (
        cohort.loc[cohort.role.eq("external")]
        .groupby(["sender", "receiver"])
        .agg(
            evaluable_cohorts=("evaluable_cohort", "sum"),
            evaluable_donors=("evaluable_donors", "sum"),
            **{f"cohorts_{name}": (f"supports_{name}", "sum") for name in column_names.values()},
            **{f"donors_{name}": (f"donors_{name}", "sum") for name in column_names.values()},
        )
        .reset_index()
    )
    return cohort, external


def kim_cellphonedb():
    pvalues = pd.read_csv(
        CPDB / "statistical_analysis_pvalues_kim_luad.txt", sep="\t", index_col="id_cp_interaction"
    )
    means = pd.read_csv(
        CPDB / "statistical_analysis_means_kim_luad.txt", sep="\t", index_col="id_cp_interaction"
    )
    fractions = pd.read_csv(
        CPDB / "statistical_analysis_deconvoluted_percents_kim_luad.txt", sep="\t"
    )
    fractions = fractions.loc[fractions.id_cp_interaction.eq(INTERACTION)].set_index("gene_name")
    if tuple(pvalues.loc[INTERACTION, ["gene_a", "gene_b"]]) != GENES:
        raise ValueError("Unexpected CellPhoneDB ligand and receptor orientation")
    threshold = base.read_json(CPDB / "settings.json")["threshold"]
    records = []
    for pair, pvalue in pvalues.loc[INTERACTION].items():
        sender, _, receiver = pair.partition("|")
        if not receiver.startswith("T_NK_"):
            continue
        ligand, receptor = fractions.at["CD274", sender], fractions.at["PDCD1", receiver]
        records.append(
            {
                "sender": sender,
                "receiver": receiver,
                "cd274_fraction": ligand,
                "pdcd1_fraction": receptor,
                "meets_expression_cutoff": min(ligand, receptor) >= threshold,
                "mean": means.at[INTERACTION, pair],
                "pooled_p": pvalue,
            }
        )
    return pd.DataFrame(records), threshold


def main():
    cfg = base.read_json(pipeline.PROTOCOL)
    all_endpoints, inputs = [], {}
    for cohort in base.read_json(pipeline.SOURCES):
        folder = pipeline.OUT / cohort
        manifest = base.read_json(folder / "cohort.json")
        endpoints, measured = endpoint_detection(folder / "counts.h5ad", manifest)
        all_endpoints.append(endpoints.assign(cohort=cohort, role=manifest["role"]))
        inputs[cohort] = {
            "measured_genes": measured,
            "donors": manifest["donors"],
            "cells": manifest["eligible_cells"],
            "counts_sha256": manifest["output_sha256"],
        }
        print(cohort, manifest["eligible_cells"], ", ".join(measured), flush=True)

    endpoints = pd.concat(all_endpoints, ignore_index=True)
    paired = pair_endpoints(endpoints, cfg)
    cohort, external = summarize(paired, cfg)
    cpdb, cpdb_threshold = kim_cellphonedb()
    OUT.mkdir(parents=True, exist_ok=True)
    endpoints.to_csv(OUT / "endpoints_by_donor.csv", index=False)
    paired.to_csv(OUT / "paired_detection_by_donor.csv", index=False)
    cohort.to_csv(OUT / "cohort_summary.csv", index=False)
    external.to_csv(OUT / "external_summary.csv", index=False)
    cpdb.to_csv(OUT / "kim_cellphonedb.csv", index=False)
    base.write_json(
        OUT / "analysis.json",
        {
            "measurement": "Within-donor co-detection of CD274 and PDCD1 RNA in annotated primary LUAD cells.",
            "present": "At least one RNA-positive cell in each eligible group.",
            "minimum_cells_per_group": cfg["minimum_cells_per_communication_group"],
            "primary_endpoint_detection_fraction": cfg["minimum_endpoint_detection_fraction"],
            "sensitivity_endpoint_detection_fractions": [0.01, 0.05],
            "minimum_donors_per_cohort": cfg["minimum_donors"],
            "minimum_supporting_donor_fraction": cfg["minimum_donor_recurrence_fraction"],
            "external_donor_totals": "Include evaluable donors in cohorts below the cohort-level donor minimum.",
            "tumor_label": "Restricted to epithelial cells explicitly annotated as Tumor cells, Malignant, or Cancer.",
            "kim_cellphonedb_expression_cutoff": cpdb_threshold,
            "inputs": inputs,
        },
    )
    print(external.loc[external.receiver.eq("T")].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
