"""
Author: Alexander Rahman
Purpose: Compare the cell groups expressing CSF1 and IL34 alongside myeloid CSF1R within donors.
Inputs: Retained stage 44 count matrices, Kim stage 12 state assignments and prespecified detection/coverage thresholds.
Outputs: Donor, cohort and external source summaries and paired stromal ligand measurements under results/validation/csf1r_ligand_sources_v1.
"""

import importlib
from importlib.metadata import version

import anndata as ad
import pandas as pd


communication = importlib.import_module("45_luad_microenvironment_recurrence")
pipeline = communication.pipeline
base = communication.base
OUT = pipeline.ROOT / "results/validation/csf1r_ligand_sources_v1"
LIGANDS = ("CSF1", "IL34")
RECEPTOR = "CSF1R"
COMPARTMENTS = (
    "Stromal",
    "Myeloid",
    "Endothelial",
    "Epithelial",
    "Mast",
    "B_plasma",
    "T",
    "NK",
    "T_NK_unspecified",
)


def evaluate_sources(data, meta, senders, receiver, cfg, cohort, role, resolution):
    """Compare candidate CSF1 and IL34 source compartments with a CSF1R-expressing receiver per donor."""
    edges = [
        {
            "edge": f"{sender}|{ligand}",
            "sender": sender,
            "ligand": ligand,
            "receiver": receiver,
            "receptor": [RECEPTOR],
            "target": RECEPTOR,
            "t_states": [],
        }
        for sender in senders
        for ligand in LIGANDS
    ]
    rows = pd.DataFrame(communication.recurrence(data, meta, None, {**cfg, "fixed_edges": edges}))
    rows[["sender_group", "ligand"]] = rows.pop("edge").str.split("|", n=1, expand=True)
    rows = rows.drop(columns=["scope", "target_evaluable", "target_detection"])
    rows = rows.rename(
        columns={
            "receptor_joint_detection": "csf1r_detection",
            f"detection_{RECEPTOR}": "csf1r_detection_duplicate",
        }
    ).drop(columns=["csf1r_detection_duplicate"], errors="ignore")
    rows = rows.assign(
        cohort=cohort, cohort_role=role, resolution=resolution, receiver_group=receiver
    )
    rows["support_ligand_5pct"] = (
        rows.evaluable
        & rows.ligand_detection.ge(0.05)
        & rows.csf1r_detection.ge(cfg["minimum_endpoint_detection_fraction"])
    )
    rows["support_ligand_20pct"] = (
        rows.evaluable
        & rows.ligand_detection.ge(0.20)
        & rows.csf1r_detection.ge(cfg["minimum_endpoint_detection_fraction"])
    )
    return rows


def main():
    cfg = base.read_json(pipeline.PROTOCOL)
    sources = base.read_json(pipeline.SOURCES)
    assignments = pd.read_csv(communication.DISC / "cell_state_assignments.csv", index_col=0)
    all_rows, manifests = [], {}
    for cohort in sources:
        folder = pipeline.OUT / cohort
        path = folder / "counts.h5ad"
        manifest = base.read_json(folder / "cohort.json")
        if base.digest(path) != manifest["output_sha256"]:
            raise ValueError(f"Unexpected count file digest for {cohort}")
        backed = ad.read_h5ad(path, backed="r")
        measured = [gene for gene in (*LIGANDS, RECEPTOR) if gene in backed.var_names]
        try:
            data = backed[:, measured].to_memory()
        finally:
            backed.file.close()
        if (
            data.n_obs != manifest["eligible_cells"]
            or data.obs.donor_id.nunique() != manifest["donors"]
        ):
            raise ValueError(f"Unexpected retained donor or cell counts in {cohort}")
        meta = data.obs.copy()
        meta["compartment"] = meta.cell_type_major.astype(str).map(communication.compartment)
        role = manifest["role"]
        all_rows.append(
            evaluate_sources(data, meta, COMPARTMENTS, "Myeloid", cfg, cohort, role, "broad")
        )
        if role == "discovery_anchor":
            kim_states = assignments.reindex(meta.index)
            if not kim_states.donor_id.eq(meta.donor_id).all():
                raise ValueError("Kim state labels and count-matrix donors differ.")
            meta["compartment"] = kim_states.scanorama_genorefine_state.fillna("unassigned")
            clusters = sorted(g for g in meta.compartment.unique() if g != "unassigned")
            state_cfg = {**cfg, "minimum_cells_per_communication_group": 5}
            all_rows.append(
                evaluate_sources(
                    data, meta, clusters, "Myeloid_3", state_cfg, cohort, role, "kim_state"
                )
            )
        manifests[cohort] = {
            "counts_sha256": manifest["output_sha256"],
            "measured_genes": measured,
            "retained_cells": data.n_obs,
            "donors": manifest["donors"],
        }
        print(
            f"{cohort}: {data.n_obs:,} cells, {manifest['donors']} donors, {', '.join(measured)}",
            flush=True,
        )

    donor = pd.concat(all_rows, ignore_index=True)
    keys = ["resolution", "cohort", "cohort_role", "sender_group", "receiver_group", "ligand"]
    for field in ("ligand_detection", "csf1r_detection"):
        donor[field] = donor[field].where(donor.evaluable)
    cohort = (
        donor.groupby(keys, sort=False)
        .agg(
            genes_measured=("genes_measured", "all"),
            evaluable_donors=("evaluable", "sum"),
            supporting_donors=("observed_support", "sum"),
            supporting_donors_ligand_5pct=("support_ligand_5pct", "sum"),
            supporting_donors_ligand_20pct=("support_ligand_20pct", "sum"),
            median_ligand_detection=("ligand_detection", "median"),
            median_csf1r_detection=("csf1r_detection", "median"),
        )
        .reset_index()
    )
    cohort["evaluable_cohort"] = cohort.evaluable_donors.ge(cfg["minimum_donors"])
    for count, supported in (
        ("supporting_donors", "supporting_cohort"),
        ("supporting_donors_ligand_5pct", "supporting_cohort_ligand_5pct"),
        ("supporting_donors_ligand_20pct", "supporting_cohort_ligand_20pct"),
    ):
        cohort[supported] = cohort.evaluable_cohort & cohort[count].div(cohort.evaluable_donors).ge(
            cfg["minimum_donor_recurrence_fraction"]
        )
    # Keep broad external cell groups comparable and reserve the named macrophage state for Kim.
    external = cohort.loc[cohort.resolution.eq("broad") & cohort.cohort_role.eq("external")]
    source = (
        external.groupby(["sender_group", "ligand"], sort=False)
        .agg(
            evaluable_cohorts=("evaluable_cohort", "sum"),
            supporting_cohorts=("supporting_cohort", "sum"),
            supporting_cohorts_ligand_5pct=("supporting_cohort_ligand_5pct", "sum"),
            supporting_cohorts_ligand_20pct=("supporting_cohort_ligand_20pct", "sum"),
            evaluable_donors=("evaluable_donors", "sum"),
            supporting_donors=("supporting_donors", "sum"),
        )
        .reset_index()
    )
    stromal = donor.loc[
        donor.resolution.eq("broad") & donor.sender_group.eq("Stromal") & donor.evaluable
    ]
    paired = (
        stromal.pivot(
            index=["cohort", "cohort_role", "donor_id"],
            columns="ligand",
            values=["ligand_detection", "observed_support"],
        )
        .dropna()
        .reset_index()
    )
    paired.columns = ["_".join(piece for piece in col if piece) for col in paired.columns]
    OUT.mkdir(parents=True, exist_ok=True)
    donor.to_csv(OUT / "donor_detection.csv", index=False)
    cohort.to_csv(OUT / "cohort_summary.csv", index=False)
    source.to_csv(OUT / "external_source_summary.csv", index=False)
    paired.to_csv(OUT / "paired_stromal_ligands.csv", index=False)
    base.write_json(
        OUT / "analysis.json",
        {
            "measurement": "Within-donor RNA co-detection from retained primary LUAD count matrices.",
            "cohort_scope": "Kim discovery and nine external LUAD cohorts, with broad atlas cell types.",
            "receiver": "Broad Myeloid for cohort comparison. The fixed Kim Myeloid_3 cluster for state-level follow-up.",
            "minimum_cells_per_donor_group": cfg["minimum_cells_per_communication_group"],
            "minimum_cells_per_donor_group_kim_states": 5,
            "minimum_detected_fraction_both_endpoints": cfg["minimum_endpoint_detection_fraction"],
            "minimum_donors_per_cohort": cfg["minimum_donors"],
            "minimum_supporting_fraction_per_cohort": cfg["minimum_donor_recurrence_fraction"],
            "sensitivity": "Vary ligand detection threshold at 5% and 20%, holding CSF1R threshold at 10%.",
            "external_donor_totals": "Include all evaluable donors, even in cohorts below the cohort-level donor minimum.",
            "software": {name: version(name) for name in ("anndata", "numpy", "pandas", "scipy")},
            "inputs": manifests,
        },
    )
    print(source.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
