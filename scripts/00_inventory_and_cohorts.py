"""
Author: Alexander Rahman
Purpose: Inventory the LuCA core atlas and register the exact study inputs.
Inputs: LuCA core atlas H5AD and optional Lambrechts legacy files.
Outputs: Relative-path source manifest, atlas gene map and cohort coverage tables.
"""

from pathlib import Path
import hashlib
import json

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT


def read_column(group):
    if isinstance(group, h5py.Group):
        categories = group["categories"].asstr()[()]
        codes = group["codes"][()]
        return np.array([categories[i] if i >= 0 else "unknown" for i in codes])
    return group.asstr()[()] if group.dtype.kind in "OSU" else group[()]


def main():
    for directory in [
        "configs",
        "docs",
        "data/raw",
        "data/interim",
        "data/processed",
        "results/tables",
        "results/reports",
        "results/figures",
        "results/logs",
    ]:
        (ROOT / directory).mkdir(parents=True, exist_ok=True)
    # Match the exact public study asset before assigning sample roles or reading counts.
    expected = {
        "data/raw/lung_cancer_raw.h5ad": "83df80f7a3a160a510be760ab94f88a5c8bf553736dbb4df47ce9832ac54f395",
        "data/raw/Thienpont_Tumors_52k_v4_R_fixed.loom": "1e23119913a18003c77d59f64750af9e6dc9d7006247d9cca8c3b1b2a7c82f5f",
        "data/processed/lung_preprocessed.h5ad": "3cb23caef17bd2c91967221cbd8431db15799e19aae4add2a652eab74d6bc648",
    }
    manifest = []
    for relative, expected_hash in expected.items():
        path = ROOT / relative
        if not path.exists() and path.name != "lung_cancer_raw.h5ad":
            continue  # Optional inputs for the historical crosswalk in stage 01.
        before = path.stat()
        with path.open("rb") as stream:
            observed = hashlib.file_digest(stream, "sha256").hexdigest()
        after = path.stat()
        if observed != expected_hash or before.st_mtime_ns != after.st_mtime_ns:
            raise ValueError(
                f"Source differs from the study release: {relative} (SHA-256 {observed})"
            )
        manifest.append(
            dict(
                path=relative,
                bytes=after.st_size,
                mtime_ns=after.st_mtime_ns,
                sha256=observed,
                status="sha256_verified",
            )
        )
    (ROOT / "configs/source_manifest.json").write_text(json.dumps(manifest, indent=2))
    fields = [
        "donor_id",
        "sample",
        "study",
        "dataset",
        "disease",
        "origin",
        "origin_fine",
        "tumor_stage",
        "uicc_stage",
        "sex",
        "ever_smoker",
        "EGFR_mutation",
        "KRAS_mutation",
        "ALK_mutation",
    ]
    with h5py.File(SOURCE / "data/raw/lung_cancer_raw.h5ad", "r") as f:
        # Stage 12 uses this mapping even when the optional legacy audit is skipped.
        pd.DataFrame(
            {
                "ensembl_id": read_column(f["var/_index"]),
                "symbol": read_column(f["var/feature_name"]),
            }
        ).to_csv(ROOT / "results/tables/01_atlas_gene_map.csv", index=False)
        obs = pd.DataFrame({key: read_column(f["obs"][key]) for key in fields})
    obs = obs.fillna("unknown").replace({"nan": "unknown", "NA": "unknown", "": "unknown"})
    # Count samples and donors within atlas strata before selecting the discovery cohort.
    grouped = obs.groupby(fields, dropna=False).size().rename("n_cells").reset_index()
    grouped["candidate_role"] = np.select(
        [
            grouped.study.eq("Lambrechts_Thienpont_2018"),
            grouped.origin.eq("tumor_primary") & grouped.disease.eq("lung adenocarcinoma"),
            grouped.origin.eq("tumor_primary") & grouped.disease.eq("squamous cell lung carcinoma"),
            grouped.origin.eq("tumor_primary"),
            grouped.origin.eq("tumor_metastasis"),
            grouped.origin.isin(["normal", "normal_adjacent"]),
        ],
        [
            "overlap_excluded_from_validation",
            "candidate_luad_validation",
            "candidate_lusc_validation",
            "primary_other_or_unspecified",
            "metastasis_separate",
            "reference_separate",
        ],
        default="unresolved",
    )
    grouped["validation_eligible"] = False  # No cohort is released before overlap/treatment audit.
    grouped.to_csv(ROOT / "results/tables/00_sample_strata.csv", index=False)
    summary = (
        obs.groupby(["study", "disease", "origin", "tumor_stage"])
        .agg(
            n_cells=("sample", "size"),
            n_samples=("sample", "nunique"),
            n_donors=("donor_id", "nunique"),
        )
        .reset_index()
    )
    summary.to_csv(ROOT / "results/tables/00_cohort_coverage.csv", index=False)
    missing = pd.DataFrame(
        [
            {
                "field": k,
                "unknown_cells": int(obs[k].eq("unknown").sum()),
                "n_unique": int(obs[k].nunique()),
            }
            for k in fields
        ]
    )
    missing.to_csv(ROOT / "results/tables/00_metadata_coverage.csv", index=False)
    report = {
        "atlas_cells": len(obs),
        "atlas_donors": int(obs.donor_id.nunique()),
        "atlas_studies": int(obs.study.nunique()),
        "discovery_overlap_cells_excluded": int(obs.study.eq("Lambrechts_Thienpont_2018").sum()),
        "expression_loaded": False,
        "discovery_rerun": False,
        "validation_rerun": False,
    }
    (ROOT / "results/reports/00_inventory.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
