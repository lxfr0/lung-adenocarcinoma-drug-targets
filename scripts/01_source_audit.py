"""
Author: Alexander Rahman
Purpose: Audit atlas counts and reconcile historical Lambrechts cell and gene metadata.
Inputs: Registered LuCA atlas, original Lambrechts Loom and legacy processed H5AD.
Outputs: Count audits, donor crosswalk candidates, gene maps and package versions.
"""

from pathlib import Path
import hashlib
import importlib
import importlib.metadata
import json
import platform
import re

import h5py
import numpy as np
import pandas as pd

base = importlib.import_module("00_inventory_and_cohorts")
ROOT, SOURCE, read = base.ROOT, base.SOURCE, base.read_column


def scan_values(dataset, dense=False):
    result = dict(n_values=0, nonfinite=0, negative=0, noninteger=0, minimum=None, maximum=None)
    # Bound memory separately for the dense Loom and sparse H5AD count arrays.
    step = 128 if dense else 4_000_000
    for start in range(0, dataset.shape[0], step):
        a = dataset[start : start + step]
        finite = np.isfinite(a)
        result["n_values"] += int(a.size)
        result["nonfinite"] += int((~finite).sum())
        result["negative"] += int((a < 0).sum())
        with np.errstate(invalid="ignore"):
            result["noninteger"] += int((finite & (np.abs(a - np.rint(a)) > 1e-5)).sum())
        lo, hi = float(np.nanmin(a)), float(np.nanmax(a))
        result["minimum"] = lo if result["minimum"] is None else min(lo, result["minimum"])
        result["maximum"] = hi if result["maximum"] is None else max(hi, result["maximum"])
    result["all_nonnegative_integer_like"] = not any(
        result[k] for k in ["nonfinite", "negative", "noninteger"]
    )
    return result


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    report = {"scope": "source audit, not discovery or validation", "matrices": {}}
    loom_path = SOURCE / "data/raw/Thienpont_Tumors_52k_v4_R_fixed.loom"
    processed_path = SOURCE / "data/processed/lung_preprocessed.h5ad"
    atlas_path = SOURCE / "data/raw/lung_cancer_raw.h5ad"
    with h5py.File(loom_path) as f:
        print("Scanning complete original Loom count matrix...", flush=True)
        report["matrices"]["loom_matrix"] = scan_values(f["matrix"], dense=True)
        cells = f["col_attrs/CellID"].asstr()[()]
        genes = f["row_attrs/Gene"].asstr()[()]
        legacy = pd.DataFrame(
            {
                k: f["col_attrs"][k].asstr()[()]
                for k in ["CellID", "PatientNumber", "Sample", "CellFromTumor"]
            }
        )
    with h5py.File(processed_path) as f:
        report["legacy_processed"] = {
            "cell_order_matches_loom": bool(np.array_equal(cells, read(f["obs/CellID"]))),
            "gene_order_matches_loom": bool(np.array_equal(genes, read(f["var/Gene"]))),
            "duplicate_cell_ids": int(len(cells) - len(set(cells))),
            "duplicate_gene_symbols": int(len(genes) - len(set(genes))),
            "layers": list(f["layers"]),
            "raw_present": "raw" in f,
        }
        sample = f["X/data"][:1_000_000]
        report["legacy_processed"]["sampled_noninteger_fraction"] = float(
            np.mean(abs(sample - np.rint(sample)) > 1e-5)
        )
    with h5py.File(atlas_path) as f:
        print("Scanning complete LuCA count layer...", flush=True)
        report["matrices"]["luca_layers_count"] = scan_values(f["layers/count/data"])
        fields = [
            "study",
            "dataset",
            "donor_id",
            "sample",
            "disease",
            "uicc_stage",
            "origin",
            "origin_fine",
            "tumor_stage",
        ]
        obs = pd.DataFrame({k: read(f["obs"][k]) for k in fields})
        ids = read(f["obs/_index"])
        obs["cell_id"] = ids
        atlas_genes = read(f["var/_index"])
        symbols = read(f["var/feature_name"])
        report["atlas_ids"] = {
            "duplicate_cell_ids": int(len(ids) - len(set(ids))),
            "duplicate_gene_ids": int(len(atlas_genes) - len(set(atlas_genes))),
        }
        pd.DataFrame({"ensembl_id": atlas_genes, "symbol": symbols}).to_csv(
            ROOT / "results/tables/01_atlas_gene_map.csv", index=False
        )
        report["gene_overlap"] = {
            "legacy_symbols": len(set(genes)),
            "atlas_symbols": len(set(symbols)),
            "shared_symbols": len(set(genes) & set(symbols)),
            "mapping_policy": "Use Ensembl IDs in atlas; resolve nonunique symbols explicitly.",
        }
    study = obs[obs.study.eq("Lambrechts_Thienpont_2018")].copy()
    study["barcode"] = study.cell_id.str.extract(r"^([ACGT]+)", expand=False)
    legacy["barcode"] = legacy.CellID.str.extract(r"^([ACGT]+)", expand=False)
    # Barcode evidence is assessed across all candidate donors; repeated 10x barcodes
    # alone are not a unique cell match and never grant validation eligibility.
    evidence = []
    for patient, group in legacy.groupby("PatientNumber"):
        barcodes = set(group.barcode.dropna())
        for donor, sub in study.groupby("donor_id"):
            hits = len(barcodes & set(sub.barcode.dropna()))
            evidence.append(
                {
                    "legacy_patient": patient,
                    "atlas_donor": donor,
                    "shared_barcode_sequences": hits,
                    "legacy_cells": len(group),
                    "atlas_cells": len(sub),
                    "disease": "|".join(sorted(sub.disease.unique())),
                    "stage": "|".join(sorted(sub.uicc_stage.unique())),
                    "mapping_status": "candidate_only_requires_source_sample_crosswalk",
                }
            )
    pd.DataFrame(evidence).to_csv(
        ROOT / "results/tables/01_donor_crosswalk_candidates.csv", index=False
    )
    legacy.groupby(["PatientNumber", "Sample", "CellFromTumor"]).size().rename(
        "n_cells"
    ).reset_index().to_csv(ROOT / "results/tables/01_legacy_sample_inventory.csv", index=False)
    study.groupby(
        ["dataset", "donor_id", "sample", "disease", "uicc_stage", "origin", "origin_fine"]
    ).size().rename("n_cells").reset_index().to_csv(
        ROOT / "results/tables/01_discovery_study_metadata.csv", index=False
    )
    outside = obs[~obs.study.eq("Lambrechts_Thienpont_2018")]
    report["duplicate_donor_study_labels"] = int(
        (obs.groupby("donor_id").study.nunique() > 1).sum()
    )
    report["duplicate_sample_donor_labels"] = int(
        (obs.groupby("sample").donor_id.nunique() > 1).sum()
    )
    # This is a label audit, not genetic proof that donors across studies differ.
    primary = outside[outside.origin.eq("tumor_primary")]
    primary.groupby(["study", "disease", "uicc_stage"]).agg(
        n_cells=("cell_id", "size"),
        n_donors=("donor_id", "nunique"),
        n_samples=("sample", "nunique"),
    ).reset_index().to_csv(
        ROOT / "results/tables/01_primary_cohort_stage_coverage.csv", index=False
    )
    report["treatment"] = {
        "status": "unresolved",
        "reason": "The atlas lacks an explicit treatment field. Confirm exposure using study-level sample records.",
    }
    report["release"] = {
        "production_discovery": False,
        "external_validation": False,
        "reasons": [
            "LuCA count-layer fractional values require dataset-specific provenance review",
            "Donor/sample histology crosswalk needs primary-source verification",
            "Treatment metadata unresolved",
            "Independent donor provenance audit incomplete",
        ],
    }
    manifest = json.loads((ROOT / "configs/source_manifest.json").read_text())
    for entry in manifest:
        path = ROOT / entry["path"]
        before = path.stat()
        print("Hashing " + path.name, flush=True)
        entry["sha256"] = digest(path)
        after = path.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError("Source changed while hashing: " + str(path))
        entry.update(bytes=after.st_size, mtime_ns=after.st_mtime_ns, status="sha256_verified")
    (ROOT / "configs/source_manifest.json").write_text(json.dumps(manifest, indent=2))
    versions = {
        name: importlib.metadata.version(name)
        for name in ["h5py", "numpy", "pandas", "scipy", "scanpy", "anndata"]
    }
    (ROOT / "configs/audit_environment.json").write_text(
        json.dumps(
            {
                "python": platform.python_version(),
                "platform": platform.platform(),
                "packages": versions,
            },
            indent=2,
        )
    )
    (ROOT / "configs/requirements-audit.txt").write_text(
        "\n".join(f"{k}=={v}" for k, v in versions.items()) + "\n"
    )
    (ROOT / "results/reports/01_source_audit.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
