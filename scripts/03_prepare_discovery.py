"""
Author: Alexander Rahman
Purpose: Select primary lung adenocarcinomas from Kim et al. and preserve integer counts.
Inputs: Registered LuCA core atlas and cohort_selection_v1.json.
Outputs: Kim QC H5AD, sample and cell QC tables, cohort roles and verified output digest.
"""

from pathlib import Path
import importlib
import json
import hashlib

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

base = importlib.import_module("00_inventory_and_cohorts")


def read_csr_rows(group, rows):
    if group.attrs["encoding-type"] != "csr_matrix":
        raise ValueError("Expected CSR matrix")
    rows = np.asarray(rows)
    if len(rows) == 0 or np.any(np.diff(rows) <= 0):
        raise ValueError("Rows must be nonempty, sorted and unique")
    ptr = group["indptr"][()]
    blocks = []
    # Read only contiguous selected row runs. Held-out expression is not loaded.
    boundaries = np.r_[0, np.flatnonzero(np.diff(rows) != 1) + 1, len(rows)]
    for a, b in zip(boundaries[:-1], boundaries[1:]):
        first, last = int(rows[a]), int(rows[b - 1]) + 1
        for start in range(first, last, 2048):
            stop = min(start + 2048, last)
            lo, hi = int(ptr[start]), int(ptr[stop])
            blocks.append(
                sparse.csr_matrix(
                    (group["data"][lo:hi], group["indices"][lo:hi], ptr[start : stop + 1] - lo),
                    shape=(stop - start, int(group.attrs["shape"][1])),
                )
            )
    return sparse.vstack(blocks, format="csr")


def main():
    root = base.ROOT
    cfg = json.loads((root / "configs/cohort_selection_v1.json").read_text())
    output = root / "data/interim/kim_luad_discovery_qc_v1.h5ad"
    if output.exists():
        raise FileExistsError("Versioned output exists; inspect before replacing")
    manifest = json.loads((root / "configs/source_manifest.json").read_text())
    source = next(e for e in manifest if e["path"].endswith("lung_cancer_raw.h5ad"))
    stat = (root / source["path"]).stat()
    if (stat.st_size, stat.st_mtime_ns) != (source["bytes"], source["mtime_ns"]):
        raise RuntimeError("Source stat differs from hashed manifest")
    with h5py.File(root / source["path"]) as f:
        fields = [
            "study",
            "dataset",
            "sample",
            "donor_id",
            "disease",
            "origin",
            "origin_fine",
            "uicc_stage",
            "tumor_stage",
            "cell_type_major",
            "cell_type",
            "doublet_status",
        ]
        obs = pd.DataFrame(
            {k: base.read_column(f["obs"][k]) for k in fields},
            index=pd.Index(base.read_column(f["obs/_index"]), name="cell_id"),
        )
        selected_names = {cfg["discovery_study"] + "_" + s for s in cfg["discovery_samples"]}
        mask = obs["sample"].isin(selected_names) & obs.study.eq(cfg["discovery_study"])
        chosen = obs.loc[mask].copy()
        assert chosen["sample"].nunique() == 11 and chosen.donor_id.nunique() == 11
        assert chosen.disease.eq(cfg["subtype"]).all() and chosen.origin.eq(cfg["origin"]).all()
        # Metadata-only roles apply to all samples/strata and preserve stage ambiguity.
        keys = [
            "study",
            "dataset",
            "sample",
            "donor_id",
            "disease",
            "origin",
            "origin_fine",
            "uicc_stage",
        ]
        roles = obs.groupby(keys, dropna=False).size().rename("n_cells").reset_index()
        roles["role"] = "unassigned"
        roles.loc[roles["sample"].isin(selected_names), "role"] = "luad_discovery_preprocessing"
        luad = roles.disease.eq(cfg["subtype"]) & roles.origin.eq("tumor_primary")
        roles.loc[luad & roles.study.isin(cfg["luad_validation_reserved_studies"]), "role"] = (
            "luad_validation_reserved"
        )
        roles.loc[luad & roles.study.eq("Wu_Zhou_2021"), "role"] = (
            "luad_advanced_generalization_reserved"
        )
        roles.loc[
            roles.disease.eq("squamous cell lung carcinoma")
            & roles.origin.eq("tumor_primary")
            & roles.study.eq("Wu_Zhou_2021"),
            "role",
        ] = "lusc_discovery_candidate_unreleased"
        roles.loc[roles.study.eq("Lambrechts_Thienpont_2018"), "role"] = "legacy_only"
        roles["treatment_status"] = "unknown"
        roles.loc[roles["sample"].isin(selected_names), "treatment_status"] = (
            "no_prior_treatment_series_surgical_subset"
        )
        roles["validation_released"] = False
        # Whole studies and donors are reserved, including non-primary companion samples.
        reserved_studies = (
            cfg["luad_validation_reserved_studies"]
            + cfg["luad_advanced_generalization_reserved_studies"]
        )
        assert not set(chosen.donor_id) & set(obs.loc[obs.study.isin(reserved_studies), "donor_id"])
        roles.to_csv(root / "results/tables/03_cohort_roles_v1.csv", index=False)
        comp = pd.crosstab(
            obs.loc[obs.origin.eq("tumor_primary"), "study"],
            obs.loc[obs.origin.eq("tumor_primary"), "cell_type_major"],
        )
        comp.to_csv(root / "results/tables/03_primary_compartment_coverage.csv")
        print("Reading selected count rows...", flush=True)
        counts = read_csr_rows(f["layers/count"], np.flatnonzero(mask))
        var = pd.DataFrame(
            {"gene_symbol": base.read_column(f["var/feature_name"])},
            index=pd.Index(base.read_column(f["var/_index"]), name="gene_id"),
        )
    assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
    assert np.all(abs(counts.data - np.rint(counts.data)) <= 1e-5)
    counts.eliminate_zeros()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    chosen["total_counts_retained_genes"] = totals
    chosen["n_genes_retained"] = np.diff(counts.indptr)
    mito = var.gene_symbol.str.startswith("MT-").to_numpy()
    if mito.any():
        chosen["mito_fraction_retained_genes"] = np.divide(
            np.asarray(counts[:, mito].sum(axis=1)).ravel(),
            totals,
            out=np.zeros(len(totals)),
            where=totals > 0,
        )
    else:
        chosen["mito_fraction_retained_genes"] = np.nan
    chosen["mitochondrial_qc_available"] = bool(mito.any())
    chosen["basic_qc_pass"] = (chosen.n_genes_retained >= cfg["qc"]["min_genes"]) & (totals > 0)
    if mito.any():
        chosen["basic_qc_pass"] &= (
            chosen.mito_fraction_retained_genes <= cfg["qc"]["max_mito_fraction"]
        )
    chosen["production_qc_complete"] = False
    chosen["treatment_status"] = "no_prior_treatment_series_surgical_subset"
    chosen.to_csv(root / "results/tables/03_discovery_cell_qc.csv")
    summary = chosen.groupby(["sample", "donor_id", "uicc_stage"]).agg(
        cells_before=("basic_qc_pass", "size"),
        cells_after=("basic_qc_pass", "sum"),
        median_genes=("n_genes_retained", "median"),
        median_mito=("mito_fraction_retained_genes", "median"),
    )
    summary.to_csv(root / "results/tables/03_discovery_sample_qc.csv")
    keep = chosen.basic_qc_pass.to_numpy()
    counts = counts[keep].astype(np.float32)
    # Keep original integer-valued counts alongside library-size-normalized log expression.
    norm = counts.copy()
    size = np.asarray(norm.sum(axis=1)).ravel()
    norm = sparse.diags(cfg["qc"]["normalization_target"] / size).dot(norm).tocsr()
    np.log1p(norm.data, out=norm.data)
    data = ad.AnnData(X=norm, obs=chosen.loc[keep].copy(), var=var)
    data.layers["counts"] = counts
    data.uns["provenance"] = {
        "source_sha256": source["sha256"],
        "source_layer": "layers/count",
        "selection_config_sha256": hashlib.sha256(
            (root / "configs/cohort_selection_v1.json").read_bytes()
        ).hexdigest(),
        "status": "QC preparation only; no discovery or validation fitted",
        "limitation": cfg["qc_limitations"],
    }
    print("Writing count-preserving QC object...", flush=True)
    data.write_h5ad(output, compression="gzip")
    # Reopen the artifact before recording the checksum used by the first PCA benchmark.
    saved = ad.read_h5ad(output, backed="r")
    try:
        if saved.shape != data.shape or not saved.obs_names.equals(data.obs_names):
            raise ValueError("Saved discovery H5AD differs in shape or cell order")
        for row in (0, data.n_obs // 2, data.n_obs - 1):
            raw = saved.layers["counts"][row].toarray().ravel()
            normalized = np.log1p(raw * (cfg["qc"]["normalization_target"] / raw.sum()))
            np.testing.assert_allclose(saved.X[row].toarray().ravel(), normalized, rtol=1e-5)
    finally:
        saved.file.close()
    with output.open("rb") as stream:
        output_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    verified = dict(
        output_sha256=output_digest,
        shape=list(data.shape),
        sampled_normalization_checks_passed=True,
    )
    (root / "results/reports/03_output_verification.json").write_text(
        json.dumps(verified, indent=2)
    )
    report = {
        "cells_before": len(chosen),
        "cells_after": data.n_obs,
        "genes": data.n_vars,
        "donors_after": int(data.obs.donor_id.nunique()),
        "mitochondrial_genes": int(mito.sum()),
        "doublet_status_counts_before": chosen.doublet_status.value_counts().to_dict(),
        "output": str(output),
        "validation_expression_used": False,
        "discovery_fitted": False,
        "validation_released": False,
        "mitochondrial_qc_available": bool(mito.any()),
        "production_qc_complete": False,
    }
    (root / "results/reports/03_discovery_preparation.json").write_text(
        json.dumps(report, indent=2)
    )
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
