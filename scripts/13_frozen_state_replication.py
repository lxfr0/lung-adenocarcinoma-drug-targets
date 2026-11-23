"""
Author: Alexander Rahman
Purpose: Transfer frozen discovery states to reserved LUAD cohorts and test held-out markers.
Inputs: Stage 12 frozen signatures, validation configuration, Kim counts and LuCA atlas.
Outputs: Transfer models, reserved-cell assignments, donor contrasts and replication tables.
"""

from pathlib import Path
from datetime import datetime, timezone
import hashlib
import importlib
import json
import numpy as np
import pandas as pd
import anndata as ad
import h5py
from scipy import sparse
from scipy.spatial.distance import cdist
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
DISC = ROOT / "results/discovery/lineage_states_v1"
OUT = ROOT / "results/validation/frozen_state_replication_v1"
extract = importlib.import_module("03_prepare_discovery")
base = importlib.import_module("00_inventory_and_cohorts")
CFG = {
    "state_assignment": "Nearest donor-balanced centroid in discovery-standardized anchor-gene log1p(CP10K) expression",
    "radius_quantile": 0.95,
    "minimum_feature_sd": 0.1,
    "minimum_group_cells": 10,
    "minimum_evaluable_donors": 3,
    "test": "One-sided exact Wilcoxon on donor-paired mean test-gene log2(1+CPM) differences",
    "multiplicity": "BH across all frozen candidate states within method and cohort; unestimable P=1",
    "diagnostic_support_rule": "q<=0.05, median donor difference>=0.5, fraction positive donors>=0.8",
    "normalization": "Same frozen uniquely mapped shared-gene universe for discovery and reserved cohorts",
    "clinical_inference": False,
    "raw_count_confirmatory_inference": False,
}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def norm(counts):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    assert (totals > 0).all()
    x = sparse.diags(10000 / totals).dot(counts.astype(np.float64)).tocsr()
    np.log1p(x.data, out=x.data)
    return x


def assign(matrix, model):
    """Use only discovery-fitted centroids and reject cells beyond their state-specific radius."""
    z = (matrix - model["mean"]) / model["sd"]
    pred = []
    dist = []
    for start in range(0, len(z), 2048):
        d = cdist(z[start : start + 2048], model["centroids"], "sqeuclidean") / z.shape[1]
        best = d.argmin(axis=1)
        minimum = d[np.arange(len(d)), best]
        label = np.asarray(model["classes"], dtype=object)[best]
        label[minimum > model["radius"][best]] = "unassigned_distance"
        pred.extend(label)
        dist.extend(minimum)
    return np.asarray(pred), np.asarray(dist)


def bh(p):
    """Adjust P values with Benjamini–Hochberg and restore the input ordering."""
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    sorted_p = p[order]
    adj = np.minimum.accumulate((sorted_p * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(adj, 1)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "summary.json").exists():
        raise FileExistsError("Replication already complete; do not retune")
    freeze = json.loads((DISC / "freeze.json").read_text())
    assert sha(DISC / "frozen_signatures.csv") == freeze["signatures_sha256"]
    assert sha(DISC / "cell_state_assignments.csv") == freeze["assignments_sha256"]
    assert sha(DISC / "shared_gene_universe.csv") == freeze["gene_universe_sha256"]
    signatures = pd.read_csv(DISC / "frozen_signatures.csv")
    genes = pd.read_csv(DISC / "shared_gene_universe.csv").gene_symbol.to_numpy()
    assignments = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
    all_test = set(signatures.loc[signatures.partition.eq("test"), "gene_symbol"])
    all_anchor = set(signatures.loc[signatures.partition.eq("anchor"), "gene_symbol"])
    assert not all_test & all_anchor
    metadata_cfg = json.loads((ROOT / "configs/validation_metadata_v1.json").read_text())
    (OUT / "configuration.json").write_text(json.dumps(CFG, indent=2))
    print("Fitting frozen anchor-only transfer models on discovery...", flush=True)
    discovery = ad.read_h5ad(ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad")
    assert discovery.obs_names.equals(assignments.index)
    index = pd.Index(discovery.var.gene_symbol).get_indexer(genes)
    assert (index >= 0).all()
    refcounts = discovery.layers["counts"][:, index].tocsr()
    refx = norm(refcounts)
    models = {}
    fitting = []
    modeldir = OUT / "models"
    modeldir.mkdir(exist_ok=True)
    for (method, lineage), sig in signatures.groupby(["method", "lineage"], sort=True):
        features = np.sort(sig.loc[sig.partition.eq("anchor"), "gene_symbol"].unique())
        assert not set(features) & all_test
        cols = pd.Index(genes).get_indexer(features)
        keep = assignments.lineage.eq(lineage).to_numpy()
        x = refx[keep][:, cols].toarray()
        mean = x.mean(axis=0)
        sd = np.maximum(x.std(axis=0), CFG["minimum_feature_sd"])
        z = (x - mean) / sd
        labels = assignments.loc[keep, method + "_state"].astype(str).to_numpy()
        donor = assignments.loc[keep, "donor_id"].astype(str).to_numpy()
        classes = np.sort(np.unique(labels))
        centroids = []
        radius = []
        for cl in classes:
            member = labels == cl
            per_donor = [
                z[member & (donor == d)].mean(axis=0)
                for d in np.unique(donor[member])
                if (member & (donor == d)).sum() >= 10
            ]
            center = np.mean(per_donor, axis=0) if per_donor else z[member].mean(axis=0)
            centroids.append(center)
            radius.append(
                np.quantile(np.mean((z[member] - center) ** 2, axis=1), CFG["radius_quantile"])
            )
        model = {
            "features": features,
            "classes": classes,
            "mean": mean,
            "sd": sd,
            "centroids": np.asarray(centroids),
            "radius": np.asarray(radius),
        }
        path = modeldir / f"{method}_{lineage}.npz"
        np.savez_compressed(path, **model)
        models[(method, lineage)] = model
        predicted, _ = assign(x, model)
        fitting.append(
            {
                "method": method,
                "lineage": lineage,
                "cells": int(keep.sum()),
                "anchor_features": len(features),
                "discovery_assignment_agreement": float(np.mean(predicted == labels)),
                "discovery_rejected_fraction": float(np.mean(predicted == "unassigned_distance")),
            }
        )
    pd.DataFrame(fitting).to_csv(OUT / "discovery_transfer_diagnostics.csv", index=False)
    model_freeze = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "validation_expression_used": False,
        "signature_freeze_sha256": sha(DISC / "freeze.json"),
        "protocol_sha256": sha(OUT / "configuration.json"),
        "metadata_config_sha256": sha(ROOT / "configs/validation_metadata_v1.json"),
        "models": {p.name: sha(p) for p in modeldir.glob("*.npz")},
        "anchor_test_disjoint": True,
        "classes_include_unfrozen_states": True,
    }
    (OUT / "model_freeze.json").write_text(json.dumps(model_freeze, indent=2))
    del discovery, refcounts, refx
    print("Models frozen. Reading only the selected reserved expression rows...", flush=True)
    manifest = json.loads((ROOT / "configs/source_manifest.json").read_text())
    source = next(s for s in manifest if s["path"].endswith("lung_cancer_raw.h5ad"))
    stat = (ROOT / source["path"]).stat()
    assert (stat.st_size, stat.st_mtime_ns) == (source["bytes"], source["mtime_ns"])
    # Select the prespecified primary and secondary validation samples before reading expression.
    selected_names = {
        metadata_cfg["primary_validation_study"] + "_" + s for s in metadata_cfg["primary_samples"]
    }
    selected_names |= {
        metadata_cfg["secondary_study"] + "_" + s for s in metadata_cfg["secondary_samples"]
    }
    with h5py.File(ROOT / source["path"]) as f:
        fields = [
            "study",
            "dataset",
            "sample",
            "donor_id",
            "disease",
            "origin",
            "uicc_stage",
            "cell_type_major",
            "doublet_status",
        ]
        obs = pd.DataFrame(
            {k: base.read_column(f["obs"][k]) for k in fields},
            index=pd.Index(base.read_column(f["obs/_index"]), name="cell_id"),
        )
        mask = (
            obs["sample"].isin(selected_names)
            & obs.origin.eq("tumor_primary")
            & obs.disease.eq("lung adenocarcinoma")
        )
        meta = obs.loc[mask].copy()
        assert not set(meta.index) & set(assignments.index)
        assert not set(meta.donor_id) & set(assignments.donor_id)
        assert meta.donor_id.nunique() == 11 and meta["sample"].nunique() == 11
        var = pd.Index(base.read_column(f["var/feature_name"]))
        gene_idx = var.get_indexer(genes)
        assert (gene_idx >= 0).all()
        raw = extract.read_csr_rows(f["layers/count"], np.flatnonzero(mask))
        counts = raw[:, gene_idx].tocsr()
        del raw
    counts.eliminate_zeros()
    assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
    assert np.all(np.abs(counts.data - np.rint(counts.data)) <= 1e-5)
    size = np.asarray(counts.sum(axis=1)).ravel()
    detected = np.diff(counts.indptr)
    keep = (size > 0) & (detected >= 200)
    meta["basic_qc_pass"] = keep
    meta["counts_shared_genes"] = size
    meta["genes_shared"] = detected
    meta.to_csv(OUT / "reserved_cell_qc.csv", index_label="cell_id")
    meta = meta.loc[keep].copy()
    counts = counts[keep]
    groups = json.loads((DISC / "configuration.json").read_text())["lineages"]
    mapping = {t: g for g, ts in groups.items() for t in ts}
    meta["lineage"] = meta.cell_type_major.map(mapping).fillna("unassigned")
    meta["treatment_review"] = np.where(
        meta.study.eq("Laughney_Massague_2020"),
        "GEO_chemotherapy_No_other_treatments_not_verified",
        "unknown",
    )
    x = norm(counts)
    for method in signatures.method.unique():
        meta[method + "_state"] = "unassigned_lineage"
    for (method, lineage), model in models.items():
        rows = np.flatnonzero(meta.lineage.eq(lineage))
        cols = pd.Index(genes).get_indexer(model["features"])
        if len(rows) == 0:
            continue
        predicted, distance = assign(x[rows][:, cols].toarray(), model)
        meta.loc[meta.index[rows], method + "_state"] = predicted
        meta.loc[meta.index[rows], method + "_distance"] = distance
    meta.to_csv(OUT / "reserved_state_assignments.csv", index_label="cell_id")
    saved = ad.AnnData(
        X=counts, obs=meta.copy(), var=pd.DataFrame(index=pd.Index(genes, name="gene_symbol"))
    )
    saved.uns["analysis_status"] = (
        "Provisional atlas counts, no new mitochondrial or doublet QC; X is counts"
    )
    saved.write_h5ad(
        ROOT / "data/interim/reserved_luad_state_replication_v1.h5ad", compression="gzip"
    )
    del saved, x
    cohorts = {
        "Laughney_primary_no_chemo": meta.study.eq("Laughney_Massague_2020").to_numpy(),
        "Laughney_early_stage_sensitivity": (
            meta.study.eq("Laughney_Massague_2020") & meta.uicc_stage.eq("I")
        ).to_numpy(),
        "He_EGFR_exploratory_treatment_unknown": meta.study.eq("He_Fan_2021").to_numpy(),
    }
    donor = meta.donor_id.astype(str).to_numpy()
    results = []
    pairs = []
    for cohort, cohort_mask in cohorts.items():
        for (method, state), sig in signatures.groupby(["method", "state"], sort=True):
            lineage = sig.lineage.iloc[0]
            testing = sig.loc[sig.partition.eq("test"), "gene_symbol"].to_numpy()
            cols = pd.Index(genes).get_indexer(testing)
            assert len(cols) >= 5
            lineage_mask = cohort_mask & meta.lineage.eq(lineage).to_numpy()
            member = meta[method + "_state"].eq(state).to_numpy()
            inside = lineage_mask & member
            outside = lineage_mask & ~member
            delta = []
            for d in np.unique(donor[cohort_mask]):
                a = inside & (donor == d)
                b = outside & (donor == d)
                if min(a.sum(), b.sum()) < CFG["minimum_group_cells"]:
                    continue
                ca = np.asarray(counts[a].sum(axis=0), dtype=float).ravel()
                cb = np.asarray(counts[b].sum(axis=0), dtype=float).ravel()
                difference = float(
                    np.mean(
                        np.log2(1 + ca[cols] / ca.sum() * 1e6)
                        - np.log2(1 + cb[cols] / cb.sum() * 1e6)
                    )
                )
                delta.append(difference)
                pairs.append(
                    {
                        "cohort": cohort,
                        "method": method,
                        "state": state,
                        "donor_id": d,
                        "state_cells": int(a.sum()),
                        "comparison_cells": int(b.sum()),
                        "test_gene_mean_log2cpm_difference": difference,
                    }
                )
            n = len(delta)
            p = 1.0
            if n >= CFG["minimum_evaluable_donors"] and np.any(np.asarray(delta) != 0):
                p = float(wilcoxon(delta, alternative="greater", method="exact").pvalue)
            results.append(
                {
                    "cohort": cohort,
                    "method": method,
                    "state": state,
                    "lineage": lineage,
                    "state_cells": int(inside.sum()),
                    "evaluable_donors": n,
                    "test_genes": len(testing),
                    "median_test_gene_difference": float(np.median(delta)) if n else np.nan,
                    "positive_donor_fraction": float(np.mean(np.asarray(delta) > 0))
                    if n
                    else np.nan,
                    "p": p,
                    "status": "estimable"
                    if n >= CFG["minimum_evaluable_donors"]
                    else "insufficient_donors",
                }
            )
        print("Completed frozen-marker tests:", cohort, flush=True)
    result = pd.DataFrame(results)
    result["q"] = result.groupby(["cohort", "method"]).p.transform(lambda p: bh(p))
    result["diagnostic_support"] = (
        result.status.eq("estimable")
        & result.q.le(0.05)
        & result.median_test_gene_difference.ge(0.5)
        & result.positive_donor_fraction.ge(0.8)
    )
    result.to_csv(OUT / "replication_results.csv", index=False)
    pd.DataFrame(pairs).to_csv(OUT / "donor_marker_contrasts.csv", index=False)
    meta.groupby(["study", "donor_id", "sample"]).size().rename("cells").reset_index().to_csv(
        OUT / "cohort_coverage.csv", index=False
    )
    summary = {
        "complete": True,
        "status": "provisional_atlas_based_replication",
        "cells": len(meta),
        "donors": meta.donor_id.nunique(),
        "discovery_signatures_unchanged": sha(DISC / "frozen_signatures.csv")
        == freeze["signatures_sha256"],
        "model_frozen_before_expression": True,
        "validation_integration_fitted": False,
        "anchor_test_genes_disjoint": True,
        "clinical_validation_complete": False,
        "raw_source_counts_verified": False,
        "results": result.groupby(["cohort", "method"])
        .agg(
            candidates=("state", "size"),
            estimable=("status", lambda x: int(x.eq("estimable").sum())),
            supported=("diagnostic_support", "sum"),
        )
        .reset_index()
        .to_dict("records"),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
