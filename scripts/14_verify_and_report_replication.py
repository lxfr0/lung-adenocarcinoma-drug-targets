"""
Author: Alexander Rahman
Purpose: Verify independent cell, donor and gene sets and summarize state replication.
Inputs: Stages 12–13 discovery freeze, transfer models, reserved assignments and contrasts.
Outputs: Verified replication figures, artifact manifest, summary and Markdown report.
"""

from pathlib import Path
from datetime import datetime
import hashlib
import json
import importlib
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import wilcoxon, false_discovery_control
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DISC = ROOT / "results/discovery/lineage_states_v1"
OUT = ROOT / "results/validation/frozen_state_replication_v1"
rep = importlib.import_module("13_frozen_state_replication")


def main():
    freeze = json.loads((DISC / "freeze.json").read_text())
    models = json.loads((OUT / "model_freeze.json").read_text())
    assert datetime.fromisoformat(freeze["created_utc"]) <= datetime.fromisoformat(
        models["created_utc"]
    )
    assert rep.sha(DISC / "frozen_signatures.csv") == freeze["signatures_sha256"]
    assert rep.sha(DISC / "cell_state_assignments.csv") == freeze["assignments_sha256"]
    assert rep.sha(OUT / "configuration.json") == models["protocol_sha256"]
    assert rep.sha(ROOT / "configs/validation_metadata_v1.json") == models["metadata_config_sha256"]
    for path, digest in models["models"].items():
        assert rep.sha(OUT / "models" / path) == digest
    signatures = pd.read_csv(DISC / "frozen_signatures.csv")
    # Enforce a disjoint gene set for transfer anchors and held-out marker tests.
    anchors = set(signatures.loc[signatures.partition.eq("anchor"), "gene_symbol"])
    tests = set(signatures.loc[signatures.partition.eq("test"), "gene_symbol"])
    assert not anchors & tests
    for path in (OUT / "models").glob("*.npz"):
        # These locally generated string arrays are loaded only after checking
        # the model's frozen checksum above; never use this on untrusted NPZs.
        model = np.load(path, allow_pickle=True)
        assert set(model["features"]) <= anchors and not set(model["features"]) & tests
    meta = pd.read_csv(OUT / "reserved_state_assignments.csv", index_col=0)
    discovery = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
    assert meta.index.is_unique and not set(meta.index) & set(discovery.index)
    assert not set(meta.donor_id) & set(discovery.donor_id)
    assert meta.donor_id.nunique() == 11
    assert not meta["sample"].str.contains("GSM3516669|GSM3516670").any()
    assert meta.study.eq("Laughney_Massague_2020").sum() == 11643
    assert meta.study.eq("He_Fan_2021").sum() == 44614
    results = pd.read_csv(OUT / "replication_results.csv")
    pairs = pd.read_csv(OUT / "donor_marker_contrasts.csv")
    for row in results.itertuples():
        values = pairs.loc[
            pairs.cohort.eq(row.cohort) & pairs.method.eq(row.method) & pairs.state.eq(row.state),
            "test_gene_mean_log2cpm_difference",
        ].to_numpy()
        assert len(values) == row.evaluable_donors
        p = (
            float(wilcoxon(values, alternative="greater", method="exact").pvalue)
            if len(values) >= 3 and np.any(values != 0)
            else 1.0
        )
        assert abs(p - row.p) < 1e-12
        if len(values):
            assert abs(np.median(values) - row.median_test_gene_difference) < 1e-12
    for _, part in results.groupby(["method", "cohort"]):
        np.testing.assert_allclose(part.q, false_discovery_control(part.p), rtol=1e-10)
    # Recompute the saved transfer decision on sampled cells using the retained
    # count object and frozen models; test genes remain absent from features.
    path = ROOT / "data/interim/reserved_luad_state_replication_v1.h5ad"
    data = ad.read_h5ad(path)
    assert data.obs_names.equals(meta.index)
    for mpath in (OUT / "models").glob("*.npz"):
        stem = mpath.stem
        method = "scanorama_genorefine" if stem.startswith("scanorama_genorefine_") else "scanorama"
        lineage = stem[len(method) + 1 :]
        ix = np.flatnonzero(meta.lineage.eq(lineage))[:20]
        if not len(ix):
            continue
        model = np.load(mpath, allow_pickle=True)
        cols = data.var_names.get_indexer(model["features"])
        assert (cols >= 0).all()
        log = rep.norm(data.X[ix]).toarray()[:, cols]
        label, _ = rep.assign(log, model)
        assert np.array_equal(label, meta.iloc[ix][method + "_state"].to_numpy())
    summary = json.loads((OUT / "summary.json").read_text())
    state_summary = pd.read_csv(DISC / "state_summary.csv")
    coverage = pd.read_csv(OUT / "cohort_coverage.csv")
    fit = pd.read_csv(OUT / "discovery_transfer_diagnostics.csv")
    counts = (
        state_summary.groupby(["method", "lineage"])
        .agg(
            clusters=("state", "size"),
            frozen_candidates=("status", lambda x: int(x.eq("frozen_candidate").sum())),
        )
        .reset_index()
    )
    counts.to_csv(DISC / "lineage_candidate_summary.csv", index=False)
    unassigned = {}
    for method in signatures.method.unique():
        unassigned[method] = float(meta[method + "_state"].str.startswith("unassigned").mean())
    report = [
        "# Lung lineage discovery and frozen state replication",
        "",
        "**No candidate met all predefined replication criteria in either reserved study.** "
        "Positive marker trends are retained, but are not reported as validated states.",
        "",
        "## Work completed",
        "",
        "Rebuilt within-lineage neighbor graphs for Scanorama and Scanorama + GenoRefine "
        "using the existing discovery embeddings. Seven broad atlas-informed lineages "
        "were considered. Cells labeled other remain unassigned. These are lineage-informed "
        "state candidates, not claims of entirely novel cell types.",
        "",
        f"Frozen candidate signatures: {freeze['candidate_states']['scanorama']} Scanorama and "
        f"{freeze['candidate_states']['scanorama_genorefine']} GenoRefine. Each has at least five "
        "discovery donors with paired state/comparator counts, and at least five genes "
        "in each anchor and test partition. Gene selection precedes held-out expression access.",
        "",
        "Applied discovery-fitted, donor-balanced expression centroids to 56,257 atlas cells "
        "from 11 reserved donors. The six Laughney primary donors contribute 11,643 cells; "
        "five He/Fan exploratory donors contribute 44,614. No integration, scaling, "
        "marker selection or distance threshold is fitted on held-out expression. "
        "All test genes are globally excluded from classifier features.",
        "",
        "| Cohort | Method | Frozen candidates | Evaluable in >=3 donors | Passed all criteria |",
        "|---|---|---:|---:|---:|",
    ]
    for r in summary["results"]:
        report.append(
            f"| {r['cohort']} | {r['method']} | {r['candidates']} | {r['estimable']} | {r['supported']} |"
        )
    report += [
        "",
        "## What the null result means",
        "",
        "Support required a one-sided donor-level exact Wilcoxon test with BH q<=0.05, "
        "median paired test-gene difference >=0.5 log2(1+CPM), and positive direction "
        "in >=80% of evaluable donors. Insufficiently sampled states stay in the "
        "multiple-testing family with P=1. Testing is per study and branch; the early-stage "
        "subset is a separate sensitivity analysis.",
        "",
        "The result does not prove that the states are absent. Many states have only "
        "three or four evaluable donors, making the minimum one-sided exact P value "
        "0.125 or 0.0625 even if every donor has the expected direction. Two primary "
        "Laughney donors contribute only 155 and 231 total cells.",
        "",
        f"The fixed classifier reproduces its own discovery cluster assignments with "
        f"agreement ranging from {fit.discovery_assignment_agreement.min():.1%} to "
        f"{fit.discovery_assignment_agreement.max():.1%} across method/lineage combinations. "
        "This is a material transfer-model limitation; the test probes that particular "
        "frozen representation of the state, rather than disproving all possible biological definitions. "
        "No parameters were changed in response to held-out outcomes.",
        "",
        "## Cohort corrections and limits",
        "",
        "Excluded Laughney LX679/GSM3516669 for chemotherapy exposure and "
        "LX680/GSM3516670 for mixed LUAD/large-cell neuroendocrine histology. "
        "The remaining primary set includes one stage-IV donor; a stage-I-only "
        "sensitivity was reported separately. He/Fan remains an EGFR-mutant "
        "exploratory cohort with unresolved treatment timing. See "
        "[validation_cohort_review_v1.md](validation_cohort_review_v1.md) for primary-source records.",
        "",
        "Counts are from the existing atlas layer. Original deposited count equivalence, "
        "new mitochondrial/doublet QC, genotype-based duplicate exclusion and independent "
        "broad-lineage annotation remain incomplete. No clinical response, spatial niche, "
        "causal suppression or drug efficacy claim is supported by this run.",
        "",
        "## Next analysis justified by these results",
        "",
        "Improve state transfer using donor-held-out discovery evaluation, without "
        "optimizing against these observed validation results. Keep this version and "
        "its null results locked. A revised test on these cohorts must be labeled "
        "exploratory; a new independently reserved cohort is needed for a fresh confirmatory "
        "test. Prioritize adequate independent donors per lineage/state, original counts "
        "and documented treatment/histology over total cell count. Drug-target ranking "
        "should not treat these unreplicated states as established mechanisms.",
        "",
        "## Reproduction",
        "",
        "`python scripts/12_lineage_states.py` (refuses to replace frozen signatures), "
        "`python scripts/13_frozen_state_replication.py` (refuses to replace a completed run), "
        "`python scripts/14_verify_and_report_replication.py`. Results are under "
        "`results/discovery/lineage_states_v1` and "
        "`results/validation/frozen_state_replication_v1`.",
    ]
    (ROOT / "docs/lineage_replication_results.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    # Show primary GenoRefine candidates without selecting by favorable outcome.
    plot = results[
        results.cohort.eq("Laughney_primary_no_chemo") & results.method.eq("scanorama_genorefine")
    ].sort_values("state")
    fig, (ax, other) = plt.subplots(1, 2, figsize=(14, 10), gridspec_kw={"width_ratios": [1.5, 1]})
    y = np.arange(len(plot))
    effect = plot.median_test_gene_difference.fillna(0).to_numpy()
    colors = np.where(plot.status.eq("estimable"), "#39779c", "#c7c7c7")
    ax.barh(y, effect, color=colors)
    ax.set_yticks(y, plot.state, fontsize=7)
    ax.axvline(0, color="black", linewidth=0.7)
    ax.axvline(0.5, color="grey", linestyle="--", linewidth=0.7)
    ax.set(
        title="Primary GenoRefine marker differences\nNo states pass all replication criteria",
        xlabel="Median donor-paired test-gene difference\nlog2(1+CPM); grey = insufficient donors",
    )
    for i, r in enumerate(plot.itertuples()):
        ax.text(max(0, effect[i]) + 0.05, i, f"n={r.evaluable_donors}", va="center", fontsize=7)
    c = coverage[coverage.study.eq("Laughney_Massague_2020")].copy()
    other.barh(c.donor_id.str.replace("Laughney_Massague_2020_", ""), c.cells, color="#39779c")
    other.set(title="Primary replication donor coverage", xlabel="Atlas-retained cells")
    fig.tight_layout()
    fig.savefig(OUT / "replication_diagnostics.png", dpi=150)
    plt.close(fig)
    verification = {
        "checks_passed": True,
        "signature_and_model_hashes": True,
        "anchor_test_disjoint": True,
        "excluded_samples_absent": True,
        "cell_and_donor_disjointness": True,
        "p_values_recomputed": True,
        "bh_checked_with_independent_scipy_implementation": True,
        "sampled_assignments_recomputed": True,
        "cells": len(meta),
        "donors": 11,
        "state_tests": len(results),
        "supported_tests": int(results.diagnostic_support.sum()),
        "unassigned_fraction": unassigned,
        "clinical_validation_complete": False,
    }
    (OUT / "verification.json").write_text(json.dumps(verification, indent=2))
    manifest = []
    for folder in [DISC, OUT]:
        for p in folder.rglob("*"):
            if p.is_file() and p.name != "artifact_manifest.csv":
                manifest.append(
                    {
                        "path": str(p.relative_to(ROOT)),
                        "bytes": p.stat().st_size,
                        "sha256": rep.sha(p),
                    }
                )
    pd.DataFrame(manifest).to_csv(OUT / "artifact_manifest.csv", index=False)
    print(json.dumps(verification, indent=2))


if __name__ == "__main__":
    main()
