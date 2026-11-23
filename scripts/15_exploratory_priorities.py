"""
Author: Alexander Rahman
Purpose: Rank exploratory states while retaining weak, discordant and absent evidence.
Inputs: Stages 12–14 frozen state discovery and reserved-cohort replication results.
Outputs: All-state rankings, per-state marker evidence, checksum manifests and report.
"""

import hashlib
import json
import platform
import re
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
DISC = ROOT / "results/discovery/lineage_states_v1"
REPL = ROOT / "results/validation/frozen_state_replication_v1"
OUT = ROOT / "results/discovery/exploratory_priorities_v2"
POLICY = ROOT / "configs/exploratory_analysis_policy_v2.json"
METHODS = ["scanorama", "scanorama_genorefine"]
COHORTS = {
    "Laughney_primary_no_chemo": "laughney",
    "He_EGFR_exploratory_treatment_unknown": "he",
    "Laughney_early_stage_sensitivity": "laughney_early",
}


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def summarize_markers(
    state_counts,
    comparison_counts,
    state_sizes,
    comparison_sizes,
    detection,
    symbols,
    technical,
    minimum,
):
    valid = (state_sizes >= minimum) & (comparison_sizes >= minimum)
    table = pd.DataFrame(
        {"gene_symbol": symbols, "detection_fraction": detection, "technical_flag": technical}
    )
    if valid.any():
        x, y = state_counts[valid], comparison_counts[valid]
        assert np.all(x.sum(axis=1) > 0) and np.all(y.sum(axis=1) > 0)
        diff = np.log2(1 + 1e6 * x / x.sum(axis=1, keepdims=True))
        diff -= np.log2(1 + 1e6 * y / y.sum(axis=1, keepdims=True))
        table["median_log2cpm_difference"] = np.median(diff, axis=0)
        table["positive_donor_fraction"] = (diff > 0).mean(axis=0)
        table["minimum_donor_difference"] = diff.min(axis=0)
        table["maximum_donor_difference"] = diff.max(axis=0)
    else:
        for col in [
            "median_log2cpm_difference",
            "positive_donor_fraction",
            "minimum_donor_difference",
            "maximum_donor_difference",
        ]:
            table[col] = np.nan
    table["marker_score"] = (
        table.median_log2cpm_difference.clip(lower=0)
        * table.positive_donor_fraction
        * np.sqrt(table.detection_fraction)
    )
    table["paired_donors"] = int(valid.sum())
    return table, valid


def main():
    if (OUT / "verification.json").exists():
        raise FileExistsError("Completed v2 output exists; use a new version for changes")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "markers").mkdir(exist_ok=True)
    cfg = json.loads(POLICY.read_text())
    # A before/after digest of every old result protects the original analysis.
    preserved = {
        str(p.relative_to(ROOT)): sha(p)
        for folder in [DISC, REPL]
        for p in folder.rglob("*")
        if p.is_file()
    }
    freeze = json.loads((DISC / "freeze.json").read_text())
    for filename, key in [
        ("configuration.json", "configuration_sha256"),
        ("frozen_signatures.csv", "signatures_sha256"),
        ("cell_state_assignments.csv", "assignments_sha256"),
        ("shared_gene_universe.csv", "gene_universe_sha256"),
    ]:
        assert sha(DISC / filename) == freeze[key], filename
    # Join original discovery and replication records before assigning exploratory priorities.
    old = pd.read_csv(DISC / "state_summary.csv").rename(
        columns={
            "status": "original_status",
            "paired_donors": "original_paired_donors",
            "top_genes": "original_top_genes",
        }
    )
    assignments = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
    external = pd.read_csv(REPL / "replication_results.csv")
    # Require exact labels rather than silently dropping an unexpected cohort.
    assert set(external.cohort) == set(COHORTS), sorted(external.cohort.unique())
    data = ad.read_h5ad(ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad")
    assert data.obs_names.equals(assignments.index)
    assert data.obs.study.eq("Kim_Lee_2020").all()
    symbols = pd.read_csv(DISC / "shared_gene_universe.csv").gene_symbol.to_numpy()
    columns = pd.Index(data.var.gene_symbol.astype(str)).get_indexer(symbols)
    assert (columns >= 0).all()
    counts = sparse.csr_matrix(data.layers["counts"][:, columns], dtype=np.float64)
    counts.eliminate_zeros()
    del data
    assert np.isfinite(counts.data).all() and (counts.data >= 0).all()
    assert np.equal(counts.data, np.floor(counts.data)).all()
    donors = pd.Categorical(assignments.donor_id)
    donor_codes = donors.codes
    n_donors, n_cells = len(donors.categories), len(assignments)
    technical = np.array(
        [
            bool(re.match(r"^(MT-|RPL|RPS|IG[HKL][VDJ])", str(g)))
            or g in {"XIST", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY"}
            for g in symbols
        ]
    )

    def aggregate(mask):
        ix = np.flatnonzero(mask)
        membership = sparse.csr_matrix(
            (np.ones(len(ix)), (donor_codes[ix], ix)), shape=(n_donors, n_cells)
        )
        return (membership @ counts).toarray(), np.bincount(donor_codes[ix], minlength=n_donors)

    lineage_sums = {
        lineage: aggregate(assignments.lineage.eq(lineage).to_numpy())
        for lineage in old.lineage.unique()
    }
    rows, marker_rows, overlap_rows, coverage_rows = [], [], [], []
    minimum = cfg["minimum_cells_per_donor_group_for_descriptive_contrast"]
    for row in old.itertuples(index=False):
        inside = assignments[row.method + "_state"].eq(row.state).to_numpy()
        state_counts, sizes = aggregate(inside)
        total, total_sizes = lineage_sums[row.lineage]
        comparison = total - state_counts
        assert (comparison >= 0).all() and int(sizes.sum()) == row.cells
        detection = np.asarray(counts[inside].getnnz(axis=0)).ravel() / inside.sum()
        table, valid = summarize_markers(
            state_counts,
            comparison,
            sizes,
            total_sizes - sizes,
            detection,
            symbols,
            technical,
            minimum,
        )
        selected = (
            table.loc[~table.technical_flag & table.marker_score.gt(0)]
            .sort_values(["marker_score", "gene_symbol"], ascending=[False, True])
            .head(cfg["display_genes_per_state"])
        )
        table.to_csv(OUT / "markers" / f"{row.method}_{row.state}.csv.gz", index=False)
        n = int(valid.sum())
        summary = {
            "method": row.method,
            "state": row.state,
            "descriptive_paired_donors": n,
            "displayed_markers": len(selected),
            "exploratory_top_genes": ";".join(selected.gene_symbol.head(6)),
            "discovery_marker_priority": selected.marker_score.mean() * n / (n + 3),
            "donor_coverage_note": (
                "No pairs with five cells in each group"
                if n == 0
                else "Only one or two paired donors"
                if n < 3
                else "At least three paired donors"
            ),
        }
        rows.append(summary)
        for donor, a, b, used in zip(donors.categories, sizes, total_sizes - sizes, valid):
            coverage_rows.append(
                {
                    "method": row.method,
                    "state": row.state,
                    "donor_id": donor,
                    "state_cells": a,
                    "comparison_cells": b,
                    "used_for_contrast": bool(used),
                }
            )
        selected = selected.assign(method=row.method, state=row.state, lineage=row.lineage)
        marker_rows.append(selected)
        other = next(m for m in METHODS if m != row.method)
        other_labels = assignments[other + "_state"]
        for candidate in sorted(other_labels[assignments.lineage.eq(row.lineage)].unique()):
            match = other_labels.eq(candidate).to_numpy()
            intersection = int((inside & match).sum())
            overlap_rows.append(
                {
                    "method": row.method,
                    "state": row.state,
                    "other_method": other,
                    "other_state": candidate,
                    "intersection_cells": intersection,
                    "jaccard": intersection / int((inside | match).sum()),
                }
            )
        print(
            f"{row.method}/{row.state}: {n} paired donors; {len(selected)} descriptive markers",
            flush=True,
        )

    priorities = old.merge(pd.DataFrame(rows), on=["method", "state"], validate="one_to_one")
    overlap = pd.DataFrame(overlap_rows).sort_values(
        ["jaccard", "other_state"], ascending=[False, True]
    )
    best = overlap.drop_duplicates(["method", "state"])
    priorities = priorities.merge(best, on=["method", "state"], validate="one_to_one")
    metrics = [
        "state_cells",
        "evaluable_donors",
        "test_genes",
        "median_test_gene_difference",
        "positive_donor_fraction",
        "p",
        "q",
        "status",
        "diagnostic_support",
    ]
    for cohort, prefix in COHORTS.items():
        part = external.loc[external.cohort.eq(cohort), ["method", "state"] + metrics]
        part = part.rename(columns={k: prefix + "_" + k for k in metrics})
        priorities = priorities.merge(
            part, on=["method", "state"], how="left", validate="one_to_one"
        )
    fit = pd.read_csv(REPL / "discovery_transfer_diagnostics.csv")
    priorities = priorities.merge(
        fit[["method", "lineage", "discovery_assignment_agreement"]],
        on=["method", "lineage"],
        how="left",
        validate="many_to_one",
    )
    both = (
        priorities[["laughney_median_test_gene_difference", "he_median_test_gene_difference"]]
        .notna()
        .all(axis=1)
    )
    minimum_effect = priorities[
        ["laughney_median_test_gene_difference", "he_median_test_gene_difference"]
    ].min(axis=1, skipna=False)
    minimum_fraction = priorities[
        ["laughney_positive_donor_fraction", "he_positive_donor_fraction"]
    ].min(axis=1, skipna=False)
    minimum_n = priorities[["laughney_evaluable_donors", "he_evaluable_donors"]].min(
        axis=1, skipna=False
    )
    priorities["cross_study_priority"] = (
        minimum_effect * minimum_fraction * minimum_n / (minimum_n + 3)
    ).where(both)
    priorities["external_evidence"] = np.where(
        priorities.original_status.ne("frozen_candidate"),
        "Not tested in original freeze",
        np.where(
            both,
            "Original effects available in both studies",
            "Original effects missing in at least one study",
        ),
    )
    priorities = priorities.sort_values(
        ["method", "cross_study_priority", "discovery_marker_priority", "state"],
        ascending=[True, False, False, True],
        na_position="last",
    )
    priorities["exploratory_rank_within_method"] = priorities.groupby("method").cumcount() + 1
    priorities["discovery_rank_within_method"] = priorities.groupby(
        "method"
    ).discovery_marker_priority.rank(ascending=False, method="min", na_option="bottom")
    priorities.to_csv(OUT / "all_state_priorities.csv", index=False)
    recovered = priorities[priorities.original_status.ne("frozen_candidate")].sort_values(
        ["method", "discovery_rank_within_method", "state"]
    )
    recovered.to_csv(OUT / "previously_unselected_states.csv", index=False)
    pd.concat(marker_rows, ignore_index=True).to_csv(
        OUT / "displayed_marker_priorities.csv", index=False
    )
    pd.DataFrame(coverage_rows).to_csv(OUT / "discovery_donor_coverage.csv", index=False)
    overlap.to_csv(OUT / "cross_method_cell_overlap.csv", index=False)
    (OUT / "configuration.json").write_text(json.dumps(cfg, indent=2) + "\n")

    # Validate the joined evidence against the untouched source, including NaNs.
    assert len(priorities) == len(old) and not priorities.duplicated(["method", "state"]).any()
    for cohort, prefix in COHORTS.items():
        joined = priorities.set_index(["method", "state"])
        original = external[external.cohort.eq(cohort)].set_index(["method", "state"])
        for metric in ["p", "q", "median_test_gene_difference", "evaluable_donors"]:
            np.testing.assert_allclose(
                joined.loc[original.index, prefix + "_" + metric].to_numpy(dtype=float),
                original[metric].to_numpy(dtype=float),
                equal_nan=True,
            )
    assert priorities.loc[~both.reindex(priorities.index), "cross_study_priority"].isna().all()
    assert all(sha(ROOT / path) == digest for path, digest in preserved.items())
    summary = {
        "checks_passed": True,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "states_retained": len(priorities),
        "previously_unselected_states_restored": len(recovered),
        "states_with_descriptive_markers": int(priorities.displayed_markers.gt(0).sum()),
        "states_by_method": priorities.groupby("method").size().to_dict(),
        "no_p_or_q_filter": True,
        "original_tests_unchanged": True,
        "old_artifacts_verified_unchanged": len(preserved),
        "validation_models_refitted": False,
        "new_external_tests_run": False,
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "anndata": ad.__version__,
    }
    (OUT / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    (OUT / "preserved_artifact_checksums.json").write_text(json.dumps(preserved, indent=2) + "\n")
    write_report(priorities, recovered, summary)
    manifest = [
        {"path": str(p.relative_to(ROOT)), "sha256": sha(p), "bytes": p.stat().st_size}
        for p in sorted(OUT.rglob("*"))
        if p.is_file() and p.name != "artifact_manifest.csv"
    ]
    pd.DataFrame(manifest).to_csv(OUT / "artifact_manifest.csv", index=False)
    print(json.dumps(summary, indent=2), flush=True)


def write_report(priorities, recovered, summary):
    lines = [
        "# Exploratory lung state priorities",
        "",
        f"All {summary['states_retained']} existing state definitions are now available for follow-up, "
        f"including {len(recovered)} that were omitted from the original frozen candidate set. "
        "These are 48 Scanorama and 47 Scanorama + GenoRefine definitions of the same discovery cells, "
        "not 95 distinct biological populations.",
        "",
        "## What changed",
        "",
        "The five-donor, effect-size, detection, direction-fraction, and q-value thresholds no longer "
        "block exploratory follow-up. Descriptive contrasts use donor pairs with at least five cells "
        "in each group, reduced from ten. One- and two-donor results remain visible with their donor "
        "counts. Even states without evaluable pairs remain in the inventory. Positive markers are "
        "ordered by effect, direction consistency and detection; full tables retain negative effects "
        "and flagged technical genes. The anchor/test split remains attached to the old external "
        "tests, and is not required for the new descriptive marker lists.",
        "",
        "Stage and lung region are annotations and sensitivity analyses where supported, not entry "
        "requirements for exploratory LUAD analysis. Unknown treatment remains an explicitly labeled "
        "exploratory group. Subtypes and studies remain identifiable. Marker interpretation, "
        "communication hypotheses, target mapping, specificity analysis and evidence ranking can "
        "proceed without a formal replication pass.",
        "",
        "## Highest cross-study priorities in the GenoRefine branch",
        "",
        "This post hoc ordering uses the smaller original marker effect across Laughney and He/Fan, "
        "multiplied by the smaller positive-donor fraction and n/(n+3), where n is the smaller "
        "evaluable donor count. It is a transparent exploratory heuristic, not a statistical test. "
        "The early-stage subset is displayed in the CSV and does not count as a third independent study. "
        "Missing evidence remains missing. P and q values are carried over unchanged.",
        "",
        "| State | Discovery markers (re-ranked) | Laughney effect / donors | He/Fan effect / donors | Laughney q | He/Fan q |",
        "|---|---|---:|---:|---:|---:|",
    ]
    top = priorities[
        priorities.method.eq("scanorama_genorefine") & priorities.cross_study_priority.notna()
    ].head(10)
    for r in top.itertuples():
        lines.append(
            f"| {r.state} | {r.exploratory_top_genes.replace(';', ', ')} | "
            f"{r.laughney_median_test_gene_difference:.2f} / {int(r.laughney_evaluable_donors)} | "
            f"{r.he_median_test_gene_difference:.2f} / {int(r.he_evaluable_donors)} | "
            f"{r.laughney_q:.3f} | {r.he_q:.3f} |"
        )
    lines += [
        "",
        "Effects are median donor-paired mean test-gene differences in log2(1+CPM), "
        "within each broad lineage. They compare cell states, not tumor with normal tissue or "
        "treatment response. The re-ranked discovery markers in this table are not the revised "
        "subject of the old external tests: those tests retain their original frozen gene sets.",
        "",
        "## Previously unselected GenoRefine states",
        "",
        "These can now be investigated even though they were not tested in the original external "
        "freeze. The table is ordered by discovery marker priority, not external replication.",
        "",
        "| State | Old selection outcome | Descriptive paired donors | Re-ranked discovery markers |",
        "|---|---|---:|---|",
    ]
    for r in recovered[recovered.method.eq("scanorama_genorefine")].itertuples():
        lines.append(
            f"| {r.state} | {r.original_status} | {r.descriptive_paired_donors} | "
            f"{str(r.exploratory_top_genes).replace(';', ', ')} |"
        )
    lines += [
        "",
        "## Interpretation and reproducibility",
        "",
        "The original result of zero formal replication passes remains unchanged. It no longer "
        "halts exploratory analysis. Ranks favor reproducible identity-marker contrasts and do "
        "not by themselves establish disease specificity, causal immune suppression or drug "
        "activity. Original transfer-model limitations and cohort provenance notes remain relevant. "
        "Study/donor separation, original results and unknown metadata are preserved.",
        "",
        f"Verified all {summary['old_artifacts_verified_unchanged']} prior discovery/replication "
        "artifacts unchanged and checked joined P values, q values, effects and donor counts "
        "against their source tables. No new held-out expression was accessed and no external "
        "models were refitted.",
        "",
        "Run `python scripts/15_exploratory_priorities.py` for a new output location/version. "
        "A completed v2 run is protected against replacement. Policy: "
        "`configs/exploratory_analysis_policy_v2.json`. Full results: "
        "`results/discovery/exploratory_priorities_v2/all_state_priorities.csv`; gene-level "
        "tables are in its `markers` subdirectory.",
    ]
    (ROOT / "docs/exploratory_priorities_v2.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
