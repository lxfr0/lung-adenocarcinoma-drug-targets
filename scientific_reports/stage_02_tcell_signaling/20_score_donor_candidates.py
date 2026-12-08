"""
Author: Alexander Rahman
Purpose: Score expression co-detection and pseudobulk abundance for each candidate and donor in ten prepared cohorts.
"""

from __future__ import annotations

import argparse
from collections import Counter
from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, vstack


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "results/10_candidate_manifest/frozen_candidate_manifest.csv"
LEGACY_EDGES = {
    "CXCL12_CXCR4": "CPI-SS0A28DCA72::Stromal->T_NK",
    "TGFB1_TGFBR1_TGFBR2": "CPI-SC0DABCC4B5::T_NK->Myeloid",
}


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha256(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def read_candidates(path, proxy_audit):
    frozen = pd.read_csv(path, dtype=str, keep_default_na=False)
    if frozen.empty or not frozen.candidate_id.is_unique:
        raise ValueError("The frozen candidate manifest is empty or has duplicate IDs.")
    proxies = pd.read_csv(proxy_audit, dtype=str)
    proxy_ids = set(proxies.id_cp_interaction)
    candidates = []
    for row in frozen.itertuples(index=False):
        left = tuple(filter(None, row.partner_a_genes.split(";")))
        right = tuple(filter(None, row.partner_b_genes.split(";")))
        if not left or not right:
            basis = "unresolved_endpoint"
        elif row.id_cp_interaction in proxy_ids:
            basis = "nonprotein_enzyme_proxy"
        else:
            basis = "protein_endpoints"
        candidates.append({
            "candidate_id": row.candidate_id,
            "interaction_id": row.id_cp_interaction,
            "interacting_pair": row.interacting_pair,
            "directionality": row.directionality,
            # The discovery script uses T-only subsets in its T_NK_* groups.
            "group_a": "T" if row.broad_group_a == "T_NK" else row.broad_group_a,
            "group_b": "T" if row.broad_group_b == "T_NK" else row.broad_group_b,
            "genes_a": left,
            "genes_b": right,
            "endpoint_basis": basis,
        })
    return candidates


def read_expression(count_path, label_path, genes, expected):
    """Read prepared raw counts in row chunks and keep only observed candidate genes."""
    maps = pd.read_csv(label_path, dtype={"cell_type_major": str, "compartment": str})
    if not maps.cell_type_major.is_unique or maps.compartment.isna().any():
        raise ValueError(f"Invalid or duplicate annotations in {label_path}")
    data = ad.read_h5ad(count_path, backed="r")
    try:
        if not data.obs_names.is_unique or not data.var_names.is_unique:
            raise ValueError(f"Duplicate cells or genes in {count_path}")
        obs = data.obs[["donor_id", "cell_type_major"]].copy()
        if obs.isna().any().any() or obs.donor_id.astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing donor or cell-type labels in {count_path}")
        label_counts = obs.cell_type_major.astype(str).value_counts().to_dict()
        if label_counts != dict(zip(maps.cell_type_major, maps.cells, strict=True)):
            raise ValueError(f"Count and archived cell-type label inventories differ in {count_path}")
        obs["compartment"] = obs.cell_type_major.astype(str).map(
            dict(zip(maps.cell_type_major, maps.compartment, strict=True))
        )
        if data.n_obs != expected["eligible_cells"] or obs.donor_id.nunique() != expected["donors"]:
            raise ValueError(f"Prepared cohort cell or donor inventory differs in {count_path}")
        observed = [gene for gene in genes if gene in data.var_names]
        indices = data.var_names.get_indexer(observed)
        selected = []
        totals = []
        source = data.X
        for start in range(0, data.n_obs, 4096):
            counts = csr_matrix(source[start:start + 4096, :])
            if not np.isfinite(counts.data).all() or (counts.data < 0).any():
                raise ValueError(f"Invalid raw counts in {count_path}")
            totals.append(np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel())
            narrowed = counts[:, indices].tocsr()
            narrowed.eliminate_zeros()
            selected.append(narrowed)
    finally:
        data.file.close()
    return obs, vstack(selected, format="csr"), np.concatenate(totals), observed


def score_cohort(obs, counts, totals, genes, candidates, cohort, role, min_cells, thresholds):
    endpoints = {(c[f"group_{side}"], c[f"genes_{side}"])
                 for c in candidates for side in ("a", "b")}
    gene_index = {gene: i for i, gene in enumerate(genes)}
    requires = {
        (group, endpoint): [gene_index[g] for g in endpoint]
        for group, endpoint in endpoints if endpoint and all(g in gene_index for g in endpoint)
    }
    groups = obs.groupby(["donor_id", "compartment"], observed=True).indices
    donors = sorted(obs.donor_id.unique())
    for donor in donors:
        compartment_counts = {}
        cell_counts = {}
        for group in sorted({group for group, _ in endpoints}):
            positions = groups.get((donor, group))
            n_cells = 0 if positions is None else len(positions)
            cell_counts[group] = n_cells
            if n_cells == 0:
                continue
            matrix = counts[positions]
            depth = totals[positions].sum()
            if depth <= 0:
                raise ValueError(f"Zero raw library depth for {cohort}/{donor}/{group}")
            detection = np.asarray(matrix.getnnz(axis=0)).ravel() / n_cells
            cpm = np.asarray(matrix.sum(axis=0, dtype=np.float64)).ravel() * 1e6 / depth
            compartment_counts[group] = matrix, detection, cpm

        measures = {}
        for (group, endpoint), cols in requires.items():
            if group not in compartment_counts:
                continue
            matrix, detection, cpm = compartment_counts[group]
            fractions = detection[cols]
            joint = (float(fractions[0]) if len(cols) == 1 else
                     float(np.mean(matrix[:, cols].getnnz(axis=1) == len(cols))))
            measures[group, endpoint] = {
                "minimum_detection": float(fractions.min()),
                "joint_detection": joint,
                "gene_detection": json.dumps(dict(zip(endpoint, fractions.round(8), strict=True))),
                "gene_pseudobulk_cpm": json.dumps(dict(zip(endpoint, cpm[cols].round(8), strict=True))),
            }

        for candidate in candidates:
            record = {
                "cohort": cohort, "role": role, "donor_id": str(donor), **candidate,
                "reasons": "", "minimum_detection_both": np.nan,
                "rna_compatibility": np.nan, "evaluable": False,
            }
            reasons = []
            for side in ("a", "b"):
                group, endpoint = candidate[f"group_{side}"], candidate[f"genes_{side}"]
                record[f"genes_{side}"] = ";".join(endpoint)
                record[f"cells_{side}"] = cell_counts[group]
                missing = sorted(set(endpoint) - gene_index.keys())
                record[f"missing_genes_{side}"] = ";".join(missing)
                if not endpoint:
                    reasons.append(f"unresolved_endpoint_{side}")
                if missing:
                    reasons.append(f"missing_genes_{side}")
                if cell_counts[group] < min_cells:
                    reasons.append(f"insufficient_cells_{side}")
                values = measures.get((group, endpoint), {})
                for key in ("minimum_detection", "joint_detection", "gene_detection", "gene_pseudobulk_cpm"):
                    record[f"{key}_{side}"] = values.get(key)

            record["evaluable"] = not reasons
            record["reasons"] = ";".join(reasons)
            if not reasons:
                left, right = record["minimum_detection_a"], record["minimum_detection_b"]
                record["minimum_detection_both"] = min(left, right)
                record["rna_compatibility"] = float(np.sqrt(left * right))
            for threshold, column in thresholds:
                record[column] = record["minimum_detection_both"] >= threshold if not reasons else None
            yield record


def summarize(donors, candidates, thresholds, primary_col, cohort_min, fraction_min, tiers):
    keys = ["candidate_id", "cohort", "role"]
    agg = {"donors": ("donor_id", "size"), "evaluable_donors": ("evaluable", "sum"),
           "median_rna_compatibility": ("rna_compatibility", "median")}
    agg.update({column: (column, "sum") for _, column in thresholds})
    cohort = donors.groupby(keys, sort=True).agg(**agg).reset_index()
    cohort["support_fraction"] = cohort[primary_col] / cohort.evaluable_donors.replace(0, np.nan)
    cohort["eligible_cohort"] = cohort.evaluable_donors.ge(cohort_min)
    cohort["cohort_support"] = cohort.eligible_cohort & cohort.support_fraction.ge(fraction_min)

    external = cohort[cohort.role.eq("external")]
    combined = external.groupby("candidate_id", sort=True).agg(
        external_donors=("donors", "sum"),
        evaluable_donors=("evaluable_donors", "sum"),
        supporting_donors=(primary_col, "sum"),
        external_cohorts_with_data=("evaluable_donors", lambda sizes: sizes.gt(0).sum()),
        eligible_cohorts=("eligible_cohort", "sum"),
        supporting_cohorts=("cohort_support", "sum"),
    ).reset_index()
    combined["support_fraction"] = combined.supporting_donors / combined.evaluable_donors.replace(0, np.nan)
    combined = pd.DataFrame(candidates).merge(combined, on="candidate_id", validate="one_to_one")
    for side in ("a", "b"):
        combined[f"genes_{side}"] = combined[f"genes_{side}"].map(";".join)

    def evidence(row):
        if row.evaluable_donors == 0:
            return "not_evaluable"
        if row.endpoint_basis != "protein_endpoints":
            return "exploratory"
        for name in ("primary", "limited", "exploratory"):
            limits = tiers[name]
            if (row.external_cohorts_with_data >= limits["min_external_cohorts"]
                    and row.evaluable_donors >= limits["min_external_donors"]):
                return name
        return "exploratory"

    combined["coverage_tier"] = combined.apply(evidence, axis=1)
    return cohort, combined


def check_baseline(donors, legacy_path, aliases, primary_col):
    """Check both preexisting edges at the donor level against archived broad rows."""
    legacy = pd.read_csv(legacy_path)
    reports = {}
    for edge, candidate in LEGACY_EDGES.items():
        old = legacy.loc[legacy.edge.eq(edge) & legacy.scope.eq("broad")].copy()
        old["cohort"] = old.cohort.replace({old: new for new, old in aliases.items()})
        new = donors.loc[donors.candidate_id.eq(candidate)]
        match = new.merge(old, on=["cohort", "donor_id"], how="outer", indicator=True,
                          suffixes=("_new", "_old"), validate="one_to_one")
        mismatch = (
            match["_merge"].ne("both") | match.evaluable_new.ne(match.evaluable_old)
            | match[primary_col].eq(True).ne(match.observed_support.eq(True))
            | match.cells_a.ne(match.sender_cells) | match.cells_b.ne(match.receiver_cells)
        )
        reports[edge] = {"compared_donor_rows": len(match), "mismatched_rows": int(mismatch.sum())}
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-project", type=Path, default=ROOT.parent)
    parser.add_argument("--baseline-snapshot", type=Path, default=ROOT / "source_data/baseline_snapshot")
    parser.add_argument("--proxy-audit", type=Path, default=ROOT / "source_data/baseline_snapshot/excluded_nonprotein_proxies.csv")
    parser.add_argument("--manifest", default=DEFAULT_MANIFEST, type=Path)
    parser.add_argument("--output-dir", default=ROOT / "results/20_donor_scoring", type=Path)
    parser.add_argument("--strict-provenance", action="store_true")
    args = parser.parse_args()
    design = json_read(ROOT / "configs/study_design_v2.json")
    settings = json_read(ROOT / "configs/donor_scoring_v2.json")
    project = args.baseline_project.resolve()
    aliases = settings["cohort_folder_aliases"]
    proxy_audit = args.proxy_audit
    candidates = read_candidates(args.manifest, proxy_audit)
    requested = [design["discovery_cohort"], *design["external_cohorts"]]
    if len(set(requested)) != len(requested):
        raise ValueError("Duplicate cohort IDs in the study design.")
    min_cells = design["primary_min_cells_per_compartment"]
    primary = design["primary_detection_fraction"]
    thresholds = [(value, f"support_at_{100 * value:g}pct")
                  for value in sorted({primary, *design["sensitivity_detection_fractions"]})]
    primary_col = dict(thresholds)[primary]
    genes = sorted({gene for c in candidates for side in ("a", "b") for gene in c[f"genes_{side}"]})

    provenance = []
    rows = []
    for cohort in requested:
        folder = aliases.get(cohort, cohort)
        prepared = project / settings["prepared_cohorts"] / folder
        counts_path = prepared / "counts.h5ad"
        meta = json_read(prepared / "cohort.json")
        labels_path = project / settings["archived_label_maps"] / folder / "label_mapping.csv"
        role = "discovery_anchor" if cohort == design["discovery_cohort"] else "external"
        if meta["role"] != role:
            raise ValueError(f"Cohort role mismatch for {cohort}.")
        digest = sha256(counts_path)
        hash_match = digest == meta["output_sha256"]
        if not hash_match:
            if args.strict_provenance:
                raise ValueError(f"Prepared count hash mismatch for {cohort}.")
            print(f"Warning: prepared count hash mismatch for {cohort}", flush=True)
        obs, counts, totals, observed = read_expression(counts_path, labels_path, genes, meta)
        rows.extend(score_cohort(obs, counts, totals, observed, candidates, cohort, role, min_cells, thresholds))
        provenance.append({
            "cohort": cohort, "source_folder": folder, "role": role,
            "cells": len(obs), "donors": int(obs.donor_id.nunique()), "candidate_genes_measured": len(observed),
            "counts": str(counts_path), "counts_sha256": digest,
            "counts_hash_matches_archive": hash_match, "label_map_sha256": sha256(labels_path),
        })
        print(f"{cohort}: {len(obs):,} cells, {obs.donor_id.nunique()} donors, "
              f"{len(observed)}/{len(genes)} measured endpoint genes", flush=True)

    donors = pd.DataFrame(rows)
    for _, column in thresholds:
        donors[column] = donors[column].astype("boolean")
    keys = ["candidate_id", "cohort", "donor_id"]
    if donors.duplicated(keys).any() or len(donors) != len(candidates) * sum(p["donors"] for p in provenance):
        raise ValueError("The candidate-by-donor table has duplicate or missing rows.")
    cohort, candidate = summarize(
        donors, candidates, thresholds, primary_col, settings["min_donors_for_cohort_summary"],
        settings["cohort_support_fraction"], design["evidence_tiers"],
    )
    legacy = args.baseline_snapshot / "all_donor_edge_detection.csv"
    checks = check_baseline(donors, legacy, aliases, primary_col)
    report = {
        "candidate_count": len(candidate), "donor_candidate_rows": len(donors), "cohorts": provenance,
        "candidate_genes": len(genes), "min_cells_per_compartment": min_cells,
        "detection_thresholds": dict(thresholds), "primary_detection_column": primary_col,
        "counts_by_endpoint_basis": dict(Counter(candidate.endpoint_basis)),
        "counts_by_coverage_tier": dict(Counter(candidate.coverage_tier)),
        "counts_by_endpoint_basis_and_coverage": {
            basis: dict(Counter(frame.coverage_tier))
            for basis, frame in candidate.groupby("endpoint_basis")
        },
        "baseline_broad_donor_checks": checks,
        "candidate_manifest_sha256": sha256(args.manifest),
        "nonprotein_endpoint_audit_sha256": sha256(proxy_audit),
        "dependencies": {name: version(name) for name in ("anndata", "numpy", "pandas", "scipy")},
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_dir) as temp:
        staged = Path(temp)
        donors.to_csv(staged / "donor_candidate_scores.csv.gz", index=False)
        cohort.to_csv(staged / "cohort_candidate_summary.csv", index=False)
        candidate.to_csv(staged / "external_candidate_summary.csv", index=False)
        (staged / "run_summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        for path in sorted(staged.iterdir()):
            path.replace(args.output_dir / path.name)
    for edge, check in checks.items():
        print(f"{edge}: {check['mismatched_rows']} mismatches "
              f"across {check['compared_donor_rows']} baseline donor rows")
    print(f"Wrote {len(donors):,} donor/candidate rows to {args.output_dir}")


if __name__ == "__main__":
    main()
