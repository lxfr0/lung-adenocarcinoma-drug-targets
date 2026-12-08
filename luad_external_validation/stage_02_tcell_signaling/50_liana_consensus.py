"""
Author: Alexander Rahman
Purpose: Run LIANA+ per donor and summarize the within-donor magnitude and specificity placements for the focal axes.
"""

from __future__ import annotations

import argparse
from collections import Counter
import importlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import time
import warnings

import anndata as ad
import liana as li
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parents[1]
scoring = importlib.import_module("20_score_donor_candidates")
focus_inputs = importlib.import_module("40_specificity_controls")
FOCAL = focus_inputs.FOCAL
TARGET_SUM = 10_000
MIN_CELLS = 10
SEED = 1337
PAIR_COLUMNS = ["source", "target", "ligand_complex", "receptor_complex"]
CONSENSUS = {"magnitude_rank": True, "specificity_rank": True}


def donor_input(data, rows, groups):
    counts = csr_matrix(data.X[rows, :], dtype=np.float32)
    counts.sum_duplicates()
    counts.eliminate_zeros()
    depth = np.asarray(counts.sum(axis=1)).ravel()
    if np.any(depth <= 0):
        raise ValueError("Zero raw library depth in LIANA+ input.")
    normalized = counts.multiply((TARGET_SUM / depth)[:, None]).tocsr()
    np.log1p(normalized.data, out=normalized.data)
    obs = pd.DataFrame({"cell_type": pd.Categorical(groups)}, index=data.obs_names[rows])
    return ad.AnnData(normalized, obs=obs, var=pd.DataFrame(index=data.var_names))


def score_columns():
    method_scores = {}
    aggregate = li.mt.rank_aggregate
    for family in (aggregate.magnitude_specs, aggregate.specificity_specs):
        for method_name, (score, ascending) in family.items():
            method_scores[score] = {"method": method_name, "ascending": bool(ascending)}
    return method_scores


def summarize_stromal(result, directions):
    subset = result[result.source.eq("Stromal") & result.target.eq("T")].copy()
    if subset.duplicated(PAIR_COLUMNS).any():
        raise ValueError("LIANA+ produced duplicate stromal-to-T-cell route keys.")
    for score, ascending in directions.items():
        if score not in subset:
            raise ValueError(f"LIANA+ output is missing the expected {score} score.")
        value = subset[score].replace([np.inf, -np.inf], np.nan)
        # Average ties. If the method's scores are constant, it has no within-donor ordering.
        if value.nunique() < 2:
            subset[f"{score}_placement"] = np.nan
            subset[f"{score}_rank"] = np.nan
        else:
            rank = value.rank(method="average", ascending=ascending)
            subset[f"{score}_rank"] = rank
            subset[f"{score}_placement"] = (rank - 1) / (value.notna().sum() - 1)
    return subset


def focal_rows(stromal, archived, directions, cohort, donor, threshold):
    manifest = []
    for label, (ligand, receptor) in FOCAL.items():
        expected = archived[label].loc[(cohort, donor)]
        ranked = stromal[stromal.ligand_complex.eq(ligand) & stromal.receptor_complex.eq(receptor)]
        ligand_fraction, receptor_fraction = float(expected.minimum_detection_a), float(expected.minimum_detection_b)
        # LIANA uses float mean. Verify agreement apart from numerical roundoff at threshold.
        expected_coverage = min(ligand_fraction, receptor_fraction) >= threshold
        near_boundary = abs(min(ligand_fraction, receptor_fraction) - threshold) < 1e-7
        if ranked.empty == expected_coverage and not near_boundary:
            raise ValueError(f"LIANA gate differs from archived detection fractions in {cohort}/{donor}/{label}.")
        record = {
            "cohort": cohort, "donor_id": str(donor), "threshold": threshold, "pair": label,
            "stromal_cells": int(expected.cells_a), "t_cells": int(expected.cells_b),
            "ligand_detection": ligand_fraction, "receptor_detection": receptor_fraction,
            "ranked_stromal_t_interactions": len(stromal), "passed_gate": not ranked.empty,
            "status": "ranked" if not ranked.empty else "expression_gate",
        }
        if not ranked.empty:
            row = ranked.iloc[0]
            np.testing.assert_allclose(
                [row["ligand_props"], row["receptor_props"]], [ligand_fraction, receptor_fraction], atol=1e-7,
                err_msg=f"LIANA detection differs from archive in {cohort}/{donor}/{label}",
            )
            for score in directions:
                for col in (score, f"{score}_rank", f"{score}_placement"):
                    record[col] = row[col]
        manifest.append(record)
    return manifest


def paired_comparisons(focal, directions):
    keys = ["cohort", "donor_id", "threshold"]
    a, b = [focal.loc[focal.pair.eq(name)] for name in FOCAL]
    joint = a.merge(b, on=keys, suffixes=("_cx", "_app"), validate="one_to_one")
    aggregate = []
    for threshold, frame in joint.groupby("threshold", sort=False):
        for cohort, group in [("ALL", frame), *frame.groupby("cohort", sort=True)]:
            for score in directions:
                col_a, col_b = f"{score}_placement_cx", f"{score}_placement_app"
                paired = group[[col_a, col_b]].dropna()
                diff = paired[col_a] - paired[col_b]
                wins_cx = int(diff.lt(-1e-12).sum())
                wins_app = int(diff.gt(1e-12).sum())
                aggregate.append({
                    "threshold": threshold, "cohort": cohort, "score": score, "donors": len(group),
                    "cx_passed_expression": int(group.passed_gate_cx.sum()),
                    "app_passed_expression": int(group.passed_gate_app.sum()),
                    "evaluable_paired_rank": len(paired), "cx_better": wins_cx, "app_better": wins_app,
                    "ties": len(paired) - wins_cx - wins_app,
                    "cx_median_placement": paired[col_a].median() if len(paired) else np.nan,
                    "app_median_placement": paired[col_b].median() if len(paired) else np.nan,
                    "median_cx_minus_app": diff.median() if len(paired) else np.nan,
                })
    return joint, pd.DataFrame(aggregate)


def write_results(out, focal, routes, resource, summary):
    directions = [*CONSENSUS, *summary["method_scores"]]
    donorwise, comparison = paired_comparisons(focal, directions)
    out.mkdir(parents=True, exist_ok=True)
    focal.to_csv(out / "focal_donor_scores.csv", index=False)
    donorwise.to_csv(out / "paired_donor_scores.csv", index=False)
    comparison.to_csv(out / "paired_consensus_summary.csv", index=False)
    routes.to_csv(out / "stromal_to_t_scores.csv.gz", index=False)
    resource.to_csv(out / "liana_consensus_resource.csv", index=False)
    (out / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(comparison.loc[comparison.cohort.eq("ALL")].to_string(index=False))


def combine_batches(paths, output):
    summaries = [scoring.json_read(path / "run_summary.json") for path in paths]
    bypass = {"donors", "cohorts"}
    key = {name: value for name, value in summaries[0].items() if name not in bypass}
    if any({name: val for name, val in summary.items() if name not in bypass} != key for summary in summaries):
        raise ValueError("LIANA+ batches disagree on method, versions, donor input or settings.")
    resource_hashes = {scoring.sha256(path / "liana_consensus_resource.csv") for path in paths}
    if len(resource_hashes) != 1:
        raise ValueError("LIANA+ interaction resources differ across batches.")
    focal = pd.concat([pd.read_csv(path / "focal_donor_scores.csv") for path in paths], ignore_index=True)
    if focal.duplicated(["cohort", "donor_id", "threshold", "pair"]).any():
        raise ValueError("LIANA+ batches overlap.")
    scores = ROOT / "results/20_donor_scoring/donor_candidate_scores.csv.gz"
    base = focus_inputs.read_focus_donors(scores)[next(iter(FOCAL))]
    expected = set(base.index[base.role.eq("external")])
    for _, group in focal.groupby(["pair", "threshold"]):
        if set(zip(group.cohort, group.donor_id, strict=True)) != expected:
            raise ValueError("Combined LIANA+ batches do not cover the full matched donor panel.")
    routes = pd.concat([pd.read_csv(path / "stromal_to_t_scores.csv.gz") for path in paths], ignore_index=True)
    resource = pd.read_csv(paths[0] / "liana_consensus_resource.csv")
    summary = {**key, "donors": len(expected), "cohorts": [x for batch in summaries for x in batch["cohorts"]]}
    write_results(output, focal, routes, resource, summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-project", type=Path, default=ROOT.parent)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/50_liana_consensus")
    parser.add_argument("--permutations", type=int, default=100)
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.10, 0.05])
    parser.add_argument("--cohorts", nargs="+", help="Optional cohort subset for independent batches.")
    parser.add_argument("--combine-batches", type=Path, nargs="+")
    args = parser.parse_args()
    if args.combine_batches:
        combine_batches(args.combine_batches, args.output_dir)
        return
    for notice in ("[0-9]+ features of mat are empty", "Trying to modify attribute .* of view",
                   "zero-centering a sparse array/matrix densifies it", "Setting element .* of view"):
        warnings.filterwarnings("ignore", message=notice)
    settings = scoring.json_read(ROOT / "configs/donor_scoring_v2.json")
    project = args.baseline_project.resolve()
    scores = ROOT / "results/20_donor_scoring/donor_candidate_scores.csv.gz"
    archived = focus_inputs.read_focus_donors(scores)
    index = archived[next(iter(FOCAL))]
    external = index[index.role.eq("external")]
    if args.cohorts:
        external = external[external.index.get_level_values("cohort").isin(args.cohorts)]
        if set(args.cohorts) != set(external.index.get_level_values("cohort")):
            raise ValueError("Requested cohort missing from the jointly evaluable donor panel.")
    resource = li.rs.select_resource("consensus").sort_values(["ligand", "receptor"]).reset_index(drop=True)
    available = set(zip(resource.ligand, resource.receptor, strict=True))
    if not set(FOCAL.values()).issubset(available):
        raise ValueError("An expected focal interaction is missing from the LIANA+ consensus resource.")
    metadata = score_columns()
    directions = {**CONSENSUS, **{score: info["ascending"] for score, info in metadata.items()}}
    provenance = []
    donor_results, route_results = [], []
    for cohort, archived_cohort in external.groupby(level="cohort", sort=True):
        start = time.perf_counter()
        folder = settings["cohort_folder_aliases"].get(cohort, cohort)
        prepared = project / settings["prepared_cohorts"] / folder
        count_path = prepared / "counts.h5ad"
        label_path = project / settings["archived_label_maps"] / folder / "label_mapping.csv"
        counts_hash = scoring.sha256(count_path)
        if counts_hash != scoring.json_read(prepared / "cohort.json")["output_sha256"]:
            raise ValueError(f"Prepared count archive changed for {cohort}")
        labels = pd.read_csv(label_path)
        if not labels.cell_type_major.is_unique:
            raise ValueError(f"Duplicate labels in {label_path}")
        label_map = labels.set_index("cell_type_major").compartment
        data = ad.read_h5ad(count_path, backed="r")
        try:
            if not data.obs_names.is_unique or not data.var_names.is_unique:
                raise ValueError(f"Duplicate cell or gene in {cohort}")
            cell_types = data.obs.cell_type_major.astype(str).map(label_map).to_numpy()
            if pd.isna(cell_types).any():
                raise ValueError(f"Unmapped cell annotations in {cohort}")
            cell_donors = data.obs.donor_id.to_numpy()
            for (_, donor), original in archived_cohort.iterrows():
                rows = np.flatnonzero(cell_donors == donor)
                ct = cell_types[rows]
                if (int(np.count_nonzero(ct == "Stromal")), int(np.count_nonzero(ct == "T"))) != (
                    original.cells_a, original.cells_b
                ):
                    raise ValueError(f"Stromal or T-cell count changed for {cohort}/{donor}")
                sizes = Counter(ct)
                keep = np.array([sizes[name] >= MIN_CELLS and name not in {"Other", "T_NK_unspecified"}
                                 for name in ct], dtype=bool)
                dataset = donor_input(data, rows[keep], ct[keep])
                with threadpool_limits(limits=1):
                    for threshold in args.thresholds:
                        result = li.mt.rank_aggregate(
                            dataset, groupby="cell_type", resource=resource, expr_prop=threshold,
                            min_cells=MIN_CELLS, aggregate_method="rra", n_perms=args.permutations,
                            seed=SEED, n_jobs=2, use_raw=False, inplace=False, verbose=False,
                        )
                        stromal = summarize_stromal(result, directions)
                        donor_results.extend(focal_rows(stromal, archived, directions, cohort, donor, threshold))
                        route_results.append(stromal.assign(
                            cohort=cohort, donor_id=str(donor), threshold=threshold, context_groups=len(set(ct[keep])),
                        ))
                print(f"{cohort} {donor}: {int(keep.sum())} cells across {len(set(ct[keep]))} groups", flush=True)
        finally:
            data.file.close()
        provenance.append({
            "cohort": cohort, "donors": len(archived_cohort), "counts_sha256": counts_hash,
            "label_map_sha256": scoring.sha256(label_path), "seconds": round(time.perf_counter() - start, 2),
        })
    summary = {
        "donors": len(external), "cohorts": provenance, "thresholds": args.thresholds,
        "min_cells_per_group": MIN_CELLS, "normalization_target_sum": TARGET_SUM,
        "per_donor_cell_label_permutations": args.permutations, "seed": SEED, "resource": "consensus",
        "resource_pairs": len(resource), "scores_sha256": scoring.sha256(scores),
        "rank_denom": "On each donor, expression-eligible stromal-to-T routes; mean rank for ties; blank for constant scores.",
        "method_scores": metadata, "python": platform.python_version(),
        "versions": {name: version(name) for name in ("liana", "scanpy", "anndata", "numba", "pandas", "numpy", "scipy")},
    }
    write_results(args.output_dir, pd.DataFrame(donor_results), pd.concat(route_results, ignore_index=True),
                  resource, summary)


if __name__ == "__main__":
    main()
