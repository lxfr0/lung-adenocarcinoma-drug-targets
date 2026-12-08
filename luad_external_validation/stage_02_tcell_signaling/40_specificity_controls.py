"""
Author: Alexander Rahman
Purpose: Evaluate expression-matched reference pairs and within-cohort donor shuffles for the focal axes.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
import importlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parents[1]
scoring = importlib.import_module("20_score_donor_candidates")
FOCAL = {"CXCL12_CXCR4": ("CXCL12", "CXCR4"), "APP_CD74": ("APP", "CD74")}
IDS = {"CXCL12_CXCR4": "CPI-SS0A28DCA72::Stromal->T_NK",
       "APP_CD74": "CPI-SS080C81D37::Stromal->T_NK"}
THRESHOLD = 0.10
CALIPERS = np.array([0.12, 1.5, 0.20])
N_CONTROLS = 50
N_PERMUTATIONS = 19999
SEED = 4122026


def database_roles(path):
    """Get simple protein roles and exclude annotated cross-products of complex subunits."""
    with ZipFile(path) as db:
        def table(name):
            with io.TextIOWrapper(db.open(name + ".csv"), encoding="utf-8-sig") as source:
                return list(csv.DictReader(source))

        proteins = {row["id_protein"]: row["protein_multidata_id"]
                    for row in table("protein_table")}
        symbols = defaultdict(set)
        for row in table("gene_table"):
            if row["hgnc_symbol"]:
                symbols[proteins[row["protein_id"]]].add(row["hgnc_symbol"].upper())
        simple = dict(symbols)
        for row in table("complex_composition_table"):
            symbols[row["complex_multidata_id"]].update(simple.get(row["protein_multidata_id"], ()))
        info = {row["id_multidata"]: row for row in table("multidata_table")}
        known = set()
        ligand, receptor = set(), set()
        for interaction in table("interaction_table"):
            a, b = interaction["multidata_1_id"], interaction["multidata_2_id"]
            for left in symbols[a]:
                for right in symbols[b]:
                    known.add((left, right))
                    known.add((right, left))
            if interaction["directionality"] != "Ligand-Receptor" or a not in simple or b not in simple:
                continue
            if info[a]["receptor"] == info[b]["receptor"]:
                continue
            if info[a]["receptor"] == "True":
                a, b = b, a
            ligand.update(simple[a])
            receptor.update(simple[b])
    return ligand, receptor, known


def read_focus_donors(path):
    fields = ["cohort", "role", "donor_id", "candidate_id", "evaluable", "minimum_detection_a",
              "minimum_detection_b", "support_at_10pct", "cells_a", "cells_b"]
    scores = pd.read_csv(path, usecols=fields)
    selected = {}
    for label, candidate in IDS.items():
        focus = scores[scores.candidate_id.eq(candidate) & scores.evaluable].copy()
        selected[label] = focus.set_index(["cohort", "donor_id"]).sort_index()
        if not selected[label].index.is_unique:
            raise ValueError(f"Duplicate donor/cohort record for {label}.")
    first, second = selected.values()
    if not first.index.equals(second.index) or not first[["cells_a", "cells_b"]].equals(second[["cells_a", "cells_b"]]):
        raise ValueError("The focal pairs must have identical evaluable donors and compartment sizes.")
    return selected


def endpoint_profiles(project, settings, focus, genes):
    """Compute donor-level detection and full-library CPM in each focal compartment."""
    cohort_folders = settings["cohort_folder_aliases"]
    outputs = {"Stromal": [], "T": []}
    provenance = []
    for cohort, subset in focus.groupby(level="cohort", sort=True):
        folder = cohort_folders.get(cohort, cohort)
        prepared = project / settings["prepared_cohorts"] / folder
        counts_path = prepared / "counts.h5ad"
        labels = project / settings["archived_label_maps"] / folder / "label_mapping.csv"
        meta = scoring.json_read(prepared / "cohort.json")
        counts_hash = scoring.sha256(counts_path)
        if counts_hash != meta["output_sha256"]:
            raise ValueError(f"The prepared count archive changed for {cohort}")
        obs, counts, totals, measured = scoring.read_expression(counts_path, labels, genes, meta)
        group_indices = obs.groupby(["donor_id", "compartment"], observed=True).indices
        for (cohort_key, donor), archived in subset.iterrows():
            for group, cells_key in (("Stromal", "cells_a"), ("T", "cells_b")):
                positions = group_indices[(donor, group)]
                if len(positions) != archived[cells_key] or totals[positions].sum() <= 0:
                    raise ValueError(f"Cohort compartment differs from the donor score: {cohort_key}/{donor}/{group}")
                matrix = counts[positions]
                outputs[group].append(pd.DataFrame({
                    "cohort": cohort_key, "donor_id": donor, "gene": measured,
                    "detection": matrix.getnnz(axis=0) / len(positions),
                    "cpm": np.asarray(matrix.sum(axis=0, dtype=np.float64)).ravel() * 1e6 / totals[positions].sum(),
                }))
        provenance.append({"cohort": cohort, "counts_sha256": counts_hash,
                           "label_map_sha256": scoring.sha256(labels), "genes_measured": len(measured)})
        print(f"{cohort}: profiled {len(subset)} matched donors", flush=True)
    indexed = {}
    for group, rows in outputs.items():
        frame = pd.concat(rows, ignore_index=True)
        indexed[group] = {
            col: frame.pivot(index=["cohort", "donor_id"], columns="gene", values=col).reindex(focus.index)
            for col in ("detection", "cpm")
        }
    return indexed, provenance


def feature_table(profiles, keys):
    detect = profiles["detection"].loc[keys]
    cpm = profiles["cpm"].loc[keys]
    return pd.DataFrame({
        "median_detection": detect.median(),
        "median_log_cpm": np.log2(1 + cpm).median(),
        "donor_prevalence": detect.ge(THRESHOLD).mean(),
    })


def matched_endpoints(features, genes, focal, excluded):
    differences = (features - features.loc[focal]).abs().loc[sorted(set(features.index) & genes - excluded)]
    scaled = differences.to_numpy() / CALIPERS
    matches = {}
    for gene, values in zip(differences.index, scaled, strict=True):
        if np.all(values <= 1):
            matches[gene] = float(np.linalg.norm(values))
    return matches


def matched_pairs(ligands, receptors, known):
    choices = [(a, b, da, db) for a, da in ligands.items() for b, db in receptors.items()
               if a != b and (a, b) not in known]
    # Keep at most five uses of any one endpoint to limit domination by one gene.
    selected = []
    uses_a, uses_b = defaultdict(int), defaultdict(int)
    for a, b, da, db in sorted(choices, key=lambda row: (np.hypot(row[2], row[3]), row[0], row[1])):
        if uses_a[a] < 5 and uses_b[b] < 5:
            selected.append((a, b, da, db))
            uses_a[a] += 1
            uses_b[b] += 1
        if len(selected) == N_CONTROLS:
            break
    return selected


def cohort_blocks(keys):
    labels = keys.get_level_values("cohort")
    return [(cohort, np.flatnonzero(labels == cohort)) for cohort in labels.unique()]


def standard_rank(values):
    ranks = rankdata(values)
    ranks -= ranks.mean()
    length = np.linalg.norm(ranks)
    return ranks / length if length else None


def alignment(left, right, blocks, permutations=None):
    total, weighted, informative = 0, 0.0, []
    shuffled = np.zeros(0 if permutations is None else len(permutations))
    for name, ids in blocks:
        a, b = standard_rank(left[ids]), standard_rank(right[ids])
        if a is None or b is None:
            continue
        weight = len(ids) - 1
        total += weight
        weighted += weight * float(a @ b)
        informative.append(name)
        if permutations is not None:
            shuffled += weight * (b[np.searchsorted(ids, permutations[:, ids])] @ a)
    if not total:
        return np.nan, np.full_like(shuffled, np.nan), informative
    return weighted / total, shuffled / total, informative


def permutation_p(observed, null):
    if not np.isfinite(observed) or len(null) < 1 or np.ptp(null) < 1e-12:
        return np.nan
    return (1 + np.count_nonzero(null >= observed - 1e-12)) / (len(null) + 1)


def positive_overlap_excess(left, right, blocks):
    a, b = left >= THRESHOLD, right >= THRESHOLD
    expected = sum(a[ids].sum() * b[ids].sum() / len(ids) for _, ids in blocks)
    return (float((a & b).sum()) - expected) / len(a)


def pair_metrics(left, right, blocks):
    return {
        "co_detection": float(np.mean((left >= THRESHOLD) & (right >= THRESHOLD))),
        "limiting_detection": float(np.minimum(left, right).mean()),
        "co_detection_excess": positive_overlap_excess(left, right, blocks),
        "rank_alignment": alignment(left, right, blocks)[0],
    }


def permutation_summary(label, values, blocks, permutations):
    a, b, a_cpm, b_cpm = values
    hit_a, hit_b = a >= THRESHOLD, b >= THRESHOLD
    hit_null = (hit_a & hit_b[permutations]).mean(axis=1)
    min_null_by_donor = np.minimum(a, b[permutations])
    binary = float((hit_a & hit_b).mean())
    rows = []
    for statistic, observed, null, informative in (
        ("co_detection", binary, hit_null, [name for name, ids in blocks
                                          if len(set(hit_a[ids])) > 1 and len(set(hit_b[ids])) > 1]),
        ("detection_rank", *alignment(a, b, blocks, permutations)),
        ("pseudobulk_cpm_rank", *alignment(a_cpm, b_cpm, blocks, permutations)),
        ("limiting_detection", float(np.minimum(a, b).mean()), min_null_by_donor.mean(axis=1),
         [name for name, ids in blocks if np.ptp(min_null_by_donor[:, ids].mean(axis=1)) > 1e-12]),
    ):
        variable = np.isfinite(null).all() and np.ptp(null) >= 1e-12
        rows.append({
            "pair": label, "statistic": statistic, "observed": observed,
            "permutation_mean": float(null.mean()) if np.isfinite(null).all() else np.nan,
            "null_low": float(np.quantile(null, 0.025)) if np.isfinite(null).all() else np.nan,
            "null_high": float(np.quantile(null, 0.975)) if np.isfinite(null).all() else np.nan,
            "one_sided_p": permutation_p(observed, null),
            "informative_cohorts": len(informative), "cohorts": ";".join(informative),
            "status": "testable" if variable else "constant_or_uninformative_null",
        })
    return rows


def control_summary(label, source, control_design, metrics, controls):
    rows = []
    for metric, observed in metrics.items():
        values = np.array([float(row[metric]) for row in controls])
        values = values[np.isfinite(values)]
        if values.size:
            median = float(np.median(values))
            top_fraction = float(np.mean(values >= observed - 1e-12)) if np.isfinite(observed) else np.nan
            status = "descriptive" if len(values) >= 12 else "limited_control_set"
        else:
            median, top_fraction, status = np.nan, np.nan, "no_matched_control_scores"
        rows.append({
            "pair": label, "match_source": source, "control_design": control_design,
            "metric": metric, "observed": observed,
            "control_count": len(values), "control_median": median,
            "observed_minus_control_median": observed - median,
            "control_10th_percentile": float(np.quantile(values, 0.10)) if values.size else np.nan,
            "control_90th_percentile": float(np.quantile(values, 0.90)) if values.size else np.nan,
            "fraction_controls_at_or_above": top_fraction, "status": status,
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-project", type=Path, default=ROOT.parent)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/40_specificity_controls")
    args = parser.parse_args()
    settings = scoring.json_read(ROOT / "configs/donor_scoring_v2.json")
    project = args.baseline_project.resolve()
    database_path = project / "data/external/cellphonedb_v5/cellphonedb.zip"
    scores = ROOT / "results/20_donor_scoring/donor_candidate_scores.csv.gz"
    focal = read_focus_donors(scores)
    base = focal[next(iter(FOCAL))]
    ligand_genes, receptor_genes, known = database_roles(database_path)
    profiles, provenance = endpoint_profiles(project, settings, base, sorted(ligand_genes | receptor_genes))
    ext = base.index[base.role.eq("external")]
    kim = base.index[base.role.eq("discovery_anchor")]
    blocks = cohort_blocks(ext)
    permutations = np.empty((N_PERMUTATIONS, len(ext)), dtype=int)
    rng = np.random.default_rng(SEED)
    for _, ids in blocks:
        permutations[:, ids] = ids[np.argsort(rng.random((N_PERMUTATIONS, len(ids))), axis=1)]

    a_columns = set(profiles["Stromal"]["detection"].dropna(axis=1).columns) & ligand_genes
    b_columns = set(profiles["T"]["detection"].dropna(axis=1).columns) & receptor_genes
    arrays = {group: {kind: frame.loc[ext] for kind, frame in values.items()}
              for group, values in profiles.items()}
    features = {
        match: {group: feature_table(frame, keys) for group, frame in profiles.items()}
        for match, keys in (("Kim_discovery", kim), ("external_marginals", ext))
    }
    all_permutations, all_controls, all_comparisons, matches_audit, by_cohort = [], [], [], [], []
    focal_genes = {gene for pair in FOCAL.values() for gene in pair}
    for label, (a, b) in FOCAL.items():
        left, right = arrays["Stromal"]["detection"][a].to_numpy(), arrays["T"]["detection"][b].to_numpy()
        source = focal[label].loc[ext]
        np.testing.assert_allclose(left, source.minimum_detection_a, atol=1e-12)
        np.testing.assert_allclose(right, source.minimum_detection_b, atol=1e-12)
        a_cpm = arrays["Stromal"]["cpm"][a].to_numpy()
        b_cpm = arrays["T"]["cpm"][b].to_numpy()
        obs = pair_metrics(left, right, blocks)
        obs["cpm_rank_alignment"] = alignment(a_cpm, b_cpm, blocks)[0]
        all_permutations.extend(permutation_summary(label, (left, right, a_cpm, b_cpm), blocks, permutations))
        for cohort, ids in blocks:
            c = pair_metrics(left[ids], right[ids], [(cohort, np.arange(len(ids)))])
            by_cohort.append({"pair": label, "cohort": cohort, "donors": len(ids),
                              "ligand_detection_median": np.median(left[ids]),
                              "receptor_detection_median": np.median(right[ids]), **c})
        for match, fs in features.items():
            a_matches = matched_endpoints(fs["Stromal"], a_columns, a, focal_genes)
            b_matches = matched_endpoints(fs["T"], b_columns, b, focal_genes)
            designs = {
                "both_replaced": matched_pairs(a_matches, b_matches, known),
                "receptor_held": [(gene, b, dist, 0.0) for gene, dist in
                                  sorted(a_matches.items(), key=lambda item: (item[1], item[0]))
                                  if gene != b and (gene, b) not in known][:N_CONTROLS],
                "ligand_held": [(a, gene, 0.0, dist) for gene, dist in
                                sorted(b_matches.items(), key=lambda item: (item[1], item[0]))
                                if gene != a and (a, gene) not in known][:N_CONTROLS],
            }
            for control_design, candidates in designs.items():
                controls = []
                for ca, cb, a_distance, b_distance in candidates:
                    m = pair_metrics(arrays["Stromal"]["detection"][ca].to_numpy(),
                                     arrays["T"]["detection"][cb].to_numpy(), blocks)
                    m["cpm_rank_alignment"] = alignment(
                        arrays["Stromal"]["cpm"][ca].to_numpy(), arrays["T"]["cpm"][cb].to_numpy(), blocks
                    )[0]
                    controls.append({
                        "pair": label, "match_source": match, "control_design": control_design,
                        "control_ligand": ca, "control_receptor": cb, "ligand_distance": a_distance,
                        "receptor_distance": b_distance,
                        **{f"ligand_{key}": val for key, val in fs["Stromal"].loc[ca].items()},
                        **{f"receptor_{key}": val for key, val in fs["T"].loc[cb].items()}, **m,
                    })
                all_controls.extend(controls)
                all_comparisons.extend(control_summary(label, match, control_design, obs, controls))
            matches_audit.append({
                "pair": label, "match_source": match, "ligands_within_calipers": len(a_matches),
                "receptors_within_calipers": len(b_matches),
                "selected_controls_by_design": {name: len(pairs) for name, pairs in designs.items()},
                "ligand_features": fs["Stromal"].loc[a].to_dict(),
                "receptor_features": fs["T"].loc[b].to_dict(),
            })
    perm = pd.DataFrame(all_permutations)
    perm["holm_p_for_detection_rank"] = np.nan
    idx = perm.index[perm.statistic.eq("detection_rank") & perm.one_sided_p.notna()]
    order = perm.loc[idx].one_sided_p.sort_values()
    perm.loc[order.index, "holm_p_for_detection_rank"] = np.minimum(
        1.0, np.maximum.accumulate(order.to_numpy() * np.arange(len(order), 0, -1))
    )
    manifest = {
        "external_donors": len(ext), "external_cohorts": len(blocks), "kim_donors": len(kim),
        "complete_coverage_ligands": len(a_columns), "complete_coverage_receptors": len(b_columns),
        "threshold": THRESHOLD, "match_features": ["median_detection", "median_log2_1plus_CPM", "donor_prevalence"],
        "match_calipers": CALIPERS.tolist(), "max_controls_per_panel": N_CONTROLS,
        "matches": matches_audit, "permutations": N_PERMUTATIONS, "seed": SEED,
        "database_sha256": scoring.sha256(database_path), "scores_sha256": scoring.sha256(scores),
        "cohort_inputs": provenance,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as temp:
        path = Path(temp)
        for name, frame in (
            ("matched_controls", pd.DataFrame(all_controls)), ("matched_control_comparison", pd.DataFrame(all_comparisons)),
            ("donor_permutations", perm), ("focal_by_cohort", pd.DataFrame(by_cohort)),
        ):
            frame.to_csv(path / f"{name}.csv", index=False)
        (path / "run_summary.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for file in path.iterdir():
            file.replace(args.output_dir / file.name)
    print(perm.to_string(index=False))
    comparisons = pd.DataFrame(all_comparisons)
    print(comparisons[comparisons.metric.isin(["rank_alignment", "cpm_rank_alignment"])].to_string(index=False))


if __name__ == "__main__":
    main()
