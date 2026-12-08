"""
Author: Alexander Rahman
Purpose: Fit beta-binomial recurrence models and rank eligible pairs on matched donors, including cohort-omission checks.
"""

from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import file_digest
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import binomtest, chi2


ROOT = Path(__file__).resolve().parents[1]
CXCL12 = "CPI-SS0A28DCA72::Stromal->T_NK"
APP = "CPI-SS080C81D37::Stromal->T_NK"
FOCUS = (CXCL12, APP)
EPS = 1e-9
LR_DROP = float(chi2.ppf(0.95, 1) / 2)
RULES = ("marginal_5", "marginal_10", "marginal_20", "joint_10")


def count_likelihood(y, n):
    """Beta-binomial log-likelihood up to data constants, and its gradient.

    This rising-product form handles rho=0 as the binomial limit. Removing
    the first term of each product makes the upper-rho limit stable.
    """
    failures = n - y
    j = np.arange(1, n.max(), dtype=float)
    cy, cf, cn = [(v[:, None] > j).sum(axis=0) for v in (y, failures, n)]
    ky, kf = np.count_nonzero(y), np.count_nonzero(failures)
    mixed = ky + kf - len(n)

    def objective(params):
        p, rho = params
        q, a = 1.0 - p, 1.0 - rho
        py, pf, pn = p * a + j * rho, q * a + j * rho, a + j * rho
        ll = (ky * np.log(p) + kf * np.log1p(-p) + mixed * np.log1p(-rho)
              + cy @ np.log(py) + cf @ np.log(pf) - cn @ np.log(pn))
        dp = ky / p - kf / q + a * (cy @ (1 / py) - cf @ (1 / pf))
        dr = (-mixed / a + cy @ ((j - p) / py) + cf @ ((j - q) / pf)
              - cn @ ((j - 1) / pn))
        return -ll, -np.array([dp, dr])

    return objective, mixed


@lru_cache(maxsize=16_384)
def fit_beta_binomial(counts, min_cohorts, intervals):
    """Estimate the mean recurrence over comparable external cohorts."""
    if len(counts) < min_cohorts:
        return dict(fit_status="insufficient_cohorts")
    y, n = np.array(counts, dtype=int).T
    if y.sum() == 0 or y.sum() == n.sum():
        p = float(y.sum() == n.sum())
        # At fixed p, all-zero/all-success likelihood is maximized as rho -> 1.
        # This yields an approximate LR set even though rho is unidentified.
        bound = float(np.exp(-LR_DROP / len(n)))
        return dict(
            pooled_recurrence=p, rho=np.nan, between_cohort_sd=np.nan,
            ci_low=(bound if p else 0.0) if intervals else np.nan,
            ci_high=(1.0 if p else 1.0 - bound) if intervals else np.nan,
            fit_status="all_success" if p else "all_zero",
        )

    objective, mixed = count_likelihood(y, n)
    raw = float(y.sum() / n.sum())
    if mixed == 0:
        # Cohorts are internally unanimous but disagree. Rho=1 is the limit.
        p, rho = float(np.mean(y > 0)), 1.0
        best = objective((p, 1.0 - EPS))[0]
        status = "upper_dispersion_boundary"
    else:
        estimates = [
            minimize(objective, (start_p, start_rho), jac=True, method="L-BFGS-B",
                     bounds=((EPS, 1 - EPS), (0, 1 - EPS)),
                     options={"ftol": 1e-13, "gtol": 1e-8})
            for start_p, start_rho in ((raw, 0.0), (float(np.mean(y / n)), 0.35))
        ]
        valid = [fit for fit in estimates if fit.success and np.isfinite(fit.fun)]
        if not valid:
            retry = minimize(
                lambda params: objective(params)[0], (raw, 0.2), method="Powell",
                bounds=((EPS, 1 - EPS), (0, 1 - EPS)),
                options={"ftol": 1e-12, "xtol": 1e-10},
            )
            if retry.success and np.isfinite(retry.fun):
                valid.append(retry)
        if not valid:
            return dict(fit_status="dispersed_fit_unavailable")
        best_fit = min(valid, key=lambda fit: fit.fun)
        p, rho = (float(value) for value in best_fit.x)
        best = float(best_fit.fun)
        binomial = float(objective((raw, 0.0))[0])
        if binomial <= best + 1e-10:
            p, rho, best = raw, 0.0, binomial
        status = "binomial_boundary" if rho < 1e-7 else "estimated_dispersion"

    low = high = np.nan
    if intervals:
        def lr_distance(mean):
            def at_rho(value):
                return objective((mean, value))[0]

            fit = minimize_scalar(at_rho, bounds=(0.0, 1.0 - EPS), method="bounded",
                                  options={"xatol": 1e-10})
            return min(at_rho(0.0), at_rho(1.0 - EPS), fit.fun) - best - LR_DROP

        if lr_distance(p) > 1e-6:
            status += "_profile_unavailable"
        else:
            low = float(brentq(lr_distance, EPS, p, xtol=1e-10)) if lr_distance(EPS) > 0 else 0.0
            high = float(brentq(lr_distance, p, 1.0 - EPS, xtol=1e-10)) if lr_distance(1.0 - EPS) > 0 else 1.0
    return dict(pooled_recurrence=p, rho=rho, between_cohort_sd=float(np.sqrt(rho * p * (1 - p))),
                ci_low=low, ci_high=high, fit_status=status)


def candidate_metadata(donors, manifest_path):
    metadata = donors[["candidate_id", "interacting_pair", "directionality", "group_a",
                       "group_b", "endpoint_basis"]].drop_duplicates()
    frozen = pd.read_csv(manifest_path, usecols=["candidate_id", "receptor_a", "receptor_b"])
    return metadata.merge(frozen, on="candidate_id", validate="one_to_one").set_index("candidate_id")


def count_table(donors):
    eligible = donors[donors.evaluable].copy()
    if eligible[["joint_detection_a", "joint_detection_b"]].isna().any().any():
        raise ValueError("Missing endpoint fractions in evaluable records.")
    for name in ("5", "10", "20"):
        eligible[f"marginal_{name}"] = eligible[f"support_at_{name}pct"]
    eligible["joint_10"] = eligible[["joint_detection_a", "joint_detection_b"]].min(axis=1).ge(0.10)
    if eligible[list(RULES)].isna().any().any():
        raise ValueError("Missing support outcome in evaluable records.")
    agg = {rule: (rule, "sum") for rule in RULES}
    return eligible, eligible.groupby(["candidate_id", "cohort"]).agg(
        n=("donor_id", "size"), **agg
    ).reset_index()


def model_row(candidate, frame, rule, min_cohorts, tiers, intervals, omitted=None):
    retained = frame if omitted is None else frame[frame.cohort.ne(omitted)]
    pairs = tuple(sorted((int(row[rule]), int(row.n)) for _, row in retained.iterrows()))
    n, k = sum(pair[1] for pair in pairs), len(pairs)
    coverage = "not_evaluable" if k == 0 else "exploratory"
    for tier in ("primary", "limited"):
        threshold = tiers[tier]
        if k >= threshold["min_external_cohorts"] and n >= threshold["min_external_donors"]:
            coverage = tier
            break
    return {
        "candidate_id": candidate, "rule": rule, "omitted_cohort": omitted or "",
        "omitted_cohort_contributed": omitted is not None and len(retained) < len(frame),
        "cohorts": k, "donors": n, "supporting_donors": sum(pair[0] for pair in pairs),
        "coverage_tier": coverage,
        **fit_beta_binomial(pairs, min_cohorts, intervals),
    }


def add_ranks(frame, matched_ids):
    """Rank a frozen, like-for-like stromal ligand/T-cell receptor panel."""
    frame["panel_rank"] = np.nan
    frame["panel_rank_ties"] = np.nan
    matched = frame[frame.candidate_id.isin(matched_ids) & frame.pooled_recurrence.notna()].copy()
    matched["point_for_ranking"] = matched.pooled_recurrence.round(8)
    groups = ["omitted_cohort", "rule"]
    frame.loc[matched.index, "panel_rank"] = matched.groupby(groups).point_for_ranking.rank(
        method="min", ascending=False
    )
    frame.loc[matched.index, "panel_rank_ties"] = matched.groupby(
        [*groups, "point_for_ranking"]
    ).candidate_id.transform("size")
    return frame


def paired_rows(eligible):
    keys = ["cohort", "donor_id"]
    a, b = [eligible.loc[eligible.candidate_id.eq(candidate), keys + list(RULES)] for candidate in FOCUS]
    shared = a.merge(b, on=keys, suffixes=("_cx", "_app"), validate="one_to_one")
    rows = []
    for cohort, part in [*shared.groupby("cohort"), ("ALL", shared)]:
        for rule in RULES:
            cx, app = part[f"{rule}_cx"].astype(bool), part[f"{rule}_app"].astype(bool)
            cx_count, app_count = int(cx.sum()), int(app.sum())
            cx_ci = binomtest(cx_count, len(part)).proportion_ci(method="wilson")
            app_ci = binomtest(app_count, len(part)).proportion_ci(method="wilson")
            rows.append({
                "cohort": cohort, "rule": rule, "paired_donors": len(part),
                "cx_hits": cx_count, "app_hits": app_count,
                "both": int((cx & app).sum()), "cx_only": int((cx & ~app).sum()),
                "app_only": int((app & ~cx).sum()), "neither": int((~cx & ~app).sum()),
                "app_minus_cx": float((app_count - cx_count) / len(part)),
                # Marginal Wilson intervals are within-cohort only; pooled uncertainty uses the model.
                "cx_wilson_low": cx_ci.low if cohort != "ALL" else np.nan,
                "cx_wilson_high": cx_ci.high if cohort != "ALL" else np.nan,
                "app_wilson_low": app_ci.low if cohort != "ALL" else np.nan,
                "app_wilson_high": app_ci.high if cohort != "ALL" else np.nan,
            })
    return pd.DataFrame(rows), shared


def hash_file(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, default=ROOT / "results/20_donor_scoring/donor_candidate_scores.csv.gz")
    parser.add_argument("--manifest", type=Path, default=ROOT / "results/10_candidate_manifest/frozen_candidate_manifest.csv")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/30_meta_and_loco")
    args = parser.parse_args()
    design = json.loads((ROOT / "configs/study_design_v2.json").read_text(encoding="utf-8"))
    cohorts = design["external_cohorts"]
    min_cohorts, tiers = design["formal_inference_min_external_cohorts"], design["evidence_tiers"]
    donors = pd.read_csv(args.scores)
    if donors.duplicated(["candidate_id", "cohort", "donor_id"]).any():
        raise ValueError("Duplicate candidate/cohort/donor records in scores.")
    donors = donors[donors.role.eq("external")]
    if set(donors.cohort) != set(cohorts):
        raise ValueError("External cohort list differs from the design.")
    metadata = candidate_metadata(donors, args.manifest)
    if set(metadata.index) != set(donors.candidate_id):
        raise ValueError("Candidate IDs missing from the frozen manifest.")
    protein = metadata[metadata.endpoint_basis.eq("protein_endpoints")]
    eligible, counts = count_table(donors[donors.candidate_id.isin(protein.index)])
    paired, shared = paired_rows(eligible)

    same_direction = (
        protein.directionality.eq("Ligand-Receptor")
        & ((protein.group_a.eq("Stromal") & ~protein.receptor_a & protein.group_b.eq("T") & protein.receptor_b)
           | (protein.group_b.eq("Stromal") & ~protein.receptor_b & protein.group_a.eq("T") & protein.receptor_a))
    )
    paired_keys = set(zip(shared.cohort, shared.donor_id, strict=True))
    matched_ids = [
        candidate for candidate, rows in eligible[eligible.candidate_id.isin(protein[same_direction].index)]
        .groupby("candidate_id") if set(zip(rows.cohort, rows.donor_id, strict=True)) == paired_keys
    ]
    if not set(FOCUS).issubset(matched_ids):
        raise ValueError("The focal pair does not share the same evaluable donor set and direction.")

    by_candidate = dict(iter(counts.groupby("candidate_id")))
    empty = counts.iloc[:0]
    full_rows, loo_rows = [], []
    for candidate in protein.index:
        frame = by_candidate.get(candidate, empty)
        for rule in RULES:
            full_rows.append(model_row(candidate, frame, rule, min_cohorts, tiers, intervals=True))
            if rule != "marginal_10" and candidate not in matched_ids:
                continue
            for omitted in cohorts:
                loo_rows.append(model_row(candidate, frame, rule, min_cohorts, tiers,
                                          intervals=candidate in FOCUS, omitted=omitted))
    full = add_ranks(pd.DataFrame(full_rows), matched_ids).join(metadata, on="candidate_id")
    loco = add_ranks(pd.DataFrame(loo_rows), matched_ids).join(metadata, on="candidate_id")
    summary = {
        "model": "Random-effects beta-binomial maximum likelihood",
        "estimand": "Mean donor RNA co-detection probability over comparable external cohorts",
        "primary_rule": "marginal_10",
        "ci_method": "Approximate 95% likelihood-ratio profile intervals, including applicable parameter limits",
        "dispersion": "Between-cohort SD = sqrt(rho * mean * (1 - mean)); rho unidentified with all hits or all misses.",
        "model_min_cohorts_with_data": min_cohorts,
        "matched_panel": "Protein ligand-to-receptor, stroma to T cell, identical evaluable external donors",
        "matched_panel_candidates": len(matched_ids),
        "matched_panel_candidate_ids": sorted(matched_ids),
        "matched_panel_donors": len(paired_keys),
        "protein_candidates": len(protein),
        "enzyme_proxy_candidates": int(metadata.endpoint_basis.eq("nonprotein_enzyme_proxy").sum()),
        "full_fit_status_at_10_pct": dict(Counter(full.loc[full.rule.eq("marginal_10"), "fit_status"])),
        "donor_scores_sha256": hash_file(args.scores),
        "candidate_manifest_sha256": hash_file(args.manifest),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output_dir) as tmp:
        path = Path(tmp)
        full.to_csv(path / "candidate_meta_analysis.csv", index=False)
        loco.to_csv(path / "leave_one_cohort_out.csv", index=False)
        paired.to_csv(path / "paired_cxcl12_app_by_cohort.csv", index=False)
        (path / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        for file in path.iterdir():
            file.replace(args.output_dir / file.name)
    print(f"{len(protein)} protein candidates; {len(matched_ids)} in the matched rank panel")
    print(full.loc[full.candidate_id.isin(FOCUS), [
        "interacting_pair", "rule", "supporting_donors", "donors",
        "pooled_recurrence", "ci_low", "ci_high", "rho", "panel_rank", "fit_status",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
