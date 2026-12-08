"""
Author: Alexander Rahman
Purpose: Fit composition-adjusted response and survival models for the two bulk expression scores.
"""

import argparse
import hashlib
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.decomposition import PCA
from statsmodels.api import GLM, add_constant
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.genmod.families import Binomial
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]


PAIRS = {
    "CXCL12-CXCR4": ("CXCL12", "CXCR4"),
    "APP-CD74": ("APP", "CD74"),
}
FOCAL = sorted({gene for pair in PAIRS.values() for gene in pair})
# T, B and fibroblast genes are the covered MCP-counter markers on GSE161537.
# The myeloid panel adds established macrophage/monocyte markers that the assay covers.
PANELS = {
    "T_cells": ("CD28", "CD3D", "CD5", "CTLA4", "FLT3LG", "ICOS", "TNFRSF25"),
    "B_lineage": ("CD19", "CD22", "CD79A", "MS4A1", "PAX5"),
    "myeloid": ("C1QA", "CD14", "CD163", "CD68", "CSF1R", "FCGR1A", "ITGAM", "SPI1"),
    "fibroblasts": ("COL1A1", "COL3A1", "GREM1", "TAGLN"),
}
EPITHELIAL = ("EPCAM", "KRT8", "KRT18", "KRT19")
RESPONSE = {"CR": 1, "PR": 1, "CR/PR": 1, "PR/CR": 1,
            "SD": 0, "PD": 0, "SD/PD": 0, "PD/SD": 0,
            "RESPONDER": 1, "NONRESPONDER": 0}


def zscore(values):
    scale = values.std(ddof=0)
    return (values - values.mean()) / scale.replace(0, np.nan) if isinstance(scale, pd.Series) else (
        (values - values.mean()) / scale if scale > 0 else values * np.nan
    )


def read_cohort(folder):
    suffix = "_luad" if (folder / "clinical_luad.csv").exists() else ""
    path = folder / f"expression{suffix}.csv.gz"
    clinical_path = folder / f"clinical{suffix}.csv"
    expr = pd.read_csv(path, index_col="sample_id")
    clinical = pd.read_csv(clinical_path, index_col="sample_id")
    if not expr.index.is_unique or not clinical.index.is_unique:
        raise ValueError(f"Duplicate sample IDs in {folder.name}")
    if expr.index.hasnans or clinical.index.hasnans:
        raise ValueError(f"Missing sample IDs in {folder.name}")
    if set(expr.index) != set(clinical.index):
        raise ValueError(f"Expression and endpoint sample IDs differ in {folder.name}")
    allowed_histologies = {"ad", "adeno", "luad", "adenocarcinoma", "lung adenocarcinoma"}
    histology = clinical["histology"].astype("string").str.lower().str.strip()
    if not histology.isin(allowed_histologies).all():
        raise ValueError(f"Unexpected histology labels in {folder.name}")
    if not set(FOCAL) <= set(expr.columns):
        raise ValueError(f"Missing focal genes in {folder.name}: {sorted(set(FOCAL) - set(expr.columns))}")
    expr = expr.astype(float).replace([np.inf, -np.inf], np.nan)
    gene_z = zscore(expr[FOCAL])
    scores = {}
    for pair, genes in PAIRS.items():
        components = gene_z[list(genes)]
        scores[pair] = zscore(components.mean(axis=1, skipna=False))
        scores[pair + "_minimum"] = zscore(components.min(axis=1, skipna=False))
    coverage = []
    for label, genes in {**PANELS, "epithelial": EPITHELIAL}.items():
        measured = sorted(set(genes) & set(expr.columns))
        coverage.append({
            "cohort": folder.name, "population": label,
            "markers_measured": len(measured), "markers_defined": len(genes),
            "genes": ";".join(measured),
        })
        if len(measured) >= 3:
            scores[label] = zscore(expr[measured].mean(axis=1, skipna=False))
    if not set(PANELS) <= set(scores):
        raise ValueError(f"Missing composition marker panel in {folder.name}")
    score_table = pd.DataFrame(scores)
    hashes = {
        "expression_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "clinical_sha256": hashlib.sha256(clinical_path.read_bytes()).hexdigest(),
    }
    return clinical.join(score_table), coverage, hashes


def endpoints(frame):
    if "response" in frame:
        response = frame["response"].astype("string").str.upper().str.strip().map(RESPONSE)
        yield "objective_response", pd.DataFrame({"status": response})
    for name in ("pfs", "os"):
        names = [f"{name}_time", f"{name}_event"]
        if set(names) <= set(frame.columns):
            survival = frame[names].apply(pd.to_numeric, errors="coerce")
            survival.columns = ["time", "status"]
            valid = survival["time"].gt(0) & survival["status"].isin([0, 1])
            yield name, survival.where(valid)


def fit(data, endpoint, predictors):
    design = data[predictors]
    if endpoint == "objective_response":
        design = add_constant(design, has_constant="add")
        model = GLM(data["status"], design, family=Binomial())
    else:
        model = PHReg(data["time"], design, status=data["status"], ties="efron")
    if np.linalg.matrix_rank(design) < design.shape[1]:
        raise ValueError("Model design is rank deficient")
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter("always")
        result = model.fit(disp=0)
    problems = [str(n.message) for n in notices]
    if getattr(result, "converged", True) is False:
        problems.append("Model did not converge")
    params = pd.Series(np.asarray(result.params), index=design.columns)
    cov = pd.DataFrame(np.asarray(result.cov_params()), index=design.columns, columns=design.columns)
    if not np.isfinite(params).all() or not np.isfinite(cov.to_numpy()).all():
        raise ValueError("Non-finite coefficient or variance")
    return params, cov, " | ".join(problems)


def summarize(beta, variance):
    se = np.sqrt(variance)
    return {
        "log_effect": beta, "std_error": se, "effect": np.exp(beta),
        "ci_low": np.exp(beta - 1.96 * se), "ci_high": np.exp(beta + 1.96 * se),
        "p_value": 2 * norm.sf(abs(beta / se)) if se > 0 else np.nan,
    }


def model_endpoint(cohort, endpoint, outcome, frame, only_primary=False):
    pair_labels = list(PAIRS)
    comp = list(PANELS)
    primary_columns = pair_labels + comp
    base = frame.join(outcome).dropna(subset=list(outcome.columns) + primary_columns).copy()
    n = len(base)
    events = int(base["status"].sum())
    enough = min(events, n - events) >= 5 if endpoint == "objective_response" else events >= 8
    info = {
        "cohort": cohort, "endpoint": endpoint, "n": n, "events": events,
        "non_events": n - events, "model_gate": enough,
        "pair_correlation": base[pair_labels].corr().iloc[0, 1] if n >= 2 else np.nan,
    }
    if not enough:
        return [], info
    pc = PCA(n_components=2).fit(base[comp])
    base[["composition_pc1", "composition_pc2"]] = pc.transform(base[comp])
    info["composition_pc_variance"] = float(pc.explained_variance_ratio_.sum())
    models = []
    for pair in pair_labels:
        models.extend([
            ("unadjusted", [pair], pair),
            ("composition_adjusted", [pair] + comp, pair),
            ("two_composition_pcs", [pair, "composition_pc1", "composition_pc2"], pair),
            ("minimum_gene_score", [pair + "_minimum"] + comp, pair),
        ])
        if "epithelial" in base:
            models.append(("plus_epithelial", [pair] + comp + ["epithelial"], pair))
    models.append(("joint_contrast", pair_labels + comp, "CXCL12-CXCR4 vs APP-CD74"))
    rows = []
    for variant, predictors, pair in models:
        if only_primary and variant != "composition_adjusted":
            continue
        data = base.dropna(subset=predictors)
        row = {**info, "model": variant, "pair": pair, "n": len(data),
               "events": int(data["status"].sum()), "non_events": len(data) - int(data["status"].sum()),
               "effect_type": "OR" if endpoint == "objective_response" else "HR",
               "predictors": ";".join(predictors)}
        try:
            params, cov, note = fit(data, endpoint, predictors)
            if variant == "joint_contrast":
                a, b = pair_labels
                beta = params[a] - params[b]
                variance = cov.loc[a, a] + cov.loc[b, b] - 2 * cov.loc[a, b]
            else:
                beta = params[predictors[0]]
                variance = cov.iloc[0, 0] if endpoint != "objective_response" else cov.loc[predictors[0], predictors[0]]
            row.update(summarize(beta, variance))
            row["fit_note"] = note
        except (ValueError, np.linalg.LinAlgError, FloatingPointError) as error:
            row["fit_note"] = str(error)
        rows.append(row)
    return rows, info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True, action="append", help="Prepared, verified LUAD cohort directory name")
    parser.add_argument("--data", type=Path, default=ROOT / "data/clinical")
    parser.add_argument("--output", type=Path, default=ROOT / "results/70_clinical_relevance")
    options = parser.parse_args()
    options.output.mkdir(parents=True, exist_ok=True)
    results, denominators, panels, manifests = [], [], [], []
    for cohort in options.cohort:
        joined, coverage, hashes = read_cohort(options.data / cohort)
        panels.extend(coverage)
        manifests.append({"cohort": cohort, "patients": len(joined), **hashes})
        for endpoint, outcome in endpoints(joined):
            rows, counts = model_endpoint(cohort, endpoint, outcome, joined)
            results.extend(rows)
            denominators.append(counts)
            for column, level, label in (
                ("rna_qc", "Keep", "rna_qc_keep"),
                ("agent_category", "PD(L)1", "pd1_pdl1_monotherapy"),
            ):
                if column in joined:
                    subset = joined.loc[joined[column].eq(level)]
                    subset_rows, _ = model_endpoint(cohort, endpoint, outcome, subset, only_primary=True)
                    for row in subset_rows:
                        row["model"] = label
                    results.extend(subset_rows)
        print(f"{cohort}: {len(joined)} paired expression and clinical records", flush=True)
    effects = pd.DataFrame(results)
    if not effects.empty and "p_value" in effects:
        for model, family in (("composition_adjusted", "primary"), ("joint_contrast", "joint")):
            eligible = effects["model"].eq(model) & effects["p_value"].notna()
            if eligible.any():
                adjusted = multipletests(effects.loc[eligible, "p_value"], method="fdr_bh")[1]
                effects.loc[eligible, f"q_value_{family}_family"] = adjusted
    effects.to_csv(options.output / "effects.csv", index=False)
    pd.DataFrame(denominators).to_csv(options.output / "denominators.csv", index=False)
    pd.DataFrame(panels).to_csv(options.output / "composition_marker_coverage.csv", index=False)
    pd.DataFrame(manifests).to_csv(options.output / "analysis_inputs.csv", index=False)


if __name__ == "__main__":
    main()
