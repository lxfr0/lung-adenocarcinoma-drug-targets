"""
Author: Alexander Rahman
Purpose: Check finite permutation resolution and paired stromal CXCL12 and T-cell CXCR4 RNA detection in Kim tumors.
Inputs: Stage 37 pooled P values, sampled cell labels, normalized counts and settings.
Outputs: A multiple-testing sensitivity summary and paired donor detection tables under results/biology/cellphonedb_dgidb_v1.
"""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
CPDB = ROOT / "results/biology/cellphonedb_v5_discovery_v1"
OUT = ROOT / "results/biology/cellphonedb_dgidb_v1"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    settings = json.loads((CPDB / "settings.json").read_text())
    pvalues = pd.read_csv(CPDB / "statistical_analysis_pvalues_kim_luad.txt", sep="\t")
    pairs = [c for c in pvalues if "|" in c and any(g.startswith("T_NK_") for g in c.split("|"))]
    reported_p = pvalues[pairs].to_numpy().ravel()
    if not (np.isfinite(reported_p) & (reported_p >= 0) & (reported_p <= 1)).all():
        raise ValueError("Unexpected CellPhoneDB probability output.")
    # Diagnostic for resolution only. CellPhoneDB counts strict exceedances of observed means.
    # Flooring its reported values does not repair tie handling or cell-level exchangeability.
    floor = 1 / (settings["iterations"] + 1)
    ordered = np.sort(np.maximum(reported_p, floor))
    ranks = np.arange(1, len(ordered) + 1)
    bh_hits = ranks[ordered <= 0.05 * ranks / len(ordered)]
    data = ad.read_h5ad(CPDB / "normalized_counts.h5ad")
    sample = pd.read_csv(CPDB / "sampled_cells.csv", index_col="Cell")
    if not data.obs_names.equals(sample.index):
        raise ValueError("Sampled-cell metadata do not align to expression input.")
    for gene in ("CXCL12", "CXCR4"):
        expression = data[:, gene].X
        values = np.asarray(
            expression.toarray() if hasattr(expression, "toarray") else expression
        ).ravel()
        sample[gene] = values > 0
    abundance = sample.groupby(["donor_id", "cell_type"], sort=True).agg(
        n_cells=("CXCL12", "size"),
        cxcl12_fraction=("CXCL12", "mean"),
        cxcr4_fraction=("CXCR4", "mean"),
    )
    stromal = abundance.xs("Stromal", level="cell_type")["cxcl12_fraction"].rename(
        "stromal_cxcl12_fraction"
    )
    states = abundance.reset_index().loc[lambda df: df.cell_type.str.startswith("T_NK_")]
    donor_pairs = states[["donor_id", "cell_type", "n_cells", "cxcr4_fraction"]].merge(
        stromal, left_on="donor_id", right_index=True, how="inner", validate="many_to_one"
    )
    cutoff = settings["threshold"]
    donor_pairs["both_detection_fractions_at_least_threshold"] = (
        donor_pairs[["cxcr4_fraction", "stromal_cxcl12_fraction"]].ge(cutoff).all(axis=1)
    )
    # Denominators include only donors contributing both a stromal sample and the named T-cell state.
    coverage = donor_pairs.groupby("cell_type").agg(
        donors_with_both_groups=("donor_id", "size"),
        donors_detecting_both=("both_detection_fractions_at_least_threshold", "sum"),
    )
    donor_pairs.to_csv(OUT / "cxcl12_cxcr4_paired_donor_detection.csv", index=False)
    coverage.to_csv(OUT / "cxcl12_cxcr4_donor_summary.csv")
    summary = {
        "t_cell_test_family": len(ordered),
        "reported_zero_p_values": int((reported_p == 0).sum()),
        "finite_shuffle_floor": floor,
        "bh_05_hits_after_finite_shuffle_floor": int(max(bh_hits, default=0)),
        "interpretation": "Numerical sensitivity to permutation resolution only. The pooled null does not model donor dependence.",
        "donor_detection_threshold": cutoff,
        "donor_interpretation": "Co-detection in the same donor across two sampled groups. No donor-level interaction test.",
    }
    (OUT / "cellphonedb_sensitivity.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(coverage)


if __name__ == "__main__":
    main()
