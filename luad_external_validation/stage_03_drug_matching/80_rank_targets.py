"""
Author: Alexander Rahman
Purpose: Rank the two focal communication hypotheses by LIANA+ specificity and summarize the supporting recurrence and clinical evidence.
"""

import argparse
import hashlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


ROUTES = {
    "CXCL12-CXCR4": ("CXCL12", "CXCR4", "CXCL12_CXCR4"),
    "APP-CD74": ("APP", "CD74", "APP_CD74"),
}


def require_row(frame, description):
    if len(frame) != 1:
        raise ValueError(f"Expected one row for {description}, found {len(frame)}")
    return frame.iloc[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, help="Use regenerated stage outputs under this results directory.")
    parser.add_argument("--source-data", type=Path, default=ROOT / "source_data")
    parser.add_argument("--output", type=Path, help="Directory for the generated target summary.")
    options = parser.parse_args()
    inputs = []

    def read(folder, export_folder, name):
        if options.results is not None:
            path = options.results / folder / name
        else:
            path = options.source_data / export_folder / name
        inputs.append({"source": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
        return pd.read_csv(path)

    meta = read("30_meta_and_loco", "donor_scoring", "candidate_meta_analysis.csv")
    loco = read("30_meta_and_loco", "donor_scoring", "leave_one_cohort_out.csv")
    controls = read("40_specificity_controls", "donor_controls", "matched_control_comparison.csv")
    permutations = read("40_specificity_controls", "donor_controls", "donor_permutations.csv")
    liana = read("50_liana_consensus", "communication_consensus", "paired_consensus_summary.csv")
    clinical = read("70_clinical_relevance", "clinical", "effects.csv")
    primary_liana = require_row(
        liana.query("threshold == 0.10 and cohort == 'ALL' and score == 'specificity_rank'"), "LIANA+ specificity"
    )
    sensitivity_liana = require_row(
        liana.query("threshold == 0.05 and cohort == 'ALL' and score == 'specificity_rank'"), "LIANA+ sensitivity"
    )
    primary_clinical = clinical.loc[clinical["model"].eq("composition_adjusted")].copy()
    clinical_effects = primary_clinical.pivot(index=["cohort", "endpoint", "n"], columns="pair", values="effect")
    matched_clinical = clinical_effects[list(ROUTES)].dropna()
    if len(matched_clinical) != 5 or primary_clinical["effect"].isna().any():
        raise ValueError("Expected five matched and fitted primary clinical comparisons")
    survival = matched_clinical.index.get_level_values("endpoint") != "objective_response"
    clinical_favorability = matched_clinical.copy()
    clinical_favorability.loc[survival] = 1 / matched_clinical.loc[survival]

    evidence = []
    for route, (ligand, receptor, code) in ROUTES.items():
        rec = require_row(meta.query(
            "interacting_pair == @code and rule == 'marginal_10' and group_a == 'Stromal' and group_b == 'T'"
        ), route + " recurrence")
        dropped = loco.loc[
            loco["candidate_id"].eq(rec["candidate_id"])
            & loco["rule"].eq("marginal_10") & loco["omitted_cohort_contributed"]
        ]
        if len(dropped) != rec["cohorts"]:
            raise ValueError(f"Omission analyses do not match the contributing cohorts for {route}")
        co_detection = require_row(permutations.query("pair == @code and statistic == 'detection_rank'"), route)
        cpm = require_row(permutations.query("pair == @code and statistic == 'pseudobulk_cpm_rank'"), route)
        matched_controls = controls.query(
            "pair == @code and control_design == 'both_replaced' and metric == 'rank_alignment'"
        ).set_index("match_source")["control_count"]
        suffix = "cx" if ligand == "CXCL12" else "app"
        clinically_favors = clinical_favorability[route].gt(clinical_favorability.drop(columns=route).iloc[:, 0])
        evidence.append({
            "route": route, "ligand": ligand, "target_receptor": receptor,
            "codetection_donors": int(rec["supporting_donors"]), "paired_donors": int(rec["donors"]),
            "evaluable_cohorts": int(rec["cohorts"]),
            "meta_recurrence": rec["pooled_recurrence"], "meta_ci_low": rec["ci_low"], "meta_ci_high": rec["ci_high"],
            "recurrence_panel_rank": int(rec["panel_rank"]),
            "leave_one_cohort_out_best_rank": int(dropped["panel_rank"].min()),
            "leave_one_cohort_out_worst_rank": int(dropped["panel_rank"].max()),
            "donor_detection_rank_alignment": co_detection["observed"],
            "donor_detection_rank_holm_p": co_detection["holm_p_for_detection_rank"],
            "donor_cpm_rank_alignment": cpm["observed"], "donor_cpm_rank_nominal_p": cpm["one_sided_p"],
            "both_endpoints_matched_controls_discovery": int(matched_controls["Kim_discovery"]),
            "both_endpoints_matched_controls_external": int(matched_controls["external_marginals"]),
            "liana_median_specificity_fractional_rank": primary_liana[f"{suffix}_median_placement"],
            "liana_better_specificity_donors": int(primary_liana[f"{suffix}_better"]),
            "liana_paired_donors": int(primary_liana["evaluable_paired_rank"]),
            "liana_better_specificity_donors_5pct": int(sensitivity_liana[f"{suffix}_better"]),
            "liana_paired_donors_5pct": int(sensitivity_liana["evaluable_paired_rank"]),
            "clinical_endpoints_with_more_favorable_point_estimate": int(clinically_favors.sum()),
            "matched_clinical_comparisons": len(matched_clinical),
            "individual_clinical_intervals_excluding_one": int(
                ((primary_clinical["ci_low"] > 1) | (primary_clinical["ci_high"] < 1))
                .loc[primary_clinical["pair"].eq(route)].sum()
            ),
        })

    table = pd.DataFrame(evidence).sort_values("liana_median_specificity_fractional_rank")
    table.insert(0, "t_cell_mechanism_priority", range(1, len(table) + 1))
    table["clinical_point_estimate_order"] = table["clinical_endpoints_with_more_favorable_point_estimate"].rank(
        method="min", ascending=False
    ).astype(int)
    out = options.output or (options.results or ROOT / "results") / "80_target_and_drug_matching"
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "target_evidence.csv", index=False)
    primary_clinical.to_csv(out / "target_clinical_comparison.csv", index=False)
    pd.DataFrame(inputs).to_csv(out / "target_analysis_inputs.csv", index=False)
    columns = ["t_cell_mechanism_priority", "route", "target_receptor", "clinical_point_estimate_order"]
    print(table[columns].to_string(index=False))


if __name__ == "__main__":
    main()
