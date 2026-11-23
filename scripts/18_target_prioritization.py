"""
Author: Alexander Rahman
Purpose: Combine donor, cohort and compartment evidence into exploratory transcript target scores.
Inputs: Stages 16–17 gene summaries and signaling scores, plus prior signature and drug tables.
Outputs: Gene priorities, compartment comparisons, target tables, figures and interpretation report.
"""

from pathlib import Path
import importlib
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = importlib.import_module("16_annotate_states")
ROOT, ANN = base.ROOT, base.OUT
COMM = ROOT / "results/biology/signaling_v1"
OUT = ROOT / "results/biology/target_priorities_v1"
STUDIES = {"Kim_Lee_2020": "discovery", "Laughney_Massague_2020": "laughney", "He_Fan_2021": "he"}


# Compare expression inside a candidate state to the remaining cells in its lineage.
def donor_contrast(
    state_counts, lineage_counts, state_total, lineage_total, state_cells, lineage_cells, minimum=5
):
    """Compare a state with the remaining cells of its lineage within each donor."""
    remainder = lineage_counts - state_counts
    total = lineage_total - state_total
    assert (remainder >= -1e-8).all() and (total >= -1e-8).all()
    valid = (state_cells >= minimum) & ((lineage_cells - state_cells) >= minimum)
    diff = np.full(state_counts.shape, np.nan)
    if valid.any():
        diff[valid] = np.log2(1 + 1e6 * state_counts[valid] / state_total[valid, None])
        diff[valid] -= np.log2(1 + 1e6 * remainder[valid] / total[valid, None])
    return diff, valid


def main():
    if (OUT / "verification.json").exists():
        raise FileExistsError("Completed target priorities exist")
    OUT.mkdir(parents=True, exist_ok=True)
    genes = pd.read_csv(ANN / "genes.csv").gene_symbol.to_numpy()
    gene_index = pd.Index(genes)
    groups = pd.read_csv(ANN / "donor_expression_groups.csv", index_col=0)
    with np.load(ANN / "donor_expression_arrays.npz") as archive:
        arrays = {key: archive[key] for key in archive.files}
    annotations = pd.read_csv(ANN / "state_annotations.csv").set_index(["method", "state"])
    markers = pd.read_csv(ANN / "discovery_gene_marker_evidence.csv.gz")
    cfg = json.loads(base.REF.read_text())
    minimum = cfg["minimum_cells_per_donor_group"]
    drugs = pd.read_csv(ANN / "curated_drug_target_map.csv")
    panel = pd.read_csv(ANN / "interaction_panel.csv")
    signatures = pd.read_csv(base.DISC / "frozen_signatures.csv")
    anchors = (
        signatures[signatures.partition.eq("anchor")]
        .groupby(["method", "lineage"])
        .gene_symbol.apply(set)
        .to_dict()
    )
    metadata = pd.read_csv(base.VAL / "reserved_state_assignments.csv")
    stage_iv = set(metadata.loc[metadata["sample"].str.contains("GSM3516665"), "donor_id"])
    assert len(stage_iv) == 1
    markers["discovery_selection_score"] = (
        markers.marker_score * markers.paired_donors / (markers.paired_donors + 3)
    )
    selected = markers.sort_values(
        ["discovery_selection_score", "detection_fraction", "state"], ascending=[False, False, True]
    ).drop_duplicates(["method", "gene_symbol"])
    contrasts, expression_summary = {}, {}
    for (method, state_name), ann in annotations.iterrows():
        for study in STUDIES:
            sg = groups[
                groups.study.eq(study)
                & groups.group_type.eq("state")
                & groups.method.eq(method)
                & groups.group.eq(state_name)
            ].sort_values("donor_id")
            lg = (
                groups[
                    groups.study.eq(study)
                    & groups.group_type.eq("lineage")
                    & groups.group.eq(ann.lineage)
                ]
                .reset_index()
                .set_index("donor_id")
                .reindex(sg.donor_id)
            )
            assert lg.row_id.notna().all()
            lineage_ix = lg.row_id.to_numpy(dtype=int)
            si = sg.index.to_numpy(dtype=int)
            li = lineage_ix
            difference, valid = donor_contrast(
                arrays["counts_sum"][si],
                arrays["counts_sum"][li],
                groups.shared_gene_library_total.to_numpy()[si],
                groups.shared_gene_library_total.to_numpy()[li],
                groups.cells.to_numpy()[si],
                groups.cells.to_numpy()[li],
                minimum,
            )
            contrasts[(study, method, state_name)] = (difference, valid, sg.donor_id.to_numpy(), si)
            expression_summary[(study, method, state_name)] = si
    print("Computed contrasts for every state and study", flush=True)
    lookup = markers.set_index(["method", "state", "gene_symbol"])
    rows, donor_rows = [], []
    for r in selected.itertuples():
        ann = annotations.loc[(r.method, r.state)]
        gi = gene_index.get_loc(r.gene_symbol)
        row = {
            "method": r.method,
            "gene_symbol": r.gene_symbol,
            "discovery_selected_state": r.state,
            "lineage": ann.lineage,
            "state_annotation": ann.annotation,
            "annotation_notes": ann.annotation_notes,
            "technical_flag": r.technical_flag,
            "discovery_marker_score": r.marker_score,
            "discovery_selection_score": r.discovery_selection_score,
            "cross_method_state_jaccard": ann.cross_method_jaccard,
            "other_method_state": ann.matching_other_state,
            "used_as_transfer_anchor": r.gene_symbol in anchors.get((r.method, ann.lineage), set()),
        }
        for study, prefix in STUDIES.items():
            difference, valid, donors, si = contrasts[(study, r.method, r.state)]
            values = difference[valid, gi]
            n = len(values)
            row[prefix + "_paired_donors"] = n
            row[prefix + "_median_difference"] = np.median(values) if n else np.nan
            row[prefix + "_positive_donor_fraction"] = (values > 0).mean() if n else np.nan
            available = groups.cells.to_numpy()[si] >= minimum
            row[prefix + "_expression_donors"] = int(available.sum())
            row[prefix + "_median_log_expression"] = (
                np.median(arrays["mean_log1p_cp10k"][si[available], gi])
                if available.any()
                else np.nan
            )
            row[prefix + "_median_detection_fraction"] = (
                np.median(arrays["detection_fraction"][si[available], gi])
                if available.any()
                else np.nan
            )
            for i in np.flatnonzero(valid):
                donor_rows.append(
                    {
                        "method": r.method,
                        "gene_symbol": r.gene_symbol,
                        "state": r.state,
                        "study": study,
                        "donor_id": donors[i],
                        "difference": difference[i, gi],
                        "state_cells": int(groups.iloc[si[i]].cells),
                    }
                )
            if prefix == "laughney":
                early = valid & ~np.isin(donors, list(stage_iv))
                row["laughney_early_paired_donors"] = int(early.sum())
                row["laughney_early_median_difference"] = (
                    np.median(difference[early, gi]) if early.any() else np.nan
                )
        other = next(m for m in base.METHODS if m != r.method)
        alt = lookup.loc[(other, ann.matching_other_state, r.gene_symbol)]
        row["other_method_median_difference"] = alt.median_log2cpm_difference
        row["other_method_positive_donor_fraction"] = alt.positive_donor_fraction
        # Broad compartment specificity within tumor specimens, not healthy tissue safety.
        alternative = []
        for lineage in sorted(annotations.lineage.unique()):
            if lineage == ann.lineage:
                continue
            mask = (
                groups.study.eq("Kim_Lee_2020")
                & groups.group_type.eq("lineage")
                & groups.group.eq(lineage)
                & groups.cells.ge(minimum)
            )
            if mask.any():
                alternative.append(
                    (lineage, float(np.median(arrays["mean_log1p_cp10k"][mask, gi])))
                )
        off_lineage, off_mean = max(alternative, key=lambda x: x[1])
        target_mean = row["discovery_median_log_expression"]
        row["highest_other_lineage"] = off_lineage
        row["highest_other_lineage_log_expression"] = off_mean
        row["compartment_selectivity_component"] = (
            target_mean / (target_mean + off_mean) if target_mean + off_mean > 0 else 0.0
        )
        row["normal_tissue_specificity_assessed"] = False
        row["discovery_component"] = (
            r.discovery_selection_score / (1 + r.discovery_selection_score)
            if np.isfinite(r.discovery_selection_score)
            else 0.0
        )
        support = []
        for prefix in ["laughney", "he"]:
            n = row[prefix + "_paired_donors"]
            effect = row[prefix + "_median_difference"]
            support.append(
                max(effect, 0)
                / (1 + max(effect, 0))
                * row[prefix + "_positive_donor_fraction"]
                * n
                / (n + 3)
                if n
                else 0.0
            )
        row["external_studies_with_contrasts"] = int(row["laughney_paired_donors"] > 0) + int(
            row["he_paired_donors"] > 0
        )
        row["external_descriptive_support"] = float(np.mean(support))
        row["external_ranking_component"] = (
            0.0 if row["used_as_transfer_anchor"] else row["external_descriptive_support"]
        )
        row["method_agreement_component"] = (
            ann.cross_method_jaccard * alt.positive_donor_fraction
            if np.isfinite(alt.median_log2cpm_difference) and alt.median_log2cpm_difference > 0
            else 0.0
        )
        row["transcript_followup_score"] = (
            45 * row["discovery_component"]
            + 30 * row["external_ranking_component"]
            + 15 * row["method_agreement_component"]
            + 10 * row["compartment_selectivity_component"]
        )
        row["related_axes"] = ";".join(
            panel.loc[
                panel.apply(
                    lambda p: r.gene_symbol in (p.ligand + ";" + p.receptor).split(";"), axis=1
                ),
                "axis",
            ]
        )
        rows.append(row)
    table = pd.DataFrame(rows).sort_values(
        ["method", "transcript_followup_score", "gene_symbol"], ascending=[True, False, True]
    )
    table["gene_rank_within_method"] = table.groupby("method").cumcount() + 1
    table.to_csv(OUT / "all_gene_priorities.csv", index=False)
    donor = pd.DataFrame(donor_rows)
    donor.to_csv(OUT / "selected_target_donor_contrasts.csv.gz", index=False)
    mapped = table.merge(
        drugs, left_on="gene_symbol", right_on="target_gene", how="inner", validate="many_to_one"
    )
    mapped = mapped.sort_values(
        ["method", "transcript_followup_score", "gene_symbol"], ascending=[True, False, True]
    )
    mapped["mapped_target_rank_within_method"] = mapped.groupby("method").cumcount() + 1
    mapped["drug_mapping_scope"] = "Curated direct-target panel; not an exhaustive drug search"
    mapped["clinical_efficacy_in_this_project"] = "Not tested"
    mapped["clinical_context_note"] = ""
    mapped.loc[mapped.gene_symbol.eq("IDO1"), "clinical_context_note"] = (
        "ECHO-301 found no added benefit of epacadostat with pembrolizumab in melanoma; not a lung efficacy test. https://pubmed.ncbi.nlm.nih.gov/31221619/"
    )
    mapped.to_csv(OUT / "ranked_drug_target_candidates.csv", index=False)
    gaps = table[~table.gene_symbol.isin(drugs.target_gene)].copy()
    gaps["mapping_status"] = "Not curated in this limited panel; not evidence that no drug exists"
    gaps.to_csv(OUT / "genes_without_curated_drug_mapping.csv", index=False)
    # Expression specificity for each curated target, retaining all cohort/compartment rows.
    specificity = []
    for r in groups[groups.group_type.isin(["lineage", "atlas_type"])].itertuples():
        for gene in drugs.target_gene:
            gi = gene_index.get_loc(gene)
            specificity.append(
                {
                    "study": r.study,
                    "donor_id": r.donor_id,
                    "group_type": r.group_type,
                    "group": r.group,
                    "cells": r.cells,
                    "gene_symbol": gene,
                    "mean_log1p_cp10k": arrays["mean_log1p_cp10k"][r.Index, gi],
                    "detection_fraction": arrays["detection_fraction"][r.Index, gi],
                }
            )
    specificity = pd.DataFrame(specificity)
    specificity.to_csv(OUT / "target_compartment_specificity.csv", index=False)
    assert len(mapped) == len(drugs) * 2
    assert not table.duplicated(["method", "gene_symbol"]).any()
    assert table.loc[table.used_as_transfer_anchor, "external_ranking_component"].eq(0).all()
    # Verify the selected discovery gene effects agree with the earlier independent summary.
    check = selected[["method", "gene_symbol", "median_log2cpm_difference"]].merge(
        table[["method", "gene_symbol", "discovery_median_difference"]],
        on=["method", "gene_symbol"],
        validate="one_to_one",
    )
    np.testing.assert_allclose(
        check.median_log2cpm_difference,
        check.discovery_median_difference,
        rtol=1e-9,
        atol=1e-9,
        equal_nan=True,
    )
    verification = {
        "checks_passed": True,
        "genes_ranked_per_method": len(genes),
        "mapped_targets_per_method": len(drugs),
        "methods": 2,
        "donor_contrasts": len(donor),
        "state_choice_uses_discovery_only": True,
        "discovery_effects_match_previous_calculation": True,
        "transfer_anchor_external_scores_not_counted_as_independent": True,
        "normal_tissue_safety_tested": False,
        "clinical_response_tested": False,
        "score": "45*discovery + 30*non-anchor external descriptive support + 15*matched-method agreement + 10*within-tumor compartment selectivity",
        "missing_evidence": "Retained as missing in evidence columns; contributes no positive ranking support; not a negative result",
        "claim": "Post hoc transcript follow-up priorities, not efficacy probabilities or clinical recommendations",
    }
    (OUT / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    make_figures(mapped, specificity, donor)
    write_report(mapped, table, verification)
    print(json.dumps(verification, indent=2), flush=True)


def make_figures(mapped, specificity, donor):
    geno = mapped[mapped.method.eq("scanorama_genorefine")]
    order = geno.gene_symbol.tolist()
    fig, ax = plt.subplots(figsize=(11, 7))
    colors = {"discovery": "#356f9f", "laughney": "#db8c2f", "he": "#418466"}
    for k, (study, prefix) in enumerate(STUDIES.items()):
        y = np.arange(len(geno)) + (k - 1) * 0.23
        effects = geno[prefix + "_median_difference"].to_numpy()
        ax.scatter(effects, y, label=f"{prefix} (donor medians)", s=35, color=colors[prefix])
        for j, r in enumerate(geno.itertuples()):
            n = getattr(r, prefix + "_paired_donors")
            if np.isfinite(effects[j]):
                ax.text(effects[j] + 0.04, y[j], f"n={n}", fontsize=6, va="center")
    ax.axvline(0, color="gray", lw=0.8)
    ax.set_yticks(
        np.arange(len(order)),
        [f"{r.gene_symbol} | {r.drug}" for r in geno.itertuples()],
        fontsize=8,
    )
    ax.invert_yaxis()
    ax.set_xlabel("Median donor-paired log2(1+CPM) difference within lineage")
    ax.set_title(
        "Curated target expression in discovery-selected GenoRefine states\nPost hoc external comparisons; target ranking is not predicted drug efficacy",
        fontsize=11,
    )
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "target_cohort_effects.png", dpi=160)
    plt.close(fig)
    s = specificity[
        specificity.group_type.eq("lineage")
        & specificity.cells.ge(5)
        & specificity.group.ne("unassigned")
    ]
    med = (
        s.groupby(["gene_symbol", "study", "group"], observed=True)
        .mean_log1p_cp10k.median()
        .unstack(["study", "group"])
        .reindex(order)
    )
    med = med.reindex(columns=pd.MultiIndex.from_product([list(STUDIES), sorted(s.group.unique())]))
    fig, ax = plt.subplots(figsize=(14, 7))
    values = med.to_numpy()
    maxima = np.nanmax(values, axis=1, keepdims=True)
    relative = np.divide(values, maxima, out=np.zeros_like(values), where=maxima > 0)
    im = ax.imshow(relative, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_yticks(np.arange(len(order)), order, fontsize=9)
    ax.set_xticks(
        np.arange(len(med.columns)),
        [f"{STUDIES[a]}: {b}" for a, b in med.columns],
        rotation=65,
        ha="right",
        fontsize=7,
    )
    ax.set_title(
        "Relative target expression across compartments in tumor specimens\nDonor median mean log1p(CP10K), scaled within each gene; no healthy-tissue assessment",
        fontsize=11,
    )
    fig.colorbar(
        im, ax=ax, label="Fraction of each gene maximum across displayed groups", shrink=0.7
    )
    fig.tight_layout()
    fig.savefig(OUT / "target_compartment_heatmap.png", dpi=160)
    plt.close(fig)


def write_report(mapped, table, verification):
    ann = pd.read_csv(ANN / "state_annotations.csv")
    lead = pd.read_csv(COMM / "discovery_selected_axis_leads.csv")
    geno = mapped[mapped.method.eq("scanorama_genorefine")]
    lines = [
        "# Lung biological interpretation and target priorities",
        "",
        "**Completed:** annotation of all 95 state definitions, donor-resolved scoring of 23 signaling axes, "
        "and ranking of 1,068 genes with 15 curated drug-target mappings in each method. "
        "The analysis uses 95,287 cells from 22 donors across three studies. These are exploratory findings.",
        "",
        "## Cell-state interpretation",
        "",
        "Atlas-label composition and 36 transparent marker programs are reported for every state. "
        "Program matches are descriptive suggestions, not newly validated identities. Small, mixed and "
        "method-sensitive states remain visible. Broad atlas annotation and marker enrichment may disagree. "
        "No new malignant-cell CNV inference or fresh doublet/ambient-RNA correction was performed.",
        "",
        "| GenoRefine state | Dominant atlas label | Atlas fraction | Best marker program |",
        "|---|---|---:|---|",
    ]
    for r in (
        ann[
            ann.method.eq("scanorama_genorefine")
            & ann.state.isin(
                [
                    "T_NK_6",
                    "T_NK_4",
                    "Myeloid_1",
                    "Myeloid_7",
                    "Myeloid_9",
                    "Stromal_1",
                    "Endothelial_2",
                ]
            )
        ]
        .sort_values("state")
        .itertuples()
    ):
        lines.append(
            f"| {r.state} | {r.atlas_majority_label} | {r.atlas_majority_fraction:.0%} | {r.best_marker_program} |"
        )
    lines += [
        "",
        "## Drug-target follow-up priorities",
        "",
        "The full table contains all 15 mapped targets per branch, including weak or contradictory results. "
        "Each target state was selected from discovery alone. Listed effects compare that state with other "
        "cells of its lineage within the same donor. They are not tumor-versus-normal differences. "
        "Numbers in parentheses are evaluable donors. No new significance test or replication pass is claimed.",
        "",
        "| Rank | Target | Mapped agent / action | Selected state | Discovery effect (n) | Laughney effect (n) | He/Fan effect (n) | Transfer anchor? |",
        "|---:|---|---|---|---:|---:|---:|---|",
    ]

    def effect(r, prefix):
        n = getattr(r, prefix + "_paired_donors")
        value = getattr(r, prefix + "_median_difference")
        return f"{value:.2f} ({n})" if n else "Not estimable (0)"

    for r in geno.itertuples():
        lines.append(
            f"| {r.mapped_target_rank_within_method} | {r.gene_symbol} | {r.drug} / {r.action} | "
            f"{r.discovery_selected_state} | {effect(r, 'discovery')} | {effect(r, 'laughney')} | "
            f"{effect(r, 'he')} | {'Yes' if r.used_as_transfer_anchor else 'No'} |"
        )
    lines += [
        "",
        "The score combines discovery enrichment/detection and donor support (45%), descriptive "
        "external support (30%), matched-state agreement between integration methods (15%), and relative "
        "expression versus other broad compartments in the tumor specimens (10%). Components and the "
        "exact formula are saved in the CSV and verification file. This is a ranking heuristic, not a "
        "calibrated probability. Missing evidence contributes no positive support and remains missing "
        "in the data. Genes used to assign external cells are flagged as transfer anchors; their "
        "external expression is shown but adds no external-support points, avoiding circular reinforcement.",
        "",
        "Drug actions are curated separately from expression. OX40/TNFRSF4 agonism is not interchangeable "
        "with inhibition, and mogamulizumab is a CCR4-directed cell-depleting antibody. Broad target "
        "expression can affect useful immune cells. IDO1 RNA does not measure kynurenine production. "
        "ECHO-301 found no added benefit for epacadostat plus pembrolizumab in melanoma; it does not "
        "test this lung-state hypothesis. Drug availability and regulatory indications were not "
        "comprehensively reviewed. No dosing or treatment recommendation is made.",
        "",
        "## Signaling analysis",
        "",
        "All source/receiver combinations of the retained states were scored separately by method and "
        "study. Scores use the product of ligand and receptor mean log1p(CP10K) expression times their "
        "detected-cell fractions within each donor. TGFBR1/TGFBR2 and IL6R/IL6ST require co-detection "
        "in the same receiver cell; their expression proxy is the minimum subunit expression per cell. "
        "Five cells per donor/group are needed for a descriptive score. Donor counts are displayed, "
        "with no minimum number of donors required to retain a candidate.",
        "",
        "The strongest edge for each axis is selected in discovery, then the same frozen state pair "
        "is summarized in the already observed external cohorts. Cross-method matched edges are also "
        "reported. Bootstrap intervals use 1,000 donor resamples conditional on the chosen state and "
        "edge; they do not include edge-selection or clustering uncertainty. Scores are expression "
        "proxies, not probabilities of contact or protein activity. Values across different axes "
        "depend on abundance and detection and should not be interpreted as signaling potency.",
        "",
        "| Axis | Discovery-selected source → receiver (GenoRefine) | Discovery score / donors | Laughney score / donors | He/Fan score / donors |",
        "|---|---|---:|---:|---:|",
    ]
    for r in lead[lead.method.eq("scanorama_genorefine")].sort_values("axis").itertuples():

        def s(value, n):
            return f"{value:.4g} / {int(n)}" if np.isfinite(value) else f"Not estimable / {int(n)}"

        lines.append(
            f"| {r.axis} | {r.sender} → {r.receiver} | {s(r.median_score, r.evaluable_donors)} | "
            f"{s(r.laughney_median_score, r.laughney_evaluable_donors)} | {s(r.he_median_score, r.he_evaluable_donors)} |"
        )
    lines += [
        "",
        "## Coverage and remaining gaps",
        "",
        "Kim/Lee discovery contributes 39,030 original-count cells from 11 donors. Laughney contributes "
        "11,643 atlas cells from six donors with no chemotherapy recorded, and He/Fan contributes "
        "44,614 atlas cells from five donors with unresolved treatment timing. A separate early-stage "
        "Laughney target contrast is included in the output. Lung-region metadata is not required. "
        "The studies stay separate and no external embedding or classifier was refitted.",
        "",
        "The original result of zero formal state-replication passes remains unchanged. These later "
        "analyses are explicitly post hoc. The preserved transfer classifier has limited agreement "
        "with discovery labels, and external atlas count provenance is provisional. Healthy normal "
        "tissue safety, spatial contact, causal suppression, treatment response, drug sensitivity and "
        "structural binding are not established. This stage uses a targeted signaling panel. "
        "Stage 37 runs CellPhoneDB separately. The cited "
        "primary-resource web records supplied the documented panel. Unmapped genes have not been "
        "exhaustively searched and are not labeled undruggable.",
        "",
        "## Files and reproduction",
        "",
        "- `results/biology/annotation_v1/state_annotations.csv`: all state annotations and caveats.",
        "- `results/biology/signaling_v1/discovery_selected_axis_leads.csv`: donor-resolved signaling leads.",
        "- `results/biology/signaling_v1/all_state_interaction_scores.csv.gz`: all combinations, including zeros and missing evidence.",
        "- `results/biology/target_priorities_v1/ranked_drug_target_candidates.csv`: ranked direct target/agent table.",
        "- `results/biology/target_priorities_v1/all_gene_priorities.csv`: all genes, including unmapped candidates.",
        "- `results/biology/target_priorities_v1/target_compartment_specificity.csv`: donor-level compartment expression.",
        "- `configs/biology_reference_v1.json`: all marker programs, interactions, drug actions and source URLs.",
        "",
        "Run stages 16, 17 and 18 in order using new versioned output locations. Completed outputs "
        "are protected against replacement. The original source and legacy results remain intact.",
        "",
        "## Primary resources",
        "",
        "- [Kim et al. lung atlas](https://www.nature.com/articles/s41467-020-16164-1).",
        "- [Travaglini et al. lung cell atlas](https://www.nature.com/articles/s41586-020-2922-4).",
        "- [Maier et al. dendritic-cell program](https://pubmed.ncbi.nlm.nih.gov/32269339/).",
        "- [ECHO-301 randomized trial](https://pubmed.ncbi.nlm.nih.gov/31221619/).",
        "- [CellPhoneDB methods reference](https://www.nature.com/articles/s41596-024-01137-1): methodological context only; CellPhoneDB was not executed.",
        "",
    ]
    for r in pd.read_csv(ANN / "curated_drug_target_map.csv").itertuples():
        lines.append(f"- [{r.drug}: {r.target_gene}]({r.source_url}).")
    (ROOT / "docs/biological_interpretation_and_targets_v1.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
