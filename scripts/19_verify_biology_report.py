"""
Author: Alexander Rahman
Purpose: Review ambiguous state annotations and reconcile historical drug associations.
Inputs: Stages 15–18 outputs, evidence notes and the historical lung drug-association columns.
Outputs: Reviewed labels, T-cell signals, legacy association queue and verification report.
"""

from pathlib import Path
import base64
import importlib
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = importlib.import_module("16_annotate_states")
ROOT, ANN = base.ROOT, base.OUT
COMM = ROOT / "results/biology/signaling_v1"
TARGET = ROOT / "results/biology/target_priorities_v1"
OUT = ROOT / "results/biology/final_review_v1"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    notes = json.loads((ROOT / "configs/biology_evidence_notes_v1.json").read_text())
    for folder in [ANN, COMM, TARGET]:
        assert json.loads((folder / "verification.json").read_text())["checks_passed"]
    # Check all old scientific results, not merely the two freeze JSON files.
    preserved = json.loads((base.EXP / "preserved_artifact_checksums.json").read_text())
    assert all(base.sha(ROOT / p) == h for p, h in preserved.items())
    annotations = pd.read_csv(ANN / "state_annotations.csv")
    programs = pd.read_csv(ANN / "marker_program_scores.csv")
    annotations["review_notes"] = ""
    annotations["reviewed_annotation"] = annotations.annotation
    for i, r in annotations.iterrows():
        text = []
        support = (
            str(r.program_support_genes).split(";") if pd.notna(r.program_support_genes) else []
        )
        if len(support) <= 2:
            text.append(
                "Sparse differential program support; strongest panel match is not a confident subtype assignment"
            )
            annotations.loc[i, "reviewed_annotation"] = (
                r.atlas_majority_label + " | subtype unresolved"
            )
        explicit = notes["annotation_reviews"].get(r.method + "|" + r.state)
        if explicit:
            text.append(explicit)
        annotations.loc[i, "review_notes"] = "; ".join(text)
    annotations.to_csv(OUT / "state_annotations_reviewed.csv", index=False)
    targets = pd.read_csv(TARGET / "ranked_drug_target_candidates.csv")
    review = annotations[["method", "state", "reviewed_annotation", "review_notes"]].rename(
        columns={"state": "discovery_selected_state"}
    )
    targets = targets.merge(
        review, on=["method", "discovery_selected_state"], how="left", validate="many_to_one"
    )
    for gene, evidence in notes["clinical_counterevidence"].items():
        targets.loc[targets.gene_symbol.eq(gene), "clinical_context_note"] = (
            evidence["note"] + " " + evidence["source"]
        )
    targets["specificity_review"] = np.where(
        targets.highest_other_lineage_log_expression > targets.discovery_median_log_expression,
        "Selected by enrichment within its lineage; another broad lineage has higher absolute expression",
        "Selected state has higher mean expression than the other broad lineage medians",
    )
    # Keep a focused T-cell receiver view alongside the complete all-cell analysis.
    interactions = pd.read_csv(COMM / "all_state_interaction_scores.csv.gz")
    panel = pd.read_csv(ANN / "interaction_panel.csv")
    linked = []
    for r in targets.itertuples():
        contexts = []
        for axis in panel.itertuples():
            for side, components in [("sender", axis.ligand), ("receiver", axis.receptor)]:
                if r.gene_symbol in components.split(";"):
                    sub = interactions[
                        interactions.method.eq(r.method)
                        & interactions.axis.eq(axis.axis)
                        & interactions[side].eq(r.discovery_selected_state)
                    ]
                    contexts.append(sub)
        row = {"method": r.method, "gene_symbol": r.gene_symbol}
        if contexts:
            candidates = pd.concat(contexts).drop_duplicates(
                ["study", "axis", "sender", "receiver"]
            )
            discovery = candidates[candidates.study.eq("Kim_Lee_2020")].sort_values(
                ["discovery_order_score", "evaluable_donors", "axis", "sender", "receiver"],
                ascending=[False, False, True, True, True],
            )
            best = discovery.iloc[0]
            row.update(
                {
                    "assayed_axis_for_selected_state": best.axis,
                    "axis_sender": best.sender,
                    "axis_receiver": best.receiver,
                }
            )
            for study, prefix in [
                ("Kim_Lee_2020", "discovery"),
                ("Laughney_Massague_2020", "laughney"),
                ("He_Fan_2021", "he"),
            ]:
                edge = candidates[
                    candidates.study.eq(study)
                    & candidates.axis.eq(best.axis)
                    & candidates.sender.eq(best.sender)
                    & candidates.receiver.eq(best.receiver)
                ].iloc[0]
                row[prefix + "_axis_score"] = edge.median_score
                row[prefix + "_axis_donors"] = int(edge.evaluable_donors)
        else:
            row["assayed_axis_for_selected_state"] = (
                "No axis in targeted panel; gene expression evidence only"
            )
        linked.append(row)
    targets = targets.merge(
        pd.DataFrame(linked), on=["method", "gene_symbol"], validate="one_to_one"
    )
    targets.to_csv(OUT / "ranked_drug_target_candidates_reviewed.csv", index=False)
    method_comparison = targets.pivot(
        index="gene_symbol",
        columns="method",
        values=[
            "mapped_target_rank_within_method",
            "transcript_followup_score",
            "discovery_selected_state",
        ],
    )
    method_comparison.columns = ["_".join(column) for column in method_comparison.columns]
    method_comparison.to_csv(OUT / "target_method_comparison.csv")
    t_receivers = set(
        zip(
            annotations.loc[annotations.atlas_majority_label.str.startswith("T cell"), "method"],
            annotations.loc[annotations.atlas_majority_label.str.startswith("T cell"), "state"],
        )
    )
    focused = interactions[
        interactions.sender_lineage.isin(["Myeloid", "Stromal", "Epithelial", "Endothelial"])
        & pd.Series(
            [(m, s) in t_receivers for m, s in zip(interactions.method, interactions.receiver)],
            index=interactions.index,
        )
    ]
    discovery = focused[focused.study.eq("Kim_Lee_2020")].sort_values(
        ["discovery_order_score", "evaluable_donors", "sender", "receiver"],
        ascending=[False, False, True, True],
    )
    leads = discovery.drop_duplicates(["method", "axis"]).copy()
    for study, prefix in [("Laughney_Massague_2020", "laughney"), ("He_Fan_2021", "he")]:
        part = focused[focused.study.eq(study)][
            [
                "method",
                "axis",
                "sender",
                "receiver",
                "median_score",
                "evaluable_donors",
                "positive_score_donors",
            ]
        ]
        part = part.rename(
            columns={
                k: prefix + "_" + k
                for k in ["median_score", "evaluable_donors", "positive_score_donors"]
            }
        )
        leads = leads.merge(
            part, on=["method", "axis", "sender", "receiver"], validate="one_to_one", how="left"
        )
    labels = annotations.set_index(["method", "state"]).reviewed_annotation.to_dict()
    for side in ["sender", "receiver"]:
        leads[side + "_annotation"] = [
            labels[(r.method, getattr(r, side))] for r in leads.itertuples()
        ]
    leads.to_csv(OUT / "signals_to_T_cell_states.csv", index=False)
    # Independently recompute selected signaling scores from saved donor cubes.
    # Use the stored donor matrices to check support behind each selected communication score.
    cube_index = json.loads((COMM / "donor_score_cube_index.json").read_text())
    with np.load(COMM / "donor_score_cubes.npz") as cubes:
        for r in leads.itertuples():
            desc = next(
                x
                for x in cube_index
                if x["method"] == r.method and x["study"] == "Kim_Lee_2020" and x["axis"] == r.axis
            )
            values = cubes[desc["key"]][
                :, desc["states"].index(r.sender), desc["states"].index(r.receiver)
            ]
            valid = np.isfinite(values)
            assert int(valid.sum()) == r.evaluable_donors
            if valid.any():
                np.testing.assert_allclose(
                    np.median(values[valid]), r.median_score, rtol=1e-6, atol=1e-10
                )
    all_genes = pd.read_csv(TARGET / "all_gene_priorities.csv")
    # Reuse historical associations only as a review queue, without upgrading
    # legacy database hits or approved flags to current direct-target evidence.
    legacy = []
    for name, gene_col, drug_col in [
        ("04_lung_drug_candidates_master_long.csv", "Gene_Symbol", "Drug_Name"),
        ("04_lung_drug_candidates_master_long_Novel.csv", "Gene", "Drug"),
    ]:
        path = ROOT / "resources/legacy_drug_associations" / name
        old = pd.read_csv(path)
        for r in old.to_dict("records"):
            gene = str(r[gene_col]).upper().strip()
            drug = r[drug_col]
            if pd.isna(drug) or gene not in set(all_genes.gene_symbol):
                continue
            legacy.append(
                {
                    "gene_symbol": gene,
                    "legacy_agent_name": str(drug),
                    "legacy_file": str(path.relative_to(ROOT)),
                    "legacy_evidence_source": r.get("Evidence_Source", ""),
                    "current_direct_target_verified": False,
                    "status": "Historical association only; mechanism, specificity and current status require review",
                }
            )
    legacy = pd.DataFrame(legacy).drop_duplicates(["gene_symbol", "legacy_agent_name"])
    legacy = legacy.merge(
        all_genes.loc[
            all_genes.method.eq("scanorama_genorefine"),
            [
                "gene_symbol",
                "gene_rank_within_method",
                "discovery_selected_state",
                "transcript_followup_score",
            ],
        ],
        on="gene_symbol",
        validate="many_to_one",
    )
    legacy.sort_values(["gene_rank_within_method", "legacy_agent_name"]).to_csv(
        OUT / "legacy_association_review_queue.csv", index=False
    )
    expected = (
        45 * all_genes.discovery_component
        + 30 * all_genes.external_ranking_component
        + 15 * all_genes.method_agreement_component
        + 10 * all_genes.compartment_selectivity_component
    )
    np.testing.assert_allclose(expected, all_genes.transcript_followup_score, rtol=1e-12)
    assert (
        all_genes.loc[all_genes.used_as_transfer_anchor, "external_ranking_component"].eq(0).all()
    )
    assert len(annotations) == 95 and len(targets) == 30 and len(leads) == 46
    make_signaling_figure(leads)
    update_report(targets, leads, annotations, notes, len(legacy), legacy.gene_symbol.nunique())
    manifest = []
    for path in [
        ROOT / "configs/biology_reference_v1.json",
        ROOT / "configs/biology_evidence_notes_v1.json",
        *[
            ROOT / f"scripts/{s}"
            for s in [
                "16_annotate_states.py",
                "17_donor_signaling.py",
                "18_target_prioritization.py",
                "19_verify_biology_report.py",
            ]
        ],
        ROOT / "docs/biological_interpretation_and_targets_v1.md",
        ROOT / "docs/lung_analysis_results_v1.html",
    ]:
        manifest.append(
            {
                "path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": base.sha(path),
            }
        )
    for folder in [ANN, COMM, TARGET, OUT]:
        for path in folder.rglob("*"):
            if path.is_file() and path.name not in ["artifact_manifest.csv", "verification.json"]:
                manifest.append(
                    {
                        "path": str(path.relative_to(ROOT)),
                        "bytes": path.stat().st_size,
                        "sha256": base.sha(path),
                    }
                )
    pd.DataFrame(manifest).to_csv(OUT / "artifact_manifest.csv", index=False)
    result = {
        "checks_passed": True,
        "old_artifacts_verified_unchanged": len(preserved),
        "reviewed_state_definitions": 95,
        "gene_priorities": len(all_genes),
        "drug_target_rows": len(targets),
        "T_cell_receiver_axis_leads": len(leads),
        "signaling_scores_recomputed": True,
        "legacy_associations_for_review": len(legacy),
        "legacy_genes_for_review": int(legacy.gene_symbol.nunique()),
        "ranking_components_recomputed": True,
        "clinical_counterevidence_retained": ["IDO1", "TIGIT"],
        "artifact_manifest_entries": len(manifest),
        "completed_stages": [16, 17, 18, 19],
        "scope": "Completed exploratory annotation, targeted signaling, gene/target prioritization and within-tumor compartment specificity",
    }
    (OUT / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


def make_signaling_figure(leads):
    data = leads[leads.method.eq("scanorama_genorefine")].sort_values("axis")
    columns = ["median_score", "laughney_median_score", "he_median_score"]
    values = data[columns].to_numpy()
    positive = values[values > 0]
    floor = max(1e-8, positive.min() / 10)
    colors = np.log10(np.maximum(values, floor))
    fig, ax = plt.subplots(figsize=(10, 10))
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#dddddd")
    im = ax.imshow(colors, aspect="auto", cmap=cmap)
    ax.set_yticks(np.arange(len(data)), data.axis.str.replace("_", " → ", n=1), fontsize=8)
    ax.set_xticks([0, 1, 2], ["Discovery", "Laughney", "He/Fan"])
    for i, r in enumerate(data.itertuples()):
        for j, (prefix, value) in enumerate(zip(["", "laughney_", "he_"], values[i])):
            n = getattr(r, prefix + "evaluable_donors")
            label = f"{value:.2g}\nn={n}" if np.isfinite(value) else "missing"
            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                fontsize=7,
                color="white" if np.isfinite(value) and colors[i, j] < -1 else "black",
            )
    ax.set_title(
        "Signals from myeloid, stromal, epithelial or vascular states to T-cell states\nSame discovery-selected state pairs across cohorts; expression proxies",
        fontsize=10,
    )
    fig.colorbar(im, ax=ax, label="log10 expression proxy (zeros at display floor)", shrink=0.65)
    fig.tight_layout()
    fig.savefig(OUT / "signals_to_T_cells.png", dpi=160)
    plt.close(fig)


def update_report(targets, leads, annotations, notes, legacy_rows, legacy_genes):
    report = ROOT / "docs/biological_interpretation_and_targets_v1.md"
    existing = report.read_text(encoding="utf-8")
    # Rebuilding review is idempotent and does not change original analysis tables.
    existing = existing.split("\n<!-- FINAL_REVIEW -->")[0]
    geno = targets[targets.method.eq("scanorama_genorefine")].sort_values(
        "mapped_target_rank_within_method"
    )
    focus = leads[leads.method.eq("scanorama_genorefine")].sort_values("axis")
    shared_top = set(
        targets.loc[
            targets.method.eq("scanorama") & targets.mapped_target_rank_within_method.le(4),
            "gene_symbol",
        ]
    ) & set(geno.head(4).gene_symbol)
    shared_top_text = ", ".join(g for g in geno.gene_symbol if g in shared_top)
    extra = [
        "",
        "<!-- FINAL_REVIEW -->",
        "## Main biological findings",
        "",
        f"Both integration branches place the same four targets in their top four transcript follow-up ranks: {shared_top_text}. "
        "Their order differs, and agreement between methods uses the same discovery cells rather than independent biological samples.",
        "",
        "- CXCR4 is most enriched within the selected plasmacytoid-DC-like state, but is also expressed broadly across B and T/NK compartments. Its high rank does not imply pDC-selective drug action.",
        "- IDO1 marks the mixed dendritic-cell state with a mature migratory program. This motivates checking enzyme activity and cell context; RNA abundance alone does not establish a suppressive mechanism.",
        "- CTLA4 and TIGIT are enriched in the FOXP3/IL2RA regulatory-T-cell program in all three study summaries. These are mechanistic follow-up candidates with known pharmacology, not newly demonstrated treatment benefits.",
        "- The strongest discovery-selected SPP1–CD44 edge to T-cell states links SPP1-associated macrophages to a CD4 memory-like state and has positive expression proxies in the other cohorts. CD44 isoforms and physical interaction remain unmeasured.",
        "- The strongest CCL22–CCR4 receiver in this panel is a CD4 memory-like state, not the regulatory-T-cell state. This preserves a result that differs from a simple Treg-recruitment narrative.",
        "- KDR enrichment in the discovery-selected epithelial state is inconsistent across external cohorts, and endothelial compartments have higher absolute expression. TGFBR1 enrichment changes direction in one external cohort. Both remain visible as weaker/context-dependent candidates.",
        "",
        "## Final review and T-cell-focused view",
        "",
        notes["interpretation"],
        "",
        "A reviewed annotation file flags sparse marker support and unresolved rare states. The final "
        "target table adds these annotation notes and published clinical counterevidence without removing candidates. "
        "The T-cell-focused interaction table selects sources from myeloid, stromal, epithelial or endothelial "
        "states and receivers whose majority atlas label is a T-cell type. Full all-cell scores remain available.",
        "",
        "| Axis | Source → T-cell state | Discovery donors | Laughney donors | He/Fan donors |",
        "|---|---|---:|---:|---:|",
    ]
    for r in focus[
        focus.axis.isin(
            [
                "CXCL12_CXCR4",
                "CCL22_CCR4",
                "SPP1_CD44",
                "CD86_CTLA4",
                "PVR_TIGIT",
                "TGFB1_TGFBR1_TGFBR2",
            ]
        )
    ].itertuples():
        extra.append(
            f"| {r.axis} | {r.sender} → {r.receiver} | {r.evaluable_donors} | {r.laughney_evaluable_donors} | {r.he_evaluable_donors} |"
        )
    extra += [
        "",
        "These donor counts indicate where expression can be summarized, not the number of statistically "
        "validated donors. Positive scores only mean that both transcript endpoints were detected.",
        "",
    ]
    for gene, e in notes["clinical_counterevidence"].items():
        extra.append(f"- **{gene}:** {e['note']} [Primary study]({e['source']}).")
    extra += [
        "",
        f"Historical drug-mapping evidence was also intersected with the new results: {legacy_rows} "
        f"gene–agent associations across {legacy_genes} genes are preserved in "
        "`legacy_association_review_queue.csv`. These are unverified legacy associations, including "
        "generic agent labels; their old approval flags and target specificity were not promoted to "
        "current evidence. The reviewed target table uses only the separately curated direct mappings.",
        "",
        "The reviewed target table also links each chosen target/state to its strongest assayed "
        "signaling context selected in discovery, with study-specific scores and donor counts. "
        "Targets without a corresponding panel interaction retain gene-expression evidence only. "
        "A separate specificity note identifies cases where another compartment has greater "
        "absolute expression despite enrichment within the selected lineage.",
        "",
        "Final files: `results/biology/final_review_v1/ranked_drug_target_candidates_reviewed.csv`, "
        "`state_annotations_reviewed.csv`, and `signals_to_T_cell_states.csv`. "
        "The standalone visual report is `docs/lung_analysis_results_v1.html`.",
        "",
        "Completed verification includes unchanged hashes for all 107 original discovery/replication artifacts, "
        "independent recomputation of selected signaling summaries and ranking components, and 12 unit tests.",
    ]
    report.write_text(existing + "\n".join(extra) + "\n", encoding="utf-8")
    import html

    def image_data(path):
        return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode()

    columns = [
        "mapped_target_rank_within_method",
        "gene_symbol",
        "drug",
        "action",
        "discovery_selected_state",
        "discovery_paired_donors",
        "laughney_paired_donors",
        "he_paired_donors",
        "used_as_transfer_anchor",
        "clinical_context_note",
    ]
    table = geno[columns].copy()
    table.columns = [
        "Rank",
        "Target",
        "Agent",
        "Action",
        "State",
        "Discovery n",
        "Laughney n",
        "He/Fan n",
        "Transfer anchor",
        "Clinical counterevidence",
    ]
    table = table.fillna("")
    body = f'''<!doctype html><html lang="en"><meta charset="utf-8"><title>Lung analysis results</title>
<style>body{{font:16px/1.55 system-ui,sans-serif;color:#173244;background:#f3f6f8;margin:0}}main{{max-width:1250px;margin:auto;padding:35px}}h1,h2{{color:#123b51}}.card{{background:white;border:1px solid #dce4e8;border-radius:10px;padding:24px;margin:20px 0}}.stats{{display:flex;gap:20px;flex-wrap:wrap}}.stats div{{background:#e0edf2;padding:12px 20px;border-radius:6px}}table{{border-collapse:collapse;font-size:13px;width:100%}}th,td{{padding:9px;border-bottom:1px solid #ddd;text-align:left;vertical-align:top}}th{{background:#e5eff3}}img{{max-width:100%;height:auto}}.scroll{{overflow:auto}}a{{color:#176487}}</style>
<main><h1>Lung cell states and target priorities</h1><p>Completed exploratory analysis of Scanorama and Scanorama + GenoRefine (genoMap + autoencoder).</p>
<div class="stats"><div><b>95</b> state definitions</div><div><b>22</b> donors / <b>3</b> studies</div><div><b>23</b> signaling axes</div><div><b>1,068</b> genes</div><div><b>15</b> curated target–agent mappings</div></div>
<section class="card"><h2>What these results establish</h2><p>All existing states remain available for exploration. Marker programs, donor expression, signaling hypotheses and direct drug-target mappings are now linked. The studies remain separate. These results prioritize experiments; they do not establish drug response, causal suppression or healthy-tissue safety.</p>
<p>Cell-state annotations are suggestions grounded in existing atlas labels and marker expression. Weak and mixed matches are flagged. The original zero formal replication passes remains unchanged.</p>
<p><b>Main result:</b> Both methods place {html.escape(shared_top_text)} in their top four transcript follow-up ranks. CXCR4 is broadly expressed; IDO1 marks a mature dendritic program; CTLA4 and TIGIT mark the regulatory-T-cell program. Clinical counterevidence and target selectivity remain part of the interpretation.</p></section>
<section class="card"><h2>Ranked target–agent mappings</h2><p>GenoRefine branch. Ranking reflects transcript evidence, not predicted drug efficacy. External target expression used in cell assignment is flagged and contributes no external-support points. All 15 mappings are retained.</p><div class="scroll">{table.to_html(index=False, escape=True, border=0)}</div></section>
<section class="card"><h2>Target expression across cohorts</h2><img alt="Target gene effects and donor counts" src="{image_data(TARGET / "target_cohort_effects.png")}"><p>Within-lineage donor-paired differences. Expression after state transfer is descriptive; genes and targets were not independently clinically validated.</p></section>
<section class="card"><h2>Compartment specificity</h2><img alt="Target expression by cohort and cell compartment" src="{image_data(TARGET / "target_compartment_heatmap.png")}"><p>These samples are from tumors. Expression across immune and stromal cells informs selectivity within the sampled microenvironment, not toxicity in normal organs.</p></section>
<section class="card"><h2>Candidate signals to T-cell states</h2><img alt="Expression proxies for signaling to T-cell states" src="{image_data(OUT / "signals_to_T_cells.png")}"><p>Source and receiver states are selected using discovery alone. A positive score indicates transcript co-detection across the two groups within a donor. It is not evidence of physical contact or active protein signaling. Sparse and zero results remain visible.</p></section>
<section class="card"><h2>Evidence and reproducibility</h2><p>Full methods, input paths, sources, caveats and all-state results are in <a href="biological_interpretation_and_targets_v1.md">the analysis report</a>. Code stages 16–19 reproduce the versioned outputs. The drug mapping is a curated panel rather than an exhaustive database search; CellPhoneDB/LIANA was not run.</p><ul>'''
    for gene, e in notes["clinical_counterevidence"].items():
        body += f'<li><b>{gene}:</b> {html.escape(e["note"])} <a href="{html.escape(e["source"])}">Primary study</a></li>'
    body += "</ul></section></main></html>"
    (ROOT / "docs/lung_analysis_results_v1.html").write_text(body, encoding="utf-8")


if __name__ == "__main__":
    main()
