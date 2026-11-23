"""
Author: Alexander Rahman
Purpose: Rank drug–target pairs and test their sensitivity to six weighting scenarios.
Inputs: Transcript evidence, paired nonmalignant lung comparisons and curated drug mechanisms.
Outputs: Pair and target rankings, weighting sensitivity, experimental structure inventory and reports.
"""

from pathlib import Path
import base64, hashlib, html, importlib, json
import numpy as np
import pandas as pd
import markdown
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = importlib.import_module("20_normal_lung_specificity")
ROOT = base.ROOT
NORMAL = base.OUT
OUT = ROOT / "results/biology/drug_shortlist_v2"
STUDIES = {"Kim_Lee_2020": "kim", "Laughney_Massague_2020": "laughney", "He_Fan_2021": "he"}


def support(effect, fraction, n):
    if not n or not np.isfinite(effect):
        return 0.0
    pos = max(effect, 0)
    return pos / (1 + pos) * fraction * n / (n + 3)


def bootstrap(values, seed=42):
    """Quantify sensitivity to donor resampling and to omission of individual donors."""
    v = np.asarray(values, dtype=float)
    if len(v) < 2:
        return np.nan, np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    estimates = np.median(rng.choice(v, (2000, len(v)), replace=True), axis=1)
    lo, hi = np.quantile(estimates, [0.025, 0.975])
    loo = [np.median(np.delete(v, i)) for i in range(len(v))]
    return lo, hi, min(loo), max(loo)


EXPERIMENTS = {
    "CXCR4": (
        "CXCL12-dependent trafficking in pDCs and other immune populations",
        "Flow/multiplex CXCR4 protein in matched tumor/normal pDC, CD4, CD8 and B cells; quantify stromal CXCL12 protein",
        "CXCL12-directed migration with plerixafor and mavorixafor; measure chemotaxis and target-proximal signaling, then autologous tumor/immune coculture killing",
        "Migration rescue or receptor-specific perturbation; compare pDC and effector T-cell responses; measure viable cell numbers independently",
        "Drug changes migration without improving tumor killing, or impairs effector trafficking; do not equate high CXCR4 RNA with a suppressive pDC mechanism",
    ),
    "CSF1R": (
        "CSF1R-dependent macrophage maintenance or function",
        "CSF1R surface protein and ligand-stimulated phospho-CSF1R in tumor and nonmalignant macrophages; distinguish resident and recruited phenotypes",
        "Compare pexidartinib with vimseltinib or an extracellular CSF1R antibody; assay phospho-CSF1R, macrophage survival and CD8-mediated tumor killing",
        "Receptor-specific perturbation and an orthogonal drug; separate macrophage depletion from altered suppressive activity; test KIT/FLT3 confounding",
        "Reduced macrophage numbers alone or equal loss of normal resident macrophages; no improved T-cell function",
    ),
    "TNFRSF4": (
        "OX40 agonism in a Treg-enriched state; beneficial direction remains unknown",
        "Surface OX40 on FOXP3-positive Tregs and conventional activated CD4/CD8 cells in matched tissues",
        "Ivuxolimab agonism in APC/T-cell/tumor coculture with appropriate receptor clustering; measure conventional T-cell proliferation/killing and Treg suppression separately",
        "Isotype and Fc-context controls; evaluate sorted Treg and effector compartments separately",
        "Expanded suppressive Tregs or cytokine changes without better tumor killing; agonism must not be described as blockade",
    ),
    "CTLA4": (
        "Established checkpoint benchmark in Treg-enriched states",
        "CTLA4 surface/intracellular protein and APC CD80/CD86; quantify conventional activated T cells and Tregs",
        "Ipilimumab benchmark in an APC-containing autologous coculture; measure tumor killing, T-cell proliferation and Treg survival",
        "Isotype control and Fc-receptor context; compare with PD-1 blockade; do not substitute abatacept",
        "Apparent benefit driven only by generalized cell loss or cytokine release",
    ),
    "PDCD1": (
        "Established PD-1 checkpoint benchmark",
        "PD-1 and PD-L1 protein and antigen responsiveness in tumor-infiltrating CD8 cells",
        "Pembrolizumab or nivolumab comparator in antigen-matched tumor/T-cell coculture; measure antigen-dependent killing and proliferation",
        "Isotype and antigen-negative target controls; track viability and independent donor responses",
        "No antigen-dependent functional improvement despite target occupancy",
    ),
    "IDO1": (
        "Tryptophan catabolism in mixed mature-DC states",
        "IDO1 protein in LAMP3-positive DC subsets; measure kynurenine/tryptophan and catalytic activity",
        "Epacadostat mechanistic comparator with target engagement and T-cell proliferation/killing endpoints",
        "Orthogonal IDO1 perturbation and metabolite measurements; preserve the negative ECHO-301 clinical context",
        "RNA enrichment without catalytic activity, or enzyme inhibition without immune functional recovery",
    ),
    "TIGIT": (
        "TIGIT/PVR checkpoint hypothesis with negative NSCLC trial evidence",
        "TIGIT, PVR and competing CD226 protein; resolve Treg versus effector expression",
        "Tiragolumab mechanistic comparator in a PVR-positive APC/tumor coculture",
        "Isotype, CD226 context and PD-1 benchmark; include target occupancy and donor-level killing",
        "No functional improvement; expression alone does not override SKYSCRAPER-01",
    ),
    "CCR2": (
        "CCL2-dependent monocyte recruitment",
        "CCR2 protein on monocytes and CCL2 protein in source populations",
        "PF-04136309 perturbation in CCL2-driven migration and subsequent macrophage/T-cell/tumor coculture",
        "Ligand-neutralization or receptor-specific perturbation; track normal monocyte trafficking and viability",
        "Suppressed recruitment without improved tumor killing, or impaired beneficial recruitment",
    ),
    "CCR5": (
        "CCR5-dependent trafficking in GZMK-positive CD8 cells; blockade may help or harm immune function",
        "CCR5 surface protein on CD8, CD4 and Treg populations; measure CCL3/CCL4/CCL5 protein in candidate sender populations",
        "Maraviroc perturbation of chemokine-driven migration, followed by an antigen-matched tumor/T-cell coculture; quantify retained tumor entry and killing",
        "Vehicle, chemokine-free and CCR5-specific perturbation controls; analyze effector CD8 and Treg migration separately; count viable cells independently",
        "Loss of beneficial CD8 recruitment or killing despite target engagement; higher tumor CD8 expression alone is not a rationale for blockade",
    ),
    "CCR4": (
        "CCR4-directed depletion rather than simple chemokine blockade",
        "Surface CCR4 in Tregs and conventional T cells; quantify CCL17/CCL22 protein",
        "Mogamulizumab in Fc-effector-containing coculture; count depleted populations and measure surviving CD8 function",
        "Fc/isotype control and parallel effector T-cell survival assessment",
        "Equivalent or greater depletion of useful effector cells; no functional gain",
    ),
    "LAG3": (
        "LAG3 checkpoint hypothesis in resident cytotoxic T cells",
        "LAG3 surface protein with PD-1 and antigen-responsive CD8 phenotype",
        "Relatlimab with and without PD-1 benchmark in autologous tumor/T-cell coculture",
        "Isotype and antigen-negative controls; function and viability as distinct endpoints",
        "Checkpoint RNA without surface protein or reversible functional impairment",
    ),
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT / "configs/drug_target_extension_v1.json").read_text())
    assert json.loads((NORMAL / "verification.json").read_text())["checks_passed"]
    drugs = pd.read_csv(
        ROOT / "results/biology/drug_mapping_v2/verified_direct_drug_target_map.csv"
    )
    genes = pd.read_csv(ROOT / "results/biology/target_priorities_v1/all_gene_priorities.csv")
    genes = genes[genes.gene_symbol.isin(drugs.target_gene)].copy()
    ann = pd.read_csv(
        ROOT / "results/biology/final_review_v1/state_annotations_reviewed.csv"
    ).set_index(["method", "state"])
    normal = pd.read_csv(NORMAL / "paired_celltype_summary.csv.gz").set_index(
        ["study", "cell_type_major", "gene_symbol"]
    )
    # Normal expression across all annotated populations, including unpaired donors,
    # is descriptive safety context and never substituted for a paired contrast.
    ng = pd.read_csv(NORMAL / "donor_celltype_expression_groups.csv", index_col=0)
    feature = pd.Index(pd.read_csv(NORMAL / "genes.csv").gene_symbol)
    with np.load(NORMAL / "donor_celltype_expression.npz") as f:
        normal_mean = f["mean_log1p_cp10k"]
        normal_detection = f["detection_fraction"]
    compartment_rows = []
    normal_valid = ng[
        ng.origin.eq("normal_adjacent") & ng.cells.ge(5) & ~ng.cell_type_major.eq("Tumor cells")
    ]
    for (study, ct), part in normal_valid.groupby(["study", "cell_type_major"], observed=True):
        for gene in sorted(set(drugs.target_gene)):
            gi = feature.get_loc(gene)
            ix = part.index.to_numpy(dtype=int)
            compartment_rows.append(
                {
                    "study": study,
                    "cell_type_major": ct,
                    "gene_symbol": gene,
                    "donors": len(ix),
                    "median_log_expression": np.median(normal_mean[ix, gi]),
                    "median_detection": np.median(normal_detection[ix, gi]),
                }
            )
    compartments = pd.DataFrame(compartment_rows)
    compartments.to_csv(OUT / "normal_lung_compartment_expression.csv", index=False)
    highest = (
        compartments.sort_values(["median_log_expression", "donors"], ascending=[False, False])
        .drop_duplicates("gene_symbol")
        .set_index("gene_symbol")
    )
    contrasts = pd.read_csv(NORMAL / "paired_donor_contrasts.csv.gz")
    contrasts = contrasts[contrasts.gene_symbol.isin(drugs.target_gene)]
    evidence = []
    sensitivity_rows = []
    for r in genes.to_dict("records"):
        a = ann.loc[(r["method"], r["discovery_selected_state"])]
        ct = a.atlas_majority_label
        r.update(
            normal_comparator_cell_type=ct,
            comparator_majority_fraction=a.atlas_majority_fraction,
            comparator_annotation_note=a.review_notes,
            reviewed_annotation=a.reviewed_annotation,
        )
        hn = highest.loc[r["gene_symbol"]]
        r.update(
            highest_normal_expression_cell_type=hn.cell_type_major,
            highest_normal_expression_study=hn.study,
            highest_normal_expression=hn.median_log_expression,
            highest_normal_detection=hn.median_detection,
            highest_normal_expression_donors=int(hn.donors),
        )
        components = []
        cohorts = 0
        positive = 0
        for study, prefix in STUDIES.items():
            n = 0
            effect = fraction = np.nan
            if ct != "Tumor cells" and (study, ct, r["gene_symbol"]) in normal.index:
                nr = normal.loc[(study, ct, r["gene_symbol"])]
                n = int(nr.paired_donors)
                effect = nr.median_difference
                fraction = nr.positive_donor_fraction
                for key in [
                    "paired_donors",
                    "median_difference",
                    "positive_donor_fraction",
                    "tumor_median_log_expression",
                    "normal_median_log_expression",
                    "tumor_median_detection",
                    "normal_median_detection",
                ]:
                    r[prefix + "_normal_" + key] = nr[key]
            else:
                for key in [
                    "paired_donors",
                    "median_difference",
                    "positive_donor_fraction",
                    "tumor_median_log_expression",
                    "normal_median_log_expression",
                    "tumor_median_detection",
                    "normal_median_detection",
                ]:
                    r[prefix + "_normal_" + key] = 0 if key == "paired_donors" else np.nan
            components.append(support(effect, fraction, n))
            cohorts += int(n > 0)
            positive += int(n > 0 and effect > 0)
            d = contrasts[
                contrasts.study.eq(study)
                & contrasts.cell_type_major.eq(ct)
                & contrasts.gene_symbol.eq(r["gene_symbol"])
            ]
            values = d.difference.to_numpy() if ct != "Tumor cells" else np.array([])
            lo, hi, loo_min, loo_max = bootstrap(values)
            r[prefix + "_normal_bootstrap_low"] = lo
            r[prefix + "_normal_bootstrap_high"] = hi
            r[prefix + "_normal_leave_one_out_min"] = loo_min
            r[prefix + "_normal_leave_one_out_max"] = loo_max
            # Stage-IV Laughney sensitivity: use only already documented early-stage donors.
            if prefix == "laughney":
                early = d[~d.donor_id.eq("Laughney_Massague_2020_LX675")]
                r["laughney_early_normal_pairs"] = len(early) if ct != "Tumor cells" else 0
                r["laughney_early_normal_median_difference"] = (
                    early.difference.median() if ct != "Tumor cells" else np.nan
                )
        r["normal_expression_component"] = np.mean(components)
        r["normal_cohorts_with_pairs"] = cohorts
        r["normal_cohorts_positive_median"] = positive
        r["normal_scope"] = (
            "Matched nonmalignant lung from cancer patients; not healthy-donor or systemic safety"
        )
        r["comparison_limit"] = (
            "No normal tumor-cell counterpart"
            if ct == "Tumor cells"
            else (
                "Mixed discovery state: majority atlas type is an approximate comparator; inspect all cell-type contrasts"
                if a.atlas_majority_fraction < 0.7
                else "Atlas cell-type comparison; does not assert an identical tumor and normal state"
            )
        )
        r["normal_augmented_score"] = (
            0.8 * r["transcript_followup_score"] + 20 * r["normal_expression_component"]
        )
        evidence.append(r)
    evidence = pd.DataFrame(evidence)
    evidence.to_csv(OUT / "target_normal_evidence_by_method.csv", index=False)
    ranked = evidence.merge(
        drugs, left_on="gene_symbol", right_on="target_gene", how="inner", validate="many_to_many"
    )
    ranked["clinical_penalty"] = (
        ranked.negative_clinical_evidence.astype(int)
        * cfg["ranking"]["negative_clinical_evidence_adjustment"]
    )
    ranked["followup_score"] = ranked.normal_augmented_score - ranked.clinical_penalty
    ranked = ranked.sort_values(
        ["method", "followup_score", "gene_symbol", "drug"], ascending=[True, False, True, True]
    )
    ranked["rank_within_method"] = (
        ranked.groupby("method").followup_score.rank(method="min", ascending=False).astype(int)
    )
    ranked.to_csv(OUT / "ranked_drug_target_pairs.csv", index=False)
    consensus = (
        ranked.groupby(["gene_symbol", "drug"], sort=False)
        .agg(
            followup_score=("followup_score", "mean"),
            method_score_min=("followup_score", "min"),
            method_score_max=("followup_score", "max"),
            transcript_score=("transcript_followup_score", "mean"),
            normal_component=("normal_expression_component", "mean"),
            clinical_penalty=("clinical_penalty", "first"),
            negative_clinical_evidence=("negative_clinical_evidence", "first"),
            action=("action", "first"),
            modality=("modality", "first"),
            source_url=("source_url", "first"),
            clinical_note=("clinical_note", "first"),
            clinical_source_url=("clinical_source_url", "first"),
            mechanism_notes=("mechanism_notes", "first"),
        )
        .reset_index()
    )
    for nw in cfg["ranking"]["sensitivity_normal_weights"]:
        for penalty in cfg["ranking"]["sensitivity_clinical_penalties"]:
            s = consensus[["gene_symbol", "drug"]].copy()
            s["score"] = (
                (1 - nw / 100) * consensus.transcript_score
                + nw * consensus.normal_component
                - penalty * consensus.negative_clinical_evidence.astype(int)
            )
            s = s.sort_values(["score", "gene_symbol", "drug"], ascending=[False, True, True])
            s["pair_rank"] = s.score.rank(method="min", ascending=False).astype(int)
            s["normal_weight"] = nw
            s["clinical_penalty"] = penalty
            sensitivity_rows.append(s)
    sensitivity = pd.concat(sensitivity_rows, ignore_index=True)
    sensitivity.to_csv(OUT / "ranking_weight_sensitivity.csv", index=False)
    range_table = (
        sensitivity.groupby(["gene_symbol", "drug"])
        .pair_rank.agg(sensitivity_best_rank="min", sensitivity_worst_rank="max")
        .reset_index()
    )
    consensus = consensus.merge(range_table, on=["gene_symbol", "drug"]).sort_values(
        ["followup_score", "gene_symbol", "drug"], ascending=[False, True, True]
    )
    consensus["consensus_pair_rank"] = consensus.followup_score.rank(
        method="min", ascending=False
    ).astype(int)
    consensus.to_csv(OUT / "consensus_drug_ranking.csv", index=False)
    # Pick one representative per target; equivalent drug scores do not rank binding potency.
    preferences = {
        "CXCR4": "Plerixafor",
        "CSF1R": "Vimseltinib",
        "CTLA4": "Ipilimumab",
        "PDCD1": "Pembrolizumab",
        "CD274": "Atezolizumab",
    }
    representatives = []
    for gene, sub in consensus.groupby("gene_symbol", sort=False):
        preferred = preferences.get(gene)
        representatives.append(
            sub[sub.drug.eq(preferred)].iloc[0] if preferred in set(sub.drug) else sub.iloc[0]
        )
    representatives = pd.DataFrame(representatives).sort_values("followup_score", ascending=False)
    representatives["target_rank"] = np.arange(1, len(representatives) + 1)
    representatives.to_csv(OUT / "consensus_target_ranking.csv", index=False)
    follow = (
        representatives[
            ~representatives.gene_symbol.isin(cfg["benchmark_targets"])
            & ~representatives.negative_clinical_evidence
        ]
        .head(3)
        .copy()
    )
    follow["role"] = "Experimental hypothesis priority"
    benchmark = representatives[representatives.gene_symbol.isin(["CTLA4", "PDCD1"])].copy()
    benchmark["role"] = "Established-mechanism benchmark"
    shortlist = pd.concat([follow, benchmark], ignore_index=True)
    geno = evidence[evidence.method.eq("scanorama_genorefine")]
    shortlist = shortlist.merge(
        geno, on="gene_symbol", suffixes=("", "_geno"), validate="one_to_one"
    )
    shortlist["interpretation_note"] = shortlist.gene_symbol.map(
        {
            "CXCR4": "Positive pDC tumor-normal medians in Kim and He; Laughney has one pair and a negative median. Broad normal immune expression; not pDC-specific.",
            "TNFRSF4": "Treg tumor-normal effects are near zero in Kim and He. Agonism may stimulate Tregs as well as effector cells; direction unresolved.",
            "CCR5": "Positive CD8 tumor-normal median in all three cohorts; blockade could impair beneficial CD8 trafficking.",
            "CTLA4": "Not consistently higher in tumor Tregs; established-mechanism benchmark rather than tumor-specific target.",
            "PDCD1": "Positive CD8 tumor-normal median in all three cohorts; established-mechanism benchmark, not a novel target.",
        }
    ).fillna("Review mechanism and matched normal expression before functional prioritization")
    experimental = []
    for r in shortlist.itertuples():
        default = (
            f"{r.gene_symbol} target-dependent immune/tumor effect",
            "Verify cell-surface or intracellular target protein in matched tumor/normal populations",
            "Measure target engagement and autologous tumor/immune coculture function",
            "Orthogonal perturbation, vehicle/isotype controls, and independent viability measurement",
            "Target engagement without improved tumor killing or selective functional change",
        )
        hypothesis, protein, perturb, controls, falsify = EXPERIMENTS.get(r.gene_symbol, default)
        experimental.append(
            {
                "gene_symbol": r.gene_symbol,
                "drug": r.drug,
                "role": r.role,
                "hypothesis": hypothesis,
                "protein_confirmation": protein,
                "functional_test": perturb,
                "controls": controls,
                "result_against_hypothesis": falsify,
                "replicate_unit": "Independent donor; technical wells nested within donor",
                "design": "Paired randomized conditions within donor; blinded readout; prespecify primary functional endpoint and viability endpoint; dose range from target-engagement pilot, not transcript score",
                "power": "Use pilot donor-level variance for sample-size planning; these expression data do not establish experimental power",
            }
        )
    experiments = pd.DataFrame(experimental)
    experiments.to_csv(OUT / "experimental_validation_plan.csv", index=False)
    shortlist = shortlist.merge(
        experiments[["gene_symbol", "hypothesis", "functional_test", "result_against_hypothesis"]],
        on="gene_symbol",
    )
    shortlist.to_csv(OUT / "five_target_evidence_table.csv", index=False)
    structures = pd.DataFrame(
        cfg["structures"],
        columns=[
            "target_gene",
            "drug",
            "pdb_id",
            "experimental_method",
            "resolution_angstrom",
            "source_url",
            "preparation_note",
        ],
    )
    structures["coordinate_download_url"] = (
        "https://files.rcsb.org/download/" + structures.pdb_id + ".cif"
    )
    structures["verified_ligand_component_id"] = structures.pdb_id.map(
        {"8ZPN": "VH6", "8ZPM": "A1D8L", "4R7H": "P31", "4MBS": "MRV"}
    ).fillna("Not recorded; antibody chains or ligand identity require coordinate-level review")
    structures["status"] = (
        "Experimental complex identified and source-reviewed; coordinates/prepared receptor not generated in this stage"
    )
    structures["docking_status"] = "Not run; no docking score or predicted affinity reported"
    structures.to_csv(OUT / "experimental_structure_manifest.csv", index=False)
    pathways = []
    for r in shortlist.itertuples():
        match = structures[structures.target_gene.eq(r.gene_symbol) & structures.drug.eq(r.drug)]
        pathways.append(
            {
                "gene_symbol": r.gene_symbol,
                "drug": r.drug,
                "modality": r.modality,
                "structural_route": ";".join(match.pdb_id)
                if len(match)
                else "Antibody interface/epitope evidence review; small-molecule docking not applicable"
                if r.modality != "small molecule"
                else "No cognate complex selected in current structural audit",
                "next_structural_validation": (
                    "Review construct sequence, mutations, missing residues, ligand density and protonation; redock cognate ligand before prospective scoring"
                    if r.modality == "small molecule"
                    else "Review cognate antibody interface and steric overlap; verify protein occupancy and biological function"
                )
                if len(match)
                else "Protein target occupancy and functional assay",
                "status": "Follow-up prepared; not an executed binding experiment",
            }
        )
    pd.DataFrame(pathways).to_csv(OUT / "shortlist_structural_routes.csv", index=False)
    make_figure(shortlist)
    # Check earlier evidence files before constructing the final follow-up manifest.
    preserved = json.loads(
        (
            ROOT / "results/discovery/exploratory_priorities_v2/preserved_artifact_checksums.json"
        ).read_text()
    )
    for r in pd.read_csv(
        ROOT / "results/biology/final_review_v1/artifact_manifest.csv"
    ).itertuples():
        preserved[r.path] = r.sha256
    for path, digest in preserved.items():
        assert base.sha(ROOT / path) == digest, path
    # Independent checks on ranking and paired contrast uncertainty.
    np.testing.assert_allclose(
        ranked.followup_score,
        0.8 * ranked.transcript_followup_score
        + 20 * ranked.normal_expression_component
        - ranked.clinical_penalty,
    )
    assert len(ranked) == 2 * len(drugs) and len(shortlist) == 5 and shortlist.gene_symbol.is_unique
    assert (
        len(contrasts) > 0
        and not contrasts.duplicated(["study", "cell_type_major", "donor_id", "gene_symbol"]).any()
    )
    assert (
        evidence.loc[
            evidence.normal_comparator_cell_type.eq("Tumor cells"), "normal_cohorts_with_pairs"
        ]
        .eq(0)
        .all()
    )
    result = {
        "checks_passed": True,
        "drug_target_pairs": len(consensus),
        "targets": len(representatives),
        "shortlist": shortlist.gene_symbol.tolist(),
        "experimental_priorities": follow.gene_symbol.tolist(),
        "benchmark_targets": benchmark.gene_symbol.tolist(),
        "old_artifacts_unchanged": len(preserved),
        "ranking_weight_scenarios": len(sensitivity_rows),
        "bootstrap_replicates": 2000,
        "normal_comparison": "Paired matching atlas cell types; no normal classifier fitting",
        "clinical_efficacy_tested": False,
        "docking_executed": False,
        "wet_lab_executed": False,
        "scope": "Computational tumor/nonmalignant-lung analysis, curated mappings, exploratory shortlist, structural audit and experimental plan completed",
    }
    (OUT / "verification.json").write_text(json.dumps(result, indent=2))
    report(shortlist, experiments, representatives, cfg, result)
    manifest = []
    paths = (
        list(OUT.glob("*"))
        + list(NORMAL.glob("*"))
        + list((ROOT / "results/biology/drug_mapping_v2").glob("*"))
    )
    paths += [ROOT / "configs/drug_target_extension_v1.json"] + [
        ROOT / "scripts" / f
        for f in [
            "20_normal_lung_specificity.py",
            "21_curate_drug_targets.py",
            "22_finalize_drug_shortlist.py",
        ]
    ]
    paths += [ROOT / "README.md"]
    paths += [ROOT / "docs/drug_target_followup_v2.md", ROOT / "docs/drug_target_followup_v2.html"]
    for p in paths:
        if p.is_file() and p.name != "artifact_manifest.csv":
            manifest.append(
                {"path": str(p.relative_to(ROOT)), "bytes": p.stat().st_size, "sha256": base.sha(p)}
            )
    pd.DataFrame(manifest).to_csv(OUT / "artifact_manifest.csv", index=False)
    print(json.dumps(result, indent=2), flush=True)


def make_figure(table):
    fig, ax = plt.subplots(figsize=(11, 5.4))
    colors = ["#235d8c", "#d58122", "#398567"]
    for offset, (study, prefix) in enumerate(STUDIES.items()):
        y = np.arange(len(table)) + (offset - 1) * 0.23
        effect = table[prefix + "_normal_median_difference"].to_numpy(dtype=float)
        lo = table[prefix + "_normal_bootstrap_low"].to_numpy(dtype=float)
        hi = table[prefix + "_normal_bootstrap_high"].to_numpy(dtype=float)
        for i in range(len(table)):
            if np.isfinite(lo[i]):
                ax.plot([lo[i], hi[i]], [y[i], y[i]], color=colors[offset], lw=1)
            if np.isfinite(effect[i]):
                ax.scatter(
                    effect[i], y[i], s=32, color=colors[offset], label=prefix if i == 0 else None
                )
                ax.annotate(
                    "n=" + str(int(table.iloc[i][prefix + "_normal_paired_donors"])),
                    (effect[i], y[i]),
                    xytext=(4, 4),
                    textcoords="offset points",
                    fontsize=7,
                )
    ax.axvline(0, color="gray", lw=0.8)
    ax.set_yticks(
        np.arange(len(table)),
        [f"{r.gene_symbol} | {r.normal_comparator_cell_type}" for r in table.itertuples()],
        fontsize=9,
    )
    ax.invert_yaxis()
    ax.set_xlabel("Paired donor median: tumor minus nonmalignant lung, log2(1+CPM)")
    ax.set_title(
        "Shortlist: expression within matching atlas cell types\nDonor bootstrap intervals; post hoc, unadjusted for target selection",
        fontsize=11,
    )
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(OUT / "shortlist_tumor_normal.png", dpi=170)
    plt.close(fig)


def report(shortlist, experiments, ranking, cfg, result):
    coverage = pd.read_csv(NORMAL / "cohort_coverage.csv")
    audit = json.loads((ROOT / "results/biology/drug_mapping_v2/verification.json").read_text())
    lines = [
        "# Lung drug-target follow-up v2",
        "",
        "Completed computational follow-up: paired tumor/nonmalignant-lung analysis, direct drug-target curation, exploratory reranking, and structural/experimental preparation. No drug-response experiment or docking calculation was performed.",
        "",
        "## Tumor and nonmalignant lung",
        "",
        coverage.to_markdown(index=False),
        "",
        "Kim comparisons use the original full-gene UMI matrix for mitochondrial/basic QC and a shared 16,677-gene normalization denominator. All 1,068 feature genes are compared descriptively within matching atlas cell types, using donors as paired units. Laughney and He/Fan use provisional atlas counts. These tissues come from cancer patients, not healthy volunteers. Normal lymph nodes and metastases are excluded. Unpaired donors remain in descriptive expression inventories but never enter paired contrasts.",
        "",
        "The analysis remains LUAD-specific. He/Fan is an EGFR-mutant cohort with treatment timing unresolved; it stays separate. The Laughney early-stage sensitivity excludes LX675, the stage-IV donor. These small cohorts do not establish stage-specific, lobar or pan-lung-cancer efficacy.",
        "",
        "Five cells in each donor/tissue/cell-type group are required only to define a contrast. One- and two-donor contrasts remain visible. Missing cell types are missing, not zero expression. Tumor-labelled cells have no equivalent normal category. Atlas selection and absent fresh doublet QC remain limitations; external mitochondrial QC remains unresolved.",
        "",
        "## Drug mapping audit",
        "",
        f"The panel expanded from 15 to {audit['verified_direct_pairs']} verified direct pairs across {audit['verified_targets']} genes. All 564 historical records were triaged; this is not a claim that every association was individually verified.",
        "",
        pd.DataFrame(
            list(audit["legacy_status_counts"].items()), columns=["Status", "Rows"]
        ).to_markdown(index=False),
        "",
        "Confirmed corrections: durvalumab binds PD-L1/CD274 rather than PD-1; atezolizumab binds CD274 rather than CTLA4 or HLA-DRA; abatacept uses CTLA4-Fc to bind CD80/CD86 and suppress costimulation. Unverified historical associations do not enter the ranking. The full 1,068-gene ranking remains available; absence from the 21-gene curated panel is not proof of being undruggable.",
        "",
        "## Five-target evidence table",
        "",
        "Three experimental hypotheses plus CTLA4 and PDCD1 benchmarks were selected using the stated rule. The shortlist is an experimental planning aid, not five newly validated targets. Representatives of the same target are not ranked by predicted binding potency.",
        "",
    ]
    for r in shortlist.itertuples():
        lines += [
            f"### {r.gene_symbol} — {r.drug} ({r.role})",
            "",
            f"Selected GenoRefine state: {r.discovery_selected_state}; {r.reviewed_annotation}. Matched normal comparator: {r.normal_comparator_cell_type} (majority fraction {r.comparator_majority_fraction:.1%}). {r.comparison_limit}.",
            "",
            f"Combined follow-up score: {r.followup_score:.2f}; pair rank spans {int(r.sensitivity_best_rank)}–{int(r.sensitivity_worst_rank)} across the six weight/clinical-penalty scenarios. Scores are heuristic, not probabilities.",
            "",
            f"Interpretation: {r.interpretation_note}",
            "",
            "| Cohort | Paired donors | Median tumor − normal | Positive-donor fraction |",
            "|---|---:|---:|---:|",
        ]
        for prefix in STUDIES.values():
            n = getattr(r, prefix + "_normal_paired_donors")
            e = getattr(r, prefix + "_normal_median_difference")
            p = getattr(r, prefix + "_normal_positive_donor_fraction")
            lines.append(
                f"| {prefix} | {int(n)} | {e:.3f} | {p:.2f} |"
                if n
                else f"| {prefix} | 0 | unavailable | unavailable |"
            )
        ex = experiments.set_index("gene_symbol").loc[r.gene_symbol]
        lines += [
            "",
            f"Hypothesis: {ex.hypothesis}.",
            "",
            f"Protein confirmation: {ex.protein_confirmation}.",
            "",
            f"Functional test: {ex.functional_test}.",
            "",
            f"Controls: {ex.controls}.",
            "",
            f"Evidence against the hypothesis: {ex.result_against_hypothesis}.",
            "",
            f"Highest observed normal-population mean log1p(CP10K): {r.highest_normal_expression:.3f} in {r.highest_normal_expression_cell_type} ({r.highest_normal_expression_study}; {int(r.highest_normal_expression_donors)} donors). This descriptive maximum is not a toxicity measurement.",
            "",
            f"Mechanism source: {r.source_url}",
            "",
        ]
    lines += [
        "## Ranking and robustness",
        "",
        "Per-method score = 0.8 × previous transcript follow-up score + 20 × normal-expression component − 10 when the specific drug has the documented negative clinical evidence. The normal component is the mean of three cohort-specific positive effect/direction/donor-count summaries; unavailable comparisons add no positive support. The previous score already includes method agreement and non-anchor external descriptive expression. Drug-pair consensus averages the two methods, which share cells and are not independent biological replications.",
        "",
        "The normal component is max(median paired difference,0)/(1+max(difference,0)) × positive-donor fraction × n/(n+3). It measures relative expression support, not a safe therapeutic window. Absolute normal expression and detection are retained. Normal weights 10/20/30 and clinical penalties 0/10 produce six sensitivity rankings. Donor bootstrap intervals and leave-one-donor-out medians are reported; intervals do not account for post hoc target selection. Laughney sensitivity excludes the documented stage-IV donor.",
        "",
        "Mixed states use their preexisting majority atlas label as a fixed approximate comparator, not whichever normal population produces the largest contrast. In particular, IDO1 in the mixed mature-DC state needs review of the full cDC1/cDC2/mature-DC tables.",
        "",
        ranking[
            [
                "target_rank",
                "gene_symbol",
                "drug",
                "followup_score",
                "normal_component",
                "clinical_penalty",
            ]
        ].to_markdown(index=False, floatfmt=".3f"),
        "",
        "## Clinical counterevidence",
        "",
    ]
    for drug, gene, note, url in cfg["clinical_counterevidence"]:
        lines += [f"- {gene} / {drug}: {note}. Source: {url}"]
    lines += [
        "",
        "## Structural preparation",
        "",
        pd.DataFrame(
            cfg["structures"],
            columns=[
                "Target",
                "Drug",
                "PDB",
                "Method",
                "Resolution A",
                "Source",
                "Preparation note",
            ],
        ).to_markdown(index=False),
        "",
        "These are source-verified cognate experimental complexes. Coordinate download URLs and construct caveats are recorded in experimental_structure_manifest.csv. No receptor preparation, redocking, affinity prediction, ADMET simulation or new docking result is claimed. For a future small-molecule run: validate construct/sequence and missing residues, inspect ligand density, select protonation and waters, redock the cognate ligand, report symmetry-aware heavy-atom pose RMSD, then assess multiple seeds and receptor conformations. Scores across different targets are not comparable evidence of efficacy. Antibodies require epitope/interface and functional evidence rather than this small-molecule workflow.",
        "",
        "## Experimental design",
        "",
        "Use independently sampled donors with matched randomized conditions, blind the primary functional readout, and treat technical wells as nested replicates. Prespecify tumor killing or antigen-dependent T-cell function separately from cell survival, target occupancy and cytokine release. Establish an engagement-versus-viability dose range in a pilot and use donor-level variability for sample-size planning. No human dose or treatment recommendation is derived.",
        "",
        "## Completed and remaining",
        "",
        f"Completed: original-count matched-lung comparison, {audit['verified_direct_pairs']} direct pairs, all 564 historical records triaged, six ranking sensitivities, donor bootstrap/leave-one-out checks, five-target evidence table, {len(cfg['structures'])} experimental structure records and target-specific experimental plans. {result['old_artifacts_unchanged']} earlier artifacts were checksum-verified unchanged.",
        "",
        "Remaining: unresolved historical direct-binding associations; source equivalence/fresh external QC; independent healthy-donor and systemic specificity; protein/spatial confirmation; actual perturbation and drug-response experiments. Docking can be run after coordinate preparation if it answers a specific binding question. The previous frozen replication result remains zero candidates meeting all original criteria; this post hoc follow-up does not change it.",
        "",
        "Reproduce: run scripts/20_normal_lung_specificity.py once for its versioned output, then scripts/21_curate_drug_targets.py and scripts/22_finalize_drug_shortlist.py. The resume runner skips completed stage 20.",
        "",
        "Source for discovery tumor/distant-normal sample design: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907",
        "",
    ]
    text = "\n".join(lines)
    (ROOT / "docs/drug_target_followup_v2.md").write_text(text, encoding="utf-8")
    # Standalone report with a compact table and full, escaped text appendix.
    display = shortlist[
        ["gene_symbol", "drug", "role", "normal_comparator_cell_type", "followup_score"]
    ].copy()
    picture = base64.b64encode((OUT / "shortlist_tumor_normal.png").read_bytes()).decode()
    page = '<!doctype html><html><head><meta charset="utf-8"><title>Lung drug-target follow-up</title><style>body{font:16px system-ui;max-width:1150px;margin:40px auto;padding:0 24px;color:#182d39}table{border-collapse:collapse;font-size:14px;width:100%}th,td{border:1px solid #cbd6dd;padding:9px;text-align:left}th{background:#edf3f6}img{width:100%}pre{white-space:pre-wrap;font:14px/1.65 system-ui}h1{color:#235d8c}.note{background:#edf3f6;padding:18px}</style></head><body>'
    page += '<h1>Lung drug-target follow-up</h1><p class="note">Computational analysis and follow-up preparation completed. Experimental priorities are hypotheses; no drug efficacy or docking result has been established.</p>'
    page += (
        display.to_html(index=False, float_format=lambda x: f"{x:.2f}", escape=True)
        + f'<img alt="Donor-paired tumor versus nonmalignant lung target expression" src="data:image/png;base64,{picture}">'
    )
    page += (
        "<h2>Complete methods, evidence and experimental plan</h2>"
        + markdown.markdown(text, extensions=["tables"])
        + "</body></html>"
    )
    (ROOT / "docs/drug_target_followup_v2.html").write_text(page, encoding="utf-8")


if __name__ == "__main__":
    main()
