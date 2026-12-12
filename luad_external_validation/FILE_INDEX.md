# Code file index

Code author: Alexander Rahman.
Each Python module and shell script includes its purpose in the file header.
See the [reviewer guide](README.md#paper-to-code-map) for paper items and input tables.

Stage 1 reuses the original analysis files. Start with its [run guide](stage_01_cell_state_mapping/README.md).

## Stage 2. T-cell signaling and external donor analysis

- [`00_verify_baseline.py`](stage_02_tcell_signaling/00_verify_baseline.py) — Check the archived discovery-call and donor-recurrence handoff against study totals.
- [`01_collect_baseline_inputs.py`](stage_02_tcell_signaling/01_collect_baseline_inputs.py) — Prepare the discovery and cohort-recurrence handoff from regenerated baseline outputs.
- [`10_freeze_candidate_manifest.py`](stage_02_tcell_signaling/10_freeze_candidate_manifest.py) — Collapse exploratory CellPhoneDB calls to a fixed list of directional candidates and resolve complex subunits.
- [`20_score_donor_candidates.py`](stage_02_tcell_signaling/20_score_donor_candidates.py) — Score expression co-detection and pseudobulk abundance for each candidate and donor in ten prepared cohorts.
- [`30_meta_and_loco.py`](stage_02_tcell_signaling/30_meta_and_loco.py) — Fit beta-binomial recurrence models and rank eligible pairs on matched donors, including cohort-omission checks.
- [`40_specificity_controls.py`](stage_02_tcell_signaling/40_specificity_controls.py) — Evaluate expression-matched reference pairs and within-cohort donor shuffles for the focal axes.
- [`50_liana_consensus.py`](stage_02_tcell_signaling/50_liana_consensus.py) — Run LIANA+ per donor and summarize the within-donor magnitude and specificity placements for the focal axes.
- [`60_extract_spatial_cosmx.py`](stage_02_tcell_signaling/60_extract_spatial_cosmx.py) — Extract focal counts, cell types, niches and coordinates for the published seven CosMx LUAD sections.
- [`60_compare_spatial.py`](stage_02_tcell_signaling/60_compare_spatial.py) — Apply the local receptor-label null used for spatial proximity and comparator analyses.
- [`60_extract_qiao_spatial.py`](stage_02_tcell_signaling/60_extract_qiao_spatial.py) — Extract focal counts and marker-based cell labels from GSE287472.
- [`61_fetch_10x_members.py`](stage_02_tcell_signaling/61_fetch_10x_members.py) — Retrieve only the documented cell-level members of the public 10x LUAD Xenium archive.
- [`61_extract_xenium_spatial.py`](stage_02_tcell_signaling/61_extract_xenium_spatial.py) — Convert public Xenium matrices and centroids to the common spatial schema.
- [`61_expand_spatial.py`](stage_02_tcell_signaling/61_expand_spatial.py) — Calculate region, donor, platform and pooled spatial effects across the four public sources.
- [`61_summarize_spatial_compartments.py`](stage_02_tcell_signaling/61_summarize_spatial_compartments.py) — Reproduce the paired T-cell compartment fractions and median-section map in Figure S6.
- [`70_compare_clinical.py`](stage_02_tcell_signaling/70_compare_clinical.py) — Fit composition-adjusted response and survival models for the two bulk expression scores.
- [`70_prepare_gse161537.py`](stage_02_tcell_signaling/70_prepare_gse161537.py) — Retrieve GSE161537 series data and prepare the 55 histology-confirmed LUAD patients for clinical modeling.
- [`70_prepare_su2c.py`](stage_02_tcell_signaling/70_prepare_su2c.py) — Read relevant members of the SU2C-MARK source archive and prepare the lung adenocarcinoma subset.

## Stage 3. Target prioritization and drug matching

- [`80_match_drugs.py`](stage_03_drug_matching/80_match_drugs.py) — Cross-reference source-curated candidate agents with the four focal genes in the pinned DGIdb interaction release.
- [`80_rank_targets.py`](stage_03_drug_matching/80_rank_targets.py) — Rank the two focal communication hypotheses by LIANA+ specificity and summarize the supporting recurrence and clinical evidence.

## Stage 4. Structural evaluation

- [`90_evaluate_mavorixafor.py`](stage_04_structural_evaluation/90_evaluate_mavorixafor.py) — Evaluate symmetry-corrected heavy-atom RMSD in the fixed 8ZPM receptor frame.
- [`90_run_mavorixafor.py`](stage_04_structural_evaluation/90_run_mavorixafor.py) — Rerun the frozen 8ZPM protocol and three additional seeds in a new output folder.
- [`91_evaluate_plerixafor.py`](stage_04_structural_evaluation/91_evaluate_plerixafor.py) — Measure fixed-frame VH6 pose recovery and cyclam closure.
- [`91_plot_plerixafor.py`](stage_04_structural_evaluation/91_plot_plerixafor.py) — Plot selected plerixafor poses in one orthographic receptor projection.
- [`91_prepare_plerixafor.py`](stage_04_structural_evaluation/91_prepare_plerixafor.py) — Prepare a rigid 8ZPN receptor and two flexible, tetraprotonated VH6 hypotheses.
- [`91_run_native_local_only.py`](stage_04_structural_evaluation/91_run_native_local_only.py) — Reproduce the two native-start plerixafor diagnostics in Table S13.
- [`91_run_plerixafor.py`](stage_04_structural_evaluation/91_run_plerixafor.py) — Run matched Vina seeds for the two flexible VH6 protonation hypotheses.
- [`93_prepare_plerixafor_8u4p.py`](stage_04_structural_evaluation/93_prepare_plerixafor_8u4p.py) — Extract the 8U4P pocket and prepare the matched linker-N VH6 model.
- [`94_plerixafor_ring_ensemble.py`](stage_04_structural_evaluation/94_plerixafor_ring_ensemble.py) — Test independently generated rigid plerixafor rings against the flexible 8ZPN run.
- [`render_figure5_pockets.py`](stage_04_structural_evaluation/render_figure5_pockets.py) — Render the exact Figure 5b,c poses in their CXCR4 pockets using PyMOL 3.1.9.

## Figure assembly and source-data checks

- [`check_source_data.py`](check_source_data.py) — Summarize the paper's key source-data values without installing analysis packages.
- [`plot_manuscript_figures.py`](figures/plot_manuscript_figures.py) — Render main Figures 2–5 and Supplementary Figures S4–S6 from released data.
- [`plot_workflow_figure.py`](figures/plot_workflow_figure.py) — Arrange the original vector workflow panels into the four stages of Figure 1.
- [`style_schematics.py`](figures/style_schematics.py) — Apply the publication palette to the Figure 1 and Figure 6 vector schematics.

## Tests

- [`test_donor_scoring.py`](tests/test_donor_scoring.py) — Check donor-level count assembly, expression thresholds, and summary calculations.
- [`test_initial_steps.py`](tests/test_initial_steps.py) — Check discovery call grouping and the baseline donor recurrence criterion.
- [`test_meta_and_loco.py`](tests/test_meta_and_loco.py) — Check the beta-binomial recurrence fits, matched ranking, and cohort omissions.
- [`test_specificity_controls.py`](tests/test_specificity_controls.py) — Check within-cohort rank alignment and deterministic donor permutations.
- [`test_biology_analysis.py`](../tests/test_biology_analysis.py) — Check receptor-complex expression, donor contrasts and group normalization.
- [`test_discovery_preparation.py`](../tests/test_discovery_preparation.py) — Check sparse count extraction for disjoint cell selections.
- [`test_docking.py`](../tests/test_docking.py) — Check fixed-frame pose RMSD, symmetry and Vina pose parsing.
- [`test_docking_revision.py`](../tests/test_docking_revision.py) — Check charge conservation and repeatability of ligand preparation.
- [`test_exploratory_priorities.py`](../tests/test_exploratory_priorities.py) — Check how exploratory marker summaries weight donors and handle missing measurements.
- [`test_frozen_replication.py`](../tests/test_frozen_replication.py) — Check multiplicity correction and transfer to fixed cell-state centroids.
- [`test_source_audit.py`](../tests/test_source_audit.py) — Check whether count audits recognize integer, normalized and invalid values.
- [`test_target_followup.py`](../tests/test_target_followup.py) — Check donor pairing, sparse expression summaries, ranking evidence and drug aliases.

## Baseline analysis and shared tools

- [`00_inventory_and_cohorts.py`](../scripts/00_inventory_and_cohorts.py) — Inventory the LuCA core atlas and register the exact study inputs.
- [`01_source_audit.py`](../scripts/01_source_audit.py) — Audit atlas counts and reconcile historical Lambrechts cell and gene metadata.
- [`02_count_provenance.py`](../scripts/02_count_provenance.py) — Localize fractional and invalid count-layer values to their contributing datasets.
- [`03_prepare_discovery.py`](../scripts/03_prepare_discovery.py) — Select primary lung adenocarcinomas from Kim et al. and preserve integer counts.
- [`04_exploratory_benchmark.py`](../scripts/04_exploratory_benchmark.py) — Compare PCA and Harmony on matched Kim cells and genes.
- [`05_recover_original_counts.py`](../scripts/05_recover_original_counts.py) — Recover original Kim UMI counts and recompute whole-transcriptome quality control.
- [`06_compare_benchmark_versions.py`](../scripts/06_compare_benchmark_versions.py) — Compare benchmarks using atlas gene counts and original Kim counts on the same cells.
- [`07_scanorama_genorefine.py`](../scripts/07_scanorama_genorefine.py) — Integrate Kim donors with Scanorama and fit the archived GenoRefine model on the embedding.
- [`08_evaluate_integration.py`](../scripts/08_evaluate_integration.py) — Evaluate four embeddings using shared cells, annotation labels and donor diagnostics.
- [`09_descriptive_cluster_markers.py`](../scripts/09_descriptive_cluster_markers.py) — Identify descriptive cluster markers using within-lineage, donor-paired comparisons.
- [`10_donor_removal_sensitivity.py`](../scripts/10_donor_removal_sensitivity.py) — Measure how Leiden assignments change when each donor is omitted from a fitted graph.
- [`11_verify_discovery_extension.py`](../scripts/11_verify_discovery_extension.py) — Verify cell alignment, metrics, training inputs and model artifacts for stages 07–10.
- [`12_lineage_states.py`](../scripts/12_lineage_states.py) — Define lineage-specific Leiden states and freeze discovery signatures.
- [`13_frozen_state_replication.py`](../scripts/13_frozen_state_replication.py) — Transfer frozen discovery states to reserved LUAD cohorts and test held-out markers.
- [`14_verify_and_report_replication.py`](../scripts/14_verify_and_report_replication.py) — Verify independent cell, donor and gene sets and summarize state replication.
- [`15_exploratory_priorities.py`](../scripts/15_exploratory_priorities.py) — Rank exploratory states while retaining weak, discordant and absent evidence.
- [`16_annotate_states.py`](../scripts/16_annotate_states.py) — Annotate states and aggregate expression by study, donor, state and method.
- [`17_donor_signaling.py`](../scripts/17_donor_signaling.py) — Score the prespecified ligand–receptor panel for pairs of states in each donor.
- [`18_target_prioritization.py`](../scripts/18_target_prioritization.py) — Combine donor, cohort and compartment evidence into exploratory transcript target scores.
- [`19_verify_biology_report.py`](../scripts/19_verify_biology_report.py) — Review ambiguous state annotations and reconcile historical drug associations.
- [`20_normal_lung_specificity.py`](../scripts/20_normal_lung_specificity.py) — Compare tumor and nonmalignant lung expression within matched donors and cell types.
- [`21_curate_drug_targets.py`](../scripts/21_curate_drug_targets.py) — Curate drug mechanisms and audit historical gene–drug associations.
- [`22_finalize_drug_shortlist.py`](../scripts/22_finalize_drug_shortlist.py) — Rank drug–target pairs and test their sensitivity to six weighting scenarios.
- [`23_prepare_docking.py`](../scripts/23_prepare_docking.py) — Prepare protein and ligand structures for cognate redocking.
- [`23a_model_missing_sidechains.py`](../scripts/23a_model_missing_sidechains.py) — Reconstruct missing residue side-chain atoms from protein-only PyMOL rotamers.
- [`23b_audit_docking_inputs.py`](../scripts/23b_audit_docking_inputs.py) — Check ligand chemical identity and preservation of experimental coordinates.
- [`24_run_redocking.py`](../scripts/24_run_redocking.py) — Run the configured AutoDock Vina seeds for every ready ligand state.
- [`25_evaluate_redocking.py`](../scripts/25_evaluate_redocking.py) — Measure cognate redocking accuracy in the experimental receptor frame.
- [`25a_diagnose_failed_redocking.py`](../scripts/25a_diagnose_failed_redocking.py) — Diagnose baseline pose ranking by scoring and relaxing the native geometry.
- [`26_make_pymol_views.py`](../scripts/26_make_pymol_views.py) — Render experimental complexes and evaluated top-ranked ligand poses in PyMOL.
- [`27_report_docking.py`](../scripts/27_report_docking.py) — Summarize baseline redocking results and fingerprint the structural artifacts.
- [`28_prepare_cxcr4_revision.py`](../scripts/28_prepare_cxcr4_revision.py) — Prepare alternative histidine states for CXCR4 and its IT1t transfer control.
- [`29_run_cxcr4_revision.py`](../scripts/29_run_cxcr4_revision.py) — Run specified Vina or Vinardo protocols for the CXCR4 sensitivity analysis.
- [`30_prepare_autogrid_inputs.py`](../scripts/30_prepare_autogrid_inputs.py) — Prepare neutral histidine-state AutoGrid input files for both CXCR4 complexes.
- [`31_evaluate_cxcr4_revision.py`](../scripts/31_evaluate_cxcr4_revision.py) — Evaluate CXCR4 protocol sensitivity and lock the target-based selection.
- [`32_audit_cxcr4_revision.py`](../scripts/32_audit_cxcr4_revision.py) — Audit prepared CXCR4 chemical identities, charge totals and heavy atoms.
- [`33_diagnose_cxcr4_revision.py`](../scripts/33_diagnose_cxcr4_revision.py) — Compare native-pose scoring and relaxation across CXCR4 sensitivity protocols.
- [`34_make_cxcr4_views.py`](../scripts/34_make_cxcr4_views.py) — Draw fixed-seed CXCR4 sensitivity and transfer-control comparisons in PyMOL.
- [`35_report_cxcr4_revision.py`](../scripts/35_report_cxcr4_revision.py) — Summarize CXCR4 protocol and control performance and fingerprint the outputs.
- [`36_run_cxcr4_ad4.py`](../scripts/36_run_cxcr4_ad4.py) — Verify AutoGrid maps against upstream references and evaluate exploratory AD4 redocking.
- [`37_run_cellphonedb.py`](../scripts/37_run_cellphonedb.py) — Screen Kim tumor T-cell states for candidate ligand-receptor interactions with CellPhoneDB.
- [`38_link_cellphonedb_dgidb.py`](../scripts/38_link_cellphonedb_dgidb.py) — Trace nominated CellPhoneDB endpoint genes through DGIdb to source-verified agents and structures.
- [`39_redock_cellphonedb_dgidb_probe.py`](../scripts/39_redock_cellphonedb_dgidb_probe.py) — Follow a selected T-cell interaction and DGIdb claim into cognate probe redocking.
- [`40_summarize_cellphonedb_sensitivity.py`](../scripts/40_summarize_cellphonedb_sensitivity.py) — Check finite permutation resolution and paired stromal CXCL12 and T-cell CXCR4 RNA detection in Kim tumors.
- [`41_kim_seed_benchmark.py`](../scripts/41_kim_seed_benchmark.py) — Refit four integration methods across specified seeds on matched Kim cells.
- [`42_evaluate_kim_seed_benchmark.py`](../scripts/42_evaluate_kim_seed_benchmark.py) — Compare Kim integrations using cell-type ARI, silhouette width and donor iLISI.
- [`43_zilionis_external_pilot.py`](../scripts/43_zilionis_external_pilot.py) — Prepare original Zilionis LUAD counts, fit the discovery integration and evaluate the independent pilot.
- [`44_luad_multicohort_benchmark.py`](../scripts/44_luad_multicohort_benchmark.py) — Prepare ten LUAD cohorts under a common QC protocol and compare matched integrations.
- [`45_luad_microenvironment_recurrence.py`](../scripts/45_luad_microenvironment_recurrence.py) — Test recurrence of two prespecified communication routes by donor and transfer frozen discovery states.
- [`46_import_luad_public_counts.py`](../scripts/46_import_luad_public_counts.py) — Join public raw count tables to reference labels for the Song, Maroni and Yang cohorts.
- [`47_summarize_luad_multicohort.py`](../scripts/47_summarize_luad_multicohort.py) — Aggregate study-paired integration effects and donor-level recurrence across the ten cohorts.
- [`48_compare_csf1r_ligand_sources.py`](../scripts/48_compare_csf1r_ligand_sources.py) — Compare the cell groups expressing CSF1 and IL34 alongside myeloid CSF1R within donors.
- [`49_check_pd_l1_pd_1_presence.py`](../scripts/49_check_pd_l1_pd_1_presence.py) — Measure donor-level PD-L1 and PD-1 RNA presence across cohorts and inspect the Kim CellPhoneDB entry.
- [`build_autogrid_linux.sh`](../scripts/build_autogrid_linux.sh) — Build AutoGrid 4.2.9 using its original source files and published parameter tables.
- [`check_paper_stage_map.py`](../scripts/check_paper_stage_map.py) — Confirm that every numbered analysis script belongs to exactly one paper-stage group, shared uses are declared consistently, and linked guides and optional result artifacts are present.
- [`check_study_summary.py`](../scripts/check_study_summary.py) — Recalculate the cohort totals and primary redocking recovery from two study tables.
- [`docking_chemistry.py`](../scripts/docking_chemistry.py) — Assign reproducible, charge-conserving Gasteiger partial charges.
- [`docking_tools.py`](../scripts/docking_tools.py) — Locate command-line docking tools and summarize the structural outputs.
- [`download_original_kim_counts.py`](../scripts/download_original_kim_counts.py) — Download and verify the GSE131907 count matrix used for Kim discovery.
- [`download_validation_inputs.py`](../scripts/download_validation_inputs.py) — Retrieve the public source files for CellPhoneDB and the five external cohorts outside LuCA.
- [`genorefine_model.py`](../scripts/genorefine_model.py) — Apply the lung study's GenoMap transformation and ConvIDEC refinement.
- [`verify_original_count_recovery.py`](../scripts/verify_original_count_recovery.py) — Independently check recovered Kim counts, mitochondrial QC and normalization.

## Analysis configuration

- [`donor_scoring_v2.json`](configs/donor_scoring_v2.json) — Coverage and detection thresholds for donor scores.
- [`study_design_v2.json`](configs/study_design_v2.json) — Planned stages and evidence-coverage thresholds.
- [`requirements.txt`](requirements.txt) — Package versions used for donor inference, clinical models and figure rendering.
