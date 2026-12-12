# LUAD external validation and reviewer guide

**Code author:** Alexander Rahman

This guide organizes the code and source data for the lung adenocarcinoma study
in the order shown in Figure 1. It links each analysis to its inputs, outputs,
and manuscript figures and tables. The numbered scripts at the repository root
provide the core analysis steps used across the four stages.

The Kim LUAD cohort is the discovery cohort. The nine independent LUAD cohorts
provide external validation for the cell-state and RNA co-detection analyses.
Eight of the nine contributed the 49 matched donors for the focal comparison.

## Review the results

Run from the repository root with Python 3.12:

```sh
python luad_external_validation/check_source_data.py
```

This standard-library command reads the [included source tables](source_data/README.md)
and prints the Table 1 means, the matched donor counts, the LIANA+ specificity ranks,
the candidate agents and selected pose measurements. The [figure commands](figures/README.md)
rebuild all six main figures from the supplied tables and image assets. For
full computational runs, use the stage guides and their documented public
input files, prepared matrices and software environments.

## Figure 1 stages

| Stage | Figure 1 panel | Review and rerun |
| --- | --- | --- |
| 1 | **a. GenoRefine and Leiden** | [Cohort preparation, state mapping, and embedding benchmarks](stage_01_cell_state_mapping/README.md) |
| 2 | **b. CellPhoneDB T-cell signal screen** | [Screen, matched external donors, consensus ranks, and spatial and clinical analyses](stage_02_tcell_signaling/README.md) |
| 3 | **c. DGIdb drug-target matches** | [Target prioritization, DGIdb claims, and literature-reviewed agent mapping](stage_03_drug_matching/README.md) |
| 4 | **d. Proposed CXCL12–CXCR4 pathway blockade** | [Cognate redocking, pose evaluation, and PyMOL pocket views](stage_04_structural_evaluation/README.md) |

Stage 3 uses the external donor evidence from Stage 2. It tracks olaptesed
pegol as a literature-supported CXCL12 binder and mavorixafor and plerixafor as
CXCR4 matches. Stage 4 is structural follow-up to the candidate agents.
Figure 1d and Figure 6 illustrate proposed perturbations and readouts.

## Paper-to-code map

Each stage guide gives input requirements, commands, and full output paths.
The [file index](FILE_INDEX.md) describes the individual analysis, plotting,
and test files.

| Paper item | Primary workflow | Released evidence |
| --- | --- | --- |
| **Figure 1** workflow | [Schematic styling](figures/style_schematics.py) and [panel layout](figures/plot_workflow_figure.py) | [Original vector asset](figures/assets/lung_workflow.pdf) and the inputs in stages 1–4 |
| **Table 1, Table S1** Kim benchmarks and cohort inventory | [Stage 1](stage_01_cell_state_mapping/README.md) | [Kim fit metrics](source_data/benchmarks/kim_embedding_seed_metrics.csv) and [cohort inventory](source_data/cell_states/cohort_inventory.csv) |
| **Figure 2** Kim T/NK states and communication | [Leiden states](../scripts/12_lineage_states.py), [CellPhoneDB](../scripts/37_run_cellphonedb.py) and [screen summary](../scripts/40_summarize_cellphonedb_sensitivity.py) | [State composition](source_data/cell_states/kim_tnk_state_composition.csv) and [screen calls](source_data/cell_states/t_cell_exploratory_calls.csv) |
| **Table S2** candidate and donor inventory | [Freeze candidates](stage_02_tcell_signaling/10_freeze_candidate_manifest.py) and [score donors](stage_02_tcell_signaling/20_score_donor_candidates.py) | [Candidate manifest](source_data/donor_scoring/frozen_candidate_manifest.csv) and [per-donor scores](source_data/donor_scoring/donor_candidate_scores.csv.gz) |
| **Figure 3, Tables S3–S5** threshold sensitivity, recurrence and cohort omission | [Beta-binomial fits and leave-one-cohort-out analysis](stage_02_tcell_signaling/30_meta_and_loco.py) | [Paired cohort fractions](source_data/donor_scoring/paired_cxcl12_app_by_cohort.csv), [recurrence fits](source_data/donor_scoring/candidate_meta_analysis.csv) and [omission results](source_data/donor_scoring/leave_one_cohort_out.csv) |
| **Tables S6–S7** donor permutations and matched controls | [Specificity controls](stage_02_tcell_signaling/40_specificity_controls.py) | [Permutations](source_data/donor_controls/donor_permutations.csv) and [matched comparisons](source_data/donor_controls/matched_control_comparison.csv) |
| **Table S8** consensus communication | [LIANA+ donor analysis](stage_02_tcell_signaling/50_liana_consensus.py) | [Paired donor ranks](source_data/communication_consensus/paired_donor_scores.csv) and [summary](source_data/communication_consensus/paired_consensus_summary.csv) |
| **Figure 4a, Figure S5, Table S15** spatial proximity | [Spatial extractors, local-null scoring and donor summaries](stage_02_tcell_signaling/README.md#spatial-localization) | [Donor effects and intervals](source_data/spatial_proximity/), including [source/platform eligibility](source_data/spatial_proximity/spatial_eligibility_by_source_platform.csv) |
| **Figure 4b, Tables S10–S11** clinical associations | [Clinical models](stage_02_tcell_signaling/70_compare_clinical.py) | [Endpoint denominators](source_data/clinical/denominators.csv) and [model effects and joint contrasts](source_data/clinical/effects.csv) |
| **Figure S6, Table S9** CosMx compartment fractions | [Extract CosMx](stage_02_tcell_signaling/60_extract_spatial_cosmx.py) and [summarize compartments](stage_02_tcell_signaling/61_summarize_spatial_compartments.py) | [Section map](source_data/spatial_compartments/cosmx_section_map.csv.gz), [section fractions](source_data/spatial_compartments/section_compartment_t_fraction.csv) and [donor fractions](source_data/spatial_compartments/donor_compartment_t_fraction.csv) |
| **Table S16** discovery embedding sensitivity | [CellPhoneDB discovery runner](../scripts/37_run_cellphonedb.py) and [screen summary](../scripts/40_summarize_cellphonedb_sensitivity.py) | [Matched Scanorama and Scanorama + GenoRefine calls, coverage and run provenance](source_data/discovery_embedding_sensitivity/) |
| **Table S12** target and agent provenance | [Rank targets](stage_03_drug_matching/80_rank_targets.py) and [join DGIdb claim records](stage_03_drug_matching/80_match_drugs.py) | [Curated agents](source_data/drug_targets/drug_options.csv) and [archived claim rows](source_data/drug_targets/dgidb_four_gene_claims.tsv) |
| **Figure 5, Tables S13–S14** pose recovery, sampling and contacts | [Stage 4](stage_04_structural_evaluation/README.md) and [PyMOL pocket renderer](stage_04_structural_evaluation/render_figure5_pockets.py) | [Run- and pose-level tables](source_data/docking/), [independent fixed-pose AutoDock4 scores and provenance](source_data/docking/fixed_pose_rescoring/) and [Figure 5 input assets](figures/assets/) |
| **Figure 6** proposed functional test | [Schematic styling](figures/style_schematics.py) | [Original vector asset](figures/assets/mechanism.pdf) |
| **Figure S1** external embeddings and co-detection | [Summarize cohorts](../scripts/47_summarize_luad_multicohort.py) | [Paired metric contrasts](source_data/benchmarks/figure_s1_paired_metrics.csv) and [broad cell-group co-detection](source_data/benchmarks/figure_s1_edge_recurrence.csv) |
| **Figure S2** paired tissue expression | [Tumor and nonmalignant comparison](../scripts/20_normal_lung_specificity.py) and [paired expression plot](../scripts/22_finalize_drug_shortlist.py) | [Paired tissue estimates](source_data/cell_states/paired_tissue_estimates.csv) |
| **Figure S3** baseline PyMOL overlays | [Baseline PyMOL views](../scripts/26_make_pymol_views.py) and [TGFBR1 probe](../scripts/39_redock_cellphonedb_dgidb_probe.py) | [Baseline pose summary](source_data/cell_states/primary_pose_metrics.csv) |
| **Figure S4** rank-1 and closest rigid-ring poses | [Rigid-ring ensemble](stage_04_structural_evaluation/94_plerixafor_ring_ensemble.py) and [plotting](figures/plot_manuscript_figures.py) | [Selected rigid-ring metrics and pose coordinates](source_data/docking/plerixafor_8zpn_rigid_ensemble/) |

## Software and data

The [Python dependencies](requirements.txt) cover the
donor, target, clinical and plotting scripts. The baseline has separate
[environments](../requirements/) for discovery, CellPhoneDB and docking.
Large count matrices, downloaded clinical archives and local run outputs
are stored outside the published source data. Stage guides link public inputs
and show which archived outputs are needed for replay.

The study's GenoRefine adapter credits the
[upstream GenoRefine implementation](https://github.com/arianarahman/GenoRefine).
