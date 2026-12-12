# Stage 2 — T-Cell Communication and Donor Recurrence

## Current manuscript

The numbered scripts supply the Kim screen for Figure 2b,c and broad cell-group
recurrence inputs for Supplementary Figure S1. Follow the
[current Stage 2 guide](../luad_external_validation/stage_02_tcell_signaling/README.md)
for matched-donor recurrence, specificity controls, LIANA+, spatial localization,
matched discovery sensitivity and clinical association analyses in Figures 3–4,
Supplementary Figures S5–S6 and Supplementary Tables S2–S11 and S15–S16.

## Code groups

- **Targeted signaling bridge:** Stage 17. This earlier panel is compared with the later CellPhoneDB screen and also supplies inputs to Paper Stage 3.
- **Kim CellPhoneDB screen:** Stage 37.
- **Multiplicity sensitivity and Kim donor checks:** Stage 40.
- **External recurrence:** Stages 45 and 47, shared with Paper Stage 1.
- **CSF1R ligand-source comparison:** Stage 48.
- **PD-L1/PD-1 presence check:** Stage 49.

Scripts 45 and 47 evaluate the CXCL12–CXCR4 and TGFB1–TGFBR1/TGFBR2 axes frozen
in `configs/luad_multicohort_validation_v1.json`. The current matched-donor
pipeline takes the frozen discovery calls as input and recalculates donor-level
co-detection, cohort estimates and consensus communication scores.

## Environments

Stage 37 uses the CellPhoneDB environment. The donor and cross-cohort summaries use the analysis environment. Follow [data-and-validation.md](../docs/data-and-validation.md).

## Local numbered-script outputs

- `results/biology/cellphonedb_v5_discovery_v1/t_cell_exploratory_calls.csv`
- `results/biology/cellphonedb_v5_discovery_v1/statistical_analysis_means_kim_luad.txt`
- `results/biology/cellphonedb_v5_discovery_v1/statistical_analysis_pvalues_kim_luad.txt`
- `results/biology/cellphonedb_dgidb_v1/cellphonedb_sensitivity.json`
- `results/biology/cellphonedb_dgidb_v1/cxcl12_cxcr4_paired_donor_detection.csv`
- `results/validation/luad_multicohort_v1/study_edge_recurrence.csv`
- `results/validation/luad_multicohort_v1/all_donor_edge_detection.csv`
- `results/validation/luad_multicohort_v1/state_edge_recurrence_summary.csv`
- `results/validation/csf1r_ligand_sources_v1/donor_detection.csv`
- `results/validation/csf1r_ligand_sources_v1/cohort_summary.csv`
- `results/validation/csf1r_ligand_sources_v1/external_source_summary.csv`
