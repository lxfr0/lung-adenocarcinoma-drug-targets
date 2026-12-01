# Stage 2 — T-Cell Communication and Donor Recurrence

## Paper scope

This group supports Figure 4, the donor-recurrence results, Supplementary Section S4 and the recurrence/CSF1R components of Supplementary Section S8.

## Code groups

- **Targeted signaling bridge:** Stage 17. This earlier panel is compared with the later CellPhoneDB screen and also supplies inputs to Paper Stage 3.
- **Kim CellPhoneDB screen:** Stage 37.
- **Multiplicity sensitivity and Kim donor checks:** Stage 40.
- **External recurrence:** Stages 45 and 47, shared with Paper Stage 1.
- **CSF1R ligand-source comparison:** Stage 48.
- **PD-L1/PD-1 presence check:** Stage 49.

The external recurrence code evaluates the CXCL12–CXCR4 and TGFB1–TGFBR1/TGFBR2 axes frozen in `configs/luad_multicohort_validation_v1.json`. It does not rerun CellPhoneDB in every external cohort.

## Environments

Stage 37 uses the CellPhoneDB environment. The donor and cross-cohort summaries use the analysis environment. Follow [data-and-validation.md](../docs/data-and-validation.md).

## Primary artifacts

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
