# Stage 1. Cell-state mapping and benchmarking

**Figure 1a. GenoRefine and Leiden**

The study used the Kim LUAD cohort to discover T/NK cell states and nine independent
LUAD cohorts for external validation of embeddings and frozen signatures. The executable
files live in the repository's original `scripts/` directory. Open the linked
scripts to see their inputs and outputs.

| Analysis | Code | What to inspect |
| --- | --- | --- |
| Prepare the discovery data | [Prepare Kim](../../scripts/03_prepare_discovery.py) · [recover the original UMI counts](../../scripts/05_recover_original_counts.py) | Integer counts and retained barcodes |
| Fit discovery embeddings | [Scanorama and GenoRefine](../../scripts/07_scanorama_genorefine.py) · [integration metrics](../../scripts/08_evaluate_integration.py) | Embeddings aligned to the same Kim cells |
| Identify T/NK states and test transfer | [Lineage-specific Leiden](../../scripts/12_lineage_states.py) · [frozen-state replication](../../scripts/13_frozen_state_replication.py) · [transfer report](../../scripts/14_verify_and_report_replication.py) | State assignments, frozen marker definitions and transfer results |
| Reproduce Table 1 | [Repeated Kim fits](../../scripts/41_kim_seed_benchmark.py) · [score and summarize fits](../../scripts/42_evaluate_kim_seed_benchmark.py) | [Per-fit Kim metrics](../source_data/benchmarks/kim_embedding_seed_metrics.csv) |
| Reproduce the external benchmarks | [Import public count matrices](../../scripts/46_import_luad_public_counts.py) · [cohort benchmarks](../../scripts/44_luad_multicohort_benchmark.py) · [paired metrics and recurrence](../../scripts/47_summarize_luad_multicohort.py) | [Cohort inventory](../source_data/cell_states/cohort_inventory.csv), [per-fit external metrics](../source_data/benchmarks/external_embedding_metrics.csv) and [Supplementary Fig. S1 paired contrasts](../source_data/benchmarks/figure_s1_paired_metrics.csv) |
| Compare paired tumor and nonmalignant lung | [Paired expression](../../scripts/20_normal_lung_specificity.py) · [paired expression plot](../../scripts/22_finalize_drug_shortlist.py) | [Supplementary Fig. S2 expression estimates](../source_data/cell_states/paired_tissue_estimates.csv) |

Run from the repository root using the [discovery guide](../../docs/discovery.md)
and the [external cohort guide](../../docs/data-and-validation.md#external-inputs).
These guides give the download locations, environments and run order for the baseline scripts.
Table 1 averages five fits for each learned method and one fixed PCA fit.
Supplementary Fig. S1 compares the seed-42 Scanorama and Scanorama-plus-GenoRefine
fits within each cohort.

**Handoff to Stage 2.** The Kim state assignments and expression are the
inputs to the CellPhoneDB screen. Stage 2 links the archived calls to the
published donor-level analysis.
