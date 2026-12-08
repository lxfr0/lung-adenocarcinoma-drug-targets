# Stage 1 — Cell-State Mapping and Benchmarking

## Current manuscript

See the [cell-state mapping and benchmarking guide](../luad_external_validation/stage_01_cell_state_mapping/README.md)
for Table 1, Figure 1a, Figure 2a, Supplementary Figure S1, and Supplementary
Table S1. The [paper-to-code map](../luad_external_validation/README.md#paper-to-code-map)
links the released tables.

## Code groups

- **Source, provenance and preparation:** Scripts 00–06, including earlier benchmark-version checks in scripts 04 and 06.
- **Scanorama, GenoRefine and discovery diagnostics:** Stages 07–11.
- **Leiden lineage states and frozen transfer:** Stages 12–14.
- **Intermediate state interpretation:** Stages 15–16.
- **Current Kim benchmark:** Scripts 41–42 generate the results reported in Table 1.
- **External cohort preparation and benchmarking:** Stages 43–44 and 46.
- **Shared external analysis:** Stages 45 and 47 also contribute to Paper Stage 2.

## Environments

This stage crosses the analysis, TensorFlow/GenoRefine, scVI and metric-evaluation environments. Use the commands and interpreter variables defined in [discovery.md](../docs/discovery.md) and [data-and-validation.md](../docs/data-and-validation.md).

## Local numbered-script outputs

These paths are under the local `results/` directory after reruns. The
Scanorama–GenoRefine comparison from scripts 07–08 is a diagnostic output.

- `results/benchmarks/scanorama_genorefine_v1/comparison.png`
- `results/benchmarks/scanorama_genorefine_v1/comparison_metrics.csv`
- `results/discovery/lineage_states_v1/cell_state_assignments.csv`
- `results/discovery/lineage_states_v1/state_summary.csv`
- `results/discovery/lineage_states_v1/frozen_signatures.csv`
- `results/benchmarks/kim_seed_benchmark_v1/method_summary.csv`
- `results/benchmarks/kim_seed_benchmark_v1/seed_metrics.csv`
- `results/validation/luad_multicohort_v1/study_paired_metrics.csv`
- `results/validation/luad_multicohort_v1/all_frozen_marker_results.csv`
- `results/validation/luad_multicohort_v1/panel_summary.json`
