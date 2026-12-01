# Stage 1 — Cell-State Mapping and Benchmarking

## Paper scope

This group supports Table I, Figures 1–3, Supplementary Sections S1–S3 and the benchmarking/frozen-state components of Supplementary Section S8.

## Code groups

- **Source, provenance and preparation:** Stages 00–06. Stages 04 and 06 are earlier benchmark-version checks and are not the source of Table I.
- **Scanorama, GenoRefine and discovery diagnostics:** Stages 07–11.
- **Leiden lineage states and frozen transfer:** Stages 12–14.
- **Intermediate state interpretation:** Stages 15–16.
- **Current Kim benchmark:** Stages 41–42. These stages generate Table I.
- **External cohort preparation and benchmarking:** Stages 43–44 and 46.
- **Shared external analysis:** Stages 45 and 47 also contribute to Paper Stage 2.

## Environments

This stage crosses the analysis, TensorFlow/GenoRefine, scVI and metric-evaluation environments. Use the commands and interpreter variables defined in [discovery.md](../docs/discovery.md) and [data-and-validation.md](../docs/data-and-validation.md).

## Primary artifacts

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
