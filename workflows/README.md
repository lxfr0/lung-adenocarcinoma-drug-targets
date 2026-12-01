# Four paper-stage workflow groups

Stage numbers record development chronology; the paper presents analyses in scientific evidence order. These workflow groups reference the original numbered scripts without moving, renaming or duplicating them. Some scripts contribute to more than one paper stage.

This directory is a reviewer-facing index, not a second implementation of the pipeline. The existing reproduction guides remain the source for exact commands and environment setup:

- [Discovery and ranking](../docs/discovery.md)
- [CellPhoneDB and ten-cohort validation](../docs/data-and-validation.md)
- [Redocking and PyMOL](../DOCKING.md)

## Paper-to-code map

| Paper item | Paper stage | Numbered scripts | Primary artifacts |
| --- | --- | --- | --- |
| Figure 1, conceptual evidence workflow | 1–3 | 12, 38, 45, 47 | `cell_state_assignments.csv`, `study_edge_recurrence.csv`, `verified_candidates.csv` |
| Table I, Kim method benchmark | 1 | 41–42 | `results/benchmarks/kim_seed_benchmark_v1/method_summary.csv` |
| Figure 2(a), external metrics and recurrence | 1–2 | 44–47 | `study_paired_metrics.csv`, `study_edge_recurrence.csv`, `study_contrasts_and_edges.pdf` |
| Figure 2(b), paired tissue expression | 3 | 20–22 | `paired_celltype_summary.csv.gz`, `shortlist_tumor_normal.png` |
| Figure 3, Kim embeddings and T/NK states | 1 | 07–08, 12 | `comparison.png`, `cell_state_assignments.csv`, `state_summary.csv` |
| Figure 4, CellPhoneDB screen | 2 | 37, 40 | `t_cell_exploratory_calls.csv`, CellPhoneDB means and P-value tables, `cellphonedb_sensitivity.json` |
| Table II, source-reviewed agents | 3–4 | 21, 38–39 | `verified_direct_drug_target_map.csv`, `verified_candidates.csv`, `structural_routes.csv`, probe `protocol.json` |
| Figure 5, structural overlays | 4 | 23–26, 39 | baseline and probe `pair_summary.csv` files and `pymol/` directories |
| Supplementary Sections S1–S3 | 1 | 10, 12–14 | donor-removal diagnostics and frozen-state replication outputs |
| Supplementary Section S4 | 2 | 17, 37 | targeted signaling and CellPhoneDB outputs |
| Supplementary Section S5 / Table S6 | 3 | 20–22 | `consensus_drug_ranking.csv`, `ranking_weight_sensitivity.csv` |
| Supplementary Section S6 / Table S7 | 4 | 23–36, 39 | baseline, sensitivity and probe pose metrics |
| Supplementary Section S7 / Table S8 | 3 | 38 | `endpoint_evidence.csv`, `drug_gene_claims.csv`, `verified_candidates.csv` |
| Supplementary Section S8 / Tables S9–S11 | 1–2 | 44–48 | ten-cohort metrics, recurrence and CSF1R-source outputs |

## Stage guides

1. [Cell-State Mapping and Benchmarking](stage1_cell_states.md)
2. [T-Cell Communication and Donor Recurrence](stage2_tcell_communication.md)
3. [Drug Matching and Prioritization](stage3_drug_matching.md)
4. [Structural Evaluation](stage4_structural_evaluation.md)

## Important boundaries

- Stages 45 and 47 are shared: they report both external benchmarking/frozen-state results and donor recurrence.
- Stages 15 and 18 are intermediate prioritization layers. Stage 22 supplies the drug-pair ranking reported in Supplementary Table S6.
- Stages 04 and 06 document earlier benchmark versions. Table I uses the five-fit benchmark from Stages 41–42.
- Stage 38 consumes the CellPhoneDB screen, the curated mechanism/structure inventory and baseline pose summaries. The historical 27-pair ranking and the CellPhoneDB-directed DGIdb query are related but separate analyses.
- Baseline redocking and CellPhoneDB were independent computational branches. Stage 39 is the DGIdb-directed TGFBR1 probe.
- Literature review, the fixed recurrence axes, structure selection and the TGFBR1 probe selection are versioned, audited decisions rather than automatic outputs of the preceding script.

## Validate the index

The standard-library checker confirms that every numbered script is assigned, shared scripts are declared and all guides exist. Results are not distributed with the public code release, so output checking is optional and intended for a complete local analysis checkout.

```sh
python scripts/check_paper_stage_map.py
python scripts/check_paper_stage_map.py --stage 2
python scripts/check_paper_stage_map.py --check-outputs
```
