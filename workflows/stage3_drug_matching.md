# Stage 3 — Drug Matching and Prioritization

## Paper scope

This group supports Table II, Supplementary Section S5 / Table S6 and Supplementary Section S7 / Table S8.

## Two converging code branches

### Curated expression-based ranking

- Stage 18: intermediate gene/target priorities.
- Stage 19: review, curation and verification of annotations and historical associations.
- Stage 20: paired tumor/nonmalignant expression.
- Stage 21: direct mechanism curation.
- Stage 22: final 27-pair drug ranking reported in Supplementary Table S6.

Stages 15–17 are upstream dependencies. Stages 15 and 18 are intermediate priority layers, not alternative final drug rankings.

### CellPhoneDB-directed DGIdb matching

- Stage 38 queries DGIdb for eligible protein endpoints from the Stage 37 CellPhoneDB screen and cross-references the curated mechanism and structure inventories.

The two branches are related but separate. External donor recurrence remains an independent supporting evidence layer rather than a filter applied by Stage 38.

## Environments

The ranking branch uses the analysis environment. Stage 38 can replay the archived DGIdb responses without a live query. Follow [discovery.md](../docs/discovery.md) and [data-and-validation.md](../docs/data-and-validation.md).

## Primary artifacts

- `results/biology/target_priorities_v1/all_gene_priorities.csv`
- `results/biology/drug_mapping_v2/verified_direct_drug_target_map.csv`
- `results/biology/drug_shortlist_v2/consensus_drug_ranking.csv`
- `results/biology/drug_shortlist_v2/ranking_weight_sensitivity.csv`
- `results/biology/drug_shortlist_v2/ranked_drug_target_pairs.csv`
- `results/biology/drug_shortlist_v2/experimental_structure_manifest.csv`
- `results/biology/cellphonedb_dgidb_v1/endpoint_evidence.csv`
- `results/biology/cellphonedb_dgidb_v1/verified_candidates.csv`
- `results/biology/cellphonedb_dgidb_v1/structural_routes.csv`
- `results/biology/cellphonedb_dgidb_v1/screen_to_pose_crosswalk.csv`
