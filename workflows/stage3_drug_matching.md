# Stage 3 — Drug Matching and Prioritization

## Current manuscript

The [current Stage 3 guide](../luad_external_validation/stage_03_drug_matching/README.md)
covers target ranking and the DGIdb claims used for Figure 1c and Supplementary
Table S12. The paired tissue analysis in script 20 and its plotting step in
script 22 also support Supplementary Figure S2.

## Supporting numbered scripts

### Curated expression-based ranking

- Stage 18: intermediate gene/target priorities.
- Stage 19: review, curation and verification of annotations and historical associations.
- Stage 20: paired tumor/nonmalignant expression.
- Stage 21: direct mechanism curation.
- Stage 22: 27-pair expression-based drug ranking and paired expression plot.

Scripts 15–17 are upstream dependencies. Scripts 15 and 18 generate intermediate priorities.

### CellPhoneDB-directed DGIdb matching

- Stage 38 queries DGIdb for eligible protein endpoints from the Stage 37 CellPhoneDB screen and cross-references the curated mechanism and structure inventories.

These branches retain the earlier expression ranking and the earlier DGIdb
query. The current scripts 80 rank pathways by matched-donor specificity and
crosswalk drugs against the released DGIdb extract and mechanism curation.

## Environments

The ranking branch uses the analysis environment. Stage 38 can replay the archived DGIdb responses without a live query. Follow [discovery.md](../docs/discovery.md) and [data-and-validation.md](../docs/data-and-validation.md).

## Local numbered-script outputs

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
