# Stage 3. Target prioritization and drug matching

**Figure 1c. DGIdb drug-target matches**

[Rank targets](80_rank_targets.py) orders the two focal routes by median
LIANA+ specificity placement among matched donors. It joins recurrence,
cohort omission, controls, permutations and clinical estimates so reviewers
can inspect these measurements alongside the prioritized target.

[Match drugs](80_match_drugs.py) audits exact normalized gene and drug
names against DGIdb source claims. It also uses the
[curated drug options](../source_data/drug_targets/drug_options.csv), which
record mechanisms and primary references. The curation identifies olaptesed
pegol through the literature and mavorixafor and plerixafor through CXCR4
claim records and pharmacology review.

## Rebuild the evidence and drug crosswalk

With the [Python requirements](../requirements.txt) installed, run from the
repository root:

```sh
python luad_external_validation/stage_03_drug_matching/80_rank_targets.py
python luad_external_validation/stage_03_drug_matching/80_match_drugs.py
```

The default commands read the archived [Stage 2 source tables](../source_data/)
and the [DGIdb four-gene extract](../source_data/drug_targets/dgidb_four_gene_claims.tsv).
Use `--results luad_external_validation/results` on 80_rank_targets.py to read
regenerated Stage 2 outputs. Use `--interactions PATH_TO_INTERACTIONS_TSV`
on 80_match_drugs.py to use the
[full release](https://github.com/dgidb/dgidb-data/releases/download/2026-10/interactions.tsv)
instead of the four-gene extract.

The commands write `target_evidence.csv`, `dgidb_claim_counts.csv` and
`drug_registry_crosswalk.csv` under
`luad_external_validation/results/80_target_and_drug_matching/`.
Figure 1c and Table S12 use the target and agent provenance in these files.

**Handoff to Stage 4.** The structure-based evaluation covers candidate
small molecules with experimentally deposited receptor–ligand complexes.
