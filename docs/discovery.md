# Reconstruct the Kim discovery analysis

Run these commands from the repository root in a Linux or WSL shell with Python 3.12 and a C++ compiler for Scanorama's Annoy dependency. The two environments keep the scientific Python and TensorFlow versions used by the study separate. Package pins cover direct dependencies and key numerical backends. [Discovery requirements](../requirements/discovery.txt) · [Refinement requirements](../requirements/refinement.txt)

```sh
python3.12 -m venv .venv-analysis
PY=.venv-analysis/bin/python
"$PY" -m pip install -r requirements/discovery.txt
python3.12 -m venv .venv-refine
TF=.venv-refine/bin/python
"$TF" -m pip install -r requirements/refinement.txt
# Only the GenoMap and ConvIDEC modules are used. Their runtime dependencies are installed above.
"$TF" -m pip install --no-deps genomap==1.3.6
TF_USE_LEGACY_KERAS=1 "$TF" -c 'from genomap.genomap import construct_genomap_returnT; from genomap.utils.ConvIDEC import ConvIDEC'
```

## Download and prepare the count matrices

The versioned LuCA atlas supplies cell annotations and comparable gene identifiers. The original Kim matrix supplies whole-transcriptome counts, including mitochondrial genes. [Kim GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) · [LuCA collection](https://cellxgene.cziscience.com/collections/06986b4c-5b42-4397-a684-4da9711d3707)

```sh
mkdir -p data/raw
curl -fL --retry 3 -o data/raw/lung_cancer_raw.h5ad https://datasets.cellxgene.cziscience.com/c1870f1f-ca36-4d96-b03b-7dc0e96d83ee.h5ad
"$PY" scripts/download_original_kim_counts.py
"$PY" scripts/00_inventory_and_cohorts.py
"$PY" scripts/02_count_provenance.py
"$PY" scripts/03_prepare_discovery.py
"$PY" scripts/04_exploratory_benchmark.py --config configs/exploratory_benchmark_v1.json
"$PY" scripts/05_recover_original_counts.py
"$PY" scripts/verify_original_count_recovery.py
"$PY" scripts/04_exploratory_benchmark.py --config configs/exploratory_benchmark_v2.json
"$PY" scripts/06_compare_benchmark_versions.py
```

Stage 00 verifies the atlas SHA-256 and registers the local file. The atlas download is 12,897,594,282 bytes. Stage 05 joins Kim's original barcodes to the atlas cells and restores genes omitted by the atlas. The resulting `data/processed/kim_luad_original_counts_qc_v2.h5ad` should contain 39,030 tumor cells from 11 donors.

Stage 01 is an optional historical crosswalk. It additionally requires the decompressed Lambrechts Loom at `data/raw/Thienpont_Tumors_52k_v4_R_fixed.loom` and the earlier project's processed H5AD at `data/processed/lung_preprocessed.h5ad`. The ten-cohort journal workflow gets its Lambrechts cells from LuCA. [Original Lambrechts study](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6149) · [Download historical Loom gzip](https://humancellatlas.s3.amazonaws.com/file/c3b890cc176035121ca27d9fa13b651d6e82fb41a2f7eac80906764bf6db9df7.sha256)

## Identify cell states and rank drug–target pairs

```sh
"$PY" scripts/07_scanorama_genorefine.py scanorama
"$TF" scripts/07_scanorama_genorefine.py refine
"$PY" scripts/08_evaluate_integration.py
"$PY" scripts/09_descriptive_cluster_markers.py
"$PY" scripts/10_donor_removal_sensitivity.py
# Refresh the report with the completed leave-one-donor-out table (cached embeddings).
"$PY" scripts/08_evaluate_integration.py
"$PY" scripts/11_verify_discovery_extension.py
"$PY" scripts/12_lineage_states.py
"$PY" scripts/13_frozen_state_replication.py
"$PY" scripts/14_verify_and_report_replication.py
"$PY" scripts/15_exploratory_priorities.py
"$PY" scripts/16_annotate_states.py
"$PY" scripts/17_donor_signaling.py
"$PY" scripts/18_target_prioritization.py
"$PY" scripts/19_verify_biology_report.py
"$PY" scripts/20_normal_lung_specificity.py
"$PY" scripts/21_curate_drug_targets.py
"$PY" scripts/22_finalize_drug_shortlist.py
```

Stage 07 uses the training settings from the lung study, including five pretraining epochs, a clustering-loss weight of 0.1 and a reconstruction-loss weight of 1.0. ConvIDEC refreshes its target distribution every 50 iterations. It stops when fewer than 0.1% of training cells change cluster at a subsequent target update or after 300 iterations. The stage records the training cells, transfer matrix and model source used by later cohorts. Stage 12 writes the cell-state assignments to `results/discovery/lineage_states_v1/cell_state_assignments.csv`. [GenoRefine study adapter](../scripts/genorefine_model.py) · [GenoRefine method](https://github.com/arianarahman/GenoRefine)

Stage 17 writes donor-level scores for a prespecified interaction panel. Stage 37 uses these scores for comparison with its separate CellPhoneDB permutation screen. Stages 21–22 generate the mechanism-reviewed drug map and rank 27 drug–target pairs across 21 targets. Compare `consensus_drug_ranking.csv` with `ranking_weight_sensitivity.csv` in `results/biology/drug_shortlist_v2/`. The historical association columns under `resources/legacy_drug_associations/` come from the earlier lung analysis. The November 2026 DGIdb query uses a separate screened interaction list. [CellPhoneDB and cross-cohort validation](data-and-validation.md) · [Redocking](../DOCKING.md)
