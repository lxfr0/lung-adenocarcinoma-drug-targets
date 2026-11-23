# Reconstruct the Kim discovery analysis

Run these commands from the repository root in a Linux or WSL shell. The discovery scripts use Python 3.12. The commands below use separate interpreters for the integration and TensorFlow steps.

```sh
python3.12 -m venv .venv-analysis
PY=.venv-analysis/bin/python
"$PY" -m pip install -r requirements/discovery.txt
python3.12 -m venv .venv-refine
TF=.venv-refine/bin/python
"$TF" -m pip install -r requirements/refinement.txt
# Only the GenoMap and ConvIDEC modules are used. Their runtime dependencies are installed above.
"$TF" -m pip install --no-deps genomap==1.3.6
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

Stage 00 verifies the atlas SHA-256. The original-count workflow should produce `data/processed/kim_luad_original_counts_qc_v2.h5ad` with 39,030 tumor cells from 11 Kim donors. Stage 01 is an optional crosswalk to the earlier Lambrechts analysis and uses additional archival inputs.

## Identify cell states and rank drug–target pairs

```sh
"$PY" scripts/07_scanorama_genorefine.py scanorama
"$TF" scripts/07_scanorama_genorefine.py refine
"$PY" scripts/08_evaluate_integration.py
"$PY" scripts/09_descriptive_cluster_markers.py
"$PY" scripts/10_donor_removal_sensitivity.py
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

Stage 12 writes the cell-state assignments to `results/discovery/lineage_states_v1/cell_state_assignments.csv`. Stage 17 writes the donor signaling summaries used by the CellPhoneDB workflow. Stages 21–22 generate the mechanism-reviewed drug map and the six-scenario ranking from the historical association tables. Continue with [CellPhoneDB and cross-cohort validation](data-and-validation.md) and [redocking](../DOCKING.md).
