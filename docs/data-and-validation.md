# T-cell communication, drug matching and cross-cohort validation

Start from the [Kim discovery workflow](discovery.md). Commands here use Bash on Linux or WSL. `PY` and `TF` refer to the discovery and refinement interpreters defined in that guide.

## CellPhoneDB and DGIdb

The study used CellPhoneDB 5.0.1 with database v5.0.0. The database ZIP and the gene input table must come from the same release. The Kim analysis subsamples within donor and cell group and runs 1,000 pooled permutations. Stage 40 summarizes the multiple-testing sensitivity and checks RNA detection within individual donors. [Database release](https://github.com/ventolab/cellphonedb-data/tree/v5.0.0)

```sh
python3.12 -m venv .venv-cpdb
CPDB=.venv-cpdb/bin/python
"$CPDB" -m pip install cellphonedb==5.0.1 pandas==2.3.3 numpy==2.2.6 anndata==0.13.4
DB=data/external/cellphonedb_v5
mkdir -p "$DB"
curl -fL --retry 3 -o "$DB/cellphonedb.zip" https://raw.githubusercontent.com/ventolab/cellphonedb-data/v5.0.0/cellphonedb.zip
curl -fL --retry 3 -o "$DB/gene_input.csv" https://raw.githubusercontent.com/ventolab/cellphonedb-data/v5.0.0/data/gene_input.csv
"$CPDB" scripts/37_run_cellphonedb.py
"$CPDB" scripts/40_summarize_cellphonedb_sensitivity.py
```

Stage 38 needs the screened endpoints from stage 37, the curated mechanisms and structures from stages 21–22, and the baseline pose summary from stage 25. To reproduce the November 19, 2026 query, unpack the saved public responses and run the exact-symbol join. It reads both receptor and ligand endpoints and the protein subunits of complexes. For a fresh query, run the last command without `--replay` and add `--output results/biology/dgidb_live` to keep the two retrievals separate. [DGIdb API](https://dgidb.org/api) · [Baseline and follow-on docking instructions](../DOCKING.md)

```sh
python -m zipfile -e resources/dgidb/dgidb_2026-11-19.zip data/external/dgidb_2026-11-19
python scripts/38_link_cellphonedb_dgidb.py --replay data/external/dgidb_2026-11-19
```

The replay should report 178 distinct nominal interactions, 228 query genes, 2,891 exact drug–gene claims and seven candidates matching the mechanism-reviewed panel. The main output tables are `verified_candidates.csv` and `structural_routes.csv` in `results/biology/cellphonedb_dgidb_v1/`.

## Five-seed Kim benchmark

Use separate environments for scVI and the metric evaluator. The archived run used scvi-tools 1.5.1 and PyTorch 2.14.1 (CUDA 13.2). The script also supports CPU execution. Training can vary across devices. [PyTorch installation](https://pytorch.org/get-started/locally/) · [scvi-tools](https://docs.scvi-tools.org/)

```sh
python3.12 -m venv .venv-scvi
SCVI=.venv-scvi/bin/python
"$SCVI" -m pip install torch==2.14.1 scvi-tools==1.5.1
python3.12 -m venv .venv-eval
EVAL=.venv-eval/bin/python
"$EVAL" -m pip install scanpy==1.12.2 anndata==0.13.2 numpy==2.4.6 scipy==1.17.1 scikit-learn==1.8.0 igraph==1.0.0 leidenalg==0.11.0 scib-metrics==0.5.8
"$PY" scripts/41_kim_seed_benchmark.py harmony 43 44 45 46
"$PY" scripts/41_kim_seed_benchmark.py scanorama 43 44 45 46
"$TF" scripts/41_kim_seed_benchmark.py scanorama_genorefine 43 44 45 46
"$SCVI" scripts/41_kim_seed_benchmark.py scvi 42 43 44 45 46
"$EVAL" scripts/42_evaluate_kim_seed_benchmark.py
```

## External inputs

The [cohort manifest](../configs/luad_multicohort_sources_v1.json) specifies the count layer, label column, donor identifier and study role. The discovery atlas already contains Laughney, He, Lambrechts and Wu. For the remaining cohorts, prepare these inputs.

| Cohort | Files and destination |
| --- | --- |
| Zilionis | Place `GSE127465_human_cell_metadata_54773x25.tsv.gz` and the 12 `*_human_*_raw_counts.tsv.gz` libraries listed in the [pilot configuration](../configs/zilionis_external_pilot_v1.json) in `data/raw/GSE127465/`. The libraries are in the series supplementary RAW archive. [GSE127465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465) |
| Lee | Save the [original CELLxGENE H5AD](https://datasets.cellxgene.cziscience.com/229e74ee-9b3e-4ab2-bddb-9eccbac85b48.h5ad) as `data/raw/luad_multicohort_v1/tatsumi_h5ad.h5ad`. |
| Song | Place `GSE117570_RAW.tar` and `NSCLC_GSE117570_CellMetainfo_table.tsv` in `data/raw/luad_multicohort_v1/`. Select **Meta information** for NSCLC_GSE117570 in TISCH2. [GSE117570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117570) · [TISCH2](https://tisch.compbio.cn/gallery/?cancer=NSCLC&species=Human) |
| Maroni | Extract the supplementary count libraries from `GSE136246_RAW.tar` into `data/raw/luad_multicohort_v1/`. Save the published reannotation CSV alongside them as `figshare_metadata.csv`. The importer checks overlap with Zilionis by barcode. [GSE136246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136246) · [Figshare metadata](https://figshare.com/articles/dataset/Metadata/22246975) |
| Yang | Place `GSE171145_RAW.tar` in `data/raw/luad_multicohort_v1/`. Major cell labels are inferred using the fixed Kim marker panel. [GSE171145](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171145) |

## Fit and summarize the ten cohorts

```sh
"$PY" scripts/43_zilionis_external_pilot.py prepare
"$TF" scripts/43_zilionis_external_pilot.py refine
"$EVAL" scripts/43_zilionis_external_pilot.py evaluate
# Yang uses these Kim cells to assign broad reference labels.
"$PY" scripts/44_luad_multicohort_benchmark.py Kim_GSE131907 prepare
for source in guo maroni yang; do
  "$PY" scripts/46_import_luad_public_counts.py "$source"
done
for cohort in $("$PY" -c 'import json; print(*json.load(open("configs/luad_multicohort_sources_v1.json")))'); do
  "$PY" scripts/44_luad_multicohort_benchmark.py "$cohort" prepare
  case "$cohort" in
    Kim_GSE131907|Zilionis_GSE127465) ;;  # reuse the matched seed-42 benchmark
    *) "$PY" scripts/44_luad_multicohort_benchmark.py "$cohort" scan
       "$TF" scripts/44_luad_multicohort_benchmark.py "$cohort" refine ;;
  esac
  "$EVAL" scripts/44_luad_multicohort_benchmark.py "$cohort" evaluate
  "$PY" scripts/45_luad_microenvironment_recurrence.py "$cohort"
done
"$PY" scripts/47_summarize_luad_multicohort.py
"$PY" scripts/48_compare_csf1r_ligand_sources.py
"$PY" scripts/49_check_pd_l1_pd_1_presence.py
```

The cohort inventory and per-study fits are under `results/benchmarks/luad_multicohort_v1/`. The recurrence tables and `panel_summary.json` are under `results/validation/luad_multicohort_v1/`. The CXCL12–CXCR4 result in the nine external cohorts used 49 donors with evaluable sender and receiver compartments. Forty-two had RNA detection at both endpoints at the configured threshold.
