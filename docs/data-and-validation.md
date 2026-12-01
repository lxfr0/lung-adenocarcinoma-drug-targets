# T-cell communication, drug matching and cross-cohort validation

Start from the [Kim discovery workflow](discovery.md). Commands here use Bash on Linux or WSL. `PY` and `TF` refer to the discovery and refinement interpreters defined in that guide.

## CellPhoneDB and DGIdb

The study used CellPhoneDB 5.0.1 with database v5.0.0. The database ZIP and the gene input table must come from the same release. The Kim analysis subsamples within donor and cell group and runs 1,000 pooled permutations. Stage 40 summarizes the multiple-testing sensitivity and checks RNA detection within individual donors. [Database release](https://github.com/ventolab/cellphonedb-data/tree/v5.0.0)

```sh
python3.12 -m venv .venv-cpdb
CPDB=.venv-cpdb/bin/python
"$CPDB" -m pip install -r requirements/cellphonedb.txt
python scripts/download_validation_inputs.py cellphonedb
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
"$SCVI" -m pip install -r requirements/scvi.txt
python3.12 -m venv .venv-eval
EVAL=.venv-eval/bin/python
"$EVAL" -m pip install -r requirements/evaluation.txt
"$PY" scripts/41_kim_seed_benchmark.py harmony 43 44 45 46
"$PY" scripts/41_kim_seed_benchmark.py scanorama 43 44 45 46
"$TF" scripts/41_kim_seed_benchmark.py scanorama_genorefine 43 44 45 46
"$SCVI" scripts/41_kim_seed_benchmark.py scvi 42 43 44 45 46
"$EVAL" scripts/42_evaluate_kim_seed_benchmark.py
```

## External inputs

The study starts with Kim and evaluates nine other cohorts. The cohort manifest specifies the count layer and columns for donor and cell type. The directory names `Guo_GSE117570` and `Histologic_LUAD_CXG` refer to the Song and Lee cohorts, respectively. [Cohort manifest](../configs/luad_multicohort_sources_v1.json)

| Study | Source and count matrix used |
| --- | --- |
| Kim | Original GSE131907 counts joined to LuCA annotations by barcode in the discovery workflow. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) |
| Laughney | LuCA count layer for selected primary LUAD samples in the Laughney study. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123902) |
| He | LuCA count layer and labels for the selected He study samples. [Genome Sequence Archive](https://ngdc.cncb.ac.cn/gsa/browse/CRA001963) |
| Lambrechts | LuCA count layer, filtered to primary lung adenocarcinoma samples. [BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6149) |
| Wu | LuCA count layer, filtered to primary lung adenocarcinoma samples. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148071) |
| Zilionis | Twelve per-library raw count tables joined to the authors' major cell-type labels for five donors. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465) |
| Lee | Original counts and author annotations in the deposited H5AD. The download script saves it as `tatsumi_h5ad.h5ad`. [CELLxGENE collection](https://cellxgene.cziscience.com/collections/0bebef1a-4607-4584-9070-dacf89a0d635) |
| Song | Three LUAD tumors selected from the GEO count archive and joined to TISCH2 labels. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117570) · [TISCH2](https://tisch.compbio.cn/gallery/?cancer=NSCLC&species=Human) |
| Maroni | Five count libraries joined to published cell-type annotations. The importer screens for overlap with Zilionis and excludes one further library with zero matching barcodes. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136246) · [Published reannotation and Metadata CSV](https://doi.org/10.6084/m9.figshare.c.6222221.v3) |
| Yang | Original GEO UMI tables for nine libraries from eight donors, with cell types assigned using the fixed Kim marker panel. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171145) |

Download the LuCA atlas and original Kim matrix as described in the discovery guide. For Song, select `NSCLC_GSE117570` at TISCH2 and download its cell metadata TSV. Save it as `data/raw/luad_multicohort_v1/NSCLC_GSE117570_CellMetainfo_table.tsv`. Run the following commands to fetch the other external inputs, including the Zilionis metadata and all twelve required libraries. [Discovery data instructions](discovery.md) · [TISCH2](https://tisch.compbio.cn/gallery/?cancer=NSCLC&species=Human)

```sh
mkdir -p data/raw/luad_multicohort_v1
python scripts/download_validation_inputs.py all
python scripts/download_validation_inputs.py all --check-only
```

The downloader verifies 25 files by byte size and SHA-256, including the two CellPhoneDB resources. If a host is unavailable, download the named file from the corresponding study and run the check again. For Maroni, the required `GSM*_*.counts.tsv.gz` files also appear in the GEO series RAW archive. The published reannotation's **Metadata** CSV belongs at `data/raw/luad_multicohort_v1/figshare_metadata.csv`. [Filenames and SHA-256 values](../configs/validation_downloads.json)

## Fit and summarize the ten cohorts

Complete stage 13 to freeze the Kim state-transfer models and stage 42 to calculate the five-seed metrics. Stage 43 fits Zilionis once. Stage 44 reuses the Kim and Zilionis seed-42 metrics, fits the other eight cohorts, and retains all eligible cells for recurrence.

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
