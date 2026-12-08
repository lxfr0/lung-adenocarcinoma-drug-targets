# Prioritizing Drug Targets in Lung Adenocarcinoma

**From Cell States and T-Cell Signals to Drug Matching and Docking**

Which signals between T cells and neighboring cells recur across patients with lung adenocarcinoma, and which of their receptors have known drugs and experimentally solved structures? This repository contains Alexander Rahman’s analysis code for that study. The Kim LUAD cohort is the discovery cohort. Nine independent LUAD cohorts make up the external validation set for the cell-state and RNA co-detection analyses.

## Study workflow and reproducibility

The [LUAD external validation guide](luad_external_validation/README.md) follows the four panels
in Figure 1 and links each figure and table to its code and source data.

Run a check using the Python standard library and the files included with this release:

```sh
python luad_external_validation/check_source_data.py
```

## Core analysis scripts

The numbered scripts below cover cohort preparation, cell-state mapping,
communication, drug matching, and docking. Use the
[paper-to-code map](luad_external_validation/README.md#paper-to-code-map) to locate
the inputs and outputs for a specific figure or table.

### Run a baseline example

With Git and Python 3.11 or later, run the following commands. The example uses the two small study tables included in the repository and requires only the Python standard library.

```sh
git clone https://github.com/lxfr0/lung-adenocarcinoma-drug-targets.git
cd lung-adenocarcinoma-drug-targets
python scripts/check_study_summary.py
```

The example sums the cohorts to **82 donors, 320,775 eligible cells and 248,598 cells used for model fitting**. It also recalculates how often the top-ranked pose fell within 2 Å of the experimental ligand position across three runs per structure. To generate the underlying results from the source data, follow the guides below.

## Run the study

Run commands from the repository root. Each guide gives the environment, input files, commands in dependency order and output locations for that part of the study.

| Analysis | What the code does | Run instructions |
| --- | --- | --- |
| Kim discovery and cell states | Recover the original counts, integrate donors with Scanorama, refine the embedding with GenoRefine, and identify states with Leiden clustering. Generate donor-level summaries and the expression-based drug ranking. | [Discovery and ranking](docs/discovery.md) |
| T-cell communication and drug matching | Run CellPhoneDB on the Kim cell states and query DGIdb for genes from candidate ligand–receptor pairs. Match drugs by target and mechanism. | [CellPhoneDB and DGIdb](docs/data-and-validation.md) |
| Structural redocking | Prepare experimental receptor–ligand complexes, run AutoDock Vina, measure pose error and render PyMOL overlays. The two linked structures are CXCR4–mavorixafor and TGFBR1–SB-431542. | [Redocking and PyMOL](DOCKING.md) |
| Cross-cohort recurrence and method comparisons | Benchmark embeddings on matched cells and measure how often eligible donors express both endpoints of a candidate signal. | [Ten-cohort validation](docs/data-and-validation.md) |

### Paper-stage code map

Stage numbers record development chronology; the paper presents the analyses in scientific evidence order. The four groups below reference the original numbered scripts without moving or renaming them. Some scripts contribute to more than one paper stage.

| Paper stage | Numbered scripts | Main paper items | Primary reproducibility artifacts |
| --- | --- | --- | --- |
| **1. Cell-State Mapping and Benchmarking** | 00–16, 41–47 | Table I; Figures 1–3 state/benchmark inputs | `method_summary.csv`, `cell_state_assignments.csv`, `state_summary.csv`, `study_paired_metrics.csv` |
| **2. T-Cell Communication and Donor Recurrence** | 17, 37, 40, 45, 47–49 | Figure 4; Figures 1–2 recurrence inputs | `t_cell_exploratory_calls.csv`, `cellphonedb_sensitivity.json`, `study_edge_recurrence.csv` |
| **3. Drug Matching and Prioritization** | 18–22, 38 | Table II; Figure 2(b); Supplementary Tables S6 and S8 | `consensus_drug_ranking.csv`, `ranking_weight_sensitivity.csv`, `verified_candidates.csv` |
| **4. Structural Evaluation** | 23–36, 39 | Figure 5; Table II structural fields; Supplementary Table S7 | baseline and probe `pair_summary.csv` files and PyMOL views |

Stages 45 and 47 are shared by Stages 1 and 2. Stages 15 and 18 produce intermediate state- and gene-level priorities; Supplementary Table S6 reports the Stage 22 drug-pair ranking. Stages 04 and 06 document earlier benchmark-version checks; Table I uses Stages 41–42.

See the [detailed four-stage workflow index](workflows/README.md) and its [machine-readable manifest](workflows/paper_stages.json). Validate or display the grouping with:

```sh
python scripts/check_paper_stage_map.py
python scripts/check_paper_stage_map.py --stage 3
```

For a full run, complete Kim discovery first. The CellPhoneDB screen (stage 37) and the baseline structural runs (stages 23–25) can then run independently. The DGIdb script (stage 38) selects candidates from the screen and appends the baseline pose measurements. Stage 39 uses those curated records to run the additional TGFBR1 probe. The ten-cohort analysis follows the validation guide.

The historical drug ranking and the CellPhoneDB-directed DGIdb query are separate analyses. The structural test measures recovery of a bound drug’s experimental pose. Demonstrating an effect on T-cell movement or treatment response requires additional experiments.

## Datasets

The Kim discovery analysis uses the original UMI count matrix (409 MB compressed) and annotations from the Lung Cancer Atlas (LuCA, 12.9 GB). The Laughney, He, Lambrechts and Wu analyses also use LuCA counts. The guides list the required filenames and destinations on disk. [Kim count matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/suppl/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz) · [LuCA collection](https://cellxgene.cziscience.com/collections/06986b4c-5b42-4397-a684-4da9711d3707) · [Versioned LuCA H5AD](https://datasets.cellxgene.cziscience.com/c1870f1f-ca36-4d96-b03b-7dc0e96d83ee.h5ad)

| Study | Data record | Study | Data record |
| --- | --- | --- | --- |
| Kim (discovery) | [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) | Wu | [GSE148071](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148071) |
| Zilionis | [GSE127465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127465) | Lee | [CELLxGENE collection](https://cellxgene.cziscience.com/collections/0bebef1a-4607-4584-9070-dacf89a0d635) |
| Laughney | [GSE123902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123902) | Song | [GSE117570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117570) |
| He | [CRA001963](https://ngdc.cncb.ac.cn/gsa/browse/CRA001963) | Maroni | [GSE136246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136246) |
| Lambrechts | [E-MTAB-6149](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6149) | Yang | [GSE171145](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171145) |

For the original method and structural records, see the [GenoRefine implementation](https://github.com/arianarahman/GenoRefine), [CellPhoneDB database](https://github.com/ventolab/cellphonedb-data), [DGIdb](https://dgidb.org/), [PDB 8ZPM](https://www.rcsb.org/structure/8ZPM) and [PDB 3TZM](https://www.rcsb.org/structure/3TZM).
