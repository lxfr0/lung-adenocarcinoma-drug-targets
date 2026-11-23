# Prioritizing Drug Targets in Lung Adenocarcinoma

**From Cell States and T-Cell Signals to Drug Matching and Docking**

Which signals between T cells and neighboring cells recur across patients with lung adenocarcinoma, and which of their receptors have known drugs and experimentally solved structures? This repository contains Alexander Rahman’s analysis code for that study. It uses tumors from the Kim study for discovery and nine additional cohorts to assess recurrence.

## Run a first example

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
