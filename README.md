# Prioritizing Drug Targets in Lung Adenocarcinoma

**From Cell States and T-Cell Signals to Drug Matching and Docking**

Which signals between T cells and neighboring cells recur across patients with lung adenocarcinoma, and which of their receptors have known drugs and experimentally solved structures? This repository contains Alexander Rahman’s analysis code for that study. The Kim LUAD cohort is the discovery cohort. Nine independent LUAD cohorts make up the external validation set for the cell-state and RNA co-detection analyses.

## Study workflow and reproducibility

Start with the [LUAD external validation guide](luad_external_validation/README.md).
Its [paper-to-code map](luad_external_validation/README.md#paper-to-code-map)
links each figure and table in the current manuscript to its scripts and released
source data. The guide also provides the commands to rerun each stage.

Run a check using the Python standard library and the files included with this release:

```sh
python luad_external_validation/check_source_data.py
```

## Supporting computational workflows

The [workflow index](workflows/README.md) and its
[machine-readable manifest](workflows/paper_stages.json) organize the original
numbered scripts that prepare inputs, rerun analyses, or reproduce archived
intermediate results. The current stage guides explain how to connect those
scripts to the released analyses.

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

## License

The original analysis software and its documentation are available under the
[MIT License](LICENSE). Datasets, figure and structure assets, and third-party
materials retain their applicable source terms.
