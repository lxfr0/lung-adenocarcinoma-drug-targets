# Stage 2. T-cell signaling and external donor analysis

**Figure 1b. CellPhoneDB T-cell signal screen**

The Kim screen produces candidate interactions. The external analyses use
the frozen candidate set, estimate donor-level RNA co-detection and
compare communication ranks. The spatial and clinical analyses provide
context for interpreting the two focal expression pairs.

Run the commands from the repository root. Install the [Python requirements](../requirements.txt)
for the donor, LIANA+, CosMx and clinical steps. The baseline CellPhoneDB
screen uses the environment and public database in the
[baseline validation guide](../../docs/data-and-validation.md#cellphonedb-and-dgidb).

## Start with the included evidence

```sh
python luad_external_validation/stage_02_tcell_signaling/00_verify_baseline.py
python luad_external_validation/stage_02_tcell_signaling/10_freeze_candidate_manifest.py
python luad_external_validation/stage_02_tcell_signaling/30_meta_and_loco.py --scores luad_external_validation/source_data/donor_scoring/donor_candidate_scores.csv.gz --manifest luad_external_validation/source_data/donor_scoring/frozen_candidate_manifest.csv
```

These commands verify the archived discovery handoff, freeze the 439
candidate routes, and refit recurrence from the released donor scores.
The outputs are written to `luad_external_validation/results/` under
`00_baseline_verification`, `10_candidate_manifest` and `30_meta_and_loco`.
Tables S2–S5 and Figure 3 trace to these results and the donor score inputs.

## Rerun candidate scoring and consensus from count matrices

For the discovery rerun, use [the CellPhoneDB script](../../scripts/37_run_cellphonedb.py)
and [its screen summary](../../scripts/40_summarize_cellphonedb_sensitivity.py).
The [input collection script](01_collect_baseline_inputs.py) copies the baseline
discovery and recurrence results into a local snapshot. By default the
verification and scoring scripts read the archived snapshot supplied with the release.
To verify a regenerated snapshot, pass `--input-dir luad_external_validation/data/baseline_snapshot`
to both 00 and 10. To score from it, pass `--baseline-snapshot luad_external_validation/data/baseline_snapshot`
and `--proxy-audit luad_external_validation/data/baseline_snapshot/excluded_nonprotein_proxies.csv` to 20.

The [Stage 1 guides](../stage_01_cell_state_mapping/README.md) give the public
data sources for the baseline `counts.h5ad`, cohort manifests and broad
cell labels. The default input root is the repository. To use an existing
baseline workspace, pass `--baseline-project PATH_TO_BASELINE` to 20,
40 and 50.

```sh
python luad_external_validation/stage_02_tcell_signaling/20_score_donor_candidates.py
python luad_external_validation/stage_02_tcell_signaling/30_meta_and_loco.py
python luad_external_validation/stage_02_tcell_signaling/40_specificity_controls.py
python luad_external_validation/stage_02_tcell_signaling/50_liana_consensus.py
```

The run outputs are written under `luad_external_validation/results/`.
The [matched controls and permutations](../source_data/donor_controls/) support
Tables S6–S7. The [paired LIANA+ scores and summary](../source_data/communication_consensus/)
support Table S8.

## Spatial localization

```sh
python luad_external_validation/stage_02_tcell_signaling/60_extract_spatial_cosmx.py
python luad_external_validation/stage_02_tcell_signaling/60_compare_spatial.py
python luad_external_validation/stage_02_tcell_signaling/60_extract_qiao_spatial.py
python luad_external_validation/stage_02_tcell_signaling/61_fetch_10x_members.py
python luad_external_validation/stage_02_tcell_signaling/61_extract_xenium_spatial.py --help
python luad_external_validation/stage_02_tcell_signaling/61_expand_spatial.py --help
python luad_external_validation/stage_02_tcell_signaling/61_summarize_spatial_compartments.py
```

The spatial expansion combines histology-confirmed LUAD sections from two
CosMx and two Xenium sources using the settings in
[`configs/spatial_expansion.json`](../configs/spatial_expansion.json). Each
section is scored with receptor labels exchanged within 250-µm tiles and
T-cell subtypes. Section effects are averaged within donors, and donor means
are equally weighted. The released `source_data/spatial_proximity/` tables
support Figure 4a, Figure S5 and Table S15. The primary 35-µm,
one-transcript result contains 10 eligible donors. The joint fibroblast-near,
malignant-far endpoint contains four He donors because only that source has
independent malignant-cell and niche annotations. The paired APP–CD74
comparison contains five CosMx donors because the Xenium panels do not jointly
measure APP and CD74.

The earlier He CosMx compartment analysis remains separately reproducible from
`60_extract_spatial_cosmx.py` and `61_summarize_spatial_compartments.py`; its
released tables support Figure S6 and Table S9.

## Discovery sensitivity and clinical analyses

The matched Scanorama and Scanorama + GenoRefine CellPhoneDB outputs in
`source_data/discovery_embedding_sensitivity/` support Table S16. The public
discovery runner and summary scripts are linked above; the release provides the
matched calls, coverage, software settings and hashes rather than a second,
path-specific wrapper around those same commands.

```sh
python luad_external_validation/stage_02_tcell_signaling/70_prepare_gse161537.py
python luad_external_validation/stage_02_tcell_signaling/70_prepare_su2c.py
python luad_external_validation/stage_02_tcell_signaling/70_compare_clinical.py --cohort GSE161537 --cohort SU2C_MARK
```

The compartment extraction uses [He et al.'s CosMx sections](https://doi.org/10.1038/s41587-022-01483-z)
and their labels from the pinned [SpatialCorpus-110M H5AD](https://huggingface.co/datasets/theislab/SpatialCorpus-110M/blob/5494a62f93d612cbc8a4ef773dc82f6b1e7a1218/nanostring_lung_annotated_filtered.h5ad).
The compartment summary averages section-level fractions within each of the
four LUAD donors. Its outputs in `luad_external_validation/results/61_spatial_compartments/`
support Figure S6 and Table S9.

The clinical preparation scripts use [GSE161537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161537)
and [SU2C-MARK](https://doi.org/10.5281/zenodo.7849582).
The clinical model outputs in `luad_external_validation/results/70_clinical_relevance/`
support Figure 4b and Tables S10–S11.

**Handoff to Stage 3.** Use the paired-donor specificity ranks to order the
two candidate routes. Retain the co-detection, control, and clinical evidence
with their own denominators.
