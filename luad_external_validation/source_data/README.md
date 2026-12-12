# Supplementary Data 1

These files contain the tables and model outputs for the lung adenocarcinoma study.

The baseline_snapshot directory contains the archived aggregate CellPhoneDB and donor-recurrence files used to verify the discovery handoff and freeze candidates. Whole-cohort count matrices are obtained through the study accessions in the stage guides.

- cell_states records cohort coverage, donor-removal tests, frozen signature transfer, discovery signaling, paired tissue, alternate ligand sources, and the original redocking summaries. For Figure 2, kim_tnk_state_composition.csv summarizes Kim atlas annotations within each GenoRefine--Leiden T/NK state, and t_cell_exploratory_calls.csv contains the pooled CellPhoneDB entries.
- benchmarks provides the embedding fits underlying Table 1, the external-cohort Results summary, and the source values for all panels of Supplementary Figure S1.
- donor_scoring contains the frozen candidate set and external donor co-detection, beta-binomial recurrence and cohort-removal summaries.
- donor_controls and communication_consensus contain matched references, permutation tests and LIANA+ outputs.
- spatial_compartments records section and donor T-cell fractions in tumor interior and boundary/stroma for the same four LUAD donors. cosmx_section_map.csv.gz contains the coordinates, compartment and T-cell status of cells shown in the illustrative median-sized section (Lung5_Rep1), using the He CosMx sections and labels distributed through Nicheformer's SpatialCorpus-110M.
- spatial_proximity records region coverage and effects, donor means, pooled intervals, source/platform eligibility and matched APP-CD74 comparisons. Effects are observed minus locally expected frequencies in percentage points. Figure 4a uses the ten-donor 35-µm, one-transcript endpoint; Figure S5 includes the four-donor joint endpoint; Table S15 records eligibility.
- discovery_embedding_sensitivity contains the matched Scanorama and Scanorama + GenoRefine CellPhoneDB calls, donor coverage, focal-route summaries and run provenance used in Table S16.
- clinical contains primary and sensitivity clinical model outputs and endpoint denominators.
- drug_targets contains DGIdb claim records and mechanism curation.
- docking contains run-level and pose-level structural evaluation results and the representative rigid-ring plerixafor structures. `docking/fixed_pose_rescoring/` gives AutoDock4 score-only results for 120 frozen mavorixafor poses and 959 rigid-ring plerixafor poses, with executable and input hashes in `score_only_provenance.json`. Coordinates and protonation were not changed during this independent scoring step.

Column names are preserved from the original analysis exports. Signs and units are defined in the associated manuscript or Supplementary Information. Trace file identifiers and method settings against the manuscript methods and cohort accessions.

## Embedding benchmark files

- `benchmarks/kim_embedding_seed_metrics.csv` is an exact copy of `results/benchmarks/kim_seed_benchmark_v1/seed_metrics.csv` in the analysis project. It contains the fixed PCA fit and five fits each for Harmony, Scanorama, Scanorama with GenoRefine, and scVI (seeds 42–46). Table 1 reports the mean by method.
- `benchmarks/external_embedding_metrics.csv` combines the two seed-42 methods per external cohort from `results/benchmarks/luad_multicohort_v1/<cohort>/metrics.csv`. It retains all exported fit fields and adds the original `cohort` identifier, manuscript `study` name, `accession` and project-relative `source_file`. The nine cohorts match Supplementary Table S1. The original identifiers `Histologic_LUAD_CXG` and `Guo_GSE117570` correspond to Lee and Song, respectively.

- `benchmarks/figure_s1_paired_metrics.csv` retains the seed-42 cohort identifiers, sample counts and paired embedding metrics from `results/validation/luad_multicohort_v1/study_paired_metrics.csv`. The Kim row uses the seed-42 fit for each method. Table 1 reports Kim means over five fits for these methods.
- `benchmarks/figure_s1_edge_recurrence.csv` retains the broad-cell-group records for both plotted pairs from `results/validation/luad_multicohort_v1/study_edge_recurrence.csv`. The plotted fractions use `supporting_donors / evaluable_donors` when at least three donors were evaluable.

In the per-fit files, each row represents one fit. `cells` and `donors` count fitted cells and their donors, and `clusters` counts the Leiden clusters. `annotation_ari` is the adjusted Rand index against reference cell-type labels, `annotation_asw` is the cell-type silhouette score, and `donor_ilisi` is the scaled donor integration local inverse Simpson's index. The external changes compare Scanorama with GenoRefine against Scanorama within each cohort.
