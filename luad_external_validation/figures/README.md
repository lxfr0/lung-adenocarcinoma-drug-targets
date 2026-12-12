# Rebuild the lung adenocarcinoma study figures

Alexander Rahman’s figure scripts use the [released source data](../source_data/) and the input assets in this folder. The commands below were checked with Python 3.12. Run them from the repository root in a Python environment with the packages shown.

```sh
python -m pip install 'numpy==2.4.6' 'matplotlib==3.10.8' 'PyMuPDF==1.28.0'
python luad_external_validation/figures/style_schematics.py
python luad_external_validation/figures/plot_workflow_figure.py
python luad_external_validation/figures/plot_manuscript_figures.py
```

The scripts write the PDFs to `results/luad_external_validation_figures/`. All three accept `--output` for a different destination. Use the same destination for the first two commands so the workflow script can find the recolored intermediate.

| Paper item | Output | Inputs |
| --- | --- | --- |
| Figure 1 | `workflow_connected.pdf` | `assets/lung_workflow.pdf` recolored by `style_schematics.py` and arranged by `plot_workflow_figure.py` |
| Figure 2 | `discovery_states_communication.pdf` | Kim T/NK composition and pooled CellPhoneDB calls in `source_data/cell_states/` |
| Figure 3 | `donor_recurrence.pdf` | Paired-cohort, pooled-recurrence and cohort-omission tables in `source_data/donor_scoring/` |
| Figure 4 | `spatial_clinical.pdf` | Ten-donor CXCL12–CXCR4 effects in `source_data/spatial_proximity/` and clinical estimates in `source_data/clinical/effects.csv` |
| Figure 5 | `docking_combined.pdf` | Redocking tables in `source_data/docking/` and `source_data/cell_states/primary_pose_metrics.csv` with the two archived `assets/fig5*_pocket.png` PyMOL panels |
| Figure 6 | `mechanism_journal.pdf` | `assets/mechanism.pdf` recolored by `style_schematics.py` |
| Figure S4 | `plerixafor_8zpn_rigid_overlay.pdf` | `assets/experimental_8zpn_plerixafor.sdf` and the selected rigid-ring pose coordinates and metrics in `source_data/docking/plerixafor_8zpn_rigid_ensemble/` |
| Figure S5 | `figure_supp_spatial_cxcl12_cxcr4.pdf` | Primary proximity and four-donor joint-distance endpoint in `source_data/spatial_proximity/` |
| Figure S6 | `cosmx_compartment_supplement.pdf` | CosMx map and paired donor fractions in `source_data/spatial_compartments/` |

The 8ZPN SDF preserves the experimental plerixafor atom order and coordinates used to produce the overlays. The archived PyMOL PNG files let reviewers rebuild Figure 5 without rerunning docking. Re-rendering those pocket views from the original model and pose files uses [the PyMOL script](../stage_04_structural_evaluation/render_figure5_pockets.py). The cohort comparison and paired-tissue plots in Figures S1 and S2 originate in the baseline workflow. Figure S3 uses the baseline PyMOL overlays.
