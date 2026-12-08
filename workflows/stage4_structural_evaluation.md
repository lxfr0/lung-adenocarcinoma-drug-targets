# Stage 4 — Structural Evaluation

## Current manuscript

Use the [current Stage 4 guide](../luad_external_validation/stage_04_structural_evaluation/README.md)
for Figure 5, Supplementary Figure S4, and Supplementary Tables S13–S14. The
baseline mavorixafor and TGFBR1 probe workflows below also support the
overlays in Supplementary Figure S3.

## Code branches

- **Baseline preparation and redocking:** Stages 23, 23a, 23b and 24–27.
- **CXCR4 scoring sensitivity:** Stages 28–36.
- **CellPhoneDB/DGIdb-directed TGFBR1 probe:** Stage 39.

The baseline structural calculations and CellPhoneDB screen were independent computational branches. Stage 38 later cross-references the baseline pose summaries, while Stage 39 uses the Stage 38 records to lock and evaluate TGFBR1–SB-431542.

## Environments

This stage uses the docking chemistry environment, a PyMOL-capable interpreter, AutoDock Vina and optionally the AutoGrid/C++ toolchain. Follow [DOCKING.md](../DOCKING.md). The helpers are `scripts/docking_chemistry.py`, `scripts/docking_tools.py` and `scripts/build_autogrid_linux.sh`.

## Local numbered-script outputs

The CXCR4 scoring and AutoDock4 sensitivity directories contain archived
diagnostics. The manuscript's plerixafor ensemble results come from the
current Stage 4 scripts and the associated released tables.

- `results/docking/redocking_v1/pose_metrics.csv`
- `results/docking/redocking_v1/run_metrics.csv`
- `results/docking/redocking_v1/pair_summary.csv`
- `results/docking/redocking_v1/pymol/`
- `results/docking/cxcr4_revision_v2/`
- `results/docking/cxcr4_ad4_v3/`
- `results/docking/cellphonedb_dgidb_probe_v1/protocol.json`
- `results/docking/cellphonedb_dgidb_probe_v1/pose_metrics.csv`
- `results/docking/cellphonedb_dgidb_probe_v1/run_metrics.csv`
- `results/docking/cellphonedb_dgidb_probe_v1/pair_summary.csv`
- `results/docking/cellphonedb_dgidb_probe_v1/pymol/`
