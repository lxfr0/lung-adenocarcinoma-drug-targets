# Stage 4 — Structural Evaluation

## Paper scope

This group supports Figure 5, the structural fields in Table II and Supplementary Section S6 / Table S7.

## Code branches

- **Baseline preparation and redocking:** Stages 23, 23a, 23b and 24–27.
- **CXCR4 scoring sensitivity:** Stages 28–36.
- **CellPhoneDB/DGIdb-directed TGFBR1 probe:** Stage 39.

The baseline structural calculations and CellPhoneDB screen were independent computational branches. Stage 38 later cross-references the baseline pose summaries, while Stage 39 uses the Stage 38 records to lock and evaluate TGFBR1–SB-431542.

## Environments

This stage uses the docking chemistry environment, a PyMOL-capable interpreter, AutoDock Vina and optionally the AutoGrid/C++ toolchain. Follow [DOCKING.md](../DOCKING.md). The helpers are `scripts/docking_chemistry.py`, `scripts/docking_tools.py` and `scripts/build_autogrid_linux.sh`.

## Primary artifacts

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
