# Reproduce the structural redocking and PyMOL overlays

Use Python 3.12 and AutoDock Vina 1.2.7. The study used Open Babel through `openbabel-wheel==3.1.1.23`, `gemmi==0.7.5`, `numpy==2.4.6` and `requests==2.32.5`. Install Vina on your command search path or set `VINA_EXE` to its full executable path. For rendering and side-chain modeling, use a Python interpreter that can import `pymol`. [Vina 1.2.7](https://github.com/ccsb-scripps/AutoDock-Vina/releases/tag/v1.2.7) · [PyMOL](https://pymol.org/)

From the repository root in a Linux or WSL shell, create the chemistry environment and point `PYMOL_PYTHON` at your PyMOL interpreter.

```sh
python3.12 -m venv .venv-docking
.venv-docking/bin/python -m pip install openbabel-wheel==3.1.1.23 gemmi==0.7.5 numpy==2.4.6 requests==2.32.5
DOCK=.venv-docking/bin/python
export PYMOL_PYTHON="$(command -v python3)"
"$PYMOL_PYTHON" -c 'import pymol'
vina --version
```

## Baseline structures

The first preparation pass downloads the experimental coordinates and chemical component definitions from RCSB PDB. PyMOL then proposes any missing side-chain atoms. The second preparation pass incorporates those atoms before the input audit and docking.

```sh
"$DOCK" scripts/23_prepare_docking.py
"$PYMOL_PYTHON" scripts/23a_model_missing_sidechains.py
"$DOCK" scripts/23_prepare_docking.py
"$DOCK" scripts/23b_audit_docking_inputs.py
"$DOCK" scripts/24_run_redocking.py
"$DOCK" scripts/25_evaluate_redocking.py
"$PYMOL_PYTHON" scripts/26_make_pymol_views.py
```

The baseline output is `results/docking/redocking_v1/`. Stage 38 reads `pair_summary.csv` from this directory. The 8ZPN plerixafor structure is included as an experimental view. Only mavorixafor was redocked in the primary CXCR4 test. [8ZPM](https://www.rcsb.org/structure/8ZPM) · [8ZPN](https://www.rcsb.org/structure/8ZPN)

## Additional TGFBR1 probe

After stage 38, the next commands read its DGIdb claims and CellPhoneDB endpoint evidence, verify the TGFBR1–SB-431542 match and evaluate the pose in the experimental complex. [3TZM](https://www.rcsb.org/structure/3TZM)

```sh
PROBE=results/docking/cellphonedb_dgidb_probe_v1
RAW=data/external/docking_structures_cellphonedb_v1
"$DOCK" scripts/39_redock_cellphonedb_dgidb_probe.py prepare
"$PYMOL_PYTHON" scripts/23a_model_missing_sidechains.py --output-dir "$PROBE"
"$DOCK" scripts/39_redock_cellphonedb_dgidb_probe.py prepare
"$DOCK" scripts/23b_audit_docking_inputs.py --output-dir "$PROBE" --raw-dir "$RAW"
"$DOCK" scripts/39_redock_cellphonedb_dgidb_probe.py dock
"$PYMOL_PYTHON" scripts/26_make_pymol_views.py --output-dir "$PROBE"
```

The probe directory contains the individual pose measurements, the seed-level and pair-level summaries, and the `pymol/` subdirectory with the overlay images and sessions. The primary measure is the symmetry-corrected heavy-atom RMSD of the top-scoring pose in the fixed receptor frame.

## Optional CXCR4 scoring sensitivity

The sensitivity experiment uses the prepared 8ZPM model and a second CXCR4 complex, 3ODU, to check how pose ranking changes with histidine assignment and scoring function. Stage 31 records the selection on 8ZPM before evaluating 3ODU. For the archived result the transfer-control run used the baseline protocol. The following commands read the choice from your own run. [PDB 3ODU](https://www.rcsb.org/structure/3ODU)

```sh
"$DOCK" -m pip install matplotlib==3.10.8
"$DOCK" scripts/25a_diagnose_failed_redocking.py
"$DOCK" scripts/27_report_docking.py
"$DOCK" scripts/28_prepare_cxcr4_revision.py
"$DOCK" scripts/32_audit_cxcr4_revision.py
"$DOCK" scripts/29_run_cxcr4_revision.py --protocols vinardo_HIE vina_HID vinardo_HID
"$DOCK" scripts/31_evaluate_cxcr4_revision.py --lock
selected=$("$DOCK" -c 'import json; print(json.load(open("results/docking/cxcr4_revision_v2/selection_lock.json")).get("selected_protocol") or "vina_HIE")')
protocols=(vina_HIE)
if [[ "$selected" != vina_HIE ]]; then protocols+=("$selected"); fi
"$DOCK" scripts/29_run_cxcr4_revision.py --target IT1t_3ODU --protocols "${protocols[@]}"
"$DOCK" scripts/31_evaluate_cxcr4_revision.py --target IT1t_3ODU
"$DOCK" scripts/33_diagnose_cxcr4_revision.py
"$PYMOL_PYTHON" scripts/34_make_cxcr4_views.py
"$DOCK" scripts/35_report_cxcr4_revision.py
```

For the additional AutoDock4 scoring comparison on Linux, set `AUTOGRID_SOURCE` to the unpacked AutoGrid 4.2.9 source directory and `AUTOGRID_EXE` to the absolute output path for the executable. The build requires a C++ compiler. With the baseline and sensitivity summaries complete, run `bash scripts/build_autogrid_linux.sh`, `"$DOCK" scripts/30_prepare_autogrid_inputs.py` and `"$DOCK" scripts/36_run_cxcr4_ad4.py` in that order. [AutoGrid source](https://github.com/ccsb-scripps/AutoGrid)
