# Stage 4 — Structural evaluation and proposed pathway blockade

**Author:** Alexander Rahman

Figure 1d summarizes the proposed blockade of the stromal CXCL12–T-cell
CXCR4 pathway. The cognate redocking calculations behind Figure 5 and
Supplementary Table S13 compare returned poses with deposited structures.
The proposed intervention and the structural measurements address distinct
questions.

## Find the evidence

| Script | Purpose | Main output under `luad_external_validation/results/` |
| --- | --- | --- |
| [90_run_mavorixafor.py](90_run_mavorixafor.py) | Replay the frozen 8ZPM mavorixafor search and run the three additional seeds. Audit the executable, search settings and prepared inputs. | `90_docking/` run records and PDBQT poses |
| [90_evaluate_mavorixafor.py](90_evaluate_mavorixafor.py) | Measure symmetry-corrected RMSD in the fixed receptor frame and compare top-ranked and closest returned poses. | `90_docking/run_metrics.csv`, `pose_metrics.csv` |
| [91_prepare_plerixafor.py](91_prepare_plerixafor.py) | Prepare the 8ZPN rigid receptor and the two flexible +4 ligand models. | `91_plerixafor/` experimental reference, input PDBQT files and preparation audit |
| [91_run_plerixafor.py](91_run_plerixafor.py) | Run the three matched Vina seeds per flexible model and record input and output hashes. The same entry point supports the expanded 8ZPN and 8U4P searches. | `91_plerixafor/`, `92_plerixafor_linker_deep/`, `93_plerixafor_8U4P/` run records and poses |
| [91_evaluate_plerixafor.py](91_evaluate_plerixafor.py) | Map the returned atoms to the experimental ligand and measure pose RMSD, ring closure and a pocket contact diagnostic. | Per-search `run_metrics.csv`, `pose_metrics.csv` and representative SDF files |
| [91_run_native_local_only.py](91_run_native_local_only.py) | Repeat the 8ZPN local searches initialized at the experimental ligand coordinates. | `91_plerixafor/native_local_only/summary.json` |
| [91_plot_plerixafor.py](91_plot_plerixafor.py) | Plot representative flexible poses in an orthographic projection. | Per-search `plerixafor_pose_comparison.png` |
| [93_prepare_plerixafor_8u4p.py](93_prepare_plerixafor_8u4p.py) | Extract the 8U4P reference and prepare the linker-N +4 ligand in its own receptor coordinates. | `93_plerixafor_8U4P/` reference, PDBQT files and preparation audit |
| [94_plerixafor_ring_ensemble.py](94_plerixafor_ring_ensemble.py) | Generate RDKit conformers, dock the selected rigid-ring ensemble and evaluate rank, RMSD and ring geometry. | `94_plerixafor_ring_ensemble/` per-conformer, per-seed and representative pose results |
| [render_figure5_pockets.py](render_figure5_pockets.py) | Verify the exact display poses, then render Figure 5b,c in PyMOL with the receptor coordinates retained. | `figures/fig5b_mavorixafor_pocket.png`, `figures/fig5c_plerixafor_pocket.png` |

The [docking source tables](../source_data/docking/) contain the run- and
pose-level results used in the manuscript. The [earlier redocking
guide](../../DOCKING.md#additional-tgfbr1-probe) documents the SB-431542
benchmark using the public 3TZM structure.

The supplementary fixed-pose comparison is released under
[`source_data/docking/fixed_pose_rescoring/`](../source_data/docking/fixed_pose_rescoring/).
AutoDock 4.2.6 `epdb` scored 120 returned mavorixafor poses and 959 returned
rigid-ring plerixafor poses without changing their coordinates or protonation.
The per-pose and per-search tables preserve rankings within each original
search, and `score_only_provenance.json` records the AutoGrid, AutoDock, map and
input hashes. This release maps the fixed outputs and provenance; it does not
include the environment-specific driver that invoked `epdb` or the large grid
map files.

## Setup

Run commands from the repository root. Use Python 3.12, Vina 1.2.7 and the
[baseline docking dependencies](../../requirements/docking.txt). The
plerixafor preparation and evaluation additionally use RDKit 2025.3.6 and
Meeko 0.7.1. Use PyMOL 3.1.9 with NumPy for the pocket views.

```sh
python -m pip install -r requirements/docking.txt rdkit==2025.3.6 meeko==0.7.1
```

## Replay mavorixafor

The [released 8ZPM inputs](frozen_8zpm/README.md) include the original box,
ligand files and receptor. Use the Windows Vina executable from the archived
protocol for a byte-matched replay. The runner verifies its SHA-256 against
the protocol before searching. Run the two commands in the same environment.

```powershell
$Stage = "luad_external_validation/stage_04_structural_evaluation"
$FrozenVina = "C:/path/to/vina_1.2.7_win.exe"
python "$Stage/90_run_mavorixafor.py" --vina $FrozenVina
python "$Stage/90_evaluate_mavorixafor.py"
```

To rerun on a different platform, prepare and run the baseline 8ZPM
protocol first with the platform's Vina 1.2.7 executable using the
[baseline guide](../../DOCKING.md#baseline-structures). Pass its project root
with `--project` and use that same executable for the replay. The
archived manuscript values can be reviewed directly from the source tables.

## Run the plerixafor calculations

Prepare the 8ZPN baseline materials with `python scripts/23_prepare_docking.py`
or supply an existing baseline checkout with `91_prepare_plerixafor.py --project`.
Use the path to your installed Vina 1.2.7 executable below. The examples use a
POSIX shell and separate output directories for each search protocol.

```sh
stage=luad_external_validation/stage_04_structural_evaluation
results=luad_external_validation/results
vina=/path/to/vina

python "$stage/91_prepare_plerixafor.py"
python "$stage/91_run_plerixafor.py" --vina "$vina"
python "$stage/91_evaluate_plerixafor.py"
python "$stage/91_run_native_local_only.py" --vina "$vina"

python "$stage/91_run_plerixafor.py" --vina "$vina" \
  --inputs "$results/91_plerixafor" --output "$results/92_plerixafor_linker_deep" \
  --variant linker_N_plus4 --cpu 7 --exhaustiveness 64 --num-modes 60
python "$stage/91_evaluate_plerixafor.py" \
  --inputs "$results/91_plerixafor" --output "$results/92_plerixafor_linker_deep" \
  --variant linker_N_plus4

mkdir -p "$results/93_plerixafor_8U4P/source"
curl -fL https://files.rcsb.org/download/8U4P.cif -o "$results/93_plerixafor_8U4P/source/8U4P.cif"
curl -fL https://files.rcsb.org/ligands/download/VH6.cif -o "$results/93_plerixafor_8U4P/source/VH6.cif"
python "$stage/93_prepare_plerixafor_8u4p.py"
python "$stage/91_run_plerixafor.py" --vina "$vina" --output "$results/93_plerixafor_8U4P" \
  --variant linker_N_plus4 --cpu 7 --exhaustiveness 64 --num-modes 60
python "$stage/91_evaluate_plerixafor.py" --output "$results/93_plerixafor_8U4P" --variant linker_N_plus4

python "$stage/94_plerixafor_ring_ensemble.py" prepare
python "$stage/94_plerixafor_ring_ensemble.py" run --vina "$vina"
python "$stage/94_plerixafor_ring_ensemble.py" evaluate
```

For Figure 5b,c, run the renderer using the PyMOL interpreter after
generating the 8ZPM and 8ZPN outputs. The renderer checks the seed, pose rank
and RMSD against the manuscript selections. The 8ZPM receptor defaults to
the bundled prepared coordinate file.

```sh
"$PYMOL_PYTHON" "$stage/render_figure5_pockets.py"
```
