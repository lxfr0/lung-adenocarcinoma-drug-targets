# Prepared 8ZPM replay inputs

These files preserve the prepared CXCR4–mavorixafor input bytes from the
archived Vina 1.2.7 analysis. The receptor and ligand derive from the public
8ZPM structure and the A1D8L chemical component. [8ZPM](https://www.rcsb.org/structure/8ZPM) · [A1D8L](https://www.rcsb.org/ligand/A1D8L)

- `receptor.pdbqt`, `pH7p4_ligand.pdbqt` and `box.txt` are the three inputs to the Vina search.
- `experimental_ligand.sdf` and `pH7p4_reference.sdf` provide coordinates and the ligand graph for the fixed-frame comparison.
- `receptor_completed.pdb` provides receptor coordinates for the Figure 5b rendering.
- `protocol.json` contains the archived search settings and audit, SHA-256 digests, and the executable's public release URL.
- `baseline_run_metrics.csv` contains the three original pH 7.4 runs for the archived seed comparison.
