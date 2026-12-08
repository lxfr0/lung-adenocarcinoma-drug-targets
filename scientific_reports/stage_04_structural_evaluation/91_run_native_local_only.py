"""Reproduce the two native-start plerixafor diagnostics in Table S13.

Run Vina local optimization from each prepared experimental pose and measure
fixed-frame symmetry-corrected RMSD and cyclam closure distances.

Author: Alexander Rahman
"""

import argparse
from importlib import import_module
import json
from pathlib import Path
import re
import subprocess

import numpy as np


evaluation = import_module("91_evaluate_plerixafor")
RESULTS = Path(__file__).resolve().parents[1] / "results"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vina", type=Path, required=True, help="AutoDock Vina 1.2.7 executable")
    parser.add_argument("--inputs", type=Path, default=RESULTS / "91_plerixafor")
    parser.add_argument("--output", type=Path, help="Defaults to native_local_only under the inputs directory")
    args = parser.parse_args()
    inputs = args.inputs.resolve()
    output = args.output.resolve() if args.output else inputs / "native_local_only"
    vina = args.vina.resolve()
    version = subprocess.run([str(vina), "--version"], capture_output=True, text=True, check=True).stdout
    if "v1.2.7" not in version:
        raise ValueError(f"Expected AutoDock Vina 1.2.7, found {version.strip()}")

    manifest = json.loads((inputs / "preparation_manifest.json").read_text(encoding="utf-8"))
    receptor = inputs / "receptor.pdbqt"
    box = inputs / "box.txt"
    variants = {"secondary_N_plus4", "linker_N_plus4"}
    if manifest["pdb"] != "8ZPN" or {entry["id"] for entry in manifest["variants"]} != variants:
        raise ValueError("Expected the two protonation hypotheses from the 8ZPN preparation")
    if evaluation.sha(receptor) != manifest["receptor_audit"]["pdbqt_sha256"]:
        raise ValueError("Receptor hash differs from the preparation audit")

    native = np.array(manifest["native_heavy_xyz"])
    results = []
    for entry in manifest["variants"]:
        variant = entry["id"]
        ligand = inputs / f"{variant}_ligand.pdbqt"
        if evaluation.sha(ligand) != entry["pdbqt_sha256"]:
            raise ValueError(f"Ligand hash differs from the preparation audit for {variant}")
        folder = output / variant
        folder.mkdir(parents=True, exist_ok=True)
        pose = folder / "poses.pdbqt"
        command = [
            str(vina), "--receptor", str(receptor), "--ligand", str(ligand), "--config", str(box),
            "--scoring", "vina", "--cpu", "1", "--seed", "11", "--local_only", "--out", str(pose),
        ]
        completed = subprocess.run(command, capture_output=True, text=True)
        (folder / "vina.log").write_text(completed.stdout + completed.stderr, encoding="utf-8")
        completed.check_returncode()
        score = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?\d+(?:\.\d+)?)", completed.stdout)
        if not score:
            raise ValueError(f"Missing Vina score in {folder / 'vina.log'}")
        atoms = evaluation.read_atoms(pose.read_text(encoding="utf-8"))
        positions = np.array([atoms[serial][0] for serial in entry["heavy_serials"]])
        maps = np.array(entry["symmetry_maps"], dtype=int)
        rmsd = np.sqrt(np.square(positions[maps] - native).sum(axis=2).mean(axis=1).min())
        closure = [float(np.linalg.norm(positions[a] - positions[b]))
                   for a, b in (bond["indices"] for bond in entry["ring_closures"])]
        results.append({
            "variant": variant,
            "rmsd_A": float(rmsd),
            "vina_score_kcal_mol": float(score[1]),
            "closure_lengths_A": closure,
            "output_sha256": evaluation.sha(pose),
        })
    (output / "summary.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
