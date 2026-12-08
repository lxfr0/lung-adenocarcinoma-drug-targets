"""Evaluate symmetry-corrected heavy-atom RMSD in the fixed 8ZPM receptor frame.

Author: Alexander Rahman
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from openbabel import openbabel as ob


def read_sdf(path):
    conversion = ob.OBConversion()
    conversion.SetInFormat("sdf")
    mol = ob.OBMol()
    if not conversion.ReadFile(mol, str(path)):
        raise ValueError(f"Could not read {path}")
    mol.DeleteHydrogens()
    points = np.array([[atom.GetX(), atom.GetY(), atom.GetZ()] for atom in ob.OBMolAtomIter(mol)])
    return mol, points


def symmetry(mol):
    query = ob.CompileMoleculeQuery(mol)
    mapper = ob.OBIsomorphismMapper.GetInstance(query)
    mappings = ob.vvpairUIntUInt()
    mapper.MapAll(mol, mappings)
    permutations = [[target for src, target in sorted(mapping)] for mapping in mappings]
    expected = list(range(mol.NumAtoms()))
    if not permutations or any(sorted(order) != expected for order in permutations):
        raise ValueError("Invalid ligand graph symmetry mapping")
    return np.array(permutations)


def parse_poses(path, n_atoms):
    poses, atoms = [], {}
    mode = score = None
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            if mode is not None:
                raise ValueError(f"Unclosed model in {path}")
            mode, score, atoms = int(line.split()[1]), None, {}
        elif line.startswith("REMARK VINA RESULT:"):
            score = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")) and line.split()[-1] not in {"H", "HD"}:
            index = int(line[6:11]) - 1
            if index in atoms:
                raise ValueError(f"Duplicate heavy atom in {path}")
            atoms[index] = [float(line[i:i + 8]) for i in (30, 38, 46)]
        elif line.startswith("ENDMDL"):
            if mode != len(poses) + 1 or score is None or set(atoms) != set(range(n_atoms)):
                raise ValueError(f"Invalid pose record in {path}")
            coordinates = np.array([atoms[i] for i in range(n_atoms)])
            if not np.isfinite(score) or not np.isfinite(coordinates).all():
                raise ValueError(f"Non-finite pose data in {path}")
            if poses and score < poses[-1][1] - 0.001:
                raise ValueError(f"Invalid Vina rank order in {path}")
            poses.append((mode, score, coordinates))
            mode = None
    if not poses or mode is not None:
        raise ValueError(f"Empty or truncated output in {path}")
    return poses


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results/90_docking")
    out = parser.parse_args().output
    spec = json.loads((out / "redocking_inputs.json").read_text(encoding="utf-8"))
    input_root = Path(spec.get("input_manifest_root", Path(__file__).resolve().parents[2]))
    folder = out / spec["pair"]
    primary = set(spec["primary_seeds"])
    runs = json.loads((out / "run_manifest.json").read_text(encoding="utf-8"))
    if {run["seed"] for run in runs} != primary | set(spec["additional_seeds"]):
        raise ValueError("Run manifest differs from the planned seeds")
    _, native = read_sdf(folder / "experimental_ligand.sdf")
    ligand, prepared = read_sdf(folder / "pH7p4_reference.sdf")
    if native.shape != (spec["heavy_atoms"], 3) or not np.allclose(native, prepared, atol=0.001, rtol=0):
        raise ValueError("Native and prepared heavy-atom coordinates or order differ")
    permutations = symmetry(ligand)
    with Path(spec["archived_run_metrics"]).open(encoding="utf-8", newline="") as handle:
        frozen = {int(row["seed"]): row for row in csv.DictReader(handle)
                  if row["pair"] == spec["pair"] and row["variant"] == "pH7p4"}
    all_poses, results = [], []
    for run in runs:
        seed = run["seed"]
        seed_set = "frozen_replay" if seed in primary else "additional_seeds"
        path = folder / "runs/pH7p4" / str(seed) / "poses.pdbqt"
        if run["returncode"] != 0 or sha(path) != run["output_sha256"]:
            raise ValueError(f"Vina output or checksum failed for seed {seed}")
        if any(sha(input_root / name) != value for name, value in run["signature"]["inputs"].items()):
            raise ValueError(f"Vina input checksum failed for seed {seed}")
        poses = []
        for mode, score, pose in parse_poses(path, len(native)):
            rmsd = float(np.sqrt(np.mean(np.sum((pose[permutations] - native)**2, axis=2), axis=1)).min())
            poses.append(dict(seed=seed, seed_set=seed_set, mode=mode, score_kcal_mol=score, rmsd_A=rmsd))
        all_poses.extend(poses)
        top = poses[0]
        best = min(poses, key=lambda item: item["rmsd_A"])
        reference = frozen.get(seed, {})
        results.append(dict(
            seed=seed, seed_set=seed_set, returned_poses=len(poses), top_score_kcal_mol=top["score_kcal_mol"],
            top_rmsd_A=top["rmsd_A"], top_within_2A=top["rmsd_A"] <= 2,
            best_sampled_rmsd_A=best["rmsd_A"], best_sampled_mode=best["mode"],
            best_sampled_score_kcal_mol=best["score_kcal_mol"], any_pose_within_2A=best["rmsd_A"] <= 2,
            archived_top_rmsd_A=reference.get("top_pose_rmsd_A", ""), archived_best_rmsd_A=reference.get("best_rmsd_A", ""),
        ))
    write_csv(out / "pose_metrics.csv", all_poses)
    write_csv(out / "run_metrics.csv", results)
    summaries = {}
    for label in ("frozen_replay", "additional_seeds"):
        subset = [row for row in results if row["seed_set"] == label]
        summaries[label] = {
            "seeds": len(subset), "top_within_2A": sum(row["top_within_2A"] for row in subset),
            "any_pose_within_2A": sum(row["any_pose_within_2A"] for row in subset),
            "top_rmsd_range_A": [min(row["top_rmsd_A"] for row in subset), max(row["top_rmsd_A"] for row in subset)],
            "best_sampled_rmsd_range_A": [min(row["best_sampled_rmsd_A"] for row in subset),
                                         max(row["best_sampled_rmsd_A"] for row in subset)],
        }
    summary = dict(graph_automorphisms=len(permutations), pose_recovery=summaries,
                   primary_criterion_met=summaries["frozen_replay"]["top_within_2A"] >= 2)
    (out / "redocking_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
