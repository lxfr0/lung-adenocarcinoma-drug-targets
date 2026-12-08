"""Measure fixed-frame VH6 pose recovery and cyclam closure.

Author: Alexander Rahman
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path, PureWindowsPath

import numpy as np


CLOSURE_LENGTH_TOLERANCE = 0.35
REFERENCE_RMSD = 2.0


def read_atoms(text):
    return {
        int(line[6:11]): (np.array([float(line[i:i + 8]) for i in (30, 38, 46)]), line.split()[-1])
        for line in text.splitlines() if line.startswith(("ATOM  ", "HETATM"))
    }


def parse_modes(text):
    records = text.split("ENDMDL")
    if records[-1].strip():
        raise ValueError("Incomplete final Vina model")
    modes = []
    for model in records[:-1]:
        lines = model.splitlines()
        rank, = [int(line.split()[1]) for line in lines if line.startswith("MODEL")]
        score, = [float(line.split()[3]) for line in lines if line.startswith("REMARK VINA RESULT:")]
        modes.append((rank, score, read_atoms(model)))
    if not modes or [rank for rank, _, _ in modes] != list(range(1, len(modes) + 1)):
        raise ValueError("Invalid Vina pose rank list")
    if any(b[1] < a[1] - 0.001 for a, b in zip(modes, modes[1:])):
        raise ValueError("Vina score order differs from pose ranks")
    return modes


def glue_pairs(atoms):
    pairs = []
    for index, (position, kind) in atoms.items():
        if kind not in {"G0", "G1"}:
            continue
        matches = [serial for serial, (xyz, atom_type) in atoms.items()
                   if atom_type == "C" + kind and np.linalg.norm(position - xyz) < 0.002]
        if len(matches) != 1:
            raise ValueError("A closure dummy has no unique corresponding real atom")
        pairs.append((index, matches[0]))
    if len(pairs) != 4:
        raise ValueError("Expected four macrocycle closure dummies")
    return pairs


def oxygen_sites(path, chain="R", contact_atoms=None):
    if contact_atoms is None:
        contact_atoms = {"270": "OD1 OD2", "296": "OE1 OE2"}
    expected = {int(number): set(names.split()) for number, names in contact_atoms.items()}
    acidic = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        number = int(line[22:26])
        name = line[12:16].strip()
        if number in expected and name in expected[number]:
            acidic.setdefault(number, {})[name] = [float(line[i:i + 8]) for i in (30, 38, 46)]
    if set(acidic) != set(expected) or any(set(acidic[number]) != names for number, names in expected.items()):
        raise ValueError(f"Missing contact oxygens in auth chain {chain}: {contact_atoms}")
    return {number: np.array(list(points.values())) for number, points in acidic.items()}


def contacts(points, nitrogens, acids):
    return {
        f"N_to_R{number}_oxygen_A": float(np.linalg.norm(points[nitrogens, None, :] - xyz, axis=2).min())
        for number, xyz in acids.items()
    }


def csv_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def export_pose(template, coords, row, path):
    from rdkit import Chem

    molecule = Chem.Mol(template)
    conformer = molecule.GetConformer()
    for index, position in enumerate(coords):
        conformer.SetAtomPosition(index, tuple(float(x) for x in position))
    molecule.SetProp("_Name", f"{row['variant']} seed {row['seed']} mode {row['mode']}")
    for key, value in row.items():
        molecule.SetProp(key, str(value))
    writer = Chem.SDWriter(str(path))
    writer.write(molecule)
    writer.close()


def local_path(name):
    path = PureWindowsPath(name)
    if Path(name).drive == "" and path.drive.endswith(":"):
        return Path("/mnt") / path.drive[0].lower() / Path(*path.parts[1:])
    return Path(name)


def evaluate_run(run, entry, output, native, nitrogens, acids, ligand_atoms, glue):
    name, seed = run["variant"], run["seed"]
    path = output / "runs" / name / str(seed) / "poses.pdbqt"
    if run["returncode"] or sha(path) != run["output_sha256"]:
        raise ValueError(f"Run failed its output hash check: {path}")
    if any(sha(local_path(key)) != digest for key, digest in run["signature"]["files"].items()):
        raise ValueError(f"Run has altered inputs: {path}")
    permutations = np.array(entry["symmetry_maps"], dtype=int)
    if len(permutations) == 0 or not np.all(np.sort(permutations, axis=1) == np.arange(len(native))):
        raise ValueError(f"Invalid graph symmetry for {name}")
    evaluated = []
    for rank, score, atoms in parse_modes(path.read_text()):
        if set(atoms) != set(ligand_atoms) or any(atoms[i][1] != ligand_atoms[i][1] for i in atoms):
            raise ValueError(f"Vina output has a different atom mapping: {path}")
        positions = np.array([atoms[index][0] for index in entry["heavy_serials"]])
        rmsd = float(np.sqrt(np.mean(np.sum((positions[permutations] - native)**2, axis=2), axis=1)).min())
        lengths = [float(np.linalg.norm(positions[a] - positions[b]))
                   for a, b in (bond["indices"] for bond in entry["ring_closures"])]
        error = max(abs(length - bond["native_distance_A"]) for length, bond in zip(lengths, entry["ring_closures"]))
        glue_gap = max(float(np.linalg.norm(atoms[a][0] - atoms[b][0])) for a, b in glue)
        row = dict(variant=name, seed=seed, mode=rank, vina_score_kcal_mol=score, fixed_frame_rmsd_A=rmsd,
                   closure_bond_1_A=lengths[0], closure_bond_2_A=lengths[1], max_closure_length_error_A=error,
                   max_glue_gap_A=glue_gap, passes_closure=error <= CLOSURE_LENGTH_TOLERANCE,
                   **contacts(positions, nitrogens, acids))
        evaluated.append((row, positions))
    top = evaluated[0][0]
    closed = [row for row, _ in evaluated if row["passes_closure"]]
    nearest = min(closed, key=lambda row: row["fixed_frame_rmsd_A"], default=None)
    raw_best = min((row for row, _ in evaluated), key=lambda row: row["fixed_frame_rmsd_A"])
    metrics = dict(
        variant=name, seed=seed, poses=len(evaluated), closure_passes=len(closed),
        top_rmsd_A=top["fixed_frame_rmsd_A"], top_score_kcal_mol=top["vina_score_kcal_mol"],
        top_passes_closure=top["passes_closure"], best_sampled_rmsd_A=raw_best["fixed_frame_rmsd_A"],
        best_sampled_rank=raw_best["mode"], best_closed_rmsd_A=nearest["fixed_frame_rmsd_A"] if nearest else "",
        best_closed_rank=nearest["mode"] if nearest else "",
        top_closed_within_2A=top["passes_closure"] and top["fixed_frame_rmsd_A"] <= REFERENCE_RMSD,
        any_closed_within_2A=any(row["fixed_frame_rmsd_A"] <= REFERENCE_RMSD for row in closed),
    )
    return evaluated, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=Path(__file__).resolve().parents[1] / "results/91_plerixafor", type=Path)
    parser.add_argument("--inputs", type=Path, help="Directory containing the original receptor and ligand preparation")
    parser.add_argument("--variant", choices=("secondary_N_plus4", "linker_N_plus4"))
    options = parser.parse_args()
    from rdkit import Chem

    output = options.output.resolve()
    inputs = options.inputs.resolve() if options.inputs else output
    manifest = json.loads((inputs / "preparation_manifest.json").read_text(encoding="utf-8"))
    runs = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
    entries = [entry for entry in manifest["variants"] if options.variant in (None, entry["id"])]
    expected = {(entry["id"], seed) for entry in entries for seed in (11, 29, 47)}
    if not entries or len(runs) != len(expected) or {(run["variant"], run["seed"]) for run in runs} != expected:
        raise ValueError("Expected three matched seeds per protonation hypothesis")
    native = np.array(manifest["native_heavy_xyz"])
    reference = Chem.SDMolSupplier(str(inputs / "experimental_ligand.sdf"))[0]
    nitrogens = [atom.GetIdx() for atom in reference.GetAtoms() if atom.GetAtomicNum() == 7]
    acids = oxygen_sites(inputs / "receptor_completed.pdb", manifest["auth_chain"], manifest.get("acidic_contacts"))
    pose_dir = output / "selected_poses"
    pose_dir.mkdir(exist_ok=True)
    all_poses, run_metrics, selections = [], [], []
    for entry in entries:
        name = entry["id"]
        ligand_file = inputs / f"{name}_ligand.pdbqt"
        ligand_atoms = read_atoms(ligand_file.read_text())
        if len(ligand_atoms) < 40 or sha(ligand_file) != entry["pdbqt_sha256"]:
            raise ValueError(f"Ligand input does not match the macrocycle audit: {name}")
        glue = glue_pairs(ligand_atoms)
        template = Chem.SDMolSupplier(str(inputs / f"{name}_reference.sdf"))[0]
        if template is None or template.GetNumAtoms() != len(native) or Chem.GetFormalCharge(template) != 4:
            raise ValueError(f"Invalid heavy-atom SDF template: {name}")
        representatives = []
        group = [item for item in runs if item["variant"] == name]
        for run in group:
            evaluated, metrics = evaluate_run(run, entry, output, native, nitrogens, acids, ligand_atoms, glue)
            representatives.extend(evaluated)
            run_metrics.append(metrics)
        all_poses.extend(row for row, _ in representatives)
        choices = [
            ("top_ranked", min((item for item in representatives if item[0]["mode"] == 1),
                               key=lambda item: item[0]["vina_score_kcal_mol"])),
            ("best_sampled", min(representatives, key=lambda item: item[0]["fixed_frame_rmsd_A"])),
        ]
        closed = [item for item in representatives if item[0]["passes_closure"]]
        if closed:
            best_closed = min(closed, key=lambda item: item[0]["fixed_frame_rmsd_A"])
            if best_closed[0] != choices[1][1][0]:
                choices.append(("best_closed", best_closed))
        for label, (row, coords) in choices:
            path = pose_dir / f"{name}_{label}.sdf"
            export_pose(template, coords, row, path)
            selections.append({**row, "selection": label, "sdf": str(path.relative_to(output))})
    csv_rows(output / "pose_metrics.csv", all_poses)
    csv_rows(output / "run_metrics.csv", run_metrics)
    csv_rows(output / "selected_pose_metrics.csv", selections)
    summary = dict(reference=manifest["pdb"], native_contacts=contacts(native, nitrogens, acids), selected_poses=selections,
                   closure_length_tolerance_A=CLOSURE_LENGTH_TOLERANCE, rmsd_reference_A=REFERENCE_RMSD)
    (output / "evaluation.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    for row in run_metrics:
        print(row["variant"], row["seed"], "top", round(row["top_rmsd_A"], 3),
              "best", round(row["best_sampled_rmsd_A"], 3), "closed", row["closure_passes"])


if __name__ == "__main__":
    main()
