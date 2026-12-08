"""Test independently generated rigid plerixafor rings against the flexible 8ZPN run.

Author: Alexander Rahman
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib import import_module
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np


VINA = import_module("91_run_plerixafor")
VARIANT = "linker_N_plus4"
EMBED_SEED = 22947
EMBED_COUNT = 256
ENSEMBLE_SIZE = 16
ENERGY_WINDOW = 20.0
CHEM_THREADS = 8


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def ring_distance(pool, anchor, rings, mappings):
    """Measure ring shape independent of the linker and relative ring orientation."""
    residuals = np.zeros((len(pool), len(mappings)))
    for ring in rings:
        fixed = anchor[ring] - anchor[ring].mean(axis=0)
        mobile = pool[:, mappings[:, ring], :]
        mobile -= mobile.mean(axis=-2, keepdims=True)
        left, singular, right = np.linalg.svd(mobile.swapaxes(-2, -1) @ fixed)
        handedness = np.linalg.det(left @ right)
        cross_term = singular[..., 0] + singular[..., 1] + handedness * singular[..., 2]
        residuals += np.square(mobile).sum(axis=(-2, -1)) + np.square(fixed).sum() - 2 * cross_term
    return np.sqrt(np.maximum(residuals.min(axis=1), 0) / sum(map(len, rings)))


def ring_internal_distances(xyz, rings):
    first, second = np.triu_indices(14, k=1)
    return np.concatenate([np.linalg.norm(xyz[ring][first] - xyz[ring][second], axis=1)
                           for ring in rings])


def write_ligand(ligand, conformer, name, output, mappings):
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem

    setup, = MoleculePreparation(rigid_macrocycles=True).prepare(ligand, conformer_id=conformer)
    text, ok, error = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    if not ok:
        raise ValueError(error)
    words = [int(word) for line in text.splitlines() if line.startswith("REMARK INDEX MAP")
             for word in line.split()[3:]]
    index = {i - 1: serial for i, serial in zip(words[::2], words[1::2])}
    heavy = [index[i] for i in range(36)]
    atoms = import_module("91_evaluate_plerixafor").read_atoms(text)
    xyz = ligand.GetConformer(conformer).GetPositions()[:36]
    if len(set(heavy)) != 36 or not np.allclose([atoms[i][0] for i in heavy], xyz, atol=0.0011, rtol=0):
        raise ValueError("PDBQT heavy-atom mapping changed the independently generated conformer")
    branches = sum(line.startswith("BRANCH") for line in text.splitlines())
    if not 0 < branches < 30 or setup.ring_closure_info.bonds_removed:
        raise ValueError("Expected intact rings and a reduced number of rotatable branches")
    if (any(kind in {"G0", "G1", "CG0", "CG1"} for _, kind in atoms.values())
            or any(atoms[heavy[atom.GetIdx()]][1] != "N" for atom in ligand.GetAtoms()
                   if atom.GetFormalCharge() == 1)):
        raise ValueError("Unexpected closure atom or protonated amine atom type")
    ligand_file = output / f"{name}_ligand.pdbqt"
    ligand_file.write_text(text, encoding="utf-8")
    template = Chem.RemoveHs(ligand)
    with Chem.SDWriter(str(output / f"{name}.sdf")) as writer:
        writer.write(template, confId=conformer)
    return dict(id=name, conformer_id=conformer, active_branches=branches, heavy_serials=heavy,
                ligand_sha256=VINA.sha(ligand_file), symmetry_maps=mappings.tolist())


def prepare(inputs, output):
    from importlib.metadata import version

    from rdkit import Chem
    from rdkit.Chem import AllChem

    source = inputs / f"{VARIANT}_reference.sdf"
    topology = Chem.SDMolSupplier(str(source), removeHs=True)[0]
    if topology is None or topology.GetNumAtoms() != 36 or Chem.GetFormalCharge(topology) != 4:
        raise ValueError("Expected the existing 36-heavy-atom linker-N +4 graph")
    topology.RemoveAllConformers()
    Chem.RemoveStereochemistry(topology)
    rings = [list(ring) for ring in topology.GetRingInfo().AtomRings() if len(ring) == 14]
    if len(rings) != 2 or set(rings[0]) & set(rings[1]):
        raise ValueError("Expected two separate cyclam rings")
    mappings = np.array(topology.GetSubstructMatches(topology, uniquify=False), dtype=int)
    ligand = Chem.AddHs(topology)
    params = AllChem.ETKDGv3()
    params.randomSeed = EMBED_SEED
    params.numThreads = CHEM_THREADS
    conformers = tuple(AllChem.EmbedMultipleConfs(ligand, numConfs=EMBED_COUNT, params=params))
    if not conformers or not AllChem.MMFFHasAllMoleculeParams(ligand):
        raise ValueError("Conformer generation did not produce a fully parameterized MMFF ligand")
    energies = AllChem.MMFFOptimizeMoleculeConfs(ligand, numThreads=CHEM_THREADS, maxIters=1000,
                                              mmffVariant="MMFF94s")
    ranked = sorted((energy, conf_id) for conf_id, (status, energy) in zip(conformers, energies)
                    if status == 0 and np.isfinite(energy))
    if not ranked:
        raise ValueError("No MMFF94s minimization converged")
    candidates = [(energy, conf_id) for energy, conf_id in ranked if energy - ranked[0][0] <= ENERGY_WINDOW]
    points = np.array([ligand.GetConformer(conf_id).GetPositions()[:36] for _, conf_id in candidates])
    selected = [0]
    distances = np.full(len(candidates), np.inf)
    while len(selected) < min(ENSEMBLE_SIZE, len(candidates)):
        distances = np.minimum(distances, ring_distance(points, points[selected[-1]], rings, mappings))
        if distances.max() < 1e-4:
            break
        selected.append(int(np.argmax(distances)))

    output.mkdir(parents=True, exist_ok=True)
    files = {}
    for name in ("receptor.pdbqt", "box.txt"):
        shutil.copy2(inputs / name, output / name)
        files[name] = VINA.sha(output / name)
    entries = []
    for number, index in enumerate(selected, start=1):
        energy, conf_id = candidates[index]
        entry = write_ligand(ligand, conf_id, f"conformer_{number:02}", output, mappings)
        entries.append({**entry, "MMFF94s_energy_kcal_mol": float(energy),
                        "MMFF94s_relative_kcal_mol": float(energy - ranked[0][0])})
    write_json(output / "ensemble.json", dict(
        reference="8ZPN", protonation=VARIANT, source_graph_smiles=Chem.MolToSmiles(topology),
        source_graph_file_sha256=VINA.sha(source), copied_inputs=files,
        rdkit_version=version("rdkit"), meeko_version=version("meeko"),
        conformer_method="ETKDGv3 followed by MMFF94s; ligand graph only, all input coordinates removed",
        selection="Minimum-energy conformer followed by farthest-first diversity in the two aligned cyclam ring shapes",
        seed=EMBED_SEED, requested=EMBED_COUNT, embedded=len(conformers), converged=len(ranked),
        energy_window_kcal_mol=ENERGY_WINDOW, candidate_count=len(candidates), rings=rings, entries=entries,
    ))
    print(f"Prepared {len(entries)} rigid-ring conformers from {len(conformers)} embeddings. "
          f"Active branches: {sorted({entry['active_branches'] for entry in entries})}", flush=True)


def run(output, vina, workers):
    manifest = json.loads((output / "ensemble.json").read_text(encoding="utf-8"))
    version = subprocess.run([str(vina), "--version"], capture_output=True, text=True, check=True).stdout
    if "v1.2.7" not in version:
        raise ValueError(f"Expected the original Vina 1.2.7, found {version}")
    common = {str(vina): VINA.sha(vina)}
    for name, expected_hash in manifest["copied_inputs"].items():
        path = output / name
        if VINA.sha(path) != expected_hash:
            raise ValueError(f"Changed receptor or docking box: {path}")
        common[str(path)] = expected_hash
    jobs = []
    for item in manifest["entries"]:
        name = item["id"]
        path = output / f"{name}_ligand.pdbqt"
        if VINA.sha(path) != item["ligand_sha256"]:
            raise ValueError(f"Changed conformer input: {path}")
        for seed in VINA.SEEDS:
            signature = dict(files={**common, str(path): item["ligand_sha256"]},
                             settings=VINA.SETTINGS, scoring="vina", seed=seed)
            jobs.append((output, output, vina, name, seed, signature))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        records = list(pool.map(lambda job: VINA.dock(*job), jobs))
    write_json(output / "run_manifest.json", records)


def evaluate(inputs, output):
    from rdkit import Chem

    PREP = import_module("91_evaluate_plerixafor")

    manifest = json.loads((output / "ensemble.json").read_text(encoding="utf-8"))
    reference_info = json.loads((inputs / "preparation_manifest.json").read_text(encoding="utf-8"))
    native = np.array(reference_info["native_heavy_xyz"])
    original, = [item for item in reference_info["variants"] if item["id"] == VARIANT]
    entries = {item["id"]: item for item in manifest["entries"]}
    runs = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
    expected = {(name, seed) for name in entries for seed in VINA.SEEDS}
    if len(runs) != len(expected) or {(item["variant"], item["seed"]) for item in runs} != expected:
        raise ValueError("Incomplete ensemble runs")
    native_mappings = np.array(original["symmetry_maps"], dtype=int)
    templates = {name: Chem.SDMolSupplier(str(output / f"{name}.sdf"), removeHs=True)[0] for name in entries}
    shapes = np.array([template.GetConformer().GetPositions() for template in templates.values()])
    rings = manifest["rings"]
    all_heavy = [list(range(len(native)))]
    coverage = ring_distance(shapes, native, rings, native_mappings)
    aligned_ligand = ring_distance(shapes, native, all_heavy, native_mappings)
    references = {name: float(value) for name, value in zip(templates, coverage)}
    pairwise_ring = np.concatenate([ring_distance(shapes[i + 1:], xyz, rings, native_mappings)
                                    for i, xyz in enumerate(shapes[:-1])])
    pairwise_ligand = np.concatenate([ring_distance(shapes[i + 1:], xyz, all_heavy, native_mappings)
                                      for i, xyz in enumerate(shapes[:-1])])
    diagnostics = [
        dict(variant=name, starting_ring_shape_rmsd_A=references[name],
             starting_aligned_ligand_rmsd_A=float(aligned_ligand[i]),
             MMFF94s_relative_kcal_mol=entries[name]["MMFF94s_relative_kcal_mol"])
        for i, name in enumerate(templates)
    ]
    PREP.csv_rows(output / "conformer_diagnostics.csv", diagnostics)
    acid_oxygens = PREP.oxygen_sites(inputs / "receptor_completed.pdb")
    nitrogens = [atom.GetIdx() for atom in next(iter(templates.values())).GetAtoms() if atom.GetAtomicNum() == 7]
    all_poses, summaries = [], []
    for record in runs:
        name, seed = record["variant"], record["seed"]
        entry = entries[name]
        if not np.array_equal(np.array(entry["symmetry_maps"]), native_mappings):
            raise ValueError("The ensemble must use the same atom symmetry maps as the baseline")
        path = output / "runs" / name / str(seed) / "poses.pdbqt"
        if record["returncode"] or VINA.sha(path) != record["output_sha256"]:
            raise ValueError(f"Vina output hash mismatch: {path}")
        if any(VINA.sha(PREP.local_path(file)) != digest for file, digest in record["signature"]["files"].items()):
            raise ValueError(f"Run has altered inputs: {path}")
        input_atoms = PREP.read_atoms((output / f"{name}_ligand.pdbqt").read_text())
        input_xyz = np.array([input_atoms[i][0] for i in entry["heavy_serials"]])
        input_ring_distances = ring_internal_distances(input_xyz, rings)
        poses = []
        for mode, score, atoms in PREP.parse_modes(path.read_text()):
            if set(atoms) != set(input_atoms) or any(atoms[i][1] != input_atoms[i][1] for i in atoms):
                raise ValueError(f"Pose atom mapping changed: {path} mode {mode}")
            xyz = np.array([atoms[i][0] for i in entry["heavy_serials"]])
            deviations = np.square(xyz[native_mappings] - native).sum(axis=2).mean(axis=1)
            ring_deviation = np.abs(ring_internal_distances(xyz, rings) - input_ring_distances).max()
            if ring_deviation > 0.004:
                raise ValueError(f"Rigid-ring geometry changed beyond PDBQT rounding: {path} mode {mode}")
            row = dict(variant=name, seed=seed, mode=mode, vina_score_kcal_mol=score,
                       fixed_frame_rmsd_A=float(np.sqrt(deviations.min())),
                       max_ring_distance_change_A=float(ring_deviation),
                       **PREP.contacts(xyz, nitrogens, acid_oxygens))
            poses.append((row, xyz))
        top = poses[0][0]
        best = min(poses, key=lambda pair: pair[0]["fixed_frame_rmsd_A"])[0]
        all_poses.extend(poses)
        summaries.append(dict(variant=name, seed=seed, poses=len(poses),
                              top_rmsd_A=top["fixed_frame_rmsd_A"], top_score_kcal_mol=top["vina_score_kcal_mol"],
                              closest_rmsd_A=best["fixed_frame_rmsd_A"], closest_rank=best["mode"],
                              starting_ring_shape_rmsd_A=references[name]))
    PREP.csv_rows(output / "pose_metrics.csv", [row for row, _ in all_poses])
    PREP.csv_rows(output / "run_metrics.csv", summaries)
    per_seed = []
    for seed in VINA.SEEDS:
        seed_rows = [row for row in summaries if row["seed"] == seed]
        nearest = min(seed_rows, key=lambda row: row["closest_rmsd_A"])
        closest_first = min(seed_rows, key=lambda row: row["top_rmsd_A"])
        returned = [row for row, _ in all_poses if row["seed"] == seed]
        closest_pose = min(returned, key=lambda row: row["fixed_frame_rmsd_A"])
        lowest_score = min(row["vina_score_kcal_mol"] for row in returned)
        lowest_ties = [row for row in returned if row["vina_score_kcal_mol"] == lowest_score]
        closest_score = closest_pose["vina_score_kcal_mol"]
        per_seed.append(dict(seed=seed, returned_poses=sum(row["poses"] for row in seed_rows),
                             closest_conformer=nearest["variant"], closest_rmsd_A=nearest["closest_rmsd_A"],
                             closest_mode_within_run=nearest["closest_rank"],
                             top_in_same_run_rmsd_A=nearest["top_rmsd_A"],
                             closest_rank_one_rmsd_A=closest_first["top_rmsd_A"],
                             closest_rank_one_conformer=closest_first["variant"],
                             lowest_raw_vina_score=lowest_score, lowest_raw_score_ties=len(lowest_ties),
                             lowest_raw_score_min_rmsd_A=min(row["fixed_frame_rmsd_A"] for row in lowest_ties),
                             lowest_raw_score_max_rmsd_A=max(row["fixed_frame_rmsd_A"] for row in lowest_ties),
                             closest_pose_pooled_raw_score_rank=1 + sum(
                                 row["vina_score_kcal_mol"] < closest_score for row in returned),
                             closest_pose_pooled_raw_score_ties=sum(
                                 row["vina_score_kcal_mol"] == closest_score for row in returned)))
    PREP.csv_rows(output / "seed_metrics.csv", per_seed)
    closest = min(all_poses, key=lambda pair: pair[0]["fixed_frame_rmsd_A"])
    same_run_top, = [pair for pair in all_poses if pair[0]["variant"] == closest[0]["variant"]
                     and pair[0]["seed"] == closest[0]["seed"] and pair[0]["mode"] == 1]
    closest_top = min((pair for pair in all_poses if pair[0]["mode"] == 1),
                      key=lambda pair: pair[0]["fixed_frame_rmsd_A"])
    selections = []
    for label, (row, xyz) in (("closest_returned", closest), ("top_ranked_in_closest_run", same_run_top),
                              ("closest_of_rank_one", closest_top)):
        PREP.export_pose(templates[row["variant"]], xyz, row, output / f"{label}.sdf")
        selections.append({**row, "selection": label})
    PREP.csv_rows(output / "selected_pose_metrics.csv", selections)
    summary = dict(reference="8ZPN", runs=len(runs), returned_poses=len(all_poses),
                   selected_poses=selections, closest_starting_ring_shape_rmsd_A=min(references.values()),
                   closest_starting_aligned_ligand_rmsd_A=float(aligned_ligand.min()),
                   pairwise_ring_rmsd_min_median_max_A=[float(stat(pairwise_ring))
                                                       for stat in (np.min, np.median, np.max)],
                   pairwise_aligned_ligand_rmsd_min_median_max_A=[float(stat(pairwise_ligand))
                                                                 for stat in (np.min, np.median, np.max)],
                   max_ring_distance_change_A=max(row["max_ring_distance_change_A"] for row, _ in all_poses),
                   top_ranked_rmsd_range_A=[min(row["top_rmsd_A"] for row in summaries),
                                            max(row["top_rmsd_A"] for row in summaries)])
    write_json(output / "evaluation.json", summary)
    print(json.dumps(summary, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "run", "evaluate"))
    parser.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parents[1] / "results/91_plerixafor")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results/94_plerixafor_ring_ensemble")
    parser.add_argument("--vina", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    options = parser.parse_args()
    inputs, output = options.inputs.resolve(), options.output.resolve()
    if options.phase == "prepare":
        if (output / "ensemble.json").exists():
            parser.error("Prepared ensemble already exists. Use a separate output directory for a new preparation.")
        prepare(inputs, output)
    elif options.phase == "run":
        if options.vina is None or options.workers < 1:
            parser.error("The run phase requires --vina and at least one worker.")
        run(output, options.vina.resolve(), options.workers)
    else:
        evaluate(inputs, output)


if __name__ == "__main__":
    main()
