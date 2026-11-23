"""
Author: Alexander Rahman
Purpose: Measure cognate redocking accuracy in the experimental receptor frame.
Inputs: Vina poses and hashes, native ligand geometry, ligand graphs and prepared receptors.
Outputs: Pose, run, pair and contact tables, evaluation.json and representative seed-11 poses.
"""

from pathlib import Path
import csv, importlib.util, json
import numpy as np

spec = importlib.util.spec_from_file_location(
    "preparation", Path(__file__).with_name("23_prepare_docking.py")
)
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)
ob = prep.ob
ROOT = prep.ROOT
OUT = prep.OUT


def parse_poses(path, n_atoms):
    poses = []
    current = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("MODEL"):
            current = {"mode": int(line.split()[1]), "atoms": {}}
        elif line.startswith("REMARK VINA RESULT:"):
            assert current is not None
            current["score"] = float(line.split()[3])
        elif line.startswith(("ATOM  ", "HETATM")) and line.split()[-1] not in ["H", "HD"]:
            idx = int(line[6:11]) - 1
            assert idx not in current["atoms"]
            current["atoms"][idx] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        elif line.startswith("ENDMDL"):
            assert set(current["atoms"]) == set(range(n_atoms)), "Missing or renumbered heavy atoms"
            current["xyz"] = np.array([current["atoms"][i] for i in range(n_atoms)])
            assert np.isfinite(current["xyz"]).all() and np.isfinite(current["score"])
            poses.append(current)
            current = None
    assert poses and current is None, "Truncated/empty docking output"
    assert [p["mode"] for p in poses] == list(range(1, len(poses) + 1))
    assert all(poses[i]["score"] <= poses[i + 1]["score"] + 0.001 for i in range(len(poses) - 1))
    return poses


def automorphisms(mol):
    """Enumerate symmetry-equivalent ligand atom mappings allowed by the molecular graph."""
    heavy = ob.OBMol(mol)
    heavy.DeleteHydrogens()
    query = ob.CompileMoleculeQuery(heavy)
    mapper = ob.OBIsomorphismMapper.GetInstance(query)
    mappings = ob.vvpairUIntUInt()
    mapper.MapAll(heavy, mappings)
    permutations = []
    for mapping in mappings:
        d = dict(mapping)
        p = [d[i] for i in range(heavy.NumAtoms())]
        assert sorted(p) == list(range(heavy.NumAtoms()))
        permutations.append(p)
    assert permutations
    return np.array(permutations, dtype=int)


def fixed_frame_rmsd(reference, pose, permutations):
    # Deliberately no Kabsch fit or centering: displaced poses must score badly.
    """Choose the lowest heavy-atom RMSD across symmetry mappings without aligning the ligand."""
    return float(
        np.sqrt(
            np.mean(np.sum((pose[permutations] - reference[None, :, :]) ** 2, axis=2), axis=1)
        ).min()
    )


def write_csv(path, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def residue_contacts(structure, xyz, cutoff=5):
    contacts = {}
    for chain in structure[0]:
        for residue in chain:
            points = np.array(
                [[a.pos.x, a.pos.y, a.pos.z] for a in residue if not a.element.is_hydrogen]
            )
            distance = float(np.linalg.norm(points[:, None, :] - xyz[None, :, :], axis=2).min())
            if distance <= cutoff:
                contacts[f"{chain.name}:{residue.name}{residue.seqid}"] = distance
    return contacts


def main():
    pairs = json.loads((OUT / "preparation_manifest.json").read_text())
    rows = []
    runs = []
    summaries = []
    contacts = []
    for pair in pairs:
        if not pair["ready"]:
            continue
        folder = OUT / pair["id"]
        structure = prep.gemmi.read_structure(str(folder / "receptor_completed.pdb"))
        native = prep.coords(prep.read_mol("sdf", folder / "experimental_ligand.sdf"))
        native_contacts = residue_contacts(structure, native)
        for variant in pair["variants"]:
            reference = prep.read_mol("sdf", folder / (variant["id"] + "_reference.sdf"))
            permutations = automorphisms(reference)
            for seed in variant["seeds"]:
                run_dir = folder / "runs" / variant["id"] / str(seed)
                metadata = json.loads((run_dir / "run.json").read_text())
                assert metadata["returncode"] == 0 and metadata["output_sha256"] == prep.sha(
                    run_dir / "poses.pdbqt"
                )
                for relative, digest in metadata["signature"]["inputs"].items():
                    assert prep.sha(ROOT / relative) == digest, relative
                poses = parse_poses(run_dir / "poses.pdbqt", pair["ligand_heavy_atoms"])
                evaluated = []
                for pose in poses:
                    rmsd = fixed_frame_rmsd(native, pose["xyz"], permutations)
                    row = {
                        "pair": pair["id"],
                        "target": pair["target"],
                        "drug": pair["drug"],
                        "variant": variant["id"],
                        "seed": seed,
                        "mode": pose["mode"],
                        "vina_score_kcal_mol": pose["score"],
                        "native_fixed_frame_symmetry_rmsd_A": rmsd,
                        "native_fixed_frame_identity_rmsd_A": float(
                            np.sqrt(np.mean(np.sum((pose["xyz"] - native) ** 2, axis=1)))
                        ),
                        "graph_automorphisms": len(permutations),
                    }
                    rows.append(row)
                    evaluated.append(row)
                # Record the Vina-ranked pose and the closest sampled pose as distinct outcomes.
                top = evaluated[0]
                best = min(evaluated, key=lambda r: r["native_fixed_frame_symmetry_rmsd_A"])
                runs.append(
                    {
                        **{k: top[k] for k in ["pair", "target", "drug", "variant", "seed"]},
                        "poses_returned": len(poses),
                        "top_score": top["vina_score_kcal_mol"],
                        "top_pose_rmsd_A": top["native_fixed_frame_symmetry_rmsd_A"],
                        "top_pose_pass_2A": top["native_fixed_frame_symmetry_rmsd_A"] <= 2,
                        "best_rmsd_A": best["native_fixed_frame_symmetry_rmsd_A"],
                        "best_rmsd_mode": best["mode"],
                        "elapsed_seconds": metadata["elapsed_seconds"],
                    }
                )
                if variant["id"] == "pH7p4" and seed == 11:
                    for label, pose in [
                        ("top_scoring", poses[0]),
                        ("best_rmsd", poses[best["mode"] - 1]),
                    ]:
                        mol = ob.OBMol(reference)
                        mol.DeleteHydrogens()
                        for i, xyz in enumerate(pose["xyz"], 1):
                            mol.GetAtom(i).SetVector(*xyz)
                        prep.write_mol(mol, "sdf", folder / (label + "_seed11.sdf"))
                        prep.write_mol(mol, "pdb", folder / (label + "_seed11.pdb"))
                    top_contacts = residue_contacts(structure, poses[0]["xyz"])
                    for residue in sorted(set(native_contacts) | set(top_contacts)):
                        contacts.append(
                            {
                                "pair": pair["id"],
                                "residue": residue,
                                "native_min_distance_A": native_contacts.get(residue, ""),
                                "top_seed11_min_distance_A": top_contacts.get(residue, ""),
                                "contact_both": residue in native_contacts
                                and residue in top_contacts,
                            }
                        )
        primary = [r for r in runs if r["pair"] == pair["id"] and r["variant"] == "pH7p4"]
        assert len(primary) == 3
        n_pass = sum(r["top_pose_pass_2A"] for r in primary)
        summaries.append(
            {
                "pair": pair["id"],
                "target": pair["target"],
                "drug": pair["drug"],
                "pdb_id": pair["pdb_id"],
                "primary_runs": 3,
                "top_pose_passes_2A": n_pass,
                "primary_validation_pass": n_pass >= 2,
                "top_pose_rmsd_min_A": min(r["top_pose_rmsd_A"] for r in primary),
                "top_pose_rmsd_max_A": max(r["top_pose_rmsd_A"] for r in primary),
                "top_score_min": min(r["top_score"] for r in primary),
                "top_score_max": max(r["top_score"] for r in primary),
                "best_returned_pose_rmsd_A": min(r["best_rmsd_A"] for r in primary),
                "modeled_sidechain_atoms": len(pair["receptor_chemistry_audit"]["modeled_atoms"]),
                "modeled_pocket_residues": len(pair["missing_atoms_near_pocket"]),
            }
        )
    write_csv(OUT / "pose_metrics.csv", rows)
    write_csv(OUT / "run_metrics.csv", runs)
    write_csv(OUT / "pair_summary.csv", summaries)
    write_csv(OUT / "native_vs_docked_contacts.csv", contacts)
    (OUT / "evaluation.json").write_text(
        json.dumps(
            {
                "pairs": summaries,
                "total_runs": len(runs),
                "total_poses": len(rows),
                "rmsd_method": "Heavy-atom chemical-graph symmetry permutations; fixed experimental receptor frame; no fit or centering",
                "rule": "Top-scoring pose RMSD <=2 A in at least 2/3 primary seeds; best-returned-pose RMSD and charge sensitivity cannot replace this",
            },
            indent=2,
        )
    )
    print(json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
