"""Prepare a rigid 8ZPN receptor and two flexible, tetraprotonated VH6 hypotheses.

Author: Alexander Rahman
"""

import argparse
import hashlib
import importlib.metadata
import importlib.util
import itertools
import json
from pathlib import Path
import shutil
import sys

import gemmi
from meeko import MoleculePreparation, PDBQTWriterLegacy
import numpy as np
from openbabel import openbabel as ob
from rdkit import Chem


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pdbqt_atoms(text):
    return {
        int(line[6:11]): ([float(line[i:i + 8]) for i in (30, 38, 46)], line.split()[-1])
        for line in text.splitlines() if line.startswith(("ATOM  ", "HETATM"))
    }


def prepare_receptor(project, source, output):
    scripts = project / "scripts"
    sys.path.insert(0, str(scripts))
    spec = importlib.util.spec_from_file_location("frozen_prep", scripts / "23_prepare_docking.py")
    prep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prep)
    from docking_chemistry import seeded_gasteiger

    structure = gemmi.read_structure(str(source / "receptor_heavy.pdb"))
    receptor, audit = prep.model_and_build_receptor(structure, output)
    observed = prep.coords(receptor)
    receptor.AddHydrogens(False, True, 7.4)
    audit["charges"] = seeded_gasteiger(receptor)
    path = output / "receptor.pdbqt"
    prep.write_mol(receptor, "pdbqt", path, ("r", "c", "n"))
    written = np.array([pos for pos, kind in pdbqt_atoms(path.read_text()).values() if kind not in {"H", "HD"}])
    if written.shape != observed.shape or not np.allclose(written, observed, atol=0.0011, rtol=0):
        raise ValueError("Receptor preparation changed the observed heavy atoms")
    audit["heavy_atoms_verified"] = len(observed)
    audit["pdbqt_sha256"] = sha(path)
    return audit


def cyclam_microstates(neutral):
    rings = [set(ring) for ring in neutral.GetRingInfo().AtomRings() if len(ring) == 14]
    if len(rings) != 2 or rings[0] & rings[1]:
        raise ValueError("Expected two separate 14-membered cyclam rings")
    patterns = {"secondary_N_plus4": [], "linker_N_plus4": []}
    for ring in rings:
        nitrogens = sorted(i for i in ring if neutral.GetAtomWithIdx(i).GetAtomicNum() == 7)
        linker = [i for i in nitrogens if any(n.GetIdx() not in ring for n in neutral.GetAtomWithIdx(i).GetNeighbors())]
        if len(nitrogens) != 4 or len(linker) != 1:
            raise ValueError("Unexpected cyclam nitrogen connectivity")
        for a, b in itertools.combinations(nitrogens, 2):
            if len(Chem.GetShortestPath(neutral, a, b)) - 1 == 7:
                key = "linker_N_plus4" if linker[0] in (a, b) else "secondary_N_plus4"
                patterns[key].extend((a, b))
    if any(len(sites) != 4 for sites in patterns.values()):
        raise ValueError("Expected two opposed nitrogen pairs in each charge hypothesis")
    return rings, patterns


def prepare_ligand(neutral, site_names, rings, name, sites, output):
    charged = Chem.Mol(neutral)
    for index in sites:
        atom = charged.GetAtomWithIdx(index)
        atom.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(1)
    Chem.SanitizeMol(charged)
    if Chem.GetFormalCharge(charged) != 4:
        raise ValueError("Expected a formal +4 ligand")
    ligand = Chem.AddHs(charged, addCoords=True)
    setup, = MoleculePreparation(rigid_macrocycles=False).prepare(ligand)
    text, ok, error = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    if not ok:
        raise ValueError(error)
    words = [int(i) for line in text.splitlines() if line.startswith("REMARK INDEX MAP")
             for i in line.split()[3:]]
    index_map = {i - 1: tag for i, tag in zip(words[::2], words[1::2])}
    native = neutral.GetConformer().GetPositions()
    atoms = pdbqt_atoms(text)
    heavy = [index_map.get(i) for i in range(len(native))]
    if None in heavy or len(set(heavy)) != len(native):
        raise ValueError("Meeko output has no complete original heavy-atom map")
    if not np.allclose([atoms[i][0] for i in heavy], native, atol=0.0011, rtol=0):
        raise ValueError("Ligand preparation changed experimental heavy-atom coordinates")
    broken = setup.ring_closure_info.bonds_removed
    if len(broken) != 2 or any(sum(set(bond) <= ring for bond in broken) != 1 for ring in rings):
        raise ValueError("Meeko did not open exactly one bond in each cyclam ring")
    if sum(kind in {"G0", "G1"} for _, kind in atoms.values()) != 4:
        raise ValueError("Expected four macrocycle closure dummies")
    if any(atoms[index_map[i]][1] != "N" for i in sites):
        raise ValueError("A protonated amine was not typed as a nonacceptor")
    path = output / f"{name}_ligand.pdbqt"
    path.write_text(text, encoding="utf-8")
    writer = Chem.SDWriter(str(output / f"{name}_reference.sdf"))
    writer.write(ligand)
    writer.close()
    return {
        "id": name, "formal_charge": 4, "protonated_atoms": [site_names[i] for i in sites],
        "heavy_serials": heavy, "ring_closures": [
            {"indices": list(bond), "names": [site_names[i] for i in bond],
             "native_distance_A": float(np.linalg.norm(native[bond[0]] - native[bond[1]]))}
            for bond in broken
        ],
        "macrocycle_dummy_atoms": 4,
        "active_branches": sum(line.startswith("BRANCH") for line in text.splitlines()),
        "pdbqt_sha256": sha(path),
        "symmetry_maps": charged.GetSubstructMatches(charged, uniquify=False),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[2],
                        help="Baseline repository or original LungProject checkout")
    parser.add_argument("--output", default=Path(__file__).resolve().parents[1] / "results/91_plerixafor", type=Path)
    args = parser.parse_args()
    source = args.project / "results/docking/redocking_v1/CXCR4_plerixafor_8ZPN"
    info = json.loads((source / "preparation.json").read_text(encoding="utf-8"))
    if (info["pdb_id"], info["chain"], info["ligand"], info["ligand_residue"]) != ("8ZPN", "R", "VH6", 402):
        raise ValueError("Unexpected experimental ligand or receptor chain")
    if info["missing_atoms_near_pocket"]:
        raise ValueError("Experimental pocket contains missing modeled side-chain atoms")
    args.output.mkdir(parents=True, exist_ok=True)
    native_path = args.output / "experimental_ligand.sdf"
    shutil.copy2(source / "experimental_ligand.sdf", native_path)
    neutral = Chem.SDMolSupplier(str(native_path), removeHs=True)[0]
    if neutral is None or neutral.GetNumAtoms() != 36 or Chem.GetFormalCharge(neutral) != 0:
        raise ValueError("Expected the neutral 36-heavy-atom PDB component VH6 as reference")
    receptor_audit = prepare_receptor(args.project, source, args.output)
    rings, patterns = cyclam_microstates(neutral)
    names = {i - 1: name for name, i in info["ligand_atom_indices"].items()}
    variants = [prepare_ligand(neutral, names, rings, key, sites, args.output) for key, sites in patterns.items()]
    config = [f"center_{a} = {v:.4f}" for a, v in zip("xyz", info["box_center"])]
    config.extend(f"size_{a} = {v:.4f}" for a, v in zip("xyz", info["box_size"]))
    (args.output / "box.txt").write_text("\n".join(config) + "\n", encoding="utf-8")
    manifest = {
        "pdb": "8ZPN", "auth_chain": "R", "ligand": "VH6", "ligand_auth_residue": 402,
        "source_sha256": {name: sha(source / name) for name in ("experimental_ligand.sdf", "receptor_heavy.pdb", "preparation.json")},
        "preparation_versions": {name: importlib.metadata.version(name) for name in ("rdkit", "meeko", "gemmi", "openbabel-wheel")},
        "microstate_basis": "Two NH protonations on opposed sites per cyclam. Secondary-only pair and linker-N pair bracket site assignment at net +4.",
        "receptor_audit": receptor_audit, "variants": variants, "native_heavy_xyz": neutral.GetConformer().GetPositions().tolist(),
    }
    (args.output / "preparation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    for row in variants:
        print(row["id"], row["protonated_atoms"], row["active_branches"], "branches", flush=True)


if __name__ == "__main__":
    main()
