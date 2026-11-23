"""
Author: Alexander Rahman
Purpose: Prepare alternative histidine states for CXCR4 and its IT1t transfer control.
Inputs: Baseline 8ZPM preparation, the CXCR4 protocol configuration and RCSB 3ODU/ITD records.
Outputs: HIE/HID receptor files, charge and side-chain records and a protocol snapshot.
"""

from pathlib import Path
import importlib.util, json, shutil, subprocess, sys
import numpy as np
from docking_chemistry import seeded_gasteiger

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("prep", ROOT / "scripts/23_prepare_docking.py")
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)
OUT = ROOT / "results/docking/cxcr4_revision_v2"
RAW = ROOT / "data/external/cxcr4_revision_v2"
CFG = ROOT / "configs/cxcr4_revision_v2.json"
ob = prep.ob


def prepare_control():
    cfg = json.loads(CFG.read_text())
    c = cfg["transfer_control"]
    dest = OUT / "IT1t_3ODU"
    dest.mkdir(exist_ok=True)
    sources = [
        prep.fetch("https://files.rcsb.org/download/3ODU.cif", RAW / "3ODU.cif"),
        prep.fetch("https://files.rcsb.org/ligands/download/ITD.cif", RAW / "ITD_ccd.cif"),
    ]
    st = prep.gemmi.read_structure(str(RAW / "3ODU.cif"))
    st.merge_chain_parts()
    native = next(
        r for r in st[0][c["chain"]] if r.name == c["ligand"] and r.seqid.num == c["ligand_residue"]
    )
    positions = {
        name: atom.pos
        for name, atom in prep.selected_atoms(native).items()
        if not atom.element.is_hydrogen
    }
    original, names = prep.ligand_from_ccd(
        prep.gemmi.cif.read_file(str(RAW / "ITD_ccd.cif")).sole_block(), positions
    )
    prep.write_mol(original, "sdf", dest / "experimental_ligand.sdf")
    xyz = prep.coords(original)
    receptor, missing, contacts, removed = prep.audit_receptor(st, c, xyz)
    receptor.write_pdb(str(dest / "receptor_heavy.pdb"))
    meta = {
        "id": "IT1t_3ODU",
        "pdb_id": "3ODU",
        "target": "CXCR4",
        "drug": "IT1t",
        "chain": "A",
        "ligand": "ITD",
        "ligand_heavy_atoms": len(xyz),
        "ligand_atom_indices": names,
        "missing_modeled_residue_atoms": missing,
        "experimental_contacts_5A": contacts,
        "removed_nonprotein_residues": removed,
        "missing_atoms_near_pocket": [m for m in missing if m["closest_ligand_distance"] < 6],
    }
    (dest / "preparation.json").write_text(json.dumps(meta, indent=2))
    if missing and not (dest / "sidechain_models.json").exists():
        # A separate PyMOL interpreter may be used for rotamer modeling.
        import os

        result = subprocess.run(
            [
                os.environ.get("PYMOL_PYTHON", sys.executable),
                str(ROOT / "scripts/23a_model_missing_sidechains.py"),
                "--output-dir",
                str(OUT),
            ],
            capture_output=True,
            text=True,
        )
        (dest / "sidechain_modeling.log").write_text(result.stdout + "\n" + result.stderr)
        assert result.returncode == 0, result.stderr
    mol, audit = prep.model_and_build_receptor(receptor, dest)
    mol.AddHydrogens(False, True, 7.4)
    receptor_charges = seeded_gasteiger(mol)
    prep.write_mol(mol, "pdbqt", dest / "receptor_HIE.pdbqt", ("r", "c", "n"))
    ligand = ob.OBMol(original)
    ligand.AddHydrogens(False, True, 7.4)
    ligand_charges = seeded_gasteiger(ligand)
    prep.write_mol(ligand, "sdf", dest / "ligand_reference.sdf")
    prep.write_mol(ligand, "pdbqt", dest / "ligand.pdbqt", ("p",))
    center = (xyz.min(axis=0) + xyz.max(axis=0)) / 2
    size = np.maximum(xyz.max(axis=0) - xyz.min(axis=0) + 12, 20)
    (dest / "box.txt").write_text(
        "\n".join(
            [f"center_{axis} = {v:.4f}" for axis, v in zip("xyz", center)]
            + [f"size_{axis} = {v:.4f}" for axis, v in zip("xyz", size)]
        )
        + "\n"
    )
    meta.update(
        receptor_chemistry_audit=audit,
        ligand_formal_charge=ligand.GetTotalCharge(),
        box_center=center.tolist(),
        box_size=size.tolist(),
        receptor_charges=receptor_charges,
        ligand_charges=ligand_charges,
    )
    (dest / "preparation.json").write_text(json.dumps(meta, indent=2))
    return sources


def hid_variant(dest):
    structure = prep.gemmi.read_structure(str(dest / "receptor_heavy.pdb"))
    mol, audit = prep.model_and_build_receptor(structure, dest)
    reference = prep.coords(prep.read_mol("sdf", dest / "experimental_ligand.sdf"))
    chosen = []
    ids_to_flip = []
    for residue in ob.OBResidueIter(mol):
        if residue.GetName() != "HIS":
            continue
        atoms = {residue.GetAtomID(a).strip(): a for a in ob.OBResidueAtomIter(residue)}
        xyz = np.array([[a.GetX(), a.GetY(), a.GetZ()] for a in atoms.values()])
        distance = float(np.linalg.norm(xyz[:, None, :] - reference[None, :, :], axis=2).min())
        # Only pocket histidines are eligible for the alternative neutral tautomer.
        if distance > 6:
            continue
        chosen.append(
            {
                "residue": residue.GetNum(),
                "chain": residue.GetChain(),
                "minimum_ligand_distance": distance,
            }
        )
        mol.GetBond(atoms["ND1"], atoms["CE1"]).SetBondOrder(1)
        mol.GetBond(atoms["NE2"], atoms["CE1"]).SetBondOrder(2)
        atoms["ND1"].SetImplicitHCount(1)
        atoms["NE2"].SetImplicitHCount(0)
        ids_to_flip.append((atoms["ND1"].GetIdx(), atoms["NE2"].GetIdx()))
    mol.SetAromaticPerceived(True)
    mol.AddHydrogens(False, True, 7.4)
    for nd, ne in ids_to_flip:
        assert (
            mol.GetAtom(nd).ExplicitHydrogenCount() == 1
            and mol.GetAtom(ne).ExplicitHydrogenCount() == 0
        )
        assert mol.GetAtom(nd).GetFormalCharge() == mol.GetAtom(ne).GetFormalCharge() == 0
    charges = seeded_gasteiger(mol)
    prep.write_mol(mol, "sdf", dest / "receptor_HID.sdf")
    prep.write_mol(mol, "pdbqt", dest / "receptor_HID.pdbqt", ("r", "c", "n"))
    (dest / "histidine_revision.json").write_text(
        json.dumps(
            {
                "changed_histidines": chosen,
                "charge_change": 0,
                "heavy_atom_coordinates_changed": False,
                "no_ligand_pose_restraints": True,
                "charges": charges,
            },
            indent=2,
        )
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    source = prep.OUT / "CXCR4_mavorixafor_8ZPM"
    dest = OUT / "mavorixafor_8ZPM"
    dest.mkdir(exist_ok=True)
    mapping = {
        "receptor_heavy.pdb": "receptor_heavy.pdb",
        "receptor.pdbqt": "receptor_HIE.pdbqt",
        "pH7p4_ligand.pdbqt": "ligand.pdbqt",
        "pH7p4_reference.sdf": "ligand_reference.sdf",
        "experimental_ligand.sdf": "experimental_ligand.sdf",
        "receptor_completed.pdb": "receptor_completed.pdb",
        "box.txt": "box.txt",
        "preparation.json": "preparation.json",
    }
    for src, target in mapping.items():
        shutil.copy2(source / src, dest / target)
    receptor = prep.gemmi.read_structure(str(dest / "receptor_heavy.pdb"))
    mol, _ = prep.model_and_build_receptor(receptor, dest)
    mol.AddHydrogens(False, True, 7.4)
    receptor_charges = seeded_gasteiger(mol)
    prep.write_mol(mol, "pdbqt", dest / "receptor_HIE.pdbqt", ("r", "c", "n"))
    ligand = prep.read_mol("sdf", dest / "ligand_reference.sdf")
    ligand_charges = seeded_gasteiger(ligand)
    prep.write_mol(ligand, "pdbqt", dest / "ligand.pdbqt", ("p",))
    (dest / "charge_correction.json").write_text(
        json.dumps(
            {
                "receptor": receptor_charges,
                "ligand": ligand_charges,
                "v1_charge_columns_not_used_by_Vina": True,
            },
            indent=2,
        )
    )
    # Freeze plan and source identity before any revision docking is run.
    (OUT / "plan_snapshot.json").write_text(
        json.dumps(
            {
                "configuration": json.loads(CFG.read_text()),
                "config_sha256": prep.sha(CFG),
                "baseline_files": {
                    str((source / src).relative_to(ROOT)): prep.sha(source / src) for src in mapping
                },
            },
            indent=2,
        )
    )
    hid_variant(dest)
    sources = prepare_control()
    hid_variant(OUT / "IT1t_3ODU")
    (OUT / "source_manifest.json").write_text(json.dumps(sources, indent=2))
    print("Prepared mavorixafor revision inputs and IT1t transfer-control inputs.", flush=True)


if __name__ == "__main__":
    main()
