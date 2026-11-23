"""
Author: Alexander Rahman
Purpose: Prepare protein and ligand structures for cognate redocking.
Inputs: docking_validation_v1.json, RCSB mmCIF coordinates and chemical component definitions.
Outputs: Cached RCSB records, receptor and ligand models, boxes, preparation and source manifests.
"""

from pathlib import Path
import hashlib, importlib.metadata, json, math, os, sys
from concurrent.futures import ThreadPoolExecutor
import requests
import gemmi
import numpy as np
from openbabel import openbabel as ob

babel_data = Path(ob.__file__).parent / "bin/data"
if (babel_data / "phmodel.txt").exists():
    os.environ["BABEL_DATADIR"] = str(babel_data)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/redocking_v1"
RAW = ROOT / "data/external/docking_structures_v1"
CFG = ROOT / "configs/docking_validation_v1.json"
EXPECTED = {
    "ALA": "CB",
    "ARG": "CB CG CD NE CZ NH1 NH2",
    "ASN": "CB CG OD1 ND2",
    "ASP": "CB CG OD1 OD2",
    "CYS": "CB SG",
    "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2",
    "GLY": "",
    "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ILE": "CB CG1 CG2 CD1",
    "LEU": "CB CG CD1 CD2",
    "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "PRO": "CB CG CD",
    "SER": "CB OG",
    "THR": "CB OG1 CG2",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "VAL": "CB CG1 CG2",
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fetch(url, path):
    if not path.exists():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    return {
        "path": str(path.relative_to(ROOT)),
        "url": url,
        "sha256": sha(path),
        "bytes": path.stat().st_size,
    }


def write_mol(mol, fmt, path, options=()):
    conv = ob.OBConversion()
    assert conv.SetOutFormat(fmt)
    for key in options:
        conv.AddOption(key, ob.OBConversion.OUTOPTIONS)
    assert conv.WriteFile(mol, str(path))
    conv.CloseOutFile()


def read_mol(fmt, path):
    conv = ob.OBConversion()
    assert conv.SetInFormat(fmt)
    mol = ob.OBMol()
    assert conv.ReadFile(mol, str(path))
    return mol


def coords(mol):
    return np.array(
        [[a.GetX(), a.GetY(), a.GetZ()] for a in ob.OBMolAtomIter(mol) if a.GetAtomicNum() > 1]
    )


def selected_atoms(residue):
    # One consistent alternate conformation per residue; blank atoms are shared.
    alternatives = {a.altloc for a in residue if a.altloc not in ["\x00", " "]}
    preferred = (
        max(sorted(alternatives), key=lambda x: sum(a.occ for a in residue if a.altloc == x))
        if alternatives
        else "\x00"
    )
    selected = {}
    for atom in residue:
        if atom.altloc not in ["\x00", " ", preferred]:
            continue
        if atom.name not in selected or atom.occ > selected[atom.name].occ:
            selected[atom.name] = atom
    return selected


def ligand_from_ccd(block, atom_positions):
    rows = list(block.find("_chem_comp_atom.", ["atom_id", "type_symbol", "charge"]))
    expected = [str(r[0]) for r in rows if str(r[1]) not in ["H", "D"]]
    assert set(expected) == set(atom_positions), (
        f"Ligand missing/extra heavy atoms: {set(expected) ^ set(atom_positions)}"
    )
    mol = ob.OBMol()
    mol.BeginModify()
    ids = {}
    for r in rows:
        name, element, charge = map(str, r)
        if element in ["H", "D"]:
            continue
        atomic_number = ob.GetAtomicNum(element.title())
        assert atomic_number > 0, element
        atom = mol.NewAtom()
        atom.SetAtomicNum(atomic_number)
        atom.SetFormalCharge(int(charge) if charge not in ["?", "."] else 0)
        pos = atom_positions[name]
        atom.SetVector(pos.x, pos.y, pos.z)
        ids[name] = atom.GetIdx()
    order = {"SING": 1, "DOUB": 2, "TRIP": 3, "AROM": 5}
    for r in block.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]):
        a, b, t = map(str, r)
        if a in ids and b in ids:
            mol.AddBond(ids[a], ids[b], order[t])
    mol.EndModify()
    mol.SetDimension(3)
    # CCD explicitly specifies hydrogens: retain their counts before pH adjustment.
    hydrogen_counts = {n: 0 for n in ids}
    elements = {str(r[0]): str(r[1]) for r in rows}
    for r in block.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]):
        a, b, t = map(str, r)
        if a in ids and elements[b] in ["H", "D"]:
            hydrogen_counts[a] += 1
        if b in ids and elements[a] in ["H", "D"]:
            hydrogen_counts[b] += 1
    for name, index in ids.items():
        mol.GetAtom(index).SetImplicitHCount(hydrogen_counts[name])
    ob.PerceiveStereo(mol)
    return mol, ids


def audit_receptor(st, pair, ligand_xyz):
    chain = st[0][pair["chain"]]
    new = gemmi.Structure()
    new.cell = st.cell
    new.spacegroup_hm = st.spacegroup_hm
    model = gemmi.Model("1")
    protein = gemmi.Chain(pair["chain"])
    missing = []
    contacts = []
    removed = []
    for res in chain:
        if res.name not in EXPECTED:
            removed.append({"residue": res.name, "id": str(res.seqid), "atoms": len(res)})
            continue
        atoms = selected_atoms(res)
        heavy = {k: a for k, a in atoms.items() if not a.element.is_hydrogen}
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in heavy.values()])
        distance = float(np.linalg.norm(xyz[:, None, :] - ligand_xyz[None, :, :], axis=2).min())
        needed = set(("N CA C O " + EXPECTED[res.name]).split())
        absent = sorted(needed - set(heavy))
        if absent:
            missing.append(
                {
                    "chain": chain.name,
                    "residue": res.name,
                    "id": str(res.seqid),
                    "missing_atoms": absent,
                    "closest_ligand_distance": distance,
                }
            )
        if distance <= 5:
            contacts.append(
                {
                    "chain": chain.name,
                    "residue": res.name,
                    "id": str(res.seqid),
                    "minimum_distance": distance,
                }
            )
        copy = gemmi.Residue()
        copy.name = res.name
        copy.seqid = res.seqid
        copy.het_flag = "A"
        for atom in heavy.values():
            aa = atom.clone()
            aa.altloc = "\x00"
            copy.add_atom(aa)
        protein.add_residue(copy)
    model.add_chain(protein)
    new.add_model(model)
    return new, missing, contacts, removed


def model_and_build_receptor(receptor, dest):
    """Use CCD bonds, explicit peptide/disulfide links, and audited sidechain proposals."""
    modeled = []
    model_path = dest / "sidechain_models.json"
    if model_path.exists():
        proposals = json.loads(model_path.read_text())
        assert proposals["source_sha256"] == sha(dest / "receptor_heavy.pdb")
        for item in proposals["residues"]:
            residue = next(r for r in receptor[0][item["chain"]] if str(r.seqid) == item["id"])
            for name, xyz in item["chosen"]["added_atom_positions"].items():
                atom = gemmi.Atom()
                atom.name = name
                atom.element = gemmi.Element(name[0])
                atom.pos = gemmi.Position(*xyz)
                atom.occ = 0
                atom.b_iso = 99
                residue.add_atom(atom)
                modeled.append(
                    {"chain": item["chain"], "residue": item["id"], "name": name, "position": xyz}
                )
    receptor.write_pdb(str(dest / "receptor_completed.pdb"))
    mol = ob.OBMol()
    mol.BeginModify()
    entries = []
    aromatic_atoms = []
    aromatic_bonds = []
    bond_lengths = []
    for chain in receptor[0]:
        for residue in chain:
            template = gemmi.cif.read_file(str(RAW / (residue.name + "_ccd.cif"))).sole_block()
            atom_info = {
                str(r[0]): (str(r[1]), int(r[2]), str(r[3]))
                for r in template.find(
                    "_chem_comp_atom.", ["atom_id", "type_symbol", "charge", "pdbx_aromatic_flag"]
                )
            }
            rr = mol.NewResidue()
            rr.SetName(residue.name)
            rr.SetNum(residue.seqid.num)
            rr.SetChain(chain.name)
            ids = {}
            for atom in residue:
                element, charge, aromatic = atom_info[atom.name]
                a = mol.NewAtom()
                a.SetAtomicNum(ob.GetAtomicNum(element.title()))
                a.SetFormalCharge(charge)
                a.SetVector(atom.pos.x, atom.pos.y, atom.pos.z)
                rr.AddAtom(a)
                rr.SetAtomID(a, atom.name)
                ids[atom.name] = a.GetIdx()
                if aromatic == "Y":
                    aromatic_atoms.append(a.GetIdx())
            for row in template.find(
                "_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag"]
            ):
                a, b, order, aromatic = map(str, row)
                if a not in ids or b not in ids:
                    continue
                mol.AddBond(ids[a], ids[b], {"SING": 1, "DOUB": 2, "TRIP": 3}[order])
                distance = (residue.find_atom(a, "*").pos - residue.find_atom(b, "*").pos).length()
                bond_lengths.append(
                    {"residue": str(residue.seqid), "names": [a, b], "distance": distance}
                )
                if aromatic == "Y":
                    aromatic_bonds.append((ids[a], ids[b]))
            entries.append((chain.name, residue, ids))
    gaps = []
    peptides = 0
    disulfides = 0
    for (chain, previous, prev), (next_chain, current, cur) in zip(entries, entries[1:]):
        distance = (previous.find_atom("C", "*").pos - current.find_atom("N", "*").pos).length()
        if chain == next_chain and 1.1 < distance < 1.8:
            mol.AddBond(prev["C"], cur["N"], 1)
            peptides += 1
        else:
            gaps.append(
                {
                    "after": str(previous.seqid),
                    "before": str(current.seqid),
                    "C_N_distance": distance,
                }
            )
    cysteines = [(res, ids) for _, res, ids in entries if res.name == "CYS" and "SG" in ids]
    for i, (res, ids) in enumerate(cysteines):
        for other, other_ids in cysteines[i + 1 :]:
            if (res.find_atom("SG", "*").pos - other.find_atom("SG", "*").pos).length() < 2.3:
                mol.AddBond(ids["SG"], other_ids["SG"], 1)
                disulfides += 1
    mol.EndModify()
    mol.SetDimension(3)
    for atom in ob.OBMolAtomIter(mol):
        ob.OBAtomAssignTypicalImplicitHydrogens(atom)
    # CCD HIS is imidazolium. Use an explicit neutral HIE hypothesis at pH 7.4;
    # generic Open Babel pH rules do not reliably neutralize the charged template.
    for _, residue, ids in entries:
        if residue.name == "HIS":
            mol.GetAtom(ids["ND1"]).SetFormalCharge(0)
            mol.GetAtom(ids["ND1"]).SetImplicitHCount(0)
            mol.GetAtom(ids["NE2"]).SetFormalCharge(0)
            mol.GetAtom(ids["NE2"]).SetImplicitHCount(1)
    for idx in aromatic_atoms:
        mol.GetAtom(idx).SetAromatic(True)
    for a, b in aromatic_bonds:
        mol.GetBond(a, b).SetAromatic(True)
    mol.SetAromaticPerceived(True)
    # Check every reconstructed covalent bond before using the model.
    abnormal = [r for r in bond_lengths if not 1.05 < r["distance"] < 1.95]
    assert not abnormal, abnormal
    audit = {
        "modeled_atoms": modeled,
        "observed_heavy_coordinates_changed": False,
        "peptide_bonds": peptides,
        "disulfide_bonds": disulfides,
        "histidine_state": "Neutral HIE (NE2-H) hypothesis for every His; pocket pKa/tautomer sampling not performed",
        "unresolved_chain_breaks": gaps,
        "bond_length_min": min(r["distance"] for r in bond_lengths),
        "bond_length_max": max(r["distance"] for r in bond_lengths),
        "aromatic_atoms_from_CCD": len(aromatic_atoms),
        "terminal_model": "Unresolved breaks not bridged; no loops or terminal oxygen atoms modeled; incomplete terminal valence receives implicit H.",
    }
    return mol, audit


def main():
    cfg = json.loads(CFG.read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    records = []
    sources = []
    # Cache the amino-acid CCD templates before reconstructing protein bonds.
    with ThreadPoolExecutor(max_workers=4) as pool:
        sources.extend(
            pool.map(
                lambda name: fetch(
                    f"https://files.rcsb.org/ligands/download/{name}.cif", RAW / (name + "_ccd.cif")
                ),
                EXPECTED,
            )
        )
    for pair in cfg["pairs"]:
        dest = OUT / pair["id"]
        dest.mkdir(exist_ok=True)
        pdb = pair["pdb_id"]
        sources.append(fetch(f"https://files.rcsb.org/download/{pdb}.cif", RAW / (pdb + ".cif")))
        sources.append(
            fetch(
                f"https://files.rcsb.org/ligands/download/{pair['ligand']}.cif",
                RAW / (pair["ligand"] + "_ccd.cif"),
            )
        )
        block = gemmi.cif.read_file(str(RAW / (pdb + ".cif"))).sole_block()
        st = gemmi.make_structure_from_block(block)
        st.merge_chain_parts()
        matches = [
            r
            for r in st[0][pair["chain"]]
            if r.name == pair["ligand"] and r.seqid.num == pair["ligand_residue"]
        ]
        assert len(matches) == 1
        chosen = selected_atoms(matches[0])
        positions = {k: a.pos for k, a in chosen.items() if not a.element.is_hydrogen}
        ccd = gemmi.cif.read_file(str(RAW / (pair["ligand"] + "_ccd.cif"))).sole_block()
        original, names = ligand_from_ccd(ccd, positions)
        ligxyz = coords(original)
        write_mol(original, "sdf", dest / "experimental_ligand.sdf")
        write_mol(original, "pdb", dest / "experimental_ligand.pdb")
        receptor, missing, contacts, removed = audit_receptor(st, pair, ligxyz)
        receptor.write_pdb(str(dest / "receptor_heavy.pdb"))
        # Define the search box from the experimental ligand under the recorded padding rule.
        center = (ligxyz.min(axis=0) + ligxyz.max(axis=0)) / 2
        size = np.maximum(
            ligxyz.max(axis=0) - ligxyz.min(axis=0) + 2 * cfg["box_padding_each_side_angstrom"],
            cfg["minimum_box_side_angstrom"],
        )
        assert (size <= cfg["maximum_box_side_angstrom"]).all()
        near_missing = [x for x in missing if x["closest_ligand_distance"] < 6]
        record = {
            **pair,
            "ligand_heavy_atoms": original.NumHvyAtoms(),
            "ccd_formal_charge": original.GetTotalCharge(),
            "missing_modeled_residue_atoms": missing,
            "missing_atoms_near_pocket": near_missing,
            "experimental_contacts_5A": contacts,
            "removed_nonprotein_residues": removed,
            "box_center": center.tolist(),
            "box_size": size.tolist(),
            "ccd_bond_orders_retained": True,
            "ligand_atom_indices": names,
            "variants": [],
        }
        (dest / "experimental_contacts.json").write_text(json.dumps(contacts, indent=2))
        if pair["run_docking"] and (not missing or (dest / "sidechain_models.json").exists()):
            rm, receptor_audit = model_and_build_receptor(receptor, dest)
            n_heavy = rm.NumHvyAtoms()
            record["receptor_chemistry_audit"] = receptor_audit
            rm.AddHydrogens(False, True, 7.4)
            charges = ob.OBChargeModel.FindType("gasteiger")
            ok = charges.ComputeCharges(rm)
            assert ok and rm.NumHvyAtoms() == n_heavy
            write_mol(rm, "pdb", dest / "receptor_H.pdb")
            write_mol(rm, "sdf", dest / "receptor_typed.sdf")
            write_mol(rm, "pdbqt", dest / "receptor.pdbqt", ("r", "c", "n"))
            pdbqt = (dest / "receptor.pdbqt").read_text()
            assert "ROOT" not in pdbqt and "BRANCH" not in pdbqt
            variants = []
            protonated = ob.OBMol(original)
            protonated.AddHydrogens(False, True, 7.4)
            variants.append(("pH7p4", protonated, cfg["seeds"]))
            neutral = ob.OBMol(original)
            neutral.AddHydrogens(False, False)
            if neutral.GetTotalCharge() != protonated.GetTotalCharge():
                variants.append(("ccd_charge_sensitivity", neutral, [cfg["seeds"][0]]))
            for name, mol, seeds in variants:
                assert mol.NumHvyAtoms() == original.NumHvyAtoms()
                assert charges.ComputeCharges(mol)
                write_mol(mol, "sdf", dest / (name + "_reference.sdf"))
                write_mol(mol, "pdbqt", dest / (name + "_ligand.pdbqt"), ("p",))
                # Serial-number preservation is verified against heavy coordinates.
                text = (dest / (name + "_ligand.pdbqt")).read_text()
                heavy = []
                for line in text.splitlines():
                    if line.startswith(("ATOM  ", "HETATM")) and line.split()[-1] not in [
                        "H",
                        "HD",
                    ]:
                        ix = int(line[6:11]) - 1
                        v = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                        assert ix < len(ligxyz)
                        np.testing.assert_allclose(v, ligxyz[ix], atol=0.0011)
                        heavy.append(ix)
                assert set(heavy) == set(range(len(ligxyz)))
                torsions = int(
                    next(x.split()[1] for x in text.splitlines() if x.startswith("TORSDOF"))
                )
                record["variants"].append(
                    {
                        "id": name,
                        "formal_charge": mol.GetTotalCharge(),
                        "seeds": seeds,
                        "torsional_degrees": torsions,
                    }
                )
            record["ready"] = True
            config = (
                "\n".join(
                    [f"center_{axis} = {v:.4f}" for axis, v in zip("xyz", center)]
                    + [f"size_{axis} = {v:.4f}" for axis, v in zip("xyz", size)]
                )
                + "\n"
            )
            (dest / "box.txt").write_text(config)
        else:
            record["ready"] = False
            record["readiness_note"] = pair.get(
                "reason", "Missing modeled pocket atoms require review"
            )
        (dest / "preparation.json").write_text(json.dumps(record, indent=2))
        records.append(record)
        print(
            pair["id"],
            "ready",
            record["ready"],
            "variants",
            record["variants"],
            "near-missing",
            len(near_missing),
            flush=True,
        )
    (OUT / "source_manifest.json").write_text(json.dumps(sources, indent=2))
    (OUT / "preparation_manifest.json").write_text(json.dumps(records, indent=2))
    env = {
        "python": sys.version,
        "packages": {p: importlib.metadata.version(p) for p in ("gemmi", "numpy", "requests")},
        "openbabel_native_reported_version": ob.OBReleaseVersion(),
        "config_sha256": sha(CFG),
    }
    try:
        env["packages"]["openbabel-wheel"] = importlib.metadata.version("openbabel-wheel")
    except importlib.metadata.PackageNotFoundError:
        pass  # Conda and system installations report via OBReleaseVersion instead.
    (OUT / "environment.json").write_text(json.dumps(env, indent=2))
    print(
        json.dumps(
            {"ready_pairs": sum(r["ready"] for r in records), "inspected_pairs": len(records)},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
