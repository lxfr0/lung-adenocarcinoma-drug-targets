"""Extract the 8U4P pocket and prepare the matched linker-N VH6 model.

Author: Alexander Rahman
"""

import argparse
import importlib.metadata
import importlib.util
import json
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem


flexible = importlib.import_module("91_prepare_plerixafor")
CHAIN = "R"
LIGAND_RESIDUE = 702
MODEL = "linker_N_plus4"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[2],
                        help="Baseline repository or original LungProject checkout")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results/93_plerixafor_8U4P")
    args = parser.parse_args()
    output = args.output.resolve()
    source = output / "source"
    spec = importlib.util.spec_from_file_location("docking_prep", args.project / "scripts/23_prepare_docking.py")
    prep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prep)

    block = gemmi.cif.read_file(str(source / "8U4P.cif")).sole_block()
    ligand_ccd = gemmi.cif.read_file(str(source / "VH6.cif")).sole_block()
    if block.find_value("_entry.id") != "8U4P" or ligand_ccd.find_value("_chem_comp.id") != "VH6":
        raise ValueError("Expected the 8U4P coordinate file and VH6 component dictionary")
    structure = gemmi.make_structure_from_block(block)
    structure.merge_chain_parts()
    ligand, = [res for res in structure[0][CHAIN] if res.name == "VH6" and res.seqid.num == LIGAND_RESIDUE]
    positions = {name: atom.pos for name, atom in prep.selected_atoms(ligand).items() if not atom.element.is_hydrogen}
    original, names = prep.ligand_from_ccd(ligand_ccd, positions)
    xyz = prep.coords(original)
    receptor, missing, contacts, removed = prep.audit_receptor(structure, {"chain": CHAIN}, xyz)
    if missing:
        raise ValueError(f"Incomplete modeled CXCR4 residues: {missing}")
    receptor.write_pdb(str(output / "receptor_heavy.pdb"))
    native = output / "experimental_ligand.sdf"
    prep.write_mol(original, "sdf", native)
    neutral = Chem.SDMolSupplier(str(native))[0]
    if neutral is None or neutral.GetNumAtoms() != 36 or Chem.GetFormalCharge(neutral) != 0:
        raise ValueError("Expected all 36 heavy atoms of neutral CCD VH6")
    if not np.allclose(neutral.GetConformer().GetPositions(), xyz, atol=0.00011, rtol=0):
        raise ValueError("SDF does not preserve the experimental ligand coordinates")

    receptor_audit = flexible.prepare_receptor(args.project, output, output)
    if receptor_audit["modeled_atoms"]:
        raise ValueError("Expected a receptor prepared exclusively from deposited heavy atoms")
    rings, patterns = flexible.cyclam_microstates(neutral)
    site_names = {i - 1: name for name, i in names.items()}
    variant = flexible.prepare_ligand(neutral, site_names, rings, MODEL, patterns[MODEL], output)
    if set(variant["protonated_atoms"]) != {"N01", "N08", "N23", "N30"} or variant["active_branches"] != 30:
        raise ValueError("Ligand protonation or ring flexibility differs from the 8ZPN linker-N model")

    center = (xyz.min(0) + xyz.max(0)) / 2
    size = np.maximum(xyz.max(0) - xyz.min(0) + 12, 20)
    if np.any(size > 32):
        raise ValueError("Box exceeds the original preparation size limit")
    config = [f"center_{axis} = {value:.4f}" for axis, value in zip("xyz", center)]
    config.extend(f"size_{axis} = {value:.4f}" for axis, value in zip("xyz", size))
    (output / "box.txt").write_text("\n".join(config) + "\n", encoding="ascii")
    manifest = {
        "pdb": "8U4P",
        "auth_chain": CHAIN,
        "ligand": "VH6",
        "ligand_auth_residue": LIGAND_RESIDUE,
        "acidic_contacts": {"262": "OD1 OD2", "288": "OE1 OE2"},
        "source_sha256": {path.name: flexible.sha(path) for path in [source / "8U4P.cif", source / "VH6.cif", native]},
        "preparation_versions": {name: importlib.metadata.version(name)
                                 for name in ("rdkit", "meeko", "gemmi", "openbabel-wheel")},
        "receptor_audit": receptor_audit,
        "variants": [variant],
        "native_heavy_xyz": neutral.GetConformer().GetPositions().tolist(),
        "experimental_contacts_5A": contacts,
        "omitted_chains": [chain.name for chain in structure[0] if chain.name != CHAIN],
        "omitted_nonprotein_residues": removed,
    }
    (output / "preparation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"8U4P chain {CHAIN}, VH6 {LIGAND_RESIDUE}: {len(xyz)} heavy atoms, {variant['active_branches']} branches")
    print("Protonated", variant["protonated_atoms"], "ring openings", [bond["names"] for bond in variant["ring_closures"]])
    print("Box center", center, "size", size)


if __name__ == "__main__":
    main()
