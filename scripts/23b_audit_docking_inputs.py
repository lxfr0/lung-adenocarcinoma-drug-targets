"""
Author: Alexander Rahman
Purpose: Check ligand chemical identity and preservation of experimental coordinates.
Inputs: Prepared receptor and ligand files, the preparation manifest and cached RCSB definitions.
Outputs: ligand_identity_audit.json and input_validation.json.
"""

from pathlib import Path
import importlib.util, json
from collections import Counter
import numpy as np

spec = importlib.util.spec_from_file_location(
    "preparation", Path(__file__).with_name("23_prepare_docking.py")
)
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)
ob = prep.ob
OUT = prep.OUT
ROOT = prep.ROOT


def canonical(mol):
    conversion = ob.OBConversion()
    assert conversion.SetOutFormat("can")
    return conversion.WriteString(mol).strip().split()[0]


def coordinate_map(path):
    structure = prep.gemmi.read_structure(str(path))
    return {
        (chain.name, str(res.seqid), res.name, atom.name): np.array(
            [atom.pos.x, atom.pos.y, atom.pos.z]
        )
        for chain in structure[0]
        for res in chain
        for atom in res
        if not atom.element.is_hydrogen
    }


def identity_check(pair):
    folder = OUT / pair["id"]
    ccd = prep.gemmi.cif.read_file(str(prep.RAW / (pair["ligand"] + "_ccd.cif"))).sole_block()
    mol = prep.read_mol("sdf", folder / "experimental_ligand.sdf")
    mol.DeleteHydrogens()
    raw = canonical(mol)
    # Compare only stereocenters specified in the Chemical Component Dictionary.
    facade = ob.OBStereoFacade(mol)
    geometry_only = []
    for row in ccd.find("_chem_comp_atom.", ["atom_id", "pdbx_stereo_config"]):
        name, stereo = map(str, row)
        if name not in pair["ligand_atom_indices"]:
            continue
        atom = mol.GetAtom(pair["ligand_atom_indices"][name])
        if stereo == "N" and facade.HasTetrahedralStereo(atom.GetId()):
            tetra = facade.GetTetrahedralStereo(atom.GetId())
            cfg = tetra.GetConfig()
            cfg.specified = False
            tetra.SetConfig(cfg)
            geometry_only.append(name)
    actual = canonical(mol)
    expected = []
    for row in ccd.find("_pdbx_chem_comp_descriptor.", ["type", "descriptor"]):
        if str(row[0]) != "SMILES_CANONICAL":
            continue
        converter = ob.OBConversion()
        converter.SetInFormat("smi")
        reference = ob.OBMol()
        assert converter.ReadString(reference, prep.gemmi.cif.as_string(row[1]))
        reference.DeleteHydrogens()
        expected.append(canonical(reference))
    return {
        "pair": pair["id"],
        "experimental_geometry_smiles": raw,
        "CCD_specified_stereo_smiles": actual,
        "reference_smiles": expected,
        "geometry_stereocenters_unspecified_in_CCD": geometry_only,
        "CCD_connectivity_and_specified_stereochemistry_match": actual in expected,
        "note": "Geometry-only stereocenters are masked only for this identity comparison; no input coordinates or docking files change.",
    }


def main():
    pairs = json.loads((OUT / "preparation_manifest.json").read_text())
    identities = []
    audits = []
    for pair in pairs:
        identity = identity_check(pair)
        identities.append(identity)
        assert identity["CCD_connectivity_and_specified_stereochemistry_match"], pair["id"]
        if not pair["ready"]:
            continue
        folder = OUT / pair["id"]
        observed = coordinate_map(folder / "receptor_heavy.pdb")
        completed = coordinate_map(folder / "receptor_completed.pdb")
        assert set(observed).issubset(completed)
        max_shift = max(float(np.linalg.norm(v - completed[k])) for k, v in observed.items())
        assert max_shift < 1e-6
        expected_added = len(pair["receptor_chemistry_audit"]["modeled_atoms"])
        assert len(completed) - len(observed) == expected_added
        # Writer may renumber residues, so validate PDBQT by retained atom order/coordinates,
        # and retain original residue IDs in the completed PDB for contact analysis.
        lines = [
            line
            for line in (folder / "receptor.pdbqt").read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
        heavy = [line for line in lines if line.split()[-1] not in ["H", "HD"]]
        typed = np.array(
            [[float(line[30:38]), float(line[38:46]), float(line[46:54])] for line in heavy]
        )
        np.testing.assert_allclose(typed, np.array(list(completed.values())), atol=0.0011)
        counts = Counter(k[2] for k in completed if k[3] == "CA")
        aromatic_expected = (
            6 * (counts["PHE"] + counts["TYR"]) + 8 * counts["TRP"] + 3 * counts["HIS"]
        )
        aromatic_actual = sum(line.split()[-1] == "A" for line in heavy)
        assert aromatic_actual == aromatic_expected
        his_acceptors = sum(line[17:20] == "HIS" and line.split()[-1] == "NA" for line in heavy)
        assert his_acceptors == counts["HIS"]
        ligand_checks = []
        for variant in pair["variants"]:
            reference = prep.read_mol("sdf", folder / (variant["id"] + "_reference.sdf"))
            native = prep.coords(prep.read_mol("sdf", folder / "experimental_ligand.sdf"))
            np.testing.assert_allclose(prep.coords(reference), native, atol=1e-6)
            assert reference.GetTotalCharge() == variant["formal_charge"]
            ligand_checks.append(
                {
                    "variant": variant["id"],
                    "formal_charge": reference.GetTotalCharge(),
                    "heavy_coordinates_preserved": True,
                }
            )
        audits.append(
            {
                "pair": pair["id"],
                "observed_atoms": len(observed),
                "modeled_sidechain_atoms": expected_added,
                "maximum_observed_coordinate_shift_A": max_shift,
                "pdbqt_heavy_coordinates_match": True,
                "aromatic_carbon_atoms": aromatic_actual,
                "neutral_histidine_acceptors": his_acceptors,
                "ligand_checks": ligand_checks,
                "passed": True,
            }
        )
    (OUT / "ligand_identity_audit.json").write_text(json.dumps(identities, indent=2))
    (OUT / "input_validation.json").write_text(
        json.dumps(
            {
                "pairs": audits,
                "all_passed": all(a["passed"] for a in audits),
                "docking_results_validated": False,
            },
            indent=2,
        )
    )
    print(
        "Passed identity checks for",
        len(identities),
        "ligands and input checks for",
        len(audits),
        "docking pairs.",
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    parser.add_argument("--raw-dir", type=Path, default=prep.RAW)
    args = parser.parse_args()
    OUT = args.output_dir.resolve()
    prep.RAW = args.raw_dir.resolve()
    main()
