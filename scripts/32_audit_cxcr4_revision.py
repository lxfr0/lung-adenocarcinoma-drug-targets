"""
Author: Alexander Rahman
Purpose: Audit prepared CXCR4 chemical identities, charge totals and heavy atoms.
Inputs: Stage 28 ligand/receptor files, CCD structures and the baseline artifact manifest.
Outputs: input_validation.json and baseline_preservation.json in cxcr4_revision_v2.
"""

from pathlib import Path
import importlib.util, json, csv
from collections import Counter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"
spec = importlib.util.spec_from_file_location("audit", ROOT / "scripts/23b_audit_docking_inputs.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
prep = audit.prep


def lines(path):
    return [s for s in path.read_text().splitlines() if s.startswith(("ATOM  ", "HETATM"))]


def heavy(items):
    return [s for s in items if s.split()[-1] not in ("HD", "H")]


def xyz(items):
    return np.array([[float(s[30:38]), float(s[38:46]), float(s[46:54])] for s in items])


def main():
    original_raw = prep.RAW
    checks = []
    for target in ["mavorixafor_8ZPM", "IT1t_3ODU"]:
        folder = OUT / target
        meta = json.loads((folder / "preparation.json").read_text())
        meta["id"] = target
        audit.OUT = OUT
        prep.RAW = (
            ROOT / "data/external/cxcr4_revision_v2" if target == "IT1t_3ODU" else original_raw
        )
        identity = audit.identity_check(meta)
        assert identity["CCD_connectivity_and_specified_stereochemistry_match"], identity
        # Compare original heavy atoms with their serialized positions before checking charges.
        observed = audit.coordinate_map(folder / "receptor_heavy.pdb")
        completed = audit.coordinate_map(folder / "receptor_completed.pdb")
        assert set(observed) == set(completed), (
            "These two CXCR4 structures require no modeled sidechains"
        )
        assert all(np.array_equal(value, completed[key]) for key, value in observed.items())
        residues = Counter(key[2] for key in completed if key[3] == "CA")
        formal = (
            json.loads((folder / "charge_correction.json").read_text())["receptor"]["formal_charge"]
            if target == "mavorixafor_8ZPM"
            else meta["receptor_charges"]["formal_charge"]
        )
        receptor_checks = []
        for state in ["HIE", "HID"]:
            atoms = lines(folder / f"receptor_{state}.pdbqt")
            h = heavy(atoms)
            np.testing.assert_allclose(xyz(h), np.array(list(completed.values())), atol=0.0011)
            assert (
                sum(s.split()[-1] == "A" for s in h)
                == 6 * (residues["PHE"] + residues["TYR"])
                + 8 * residues["TRP"]
                + 3 * residues["HIS"]
            )
            assert sum(s[17:20] == "HIS" and s.split()[-1] == "NA" for s in h) == residues["HIS"]
            total = sum(float(s[70:76]) for s in atoms)
            # 0.001-unit atom-charge serialization; conservative worst-case accumulated rounding.
            bound = len(atoms) * 0.0005 + 1e-6
            assert abs(total - formal) <= bound
            receptor_checks.append(
                {
                    "state": state,
                    "formal_charge": formal,
                    "PDBQT_charge_sum": total,
                    "rounding_error": total - formal,
                    "rounding_error_bound": bound,
                    "atoms": len(atoms),
                    "heavy_coordinates_and_atom_types_checked": True,
                }
            )
        native = prep.coords(prep.read_mol("sdf", folder / "experimental_ligand.sdf"))
        reference = prep.read_mol("sdf", folder / "ligand_reference.sdf")
        np.testing.assert_allclose(prep.coords(reference), native, atol=1e-6)
        ligand_atoms = lines(folder / "ligand.pdbqt")
        lh = sorted(heavy(ligand_atoms), key=lambda s: int(s[6:11]))
        assert [int(s[6:11]) for s in lh] == list(range(1, len(native) + 1))
        np.testing.assert_allclose(xyz(lh), native, atol=0.0011)
        total = sum(float(s[70:76]) for s in ligand_atoms)
        formal = reference.GetTotalCharge()
        assert abs(total - formal) <= len(ligand_atoms) * 0.0005 + 1e-6
        checks.append(
            {
                "target": target,
                "ligand_identity": identity,
                "receptor": receptor_checks,
                "ligand": {
                    "formal_charge": formal,
                    "PDBQT_charge_sum": total,
                    "heavy_coordinates_preserved": True,
                },
                "all_passed": True,
            }
        )
    baseline = ROOT / "results/docking/redocking_v1/artifact_manifest.csv"
    verified = []
    for row in csv.DictReader(baseline.open()):
        assert prep.sha(ROOT / row["path"]) == row["sha256"], row["path"]
        verified.append(row["path"])
    (OUT / "input_validation.json").write_text(
        json.dumps({"checks": checks, "all_passed": True}, indent=2)
    )
    (OUT / "baseline_preservation.json").write_text(
        json.dumps(
            {
                "baseline_manifest_sha256": prep.sha(baseline),
                "verified_unchanged_count": len(verified),
                "verified_paths": verified,
            },
            indent=2,
        )
    )
    print(
        "Passed revised input audits for 2 complexes; preserved",
        len(verified),
        "baseline artifacts.",
    )
    for c in checks:
        print(
            c["target"],
            "ligand charge",
            c["ligand"]["PDBQT_charge_sum"],
            "receptor charges",
            [r["PDBQT_charge_sum"] for r in c["receptor"]],
        )


if __name__ == "__main__":
    main()
