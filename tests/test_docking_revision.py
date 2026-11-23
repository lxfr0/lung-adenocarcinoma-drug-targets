"""
Author: Alexander Rahman
Purpose: Check charge conservation and repeatability of ligand preparation.
Inputs: SMILES strings covering neutral, cationic and anionic molecules.
Outputs: unittest pass/fail results.
"""

from pathlib import Path
import sys, unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from docking_chemistry import seeded_gasteiger, ob


class ChargeConservationTests(unittest.TestCase):
    # Known formal charges expose errors in the initial partial-charge assignment.
    def molecule(self, smiles):
        c = ob.OBConversion()
        c.SetInFormat("smi")
        m = ob.OBMol()
        self.assertTrue(c.ReadString(m, smiles))
        m.AddHydrogens()
        return m

    def test_ammonium_preserves_positive_charge(self):
        self.assertAlmostEqual(seeded_gasteiger(self.molecule("[NH4+]"))["partial_charge_sum"], 1)

    def test_carboxylate_preserves_negative_charge(self):
        self.assertAlmostEqual(
            seeded_gasteiger(self.molecule("CC(=O)[O-]"))["partial_charge_sum"], -1
        )

    def test_neutral_acid_stays_neutral(self):
        self.assertAlmostEqual(seeded_gasteiger(self.molecule("CC(=O)O"))["partial_charge_sum"], 0)

    def test_seed_reset_makes_assignment_repeatable(self):
        m = self.molecule("C[NH2+]CC[NH3+]")
        first = seeded_gasteiger(m)
        values = [a.GetPartialCharge() for a in ob.OBMolAtomIter(m)]
        second = seeded_gasteiger(m)
        self.assertAlmostEqual(first["partial_charge_sum"], 2)
        self.assertAlmostEqual(second["partial_charge_sum"], 2)
        for before, after in zip(values, ob.OBMolAtomIter(m)):
            self.assertAlmostEqual(before, after.GetPartialCharge())


if __name__ == "__main__":
    unittest.main()
