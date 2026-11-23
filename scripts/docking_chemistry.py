"""
Author: Alexander Rahman
Purpose: Assign reproducible, charge-conserving Gasteiger partial charges.
Inputs: An Open Babel molecule with formal charges and hydrogens assigned.
Outputs: Updated atom partial charges and a dictionary of charge-conservation diagnostics.
"""

from openbabel import openbabel as ob


def seeded_gasteiger(mol):
    # The OB 3.1 charge-model plugin consumes existing partial charges as seeds.
    # InitialPartialCharges() is commented out in its native implementation.
    # Seed formal charges explicitly; split carboxylate -1 over equivalent O atoms.
    mol.SetPartialChargesPerceived(True)
    for atom in ob.OBMolAtomIter(mol):
        atom.SetPartialCharge(float(atom.GetFormalCharge()))
    for atom in ob.OBMolAtomIter(mol):
        if atom.GetAtomicNum() != 6:
            continue
        oxygens = [neighbor for neighbor in ob.OBAtomAtomIter(atom) if neighbor.GetAtomicNum() == 8]
        if len(oxygens) == 2 and sum(a.GetFormalCharge() for a in oxygens) == -1:
            for oxygen in oxygens:
                oxygen.SetPartialCharge(-0.5)
    expected = sum(a.GetFormalCharge() for a in ob.OBMolAtomIter(mol))
    assert abs(sum(a.GetPartialCharge() for a in ob.OBMolAtomIter(mol)) - expected) < 1e-8
    assert ob.OBChargeModel.FindType("gasteiger").ComputeCharges(mol)
    actual = sum(a.GetPartialCharge() for a in ob.OBMolAtomIter(mol))
    assert abs(actual - expected) < 1e-7, (actual, expected)
    return {
        "formal_charge": expected,
        "partial_charge_sum": actual,
        "initialization": "Formal charges with symmetric anionic carboxylate oxygen seeds",
    }
