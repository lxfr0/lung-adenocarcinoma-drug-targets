"""
Author: Alexander Rahman
Purpose: Check fixed-frame pose RMSD, symmetry and Vina pose parsing.
Inputs: Synthetic coordinates, a symmetric molecule and temporary PDBQT text.
Outputs: unittest pass/fail results.
"""

import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
spec = importlib.util.spec_from_file_location(
    "evaluation", ROOT / "scripts/25_evaluate_redocking.py"
)
evaluation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evaluation)


class DockingValidationTests(unittest.TestCase):
    # A rigid translation must remain visible when comparing poses in the receptor frame.
    def test_translation_is_not_fitted_away(self):
        points = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 1.0, 4.0]])
        value = evaluation.fixed_frame_rmsd(points, points + [10, 0, 0], np.array([[0, 1, 2]]))
        self.assertAlmostEqual(value, 10)

    def test_symmetry_equivalent_atoms_can_swap(self):
        points = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 1.0, 4.0]])
        self.assertAlmostEqual(
            evaluation.fixed_frame_rmsd(
                points, points[[0, 2, 1]], np.array([[0, 1, 2], [0, 2, 1]])
            ),
            0,
        )

    def test_parser_rejects_missing_heavy_atom(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "missing.pdbqt"
            path.write_text("MODEL 1\nREMARK VINA RESULT: -7.0 0.0 0.0\nENDMDL\n")
            with self.assertRaises(AssertionError):
                evaluation.parse_poses(path, 1)

    def test_parser_rejects_truncated_output(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "truncated.pdbqt"
            path.write_text("MODEL 1\nREMARK VINA RESULT: -7.0 0.0 0.0\n")
            with self.assertRaises(AssertionError):
                evaluation.parse_poses(path, 1)

    def test_chemical_graph_symmetry_preserves_elements(self):
        ob = evaluation.ob
        mol = ob.OBMol()
        conversion = ob.OBConversion()
        conversion.SetInFormat("smi")
        conversion.ReadString(mol, "FCF")
        maps = evaluation.automorphisms(mol)
        self.assertEqual(len(maps), 2)
        elements = [a.GetAtomicNum() for a in ob.OBMolAtomIter(mol)]
        for mapping in maps:
            self.assertEqual([elements[i] for i in mapping], elements)


if __name__ == "__main__":
    unittest.main()
