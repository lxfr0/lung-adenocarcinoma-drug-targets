"""
Author: Alexander Rahman
Purpose: Check donor-level count assembly, expression thresholds, and summary calculations.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


def test_donor_scoring_separates_complex_subunits_from_joint_detection():
    path = Path(__file__).resolve().parents[1] / "stage_02_tcell_signaling/20_score_donor_candidates.py"
    spec = importlib.util.spec_from_file_location("donor_scoring", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    counts = np.zeros((25, 3))
    counts[:2, 0] = 1
    counts[12:14, 1] = 1
    counts[14:16, 2] = 1
    obs = pd.DataFrame({
        "donor_id": ["d1"] * 24 + ["d2"],
        "compartment": ["Stromal"] * 12 + ["T"] * 12 + ["Stromal"],
    })
    candidate = {"candidate_id": "resolved", "group_a": "Stromal", "group_b": "T",
                 "genes_a": ("L",), "genes_b": ("R1", "R2")}
    missing_gene = {**candidate, "candidate_id": "unmeasured", "genes_b": ("R1", "R3")}
    results = list(module.score_cohort(
        obs, csr_matrix(counts), np.full(25, 100.0), ["L", "R1", "R2"],
        [candidate, missing_gene], "test", "external", 10, [(0.1, "at10"), (0.2, "at20")],
    ))
    resolved, unmeasured, low_cells, _ = results
    assert resolved["at10"] and not resolved["at20"]
    assert resolved["joint_detection_b"] == 0.0
    assert resolved["rna_compatibility"] == 2 / 12
    assert json.loads(resolved["gene_pseudobulk_cpm_b"]) == {"R1": 1666.66666667, "R2": 1666.66666667}
    assert unmeasured["missing_genes_b"] == "R3" and unmeasured["at10"] is None
    assert low_cells["reasons"] == "insufficient_cells_a;insufficient_cells_b"
    assert low_cells["at10"] is None
