"""
Author: Alexander Rahman
Purpose: Check within-cohort rank alignment and deterministic donor permutations.
"""

import importlib
from pathlib import Path

import numpy as np


def test_cohort_shuffle_detects_binary_ceiling_and_retains_rank_signal(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "stage_02_tcell_signaling"))
    module = importlib.import_module("40_specificity_controls")
    a = np.array([0.2, 0.3, 0.4, 0.8, 0.6, 0.5])
    b = np.array([0.15, 0.22, 0.7, 0.9, 0.4, 0.12])
    blocks = [("one", np.arange(3)), ("two", np.arange(3, 6))]
    permutations = np.array([[0, 1, 2, 3, 4, 5], [2, 1, 0, 5, 4, 3]])
    binary, detection, _, limiting = module.permutation_summary("pair", (a, b, a, b), blocks, permutations)
    assert binary["observed"] == binary["permutation_mean"] == 1
    assert binary["informative_cohorts"] == 0 and np.isnan(binary["one_sided_p"])
    assert np.isclose(detection["observed"], 1) and detection["informative_cohorts"] == 2
    assert detection["null_low"] < 0 < detection["null_high"]
    assert np.isclose(limiting["observed"], np.minimum(a, b).mean())


def test_matched_pairs_skip_annotated_pairs_and_limit_reuse(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "stage_02_tcell_signaling"))
    module = importlib.import_module("40_specificity_controls")
    receptors = {f"B{i}": i / 20 for i in range(9)}
    pairs = module.matched_pairs({"A": 0.25}, receptors, {("A", "B0")})
    assert [pair[1] for pair in pairs] == ["B1", "B2", "B3", "B4", "B5"]
