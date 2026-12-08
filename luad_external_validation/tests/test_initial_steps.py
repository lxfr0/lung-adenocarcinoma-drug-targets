"""
Author: Alexander Rahman
Purpose: Check discovery call grouping and the baseline donor recurrence criterion.
"""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_script(name: str):
    path = ROOT / "stage_02_tcell_signaling" / name
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_broad_group_collapses_t_states_only() -> None:
    module = load_script("10_freeze_candidate_manifest.py")
    assert module.broad_group("T_NK_7") == "T_NK"
    assert module.broad_group("Stromal") == "Stromal"


def test_recurrence_counts_external_broad_only(tmp_path: Path) -> None:
    module = load_script("00_verify_baseline.py")
    path = tmp_path / "donors.csv"
    fields = ["edge", "scope", "evaluable", "observed_support", "role"]
    rows = [
        ["CXCL12_CXCR4", "broad", "True", "True", "external"],
        ["CXCL12_CXCR4", "broad", "True", "False", "external_validation"],
        ["CXCL12_CXCR4", "T_NK_0", "True", "True", "external_validation"],
        ["CXCL12_CXCR4", "broad", "True", "True", "discovery_anchor"],
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fields)
        writer.writerows(rows)
    assert module.recurrence_counts(path) == {
        "supporting_external_donors": 1,
        "evaluable_external_donors": 2,
    }
