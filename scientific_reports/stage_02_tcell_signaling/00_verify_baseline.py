"""
Author: Alexander Rahman
Purpose: Check the archived discovery-call and donor-recurrence handoff against study totals.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "source_data" / "baseline_snapshot"
DEFAULT_OUTPUT = ROOT / "results" / "00_baseline_verification"

REQUIRED_FILES = {
    "t_cell_calls": "t_cell_exploratory_calls.csv",
    "cellphonedb_means": "statistical_analysis_means_kim_luad.txt",
    "cellphonedb_deconvoluted": "statistical_analysis_deconvoluted_kim_luad.txt",
    "donor_edges": "all_donor_edge_detection.csv",
    "cohort_edges": "study_edge_recurrence.csv",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def csv_shape(path: Path, delimiter: str = ",") -> tuple[int, list[str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader)
        rows = sum(1 for _ in reader)
    return rows, header


def bool_value(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes"}


def recurrence_counts(path: Path) -> dict[str, int]:
    required = {"edge", "scope", "evaluable", "observed_support", "role"}
    evaluable = 0
    supporting = 0
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing required donor-edge columns: {sorted(missing)}")
        for row in reader:
            if row["edge"] != "CXCL12_CXCR4" or row["scope"] != "broad":
                continue
            if row["role"] not in {"external", "external_validation"} or not bool_value(
                row["evaluable"]
            ):
                continue
            evaluable += 1
            supporting += int(bool_value(row["observed_support"]))
    return {"supporting_external_donors": supporting, "evaluable_external_donors": evaluable}


def verify(input_dir: Path) -> dict[str, Any]:
    missing_files = [name for name in REQUIRED_FILES.values() if not (input_dir / name).is_file()]
    if missing_files:
        raise FileNotFoundError(f"Missing baseline snapshot files: {missing_files}")

    files: dict[str, Any] = {}
    for key, name in REQUIRED_FILES.items():
        path = input_dir / name
        delimiter = "\t" if path.suffix == ".txt" else ","
        rows, columns = csv_shape(path, delimiter=delimiter)
        files[key] = {
            "filename": name,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "rows": rows,
            "columns": columns,
        }

    with (input_dir / REQUIRED_FILES["t_cell_calls"]).open(
        "r", encoding="utf-8-sig", newline=""
    ) as handle:
        calls = list(csv.DictReader(handle))
    distinct_interactions = len({row["id_cp_interaction"] for row in calls})
    recurrence = recurrence_counts(input_dir / REQUIRED_FILES["donor_edges"])

    checks = {
        "nominal_call_rows_expected_1961": len(calls) == 1961,
        "distinct_interactions_expected_178": distinct_interactions == 178,
        "cxcl12_cxcr4_external_recurrence_expected_42_of_49": recurrence
        == {"supporting_external_donors": 42, "evaluable_external_donors": 49},
    }
    return {
        "status": "verified" if all(checks.values()) else "review",
        "files": files,
        "observed": {
            "nominal_call_rows": len(calls),
            "distinct_interactions": distinct_interactions,
            **recurrence,
        },
        "checks": checks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Return a nonzero status when a historical expected-value check differs.",
    )
    args = parser.parse_args()

    report = verify(args.input_dir.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / "baseline_verification.json"
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report["observed"], indent=2))
    print(f"Status: {report['status']}")
    print(f"Wrote: {output}")
    return int(args.strict and report["status"] != "verified")


if __name__ == "__main__":
    raise SystemExit(main())
