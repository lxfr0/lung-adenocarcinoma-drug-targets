"""
Author: Alexander Rahman
Purpose: Summarize CXCR4 protocol and control performance and fingerprint the outputs.
Inputs: Completed 8ZPM and 3ODU metrics, preparation audit, and locked protocol selection.
Outputs: CXCR4 sensitivity summary and artifact_manifest.csv.
"""

from pathlib import Path
import hashlib
import json
from docking_tools import summarize, read_rows


def main():
    root = Path(__file__).resolve().parents[1]
    folder = root / "results/docking/cxcr4_revision_v2"
    lock = json.loads((folder / "selection_lock.json").read_text())
    target_table = folder / "mavorixafor_8ZPM/protocol_summary.csv"
    if hashlib.sha256(target_table.read_bytes()).hexdigest() != lock["target_summary_sha256"]:
        raise ValueError("Target results have changed since the protocol selection was locked.")
    if not json.loads((folder / "input_validation.json").read_text())["all_passed"]:
        raise ValueError("Review the chemical input audit before summarizing.")
    # Report the control separately so it cannot influence target protocol selection.
    rows = read_rows(target_table) + read_rows(folder / "IT1t_3ODU/protocol_summary.csv")
    summarize(
        folder,
        "CXCR4 sensitivity and transfer control",
        rows,
        (
            "target_complex",
            "protocol",
            "runs",
            "top_pose_passes",
            "top_rmsd_min_A",
            "top_rmsd_max_A",
        ),
    )


if __name__ == "__main__":
    main()
