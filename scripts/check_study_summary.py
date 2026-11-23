"""
Author: Alexander Rahman
Purpose: Recalculate the cohort totals and primary redocking recovery from two study tables.
Inputs: examples/cohort_inventory.csv and examples/primary_pose_metrics.csv.
Outputs: Printed cohort totals and per-complex pose-recovery counts and RMSD ranges.
"""

import csv
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
RMSD_CUTOFF = 2.0  # angstroms, measured on the highest-scoring ligand pose


def read_rows(filename):
    with (EXAMPLES / filename).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def summarize_cohorts():
    rows = read_rows("cohort_inventory.csv")
    cohorts = [row for row in rows if row["Study"] != "Total"]
    (total,) = [row for row in rows if row["Study"] == "Total"]
    if len({row["Study"] for row in cohorts}) != len(cohorts):
        raise ValueError("Duplicate study in cohort inventory")

    # Check the displayed total against independent sums over the individual studies.
    print(f"{len(cohorts)} cohorts")
    for column in ("Donors", "Eligible cells", "Fitted cells"):
        value = sum(int(row[column].replace(",", "")) for row in cohorts)
        if value != int(total[column].replace(",", "")):
            raise ValueError(f"Total disagrees with the individual studies for {column}")
        print(f"  {column}: {value:,}")


def summarize_poses():
    rows = read_rows("primary_pose_metrics.csv")
    if len({row["Seed"] for row in rows}) != len(rows) or not rows:
        raise ValueError("Each primary run needs a distinct seed")
    for structure, pair in (
        ("3TZM", "TGFBR1 / SB-431542"),
        ("8ZPM", "CXCR4 / mavorixafor"),
    ):
        # The study's primary criterion uses the top-ranked pose for each seed.
        deviations = [float(row[f"{structure} top"]) for row in rows]
        recovered = sum(value <= RMSD_CUTOFF for value in deviations)
        print(
            f"{pair} ({structure}): {recovered}/{len(rows)} top poses within {RMSD_CUTOFF:g} A; "
            f"RMSD {min(deviations):.3f} to {max(deviations):.3f} A"
        )


if __name__ == "__main__":
    summarize_cohorts()
    summarize_poses()
