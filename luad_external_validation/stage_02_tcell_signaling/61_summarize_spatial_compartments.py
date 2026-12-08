"""
Author: Alexander Rahman
Purpose: Reproduce the paired T-cell compartment fractions and median-section map in Figure 4.
"""

import argparse
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
T_TYPES = {"T CD4 memory", "T CD4 naive", "T CD8 memory", "T CD8 naive", "Treg", "T cell"}
COMPARTMENTS = {
    "tumor interior": "Tumor interior",
    "tumor-stroma boundary": "Boundary and stroma",
    "stroma": "Boundary and stroma",
    "myeloid-enriched stroma": "Boundary and stroma",
    "plasmablast-enriched stroma": "Boundary and stroma",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/spatial/he_cosmx/focal_cells.csv.gz")
    parser.add_argument("--outdir", type=Path, default=ROOT / "results/61_spatial_compartments")
    args = parser.parse_args()

    columns = ["cell_id", "donor", "section", "cell_type", "niche", "x_um", "y_um"]
    cells = pd.read_csv(args.input, usecols=columns)
    if cells[columns].isna().any().any() or cells.duplicated(["section", "cell_id"]).any():
        raise ValueError("Spatial input contains missing values or duplicate cell IDs.")
    if (cells.groupby("section")["donor"].nunique() != 1).any():
        raise ValueError("Every section must map to one donor.")
    cells["compartment"] = cells["niche"].map(COMPARTMENTS)
    cells["is_t_cell"] = cells["cell_type"].isin(T_TYPES)
    eligible = cells.loc[cells["compartment"].notna()].copy()
    eligible["study"] = "He 2022"
    eligible["platform"] = "CosMx"
    ids = ["study", "platform", "donor"]
    sections = eligible.groupby([*ids, "section", "compartment"], as_index=False).agg(
        t_cells=("is_t_cell", "sum"), all_cells=("is_t_cell", "size"),
    )
    sections["t_cell_fraction"] = sections["t_cells"] / sections["all_cells"]
    donors = sections.groupby([*ids, "compartment"], as_index=False).agg(
        mean_section_t_fraction=("t_cell_fraction", "mean"), sections=("section", "size"),
    )
    section_counts = eligible.groupby("section").size().sort_values()
    median_section = section_counts.index[len(section_counts) // 2]
    map_columns = ["section", "x_um", "y_um", "compartment", "is_t_cell"]
    positions = eligible.loc[eligible["section"].eq(median_section), map_columns]
    positions = positions.assign(is_t_cell=positions["is_t_cell"].astype(int))

    args.outdir.mkdir(parents=True, exist_ok=True)
    sections.to_csv(args.outdir / "section_compartment_t_fraction.csv", index=False)
    donors.to_csv(args.outdir / "donor_compartment_t_fraction.csv", index=False)
    positions.to_csv(args.outdir / "cosmx_section_map.csv.gz", index=False)
    print(f"Summarized {len(section_counts)} sections across {eligible['donor'].nunique()} donors.")
    print(f"Median mapped section: {median_section} ({len(positions):,} cells)")


if __name__ == "__main__":
    main()
