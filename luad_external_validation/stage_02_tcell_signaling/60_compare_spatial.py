"""Compare fibroblast-to-T-cell routes in annotated LUAD spatial sections.

Author: Alexander Rahman
Purpose: Apply the local receptor-label null used by the spatial analysis.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


ROUTES = (("CXCL12", "CXCR4"), ("APP", "CD74"))
T_TYPES = {"T CD4 memory", "T CD4 naive", "T CD8 memory", "T CD8 naive", "Treg"}
INTERIOR = "tumor interior"
BOUNDARY_STROMA = {"tumor-stroma boundary", "stroma", "myeloid-enriched stroma", "plasmablast-enriched stroma"}
MIN_CELLS = 10
PACKAGE = Path(__file__).resolve().parents[1]


def fraction(outcome):
    return float(np.mean(outcome)) if outcome.size else np.nan


def block_comparison(outcome, positive, blocks):
    sizes = np.bincount(blocks)
    n_positive = np.bincount(blocks, weights=positive)
    n_outcome = np.bincount(blocks, weights=outcome)
    n_variable = np.count_nonzero(
        (n_positive > 0) & (n_positive < sizes) & (n_outcome > 0) & (n_outcome < sizes)
    )
    prevalence = np.divide(n_positive, sizes, out=np.zeros_like(n_positive), where=sizes > 0)
    observed = fraction(outcome[positive])
    expected = float(n_outcome @ prevalence / n_positive.sum()) if positive.any() else np.nan
    return observed, expected, n_variable


def score_section(section, block_um):
    t_cells = section.loc[section["cell_type"].isin(T_TYPES)]
    fibroblasts = section.loc[section["cell_type"].eq("fibroblast")]
    xy = t_cells[["x_um", "y_um"]].to_numpy()
    grid = np.floor(xy / block_um).astype(int)
    blocks = pd.factorize(pd.MultiIndex.from_arrays([grid[:, 0], grid[:, 1], t_cells["cell_type"]]))[0]
    inside = t_cells["niche"].eq(INTERIOR).to_numpy()
    niche = t_cells["niche"].isin(BOUNDARY_STROMA | {INTERIOR}).to_numpy()
    labels = dict(donor=section["donor"].iloc[0], section=section["section"].iloc[0])
    tumor_xy = section.loc[section["cell_type"].str.startswith("tumor "), ["x_um", "y_um"]].to_numpy()
    tumor_dist, _ = cKDTree(tumor_xy).query(xy)
    baseline = []
    for region, names in (("tumor interior", {INTERIOR}), ("boundary and stroma", BOUNDARY_STROMA)):
        regional = section.loc[section["niche"].isin(names)]
        n_t = int(regional["cell_type"].isin(T_TYPES).sum())
        baseline.append({**labels, "region": region, "cells": len(regional), "t_cells": n_t,
                         "t_cell_fraction": n_t / len(regional) if len(regional) else np.nan})

    scores = []
    for ligand, receptor in ROUTES:
        for cutoff in (1, 2):
            ligand_coords = fibroblasts.loc[fibroblasts[ligand].ge(cutoff), ["x_um", "y_um"]].to_numpy()
            r_pos = t_cells[receptor].ge(cutoff).to_numpy()
            nearest, _ = cKDTree(ligand_coords).query(xy)
            # The expected fraction is exact under uniform reassignment of
            # receptor marks within each spatial tile and annotated T subtype.
            loc_obs, loc_exp, loc_blocks = block_comparison(inside[niche], r_pos[niche], blocks[niche])
            for radius in (20, 35, 50):
                near = nearest <= radius
                near_obs, near_exp, near_blocks = block_comparison(near, r_pos, blocks)
                tumor_obs, tumor_exp, tumor_blocks = block_comparison(tumor_dist <= radius, r_pos, blocks)
                scores.append({
                    **labels, "route": f"{ligand}-{receptor}", "min_transcripts": cutoff,
                    "radius_um": radius, "tile_um": block_um, "t_cells": len(t_cells),
                    "ligand_positive_fibroblasts": len(ligand_coords), "receptor_positive_t": int(r_pos.sum()),
                    "proximity_informative_blocks": near_blocks,
                    "proximity_observed": near_obs, "proximity_expected": near_exp,
                    "proximity_excess_pp": 100 * (near_obs - near_exp),
                    "proximity_gate": min(len(ligand_coords), r_pos.sum(), (~r_pos).sum()) >= MIN_CELLS and near_blocks > 0,
                    "interior_informative_blocks": loc_blocks,
                    "interior_rpos_observed": loc_obs, "interior_rpos_expected": loc_exp,
                    "interior_rneg_observed": fraction(inside[niche & ~r_pos]),
                    "interior_excess_pp": 100 * (loc_obs - loc_exp),
                    "interior_gate": min(r_pos[niche].sum(), (~r_pos[niche]).sum(), inside[niche].sum()) >= MIN_CELLS and loc_blocks > 0,
                    "tumor_neighbor_excess_pp": 100 * (tumor_obs - tumor_exp),
                    "tumor_neighbor_gate": min(len(tumor_xy), r_pos.sum(), (~r_pos).sum()) >= MIN_CELLS and tumor_blocks > 0,
                    "interior_rpos_near_ligand": fraction(inside[niche & r_pos & near]),
                    "interior_rpos_far_from_ligand": fraction(inside[niche & r_pos & ~near]),
                })
    return scores, baseline


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PACKAGE / "data/spatial/he_cosmx/focal_cells.csv.gz")
    parser.add_argument("--outdir", type=Path, default=PACKAGE / "results/60_spatial_validation")
    options = parser.parse_args()
    cells = pd.read_csv(options.input)
    columns = {"cell_id", "donor", "section", "x_um", "y_um", "cell_type", "niche"}
    columns.update(gene for pair in ROUTES for gene in pair)
    missing = columns.difference(cells.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if cells[list(columns)].isna().any().any() or cells.duplicated(["section", "cell_id"]).any():
        raise ValueError("Missing required values or duplicate cell IDs")
    if (cells.groupby("section")["donor"].nunique() != 1).any():
        raise ValueError("Every section must map to one donor")
    scores, baseline = [], []
    for _, section in cells.groupby("section"):
        results, regions = score_section(section, block_um=250)
        scores.extend(results)
        baseline.extend(regions)
    frame = pd.DataFrame(scores)
    options.outdir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(options.outdir / "section_effects.csv", index=False)
    pd.DataFrame(baseline).to_csv(options.outdir / "section_t_cell_fractions.csv", index=False)

    keys = ["donor", "section", "min_transcripts", "radius_um"]
    for outcome in ("proximity", "interior", "tumor_neighbor"):
        gate = f"{outcome}_gate"
        paired = frame.loc[frame[gate]].pivot(index=keys, columns="route", values=f"{outcome}_excess_pp").dropna()
        donors = paired.groupby(["donor", "min_transcripts", "radius_um"])
        result = donors.mean().join(donors.size().rename("matched_sections"))
        result.to_csv(options.outdir / f"donor_{outcome}_effects.csv")
    print(f"Compared {len(cells):,} cells in {cells['section'].nunique()} sections from {cells['donor'].nunique()} donors")


if __name__ == "__main__":
    main()
