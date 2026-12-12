"""Score cell-resolved LUAD spatial evidence using verified patient inputs.

Author: Alexander Rahman
Purpose: Pool the verified CosMx and Xenium sections, calculate donor-level
spatial effects, and summarize primary and sensitivity estimates.
"""

import argparse
from importlib import import_module
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import t


pilot = import_module("60_compare_spatial")
PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "data/spatial"
ID_COLUMNS = ["study", "platform", "donor", "section"]


def prepared_inputs(extra):
    he = pd.read_csv(ROOT / "he_cosmx/focal_cells.csv.gz")
    he["study"], he["platform"] = "He 2022", "CosMx"
    qiao = pd.read_csv(ROOT / "qiao/focal_cells.csv.gz")
    qiao["study"], qiao["platform"] = "GSE287472", "CosMx"
    qiao["niche"] = "unclassified"
    return [he, qiao, *(pd.read_csv(path) for path in extra)]


def identities(section):
    types = section["cell_type"].str.strip()
    t_cells = section.loc[types.isin(pilot.T_TYPES | {"T cell"})].copy()
    fibroblasts = section.loc[types.str.casefold().eq("fibroblast")]
    malignant = types.str.casefold().str.startswith("tumor ") | types.str.casefold().isin({"tumor", "malignant"})
    epithelial = types.str.casefold().eq("epithelial") & (not malignant.any())
    return t_cells, fibroblasts, section.loc[malignant], section.loc[epithelial]


def distance(reference, query):
    coords = reference[["x_um", "y_um"]].to_numpy(dtype=float)
    return cKDTree(coords).query(query)[0]


def measure(outcome, positive, blocks, target_count, minimum):
    observed, expected, variable = (pilot.block_comparison(outcome, positive, blocks)
                                    if len(outcome) else (np.nan, np.nan, 0))
    counts = (positive.sum(), (~positive).sum(), target_count)
    return {
        "rpos": int(counts[0]), "rneg": int(counts[1]), "target_cells": int(target_count),
        "informative_blocks": int(variable), "effect_pp": 100 * (observed - expected),
        "observed": observed, "expected": expected,
        "outcome_positive": int(outcome.sum()), "rpos_outcome_positive": int((outcome & positive).sum()),
        "eligible": bool(min(counts) >= minimum and variable > 0),
    }


def score_unit(section, identifiers, cfg):
    t_cells, fibroblasts, malignant, epithelial = identities(section)
    xy = t_cells[["x_um", "y_um"]].to_numpy(dtype=float)
    tile = np.floor(xy / cfg["conditioning_tile_um"]).astype(int)
    subtypes = t_cells["cell_type"].str.strip()
    blocks = pd.factorize(pd.MultiIndex.from_arrays([tile[:, 0], tile[:, 1], subtypes]))[0]
    min_cells = cfg["minimum_endpoint_cells"]
    niche = t_cells["niche"].isin(pilot.BOUNDARY_STROMA | {pilot.INTERIOR}).to_numpy()
    inside = t_cells["niche"].eq(pilot.INTERIOR).to_numpy()
    radii = [cfg["primary_radius_um"], *cfg["sensitivity_radii_um"]]
    d_to_malignant = distance(malignant, xy)
    d_to_epithelial = distance(epithelial, xy)
    rows, coverage = [], []
    for ligand, receptor in cfg["routes"]:
        route = f"{ligand}-{receptor}"
        measured = all(g in section and section[g].notna().all() for g in (ligand, receptor))
        coverage.append({**identifiers, "route": route, "measured": measured, "t_cells": len(t_cells),
                         "fibroblasts": len(fibroblasts), "malignant_cells": len(malignant),
                         "epithelial_proxy_cells": len(epithelial), "niche_annotated_t_cells": int(niche.sum())})
        if not measured:
            continue
        for cutoff in (cfg["primary_transcript_count"], cfg["sensitivity_transcript_count"]):
            positive = t_cells[receptor].ge(cutoff).to_numpy()
            lig_cells = fibroblasts.loc[fibroblasts[ligand].ge(cutoff)]
            d_to_ligand = distance(lig_cells, xy)
            base = {**identifiers, "route": route, "min_transcripts": cutoff}
            loc = measure(inside[niche], positive[niche], blocks[niche], int((inside & niche).sum()), min_cells)
            rows.append({**base, "endpoint": "tumor_interior", "radius_um": cfg["primary_radius_um"], **loc})
            for radius in radii:
                for endpoint, distances, count in (
                    ("proximity", d_to_ligand, len(lig_cells)),
                    ("malignant_neighbor", d_to_malignant, len(malignant)),
                    ("epithelial_neighbor_proxy", d_to_epithelial, len(epithelial)),
                ):
                    metric = measure(distances <= radius, positive, blocks, count, min_cells)
                    rows.append({**base, "endpoint": endpoint, "radius_um": radius, **metric})
                if len(malignant) and niche.any():
                    near_ligand = d_to_ligand <= radius
                    far_malignant = d_to_malignant > radius
                    joint = near_ligand & far_malignant
                    structures = min(len(lig_cells), len(malignant))
                    within_neighborhood = niche & near_ligand
                    for endpoint, outcome, included in (
                        ("near_ligand_far_malignant", joint, niche),
                        ("far_malignant_among_ligand_neighbors", far_malignant, within_neighborhood),
                    ):
                        metric = measure(outcome[included], positive[included], blocks[included], structures, min_cells)
                        rows.append({**base, "endpoint": endpoint, "radius_um": radius, **metric})
    return rows, coverage


def estimate(values):
    n = len(values)
    mean = float(values.mean())
    half = float(t.ppf(0.975, n - 1) * values.sem()) if n > 1 else np.nan
    return dict(donors=n, mean_pp=mean, ci95_low_pp=mean - half, ci95_high_pp=mean + half,
                positive_donors=int((values > 0).sum()))


def aggregate_estimates(frame, units, value):
    rows = []
    for key, group in frame.groupby(units):
        labels = dict(zip(units, key))
        for assay, platform in group.groupby("platform"):
            values = platform.groupby(["study", "donor"])[value].mean()
            rows.append({**labels, "scope": assay, **estimate(values)})
        values = group.groupby(["study", "donor"])[value].mean()
        rows.append({**labels, "scope": "All patients", **estimate(values)})
        for study in sorted(group["study"].unique()):
            remaining = values.loc[values.index.get_level_values("study") != study]
            if not remaining.empty:
                rows.append({**labels, "scope": f"Omit {study}", **estimate(remaining)})
    return pd.DataFrame(rows)


def summarize(effects, outdir):
    scores = effects.loc[effects["eligible"]].copy()
    units = ["endpoint", "radius_um", "min_transcripts"]
    grouped = ["study", "platform", "donor", *units]
    donor = scores.groupby([*grouped, "route"], as_index=False).agg(
        effect_pp=("effect_pp", "mean"), regions=("section", "size"),
    )
    donor.to_csv(outdir / "donor_effects.csv", index=False)
    aggregate_estimates(donor, [*units, "route"], "effect_pp").to_csv(outdir / "combined_estimates.csv", index=False)
    rows = []
    for key, group in donor.groupby(["study", "platform", *units, "route"]):
        rows.append(dict(zip(["study", "platform", *units, "route"], key), **estimate(group["effect_pp"])))
    pd.DataFrame(rows).to_csv(outdir / "cohort_estimates.csv", index=False)

    pairs = scores.pivot(index=[*ID_COLUMNS, *units], columns="route", values="effect_pp")
    pair_names = ["CXCL12-CXCR4", "APP-CD74"]
    pairs = pairs.reindex(columns=pair_names).dropna().reset_index()
    pairs["cxcl12_minus_app_pp"] = pairs[pair_names[0]] - pairs[pair_names[1]]
    comparisons = pairs.groupby(grouped, as_index=False).agg(
        cxcl12_cxcr4_pp=(pair_names[0], "mean"), app_cd74_pp=(pair_names[1], "mean"),
        cxcl12_minus_app_pp=("cxcl12_minus_app_pp", "mean"), shared_regions=("section", "size"),
    )
    comparisons.to_csv(outdir / "paired_donor_effects.csv", index=False)
    aggregate_estimates(comparisons, units, "cxcl12_minus_app_pp").to_csv(outdir / "paired_estimates.csv", index=False)


def summarize_compartments(inputs, outdir):
    names = {name: "Boundary and stroma" for name in pilot.BOUNDARY_STROMA}
    names[pilot.INTERIOR] = "Tumor interior"
    zones = inputs["niche"].map(names)
    subset = inputs.loc[zones.notna(), ID_COLUMNS + ["cell_type"]].copy()
    subset["compartment"] = zones.loc[subset.index]
    subset["is_t_cell"] = subset["cell_type"].isin(pilot.T_TYPES | {"T cell"})
    sections = subset.groupby([*ID_COLUMNS, "compartment"], as_index=False).agg(
        t_cells=("is_t_cell", "sum"), all_cells=("is_t_cell", "size"),
    )
    sections["t_cell_fraction"] = sections["t_cells"] / sections["all_cells"]
    sections.to_csv(outdir / "section_compartment_t_fraction.csv", index=False)
    donors = sections.groupby(["study", "platform", "donor", "compartment"], as_index=False).agg(
        mean_section_t_fraction=("t_cell_fraction", "mean"), sections=("section", "size"),
    )
    donors.to_csv(outdir / "donor_compartment_t_fraction.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=PACKAGE / "results/61_spatial_expansion")
    parser.add_argument("--config", type=Path, default=PACKAGE / "configs/spatial_expansion.json")
    parser.add_argument("--additional", type=Path, action="append", default=[])
    parser.add_argument("--study", help="Restrict the report to one named dataset")
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    args.outdir.mkdir(parents=True, exist_ok=True)
    sections, checks = [], []
    required = {*ID_COLUMNS, "cell_id", "cell_type", "niche", "x_um", "y_um"}
    inputs = pd.concat(prepared_inputs(args.additional), ignore_index=True)
    if args.study:
        inputs = inputs.loc[inputs["study"].eq(args.study)]
        if inputs.empty:
            parser.error(f"No input for study {args.study!r}")
    if required.difference(inputs.columns) or inputs[list(required)].isna().any().any():
        raise ValueError("Spatial units require verified labels, cell annotations and coordinates")
    if inputs.duplicated([*ID_COLUMNS, "cell_id"]).any():
        raise ValueError("Duplicate cell ID in an analysis unit")
    for ids, section in inputs.groupby(ID_COLUMNS):
        scores, coverage = score_unit(section, dict(zip(ID_COLUMNS, ids)), cfg)
        sections.extend(scores)
        checks.extend(coverage)
    effects = pd.DataFrame(sections)
    effects.to_csv(args.outdir / "region_effects.csv", index=False)
    pd.DataFrame(checks).to_csv(args.outdir / "region_coverage.csv", index=False)
    summarize(effects, args.outdir)
    summarize_compartments(inputs, args.outdir)
    print(f"Scored {inputs.groupby(ID_COLUMNS).ngroups} spatial units from {inputs.groupby(['study', 'donor']).ngroups} verified patients")


if __name__ == "__main__":
    main()
