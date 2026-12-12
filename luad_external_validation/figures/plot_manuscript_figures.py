"""Render main Figures 2–5 and Supplementary Figures S4–S6 from released data.

Author: Alexander Rahman.
"""

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import numpy as np

CX = "#245A80"
APP = "#A3533F"
GRAY = "#63717A"
DARK = "#263442"
HERE = Path(__file__).resolve().parent
DEFAULT_OUTPUT = HERE.parents[1] / "results" / "luad_external_validation_figures"
COHORT_NAMES = {
    "He_CRA001963": "He",
    "Lambrechts_EMTAB6149": "Lambrechts",
    "Laughney_GSE123902": "Laughney",
    "Lee_CELLxGENE": "Lee",
    "Maroni_GSE136246": "Maroni",
    "Wu_GSE148071": "Wu",
    "Yang_GSE171145": "Yang",
    "Zilionis_GSE127465": "Zilionis",
}


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def tune(ax):
    ax.grid(axis="x", color="#E0E5E8", lw=.55, zorder=0)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#9AA7AE")
    ax.tick_params(axis="y", length=0)


def interval(ax, y, estimate, lower, upper, color, marker):
    ax.errorbar(estimate, y, xerr=[[max(0.0, estimate-lower)], [max(0.0, upper-estimate)]],
                fmt=marker, ms=4.5, color=color, capsize=2.2, lw=1.05, zorder=3)


def save(fig, out, name):
    fig.savefig(out / name, bbox_inches="tight", pad_inches=.08)
    plt.close(fig)


def discovery_figure(source, out):
    states = records(source / "kim_tnk_state_composition.csv")
    annotations = [
        ("T cell CD4", "CD4 T", "#245577"),
        ("T cell CD8", "CD8 T", "#007C75"),
        ("T cell regulatory", "Regulatory T", "#C66E29"),
        ("NK cell", "NK", "#786399"),
    ]
    counts = np.array([[int(row[key]) for key, _, _ in annotations] for row in states])
    totals = counts.sum(axis=1)
    assert counts.shape == (8, 4) and totals.sum() == 17_779

    groups = ["B_plasma", "Endothelial", "Epithelial", "Mast", "Myeloid", "NK", "Stromal"]
    t_groups = [f"T_NK_{i}" for i in range(8)]
    groups += t_groups
    calls = records(source / "t_cell_exploratory_calls.csv")
    ordered_counts = Counter(row["cell_groups"] for row in calls)
    screen = np.ma.masked_array(
        [[ordered_counts[f"{a}|{b}"] for b in groups] for a in groups],
        mask=[[a not in t_groups and b not in t_groups for b in groups] for a in groups],
    )
    assert screen.count() == 176 and screen.sum() == len(calls) == 1_961
    cxcl12 = {r["cell_groups"]: float(r["mean"]) for r in calls if r["interacting_pair"] == "CXCL12_CXCR4"}
    scores = [cxcl12[f"Stromal|{state}"] for state in t_groups]

    fig = plt.figure(figsize=(7.1, 6.0))
    composition = fig.add_axes([.12, .715, .81, .225])
    heatmap = fig.add_axes([.16, .125, .40, .422])
    scale = fig.add_axes([.575, .19, .014, .30])
    expression = fig.add_axes([.757, .175, .22, .33])

    positions = np.arange(8)
    start = np.zeros(8)
    for fraction, (_, label, color) in zip((counts / totals[:, None] * 100).T, annotations):
        composition.barh(positions, fraction, left=start, color=color, height=.72, label=label)
        start += fraction
    for y, total in enumerate(totals):
        composition.text(102, y, f"{total:,}", va="center", fontsize=8)
    composition.text(102, -.8, "Cells", fontsize=8, weight="bold")
    composition.set(ylim=(7.55, -1.1), xlim=(0, 112), xlabel="Atlas annotation within state (%)")
    composition.set_yticks(positions, [row["state"].replace("T_NK_", "T/NK ") for row in states])
    composition.set_xticks(np.arange(0, 101, 20))
    composition.set_title(r"$\bf{a}$  Composition of the eight discovery T/NK states", loc="left", pad=7)
    composition.legend(loc="upper center", bbox_to_anchor=(.47, -.33), ncols=4,
                       frameon=False, fontsize=8, columnspacing=1.4)
    tune(composition)

    colors = plt.colormaps["YlGnBu"].with_extremes(bad="#E7E8EA")
    plotted = heatmap.imshow(screen, cmap=colors, vmin=0, vmax=55, interpolation="none", aspect="auto")
    display = ["B/plasma", "Endothelial", "Epithelial", "Mast", "Myeloid", "NK", "Stromal",
               *[f"T state {i}" for i in positions]]
    heatmap.set_xticks(range(len(groups)), display, rotation=58, ha="right", rotation_mode="anchor", fontsize=7.3)
    heatmap.set_yticks(range(len(groups)), display, fontsize=7.6)
    heatmap.set(xlabel="Partner B cell group", ylabel="Partner A cell group")
    heatmap.set_title(r"$\bf{b}$  Nominal CellPhoneDB interactions", loc="left", pad=8)
    heatmap.tick_params(length=2)
    heatmap.spines[:].set_color("#9AA7AE")
    bar = fig.colorbar(plotted, cax=scale, ticks=[0, 10, 20, 30, 40, 50], label="Interaction entries")
    bar.outline.set_linewidth(.55)
    scale.tick_params(labelsize=7.5, length=2)

    expression.barh(positions, scores, color="#007C75", height=.65, zorder=2)
    for y, score in enumerate(scores):
        expression.text(score+.05, y, f"{score:.2f}", va="center", fontsize=7.5)
    expression.set_yticks(positions, [f"T state {i}" for i in positions], fontsize=7.6)
    expression.set(ylim=(7.55, -.55), xlim=(0, 2.52), xlabel="CellPhoneDB mean")
    expression.set_xticks([0, 1, 2])
    expression.set_title(r"$\bf{c}$  CXCL12–CXCR4 by T-cell state", loc="left", pad=7, fontsize=8.5)
    tune(expression)
    save(fig, out, "discovery_states_communication.pdf")


def donor_figure(folder, out):
    paired = [r for r in records(folder / "paired_cxcl12_app_by_cohort.csv")
              if r["rule"] == "marginal_10" and r["cohort"] in COHORT_NAMES]
    full = records(folder / "candidate_meta_analysis.csv")
    loo = records(folder / "leave_one_cohort_out.csv")
    fig, (left, right) = plt.subplots(1, 2, sharey=True, figsize=(7.1, 4.0),
                                     gridspec_kw={"wspace": .25, "width_ratios": [1.07, 1]})
    position = np.arange(len(paired))[::-1]
    labels = [f"{COHORT_NAMES[r['cohort']]}  (n={r['paired_donors']})" for r in paired]
    left.set_yticks(position, labels)
    for color, marker, offset, endpoint, printed in [
        (CX, "o", .15, "cx", "CXCL12–CXCR4"), (APP, "s", -.15, "app", "APP–CD74")
    ]:
        for y, row in zip(position, paired):
            interval(left, y+offset, int(row[f"{endpoint}_hits"])/int(row["paired_donors"]),
                     float(row[f"{endpoint}_wilson_low"]), float(row[f"{endpoint}_wilson_high"]), color, marker)
        focal, = [r for r in full if r["rule"] == "marginal_10" and r["group_a"] == "Stromal"
                  and r["group_b"] == "T" and r["interacting_pair"].replace("_", "-") == printed.replace("–", "-")]
        omission = {r["omitted_cohort"]: float(r["pooled_recurrence"]) for r in loo
                    if r["rule"] == "marginal_10" and r["candidate_id"] == focal["candidate_id"]
                    and r["omitted_cohort_contributed"].lower() == "true" and r["pooled_recurrence"]}
        right.axvline(float(focal["pooled_recurrence"]), color=color, lw=.85, ls="--", alpha=.66, zorder=1)
        right.scatter([omission[r["cohort"]] for r in paired], position+offset,
                      color=color, marker=marker, s=22, label=printed, zorder=3)
    left.set(xlim=(0, 1.045), xlabel="Matched-donor co-detection", title="a  Each external cohort")
    right.set(xlim=(.65, 1.025), xlabel="Estimated recurrence", title="b  Cohort omitted")
    right.tick_params(axis="y", labelleft=False)
    right.legend(loc="lower left", bbox_to_anchor=(0, -.32), ncols=1, frameon=False)
    for ax in (left, right):
        tune(ax)
        ax.set_ylim(-.55, len(paired)-.42)
    save(fig, out, "donor_recurrence.pdf")


def section_map(ax, path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        cells = list(csv.DictReader(handle))
    section, = {row["section"] for row in cells}
    coordinates = np.array([[float(row["x_um"]), float(row["y_um"])] for row in cells])
    coordinates -= coordinates.min(axis=0)
    compartments = np.array([row["compartment"] for row in cells])
    t_cells = np.array([row["is_t_cell"] == "1" for row in cells])
    for group, color in [("Boundary and stroma", "#B2BFC7"), ("Tumor interior", "#D99989")]:
        xy = coordinates[compartments == group]
        ax.scatter(*xy.T, s=.28, c=color, linewidths=0, rasterized=True, label=group)
    ax.scatter(*coordinates[t_cells].T, s=.42, c=CX, linewidths=0, rasterized=True, label="T cells")
    xmax, ymax = coordinates.max(axis=0)
    ax.set(xlim=(-.02*xmax, 1.02*xmax), ylim=(1.12*ymax, -.015*ymax))
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.add_artist(AnchoredSizeBar(ax.transData, 1000, "1 mm", "lower right",
                                 pad=.26, sep=2, color=DARK, frameon=False, size_vertical=21))
    ax.text(.015, .025, section.replace("_", " "), transform=ax.transAxes,
            ha="left", va="bottom", fontsize=7.7, color=DARK)
    legend = [
        Line2D([], [], marker="o", linestyle="", markersize=5, color=color, label=label)
        for color, label in [("#D99989", "Tumor interior"), ("#B2BFC7", "Boundary/stroma"), (CX, "T cells")]
    ]
    ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(.5, -.005), ncols=3,
              fontsize=7.5, frameon=False, columnspacing=.74, handletextpad=.25)


def draw_compartment_fractions(ax, rows):
    patients = sorted({r["donor"] for r in rows}, key=lambda name: int(name.strip("Lung")))
    fractions = {(r["donor"], r["compartment"]): 100*float(r["mean_section_t_fraction"]) for r in rows}
    for patient, color, marker in zip(patients, [CX, APP, "#4E7964", "#7D5D97"], ["o", "s", "^", "D"]):
        points = [fractions[patient, compartment] for compartment in ("Tumor interior", "Boundary and stroma")]
        ax.plot([0, 1], points, c=color, marker=marker, ms=4.5, lw=1.15, label=patient, zorder=3)
    ax.set(xlim=(-.17, 1.20), ylim=(0, 14.8), ylabel="T cells (% of annotated cells)")
    ax.set_xticks([0, 1], ["Tumor interior", "Boundary/stroma"], fontsize=8.5)
    ax.set_yticks([0, 5, 10, 15])
    ax.legend(frameon=False, loc="upper left", fontsize=7.5, handlelength=1.4)
    ax.grid(axis="y", color="#E0E5E8", lw=.6)
    ax.spines[["right", "top"]].set_visible(False)


def draw_clinical_forest(individual_ax, joint_ax, clinical):
    individual = [r for r in clinical if r["model"] == "composition_adjusted"]
    joint = [r for r in clinical if r["model"] == "joint_contrast"]
    endpoints = list(dict.fromkeys(
        (r["cohort"], r["endpoint"], r["effect_type"], r["n"]) for r in individual
    ))
    score_styles = [("CXCL12-CXCR4", CX, "o", .15), ("APP-CD74", APP, "s", -.15)]

    for index, (cohort, endpoint, effect_type, count) in enumerate(endpoints):
        y = len(endpoints) - 1 - index
        for name, color, marker, offset in score_styles:
            row, = [r for r in individual
                    if (r["cohort"], r["endpoint"], r["pair"]) == (cohort, endpoint, name)]
            interval(individual_ax, y + offset, float(row["effect"]), float(row["ci_low"]),
                     float(row["ci_high"]), color, marker)
        row, = [r for r in joint if (r["cohort"], r["endpoint"], r["effect_type"], r["n"])
                == (cohort, endpoint, effect_type, count)]
        interval(joint_ax, y, float(row["effect"]), float(row["ci_low"]),
                 float(row["ci_high"]), DARK, "D")
        joint_ax.text(1.15, y, f"{float(row['q_value_joint_family']):.3f}",
                      transform=joint_ax.get_yaxis_transform(), ha="center", va="center",
                      color=DARK, fontsize=7.7, clip_on=False)

    terms = {"objective_response": "Response", "os": "OS", "pfs": "PFS"}
    cohorts = {"GSE161537": "NIVOBIO", "SU2C_MARK": "SU2C-MARK"}
    individual_ax.set_yticks(np.arange(len(endpoints))[::-1],
        [f"{cohorts[c]} {terms[e]} ({effect}, n={count})" for c, e, effect, count in endpoints],
        fontsize=7.8)
    for axis in (individual_ax, joint_ax):
        axis.set_xscale("log")
        axis.set_ylim(-.48, len(endpoints)-.45)
        axis.axvline(1, c=GRAY, lw=.85, ls="--")
        axis.tick_params(axis="x", labelsize=7.7)
        axis.minorticks_off()
        tune(axis)

    individual_ax.set(xlim=(.15, 12), xlabel="OR or HR (95% CI)")
    individual_ax.set_xticks([.2, .5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"])
    individual_ax.set_title("Individual estimates", loc="left", y=1.17, fontsize=8.6)
    individual_ax.plot([], [], "o", color=CX, label="CXCL12–CXCR4")
    individual_ax.plot([], [], "s", color=APP, label="APP–CD74")
    individual_ax.legend(loc="lower left", bbox_to_anchor=(-.01, 1.0), ncols=2, frameon=False,
                         fontsize=7.2, handletextpad=.29, columnspacing=.73, borderaxespad=0)

    joint_ax.set(xlim=(.02, 6), xlabel="Ratio of ORs or HRs (95% CI)", yticks=[])
    joint_ax.set_xticks([.02, .1, .5, 1, 5], ["0.02", "0.1", "0.5", "1", "5"])
    joint_ax.set_title("Joint contrast", loc="left", y=1.17, fontsize=8.6)
    joint_ax.text(.0, 1.035, "CXCL12–CXCR4 / APP–CD74", transform=joint_ax.transAxes,
                  fontsize=7.1, va="bottom", color=DARK)
    joint_ax.text(1.15, 1.035, r"$q$", transform=joint_ax.transAxes, ha="center",
                  va="bottom", fontsize=8.1, color=DARK)


def proximity_data(source, endpoint="proximity"):
    """Select one 35-µm, one-transcript CXCL12–CXCR4 endpoint."""
    spatial = source / "spatial_proximity"
    donors = [r for r in records(spatial / "donor_effects.csv")
              if r["endpoint"] == endpoint and r["route"] == "CXCL12-CXCR4"
              and r["radius_um"] == "35" and r["min_transcripts"] == "1"]
    donors.sort(key=lambda r: (r["platform"], r["study"], r["donor"]))
    total, = [r for r in records(spatial / "combined_estimates.csv")
              if r["endpoint"] == endpoint and r["route"] == "CXCL12-CXCR4"
              and r["scope"] == "All patients" and r["radius_um"] == "35"
              and r["min_transcripts"] == "1"]
    assert len(donors) == int(total["donors"])
    return donors, total


def draw_proximity(ax, donors, total):
    """Draw the donor effects and donor-equal interval used in Figure 4a."""
    positions = np.arange(len(donors), 0, -1)
    for platform, color, marker in [("CosMx", CX, "o"), ("Xenium", APP, "s")]:
        rows = [(y, r) for y, r in zip(positions, donors) if r["platform"] == platform]
        ax.scatter([float(r["effect_pp"]) for _, r in rows], [y for y, _ in rows],
                   color=color, marker=marker, s=23, zorder=3, label=platform)
    estimate, lower, upper = map(
        float, (total["mean_pp"], total["ci95_low_pp"], total["ci95_high_pp"])
    )
    interval(ax, 0, estimate, lower, upper, DARK, "D")
    labels = [f"{r['donor']} · {r['study']} · {r['platform']}" for r in donors]
    ax.set_yticks([*positions, 0], [*labels, "Donor-equal mean (95% CI)"], fontsize=7.25)
    ax.set(xlim=(-2, 3), ylim=(-.65, len(donors)+.55),
           xlabel="Observed minus expected under local receptor-label null (percentage points)")
    ax.set_xticks([-2, -1, 0, 1, 2, 3])
    ax.axvline(0, c=GRAY, lw=.85, ls="--")
    ax.axhline(.55, c="#C9D0D5", lw=.65)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.005), ncols=2, frameon=False,
              fontsize=7.4, handletextpad=.35, columnspacing=.85, borderaxespad=0)
    tune(ax)


def spatial_clinical_figure(source, out):
    donors, total = proximity_data(source)
    fig = plt.figure(figsize=(7.1, 5.8))
    proximity = fig.add_axes([.29, .535, .67, .39])
    draw_proximity(proximity, donors, total)
    fig.text(.005, .975, r"$\bf{a}$  CXCL12–CXCR4 proximity across spatial donors",
             weight="bold", color=DARK)
    clinical = fig.add_axes([.30, .105, .32, .255])
    joint = fig.add_axes([.66, .105, .265, .255])
    draw_clinical_forest(clinical, joint, records(source / "clinical" / "effects.csv"))
    fig.text(.005, .45, r"$\bf{b}$  Clinical outcome associations", weight="bold", color=DARK)
    fig.savefig(out / "spatial_clinical.pdf", bbox_inches="tight", pad_inches=.08, dpi=325)
    plt.close(fig)


def cosmx_compartment_figure(source, out):
    """Render the earlier CosMx map and compartment fractions as Figure S6."""
    spatial = source / "spatial_compartments"
    fig = plt.figure(figsize=(7.1, 3.0))
    tissue = fig.add_axes([.015, .22, .45, .63])
    section_map(tissue, spatial / "cosmx_section_map.csv.gz")
    fig.text(.005, .955, r"$\bf{a}$  T-cell locations in a LUAD section", weight="bold", color=DARK)
    fractions = fig.add_axes([.605, .22, .36, .64])
    draw_compartment_fractions(fractions, records(spatial / "donor_compartment_t_fraction.csv"))
    fig.text(.555, .955, r"$\bf{b}$  Paired compartment fractions", weight="bold", color=DARK)
    fig.savefig(out / "cosmx_compartment_supplement.pdf", bbox_inches="tight", pad_inches=.08, dpi=325)
    plt.close(fig)


def spatial_supplement_figure(source, out):
    """Render the two descriptive spatial endpoints shown in Figure S5."""
    proximity, proximity_total = proximity_data(source)
    joint, joint_total = proximity_data(source, "near_ligand_far_malignant")
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 6.8), gridspec_kw={"width_ratios": [1.22, .9]})
    for ax, donors, total, title in [
        (axes[0], proximity, proximity_total, r"$\bf{a}$  Fibroblast-to-T-cell proximity"),
        (axes[1], joint, joint_total, r"$\bf{b}$  Joint proximity and tumor distance"),
    ]:
        draw_proximity(ax, donors, total)
        ax.set_title(title, loc="left", pad=20, fontsize=11)
    axes[0].text(0, 1.015, "CXCR4+ T cell within 35 µm of a CXCL12+ fibroblast",
                 transform=axes[0].transAxes, fontsize=8.6, color=DARK, va="bottom")
    axes[1].text(0, 1.015, "Same T cell near a CXCL12+ fibroblast and >35 µm from malignant cells",
                 transform=axes[1].transAxes, fontsize=8.6, color=DARK, va="bottom")
    fig.suptitle("Spatial CXCL12–CXCR4 localization in lung adenocarcinoma",
                 x=.055, y=.98, ha="left", fontsize=14, fontweight="bold")
    fig.text(.055, .925, "35 µm radius · one-transcript cutoff · donor-level effects · donor-equal summaries",
             ha="left", fontsize=9.2, color=DARK)
    fig.subplots_adjust(left=.22, right=.985, top=.86, bottom=.13, wspace=.37)
    fig.savefig(out / "figure_supp_spatial_cxcl12_cxcr4.pdf",
                bbox_inches="tight", pad_inches=.08, dpi=325)
    plt.close(fig)


def docking_figure(base, out, legacy, assets):
    sb = records(legacy / "primary_pose_metrics.csv")
    sb_points = [(float(r["3TZM top"]), float(r["3TZM closest (rank)"].split()[0])) for r in sb]
    by_protocol = [("TGFBR1 / SB-431542\n3TZM", sb_points)]
    for label, file, variant in [
        ("CXCR4 / mavorixafor\n8ZPM", "mavorixafor_8zpm/run_metrics.csv", None),
        ("CXCR4 / plerixafor\n8ZPN, flexible rings", "plerixafor_8zpn_flexible/run_metrics.csv", "linker_N_plus4"),
        ("CXCR4 / plerixafor\n8ZPN, rigid-ring ensemble", "plerixafor_8zpn_rigid_ensemble/seed_metrics.csv", None),
        ("CXCR4 / plerixafor\n8U4P, flexible rings", "plerixafor_8u4p/run_metrics.csv", None),
    ]:
        rows = [r for r in records(base / file) if variant is None or r["variant"] == variant]
        if "top_in_same_run_rmsd_A" in rows[0]:
            pairs = [(float(r["top_in_same_run_rmsd_A"]), float(r["closest_rmsd_A"])) for r in rows]
        else:
            pairs = [(float(r["top_rmsd_A"]), float(r["best_sampled_rmsd_A"])) for r in rows]
        by_protocol.append((label, pairs))
    fig = plt.figure(figsize=(7.1, 5.65))
    ax = fig.add_axes([.255, .561, .72, .344])
    draw_docking_comparison(ax, by_protocol)
    mavorixafor, = [r for r in records(base / "mavorixafor_8zpm/run_metrics.csv")
                    if r["seed"] == "29"]
    ensemble = records(base / "plerixafor_8zpn_rigid_ensemble/selected_pose_metrics.csv")
    plerixafor, = [r for r in ensemble if r["selection"] == "closest_returned"]
    panels = [
        (.03, r"$\bf{b}$  Mavorixafor (8ZPM)", "fig5b_mavorixafor_pocket.png",
         mavorixafor["best_sampled_mode"], float(mavorixafor["best_sampled_rmsd_A"])),
        (.525, r"$\bf{c}$  Plerixafor (8ZPN)", "fig5c_plerixafor_pocket.png",
         plerixafor["mode"], float(plerixafor["fixed_frame_rmsd_A"])),
    ]
    for left, title, filename, rank, rmsd in panels:
        pocket = fig.add_axes([left, .105, .445, .33])
        pocket.imshow(plt.imread(assets / filename), interpolation="none")
        pocket.set_axis_off()
        fig.text(left, .449, title, color=DARK, fontsize=9, weight="bold")
        fig.text(left+.2225, .076, f"Rank {rank}, {rmsd:.2f} Å RMSD", ha="center", fontsize=8)
    fig.legend([Line2D([], [], color="#A3ADB8", lw=1.4), Line2D([], [], color="#175C96", lw=1.4)],
               ["Experimental pose", "Closest returned pose"], loc="lower center",
               bbox_to_anchor=(.5, .015), ncols=2, frameon=False, fontsize=8)
    save(fig, out, "docking_combined.pdf")


def draw_docking_comparison(ax, by_protocol):
    for row, (name, pairs) in enumerate(by_protocol[::-1]):
        offsets = np.linspace(-.22, .22, len(pairs))
        for dy, (top, close) in zip(offsets, pairs):
            ax.plot([close, top], [row+dy, row+dy], c="#A9BBC6", lw=.55)
            ax.scatter(top, row+dy, color=APP, marker="s", s=28, zorder=3)
            ax.scatter(close, row+dy, facecolor="white", edgecolor=CX, marker="o", s=28, zorder=4)
    ax.set_yticks(range(len(by_protocol)), [a[0] for a in by_protocol[::-1]])
    ax.set(xlim=(0, 10), ylim=(-.50, len(by_protocol)-.5), xlabel="RMSD to experimental pose (Å)")
    ax.scatter([], [], marker="s", color=APP, label="Top-ranked")
    ax.scatter([], [], marker="o", facecolor="white", edgecolor=CX, label="Closest returned")
    ax.set_title(r"$\bf{a}$  Pose rank and recovery", loc="left", pad=7)
    ax.legend(loc="lower right", bbox_to_anchor=(1.015, 1.01), frameon=False, ncols=2, fontsize=8)
    tune(ax)


def ligand_coordinates(path):
    """Read the atom order and bond list from the deposited or returned V2000 SDF."""
    lines = path.read_text(encoding="utf-8").splitlines()
    atom_count, bond_count = int(lines[3][:3]), int(lines[3][3:6])
    atoms = lines[4:4 + atom_count]
    xyz = np.array([[float(line[i:i + 10]) for i in (0, 10, 20)] for line in atoms])
    bonds = np.array([(int(line[:3])-1, int(line[3:6])-1)
                      for line in lines[4+atom_count:4+atom_count+bond_count]])
    nitrogens = [i for i, line in enumerate(atoms) if line[31:34].strip() == "N"]
    return xyz, bonds, nitrogens


def plerixafor_overlay(folder, out, assets):
    reference = ligand_coordinates(assets / "experimental_8zpn_plerixafor.sdf")
    cases = records(folder / "selected_pose_metrics.csv")
    origin = reference[0].mean(axis=0)
    _, _, axes = np.linalg.svd(reference[0] - origin)
    plane = axes[:2].T

    def project(data):
        return (data[0] - origin) @ plane

    drawn = []
    for pose, key, color in [
        ("top_ranked_in_closest_run", "a  Top-ranked pose", APP),
        ("closest_returned", "b  Closest returned pose", CX),
    ]:
        row, = [r for r in cases if r["selection"] == pose]
        drawn.append((key, color, row, ligand_coordinates(folder / f"{pose}.sdf")))
    extents = np.concatenate([project(reference), *(project(item[3]) for item in drawn)])
    lower, upper = extents.min(axis=0) - 1.5, extents.max(axis=0) + 1.5
    fig, panels = plt.subplots(1, 2, figsize=(7.05, 3.1), gridspec_kw={"wspace": .15})
    for ax, (title, color, row, predicted) in zip(panels, drawn):
        for data, stroke, opacity in [(reference, "#788695", .65), (predicted, color, .95)]:
            xy = project(data)
            ax.add_collection(LineCollection(xy[data[1]], colors=[stroke], linewidths=1.7, alpha=opacity,
                                             capstyle="round", joinstyle="round", zorder=2))
            ax.scatter(*xy[data[2]].T, color=stroke, edgecolor="white", linewidth=.4,
                       s=18, alpha=opacity, zorder=3)
        ax.set(xlim=(lower[0], upper[0]), ylim=(lower[1], upper[1]), aspect="equal",
               xticks=[], yticks=[])
        ax.set_title(title, fontsize=9, loc="left", pad=7)
        ax.text(.01, -.08, f"Rank {row['mode']}   |   {float(row['fixed_frame_rmsd_A']):.2f} Å RMSD",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.2)
        ax.set_facecolor("#F4F6F8")
        ax.spines[:].set_visible(False)
    fig.suptitle("Plerixafor redocking in CXCR4 (8ZPN)", x=.125, ha="left", fontsize=10, fontweight="bold")
    fig.legend([Line2D([0], [0], color="#788695", lw=1.8)], ["Experimental pose (8ZPN)"],
               loc="lower center", frameon=False, fontsize=8)
    fig.subplots_adjust(top=.82, bottom=.22)
    save(fig, out, "plerixafor_8zpn_rigid_overlay.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-data", type=Path, default=HERE.parent / "source_data")
    parser.add_argument("--assets", type=Path, default=HERE / "assets")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    opts = parser.parse_args()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titleweight": "bold", "pdf.fonttype": 42,
                         "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK})
    source = opts.source_data
    out = opts.output
    out.mkdir(parents=True, exist_ok=True)
    discovery_figure(source / "cell_states", out)
    donor_figure(source / "donor_scoring", out)
    spatial_clinical_figure(source, out)
    spatial_supplement_figure(source, out)
    cosmx_compartment_figure(source, out)
    docking_figure(source / "docking", out, source / "cell_states", opts.assets)
    plerixafor_overlay(source / "docking/plerixafor_8zpn_rigid_ensemble", out, opts.assets)


if __name__ == "__main__":
    main()
