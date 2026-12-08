"""Plot selected plerixafor poses in one orthographic receptor projection.

Author: Alexander Rahman
"""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


def read_sdf(path):
    lines = path.read_text().splitlines()
    atom_count, bond_count = int(lines[3][:3]), int(lines[3][3:6])
    points = np.array([[float(line[i:i + 10]) for i in (0, 10, 20)] for line in lines[4:4 + atom_count]])
    nitrogens = [i for i, line in enumerate(lines[4:4 + atom_count]) if line[31:34].strip() == "N"]
    bonds = np.array([[int(line[:3]) - 1, int(line[3:6]) - 1]
                      for line in lines[4 + atom_count:4 + atom_count + bond_count]])
    return points, bonds, nitrogens


def draw(ax, points, bonds, nitrogens, color, width, opacity):
    ax.add_collection(LineCollection(points[bonds], colors=[color], linewidths=width, alpha=opacity,
                                     capstyle="round", joinstyle="round"))
    ax.scatter(*points[nitrogens].T, color=color, edgecolors="white", linewidths=0.45, s=16, alpha=opacity, zorder=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=Path(__file__).resolve().parents[1] / "results/91_plerixafor", type=Path)
    parser.add_argument("--inputs", type=Path, help="Directory containing the experimental reference SDF")
    options = parser.parse_args()
    out = options.output
    reference = json.loads((out / "evaluation.json").read_text(encoding="utf-8"))["reference"]
    native, bonds, nitrogens = read_sdf((options.inputs or out) / "experimental_ligand.sdf")
    origin = native.mean(axis=0)
    _, _, axes = np.linalg.svd(native - origin)
    projection = axes[:2].T
    native = (native - origin) @ projection
    with (out / "selected_pose_metrics.csv").open(newline="", encoding="utf-8") as stream:
        rows = {(row["variant"], row["selection"]): row for row in csv.DictReader(stream)}
    captions = {"secondary_N_plus4": "Secondary-N +4", "linker_N_plus4": "Linker-N +4"}
    variants = [row_id for row_id in captions if (row_id, "top_ranked") in rows]
    views = []
    for row_id in variants:
        for selection, label in (("top_ranked", "Top-ranked pose"), ("best_sampled", "Closest sampled pose")):
            row = rows[(row_id, selection)]
            points, pose_bonds, pose_nitrogens = read_sdf(out / row["sdf"])
            views.append((captions[row_id], label, row, (points - origin) @ projection, pose_bonds, pose_nitrogens))
    extents = np.concatenate([native, *(view[3] for view in views)])
    x_min, y_min = extents.min(axis=0) - 1
    x_max, y_max = extents.max(axis=0) + 1
    colors = {"Top-ranked pose": "#c56a13", "Closest sampled pose": "#007a84"}
    fig, panels = plt.subplots(len(variants), 2, figsize=(9.4, 4.7 if len(variants) == 1 else 7.4))
    for ax, (caption, label, row, points, pose_bonds, pose_nitrogens) in zip(panels.flat, views):
        draw(ax, native, bonds, nitrogens, "#738090", 1.4, 0.57)
        draw(ax, points, pose_bonds, pose_nitrogens, colors[label], 1.65, 0.92)
        ax.set_title(f"{caption} · {label}", fontsize=11, loc="left", color="#192632", pad=9)
        status = "Closure passed" if row["passes_closure"] == "True" else "Closure outside tolerance"
        ax.text(0.01, 0.02,
                f"{float(row['fixed_frame_rmsd_A']):.2f} Å RMSD · seed {row['seed']} · mode {row['mode']} · {status}",
                transform=ax.transAxes, fontsize=8, color="#33465a")
        ax.set(xlim=(x_min, x_max), ylim=(y_min, y_max), aspect="equal", xticks=[], yticks=[])
        ax.set_facecolor("#f5f7fa")
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.suptitle(f"Plerixafor pose recovery in experimental {reference}", x=0.07, ha="left", fontsize=17, weight="bold")
    fig.legend([Line2D([0], [0], c="#738090", lw=2)], ["Experimental VH6 pose"],
               loc="upper right", bbox_to_anchor=(0.965, 0.95), frameon=False, fontsize=9)
    fig.text(0.07, 0.028, "Shared projection in the receptor frame. RMSD is measured in 3D.", fontsize=9, color="#33465a")
    fig.subplots_adjust(left=0.07, right=0.96, top=0.87, bottom=0.075, wspace=0.08, hspace=0.25)
    fig.savefig(out / "plerixafor_pose_comparison.png", dpi=230, facecolor="white")


if __name__ == "__main__":
    main()
