"""
Author: Alexander Rahman
Purpose: Summarize baseline redocking results and fingerprint the structural artifacts.
Inputs: Completed input audit, evaluation and per-seed metrics in redocking_v1.
Outputs: Redocking summary, accuracy plot and artifact_manifest.csv.
"""

from pathlib import Path
import json
from docking_tools import summarize, read_rows

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/redocking_v1"


def accuracy_plot(evaluation, run_metrics):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
    for index, pair in enumerate(evaluation["pairs"]):
        primary = [r for r in run_metrics if r["pair"] == pair["pair"] and r["variant"] == "pH7p4"]
        for row in primary:
            shift = {11: -0.12, 29: 0, 47: 0.12}[int(row["seed"])]
            ax.scatter(
                float(row["top_pose_rmsd_A"]), index + shift, s=65, color="#176d9b", zorder=3
            )
        sensitivity = [
            r for r in run_metrics if r["pair"] == pair["pair"] and r["variant"] != "pH7p4"
        ]
        for row in sensitivity:
            ax.scatter(
                float(row["top_pose_rmsd_A"]),
                index + 0.25,
                s=65,
                color="#d77a27",
                marker="^",
                zorder=3,
            )
    ax.axvline(2, color="#b23b32", linestyle="--", linewidth=1.4, label="2 Å recovery threshold")
    ax.scatter([], [], s=65, color="#176d9b", label="Primary top-scoring pose (3 seeds)")
    ax.scatter([], [], s=65, color="#d77a27", marker="^", label="Charge-state sensitivity (1 seed)")
    ax.set_yticks(
        range(len(evaluation["pairs"])),
        [p["target"] + " / " + p["drug"] for p in evaluation["pairs"]],
    )
    ax.invert_yaxis()
    ax.set_xlabel("Heavy-atom RMSD to experimental pose (Å); no alignment")
    ax.set_xlim(left=0)
    ax.grid(axis="x", alpha=0.18)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1, frameon=False, fontsize=9)
    path = OUT / "redocking_accuracy.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return path


def main():
    audit = json.loads((OUT / "input_validation.json").read_text())
    if not audit["all_passed"]:
        raise ValueError("Review input validation before summarizing redocking.")
    evaluation = json.loads((OUT / "evaluation.json").read_text())
    accuracy_plot(evaluation, read_rows(OUT / "run_metrics.csv"))
    # Preserve the exact scientific outputs consumed by the subsequent revision.
    summarize(
        OUT,
        "Baseline cognate redocking",
        evaluation["pairs"],
        (
            "pair",
            "primary_runs",
            "top_pose_passes_2A",
            "top_pose_rmsd_min_A",
            "top_pose_rmsd_max_A",
        ),
    )


if __name__ == "__main__":
    main()
