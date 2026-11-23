"""
Author: Alexander Rahman
Purpose: Aggregate study-paired integration effects and donor-level recurrence across the ten cohorts.
Inputs: Stage 44 cohort manifests and metrics, stage 45 donor, cohort and marker summaries, and the prespecified study list.
Outputs: Combined validation tables, summary JSON and a study-level PDF under results/validation/luad_multicohort_v1.
"""

import argparse
import importlib

import numpy as np
import pandas as pd
from scipy.stats import binomtest

pipeline = importlib.import_module("44_luad_multicohort_benchmark")
recurrence = importlib.import_module("45_luad_microenvironment_recurrence")
base = pipeline.base
METRICS = ("annotation_asw", "annotation_ari", "donor_ilisi")


def study_effects(comparison, exclude_kim=False):
    """Treat each cohort as one paired comparison when summarizing changes in embedding metrics."""
    result = {}
    chosen = comparison[comparison.role.ne("discovery_anchor")] if exclude_kim else comparison
    for metric in METRICS:
        delta = chosen[f"{metric}_delta"].to_numpy()
        if not len(delta):
            continue
        positive, negative = int((delta > 0).sum()), int((delta < 0).sum())
        result[metric] = {
            "median_delta": float(np.median(delta)),
            "min_delta": float(delta.min()),
            "max_delta": float(delta.max()),
            "positive_studies": positive,
            "negative_studies": negative,
            "tied_studies": int((delta == 0).sum()),
            "two_sided_exact_sign_p": float(binomtest(positive, positive + negative).pvalue)
            if positive + negative
            else 1.0,
        }
    return result


def plot(comparison, broad, destination):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    height = max(3.1, 0.42 * len(comparison) + 1.4)
    fig, axes = plt.subplots(
        1,
        5,
        figsize=(12.6, height),
        sharey=True,
        gridspec_kw={"width_ratios": [1, 1, 1, 0.83, 0.83]},
    )
    display = [
        {"Histologic_LUAD_CXG": "Lee", "Guo_GSE117570": "Song"}.get(name, name.split("_", 1)[0])
        for name in comparison.cohort
    ]
    for ax, key, label in zip(axes, METRICS, ("Silhouette", "Leiden ARI", "Donor iLISI")):
        delta = comparison[f"{key}_delta"]
        ax.axvline(0, color="#5e6976", lw=0.7)
        ax.barh(
            range(len(delta)), delta, height=0.56, color=np.where(delta >= 0, "#087b78", "#b7473c")
        )
        ax.set_title(label, loc="left", fontsize=10, pad=9)
        ax.set_xlabel("GenoRefine - Scanorama", fontsize=8)
    for ax, (edge, title) in zip(
        axes[3:], (("CXCL12_CXCR4", "CXCL12-CXCR4"), ("TGFB1_TGFBR1_TGFBR2", "TGFB1-TGFBR1/2"))
    ):
        ax.set_xlim(0, 1.14)
        ax.axvline(2 / 3, color="#5e6976", lw=0.7, linestyle="--")
        values = broad[broad.edge.eq(edge)].set_index("cohort").reindex(comparison.cohort)
        for row, entry in enumerate(values.itertuples()):
            if entry.evaluable_donors >= 3:
                ax.scatter(entry.support_fraction, row, color="#3e607c", s=22)
                ax.annotate(
                    f"{int(entry.supporting_donors)}/{int(entry.evaluable_donors)}",
                    (entry.support_fraction, row),
                    xytext=(4, 0),
                    textcoords="offset points",
                    va="center",
                    fontsize=7.3,
                )
            else:
                ax.text(0.05, row, "Limited coverage", va="center", fontsize=7, color="#606c79")
        ax.set_title(title, loc="left", fontsize=10, pad=9)
        ax.set_xlabel("Fraction of evaluable donors", fontsize=8)
        ax.set_xticks([0, 0.5, 1])
    axes[0].set_yticks(range(len(display)), labels=display)
    axes[0].invert_yaxis()
    for ax in axes:
        ax.tick_params(axis="both", labelsize=8, length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", ls=":", color="#d3dae0", lw=0.7, zorder=-10)
    fig.tight_layout()
    fig.savefig(destination, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--available-only", action="store_true")
    args = parser.parse_args()
    specs = base.read_json(pipeline.SOURCES)
    cfg = base.read_json(pipeline.PROTOCOL)
    comparison, all_edges, marker_summaries, donor_rows = [], [], [], []
    pending = []
    for cohort, spec in specs.items():
        folder = pipeline.OUT / cohort
        comm = recurrence.OUT / cohort
        metrics = folder / "metrics.csv"
        edges = comm / "cohort_edge_detection.csv"
        if not metrics.exists() or not edges.exists():
            pending.append(cohort)
            continue
        record = base.read_json(folder / "cohort.json")
        fits = pd.read_csv(metrics).set_index("method")
        if (
            len(fits) != 2
            or fits.seed.nunique() != 1
            or fits.cells.nunique() != 1
            or fits.donors.nunique() != 1
        ):
            raise ValueError(f"Unmatched method scores for {cohort}.")
        row = {
            "cohort": cohort,
            "role": record["role"],
            "seed": int(fits.seed.iloc[0]),
            "fit_cells": int(fits.cells.iloc[0]),
            "eligible_cells": record["eligible_cells"],
            "donors": record["donors"],
            "source_url": spec["source_url"],
            "source_counts": record["count_provenance"],
            "inferred_cell_labels": spec.get("annotation_inferred", False),
            "treatment": record["treatment"],
        }
        for metric in METRICS:
            left = float(fits.loc["Scanorama", metric])
            right = float(fits.loc["Scanorama + GenoRefine", metric])
            row.update(
                {
                    f"{metric}_scanorama": left,
                    f"{metric}_genorefine": right,
                    f"{metric}_delta": right - left,
                }
            )
        comparison.append(row)
        all_edges.append(pd.read_csv(edges).assign(cohort=cohort, role=row["role"]))
        donor_rows.append(
            pd.read_csv(comm / "donor_edge_detection.csv").assign(cohort=cohort, role=row["role"])
        )
        if (comm / "frozen_marker_summary.csv").exists():
            freeze = base.read_json(comm / "frozen_transfer.json")
            marker_summaries.append(
                pd.read_csv(comm / "frozen_marker_summary.csv").assign(
                    cohort=cohort,
                    shared_gene_coverage=freeze["shared_gene_coverage"],
                    normalization=freeze["normalization"],
                )
            )
    if not comparison:
        raise RuntimeError("There are no matched study benchmarks and recurrence results.")
    study = pd.DataFrame(comparison)
    total = len(study)
    if total < cfg["planned_studies"] and not args.available_only:
        raise RuntimeError(f"Ten complete studies are required. Pending: {pending}")
    dest = recurrence.OUT
    study.to_csv(dest / "study_paired_metrics.csv", index=False)
    edges = pd.concat(all_edges, ignore_index=True)
    edges.to_csv(dest / "study_edge_recurrence.csv", index=False)
    pd.concat(donor_rows, ignore_index=True).to_csv(
        dest / "all_donor_edge_detection.csv", index=False
    )
    broad = edges[edges.scope.eq("broad")]
    # Report discovery separately when aggregating recurrence across independent cohorts.
    external = broad[broad.role.eq("external")]
    if marker_summaries:
        pd.concat(marker_summaries, ignore_index=True).to_csv(
            dest / "all_frozen_marker_results.csv", index=False
        )
    exact = edges[edges.scope.ne("broad") & edges.role.eq("external")]
    t_state = (
        exact.groupby(["edge", "scope"])
        .agg(
            evaluable_studies=("evaluable_donors", lambda s: (s >= 3).sum()),
            supporting_studies=("cohort_support", "sum"),
        )
        .reset_index()
    )
    t_state.to_csv(dest / "state_edge_recurrence_summary.csv", index=False)
    panel = {
        "complete": total >= cfg["planned_studies"],
        "cohorts": total,
        "external_cohorts": int(study.role.eq("external").sum()),
        "donors": int(study.donors.sum()),
        "fit_cells": int(study.fit_cells.sum()),
        "eligible_cells": int(study.eligible_cells.sum()),
        "cohorts_pending": pending,
        "seed": cfg["seed"],
        "embedding_effects": study_effects(study),
        "external_embedding_effects": study_effects(study, exclude_kim=True),
        "external_annotated_embedding_effects": study_effects(
            study.loc[~study.inferred_cell_labels], exclude_kim=True
        ),
        "external_broad_edge_recurrence": {},
    }
    for edge, rows in external.groupby("edge"):
        enough = rows.evaluable_donors.ge(cfg["minimum_donors"])
        panel["external_broad_edge_recurrence"][edge] = {
            "evaluable_studies": int(enough.sum()),
            "supporting_studies": int(rows.cohort_support.sum()),
            "all_paired_donors": int(rows.evaluable_donors.sum()),
            "all_supporting_donors": int(rows.supporting_donors.sum()),
        }
    base.write_json(dest / "panel_summary.json", panel)
    print(
        pd.DataFrame(comparison)[
            ["cohort", "donors", "fit_cells", *[f"{x}_delta" for x in METRICS]]
        ].to_string(index=False)
    )
    print(panel["external_broad_edge_recurrence"])
    if panel["complete"]:
        plot(study, broad, dest / "study_contrasts_and_edges.pdf")


if __name__ == "__main__":
    main()
