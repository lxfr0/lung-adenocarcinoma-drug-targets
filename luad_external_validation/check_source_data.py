"""Summarize the paper's key source-data values without installing analysis packages.

Author: Alexander Rahman
Inputs: The small CSV exports in luad_external_validation/source_data.
Outputs: A printed summary ordered by the four Figure 1 stages.
"""

from collections import defaultdict
import csv
from pathlib import Path
from statistics import mean


SOURCE = Path(__file__).resolve().parent / "source_data"


def read_rows(relative_path):
    """Read a released CSV without changing its values."""
    with (SOURCE / relative_path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def show_state_benchmarks():
    cohorts = [row for row in read_rows("cell_states/cohort_inventory.csv") if row["Study"] != "Total"]
    print("1. Cell-state mapping and benchmarking")
    print(f"  {len(cohorts)} cohorts, {sum(int(row['Donors']) for row in cohorts)} donors")
    by_method = defaultdict(list)
    for row in read_rows("benchmarks/kim_embedding_seed_metrics.csv"):
        by_method[row["method"]].append(row)
    for method, rows in by_method.items():
        ari = mean(float(row["annotation_ari"]) for row in rows)
        silhouette = mean(float(row["annotation_asw"]) for row in rows)
        ilisi = mean(float(row["donor_ilisi"]) for row in rows)
        print(f"  {method} (n={len(rows)}): ARI {ari:.3f}, silhouette {silhouette:.3f}, iLISI {ilisi:.3f}")


def show_communication():
    calls = read_rows("cell_states/t_cell_exploratory_calls.csv")
    primary, = [row for row in read_rows("donor_scoring/paired_cxcl12_app_by_cohort.csv")
                if row["rule"] == "marginal_10" and row["cohort"] == "ALL"]
    print("2. T-cell signaling and external donor analysis")
    interactions = len({row["id_cp_interaction"] for row in calls})
    print(f"  {len(calls):,} nominal CellPhoneDB entries across {interactions} distinct interactions")
    donors = primary["paired_donors"]
    print(f"  Matched co-detection: CXCL12-CXCR4 {primary['cx_hits']}/{donors}; "
          f"APP-CD74 {primary['app_hits']}/{donors}")


def show_agent_matching():
    consensus, = [
        row for row in read_rows("communication_consensus/paired_consensus_summary.csv")
        if float(row["threshold"]) == 0.10 and row["cohort"] == "ALL"
        and row["score"] == "specificity_rank"
    ]
    print("3. Target prioritization and drug matching")
    print(f"  Median specificity placements: CXCL12-CXCR4 {float(consensus['cx_median_placement']):.3f}; "
          f"APP-CD74 {float(consensus['app_median_placement']):.3f}")
    for row in read_rows("drug_targets/drug_options.csv"):
        if row["route"] == "CXCL12-CXCR4":
            print(f"  {row['protein']}: {row['agent']}")


def show_structural_followup():
    mavorixafor = min(read_rows("docking/mavorixafor_8zpm/run_metrics.csv"),
                     key=lambda row: float(row["best_sampled_rmsd_A"]))
    rows = read_rows("docking/plerixafor_8zpn_rigid_ensemble/selected_pose_metrics.csv")
    selected = {row["selection"]: row for row in rows}
    closest = selected["closest_returned"]
    top = selected["top_ranked_in_closest_run"]
    print("4. Structural follow-up for proposed pathway blockade")
    print(f"  8ZPM mavorixafor: closest pose {float(mavorixafor['best_sampled_rmsd_A']):.2f} angstrom "
          f"at rank {mavorixafor['best_sampled_mode']}")
    print(f"  8ZPN plerixafor: closest pose {float(closest['fixed_frame_rmsd_A']):.2f} angstrom "
          f"at rank {closest['mode']}; same-run rank 1 {float(top['fixed_frame_rmsd_A']):.2f} angstrom")


def main():
    """Show the source-data results in paper order."""
    show_state_benchmarks()
    show_communication()
    show_agent_matching()
    show_structural_followup()


if __name__ == "__main__":
    main()
