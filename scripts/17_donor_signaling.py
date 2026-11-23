"""
Author: Alexander Rahman
Purpose: Score the prespecified ligand–receptor panel for pairs of states in each donor.
Inputs: Stage 16 expression summaries, interaction panel and source count matrices.
Outputs: Interaction tables, T-cell signaling candidates and indexed donor score cubes.
"""

from pathlib import Path
import importlib
import json
import warnings
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

base = importlib.import_module("16_annotate_states")
ROOT, ANN = base.ROOT, base.OUT
OUT = ROOT / "results/biology/signaling_v1"
STUDIES = ["Kim_Lee_2020", "Laughney_Massague_2020", "He_Fan_2021"]


# Summarize multimeric receptor availability using coexpression of the required subunits.
def joint_complex(values):
    """Minimum subunit abundance within each cell; absent subunit gives zero."""
    return np.min(values, axis=1), np.all(values > 0, axis=1).astype(float)


def complex_expression(groups, panel):
    complexes = sorted({x for col in ["ligand", "receptor"] for x in panel[col] if ";" in x})
    out_mean = np.full((len(groups), len(complexes)), np.nan)
    out_detect = out_mean.copy()
    universe = pd.read_csv(base.DISC / "shared_gene_universe.csv").gene_symbol.to_numpy()
    for source, path, meta_path in [
        (
            "Kim_Lee_2020",
            ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad",
            base.DISC / "cell_state_assignments.csv",
        ),
        (
            "reserved",
            ROOT / "data/interim/reserved_luad_state_replication_v1.h5ad",
            base.VAL / "reserved_state_assignments.csv",
        ),
    ]:
        metadata = pd.read_csv(meta_path, index_col=0)
        if source == "Kim_Lee_2020":
            metadata["study"] = source
        data = ad.read_h5ad(path)
        assert data.obs_names.equals(metadata.index)
        names = (
            pd.Index(data.var.gene_symbol.astype(str))
            if source == "Kim_Lee_2020"
            else data.var_names
        )
        columns = names.get_indexer(universe)
        assert (columns >= 0).all()
        counts = (data.layers["counts"] if source == "Kim_Lee_2020" else data.X)[:, columns].tocsr()
        totals = np.asarray(counts.sum(axis=1)).ravel()
        mean_cell, detect_cell = [], []
        for complex_name in complexes:
            cols = pd.Index(universe).get_indexer(complex_name.split(";"))
            assert (cols >= 0).all()
            expression = np.log1p(1e4 * counts[:, cols].toarray() / totals[:, None])
            m, d = joint_complex(expression)
            mean_cell.append(m)
            detect_cell.append(d)
        mean_cell = np.array(mean_cell).T
        detect_cell = np.array(detect_cell).T
        sub = groups[groups.study.isin(metadata.study.unique())]
        for r in sub.itertuples():
            mask = metadata.donor_id.eq(r.donor_id).to_numpy().copy()
            if r.group_type == "state":
                mask &= metadata[r.method + "_state"].eq(r.group).to_numpy()
            elif r.group_type == "lineage":
                mask &= metadata.lineage.eq(r.group).to_numpy()
            elif r.group_type == "atlas_type":
                mask &= metadata.cell_type_major.eq(r.group).to_numpy()
            assert int(mask.sum()) == r.cells
            if r.cells:
                out_mean[r.Index] = mean_cell[mask].mean(axis=0)
                out_detect[r.Index] = detect_cell[mask].mean(axis=0)
        del data, counts
        print("Computed same-cell receptor coexpression:", source, flush=True)
    np.savez_compressed(
        OUT / "joint_receptor_expression.npz",
        mean=out_mean,
        detection=out_detect,
        complexes=np.array(complexes, dtype=str),
    )
    return complexes, out_mean, out_detect


def summarize_scores(scores):
    """Summarize donor scores and count the donors with measured sender and receiver groups."""
    valid = np.isfinite(scores)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(scores, axis=0)
        lower, upper = np.nanpercentile(scores, [25, 75], axis=0)
    return med, lower, upper, valid.sum(axis=0), (np.nan_to_num(scores) > 0).sum(axis=0)


def main():
    if (OUT / "verification.json").exists():
        raise FileExistsError("Completed signaling exists")
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(base.REF.read_text())
    minimum = cfg["minimum_cells_per_donor_group"]
    panel = pd.read_csv(ANN / "interaction_panel.csv")
    genes = pd.read_csv(ANN / "genes.csv").gene_symbol.to_numpy()
    groups = pd.read_csv(ANN / "donor_expression_groups.csv", index_col=0)
    expression = np.load(ANN / "donor_expression_arrays.npz")
    state = pd.read_csv(ANN / "state_annotations.csv")
    complexes, cm, cd = complex_expression(groups, panel)
    strength = {}
    for name in set(panel.ligand) | set(panel.receptor):
        if ";" in name:
            ix = complexes.index(name)
            strength[name] = cm[:, ix] * cd[:, ix]
        else:
            ix = pd.Index(genes).get_indexer([name])[0]
            assert ix >= 0, name
            strength[name] = (
                expression["mean_log1p_cp10k"][:, ix] * expression["detection_fraction"][:, ix]
            )
    rows, cube_files, cube_index = [], {}, []
    for method in base.METHODS:
        states = sorted(state.loc[state.method.eq(method), "state"])
        lineages = state[state.method.eq(method)].set_index("state").lineage.to_dict()
        for study in STUDIES:
            sub = groups[
                groups.group_type.eq("state") & groups.method.eq(method) & groups.study.eq(study)
            ]
            donors = sorted(sub.donor_id.unique())
            lookup = (
                sub.reset_index()
                .pivot(index="donor_id", columns="group", values="row_id")
                .reindex(index=donors, columns=states)
            )
            assert lookup.notna().all().all()
            ix = lookup.to_numpy(dtype=int)
            sizes = groups.cells.to_numpy()[ix]
            eligible = (sizes[:, :, None] >= minimum) & (sizes[:, None, :] >= minimum)
            for axis in panel.itertuples():
                ligand = strength[axis.ligand][ix]
                receptor = strength[axis.receptor][ix]
                scores = ligand[:, :, None] * receptor[:, None, :]
                scores = np.where(eligible, scores, np.nan)
                med, low, high, n, pos = summarize_scores(scores)
                for i, sender in enumerate(states):
                    for j, receiver in enumerate(states):
                        rows.append(
                            {
                                "study": study,
                                "method": method,
                                "axis": axis.axis,
                                "sender": sender,
                                "receiver": receiver,
                                "sender_lineage": lineages[sender],
                                "receiver_lineage": lineages[receiver],
                                "median_score": med[i, j],
                                "donor_q25": low[i, j],
                                "donor_q75": high[i, j],
                                "evaluable_donors": int(n[i, j]),
                                "positive_score_donors": int(pos[i, j]),
                                "self_state": sender == receiver,
                                "discovery_order_score": med[i, j] * n[i, j] / (n[i, j] + 3),
                            }
                        )
                key = f"cube_{len(cube_index)}"
                cube_files[key] = scores.astype(np.float32)
                cube_index.append(
                    {
                        "key": key,
                        "method": method,
                        "study": study,
                        "axis": axis.axis,
                        "donors": donors,
                        "states": states,
                    }
                )
            print(method, study, "scored", len(panel), "axes", flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "all_state_interaction_scores.csv.gz", index=False)
    np.savez_compressed(OUT / "donor_score_cubes.npz", **cube_files)
    (OUT / "donor_score_cube_index.json").write_text(json.dumps(cube_index, indent=2) + "\n")
    discovery = table[table.study.eq("Kim_Lee_2020")].sort_values(
        ["discovery_order_score", "evaluable_donors", "sender", "receiver"],
        ascending=[False, False, True, True],
    )
    lead = discovery.drop_duplicates(["method", "axis"]).copy()
    # Frozen state boundaries are reused. Only discovery selects the reported edge.
    for study, prefix in [("Laughney_Massague_2020", "laughney"), ("He_Fan_2021", "he")]:
        part = table[table.study.eq(study)][
            [
                "method",
                "axis",
                "sender",
                "receiver",
                "median_score",
                "evaluable_donors",
                "positive_score_donors",
            ]
        ]
        part = part.rename(
            columns={
                k: prefix + "_" + k
                for k in ["median_score", "evaluable_donors", "positive_score_donors"]
            }
        )
        lead = lead.merge(
            part, on=["method", "axis", "sender", "receiver"], how="left", validate="one_to_one"
        )
    annotations = state.set_index(["method", "state"]).annotation.to_dict()
    lead["sender_annotation"] = [annotations[(r.method, r.sender)] for r in lead.itertuples()]
    lead["receiver_annotation"] = [annotations[(r.method, r.receiver)] for r in lead.itertuples()]
    # Donor bootstrap describes uncertainty conditional on selected cells and states.
    rng = np.random.default_rng(42)
    ci = []
    for r in lead.itertuples():
        descriptor = next(
            x
            for x in cube_index
            if x["method"] == r.method and x["study"] == "Kim_Lee_2020" and x["axis"] == r.axis
        )
        values = cube_files[descriptor["key"]][
            :, descriptor["states"].index(r.sender), descriptor["states"].index(r.receiver)
        ]
        values = values[np.isfinite(values)]
        if len(values):
            boot = np.median(values[rng.integers(0, len(values), size=(1000, len(values)))], axis=1)
            ci.append(np.quantile(boot, [0.025, 0.975]))
        else:
            ci.append([np.nan, np.nan])
    lead[["bootstrap_low", "bootstrap_high"]] = np.array(ci)
    lead.to_csv(OUT / "discovery_selected_axis_leads.csv", index=False)
    # Report corresponding edges in the alternative method, without reselecting them.
    match = state.set_index(["method", "state"]).matching_other_state.to_dict()
    comparison = []
    indexed = table.set_index(["study", "method", "axis", "sender", "receiver"])
    for r in lead.itertuples():
        other = next(m for m in base.METHODS if m != r.method)
        sender, receiver = match[(r.method, r.sender)], match[(r.method, r.receiver)]
        alt = indexed.loc[("Kim_Lee_2020", other, r.axis, sender, receiver)]
        comparison.append(
            {
                "method": r.method,
                "axis": r.axis,
                "sender": r.sender,
                "receiver": r.receiver,
                "other_method": other,
                "matched_sender": sender,
                "matched_receiver": receiver,
                "median_score": r.median_score,
                "other_median_score": alt.median_score,
                "other_evaluable_donors": alt.evaluable_donors,
            }
        )
    pd.DataFrame(comparison).to_csv(OUT / "matched_method_axis_comparison.csv", index=False)
    assert len(lead) == len(panel) * 2
    assert (table.positive_score_donors <= table.evaluable_donors).all()
    assert table.loc[table.evaluable_donors.eq(0), "median_score"].isna().all()
    assert (table.median_score.dropna() >= 0).all()
    verification = {
        "checks_passed": True,
        "axes": len(panel),
        "state_pair_summaries": len(table),
        "discovery_selected_edges": len(lead),
        "studies": 3,
        "same_cell_multisubunit_expression": complexes,
        "minimum_cells_per_group_per_donor": minimum,
        "donors_pooled_across_studies": False,
        "inferred_protein_activity": False,
        "permutation_p_values_reported": False,
        "method": "Targeted mean-log-expression times detection product; joint same-cell limiting subunit for complexes",
        "bootstrap": "1000 donor resamples per discovery-selected edge; conditional, selection not included",
        "external_comparison": "Post hoc descriptive follow-up in already observed cohorts",
    }
    (OUT / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    print(json.dumps(verification, indent=2), flush=True)


if __name__ == "__main__":
    main()
