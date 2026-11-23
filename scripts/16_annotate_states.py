"""
Author: Alexander Rahman
Purpose: Annotate states and aggregate expression by study, donor, state and method.
Inputs: Stage 12–15 state evidence, count matrices and biology_reference_v1.json.
Outputs: Reviewed marker-program inputs, state labels and donor-level expression arrays.
"""

from pathlib import Path
import hashlib
import json
import warnings
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
DISC = ROOT / "results/discovery/lineage_states_v1"
EXP = ROOT / "results/discovery/exploratory_priorities_v2"
VAL = ROOT / "results/validation/frozen_state_replication_v1"
OUT = ROOT / "results/biology/annotation_v1"
REF = ROOT / "configs/biology_reference_v1.json"
METHODS = ["scanorama", "scanorama_genorefine"]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def aggregate(counts, totals, membership, sizes):
    """Equal-cell expression within a donor group; never pool study donors."""
    # Aggregate raw, normalized and detected expression within the same donor-defined groups.
    raw = (membership @ counts).toarray()
    cp10k = counts.multiply((1e4 / totals)[:, None]).tocsr()
    np.log1p(cp10k.data, out=cp10k.data)
    logsum = (membership @ cp10k).toarray()
    detected = counts.copy()
    detected.data[:] = 1
    detection = (membership @ detected).toarray()
    group_totals = np.asarray(membership @ totals).ravel()
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = logsum / sizes[:, None]
        fraction = detection / sizes[:, None]
        pseudobulk = np.log2(1 + 1e6 * raw / group_totals[:, None])
    return raw, mean, fraction, pseudobulk, group_totals


def main():
    if (OUT / "verification.json").exists():
        raise FileExistsError("Completed annotation exists")
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = json.loads(REF.read_text())
    state = pd.read_csv(EXP / "all_state_priorities.csv")
    original = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
    universe = pd.read_csv(DISC / "shared_gene_universe.csv").gene_symbol.to_numpy()
    available = set(universe)
    markers = pd.read_csv(EXP / "displayed_marker_priorities.csv")
    features = set(markers.gene_symbol)
    for _, _, genes in cfg["programs"]:
        features.update(genes.split(";"))
    for _, ligand, receptor, *_ in cfg["interactions"]:
        features.update(ligand.split(";"))
        features.update(receptor.split(";"))
    features.update(r[0] for r in cfg["drugs"])
    absent = sorted(features - available)
    features = np.array(sorted(features & available))
    pd.Series(features, name="gene_symbol").to_csv(OUT / "genes.csv", index=False)
    pd.Series(absent, name="gene_symbol").to_csv(
        OUT / "genes_absent_from_shared_universe.csv", index=False
    )
    programs, annotation, mixtures, gene_markers = [], [], [], []
    for row in state.itertuples():
        cells = original[original[row.method + "_state"].eq(row.state)]
        counts_by_type = cells.cell_type_major.value_counts()
        dominant = counts_by_type.index[0]
        fraction = counts_by_type.iloc[0] / len(cells)
        proportions = pd.crosstab(cells.donor_id, cells.cell_type_major, normalize="index")
        for label, count in counts_by_type.items():
            mixtures.append(
                {
                    "method": row.method,
                    "state": row.state,
                    "atlas_cell_type": label,
                    "cells": int(count),
                    "pooled_fraction": count / len(cells),
                    "donor_equal_mean_fraction": proportions[label].mean(),
                }
            )
        table = pd.read_csv(EXP / "markers" / f"{row.method}_{row.state}.csv.gz").set_index(
            "gene_symbol"
        )
        sub = (
            table.reindex(features)
            .reset_index()
            .assign(method=row.method, state=row.state, lineage=row.lineage)
        )
        gene_markers.append(sub)
        matches = []
        for lineage, name, genes in cfg["programs"]:
            if lineage not in [row.lineage, "all"]:
                continue
            gs = genes.split(";")
            present = [g for g in gs if g in table.index]
            t = table.loc[present]
            score = float(t.marker_score.mean()) if len(t) else np.nan
            support = ";".join(t.index[t.median_log2cpm_difference.gt(0)])
            info = {
                "method": row.method,
                "state": row.state,
                "program": name,
                "program_lineage": lineage,
                "marker_score": score,
                "genes_requested": len(gs),
                "genes_available": len(present),
                "genes_with_positive_median_difference": support,
                "program_genes": genes,
                "post_hoc_annotation": True,
            }
            programs.append(info)
            if lineage == row.lineage:
                matches.append(info)
        matches.sort(key=lambda r: (-np.nan_to_num(r["marker_score"], nan=-1), r["program"]))
        best = matches[0]
        caveats = []
        if fraction < 0.7:
            caveats.append("Mixed atlas labels; retain full composition")
        if row.descriptive_paired_donors < 3:
            caveats.append("Only one or two discovery donor contrasts")
        if row.jaccard < 0.5:
            caveats.append("State boundary differs between methods")
        if row.lineage == "Epithelial":
            caveats.append("Malignancy relies on atlas annotation; no new CNV inference")
        if row.lineage == "Mast":
            caveats.append(
                "Antigen-presentation or epithelial RNA may reflect state, mixture or ambient RNA"
            )
        annotation.append(
            {
                "method": row.method,
                "state": row.state,
                "lineage": row.lineage,
                "cells": len(cells),
                "donors": cells.donor_id.nunique(),
                "atlas_majority_label": dominant,
                "atlas_majority_fraction": fraction,
                "tumor_annotated_fraction": cells.cell_type_major.eq("Tumor cells").mean(),
                "best_marker_program": best["program"],
                "program_score": best["marker_score"],
                "program_support_genes": best["genes_with_positive_median_difference"],
                "top_markers": row.exploratory_top_genes,
                "annotation": dominant + " | " + best["program"],
                "annotation_notes": "; ".join(caveats) or "Marker-supported descriptive annotation",
                "matching_other_state": row.other_state,
                "cross_method_jaccard": row.jaccard,
            }
        )
    pd.DataFrame(annotation).to_csv(OUT / "state_annotations.csv", index=False)
    pd.DataFrame(programs).to_csv(OUT / "marker_program_scores.csv", index=False)
    pd.DataFrame(mixtures).to_csv(OUT / "atlas_label_composition.csv", index=False)
    pd.concat(gene_markers, ignore_index=True).to_csv(
        OUT / "discovery_gene_marker_evidence.csv.gz", index=False
    )
    refs = pd.DataFrame(
        cfg["interactions"], columns=["axis", "ligand", "receptor", "context", "source_id", "notes"]
    )
    refs["source_url"] = refs.source_id.map(cfg["interaction_sources"])
    refs.to_csv(OUT / "interaction_panel.csv", index=False)
    pd.DataFrame(
        cfg["drugs"], columns=["target_gene", "drug", "action", "source_url", "mechanism_notes"]
    ).to_csv(OUT / "curated_drug_target_map.csv", index=False)
    print(f"Annotated {len(annotation)} states; aggregating {len(features)} genes", flush=True)

    meta_rows, arrays, totals_saved = (
        [],
        {k: [] for k in ["counts_sum", "mean_log1p_cp10k", "detection_fraction", "log2_cpm"]},
        [],
    )
    input_files = [
        REF,
        DISC / "cell_state_assignments.csv",
        EXP / "all_state_priorities.csv",
        VAL / "reserved_state_assignments.csv",
        DISC / "freeze.json",
        VAL / "model_freeze.json",
    ]
    preserved = {str(p.relative_to(ROOT)): sha(p) for p in input_files}
    studies = [
        ("Kim_Lee_2020", ROOT / "data/processed/kim_luad_original_counts_qc_v2.h5ad", original),
        (
            "reserved",
            ROOT / "data/interim/reserved_luad_state_replication_v1.h5ad",
            pd.read_csv(VAL / "reserved_state_assignments.csv", index_col=0),
        ),
    ]
    all_donors = []
    for source, path, metadata in studies:
        print("Loading", source, flush=True)
        data = ad.read_h5ad(path)
        assert data.obs_names.equals(metadata.index)
        if source == "Kim_Lee_2020":
            idx = pd.Index(data.var.gene_symbol.astype(str)).get_indexer(universe)
            raw = data.layers["counts"][:, idx].tocsr()
            metadata = metadata.copy()
            metadata["study"] = source
        else:
            idx = data.var_names.get_indexer(universe)
            assert (idx >= 0).all()
            raw = data.X[:, idx].tocsr()
        raw.eliminate_zeros()
        assert np.isfinite(raw.data).all() and (raw.data >= 0).all()
        assert np.equal(raw.data, np.floor(raw.data)).all()
        total = np.asarray(raw.sum(axis=1)).ravel().astype(float)
        assert (total > 0).all()
        selected = raw[:, pd.Index(universe).get_indexer(features)].astype(np.float64)
        del data, raw
        row_indices, column_indices, local_meta = [], [], []
        for (study, donor), part in metadata.groupby(["study", "donor_id"], observed=True):
            all_donors.append((study, donor))
            donor_mask = metadata.index.isin(part.index)
            definitions = [("all", "all", "all", "all", np.ones(len(metadata), dtype=bool))]
            definitions += [
                ("lineage", "all", g, g, metadata.lineage.eq(g).to_numpy())
                for g in sorted(metadata.lineage.unique())
            ]
            definitions += [
                ("atlas_type", "all", g, "", metadata.cell_type_major.eq(g).to_numpy())
                for g in sorted(metadata.cell_type_major.unique())
            ]
            for method in METHODS:
                for r in state[state.method.eq(method)].itertuples():
                    definitions.append(
                        (
                            "state",
                            method,
                            r.state,
                            r.lineage,
                            metadata[method + "_state"].eq(r.state).to_numpy(),
                        )
                    )
            for kind, method, group, lineage, mask in definitions:
                ix = np.flatnonzero(mask & donor_mask)
                row = len(local_meta)
                row_indices.extend([row] * len(ix))
                column_indices.extend(ix)
                local_meta.append(
                    {
                        "study": study,
                        "donor_id": donor,
                        "group_type": kind,
                        "method": method,
                        "group": group,
                        "lineage": lineage,
                        "cells": len(ix),
                    }
                )
        membership = sparse.csr_matrix(
            (np.ones(len(row_indices)), (row_indices, column_indices)),
            shape=(len(local_meta), len(metadata)),
        )
        sizes = np.array([r["cells"] for r in local_meta])
        rawsum, mean, detect, cpms, total_group = aggregate(selected, total, membership, sizes)
        for key, arr in zip(arrays, [rawsum, mean, detect, cpms]):
            arrays[key].append(arr)
        totals_saved.extend(total_group)
        meta_rows.extend(local_meta)
        print(f"{source}: {len(metadata)} cells; {len(local_meta)} donor groups", flush=True)
        del selected, membership
    groups = pd.DataFrame(meta_rows)
    groups["shared_gene_library_total"] = totals_saved
    groups.to_csv(OUT / "donor_expression_groups.csv", index_label="row_id")
    combined = {key: np.concatenate(arr) for key, arr in arrays.items()}
    np.savez_compressed(OUT / "donor_expression_arrays.npz", **combined)
    for k, arr in combined.items():
        assert arr.shape == (len(groups), len(features))
        assert np.isfinite(arr[groups.cells.gt(0)]).all(), k
    assert (combined["detection_fraction"][groups.cells.gt(0)] <= 1).all()
    for study, part in groups[groups.group_type.eq("all")].groupby("study"):
        expected = {"Kim_Lee_2020": 39030, "Laughney_Massague_2020": 11643, "He_Fan_2021": 44614}[
            study
        ]
        assert part.cells.sum() == expected
    assert len({donor for _, donor in all_donors}) == 22
    assert all(sha(ROOT / p) == digest for p, digest in preserved.items())
    (OUT / "input_checksums.json").write_text(json.dumps(preserved, indent=2) + "\n")
    (OUT / "configuration.json").write_text(json.dumps(cfg, indent=2) + "\n")
    verification = {
        "checks_passed": True,
        "states_annotated": len(annotation),
        "feature_genes": len(features),
        "missing_feature_genes": absent,
        "cells": 95287,
        "donors": 22,
        "studies": 3,
        "donor_groups": len(groups),
        "original_freezes_unchanged": True,
        "new_embedding_or_classifier_fit": False,
        "expression_scope": "Original discovery counts; provisional atlas counts in observed external cohorts",
    }
    (OUT / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    print(json.dumps(verification, indent=2), flush=True)


if __name__ == "__main__":
    main()
