"""
Author: Alexander Rahman
Purpose: Compare tumor and nonmalignant lung expression within matched donors and cell types.
Inputs: Original Kim UMI matrix, LuCA count layer, state assignments and shared genes.
Outputs: Paired donor contrasts, coverage, cell-type summaries and count checkpoint files.
"""

from pathlib import Path
import gzip, hashlib, importlib.metadata, json, re, sys, time
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/biology/normal_lung_v1"
ANN = ROOT / "results/biology/annotation_v1"
DISC = ROOT / "results/discovery/lineage_states_v1"
VAL = ROOT / "results/validation/frozen_state_replication_v1"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def column(x):
    if isinstance(x, h5py.Group):
        cats = column(x["categories"])
        return pd.Categorical.from_codes(x["codes"][:], cats)
    return x.asstr()[:] if x.dtype.kind in "OSU" else x[:]


def read_frame(g, fields=None):
    key = g.attrs.get("_index", "_index")
    fields = fields or [k for k in g if k != key]
    return pd.DataFrame({k: column(g[k]) for k in fields}, index=column(g[key]))


def aggregate(meta, counts, totals, genes):
    records, mats = (
        [],
        {k: [] for k in ["counts_sum", "mean_log1p_cp10k", "detection_fraction", "log2_cpm"]},
    )
    counts = counts.astype(np.float64)
    norm = counts.astype(float).multiply((1e4 / totals)[:, None]).tocsr()
    np.log1p(norm.data, out=norm.data)
    detected = counts.copy()
    detected.eliminate_zeros()
    detected.data[:] = 1
    for keys, positions in meta.groupby(
        ["study", "donor_id", "origin", "cell_type_major"], observed=True
    ).indices.items():
        ix = np.asarray(positions)
        raw = np.asarray(counts[ix].sum(axis=0)).ravel()
        total = totals[ix].sum()
        records.append(
            dict(
                zip(["study", "donor_id", "origin", "cell_type_major"], keys),
                cells=len(ix),
                shared_gene_library_total=total,
            )
        )
        for k, value in [
            ("counts_sum", raw),
            ("mean_log1p_cp10k", np.asarray(norm[ix].mean(axis=0)).ravel()),
            ("detection_fraction", np.asarray(detected[ix].sum(axis=0)).ravel() / len(ix)),
            ("log2_cpm", np.log2(1 + 1e6 * raw / total)),
        ]:
            mats[k].append(value)
    return pd.DataFrame(records), {k: np.stack(v) for k, v in mats.items()}


def matched_differences(groups, values, study, cell_type, minimum=5):
    """Pair tumor and adjacent lung from the same donor and cell type before computing expression differences."""
    part = groups[
        groups.study.eq(study) & groups.cell_type_major.eq(cell_type) & groups.cells.ge(minimum)
    ]
    tumor = part[part.origin.eq("tumor_primary")].reset_index().set_index("donor_id")
    normal = part[part.origin.eq("normal_adjacent")].reset_index().set_index("donor_id")
    donors = tumor.index.intersection(normal.index)
    ti = tumor.loc[donors, "index"].to_numpy(dtype=int)
    ni = normal.loc[donors, "index"].to_numpy(dtype=int)
    return donors.to_numpy(), ti, ni, values[ti] - values[ni]


def main():
    start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "verification.json").exists() and "--rebuild-from-checkpoint" not in sys.argv:
        raise FileExistsError(
            "Completed normal comparison exists; --rebuild-from-checkpoint rebuilds only this stage from its saved original-count checkpoint"
        )
    genes = pd.read_csv(ANN / "genes.csv").gene_symbol.to_numpy()
    universe = pd.read_csv(DISC / "shared_gene_universe.csv").gene_symbol.to_numpy()
    shared = set(universe)
    entries = json.loads((ROOT / "configs/source_manifest.json").read_text())
    source_record = next(row for row in entries if row["path"].endswith("lung_cancer_raw.h5ad"))
    source = ROOT / source_record["path"]
    assert (
        source.stat().st_size == source_record["bytes"]
        and source.stat().st_mtime_ns == source_record["mtime_ns"]
    ), "Atlas source changed since prior verified hash"
    fields = [
        "study",
        "sample",
        "donor_id",
        "origin",
        "origin_fine",
        "tissue",
        "disease",
        "cell_type_major",
        "tumor_stage",
        "uicc_stage",
    ]
    with h5py.File(source, "r") as f:
        meta = read_frame(f["obs"], fields)
    original = pd.read_csv(DISC / "cell_state_assignments.csv", index_col=0)
    reserved = pd.read_csv(VAL / "reserved_state_assignments.csv", index_col=0)
    normal_mask = meta.study.isin(
        ["Kim_Lee_2020", "Laughney_Massague_2020", "He_Fan_2021"]
    ) & meta.origin.eq("normal_adjacent")
    # Explicit sample scope excludes normal lymph nodes and metastases.
    chosen = meta[meta.index.isin(original.index.union(reserved.index)) | normal_mask].copy()
    chosen["matrix_row"] = meta.index.get_indexer(chosen.index)
    assert chosen.index.is_unique and chosen.origin.isin(["normal_adjacent", "tumor_primary"]).all()
    kim = chosen[chosen.study.eq("Kim_Lee_2020")].copy()
    checkpoint = [
        "kim_feature_counts.npz",
        "kim_cell_qc.csv",
        "kim_shared_library_totals.npy",
        "original_input.json",
    ]
    if not all((OUT / p).exists() for p in checkpoint):
        # Recover matched Kim tumor and nonmalignant cells from the same original UMI matrix.
        original_ids = [re.sub(r"-5$", "", x) for x in kim.index]
        rawfile = ROOT / "data/raw/GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"
        feature_index = {g: i for i, g in enumerate(genes)}
        feature = np.zeros((len(kim), len(genes)), dtype=np.float32)
        all_total = np.zeros(len(kim))
        shared_total = all_total.copy()
        mito = all_total.copy()
        detected = all_total.copy()
        seen = set()
        with gzip.open(rawfile, "rt") as f:
            cells = f.readline().rstrip("\r\n").split("\t")[1:]
            mapping = {c: i for i, c in enumerate(cells)}
            select = np.array([mapping[c] for c in original_ids])
            assert len(mapping) == len(cells) and len(set(original_ids)) == len(kim)
            for k, line in enumerate(f, 1):
                gene, raw = line.split("\t", 1)
                assert gene not in seen
                seen.add(gene)
                row = np.fromstring(raw, sep="\t", dtype=np.float32)
                assert len(row) == len(cells)
                v = row[select]
                assert np.isfinite(v).all() and (v >= 0).all() and np.equal(v, np.rint(v)).all()
                all_total += v
                detected += v > 0
                if gene.startswith("MT-"):
                    mito += v
                if gene in shared:
                    shared_total += v
                if gene in feature_index:
                    feature[:, feature_index[gene]] = v
                if k % 1000 == 0:
                    print(f"Original counts: {k} genes; {time.time() - start:.0f}s", flush=True)
        assert shared.issubset(seen) and set(genes).issubset(seen)
        kim["full_gene_total"] = all_total
        kim["full_gene_detected"] = detected
        kim["mito_fraction"] = mito / all_total
        kim["qc_pass"] = (detected >= 200) & (kim.mito_fraction <= 0.20) & (shared_total > 0)
        kim.to_csv(OUT / "kim_cell_qc.csv", index_label="cell_id")
        sparse.save_npz(OUT / "kim_feature_counts.npz", sparse.csr_matrix(feature))
        np.save(OUT / "kim_shared_library_totals.npy", shared_total)
        (OUT / "original_input.json").write_text(
            json.dumps(
                {
                    "path": str(rawfile),
                    "sha256": sha(rawfile),
                    "gzip_crc_verified": True,
                    "source_gene_count": len(seen),
                    "shared_genes": len(shared),
                    "source_cells": len(cells),
                },
                indent=2,
            )
        )
    else:
        kim = pd.read_csv(OUT / "kim_cell_qc.csv", index_col=0)
    feature = sparse.load_npz(OUT / "kim_feature_counts.npz")
    shared_total = np.load(OUT / "kim_shared_library_totals.npy")
    keep = kim.qc_pass.to_numpy(dtype=bool)
    assert kim[kim.origin.eq("tumor_primary")].index.equals(original.index) or set(
        kim[kim.origin.eq("tumor_primary")].index
    ) == set(original.index)
    groups, arrays = aggregate(kim.loc[keep], feature[keep], shared_total[keep], genes)
    # Independent reconstruction check against stage 16 donor-type aggregates.
    previous = pd.read_csv(ANN / "donor_expression_groups.csv", index_col=0)
    with np.load(ANN / "donor_expression_arrays.npz") as f:
        prev = {k: f[k] for k in f.files}
    for row in groups[groups.origin.eq("tumor_primary")].itertuples():
        m = (
            previous.study.eq(row.study)
            & previous.donor_id.eq(row.donor_id)
            & previous.group_type.eq("atlas_type")
            & previous.group.eq(row.cell_type_major)
        )
        assert m.sum() == 1
        ix = previous.index[m][0]
        for key in arrays:
            np.testing.assert_allclose(arrays[key][row.Index], prev[key][ix], rtol=1e-7, atol=1e-7)
    print("Kim tumor aggregates independently match prior output", flush=True)
    del feature, prev
    group_parts = [groups]
    array_parts = {k: [v] for k, v in arrays.items()}
    external = chosen[~chosen.study.eq("Kim_Lee_2020")]
    with h5py.File(source, "r") as f:
        symbols = np.asarray(column(f["var"]["feature_name"]), dtype=str)
        ui = pd.Index(symbols).get_indexer(universe)
        gi = pd.Index(symbols).get_indexer(genes)
        assert (ui >= 0).all() and (gi >= 0).all() and len(set(symbols)) == len(symbols)
        g = f["layers"]["count"]
        assert g.attrs["encoding-type"] == "csr_matrix"
        ptr = g["indptr"][:]
        for study, sub in external.groupby("study", observed=True):
            chunks = []
            totals = []
            rows = sub.matrix_row.to_numpy(dtype=int)
            # Read adjacent row spans to avoid per-cell HDF5 I/O.
            boundaries = np.r_[0, np.flatnonzero(np.diff(rows) != 1) + 1, len(rows)]
            for a, b in zip(boundaries[:-1], boundaries[1:]):
                lo, hi = rows[a], rows[b - 1] + 1
                left, right = ptr[lo], ptr[hi]
                block = sparse.csr_matrix(
                    (g["data"][left:right], g["indices"][left:right], ptr[lo : hi + 1] - left),
                    shape=(hi - lo, len(symbols)),
                )
                block.eliminate_zeros()
                assert (
                    np.isfinite(block.data).all()
                    and (block.data >= 0).all()
                    and np.equal(block.data, np.rint(block.data)).all()
                )
                totals.extend(np.asarray(block[:, ui].sum(axis=1)).ravel())
                chunks.append(block[:, gi])
            count = sparse.vstack(chunks, format="csr")
            total = np.asarray(totals, dtype=float)
            assert (total > 0).all()
            gg, aa = aggregate(sub, count, total, genes)
            group_parts.append(gg)
            for k in arrays:
                array_parts[k].append(aa[k])
            print(f"{study}: {len(sub)} cells", flush=True)
    groups = pd.concat(group_parts, ignore_index=True)
    arrays = {k: np.concatenate(v) for k, v in array_parts.items()}
    groups.to_csv(OUT / "donor_celltype_expression_groups.csv", index_label="row_id")
    np.savez_compressed(OUT / "donor_celltype_expression.npz", **arrays)
    pd.Series(genes, name="gene_symbol").to_csv(OUT / "genes.csv", index=False)
    chosen["qc_scope"] = "Atlas retained; no fresh external mitochondrial/doublet QC"
    chosen.loc[kim.index, "qc_scope"] = (
        "Original full-gene basic/mitochondrial QC; atlas retained; no fresh doublet detection"
    )
    chosen["included"] = True
    chosen.loc[kim.index, "included"] = keep
    chosen.to_csv(OUT / "cell_inventory.csv.gz", index_label="cell_id")
    chosen.groupby(
        ["study", "sample", "donor_id", "origin", "tumor_stage", "uicc_stage"],
        observed=True,
        dropna=False,
    ).agg(cells_before=("included", "size"), cells_after=("included", "sum")).to_csv(
        OUT / "sample_inventory.csv"
    )
    summaries = []
    donor_rows = []
    for study in groups.study.unique():
        for ct in sorted(groups.cell_type_major.unique()):
            donors, ti, ni, diff = matched_differences(groups, arrays["log2_cpm"], study, ct)
            if ct == "Tumor cells":
                donors = np.array([], dtype=str)
                ti = ni = np.array([], dtype=int)
                diff = np.empty((0, len(genes)))
            n = len(donors)
            for j, gene in enumerate(genes):
                d = diff[:, j]
                summaries.append(
                    {
                        "study": study,
                        "cell_type_major": ct,
                        "gene_symbol": gene,
                        "paired_donors": n,
                        "median_difference": float(np.median(d)) if n else np.nan,
                        "positive_donor_fraction": float((d > 0).mean()) if n else np.nan,
                        "tumor_median_log_expression": float(
                            np.median(arrays["mean_log1p_cp10k"][ti, j])
                        )
                        if n
                        else np.nan,
                        "normal_median_log_expression": float(
                            np.median(arrays["mean_log1p_cp10k"][ni, j])
                        )
                        if n
                        else np.nan,
                        "tumor_median_detection": float(
                            np.median(arrays["detection_fraction"][ti, j])
                        )
                        if n
                        else np.nan,
                        "normal_median_detection": float(
                            np.median(arrays["detection_fraction"][ni, j])
                        )
                        if n
                        else np.nan,
                    }
                )
            if n:
                donor_rows.append(
                    pd.DataFrame(
                        {
                            "study": study,
                            "cell_type_major": ct,
                            "donor_id": np.repeat(donors, len(genes)),
                            "gene_symbol": np.tile(genes, n),
                            "difference": diff.ravel(),
                            "tumor_cells": np.repeat(
                                groups.loc[ti, "cells"].to_numpy(), len(genes)
                            ),
                            "normal_cells": np.repeat(
                                groups.loc[ni, "cells"].to_numpy(), len(genes)
                            ),
                        }
                    )
                )
    pd.DataFrame(summaries).to_csv(OUT / "paired_celltype_summary.csv.gz", index=False)
    pd.concat(donor_rows, ignore_index=True).to_csv(
        OUT / "paired_donor_contrasts.csv.gz", index=False
    )
    # Separate paired-donor inventory: missing normal cells never count as zero expression.
    coverage = []
    for st, ss in chosen[chosen.included].groupby("study", observed=True):
        t = set(ss[ss.origin.eq("tumor_primary")].donor_id)
        n = set(ss[ss.origin.eq("normal_adjacent")].donor_id)
        coverage.append(
            {
                "study": st,
                "tumor_cells": int(ss.origin.eq("tumor_primary").sum()),
                "normal_cells": int(ss.origin.eq("normal_adjacent").sum()),
                "tumor_donors": len(t),
                "normal_donors": len(n),
                "paired_donors_before_celltype_minimum": len(t & n),
                "unpaired_tumor_donors": ";".join(sorted(t - n)),
                "unpaired_normal_donors": ";".join(sorted(n - t)),
            }
        )
    pd.DataFrame(coverage).to_csv(OUT / "cohort_coverage.csv", index=False)
    result = {
        "checks_passed": True,
        "genes": len(genes),
        "studies": len(coverage),
        "coverage": coverage,
        "kim_tumor_aggregates_match_stage16": True,
        "new_embedding_or_classifier_fit": False,
        "minimum_cells_per_donor_tissue_celltype": 5,
        "comparison": "Paired donor tumor minus distant/adjacent nonmalignant lung, same atlas cell type",
        "normal_reference": "Nonmalignant lung from cancer patients; not healthy-donor or systemic safety assessment",
        "analysis": "Post hoc descriptive; no significance gate or confirmatory claim; no inference for unmatched tumor-cell category",
        "kim_qc_failed_cells": int((~keep).sum()),
        "elapsed_seconds": time.time() - start,
        "python": sys.version,
        "dependencies": {
            p: importlib.metadata.version(p) for p in ["numpy", "pandas", "scipy", "h5py"]
        },
        "atlas_prior_verified_sha256": source_record["sha256"],
        "atlas_source_size_and_mtime_rechecked": True,
    }
    (OUT / "verification.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
