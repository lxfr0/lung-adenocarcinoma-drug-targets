"""
Author: Alexander Rahman
Purpose: Join public raw count tables to reference labels for the Song, Maroni and Yang cohorts.
Inputs: GSE117570/GSE171145 tar files, TISCH2 annotations, GSE136246 library files, Figshare labels, Zilionis barcodes and prepared Kim counts.
Outputs: Three prepared cohort H5ADs under data/raw/luad_multicohort_v1 and a Maroni–Zilionis overlap audit.
"""

import argparse
import gzip
import importlib
from pathlib import Path
import re
import tarfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


pipeline = importlib.import_module("44_luad_multicohort_benchmark")
RAW = pipeline.ROOT / "data/raw/luad_multicohort_v1"
ANNOTATION_MARKERS = {
    "T": "CD3D CD3E CD3G TRAC TRBC1 TRBC2 CD247 LCK CD2 CD7 TRAT1",
    "NK": "KLRD1 KLRF1 FCGR3A XCL1 XCL2 GNLY PRF1 KLRC1 KLRC2",
    "B_plasma": "CD19 MS4A1 CD79A CD79B CD22 PAX5 CD37 IGKC JCHAIN MZB1 SDC1",
    "Myeloid": "LST1 TYROBP FCER1G CSF1R LYZ C1QA C1QB C1QC CD68 FCN1 S100A9 CD14",
    "Stromal": "COL1A1 COL1A2 COL3A1 DCN LUM PDGFRA COL6A1 COL6A2 PDGFRB RGS5 ACTA2",
    "Endothelial": "PECAM1 VWF KDR CLDN5 FLT1 EMCN ESAM CDH5 ACKR1 PLVAP",
    "Mast": "TPSAB1 TPSB2 KIT MS4A2 CPA3 HPGDS HDC",
    "Epithelial": "EPCAM KRT8 KRT18 KRT19 KRT7 MUC1 SFTPA1 SFTPC SCGB1A1 AGER",
}


def sparse_table(binary, axis, columns=None, row_labels=None):
    """Read tab-delimited gzip data and keep only explicitly joined cells."""
    values, positions, offsets, labels = [], [], [0], []
    with gzip.GzipFile(fileobj=binary) as source:
        headers = source.readline().decode().rstrip().replace('"', "").split("\t")
        if headers[0] in {"", "gene", "barcode", "Gene"}:
            headers = headers[1:]
        for row in source:
            token, numeric = row.strip().split(b"\t", 1)
            key = token.decode().strip('"')
            if row_labels is not None and key not in row_labels:
                continue
            x = np.fromstring(numeric, sep="\t", dtype=np.int32)
            if len(x) != len(headers) or (x < 0).any():
                raise ValueError(f"Invalid count row for {key}")
            if columns is not None:
                x = x[columns]
            nonzero = np.flatnonzero(x)
            positions.append(nonzero.astype(np.int32))
            values.append(x[nonzero])
            labels.append(key)
            offsets.append(offsets[-1] + len(nonzero))
    width = len(headers) if columns is None else len(columns)
    x = sparse.csr_matrix(
        (np.concatenate(values), np.concatenate(positions), offsets), shape=(len(labels), width)
    )
    kept_headers = headers if columns is None else [headers[i] for i in columns]
    return (x.T.tocsr(), kept_headers, labels) if axis == "gene" else (x, labels, kept_headers)


def data_object(x, identifiers, genes, obs):
    ob = obs.loc[identifiers].copy()
    if not ob.index.is_unique or len(ob) != x.shape[0]:
        raise ValueError("Cell identifier alignment failed.")
    gene = pd.Index(genes)
    unique = ~gene.duplicated(keep=False)
    return ad.AnnData(X=x[:, unique], obs=ob, var=pd.DataFrame(index=gene[unique]))


def tisch_guo():
    metadata = pd.read_csv(
        RAW / "NSCLC_GSE117570_CellMetainfo_table.tsv", sep="\t", index_col="Cell"
    )
    combined = []
    with tarfile.open(RAW / "GSE117570_RAW.tar") as tar:
        for accession, donor in (("GSM3304007", "P1"), ("GSM3304011", "P3"), ("GSM3304013", "P4")):
            name = f"{donor}_Tumor"
            m = metadata.loc[metadata.Sample.eq(name)]
            member = next(x for x in tar.getmembers() if x.name.startswith(accession))
            with tar.extractfile(member) as fh:
                x, barcodes, genes = sparse_table(fh, "gene")
            ids = np.arange(len(barcodes))
            select = pd.Index([f"{name}_{i}" for i in ids])
            if (
                not set(m.index) <= set(select)
                or f"{name}_0" not in m.index
                or select[-1] not in m.index
            ):
                raise ValueError(f"Cannot verify TISCH index convention for {name}.")
            active = select.isin(m.index)
            ref = m.loc[select[active], "Celltype (major-lineage)"].copy()
            obs = pd.DataFrame(
                {"donor_id": donor, "sample": accession, "label": ref.to_numpy()},
                index=[f"{accession}:{v}" for v in np.asarray(barcodes)[active]],
            )
            batch = data_object(x[active], obs.index, genes, obs)
            # Guard the row-index join with independent lineage markers, which
            # were chosen before reading any candidate-gene expression.
            for label, markers in (
                ("T", ("CD3D", "CD3E")),
                ("B_plasma", ("MS4A1", "CD79A")),
                ("Myeloid", ("LST1", "TYROBP")),
            ):
                broad = obs.label.astype(str).map(
                    importlib.import_module("45_luad_microenvironment_recurrence").compartment
                )
                cell_type = broad.eq(label).to_numpy()
                cols = batch.var_names.get_indexer(markers)
                if cell_type.sum() >= 15 and (cols >= 0).all():
                    rates = (batch.X[:, cols] > 0).mean(axis=1)
                    detected = np.asarray(rates).ravel()
                    if detected[cell_type].mean() <= 1.5 * detected[~cell_type].mean():
                        raise ValueError(
                            f"TISCH indexed labels failed the {label} marker check: {name}."
                        )
            combined.append(batch)
    return ad.concat(combined, join="inner")


def maroni():
    labels = pd.read_csv(RAW / "figshare_metadata.csv", low_memory=False, index_col=0)
    labels = labels.loc[labels.Study.eq("GSE136246") & labels.Subtype.eq("adenocarcinoma")]
    zil = pd.read_csv(
        pipeline.ROOT / "data/raw/GSE127465/GSE127465_human_cell_metadata_54773x25.tsv.gz",
        sep="\t",
        low_memory=False,
    )
    zil_cells = {
        key: set(batch.Barcode) for key, batch in zil[zil.Tissue.eq("tumor")].groupby("Library")
    }
    identifiers = labels.index.to_series().str.split("_", n=2, expand=True)
    overlaps = []
    for library, block in identifiers.groupby(1):
        barcodes = set(block[2])
        best = max(
            (len(barcodes & other) / min(len(barcodes), len(other)), len(barcodes & other), key)
            for key, other in zil_cells.items()
        )
        overlaps.append(
            {
                "maroni_library": library,
                "maroni_donor": library.split(".")[0],
                "best_zilionis_library": best[2],
                "shared_barcodes": best[1],
                "overlap_fraction_of_smaller_library": best[0],
                "duplicate": best[0] >= 0.8,
            }
        )
    overlap = pd.DataFrame(overlaps)
    removed = set(overlap.loc[overlap.duplicate, "maroni_donor"])
    overlap["donor_excluded"] = overlap.maroni_donor.isin(removed)
    destination = pipeline.ROOT / "results/validation/luad_multicohort_v1"
    destination.mkdir(parents=True, exist_ok=True)
    overlap.to_csv(destination / "maroni_zilionis_library_overlap.csv", index=False)
    retained = overlap.loc[~overlap.donor_excluded, "maroni_library"]
    labels = labels.loc[identifiers[1].isin(retained)]
    combined = []
    for (sample, library), keys in identifiers.loc[labels.index].groupby([0, 1]):
        if sample == "GSM4043244":
            # The deposited library and the reference annotation share zero
            # barcodes. Its donor has a separate, verified tumor library.
            continue
        hits = labels.loc[keys.index]
        with (RAW / f"{sample}_{library}.counts.tsv.gz").open("rb") as opened:
            x, cells, genes = sparse_table(opened, "cell", row_labels=set(keys[2]))
        index = [f"{sample}_{library}_{barcode}" for barcode in cells]
        if len(set(index)) != len(hits):
            raise ValueError(f"Missing or duplicate barcode in {sample}.")
        obs = pd.DataFrame(
            {
                "donor_id": library.split(".")[0],
                "sample": sample,
                "label": hits.loc[index, "Cell_Cluster_level1"],
            },
            index=index,
        )
        combined.append(data_object(x, index, genes, obs))
    print(
        f"Removed {len(removed)} overlapping Maroni donors; retained {len(combined)} tumor libraries.",
        flush=True,
    )
    return ad.concat(combined, join="inner")


def marker_reference(query):
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import balanced_accuracy_score

    recurrence = importlib.import_module("45_luad_microenvironment_recurrence")
    reference = ad.read_h5ad(pipeline.OUT / "Kim_GSE131907/counts.h5ad")
    groups = reference.obs.cell_type_major.astype(str).map(recurrence.compartment)
    markers = sorted(set(" ".join(ANNOTATION_MARKERS.values()).split()))
    columns = [k for k in markers if k in reference.var_names and k in query.var_names]
    if len(columns) < 0.85 * len(markers):
        raise ValueError("Reference marker coverage is too low.")

    def features(value):
        total = np.asarray(value.X.sum(axis=1)).ravel()
        metric = value[:, columns].X.toarray()
        return np.log1p(metric * (10000 / np.maximum(total, 1))[:, None])

    eligible = groups.isin(ANNOTATION_MARKERS)
    y = groups[eligible]
    donor = reference.obs.donor_id[eligible]
    X = features(reference[eligible])
    model = LogisticRegression(class_weight="balanced", max_iter=600, random_state=42)
    fold = np.tile("", len(y)).astype(object)
    # Hold out whole Kim donors to characterize reference-label performance before labeling Yang.
    for key in donor.unique():
        held = donor.eq(key).to_numpy()
        model.fit(X[~held], y.iloc[np.flatnonzero(~held)])
        fold[held] = model.predict(X[held])
    model.fit(X, y)
    predicted = model.predict(features(query))
    print(
        f"Kim donor-held-out marker annotation balanced accuracy: {balanced_accuracy_score(y, fold):.3f}",
        flush=True,
    )
    query.obs["label"] = predicted
    query.uns["weak_label_reference"] = (
        "Fixed canonical marker classifier trained on Kim atlas labels. Communication genes omitted."
    )
    return query


def yang():
    combined = []
    with tarfile.open(RAW / "GSE171145_RAW.tar") as tar:
        for member in tar.getmembers():
            match = re.match(
                r"(GSM\d+)_([A-Z]+)(?:-T\d*)?\.counts\.tsv\.gz", Path(member.name).name
            )
            if match is None:
                continue
            sample, donor = match.groups()
            with tar.extractfile(member) as opened:
                x, cells, genes = sparse_table(opened, "gene")
            meta = pd.DataFrame(
                {"donor_id": donor, "sample": sample}, index=[f"{sample}:{cell}" for cell in cells]
            )
            combined.append(data_object(x, meta.index, genes, meta))
    data = ad.concat(combined, join="inner")
    if data.obs.donor_id.nunique() != 8 or data.obs["sample"].nunique() != 9:
        raise ValueError("Yang donor inventory is inconsistent with the original nine libraries.")
    return marker_reference(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=("guo", "maroni", "yang"))
    args = parser.parse_args()
    functions = {"guo": tisch_guo, "maroni": maroni, "yang": yang}
    data = functions[args.source]()
    print(
        args.source,
        data.shape,
        data.obs.donor_id.nunique(),
        data.obs.label.value_counts().to_dict(),
        flush=True,
    )
    out = RAW / f"{args.source}_prepared.h5ad"
    temporary = out.with_suffix(".tmp.h5ad")
    data.write_h5ad(temporary, compression="lzf")
    temporary.replace(out)
