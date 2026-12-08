"""
Author: Alexander Rahman
Purpose: Retrieve GSE161537 series data and prepare the 55 histology-confirmed LUAD patients for clinical modeling.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import urllib.request

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161537/"
SOURCE_PATHS = (
    "matrix/GSE161537_series_matrix.txt.gz",
    "suppl/GSE161537_nivobio_log2cpm.csv.gz",
)
FOCAL_GENES = ("CXCL12", "CXCR4", "APP", "CD74")
META_KEYS = {
    "patient id": "patient_id",
    "histology": "histology_code",
    "age": "age_years",
    "sex": "sex",
    "immunotherapy line": "ici_line_submitted",
    "best response on immunotherapy (recist)": "response",
    "os (month)": "os_time",
    "os (event)": "os_event",
    "pfs (month)": "pfs_time",
    "performance status": "performance_status",
    "stage": "stage_submitted",
    "hot score": "hot_score",
    "hot phenotype": "hot_phenotype",
}


def source_file(folder, relative):
    path = folder / relative.split("/")[-1]
    if not path.is_file():
        request = urllib.request.Request(
            GEO_FTP + relative, headers={"User-Agent": "LUAD research reproducibility"}
        )
        with urllib.request.urlopen(request, timeout=30) as response:
            payload = response.read()
        gzip.decompress(payload)
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_bytes(payload)
        temporary.replace(path)
    return path


def parse_geo_matrix(path):
    markers = {
        "!Sample_geo_accession": "sample_id",
        "!Sample_title": "geo_title",
        "!Sample_source_name_ch1": "specimen_source",
    }
    sample_fields = {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            key, *values = row
            if key in markers:
                sample_fields[markers[key]] = values
            if key == "!Sample_characteristics_ch1":
                entries = [value.partition(": ") for value in values]
                names = {field.casefold() for field, _, _ in entries}
                if len(names) != 1 or any(not separator for _, separator, _ in entries):
                    raise ValueError("Inconsistent GEO sample-characteristic row")
                if (name := META_KEYS.get(names.pop())) is not None:
                    sample_fields[name] = [value for _, _, value in entries]
    frame = pd.DataFrame(sample_fields)
    title_patient_id = frame["geo_title"].str.extract(r"patient number (\d+)$", expand=False)
    if not title_patient_id.equals(frame["patient_id"]):
        raise ValueError("GEO sample titles disagree with the annotated patient IDs")
    if frame["patient_id"].duplicated().any() or frame["sample_id"].duplicated().any():
        raise ValueError("The GEO sample/patient crosswalk is not one-to-one")
    if not frame["specimen_source"].str.contains("prior to treatment initiation", regex=False).all():
        raise ValueError("Found a sample without the expected pretreatment description")
    frame["pretreatment"] = True
    return frame


def parse_expression(path, expected_patient_ids):
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        table = handle.read()
    header = next(csv.reader(io.StringIO(table), delimiter=";"))
    if header[0] != "Patient_number" or len(header) != len(set(header)):
        raise ValueError("Unexpected or nonunique patient IDs in the expression header")
    if set(header[1:]) != set(expected_patient_ids):
        raise ValueError("The GEO expression and clinical patient IDs do not match")
    genes = pd.read_csv(io.StringIO(table), sep=";", decimal=",", index_col=0)
    if not genes.index.is_unique or not set(FOCAL_GENES).issubset(genes.index):
        raise ValueError("Missing focal genes or duplicated rows in the targeted panel")
    if not np.isfinite(genes.to_numpy(dtype=float)).all():
        raise ValueError("The submitted expression matrix contains missing or invalid values")
    return genes.T


def luad_clinical(samples):
    luad = samples.loc[samples["histology_code"].eq("AD")].copy()
    luad["histology"] = "lung adenocarcinoma"
    for key in ("age_years", "ici_line_submitted", "os_time", "os_event", "pfs_time",
                "performance_status", "hot_score"):
        luad[key] = pd.to_numeric(luad[key], errors="raise")
    if not luad["os_event"].isin([0, 1]).all():
        raise ValueError("Unexpected OS event coding")
    luad["response"] = luad["response"].replace("NA", None)
    response = luad["response"].map({"CR": 1, "PR": 1, "SD": 0, "PD": 0})
    if not response.notna().equals(luad["response"].notna()):
        raise ValueError("Unexpected RECIST category")
    luad["objective_response"] = response.astype("Int64")
    for field in ("os_time", "pfs_time"):
        if luad[field].lt(0).any():
            raise ValueError(f"Negative duration in {field}")
    luad["pfs_event"] = pd.Series(pd.NA, index=luad.index, dtype="Int64")
    return luad[
        [
            "sample_id", "patient_id", "geo_title", "histology", "histology_code",
            "pretreatment", "age_years", "sex", "performance_status", "stage_submitted",
            "ici_line_submitted", "response", "objective_response", "os_time", "os_event",
            "pfs_time", "pfs_event", "hot_score", "hot_phenotype",
        ]
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data/clinical/GSE161537")
    args = parser.parse_args()
    folder = args.data_dir
    folder.mkdir(parents=True, exist_ok=True)
    matrix_path, expression_path = (source_file(folder, source) for source in SOURCE_PATHS)
    samples = parse_geo_matrix(matrix_path)
    expression = parse_expression(expression_path, samples["patient_id"])
    clinical = luad_clinical(samples)
    luad_expression = expression.loc[clinical["patient_id"]].copy()
    luad_expression.index = pd.Index(clinical["sample_id"], name="sample_id")
    luad_expression.to_csv(
        folder / "expression.csv.gz", compression={"method": "gzip", "mtime": 0}
    )
    clinical.to_csv(folder / "clinical.csv", index=False)
    samples[["sample_id", "patient_id", "geo_title", "histology_code"]].to_csv(
        folder / "sample_mapping.csv", index=False
    )
    manifest = {
        "accession": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161537",
        "treatment": "Anti-PD-1/PD-L1 in advanced NSCLC with pretreatment archival or biopsy tissue",
        "assay": "HTG EdgeSeq Oncology Biomarker Panel, submitted log2 CPM",
        "selection": "GEO histology AD. Adenosquamous, squamous, other and unspecified histology excluded.",
        "sample_id_join": "Expression Patient_number to GEO patient id, separately confirmed against GEO sample title.",
        "expression_unit": "Source log2 CPM; European decimal commas parsed on import.",
        "expression_sample_count_in_source": len(samples),
        "luad_external_validation_sample_count": len(clinical),
        "targets": expression.shape[1],
        "focal_genes_present": list(FOCAL_GENES),
        "recist_categories": clinical["response"].fillna("missing").value_counts().to_dict(),
        "objective_response_definition": "CR or PR = 1; SD or PD = 0; unavailable stays missing.",
        "os_definition": "Months and event as submitted; 1 = death, 0 = censored.",
        "os_events": int(clinical["os_event"].sum()),
        "pfs_definition": "Months as submitted. GEO contains no PFS event/censoring field.",
        "other_clinical_fields": "Stage and immunotherapy line preserved as submitted, including line code 0.",
        "sources": {
            path.name: {
                "url": GEO_FTP + relative,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
            for path, relative in zip((matrix_path, expression_path), SOURCE_PATHS)
        },
    }
    (folder / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
