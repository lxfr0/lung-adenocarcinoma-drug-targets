"""
Author: Alexander Rahman
Purpose: Read relevant members of the SU2C-MARK source archive and prepare the lung adenocarcinoma subset.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
import urllib.request
import zlib

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


ARCHIVE_URL = "https://zenodo.org/records/7849582/files/Source%20Data%202.zip?download=1"
ARCHIVE_NAME = "Source Data 2.zip"
ARCHIVE_SIZE = 1_085_727_880
ARCHIVE_MD5 = "7c4ae5d3d0405b92cc77a7b88cd04506"
RECORD_DOI = "10.5281/zenodo.7849582"
TPM_MEMBER = "Source Data/RNA/SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct"
CLINICAL_MEMBER = "Source Data/Clinical/Table_S1_Clinical_Annotations.xlsx"
USER_AGENT = "SU2C-MARK-public-preparation/1.0"


def _request(url: str, start: int | None = None, end: int | None = None) -> bytes:
    headers = {"User-Agent": USER_AGENT}
    if start is not None:
        headers["Range"] = f"bytes={start}-{'' if end is None else end}"
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=180) as response:
        data = response.read()
        if start is not None and response.status != 206:
            raise RuntimeError(f"Server ignored byte range {start}-{end}; status={response.status}")
    if start is not None and end is not None and len(data) != end - start + 1:
        raise RuntimeError(f"Short byte-range response: expected {end - start + 1}, got {len(data)}")
    return data


def _archive_length(url: str) -> int:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="HEAD")
    with urllib.request.urlopen(request, timeout=180) as response:
        return int(response.headers["Content-Length"])


def _zip_index(url: str, archive_size: int) -> dict[str, dict]:
    tail_size = min(65_536, archive_size)
    tail_start = archive_size - tail_size
    tail = _request(url, tail_start, archive_size - 1)
    signature = b"PK\x05\x06"
    eocd = tail.rfind(signature)
    if eocd < 0:
        raise RuntimeError("ZIP end-of-central-directory record not found")
    _, disk, central_disk, disk_entries, entries, central_size, central_offset, comment = struct.unpack_from(
        "<4s4H2LH", tail, eocd
    )
    if disk or central_disk or disk_entries != entries or comment:
        raise RuntimeError("Unsupported multi-disk or commented ZIP archive")
    relative = central_offset - tail_start
    if relative >= 0 and relative + central_size <= len(tail):
        central = tail[relative:relative + central_size]
    else:
        central = _request(url, central_offset, central_offset + central_size - 1)

    index: dict[str, dict] = {}
    cursor = 0
    header_format = "<4s6H3L5H2L"
    while cursor < len(central):
        header = struct.unpack_from(header_format, central, cursor)
        if header[0] != b"PK\x01\x02":
            raise RuntimeError(f"Invalid central-directory signature at byte {cursor}")
        name_length, extra_length, comment_length = header[10:13]
        name_start = cursor + 46
        name = central[name_start:name_start + name_length].decode("utf-8")
        index[name] = {
            "flags": header[3],
            "method": header[4],
            "crc32": header[7],
            "compressed_size": header[8],
            "uncompressed_size": header[9],
            "local_offset": header[16],
        }
        cursor += 46 + name_length + extra_length + comment_length
    if len(index) != entries:
        raise RuntimeError(f"Parsed {len(index)} ZIP members, expected {entries}")
    return index


def _zip_member(url: str, entry: dict) -> bytes:
    offset = int(entry["local_offset"])
    local = _request(url, offset, offset + 29)
    header = struct.unpack("<4s5H3L2H", local)
    if header[0] != b"PK\x03\x04":
        raise RuntimeError(f"Invalid local ZIP header at byte {offset}")
    name_length, extra_length = header[-2:]
    data_start = offset + 30 + name_length + extra_length
    compressed_size = int(entry["compressed_size"])
    compressed = _request(url, data_start, data_start + compressed_size - 1)
    if entry["method"] == 0:
        payload = compressed
    elif entry["method"] == 8:
        payload = zlib.decompress(compressed, -15)
    else:
        raise RuntimeError(f"Unsupported ZIP compression method {entry['method']}")
    if len(payload) != entry["uncompressed_size"]:
        raise RuntimeError("ZIP member uncompressed-size mismatch")
    if (zlib.crc32(payload) & 0xFFFFFFFF) != entry["crc32"]:
        raise RuntimeError("ZIP member CRC mismatch")
    return payload


def _read_tpm(gct_bytes: bytes) -> pd.DataFrame:
    lines = gct_bytes.splitlines()
    if len(lines) < 4 or not lines[0].startswith(b"#1.2"):
        raise ValueError("Unexpected GCT header")
    dimensions = lines[1].decode().split("\t")[:2]
    expected_rows, expected_columns = map(int, dimensions)
    tpm = pd.read_csv(io.BytesIO(b"\n".join(lines[2:])), sep="\t", low_memory=False)
    # This released GCT declares 155 columns while padding each header line
    # with empty tab fields.  The populated table has two row annotations plus
    # the 152 published RNA samples.  Validate those substantive dimensions.
    if len(tpm) != expected_rows or len(tpm.columns[2:]) != 152:
        raise ValueError(
            f"Unexpected GCT dimensions: observed={tpm.shape}, declared=({expected_rows}, {expected_columns})"
        )
    sample_columns = list(tpm.columns[2:])
    values = tpm[sample_columns].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(values.to_numpy()).all() or (values.to_numpy() < 0).any():
        raise ValueError("TPM matrix contains invalid values")
    symbols = tpm["Description"].astype("string").str.strip()
    valid = symbols.notna() & symbols.ne("") & symbols.ne("na")
    values.index = symbols
    # The file is gene-level but a small number of descriptions repeat.  TPM
    # values are summed before transformation so each symbol has one feature.
    by_symbol = values.loc[valid.to_numpy()].groupby(level=0, sort=True).sum()
    expression = np.log2(by_symbol + 1.0).T.astype(np.float32)
    expression.index.name = "sample_id"
    return expression


def _read_clinical(workbook_bytes: bytes) -> pd.DataFrame:
    raw = pd.read_excel(io.BytesIO(workbook_bytes), sheet_name="Table_S1_Clinical_Annotations", header=2)
    published = raw.loc[raw["RNA_All"].eq(1)].copy()
    if len(published) != 152:
        raise ValueError(f"Expected 152 published RNA-cohort rows, found {len(published)}")
    response = published["Harmonized_Confirmed_BOR"].map(
        {"CR": "Responder", "PR": "Responder", "SD": "Nonresponder", "PD": "Nonresponder"}
    )
    clinical = pd.DataFrame({
        "sample_id": published["Harmonized_SU2C_RNA_Tumor_Sample_ID_v2"].astype(str),
        "response": response,
        "os_time": pd.to_numeric(published["Harmonized_OS_Days"], errors="coerce"),
        "os_event": pd.to_numeric(published["Harmonized_OS_Event"], errors="coerce").astype("Int64"),
        "pfs_time": pd.to_numeric(published["Harmonized_PFS_Days"], errors="coerce"),
        "pfs_event": pd.to_numeric(published["Harmonized_PFS_Event"], errors="coerce").astype("Int64"),
        "histology": published["Histology_Harmonized"],
        "participant_id": published["Harmonized_SU2C_Participant_ID_v2"],
        "best_overall_response": published["Harmonized_Confirmed_BOR"],
        "rna_qc": published["Pre-treatment_RNA_Sample_QC"],
        "institution": published["Institution"],
        "agent_category": published["Agent_PD1_Category"],
    })
    clinical["published_rna_cohort"] = True
    clinical["luad_primary"] = clinical["histology"].eq("Adeno")
    clinical["qc_keep_sensitivity"] = clinical["rna_qc"].eq("Keep")
    if clinical["sample_id"].duplicated().any() or clinical["sample_id"].isna().any():
        raise ValueError("Clinical RNA sample IDs are missing or duplicated")
    return clinical


def _write_expression(frame: pd.DataFrame, path: Path) -> None:
    output = frame.reset_index()
    output.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=ROOT / "data/clinical/SU2C_MARK")
    parser.add_argument("--archive-url", default=ARCHIVE_URL)
    options = parser.parse_args()
    archive_size = _archive_length(options.archive_url)
    if options.archive_url == ARCHIVE_URL and archive_size != ARCHIVE_SIZE:
        raise RuntimeError(f"Pinned archive size changed: {archive_size} != {ARCHIVE_SIZE}")
    index = _zip_index(options.archive_url, archive_size)
    missing = {TPM_MEMBER, CLINICAL_MEMBER}.difference(index)
    if missing:
        raise RuntimeError(f"Missing required public archive members: {sorted(missing)}")
    tpm_bytes = _zip_member(options.archive_url, index[TPM_MEMBER])
    clinical_bytes = _zip_member(options.archive_url, index[CLINICAL_MEMBER])

    expression = _read_tpm(tpm_bytes)
    clinical = _read_clinical(clinical_bytes)
    if set(expression.index) != set(clinical["sample_id"]):
        raise ValueError(
            "TPM/clinical linkage mismatch: "
            f"expression-only={sorted(set(expression.index) - set(clinical['sample_id']))}, "
            f"clinical-only={sorted(set(clinical['sample_id']) - set(expression.index))}"
        )
    clinical = clinical.set_index("sample_id").loc[expression.index].reset_index()
    focal = {"CXCL12", "CXCR4", "APP", "CD74"}
    if not focal.issubset(expression.columns):
        raise ValueError(f"Focal genes absent after symbol harmonization: {sorted(focal - set(expression.columns))}")

    luad_ids = clinical.loc[clinical["luad_primary"], "sample_id"]
    expression_luad = expression.loc[luad_ids]
    clinical_luad = clinical.loc[clinical["luad_primary"]].copy()
    options.outdir.mkdir(parents=True, exist_ok=True)
    raw_dir = options.outdir / "raw"
    raw_dir.mkdir(exist_ok=True)
    (raw_dir / "SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct.gz").write_bytes(gzip.compress(tpm_bytes, mtime=0))
    (raw_dir / "Table_S1_Clinical_Annotations.xlsx").write_bytes(clinical_bytes)

    _write_expression(expression, options.outdir / "expression.csv.gz")
    clinical.to_csv(options.outdir / "clinical.csv", index=False)
    _write_expression(expression_luad, options.outdir / "expression_luad.csv.gz")
    clinical_luad.to_csv(options.outdir / "clinical_luad.csv", index=False)

    manifest = {
        "source": {
            "doi": RECORD_DOI,
            "record_url": "https://zenodo.org/records/7849582",
            "archive_url": options.archive_url,
            "archive_name": ARCHIVE_NAME,
            "archive_size_bytes": archive_size,
            "archive_md5_from_zenodo": ARCHIVE_MD5,
            "license": "CC BY 4.0",
            "members": {
                TPM_MEMBER: {
                    "uncompressed_bytes": len(tpm_bytes),
                    "sha256": hashlib.sha256(tpm_bytes).hexdigest(),
                },
                CLINICAL_MEMBER: {
                    "uncompressed_bytes": len(clinical_bytes),
                    "sha256": hashlib.sha256(clinical_bytes).hexdigest(),
                },
            },
        },
        "processing": {
            "expression": "Gene-symbol TPM values; duplicate symbols summed; transformed as log2(TPM + 1)",
            "time_unit": "days",
            "response": "Responder=CR/PR; Nonresponder=SD/PD; NE/missing retained as missing",
            "primary_inclusion": "Table S1 RNA_All == 1 (published 152-sample RNA cohort)",
            "luad_subset": "Histology_Harmonized == Adeno; no missing/Other case was recoded",
            "qc_sensitivity": "Pre-treatment_RNA_Sample_QC == Keep; Flag retained in primary data",
            "outcome_modeling": "None",
        },
        "coverage": {
            "all_rna_samples": int(len(clinical)),
            "luad_samples": int(len(clinical_luad)),
            "qc_keep_all": int(clinical["qc_keep_sensitivity"].sum()),
            "qc_flag_all": int((~clinical["qc_keep_sensitivity"]).sum()),
            "qc_keep_luad": int(clinical_luad["qc_keep_sensitivity"].sum()),
            "response_available_all": int(clinical["response"].notna().sum()),
            "response_available_luad": int(clinical_luad["response"].notna().sum()),
            "pfs_available_luad": int(clinical_luad["pfs_time"].notna().sum()),
            "os_available_luad": int(clinical_luad["os_time"].notna().sum()),
            "genes": int(expression.shape[1]),
            "focal_genes": sorted(focal),
        },
    }
    (options.outdir / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"Prepared {len(clinical)} published RNA samples ({len(clinical_luad)} exact Adeno/LUAD) "
        f"and {expression.shape[1]:,} gene symbols in {options.outdir}"
    )


if __name__ == "__main__":
    main()
