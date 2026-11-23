"""
Author: Alexander Rahman
Purpose: Download and verify the GSE131907 count matrix used for Kim discovery.
Inputs: The original gzipped count matrix from NCBI GEO, or its existing local copy.
Outputs: The verified matrix and download_manifest.json under data/raw/GSE131907.
"""

import gzip
import hashlib
import json
from pathlib import Path
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
NAME = "GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/suppl/" + NAME
EXPECTED_SHA256 = "b44a9c6635d0b59ec66b5eb6b40b40e7292c3a75aaf8afc4f933eb0550a26372"
BUFFER = 8 * 1024 * 1024


def verify(path):
    """Require the exact archived bytes and read through the gzip trailer."""
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError(f"Unexpected SHA-256 for {NAME}: {digest}")
    with gzip.open(path, "rb") as stream:
        if b"\t" not in stream.readline():
            raise ValueError("Expected a tab-delimited gene count matrix")
        while stream.read(BUFFER):
            pass
    return {"url": URL, "bytes": path.stat().st_size, "sha256": digest, "gzip_crc_verified": True}


def main():
    folder = ROOT / "data/raw/GSE131907"
    folder.mkdir(parents=True, exist_ok=True)
    output = folder / NAME
    if output.exists():
        manifest = verify(output)
    else:
        # Keep partial network transfers away from the pathname read by stage 05.
        with tempfile.TemporaryDirectory(dir=folder) as work:
            incoming = Path(work) / NAME
            with urlopen(URL, timeout=120) as response, incoming.open("wb") as stream:
                while block := response.read(BUFFER):
                    stream.write(block)
            manifest = verify(incoming)
            incoming.replace(output)
    (folder / "download_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Verified {output.relative_to(ROOT)} ({manifest['bytes']:,} bytes)")


if __name__ == "__main__":
    main()
