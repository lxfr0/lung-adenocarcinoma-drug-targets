"""Download only the required cell-level members of the public 10x LUAD ZIP.

Author: Alexander Rahman
Purpose: Retrieve the three documented archive members needed for the 10x
Xenium contribution to the spatial proximity analysis.
"""

import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import zipfile


DATASET = "Xenium_Prime_Human_Lung_Cancer_FFPE"
ORIGIN = "https://s3-us-west-2.amazonaws.com/10x.files/samples/xenium/3.0.0"
URL = f"{ORIGIN}/{DATASET}/{DATASET}_outs.zip"
SIZE = 22_618_312_339
CHUNK = 2 * 1024 * 1024
PACKAGE = Path(__file__).resolve().parents[1]
OUTPUT = PACKAGE / "data/spatial/10x_luad_prime/raw"
MEMBERS = {"cell_feature_matrix.h5", "cells.parquet", "gene_panel.json"}


class RemoteArchive(io.RawIOBase):
    def __init__(self):
        self.offset = 0
        self.cached_start = -1
        self.cached = b""

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.offset

    def seek(self, offset, whence=0):
        result = {0: 0, 1: self.offset, 2: SIZE}[whence] + offset
        if result < 0:
            raise OSError("Cannot seek before the start of the archive")
        self.offset = result
        return result

    def read(self, size=-1):
        available = max(SIZE - self.offset, 0)
        remaining = min(available, size) if size >= 0 else available
        result = bytearray()
        while remaining:
            start = (self.offset // CHUNK) * CHUNK
            if start != self.cached_start:
                end = min(start + CHUNK, SIZE) - 1
                data = subprocess.check_output([
                    "curl.exe", "-fsS", "--retry", "2", "--max-time", "25", "--max-filesize", str(CHUNK),
                    "--range", f"{start}-{end}", URL,
                ])
                if len(data) != end - start + 1:
                    raise OSError("Unexpected byte range length from 10x")
                self.cached_start, self.cached = start, data
            rel = self.offset - start
            count = min(remaining, len(self.cached) - rel)
            result.extend(self.cached[rel:rel + count])
            self.offset += count
            remaining -= count
        return bytes(result)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    metadata = []
    with zipfile.ZipFile(RemoteArchive()) as archive:
        names = {PurePosixPath(n).name: n for n in archive.namelist() if PurePosixPath(n).name in MEMBERS}
        if names.keys() != MEMBERS:
            raise ValueError(f"Unavailable archive members: {MEMBERS - names.keys()}")
        for name, inside in sorted(names.items()):
            target = OUTPUT / name
            expected = archive.getinfo(inside).file_size
            print(f"Fetching {name}, {expected} bytes", flush=True)
            if not target.is_file():
                pending = target.with_suffix(target.suffix + ".s3-part")
                with archive.open(inside) as source, pending.open("wb") as dest:
                    shutil.copyfileobj(source, dest, 1024 * 1024)
                pending.replace(target)
            if target.stat().st_size != expected:
                raise OSError(f"Archive member length mismatch for {target}")
            with target.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            metadata.append({"filename": name, "member": inside, "bytes": expected, "sha256": digest})
    (OUTPUT / "manifest.json").write_text(json.dumps({"url": URL, "members": metadata}, indent=2) + "\n")


if __name__ == "__main__":
    main()
