"""
Author: Alexander Rahman
Purpose: Retrieve the public source files for CellPhoneDB and the five external cohorts outside LuCA.
Inputs: configs/validation_downloads.json, the listed public repositories and the TISCH2 annotation TSV.
Outputs: Hash-verified source files in data/raw and data/external, ready for stages 37, 43, 44 and 46.
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "configs/validation_downloads.json"


def url_for(asset):
    if "url" in asset:
        return asset["url"]
    # Find the metadata item by its published title in the reannotation collection.
    api = "https://api.figshare.com/v2"
    with urlopen(f"{api}/collections/{asset['figshare_collection']}/articles?page_size=100", timeout=60) as response:
        articles = json.load(response)
    metadata = [item for item in articles if item["title"].strip().casefold() == "metadata"]
    if len(metadata) != 1:
        raise ValueError("Cannot identify the Metadata item in the published Figshare collection")
    with urlopen(f"{api}/articles/{metadata[0]['id']}", timeout=60) as response:
        files = json.load(response)["files"]
    matches = [file for file in files if file["size"] == asset["bytes"]]
    if len(matches) != 1:
        raise ValueError(f"Cannot identify the archived metadata CSV for {asset['path']}")
    return matches[0]["downloadUrl"]


def verify(path, asset):
    if path.stat().st_size != asset["bytes"]:
        raise ValueError(f"Size mismatch for {path}")
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != asset["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {path}")


def obtain(asset, check_only):
    path = ROOT / asset["path"]
    if path.is_file():
        verify(path, asset)
        return
    if "manual" in asset:
        raise FileNotFoundError(
            f"Download NSCLC_GSE117570 cell metadata from {asset['manual']} "
            f"and save the TSV as {asset['path']}"
        )
    if check_only:
        raise FileNotFoundError(f"Missing {asset['path']}")
    path.parent.mkdir(parents=True, exist_ok=True)
    request = Request(url_for(asset), headers={"User-Agent": "LUAD-study-data/1.0"})
    # Publish only a complete file. A failed transfer leaves earlier valid inputs usable.
    with NamedTemporaryFile(dir=path.parent, suffix=".part", delete=False) as staged:
        partial = Path(staged.name)
    try:
        with urlopen(request, timeout=120) as response, partial.open("wb") as output:
            while block := response.read(1024 * 1024):
                output.write(block)
        verify(partial, asset)
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def main():
    assets = json.loads(MANIFEST.read_text(encoding="utf-8"))
    groups = sorted({asset["group"] for asset in assets})
    parser = argparse.ArgumentParser(description="Retrieve or verify source files for cohort validation.")
    parser.add_argument("group", nargs="?", default="all", choices=["all", *groups])
    parser.add_argument("--check-only", action="store_true", help="Verify local files without downloading.")
    args = parser.parse_args()
    failures = []
    for asset in assets:
        if args.group in ("all", asset["group"]):
            try:
                obtain(asset, args.check_only)
                print(f"Verified {asset['path']}", flush=True)
            except (OSError, ValueError) as error:
                failures.append(f"{asset['path']}: {error}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
