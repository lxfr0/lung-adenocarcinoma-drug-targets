"""
Author: Alexander Rahman
Purpose: Locate command-line docking tools and summarize the structural outputs.
Inputs: Tool names or overrides, protocol summary rows and generated output paths.
Outputs: Resolved executables, a human-readable summary and a SHA-256 artifact manifest.
"""

import csv
import hashlib
import os
from pathlib import Path
import shutil


def executable(name, configured=None):
    """Accept an explicit executable path or a program on the search path."""
    variable = {"vina": "VINA_EXE", "autogrid4": "AUTOGRID_EXE"}[name]
    setting = os.environ.get(variable) or configured or name
    resolved = shutil.which(str(setting))
    if not resolved:
        raise FileNotFoundError(f"Install {name} or set {variable} to its executable path.")
    return Path(resolved).resolve()


def autogrid_source():
    """Locate the published parameter table and reference maps from AutoGrid 4.2.9."""
    setting = os.environ.get("AUTOGRID_SOURCE")
    if not setting:
        raise ValueError("Set AUTOGRID_SOURCE to the AutoGrid v4.2.9 source directory.")
    source = Path(setting).expanduser().resolve()
    if not (source / "ad4_shared/AD4.1_bound.dat").is_file():
        raise FileNotFoundError(f"Missing AutoGrid bound-state parameters under {source}.")
    return source


def input_key(path, root):
    """Use relative project inputs and keep external executables resolvable during audits."""
    return str(path.relative_to(root)) if path.is_relative_to(root) else str(path)


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def summarize(folder, title, rows, fields):
    # Read all values from the user's run. Keep numeric precision in the source tables.
    lines = [
        f"# {title}",
        "",
        "| " + " | ".join(fields) + " |",
        "| " + " | ".join("---" for _ in fields) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(str(row[field]) for field in fields) + " |")
    (folder / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Check the same set of artifacts before and after later structural experiments.
    root = Path(__file__).resolve().parents[1]
    manifest = folder / "artifact_manifest.csv"
    with manifest.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["path", "bytes", "sha256"])
        writer.writeheader()
        for path in sorted(folder.rglob("*")):
            if path.is_file() and path != manifest:
                with path.open("rb") as data:
                    digest = hashlib.file_digest(data, "sha256").hexdigest()
                writer.writerow(
                    {
                        "path": path.relative_to(root).as_posix(),
                        "bytes": path.stat().st_size,
                        "sha256": digest,
                    }
                )
