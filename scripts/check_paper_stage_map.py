#!/usr/bin/env python3
"""Validate and display the reviewer-facing paper-stage map.

Author: Alexander Rahman
Purpose: Confirm that every numbered analysis script belongs to exactly one
paper-stage group, shared uses are declared consistently, and linked guides
and optional result artifacts are present.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = REPOSITORY_ROOT / "workflows" / "paper_stages.json"
NUMBERED_SCRIPT = re.compile(r"^\d+[a-z]?_.+\.py$")


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Validate and display the four paper-stage code groups."
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help="Path to the paper-stage JSON manifest.",
    )
    parser.add_argument(
        "--stage",
        type=int,
        choices=(1, 2, 3, 4),
        help="Display one paper stage after validating the complete map.",
    )
    parser.add_argument(
        "--check-outputs",
        action="store_true",
        help="Also require every primary output listed in the manifest.",
    )
    return parser.parse_args()


def load_manifest(path: Path) -> dict[str, Any]:
    """Load the JSON manifest or raise a readable validation error."""
    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except FileNotFoundError as exc:
        raise ValueError(f"Manifest not found: {path}") from exc
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"Invalid JSON in {path}: line {exc.lineno}, column {exc.colno}: {exc.msg}"
        ) from exc
    if not isinstance(data, dict):
        raise ValueError("Manifest root must be a JSON object.")
    return data


def resolve_repository_path(relative_path: str) -> Path:
    """Resolve a manifest path and reject paths outside the repository."""
    candidate = (REPOSITORY_ROOT / relative_path).resolve()
    try:
        candidate.relative_to(REPOSITORY_ROOT.resolve())
    except ValueError as exc:
        raise ValueError(f"Path escapes repository root: {relative_path}") from exc
    return candidate


def validate_manifest(
    manifest: dict[str, Any], check_outputs: bool
) -> tuple[list[str], dict[int, dict[str, Any]], int]:
    """Return validation errors, indexed stages and shared-reference count."""
    errors: list[str] = []
    stages_raw = manifest.get("stages")
    if manifest.get("schema_version") != 1:
        errors.append("schema_version must be 1")
    if manifest.get("ordering") != "paper_evidence":
        errors.append("ordering must be 'paper_evidence'")
    if manifest.get("script_numbering") != "development_chronology":
        errors.append("script_numbering must be 'development_chronology'")
    if not isinstance(stages_raw, list):
        return errors + ["stages must be a list"], {}, 0

    stages: dict[int, dict[str, Any]] = {}
    primary_owners: dict[str, list[int]] = defaultdict(list)
    owner_entries: dict[tuple[int, str], dict[str, Any]] = {}
    shared_references: list[tuple[int, dict[str, Any]]] = []

    for stage in stages_raw:
        if not isinstance(stage, dict):
            errors.append("every stage must be an object")
            continue
        stage_id = stage.get("id")
        if not isinstance(stage_id, int):
            errors.append(f"stage has invalid id: {stage_id!r}")
            continue
        if stage_id in stages:
            errors.append(f"duplicate stage id: {stage_id}")
            continue
        stages[stage_id] = stage

        guide = stage.get("guide")
        if not isinstance(guide, str) or not guide:
            errors.append(f"stage {stage_id}: guide must be a nonempty path")
        else:
            try:
                guide_path = resolve_repository_path(guide)
                if not guide_path.is_file():
                    errors.append(f"stage {stage_id}: guide not found: {guide}")
            except ValueError as exc:
                errors.append(f"stage {stage_id}: {exc}")

        entry_points = stage.get("analysis_entry_points", [])
        if not isinstance(entry_points, list):
            errors.append(f"stage {stage_id}: analysis_entry_points must be a list")
            entry_points = []
        for path in entry_points:
            if not isinstance(path, str):
                errors.append(f"stage {stage_id}: analysis entry point must be a path")
                continue
            try:
                if not resolve_repository_path(path).is_file():
                    errors.append(f"stage {stage_id}: analysis entry point not found: {path}")
            except ValueError as exc:
                errors.append(f"stage {stage_id}: {exc}")

        script_entries = stage.get("scripts", [])
        if not isinstance(script_entries, list):
            errors.append(f"stage {stage_id}: scripts must be a list")
            script_entries = []
        seen_in_stage: set[str] = set()
        for entry in script_entries:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                errors.append(f"stage {stage_id}: every script needs a path")
                continue
            path = entry["path"]
            if path in seen_in_stage:
                errors.append(f"stage {stage_id}: duplicate script entry: {path}")
            seen_in_stage.add(path)
            primary_owners[path].append(stage_id)
            owner_entries[(stage_id, path)] = entry
            try:
                script_path = resolve_repository_path(path)
                if not script_path.is_file():
                    errors.append(f"stage {stage_id}: script not found: {path}")
            except ValueError as exc:
                errors.append(f"stage {stage_id}: {exc}")

        shared_entries = stage.get("shared_scripts", [])
        if not isinstance(shared_entries, list):
            errors.append(f"stage {stage_id}: shared_scripts must be a list")
            shared_entries = []
        for entry in shared_entries:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                errors.append(f"stage {stage_id}: every shared script needs a path")
                continue
            shared_references.append((stage_id, entry))

        outputs = stage.get("primary_outputs", [])
        if not isinstance(outputs, list):
            errors.append(f"stage {stage_id}: primary_outputs must be a list")
            outputs = []
        if check_outputs:
            for output in outputs:
                if not isinstance(output, dict) or not isinstance(output.get("path"), str):
                    errors.append(f"stage {stage_id}: every primary output needs a path")
                    continue
                try:
                    output_path = resolve_repository_path(output["path"])
                    if not output_path.exists():
                        errors.append(
                            f"stage {stage_id}: primary output not found: {output['path']}"
                        )
                except ValueError as exc:
                    errors.append(f"stage {stage_id}: {exc}")

    expected_ids = {1, 2, 3, 4}
    if set(stages) != expected_ids:
        errors.append(
            "stage ids must be exactly 1, 2, 3 and 4; "
            f"found {sorted(stages)}"
        )

    duplicate_owners = {
        path: owners for path, owners in primary_owners.items() if len(owners) != 1
    }
    for path, owners in sorted(duplicate_owners.items()):
        errors.append(f"script must have one primary owner: {path} -> {owners}")

    disk_scripts = {
        f"scripts/{path.name}"
        for path in (REPOSITORY_ROOT / "scripts").glob("*.py")
        if NUMBERED_SCRIPT.fullmatch(path.name)
    }
    manifest_scripts = set(primary_owners)
    for path in sorted(disk_scripts - manifest_scripts):
        errors.append(f"numbered script is not assigned: {path}")
    for path in sorted(manifest_scripts - disk_scripts):
        errors.append(f"manifest entry is not a numbered script on disk: {path}")

    for sharing_stage, reference in shared_references:
        path = reference["path"]
        owner = reference.get("owned_by")
        if owner not in stages:
            errors.append(
                f"stage {sharing_stage}: shared script {path} has invalid owner {owner!r}"
            )
            continue
        if primary_owners.get(path) != [owner]:
            errors.append(
                f"stage {sharing_stage}: shared script {path} is not owned by stage {owner}"
            )
            continue
        owner_entry = owner_entries.get((owner, path), {})
        if sharing_stage not in owner_entry.get("shared_with", []):
            errors.append(
                f"stage {sharing_stage}: owner entry for {path} does not declare shared_with"
            )

    declared_shared = {
        (owner, sharing_stage, path)
        for sharing_stage, reference in shared_references
        for owner, path in [(reference.get("owned_by"), reference.get("path"))]
    }
    for (owner, path), entry in owner_entries.items():
        for sharing_stage in entry.get("shared_with", []):
            if (owner, sharing_stage, path) not in declared_shared:
                errors.append(
                    f"stage {owner}: {path} declares stage {sharing_stage} without a reciprocal shared_scripts entry"
                )

    return errors, stages, len(shared_references)


def print_stage(stage: dict[str, Any]) -> None:
    """Print a compact human-readable stage summary."""
    stage_id = stage["id"]
    print(f"\nStage {stage_id}: {stage['title']}")
    print(f"  Guide: {stage['guide']}")
    if stage.get("paper_items"):
        print(f"  Manuscript items: {'; '.join(stage['paper_items'])}")
    if stage.get("analysis_entry_points"):
        print("  Current analysis entry points:")
        for path in stage["analysis_entry_points"]:
            print(f"    - {path}")
    print("  Numbered scripts:")
    for entry in stage.get("scripts", []):
        suffix = ""
        if entry.get("shared_with"):
            joined = ", ".join(str(value) for value in entry["shared_with"])
            suffix = f" [shared with Stage {joined}]"
        print(f"    - {entry['path']}: {entry['role']}{suffix}")
    for entry in stage.get("shared_scripts", []):
        print(
            f"    - {entry['path']}: {entry['role']} "
            f"[owned by Stage {entry['owned_by']}]"
        )
    print("  Released evidence:")
    for output in stage.get("primary_outputs", []):
        items = "; ".join(output.get("paper_items", []))
        print(f"    - {output['path']} ({items})" if items else f"    - {output['path']}")


def main() -> int:
    """Validate the map and print the requested stage summaries."""
    args = parse_args()
    try:
        manifest = load_manifest(args.manifest.resolve())
        errors, stages, shared_count = validate_manifest(
            manifest, check_outputs=args.check_outputs
        )
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    if errors:
        print("Paper-stage map validation failed:", file=sys.stderr)
        for error in errors:
            print(f"  - {error}", file=sys.stderr)
        return 1

    numbered_count = sum(len(stage.get("scripts", [])) for stage in stages.values())
    print(
        "Paper-stage map valid: "
        f"{numbered_count} numbered scripts assigned to four stages; "
        f"{shared_count} shared references declared."
    )
    selected_ids = [args.stage] if args.stage else sorted(stages)
    for stage_id in selected_ids:
        print_stage(stages[stage_id])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
