"""
Author: Alexander Rahman
Purpose: Collapse exploratory CellPhoneDB calls to a fixed list of directional candidates and resolve complex subunits.
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "source_data" / "baseline_snapshot"
DEFAULT_OUTPUT = ROOT / "results" / "10_candidate_manifest"

CALLS_FILE = "t_cell_exploratory_calls.csv"
MEANS_FILE = "statistical_analysis_means_kim_luad.txt"
DECONVOLUTED_FILE = "statistical_analysis_deconvoluted_kim_luad.txt"

FIXED_METADATA = [
    "id_cp_interaction",
    "interacting_pair",
    "partner_a",
    "partner_b",
    "gene_a",
    "gene_b",
    "secreted",
    "receptor_a",
    "receptor_b",
    "annotation_strategy",
    "is_integrin",
    "directionality",
    "classification",
]


def broad_group(group: str) -> str:
    if group.startswith("T_NK_"):
        return "T_NK"
    return group


def read_metadata(path: Path) -> dict[str, dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(FIXED_METADATA) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing CellPhoneDB metadata columns: {sorted(missing)}")
        return {
            row["id_cp_interaction"]: {key: row.get(key, "") for key in FIXED_METADATA}
            for row in reader
        }


def read_complex_genes(path: Path) -> dict[tuple[str, str], list[str]]:
    complex_genes: dict[tuple[str, str], set[str]] = defaultdict(set)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"id_cp_interaction", "complex_name", "gene"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing deconvoluted columns: {sorted(missing)}")
        for row in reader:
            name = row["complex_name"].strip()
            gene = row["gene"].strip()
            if name and gene:
                complex_genes[(row["id_cp_interaction"], name)].add(gene)
    return {key: sorted(values) for key, values in complex_genes.items()}


def partner_genes(
    interaction_id: str,
    partner: str,
    simple_gene: str,
    complex_genes: dict[tuple[str, str], list[str]],
) -> list[str]:
    if partner.startswith("complex:"):
        return complex_genes.get((interaction_id, partner.split(":", 1)[1]), [])
    return [simple_gene] if simple_gene else []


def parse_bool(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes"}


def build_manifest(input_dir: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    metadata = read_metadata(input_dir / MEANS_FILE)
    complex_genes = read_complex_genes(input_dir / DECONVOLUTED_FILE)

    groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    with (input_dir / CALLS_FILE).open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"id_cp_interaction", "cell_groups", "mean", "pooled_p"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing discovery-call columns: {sorted(missing)}")
        for row in reader:
            try:
                group_a, group_b = row["cell_groups"].split("|", 1)
            except ValueError as exc:
                raise ValueError(f"Invalid cell_groups value: {row['cell_groups']!r}") from exc
            key = (row["id_cp_interaction"], broad_group(group_a), broad_group(group_b))
            groups[key].append(row)

    manifest: list[dict[str, Any]] = []
    unresolved = 0
    for (interaction_id, broad_a, broad_b), rows in sorted(groups.items()):
        meta = metadata.get(interaction_id)
        if meta is None:
            raise ValueError(f"Interaction {interaction_id} is absent from the means metadata")
        genes_a = partner_genes(
            interaction_id, meta["partner_a"], meta["gene_a"], complex_genes
        )
        genes_b = partner_genes(
            interaction_id, meta["partner_b"], meta["gene_b"], complex_genes
        )
        means = [float(row["mean"]) for row in rows]
        probabilities = [float(row["pooled_p"]) for row in rows]
        state_pairs = sorted({row["cell_groups"] for row in rows})

        if broad_a != "T_NK" and broad_b != "T_NK":
            transfer_status = "review_non_t_broad_pair"
        elif not genes_a or not genes_b:
            transfer_status = "limited_unresolved_or_non_gene_endpoint"
            unresolved += 1
        else:
            transfer_status = "transferable"

        if broad_a == "T_NK" and broad_b == "T_NK":
            t_cell_role = "both"
        elif broad_a == "T_NK":
            t_cell_role = "partner_a"
        elif broad_b == "T_NK":
            t_cell_role = "partner_b"
        else:
            t_cell_role = "neither"

        manifest.append(
            {
                "candidate_id": f"{interaction_id}::{broad_a}->{broad_b}",
                "id_cp_interaction": interaction_id,
                "interacting_pair": meta["interacting_pair"],
                "partner_a": meta["partner_a"],
                "partner_b": meta["partner_b"],
                "partner_a_genes": ";".join(genes_a),
                "partner_b_genes": ";".join(genes_b),
                "receptor_a": parse_bool(meta["receptor_a"]),
                "receptor_b": parse_bool(meta["receptor_b"]),
                "secreted": parse_bool(meta["secreted"]),
                "directionality": meta["directionality"],
                "classification": meta["classification"],
                "broad_group_a": broad_a,
                "broad_group_b": broad_b,
                "t_cell_role": t_cell_role,
                "discovery_state_pairs": ";".join(state_pairs),
                "nominal_entry_count": len(rows),
                "discovery_mean_median": statistics.median(means),
                "discovery_mean_max": max(means),
                "pooled_p_min": min(probabilities),
                "pooled_p_max": max(probabilities),
                "transfer_status": transfer_status,
            }
        )

    summary = {
        "source_nominal_entries": sum(len(rows) for rows in groups.values()),
        "source_distinct_interactions": len({key[0] for key in groups}),
        "broad_direction_candidates": len(manifest),
        "transferable_candidates": sum(
            row["transfer_status"] == "transferable" for row in manifest
        ),
        "limited_unresolved_candidates": unresolved,
        "policy": "Candidates are retained with graded transfer labels; unresolved candidates are not silently dropped.",
    }
    return manifest, summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    manifest, summary = build_manifest(args.input_dir.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_dir / "frozen_candidate_manifest.csv"
    json_path = args.output_dir / "candidate_manifest_summary.json"

    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(json.dumps(summary, indent=2))
    print(f"Wrote: {csv_path}")
    print(f"Wrote: {json_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
