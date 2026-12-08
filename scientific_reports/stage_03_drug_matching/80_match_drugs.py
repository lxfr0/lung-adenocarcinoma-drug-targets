"""
Author: Alexander Rahman
Purpose: Cross-reference source-curated candidate agents with the four focal genes in the pinned DGIdb interaction release.
"""

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


RELEASE_URL = "https://github.com/dgidb/dgidb-data/releases/download/2026-10/interactions.tsv"
GENES = {"CXCL12": "hgnc:10672", "CXCR4": "hgnc:2561", "APP": "hgnc:620", "CD74": "hgnc:1697"}


def unique_text(series):
    return " | ".join(sorted(set(series.dropna())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--interactions", type=Path, help="Full pinned DGIdb interactions.tsv release.")
    inputs.add_argument("--claims-extract", type=Path, help="Archived four-gene exact-claim extract.")
    parser.add_argument("--curation", type=Path, default=ROOT / "source_data/drug_targets/drug_options.csv")
    parser.add_argument("--output", type=Path, default=ROOT / "results/80_target_and_drug_matching")
    options = parser.parse_args()
    path = options.interactions
    if path is not None:
        with path.open(encoding="utf-8") as handle:
            header = [handle.readline().strip(), handle.readline().strip()]
        if header != ["# Data version: 2026-10", "# DGIdb version: v.5.0.13"]:
            raise ValueError(f"Unexpected DGIdb release header: {header}")
        full = pd.read_csv(path, sep="\t", skiprows=2, dtype="string")
        input_kind = "Full pinned release"
    else:
        path = options.claims_extract or ROOT / "source_data/drug_targets/dgidb_four_gene_claims.tsv"
        full = pd.read_csv(path, sep="\t", dtype="string")
        if set(full["gene_name"].unique()) != set(GENES):
            raise ValueError("The archived claim extract must contain exactly the four focal genes.")
        input_kind = "Archived four-gene extract from the pinned release"
    claims = full.loc[full["gene_name"].isin(GENES)].copy()
    # Check the normalized human HGNC identifiers independently of claim aliases.
    for gene, identifier in GENES.items():
        ids = claims.loc[claims["gene_name"].eq(gene), "gene_concept_id"].unique().tolist()
        if ids != [identifier]:
            raise ValueError(f"Unexpected concept ID for {gene}: {ids}")
    options.output.mkdir(parents=True, exist_ok=True)
    claims.to_csv(options.output / "dgidb_four_gene_claims.tsv", index=False, sep="\t")
    counts = claims.groupby("gene_name").agg(
        claim_rows=("gene_name", "size"),
        rows_with_drug_concept=("drug_concept_id", "count"),
        unique_drug_concepts=("drug_concept_id", "nunique"),
        unique_normalized_drug_names=("drug_name", "nunique"),
    ).reset_index()
    counts.to_csv(options.output / "dgidb_claim_counts.csv", index=False)
    curated = pd.read_csv(options.curation)
    rows = []
    for item in curated.itertuples(index=False):
        gene = item.protein.split()[0]
        exact = claims.loc[
            claims["gene_name"].eq(gene) & claims["drug_name"].str.casefold().eq(item.agent.casefold())
        ]
        rows.append({
            "agent": item.agent, "protein": item.protein, "route": item.route,
            "dgidb_claim_rows_for_exact_gene_and_drug_name": len(exact),
            "dgidb_drug_concept_ids": unique_text(exact["drug_concept_id"]),
            "dgidb_interaction_labels": unique_text(exact["interaction_types"]),
            "dgidb_sources": unique_text(exact["interaction_source_db_name"]),
            "pharmacology_source": item.primary_source,
        })
    pd.DataFrame(rows).to_csv(options.output / "drug_registry_crosswalk.csv", index=False)
    manifest = {
        "url": RELEASE_URL,
        "data_version": "2026-10",
        "dgidb_version": "v.5.0.13",
        "input_kind": input_kind,
        "input_bytes": path.stat().st_size,
        "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "genes_hgnc": GENES,
        "counting": "One row per published source claim, concept counts exclude unnormalized drug claims",
        "crosswalk": "Exact normalized drug name and gene, with independently checked pharmacology",
    }
    (options.output / "dgidb_source_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(counts.to_string(index=False))


if __name__ == "__main__":
    main()
