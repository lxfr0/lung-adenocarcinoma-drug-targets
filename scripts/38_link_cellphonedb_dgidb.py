"""
Author: Alexander Rahman
Purpose: Trace nominated CellPhoneDB endpoint genes through DGIdb to source-verified agents and structures.
Inputs: Stage 37 calls and database, stage 21 mechanism panel, stage 22 structures, redocking pair summary and a live or cached DGIdb response.
Outputs: Queried symbols, raw responses (live mode), exact drug-gene claims, verified candidates and structurally eligible pairs under results/biology/cellphonedb_dgidb_v1.
"""

import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import file_digest
import io
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
CPDB = ROOT / "results/biology/cellphonedb_v5_discovery_v1"
CALLS = CPDB / "t_cell_exploratory_calls.csv"
PVALUES = CPDB / "statistical_analysis_pvalues_kim_luad.txt"
DATABASE = ROOT / "data/external/cellphonedb_v5/cellphonedb.zip"
MECHANISMS = ROOT / "results/biology/drug_mapping_v2/verified_direct_drug_target_map.csv"
STRUCTURES = ROOT / "results/biology/drug_shortlist_v2/experimental_structure_manifest.csv"
REDOCKING = ROOT / "results/docking/redocking_v1/pair_summary.csv"
OUT = ROOT / "results/biology/cellphonedb_dgidb_v1"
API = "https://dgidb.org/api/graphql"
API_DOCS = "https://dgidb.org/api"
BATCH_SIZE = 12

# Eligibility is set before database retrieval and before joining RMSD outcomes.
RULE = {
    "cellphonedb": "Positive mean and nominal pooled P < 0.05 in an ordered group pair containing a T-cell state.",
    "gene_scope": "HGNC symbols at either protein endpoint, including constituent protein-complex subunits. Exclude enzymatic proxies for nonprotein ligands.",
    "query": "Query every eligible gene by symbol. Retain exact symbol matches and record non-exact results for audit.",
    "mechanism": "Match exact gene and agent in the existing source-verified mechanism panel. A DGIdb claim alone is a nomination. Rank candidates for pose recovery by eligibility, without using association scores, tissue scores, or RMSD.",
    "structure": "Require exact gene and agent, a cognate small-molecule structure in the frozen inventory, and compatibility with the established rigid-receptor/fixed-ring protocol. Record antibody interfaces and macrocycle cases separately. Append existing redocking outcomes by PDB identity after assigning eligibility.",
}
PROTOCOL_EXCEPTIONS = {"8ZPN": "macrocycle_protocol_out_of_scope"}


def read_rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_rows(path, rows, fields=None):
    if fields is None:
        fields = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def checksum(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def endpoint_evidence():
    """Map nominal CellPhoneDB calls to gene symbols and expand the protein components of complexes."""
    calls = read_rows(CALLS)
    if any(
        float(r["mean"]) <= 0
        or not 0 <= float(r["pooled_p"]) < 0.05
        or not any(g.startswith("T_NK_") for g in r["cell_groups"].split("|"))
        for r in calls
    ):
        raise ValueError("Source calls do not match the declared CellPhoneDB input rule.")
    annotations = {row["id_cp_interaction"]: row for row in read_rows(PVALUES, "\t")}
    with ZipFile(DATABASE) as db:

        def table(name):
            with io.TextIOWrapper(db.open(name + ".csv"), encoding="utf-8-sig") as stream:
                return list(csv.DictReader(stream))

        proteins = {r["id_protein"]: r["protein_multidata_id"] for r in table("protein_table")}
        symbols = defaultdict(set)
        for row in table("gene_table"):
            if row["hgnc_symbol"]:
                symbols[proteins[row["protein_id"]]].add(row["hgnc_symbol"].upper())
        composition = defaultdict(set)
        for row in table("complex_composition_table"):
            composition[row["complex_multidata_id"]].add(row["protein_multidata_id"])
        partners = {r["id_multidata"]: r for r in table("multidata_table")}
        interactions = {r["id_cp_interaction"]: r for r in table("interaction_table")}

    endpoints = {}
    skipped = []
    for interaction_id in sorted({r["id_cp_interaction"] for r in calls}):
        annotation = annotations[interaction_id]
        for side, index in (("a", 1), ("b", 2)):
            partner_id = interactions[interaction_id][f"multidata_{index}_id"]
            partner = partners[partner_id]
            if annotation[f"partner_{side}"].split(":", 1)[1] != partner["name"]:
                raise ValueError(f"CellPhoneDB endpoint orientation changed for {interaction_id}.")
            if partner["is_complex"] == "True":
                if "_by" in partner["name"]:
                    skipped.append(
                        {
                            "id_cp_interaction": interaction_id,
                            "side": side,
                            "partner": partner["name"],
                            "reason": "nonprotein_ligand_enzyme_proxy",
                        }
                    )
                    continue
                genes = set().union(*(symbols[protein] for protein in composition[partner_id]))
                kind = "protein_complex_subunit"
            else:
                genes = {annotation[f"gene_{side}"].upper()} & symbols[partner_id]
                kind = "protein_endpoint"
            if not genes:
                raise ValueError(f"Unresolved HGNC endpoint {partner['name']} in {interaction_id}.")
            endpoints[(interaction_id, side)] = (partner, sorted(genes), kind)

    evidence = []
    for call in calls:
        groups = dict(zip(("a", "b"), call["cell_groups"].split("|"), strict=True))
        for side in groups:
            metadata = endpoints.get((call["id_cp_interaction"], side))
            if metadata is None:
                continue
            partner, genes, kind = metadata
            for gene in genes:
                evidence.append(
                    {
                        "gene": gene,
                        "id_cp_interaction": call["id_cp_interaction"],
                        "interacting_pair": call["interacting_pair"],
                        "cell_groups": call["cell_groups"],
                        "endpoint_side": side,
                        "endpoint_group": groups[side],
                        "endpoint_status": kind,
                        "database_receptor": partner["receptor"],
                        "mean": call["mean"],
                        "pooled_p": call["pooled_p"],
                    }
                )
    return calls, evidence, skipped


def fetch(query, variables):
    request = Request(
        API,
        data=json.dumps({"query": query, "variables": variables}).encode(),
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "LungProject/DGIdb-reproducibility",
        },
    )
    for attempt in range(3):
        try:
            with urlopen(request, timeout=45) as response:
                result = json.load(response)
            if result.get("errors") or "data" not in result:
                raise RuntimeError(result)
            return result
        except HTTPError as error:
            if error.code not in {429, 500, 502, 503, 504} or attempt == 2:
                raise
        except (TimeoutError, URLError):
            if attempt == 2:
                raise
        time.sleep(2**attempt)


def query_genes(genes, raw_dir, replay):
    """Batch exact-symbol queries, retain the raw responses and record ambiguous gene matches."""
    nodes = defaultdict(list)
    nonexact = []
    all_genes = set(genes)
    for start in range(0, len(genes), BATCH_SIZE):
        batch = genes[start : start + BATCH_SIZE]
        after = None
        page = 1
        while True:
            names = json.dumps(batch)
            query = f"""query GeneClaims($after: String) {{
              genes(names: {names}, first: 40, after: $after) {{
                pageInfo {{ hasNextPage endCursor }}
                nodes {{ name conceptId interactions {{
                  drug {{ name conceptId }} interactionScore
                  interactionTypes {{ type directionality }}
                  interactionAttributes {{ name value }}
                  publications {{ pmid }} sources {{ sourceDbName }}
                }} }}
              }}
            }}"""
            variables = {"after": after}
            file = raw_dir / f"batch-{1 + start // BATCH_SIZE:02d}-page-{page:02d}.json"
            if replay:
                record = json.loads(file.read_text(encoding="utf-8"))
                if record["query"] != query or record["variables"] != variables:
                    raise ValueError(f"Raw request does not match replay query for {file.name}.")
            else:
                record = {
                    "query": query,
                    "variables": variables,
                    "input_symbols": batch,
                    "response": fetch(query, variables),
                    "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                }
                write_json(file, record)
                print(f"Saved {file.name} ({len(batch)} gene symbols)", flush=True)
            result = record["response"]["data"]["genes"]
            for node in result["nodes"]:
                if node["name"].upper() in all_genes:
                    nodes[node["name"].upper()].append(node)
                if node["name"].upper() not in batch:
                    nonexact.append(
                        {
                            "batch": file.stem,
                            "name": node["name"],
                            "gene_concept": node["conceptId"],
                            "requested_in_another_batch": node["name"].upper() in all_genes,
                        }
                    )
            if not result["pageInfo"]["hasNextPage"]:
                break
            new_after = result["pageInfo"]["endCursor"]
            if not new_after or new_after == after:
                raise ValueError(f"Missing continuation cursor for {file.name}.")
            page += 1
            after = new_after
    return nodes, nonexact


def extract_claims(nodes):
    """Deduplicate claims by target and drug identity while preserving their supporting sources."""
    claims = {}
    for gene, matches in sorted(nodes.items()):
        for node in matches:
            for claim in node["interactions"]:
                drug = claim["drug"]
                key = (gene, node["conceptId"], drug["conceptId"], drug["name"])
                row = {
                    "gene": gene,
                    "gene_concept": node["conceptId"],
                    "drug": drug["name"],
                    "drug_concept": drug["conceptId"],
                    "dgidb_score": claim["interactionScore"],
                    "dgidb_types": "|".join(
                        sorted({r["type"] for r in claim["interactionTypes"] if r["type"]})
                    ),
                    "dgidb_directions": "|".join(
                        sorted(
                            {
                                r["directionality"]
                                for r in claim["interactionTypes"]
                                if r.get("directionality")
                            }
                        )
                    ),
                    "sources": "|".join(
                        sorted({r["sourceDbName"] for r in claim["sources"] if r["sourceDbName"]})
                    ),
                    "pmids": "|".join(
                        sorted({str(r["pmid"]) for r in claim["publications"] if r["pmid"]})
                    ),
                }
                if key in claims and row != claims[key]:
                    raise ValueError(f"Nonidentical duplicate DGIdb claim for {key}.")
                claims[key] = row
    return list(claims.values())


def normalize_agent(name):
    # Case, spaces and punctuation are typography only. Salt names are distinct here.
    return re.sub(r"[^A-Z0-9]", "", name.upper())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument(
        "--replay", type=Path, help="Reprocess this raw-response directory without API calls"
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output / "summary.json").exists():
        raise FileExistsError("Choose a new output directory to preserve this frozen run.")

    calls, evidence, skipped = endpoint_evidence()
    by_gene = defaultdict(list)
    for row in evidence:
        by_gene[row["gene"]].append(row)
    genes = sorted(by_gene)
    write_json(args.output / "selection_rule.json", RULE)
    write_rows(args.output / "endpoint_evidence.csv", evidence)
    write_rows(args.output / "excluded_nonprotein_proxies.csv", skipped)
    raw_dir = args.replay or args.output / "dgidb_raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    release = raw_dir / "release.json"
    if not args.replay:
        with urlopen(API_DOCS, timeout=25) as response:
            page = response.read().decode("utf-8")
        candidates = sorted(
            set(re.findall(r"(?:DGIdb\s*)?v\.?\s*(5\.0\.\d+)", page, flags=re.IGNORECASE))
        )
        write_json(
            release,
            {
                "api": API,
                "release_page": API_DOCS,
                "version_strings": candidates,
                "queried_utc": datetime.now(timezone.utc).isoformat(),
            },
        )
    nodes, nonexact = query_genes(genes, raw_dir, bool(args.replay))
    claims = extract_claims(nodes)
    claim_counts = Counter(row["gene"] for row in claims)
    write_rows(
        args.output / "query_genes.csv",
        [
            {
                "gene": gene,
                "cellphonedb_interactions": len({r["id_cp_interaction"] for r in by_gene[gene]}),
                "cellphonedb_entries": len(
                    {(r["id_cp_interaction"], r["cell_groups"]) for r in by_gene[gene]}
                ),
                "exact_dgidb_nodes": len({r["conceptId"] for r in nodes[gene]}),
                "dgidb_claims": claim_counts[gene],
            }
            for gene in genes
        ],
    )
    write_rows(args.output / "drug_gene_claims.csv", claims)
    write_rows(
        args.output / "nonexact_gene_nodes.csv",
        nonexact,
        ["batch", "name", "gene_concept", "requested_in_another_batch"],
    )

    verified = {
        (r["target_gene"], normalize_agent(r["drug"])): r
        for r in read_rows(MECHANISMS)
        if r["direct_target_verified"].lower() == "true"
    }
    matched = defaultdict(list)
    for row in claims:
        key = (row["gene"], normalize_agent(row["drug"]))
        if key in verified:
            matched[key].append(row)
    curated = []
    for key, entries in sorted(matched.items()):
        prior = verified[key]
        curated.append(
            {
                "gene": key[0],
                "agent": prior["drug"],
                "verified_action": prior["action"],
                "modality": prior["modality"],
                "mechanism_source": prior["source_url"],
                "dgidb_names": "|".join(sorted({r["drug"] for r in entries})),
                "dgidb_drug_concepts": "|".join(sorted({r["drug_concept"] for r in entries})),
                "supporting_interactions": "|".join(
                    sorted({r["id_cp_interaction"] for r in by_gene[key[0]]})
                ),
                "supporting_pairs": "|".join(
                    sorted({r["interacting_pair"] for r in by_gene[key[0]]})
                ),
            }
        )
    write_rows(args.output / "verified_candidates.csv", curated)

    routes = []
    for structure in read_rows(STRUCTURES):
        gene, agent, pdb = (structure[k] for k in ("target_gene", "drug", "pdb_id"))
        key = (gene, normalize_agent(agent))
        if gene not in genes:
            route = "no_cellphonedb_endpoint"
        elif key not in matched:
            route = "no_exact_verified_dgidb_join"
        elif verified[key]["modality"] != "small molecule":
            route = "antibody_interface_only"
        else:
            route = PROTOCOL_EXCEPTIONS.get(pdb, "linked_small_molecule")
        routes.append(
            {
                "gene": gene,
                "agent": agent,
                "pdb_id": pdb,
                "route": route,
                "source_url": structure["source_url"],
                "dgidb_drug_concepts": "|".join(
                    sorted({r["drug_concept"] for r in matched.get(key, [])})
                ),
                "cellphonedb_pairs": "|".join(
                    sorted({r["interacting_pair"] for r in by_gene[gene]})
                ),
            }
        )

    # Append pose measurements after eligibility is fixed so docking scores cannot select candidates.
    redocking = {
        (r["target"], normalize_agent(r["drug"]), r["pdb_id"]): r for r in read_rows(REDOCKING)
    }
    route_counts = Counter(r["route"] for r in routes)
    for route in routes:
        key = (route["gene"], normalize_agent(route["agent"]), route["pdb_id"])
        row = redocking.get(key, {})
        for field in (
            "primary_runs",
            "top_pose_passes_2A",
            "top_pose_rmsd_min_A",
            "top_pose_rmsd_max_A",
        ):
            route[field] = row.get(field, "")
    write_rows(args.output / "structural_routes.csv", routes)

    inputs = (CALLS, PVALUES, DATABASE, MECHANISMS, STRUCTURES, REDOCKING)
    summary = {
        "dgidb": json.loads(release.read_text(encoding="utf-8")),
        "cellphonedb_calls": len(calls),
        "cellphonedb_interactions": len({r["id_cp_interaction"] for r in calls}),
        "excluded_nonprotein_endpoints": len(skipped),
        "query_genes": len(genes),
        "genes_in_protein_endpoints": len(
            {r["gene"] for r in evidence if r["endpoint_status"] == "protein_endpoint"}
        ),
        "exact_gene_matches": sum(bool(nodes[gene]) for gene in genes),
        "genes_with_claims": len(claim_counts),
        "exact_drug_gene_claims": len(claims),
        "verified_candidates": len(curated),
        "verified_genes": len({r["gene"] for r in curated}),
        "structural_routes": dict(route_counts),
        "input_sha256": {str(p.relative_to(ROOT)): checksum(p) for p in inputs},
        "raw_sha256": {p.name: checksum(p) for p in sorted(raw_dir.glob("*.json"))},
    }
    write_json(args.output / "summary.json", summary)
    print(
        json.dumps({k: v for k, v in summary.items() if not k.endswith("sha256")}, indent=2),
        flush=True,
    )


if __name__ == "__main__":
    main()
