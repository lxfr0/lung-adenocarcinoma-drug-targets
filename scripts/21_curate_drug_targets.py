"""
Author: Alexander Rahman
Purpose: Curate drug mechanisms and audit historical gene–drug associations.
Inputs: Curated drug-target configurations, stage 16 genes and stage 19 association queue.
Outputs: Source-linked direct mechanisms, historical association audit and verification JSON.
"""

from pathlib import Path
import json, re
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/biology/drug_mapping_v2"


def canonical(name):
    s = re.sub(r"\s+", " ", str(name).strip().upper())
    # Only a documented salt alias is needed in this legacy queue.
    return {"PEXIDARTINIB HYDROCHLORIDE": "PEXIDARTINIB"}.get(s, s)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((ROOT / "configs/drug_target_extension_v1.json").read_text())
    original = json.loads((ROOT / cfg["base_map"]).read_text())
    drugs = []
    small = {
        "Plerixafor",
        "PF-04136309",
        "Maraviroc",
        "Pexidartinib",
        "Galunisertib",
        "Epacadostat",
    }
    for gene, drug, action, url, notes in original["drugs"]:
        drugs.append(
            [
                gene,
                drug,
                action,
                "small molecule" if drug in small else "antibody",
                url,
                notes,
                "Previously source-reviewed stage 16-19",
            ]
        )
    for entry in cfg["new_drugs"]:
        drugs.append(entry + ["Primary-source review in stage 21"])
    table = pd.DataFrame(
        drugs,
        columns=[
            "target_gene",
            "drug",
            "action",
            "modality",
            "source_url",
            "mechanism_notes",
            "review_origin",
        ],
    )
    assert not table.duplicated(["target_gene", "drug"]).any()
    table["direct_target_verified"] = True
    table["review_date"] = cfg["review_date"]
    table["clinical_efficacy_in_this_project"] = "Not tested"
    table["regulatory_scope"] = (
        "No generic approved-for-lung flag; indication-specific labels must be consulted"
    )
    negative = {drug: (note, url) for drug, gene, note, url in cfg["clinical_counterevidence"]}
    table["negative_clinical_evidence"] = table.drug.isin(negative)
    table["clinical_note"] = [
        negative.get(d, ("No clinical-response inference from this expression dataset", ""))[0]
        for d in table.drug
    ]
    table["clinical_source_url"] = [negative.get(d, ("", ""))[1] for d in table.drug]
    table.to_csv(OUT / "verified_direct_drug_target_map.csv", index=False)
    legacy = pd.read_csv(
        ROOT / "results/biology/final_review_v1/legacy_association_review_queue.csv"
    )
    verified = {(r.target_gene, canonical(r.drug)): r for r in table.itertuples()}
    # Keep reviewed mechanism corrections separate from historical database matches.
    corrections = {
        (g, canonical(d)): (target, note, url)
        for g, d, target, note, url in cfg["legacy_corrections"]
    }
    generic = {
        "ADENOVIRUS VECTOR",
        "ANGIOGENESIS INHIBITOR",
        "IMMUNOTHERAPEUTIC AGENT",
        "RECOMBINANT ALPHA CHEMOKINE",
        "ENZYME INHIBITOR",
        "CHINESE HERBS",
        "ECHINACEA PREPARATION",
        "HMG-COA REDUCTASE INHIBITOR",
        "SELECTIVE ESTROGEN RECEPTOR MODULATOR",
        "SIGNAL TRANSDUCTION INHIBITOR",
        "THERAPEUTIC HORMONE",
        "PLATINUM",
        "PROGESTIN",
    }
    audit = []
    for row in legacy.to_dict("records"):
        key = (row["gene_symbol"], canonical(row["legacy_agent_name"]))
        result = {
            "current_direct_target_verified": False,
            "use_in_current_ranking": False,
            "review_status": "Unresolved historical association; direct binding not verified",
            "review_note": "Retained in audit; lack of verification is not proof of no interaction",
            "corrected_direct_target": "",
            "review_source_url": "",
        }
        if key in verified:
            v = verified[key]
            result.update(
                current_direct_target_verified=True,
                use_in_current_ranking=True,
                review_status="Verified direct target",
                review_note=v.action,
                review_source_url=v.source_url,
            )
        elif key in corrections:
            target, note, url = corrections[key]
            result.update(
                review_status="Misassigned as a direct target",
                corrected_direct_target=target,
                review_note=note,
                review_source_url=url,
            )
        elif key[1] in generic:
            result.update(
                review_status="Nonspecific agent/category; insufficient molecular identity",
                review_note="Category name cannot define a molecular docking or direct-binding candidate",
            )
        elif row["gene_symbol"].startswith("HLA-"):
            result.update(
                review_status="HLA association requires mechanism review",
                review_note="May reflect antigen presentation, pharmacogenetics or an indirect association; no direct binding inferred",
            )
        audit.append({**row, **result})
    audit = pd.DataFrame(audit)
    audit.to_csv(OUT / "legacy_association_audit.csv", index=False)
    counts = (
        audit.review_status.value_counts().rename_axis("review_status").reset_index(name="rows")
    )
    counts.to_csv(OUT / "legacy_audit_summary.csv", index=False)
    available = set(pd.read_csv(ROOT / "results/biology/annotation_v1/genes.csv").gene_symbol)
    assert set(table.target_gene).issubset(available)
    assert len(audit) == 564 and audit[["gene_symbol", "legacy_agent_name"]].equals(
        legacy[["gene_symbol", "legacy_agent_name"]]
    )
    result = {
        "checks_passed": True,
        "verified_direct_pairs": len(table),
        "verified_targets": int(table.target_gene.nunique()),
        "added_pairs": len(cfg["new_drugs"]),
        "legacy_rows_audited": len(audit),
        "legacy_status_counts": dict(zip(counts.review_status, counts.rows.astype(int))),
        "unresolved_pairs_not_ranked": True,
        "clinical_counterevidence_retained": list(negative),
        "scope": "Complete triage of legacy queue and source verification of curated panel; unresolved legacy associations remain unverified",
    }
    (OUT / "verification.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
