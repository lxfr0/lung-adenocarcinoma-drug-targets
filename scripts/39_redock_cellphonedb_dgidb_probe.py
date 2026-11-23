"""
Author: Alexander Rahman
Purpose: Follow a selected T-cell interaction and DGIdb claim into cognate probe redocking.
Inputs: Stage 38 endpoint_evidence.csv and drug_gene_claims.csv, selection configuration and RCSB 3TZM.
Outputs: Locked evidence, prepared complex, Vina poses, RMSDs and representative structures.
"""

import argparse
import csv
import importlib.util
import json
from pathlib import Path
from shutil import copy2


SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parent
OUT = ROOT / "results/docking/cellphonedb_dgidb_probe_v1"
RAW = ROOT / "data/external/docking_structures_cellphonedb_v1"
CONFIG = ROOT / "configs/cellphonedb_dgidb_probe_v1.json"
BASE = ROOT / "configs/docking_validation_v1.json"


def module(file, name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / file)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def check_selection(selection):
    """Verify the RNA and drug records supporting this receptor and probe before structural evaluation."""
    source = ROOT / selection["source_run"]
    with (source / "endpoint_evidence.csv").open(encoding="utf-8", newline="") as stream:
        evidence = [
            row
            for row in csv.DictReader(stream)
            if row["gene"] == selection["target"]
            and row["id_cp_interaction"] == selection["cellphonedb_interaction_id"]
            and row["interacting_pair"] == selection["cellphonedb_pair"]
        ]
    with (source / "drug_gene_claims.csv").open(encoding="utf-8", newline="") as stream:
        claims = [
            row
            for row in csv.DictReader(stream)
            if row["gene"] == selection["target"]
            and row["drug"] == selection["agent"]
            and row["drug_concept"] == selection["dgidb_drug_concept"]
        ]
    if (
        not evidence
        or len(claims) != 1
        or "INHIBITORY" not in claims[0]["dgidb_directions"].split("|")
    ):
        raise ValueError("The selected structure needs an exact CellPhoneDB-to-DGIdb nomination.")
    return evidence, claims[0]


def prepare(selection):
    evidence, claim = check_selection(selection)
    prep = module("23_prepare_docking.py", "preparation")
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    for name in prep.EXPECTED:
        file = name + "_ccd.cif"
        if not (RAW / file).exists() and (prep.RAW / file).is_file():
            copy2(prep.RAW / file, RAW / file)
    cfg = json.loads(BASE.read_text(encoding="utf-8"))
    cfg["pairs"] = [selection["pair"]]
    protocol = OUT / "protocol.json"
    # Store the CellPhoneDB evidence and DGIdb claim with the structure and run settings.
    locked = {
        "nomination": selection,
        "dgidb_claim": claim,
        "cellphonedb_evidence": evidence,
        "configuration": cfg,
    }
    if protocol.exists() and json.loads(protocol.read_text(encoding="utf-8")) != locked:
        raise ValueError("The probe selection or protocol changed after it was locked.")
    protocol.write_text(json.dumps(locked, indent=2), encoding="utf-8")
    runtime_config = OUT / "vina_configuration.json"
    runtime_config.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    prep.OUT, prep.RAW, prep.CFG = OUT, RAW, runtime_config
    prep.main()


def dock():
    run = module("24_run_redocking.py", "runner")
    runner_config = json.loads((OUT / "vina_configuration.json").read_text(encoding="utf-8"))
    manifest = json.loads((OUT / "preparation_manifest.json").read_text(encoding="utf-8"))
    (pair,) = manifest
    if not pair["ready"]:
        raise ValueError("Prepare and audit the side chains before docking this complex.")
    audit = json.loads((OUT / "input_validation.json").read_text())
    if not audit["all_passed"] or [item["pair"] for item in audit["pairs"]] != [pair["id"]]:
        raise ValueError("Audit the prepared probe with stage 23b before docking.")
    run.OUT = OUT
    from concurrent.futures import ThreadPoolExecutor

    # Use the same protonation variants and seed schedule as the baseline protocol.
    jobs = [
        (pair, variant, seed, runner_config)
        for variant in pair["variants"]
        for seed in variant["seeds"]
    ]
    with ThreadPoolExecutor(max_workers=runner_config["max_parallel_runs"]) as pool:
        records = list(pool.map(run.run, jobs))
    (OUT / "run_manifest.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    if any(row["returncode"] != 0 for row in records):
        raise RuntimeError("Vina reported a failed seed. Inspect the run logs.")
    evaluator = module("25_evaluate_redocking.py", "evaluator")
    evaluator.OUT = OUT
    evaluator.main()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("prepare", "dock"))
    args = parser.parse_args()
    if args.step == "prepare":
        prepare(json.loads(CONFIG.read_text(encoding="utf-8")))
    else:
        dock()


if __name__ == "__main__":
    main()
