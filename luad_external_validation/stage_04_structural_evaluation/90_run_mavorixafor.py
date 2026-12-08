"""Rerun the frozen 8ZPM protocol and three additional seeds in a new output folder.

Author: Alexander Rahman
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import importlib.util
import json
import os
from pathlib import Path, PureWindowsPath
import shutil
import sys


PAIR = "CXCR4_mavorixafor_8ZPM"
ADDITIONAL_SEEDS = (101, 149, 197)
REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
FROZEN_INPUTS = Path(__file__).with_name("frozen_8zpm")


def load_inputs(project):
    """Read the released freeze or an independently prepared baseline project."""
    if project is None:
        protocol = FROZEN_INPUTS / "protocol.json"
        metadata = json.loads(protocol.read_text(encoding="utf-8"))
        return FROZEN_INPUTS, protocol, metadata

    project = project.resolve()
    archived = project / "results/docking/redocking_v1"
    source = archived / PAIR
    protocol = project / "configs/docking_validation_v1.json"
    config = json.loads(protocol.read_text(encoding="utf-8"))
    executable = project / config["vina_executable"]
    if executable.is_file():
        config["vina_executable"] = str(executable)
    pair_list = json.loads((archived / "preparation_manifest.json").read_text(encoding="utf-8"))
    pair = next(row for row in pair_list if row["id"] == PAIR)
    audit = json.loads((archived / "input_validation.json").read_text(encoding="utf-8"))
    pair_audit = next(row for row in audit["pairs"] if row["pair"] == PAIR)
    variant = next(row for row in pair["variants"] if row["id"] == "pH7p4")
    run = source / "runs/pH7p4" / str(variant["seeds"][0]) / "run.json"
    signature = json.loads(run.read_text(encoding="utf-8"))["signature"]
    return source, protocol, {
        "config": config, "pair": pair, "audit": pair_audit, "signature": signature,
        "archived_run_metrics": str(archived / "run_metrics.csv"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path,
                        help="Use an alternate audited baseline project instead of the released 8ZPM inputs")
    parser.add_argument("--vina", type=Path, help="Path to the executable used in the baseline run")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results/90_docking")
    options = parser.parse_args()
    output = options.output.resolve()
    source, config_path, frozen = load_inputs(options.project)
    runner_path = REPOSITORY_ROOT / "scripts/24_run_redocking.py"
    sys.path.insert(0, str(runner_path.parent))
    spec = importlib.util.spec_from_file_location("archived_vina_runner", runner_path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    runner.OUT = output
    config = frozen["config"]
    if options.vina:
        os.environ["VINA_EXE"] = str(options.vina.resolve())
    exe = runner.executable("vina", config["vina_executable"])
    pair = frozen["pair"]
    variant = next(row for row in pair["variants"] if row["id"] == "pH7p4")
    primary = tuple(variant["seeds"])
    pair_audit = frozen["audit"]
    if not pair_audit["passed"] or not pair["ready"]:
        raise ValueError("The frozen docking inputs have no passing preparation audit")

    config["vina_executable"] = str(exe)
    dest = output / PAIR
    dest.mkdir(parents=True, exist_ok=True)
    inputs = [source / f for f in (
        "receptor.pdbqt", "pH7p4_ligand.pdbqt", "box.txt",
        "experimental_ligand.sdf", "pH7p4_reference.sdf",
    )]
    signature = frozen["signature"]
    frozen_hashes = {PureWindowsPath(name).name: checksum for name, checksum in signature["inputs"].items()}
    settings = ("exhaustiveness", "cpu_per_run", "num_modes", "energy_range")
    if any(config[key] != signature[key] for key in settings):
        raise ValueError("Replay settings differ from the baseline run")
    verified = {str(p): runner.digest(p) for p in [exe, config_path, runner_path, *inputs]}
    for name, checksum in frozen.get("input_sha256", {}).items():
        if runner.digest(source / name) != checksum:
            raise ValueError(f"Released 8ZPM input has changed: {name}")
    for path in inputs[:3]:
        if verified[str(path)] != frozen_hashes.pop(path.name, None):
            raise ValueError(f"Frozen Vina input has changed: {path.name}")
    if list(frozen_hashes.values()) != [verified[str(exe)]]:
        raise ValueError("The Vina executable hash differs from the baseline run")
    for path in inputs:
        copy = dest / path.name
        if not copy.exists():
            shutil.copy2(path, copy)
        if runner.digest(copy) != verified[str(path)]:
            raise ValueError(f"Input copy differs from the frozen file: {copy}")

    jobs = [(pair, variant, seed, config) for seed in (*primary, *ADDITIONAL_SEEDS)]
    (output / "redocking_inputs.json").write_text(json.dumps({
        "pair": PAIR, "pdb": pair["pdb_id"], "ligand": pair["ligand"],
        "heavy_atoms": pair["ligand_heavy_atoms"], "primary_seeds": primary,
        "additional_seeds": ADDITIONAL_SEEDS, "source_sha256": verified,
        "criterion": "Fixed-receptor-frame symmetry-corrected top pose RMSD <= 2 Å in at least 2 of 3 primary seeds",
        "input_manifest_root": str(runner.ROOT),
        "archived_run_metrics": str(source / frozen["archived_run_metrics"]),
    }, indent=2) + "\n", encoding="utf-8")
    with ThreadPoolExecutor(max_workers=config["max_parallel_runs"]) as pool:
        futures = [pool.submit(runner.run, job) for job in jobs]
        runs = [future.result() for future in as_completed(futures)]
    (output / "run_manifest.json").write_text(
        json.dumps(sorted(runs, key=lambda row: row["seed"]), indent=2) + "\n", encoding="utf-8"
    )
    for run in runs:
        if run["returncode"] or not run["output_sha256"]:
            raise RuntimeError(f"Vina failed for seed {run['seed']}; inspect its log")


if __name__ == "__main__":
    main()
