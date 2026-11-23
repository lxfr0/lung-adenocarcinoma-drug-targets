"""
Author: Alexander Rahman
Purpose: Run the configured AutoDock Vina seeds for every ready ligand state.
Inputs: Audited receptor and ligand PDBQT files, box coordinates, Vina executable and run settings.
Outputs: Seed-specific poses, logs, input hashes and an aggregate run_manifest.json.
"""

from pathlib import Path
from docking_tools import executable, input_key
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib, json, subprocess, time, os


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/redocking_v1"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(job):
    pair, variant, seed, cfg = job
    folder = OUT / pair["id"]
    dest = folder / "runs" / variant["id"] / str(seed)
    dest.mkdir(parents=True, exist_ok=True)
    exe = executable("vina", cfg["vina_executable"])
    receptor = folder / "receptor.pdbqt"
    ligand = folder / (variant["id"] + "_ligand.pdbqt")
    box = folder / "box.txt"
    signature = {
        "inputs": {input_key(p, ROOT): digest(p) for p in [exe, receptor, ligand, box]},
        "seed": seed,
        **{k: cfg[k] for k in ["exhaustiveness", "cpu_per_run", "num_modes", "energy_range"]},
    }
    metadata = dest / "run.json"
    output = dest / "poses.pdbqt"
    # Reuse a completed seed only when its input and pose hashes still match.
    if metadata.exists():
        previous = json.loads(metadata.read_text())
        if (
            previous.get("signature") == signature
            and previous.get("returncode") == 0
            and output.exists()
            and digest(output) == previous.get("output_sha256")
        ):
            print("Cached", pair["id"], variant["id"], seed, flush=True)
            return previous
        raise RuntimeError(
            f"Existing incompatible/incomplete run: {dest}; preserve before rerunning"
        )
    command = [
        str(exe),
        "--receptor",
        str(receptor),
        "--ligand",
        str(ligand),
        "--config",
        str(box),
        "--seed",
        str(seed),
        "--exhaustiveness",
        str(cfg["exhaustiveness"]),
        "--cpu",
        str(cfg["cpu_per_run"]),
        "--num_modes",
        str(cfg["num_modes"]),
        "--energy_range",
        str(cfg["energy_range"]),
        "--out",
        str(output),
    ]
    print("Started", pair["id"], variant["id"], seed, flush=True)
    start = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    (dest / "vina.log").write_text(result.stdout + "\nSTDERR:\n" + result.stderr)
    record = {
        "pair": pair["id"],
        "variant": variant["id"],
        "seed": seed,
        "signature": signature,
        "command": command,
        "returncode": result.returncode,
        "elapsed_seconds": time.time() - start,
        "output_sha256": digest(output) if output.exists() else None,
    }
    metadata.write_text(json.dumps(record, indent=2))
    print("Finished", pair["id"], variant["id"], seed, "code", result.returncode, flush=True)
    return record


def main():
    cfg = json.loads((ROOT / "configs/docking_validation_v1.json").read_text())
    pairs = json.loads((OUT / "preparation_manifest.json").read_text())
    jobs = [(p, v, s, cfg) for p in pairs if p["ready"] for v in p["variants"] for s in v["seeds"]]
    planned = {p["id"] for p in cfg["pairs"] if p["run_docking"]}
    ready = {p["id"] for p in pairs if p["ready"]}
    if ready != planned:
        raise ValueError(
            f"Complete structure preparation before redocking. Missing: {planned - ready}"
        )
    audit = json.loads((OUT / "input_validation.json").read_text())
    if not audit["all_passed"] or {p["pair"] for p in audit["pairs"]} != ready:
        raise ValueError("Run stage 23b on all prepared pairs before docking.")
    with ThreadPoolExecutor(max_workers=cfg["max_parallel_runs"]) as pool:
        records = [f.result() for f in as_completed([pool.submit(run, j) for j in jobs])]
    (OUT / "run_manifest.json").write_text(json.dumps(records, indent=2))
    assert all(r["returncode"] == 0 for r in records), (
        "One or more docking runs failed; inspect logs"
    )
    print("Completed", len(records), "runs", flush=True)


if __name__ == "__main__":
    main()
