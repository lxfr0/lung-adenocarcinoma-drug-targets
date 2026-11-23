"""
Author: Alexander Rahman
Purpose: Run specified Vina or Vinardo protocols for the CXCR4 sensitivity analysis.
Inputs: Target complex, selected protocol names, prepared receptors, boxes and ligands.
Outputs: Per-seed poses, logs and hashes, and a run manifest for the specified protocols.
"""

from pathlib import Path
from docking_tools import executable, input_key
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, json, subprocess, time, hashlib, os

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(target, protocol, seed, cfg):
    folder = OUT / target
    dest = folder / "runs" / protocol["id"] / str(seed)
    dest.mkdir(parents=True, exist_ok=True)
    exe = executable("vina")
    ligand = folder / "ligand.pdbqt"
    receptor = folder / ("receptor_" + protocol["receptor"] + ".pdbqt")
    box = folder / "box.txt"
    inputs = [exe, ligand, receptor, box]
    command = [
        str(exe),
        "--ligand",
        str(ligand),
        "--scoring",
        protocol["scoring"],
        "--seed",
        str(seed),
        "--cpu",
        str(cfg["cpu_per_run"]),
        "--exhaustiveness",
        str(cfg["exhaustiveness"]),
        "--num_modes",
        str(cfg["num_modes"]),
        "--energy_range",
        str(cfg["energy_range"]),
        "--out",
        str(dest / "poses.pdbqt"),
    ]
    # AD4 consumes precomputed maps. Vina and Vinardo use the explicit receptor and box.
    if protocol["scoring"] == "ad4":
        maps = folder / "maps" / protocol["receptor"] / "receptor"
        files = list(maps.parent.glob("receptor.*.map"))
        assert files, "Missing AutoGrid maps"
        inputs += files
        command += ["--maps", str(maps)]
    else:
        command += ["--receptor", str(receptor), "--config", str(box)]
    signature = {"inputs": {input_key(p, ROOT): sha(p) for p in inputs}, "command": command}
    metadata = dest / "run.json"
    if metadata.exists():
        cached = json.loads(metadata.read_text())
        assert cached["signature"] == signature and cached["returncode"] == 0
        assert cached["output_sha256"] == sha(dest / "poses.pdbqt")
        print("Cached", target, protocol["id"], seed, flush=True)
        return cached
    print("Started", target, protocol["id"], seed, flush=True)
    start = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    (dest / "vina.log").write_text(result.stdout + "\nSTDERR:\n" + result.stderr)
    row = {
        "target": target,
        "protocol": protocol["id"],
        "seed": seed,
        "returncode": result.returncode,
        "elapsed_seconds": time.time() - start,
        "signature": signature,
        "output_sha256": sha(dest / "poses.pdbqt") if (dest / "poses.pdbqt").exists() else None,
    }
    metadata.write_text(json.dumps(row, indent=2))
    print("Finished", target, protocol["id"], seed, "code", result.returncode, flush=True)
    assert result.returncode == 0, result.stderr
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", default="mavorixafor_8ZPM")
    parser.add_argument("--protocols", nargs="+", required=True)
    args = parser.parse_args()
    cfg = json.loads((ROOT / "configs/cxcr4_revision_v2.json").read_text())
    protocols = {p["id"]: p for p in cfg["protocols"]}
    protocols["vina_HIE"] = {"id": "vina_HIE", "scoring": "vina", "receptor": "HIE"}
    if args.target == "IT1t_3ODU":
        lock = json.loads((OUT / "selection_lock.json").read_text())
        allowed = {"vina_HIE", lock["selected_protocol"]}
        if set(args.protocols) - allowed:
            raise ValueError("Use the baseline and the locked protocol for the transfer control.")
    jobs = [
        (args.target, protocols[name], seed, cfg)
        for name in args.protocols
        for seed in cfg["seeds"]
    ]
    with ThreadPoolExecutor(max_workers=cfg["max_parallel_runs"]) as pool:
        records = [f.result() for f in as_completed([pool.submit(run, *job) for job in jobs])]
    (OUT / args.target / ("run_manifest_" + "_".join(args.protocols) + ".json")).write_text(
        json.dumps(records, indent=2)
    )
    print("Completed", len(records), "runs", flush=True)


if __name__ == "__main__":
    main()
