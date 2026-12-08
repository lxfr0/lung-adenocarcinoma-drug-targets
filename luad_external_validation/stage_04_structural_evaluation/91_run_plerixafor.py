"""Run matched Vina seeds for the two flexible VH6 protonation hypotheses.

Author: Alexander Rahman
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import subprocess
from time import monotonic


SEEDS = (11, 29, 47)
SETTINGS = {"cpu": 4, "exhaustiveness": 32, "num_modes": 20, "energy_range": 6}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dock(output, inputs, vina, variant, seed, signature):
    folder = output / "runs" / variant / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    poses = folder / "poses.pdbqt"
    metadata = folder / "run.json"
    if metadata.exists():
        prior = json.loads(metadata.read_text(encoding="utf-8"))
        if (prior["signature"] == signature and prior["returncode"] == 0
                and poses.exists() and sha(poses) == prior["output_sha256"]):
            return prior
        raise ValueError(f"Existing run does not match the requested input signature: {folder}")
    command = [
        str(vina), "--receptor", str(inputs / "receptor.pdbqt"), "--ligand",
        str(inputs / f"{variant}_ligand.pdbqt"), "--config", str(inputs / "box.txt"),
        "--scoring", "vina", "--seed", str(seed), "--out", str(poses),
    ]
    for key, value in signature["settings"].items():
        command += [f"--{key}", str(value)]
    start = monotonic()
    print(f"Started {variant} seed {seed}", flush=True)
    with (folder / "vina.log").open("wb") as log:
        process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    record = dict(
        variant=variant, seed=seed, signature=signature, command=command, returncode=process.returncode,
        elapsed_seconds=monotonic() - start, output_sha256=sha(poses) if poses.is_file() else None,
    )
    metadata.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    if process.returncode or not record["output_sha256"]:
        raise RuntimeError(f"Vina failed. See {folder / 'vina.log'}")
    print(f"Completed {variant} seed {seed} in {record['elapsed_seconds']:.1f}s", flush=True)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vina", type=Path, required=True)
    parser.add_argument("--output", default=Path(__file__).resolve().parents[1] / "results/91_plerixafor", type=Path)
    parser.add_argument("--inputs", type=Path, help="Reuse the preparation in a different results directory")
    parser.add_argument("--variant", choices=("secondary_N_plus4", "linker_N_plus4"))
    parser.add_argument("--cpu", type=int, default=SETTINGS["cpu"])
    parser.add_argument("--exhaustiveness", type=int, default=SETTINGS["exhaustiveness"])
    parser.add_argument("--num-modes", type=int, default=SETTINGS["num_modes"])
    options = parser.parse_args()
    output, vina = options.output.resolve(), options.vina.resolve()
    inputs = options.inputs.resolve() if options.inputs else output
    settings = dict(SETTINGS, cpu=options.cpu, exhaustiveness=options.exhaustiveness, num_modes=options.num_modes)
    if min(settings.values()) < 1:
        parser.error("Search settings must be positive")
    manifest = json.loads((inputs / "preparation_manifest.json").read_text(encoding="utf-8"))
    version = subprocess.run([str(vina), "--version"], capture_output=True, text=True, check=True).stdout.strip()
    if "v1.2.7" not in version:
        raise ValueError(f"Expected AutoDock Vina 1.2.7, found {version}")
    common = {str(path): sha(path) for path in (vina, inputs / "receptor.pdbqt", inputs / "box.txt")}
    if common[str(inputs / "receptor.pdbqt")] != manifest["receptor_audit"]["pdbqt_sha256"]:
        raise ValueError("Receptor hash differs from the preparation audit")
    entries = [entry for entry in manifest["variants"] if options.variant in (None, entry["id"])]
    if not entries:
        raise ValueError("No matching ligand preparation")
    jobs = []
    for entry in entries:
        name = entry["id"]
        ligand = inputs / f"{name}_ligand.pdbqt"
        if sha(ligand) != entry["pdbqt_sha256"] or entry["macrocycle_dummy_atoms"] != 4:
            raise ValueError(f"Failed ligand preparation audit for {name}")
        for seed in SEEDS:
            signature = {"files": {**common, str(ligand): sha(ligand)}, "scoring": "vina", "settings": settings, "seed": seed}
            jobs.append((output, inputs, vina, name, seed, signature))
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(dock, *job) for job in jobs]
        records = [future.result() for future in as_completed(futures)]
    (output / "run_manifest.json").write_text(json.dumps(sorted(records, key=lambda r: (r["variant"], r["seed"])),
                                                        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
