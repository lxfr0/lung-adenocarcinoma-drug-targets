"""
Author: Alexander Rahman
Purpose: Verify AutoGrid maps against upstream references and evaluate exploratory AD4 redocking.
Inputs: Stage 30 grid inputs, baseline and revision manifests, AutoGrid 4.2.9 and Vina 1.2.7.
Outputs: Reference checks, grid maps, poses, per-seed RMSDs and protocol summaries in cxcr4_ad4_v3.
"""

from concurrent.futures import ThreadPoolExecutor
from functools import partial
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import csv
import json
import math
import shutil
import subprocess
import time

import numpy as np
from docking_tools import executable, autogrid_source

spec = spec_from_file_location("evaluation", Path(__file__).with_name("25_evaluate_redocking.py"))
evaluation = module_from_spec(spec)
spec.loader.exec_module(evaluation)
root = evaluation.ROOT
previous = root / "results/docking/cxcr4_revision_v2"
output = previous.with_name("cxcr4_ad4_v3")

sha = evaluation.prep.sha
seeds = (11, 29, 47)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def signature(folder):
    return {p.name: sha(p) for p in sorted(folder.iterdir()) if p.is_file()}


def run(command, folder, log_name):
    start = time.monotonic()
    with (folder / log_name).open("wb") as log:
        subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    return {"command": command, "elapsed_seconds": time.monotonic() - start, "returncode": 0}


def grid(folder, stem, autogrid):
    command = [str(autogrid), "-p", f"{stem}.gpf", "-l", "autogrid.log"]
    metadata = run(command, folder, "autogrid.stdout.log")
    log = (folder / "autogrid.log").read_text()
    require("Successful Completion" in log, f"AutoGrid completion missing in {folder}")
    return metadata


def read_map(path, npts, spacing, center):
    lines = path.read_text().splitlines()
    require(lines[3].split()[0] == "SPACING" and float(lines[3].split()[1]) == spacing, path)
    require(
        lines[4].split()[0] == "NELEMENTS" and list(map(int, lines[4].split()[1:])) == npts, path
    )
    actual_center = list(map(float, lines[5].split()[1:]))
    require(lines[5].split()[0] == "CENTER" and len(actual_center) == 3, path)
    require(all(abs(a - b) <= 0.00051 for a, b in zip(actual_center, center)), path)
    values = np.array([float(line) for line in lines[6:]])
    require(len(values) == math.prod(n + 1 for n in npts) and np.isfinite(values).all(), path)
    return values


def validate_reference(autogrid):
    """Check generated reference maps against the bundled AutoGrid test values before applying the method to CXCR4."""
    folder = output / "reference"
    folder.mkdir()
    tests = autogrid_source() / "Tests"
    for name in ("hsg1_sm.gpf", "hsg1_sm.pdbqt", "AD4.1_bound.dat"):
        shutil.copyfile(tests / name, folder / name)
    metadata = grid(folder, "hsg1_sm", autogrid)
    records = {}
    for atom in ("A", "C", "HD", "N", "NA", "OA", "e", "d"):
        name = f"hsg1_sm.{atom}.map"
        path = folder / name
        reference_path = tests / f"py_{name}"
        actual, expected = [
            read_map(p, [4, 4, 4], 0.375, [2.5, 6.5, -7.5]) for p in (path, reference_path)
        ]
        difference = np.abs(actual - expected)
        tolerance = np.where(np.abs(actual) > 0.30, 0.005 * np.abs(actual), 0.01)
        # Upstream divides by the signed map value in its legacy percentage check.
        legacy_failures = (difference >= tolerance) & ((np.abs(actual) <= 0.30) | (actual > 0))
        require(not np.any(legacy_failures), f"Legacy reference comparison failed for {name}")
        require(np.all(difference < 0.01), f"Absolute reference tolerance exceeded for {name}")
        records[atom] = {
            "values": len(actual),
            "max_absolute_delta": float(difference.max()),
            "legacy_test_exceedances": int(np.count_nonzero(legacy_failures)),
            "magnitude_tolerance_exceedances": int(np.count_nonzero(difference >= tolerance)),
            "reference_sha256": sha(reference_path),
            "map_sha256": sha(path),
        }
    save_json(
        folder / "validation.json",
        {
            **metadata,
            "absolute_tolerance": 0.01,
            "absolute_check_passed": True,
            "legacy_test_passed": True,
            "magnitude_tolerance_passed": not any(
                r["magnitude_tolerance_exceedances"] for r in records.values()
            ),
            "maps": records,
        },
    )


def prepare_maps(entry, autogrid):
    target, state = entry["complex"], entry["state"]
    folder = output / target / state
    folder.mkdir(parents=True)
    for relative, digest in entry["input_sha256"].items():
        source = root / relative
        require(sha(source) == digest, source)
        shutil.copyfile(source, folder / source.name)
    metadata = grid(folder, "receptor", autogrid)
    maps = {}
    for atom in [*entry["ligand_atom_types"], "e", "d"]:
        path = folder / f"receptor.{atom}.map"
        values = read_map(path, entry["npts"], entry["spacing_A"], entry["grid_center"])
        maps[atom] = {"values": len(values), "min": float(values.min()), "max": float(values.max())}
    save_json(
        folder / "grid_validation.json",
        {
            **metadata,
            "prepared_inputs": entry,
            "maps": maps,
            "files_sha256": signature(folder),
        },
    )
    print(f"Validated grids: {target} {state}", flush=True)


def dock(job):
    vina = executable("vina")
    entry, seed = job
    target, state = entry["complex"], entry["state"]
    folder = output / target / state
    run_folder = folder / str(seed)
    run_folder.mkdir()
    poses_path = run_folder / "poses.pdbqt"
    command = [
        str(vina),
        "--ligand",
        "ligand.pdbqt",
        "--maps",
        "receptor",
        "--scoring",
        "ad4",
        "--seed",
        str(seed),
        "--cpu",
        "4",
        "--exhaustiveness",
        "32",
        "--num_modes",
        "20",
        "--energy_range",
        "6",
        "--out",
        str(poses_path),
    ]
    metadata = run(command, folder, f"vina_{seed}.log")
    (folder / f"vina_{seed}.log").replace(run_folder / "vina.log")
    refs = previous / target
    native_path, graph_path = refs / "experimental_ligand.sdf", refs / "ligand_reference.sdf"
    prep = evaluation.prep
    native = prep.coords(prep.read_mol("sdf", native_path))
    permutations = evaluation.automorphisms(prep.read_mol("sdf", graph_path))
    poses = evaluation.parse_poses(poses_path, len(native))
    rows = [
        {
            "complex": target,
            "state": state,
            "seed": seed,
            "rank": pose["mode"],
            "ad4_score_kcal_mol": pose["score"],
            "rmsd_A": evaluation.fixed_frame_rmsd(native, pose["xyz"], permutations),
        }
        for pose in poses
    ]
    save_json(
        run_folder / "run.json",
        {
            **metadata,
            "working_directory": str(folder),
            "scoring_executable_sha256": sha(vina),
            "output_sha256": sha(poses_path),
            "grid_validation_sha256": sha(folder / "grid_validation.json"),
            "reference_sha256": {
                str(path.relative_to(root)): sha(path) for path in (native_path, graph_path)
            },
        },
    )
    print(f"{target} {state} seed {seed}: top RMSD {rows[0]['rmsd_A']:.3f} Å", flush=True)
    return rows


def verify_previous():
    counts = {}
    for folder in (previous, previous.with_name("redocking_v1")):
        manifest = folder / "artifact_manifest.csv"
        with manifest.open(newline="", encoding="utf-8-sig") as stream:
            rows = list(csv.DictReader(stream))
        for row in rows:
            path = root / row["path"]
            require(sha(path) == row["sha256"], path)
        counts[folder.name] = {
            "artifacts_verified": len(rows),
            "manifest_sha256": sha(manifest),
        }
    return counts


def main():
    require(not (output / "reference").exists(), "Use a fresh output folder for a new experiment.")
    prior = verify_previous()
    output.mkdir(parents=True, exist_ok=True)
    autogrid = executable("autogrid4")
    vina = executable("vina")
    entries = json.loads((previous / "autogrid_input_manifest.json").read_text())
    save_json(
        output / "provenance.json",
        {
            "autogrid_sha256": sha(autogrid),
            "parameter_sha256": sha(autogrid_source() / "ad4_shared/AD4.1_bound.dat"),
            "vina_sha256": sha(vina),
            "frozen_inputs": prior,
        },
    )
    # Test published reference maps before computing either ligand-specific grid.
    validate_reference(autogrid)
    print(
        "All eight reference maps passed the legacy and absolute checks. See magnitude-based counts.",
        flush=True,
    )
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(partial(prepare_maps, autogrid=autogrid), entries))
        jobs = [(entry, seed) for entry in entries for seed in seeds]
        runs = list(pool.map(dock, jobs))
    summaries = []
    for entry in entries:
        target, state = entry["complex"], entry["state"]
        tops = [
            rows[0] for rows in runs if rows[0]["complex"] == target and rows[0]["state"] == state
        ]
        require(len(tops) == len(seeds), f"Incomplete protocol: {target} {state}")
        passes = sum(row["rmsd_A"] <= 2 for row in tops)
        summaries.append(
            {
                "complex": target,
                "state": state,
                "top_pose_passes": passes,
                "meets_rule": passes >= 2,
                "top_rmsd_min_A": min(row["rmsd_A"] for row in tops),
                "top_rmsd_max_A": max(row["rmsd_A"] for row in tops),
            }
        )
    run_rows = []
    for rows in runs:
        best = min(rows, key=lambda row: row["rmsd_A"])
        run_rows.append(
            {
                **rows[0],
                "poses": len(rows),
                "closest_rank": best["rank"],
                "closest_rmsd_A": best["rmsd_A"],
            }
        )
    evaluation.write_csv(output / "pose_metrics.csv", [row for rows in runs for row in rows])
    evaluation.write_csv(output / "run_metrics.csv", run_rows)
    evaluation.write_csv(output / "protocol_summary.csv", summaries)
    require(verify_previous() == prior, "Frozen manifest changed during analysis.")
    save_json(
        output / "completion.json", {"runs": len(runs), "preserved": prior, "protocols": summaries}
    )


if __name__ == "__main__":
    main()
