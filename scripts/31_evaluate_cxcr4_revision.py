"""
Author: Alexander Rahman
Purpose: Evaluate CXCR4 protocol sensitivity and lock the target-based selection.
Inputs: Completed protocol runs, input hashes, native coordinates and protocol priority list.
Outputs: Pose/run/protocol metrics, seed-11 structures and optional selection_lock.json.
"""

from pathlib import Path
import argparse, importlib.util, json, datetime
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"
spec = importlib.util.spec_from_file_location(
    "evaluation", ROOT / "scripts/25_evaluate_redocking.py"
)
ev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ev)
prep = ev.prep


def evaluate_target(target):
    folder = OUT / target
    native = prep.coords(prep.read_mol("sdf", folder / "experimental_ligand.sdf"))
    mol = prep.read_mol("sdf", folder / "ligand_reference.sdf")
    perms = ev.automorphisms(mol)
    rows = []
    runs = []
    summaries = []
    for protocol in sorted((folder / "runs").iterdir()):
        for seed_folder in sorted(protocol.iterdir()):
            if not (seed_folder / "run.json").exists():
                continue
            meta = json.loads((seed_folder / "run.json").read_text())
            assert meta["returncode"] == 0
            assert prep.sha(seed_folder / "poses.pdbqt") == meta["output_sha256"]
            for path, digest in meta["signature"]["inputs"].items():
                assert prep.sha(ROOT / path) == digest, path
            poses = ev.parse_poses(seed_folder / "poses.pdbqt", len(native))
            evaluated = []
            for pose in poses:
                row = {
                    "target_complex": target,
                    "protocol": protocol.name,
                    "seed": int(seed_folder.name),
                    "mode": pose["mode"],
                    "score_kcal_mol": pose["score"],
                    "fixed_frame_symmetry_rmsd_A": ev.fixed_frame_rmsd(native, pose["xyz"], perms),
                    "graph_automorphisms": len(perms),
                }
                rows.append(row)
                evaluated.append(row)
            top = evaluated[0]
            best = min(evaluated, key=lambda r: r["fixed_frame_symmetry_rmsd_A"])
            runs.append(
                {
                    "target_complex": target,
                    "protocol": protocol.name,
                    "seed": int(seed_folder.name),
                    "poses_returned": len(poses),
                    "top_score": top["score_kcal_mol"],
                    "top_pose_rmsd_A": top["fixed_frame_symmetry_rmsd_A"],
                    "top_pose_pass_2A": top["fixed_frame_symmetry_rmsd_A"] <= 2,
                    "best_rmsd_A": best["fixed_frame_symmetry_rmsd_A"],
                    "best_rmsd_mode": best["mode"],
                    "elapsed_seconds": meta["elapsed_seconds"],
                }
            )
            if seed_folder.name == "11":
                output = prep.ob.OBMol(mol)
                output.DeleteHydrogens()
                for i, xyz in enumerate(poses[0]["xyz"], 1):
                    output.GetAtom(i).SetVector(*xyz)
                prep.write_mol(output, "sdf", protocol / "top_seed11.sdf")
                prep.write_mol(output, "pdb", protocol / "top_seed11.pdb")
        subset = [r for r in runs if r["protocol"] == protocol.name]
        assert len(subset) == 3 and sorted(r["seed"] for r in subset) == [11, 29, 47]
        passed = sum(r["top_pose_pass_2A"] for r in subset)
        summaries.append(
            {
                "target_complex": target,
                "protocol": protocol.name,
                "runs": 3,
                "top_pose_passes": passed,
                "meets_rule": passed >= 2,
                "top_rmsd_min_A": min(r["top_pose_rmsd_A"] for r in subset),
                "top_rmsd_max_A": max(r["top_pose_rmsd_A"] for r in subset),
                "score_min": min(r["top_score"] for r in subset),
                "score_max": max(r["top_score"] for r in subset),
                "best_returned_pose_rmsd_A": min(r["best_rmsd_A"] for r in subset),
            }
        )
    for name, data in [
        ("pose_metrics", rows),
        ("run_metrics", runs),
        ("protocol_summary", summaries),
    ]:
        ev.write_csv(folder / (name + ".csv"), data)
    (folder / "evaluation.json").write_text(
        json.dumps(
            {
                "summaries": summaries,
                "runs": len(runs),
                "poses": len(rows),
                "method": "Chemical-graph symmetry, heavy atoms, original receptor frame, no fit or centering",
            },
            indent=2,
        )
    )
    return summaries


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--target", default="mavorixafor_8ZPM")
    p.add_argument("--lock", action="store_true")
    args = p.parse_args()
    summaries = evaluate_target(args.target)
    print(json.dumps(summaries, indent=2))
    if args.lock:
        assert args.target == "mavorixafor_8ZPM"
        cfg = json.loads((ROOT / "configs/cxcr4_revision_v2.json").read_text())
        snapshot = json.loads((OUT / "plan_snapshot.json").read_text())
        assert prep.sha(ROOT / "configs/cxcr4_revision_v2.json") == snapshot["config_sha256"]
        unavailable = (
            json.loads((OUT / "unavailable_protocols.json").read_text())
            if (OUT / "unavailable_protocols.json").exists()
            else {
                p["id"]: "AD4 evaluated separately in stage 36, after protocol selection."
                for p in cfg["protocols"]
                if p["requires_autogrid"] and p["id"] not in {s["protocol"] for s in summaries}
            }
        )
        completed = {s["protocol"] for s in summaries}
        assert completed | set(unavailable) == {p["id"] for p in cfg["protocols"]}
        # Apply the prespecified target-only priority order before inspecting control poses.
        passed = {s["protocol"] for s in summaries if s["meets_rule"]}
        selected = next((p for p in cfg["selection_priority_if_passed"] if p in passed), None)
        lock = OUT / "selection_lock.json"
        record = {
            "selected_protocol": selected,
            "selection_priority": cfg["selection_priority_if_passed"],
            "target_summary_sha256": prep.sha(OUT / "mavorixafor_8ZPM/protocol_summary.csv"),
            "config_sha256": snapshot["config_sha256"],
            "unavailable": unavailable,
            "control_status_at_lock": "not run",
            "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        }
        if lock.exists():
            old = json.loads(lock.read_text())
            assert all(old[k] == v for k, v in record.items() if k != "created_utc")
        else:
            assert not (OUT / "IT1t_3ODU/runs").exists(), (
                "Must lock selection before any control docking"
            )
            lock.write_text(json.dumps(record, indent=2))
        print("Locked protocol:", selected)


if __name__ == "__main__":
    main()
