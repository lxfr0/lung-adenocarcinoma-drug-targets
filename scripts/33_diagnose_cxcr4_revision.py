"""
Author: Alexander Rahman
Purpose: Compare native-pose scoring and relaxation across CXCR4 sensitivity protocols.
Inputs: Prepared 8ZPM receptor variants, ligand, search box and Vina executable.
Outputs: Post-hoc diagnostic CSV/JSON, logs and locally relaxed poses.
"""

from pathlib import Path
from docking_tools import executable, input_key
import importlib.util, json, re, subprocess, time

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"
spec = importlib.util.spec_from_file_location("ev", ROOT / "scripts/25_evaluate_redocking.py")
ev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ev)


def main():
    folder = OUT / "mavorixafor_8ZPM"
    native = ev.prep.coords(ev.prep.read_mol("sdf", folder / "experimental_ligand.sdf"))
    ref = ev.prep.read_mol("sdf", folder / "ligand_reference.sdf")
    perms = ev.automorphisms(ref)
    records = []
    for protocol in ["vina_HID", "vinardo_HIE", "vinardo_HID"]:
        scoring, state = protocol.split("_")
        # Rescore the experimental pose and relax it locally under each scoring model.
        for mode in ["score_only", "local_only"]:
            dest = folder / "diagnostics" / protocol / mode
            dest.mkdir(parents=True, exist_ok=True)
            inputs = [
                executable("vina"),
                folder / f"receptor_{state}.pdbqt",
                folder / "ligand.pdbqt",
                folder / "box.txt",
            ]
            hashes = {input_key(p, ROOT): ev.prep.sha(p) for p in inputs}
            command = [
                str(inputs[0]),
                "--receptor",
                str(inputs[1]),
                "--ligand",
                str(inputs[2]),
                "--config",
                str(inputs[3]),
                "--scoring",
                scoring,
                "--" + mode,
                "--seed",
                "11",
                "--cpu",
                "4",
            ]
            if mode == "local_only":
                command += ["--out", str(dest / "relaxed.pdbqt")]
            metadata = dest / "diagnostic.json"
            if metadata.exists():
                row = json.loads(metadata.read_text())
                assert row["input_sha256"] == hashes and row["returncode"] == 0
            else:
                start = time.time()
                r = subprocess.run(command, capture_output=True, text=True)
                (dest / "vina.log").write_text(r.stdout + "\n" + r.stderr)
                assert r.returncode == 0, r.stderr
                match = re.search(
                    r"Estimated Free Energy of Binding\s*:\s*(-?\d+(?:\.\d+)?)", r.stdout
                )
                assert match
                row = {
                    "protocol": protocol,
                    "diagnostic": mode,
                    "score_kcal_mol": float(match.group(1)),
                    "native_pose_rmsd_A": 0.0,
                    "post_hoc": True,
                    "returncode": r.returncode,
                    "elapsed_seconds": time.time() - start,
                    "command": command,
                    "input_sha256": hashes,
                }
                if mode == "local_only":
                    (dest / "relaxed_model.pdbqt").write_text(
                        "MODEL 1\nREMARK VINA RESULT: "
                        + str(row["score_kcal_mol"])
                        + " 0 0\n"
                        + (dest / "relaxed.pdbqt").read_text()
                        + "\nENDMDL\n"
                    )
                    pose = ev.parse_poses(dest / "relaxed_model.pdbqt", len(native))[0]
                    row["native_pose_rmsd_A"] = ev.fixed_frame_rmsd(native, pose["xyz"], perms)
                    row["output_sha256"] = ev.prep.sha(dest / "relaxed.pdbqt")
                metadata.write_text(json.dumps(row, indent=2))
            records.append(row)
            print(protocol, mode, row["score_kcal_mol"], row["native_pose_rmsd_A"], flush=True)
    (OUT / "native_pose_diagnostics.json").write_text(json.dumps(records, indent=2))
    ev.write_csv(
        OUT / "native_pose_diagnostics.csv",
        [
            {
                k: r[k]
                for k in [
                    "protocol",
                    "diagnostic",
                    "score_kcal_mol",
                    "native_pose_rmsd_A",
                    "post_hoc",
                ]
            }
            for r in records
        ],
    )


if __name__ == "__main__":
    main()
