"""
Author: Alexander Rahman
Purpose: Diagnose baseline pose ranking by scoring and relaxing the native geometry.
Inputs: Baseline evaluation, prepared complexes, Vina executable and run settings.
Outputs: Post-hoc score and local-relaxation logs, structures and diagnostic tables.
"""

from pathlib import Path
from docking_tools import executable, input_key
import importlib.util, json, re, subprocess, time, os

spec = importlib.util.spec_from_file_location(
    "evaluation", Path(__file__).with_name("25_evaluate_redocking.py")
)
evaluation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(evaluation)
ROOT = evaluation.ROOT
OUT = evaluation.OUT


def main():
    cfg = json.loads((ROOT / "configs/docking_validation_v1.json").read_text())
    summary = json.loads((OUT / "evaluation.json").read_text())
    failed = {p["pair"] for p in summary["pairs"] if not p["primary_validation_pass"]}
    pairs = json.loads((OUT / "preparation_manifest.json").read_text())
    records = []
    for pair in pairs:
        if pair["id"] not in failed:
            continue
        folder = OUT / pair["id"]
        native = evaluation.prep.coords(
            evaluation.prep.read_mol("sdf", folder / "experimental_ligand.sdf")
        )
        for variant in pair["variants"]:
            reference = evaluation.prep.read_mol("sdf", folder / (variant["id"] + "_reference.sdf"))
            maps = evaluation.automorphisms(reference)
            # These native-start diagnostics describe scoring behavior after primary evaluation.
            for mode in ["score_only", "local_only"]:
                dest = folder / "diagnostics" / variant["id"] / mode
                dest.mkdir(parents=True, exist_ok=True)
                inputs = [
                    executable("vina", cfg["vina_executable"]),
                    folder / "receptor.pdbqt",
                    folder / (variant["id"] + "_ligand.pdbqt"),
                    folder / "box.txt",
                ]
                signature = {input_key(p, ROOT): evaluation.prep.sha(p) for p in inputs}
                command = [
                    str(inputs[0]),
                    "--receptor",
                    str(inputs[1]),
                    "--ligand",
                    str(inputs[2]),
                    "--config",
                    str(inputs[3]),
                    "--" + mode,
                    "--cpu",
                    "4",
                    "--seed",
                    "11",
                ]
                if mode == "local_only":
                    command += ["--out", str(dest / "native_relaxed.pdbqt")]
                metadata = dest / "diagnostic.json"
                if metadata.exists():
                    row = json.loads(metadata.read_text())
                    assert row["input_sha256"] == signature and row["returncode"] == 0
                else:
                    start = time.time()
                    result = subprocess.run(command, capture_output=True, text=True)
                    (dest / "vina.log").write_text(result.stdout + "\nSTDERR:\n" + result.stderr)
                    assert result.returncode == 0, result.stderr
                    match = re.search(
                        r"Estimated Free Energy of Binding\s*:\s*(-?\d+(?:\.\d+)?)", result.stdout
                    )
                    assert match, result.stdout
                    row = {
                        "pair": pair["id"],
                        "variant": variant["id"],
                        "mode": mode,
                        "post_hoc": True,
                        "command": command,
                        "input_sha256": signature,
                        "returncode": result.returncode,
                        "elapsed_seconds": time.time() - start,
                        "score_kcal_mol": float(match.group(1)),
                        "native_pose_rmsd_A": 0.0,
                        "validation_rule_changed": False,
                    }
                    if mode == "local_only":
                        # Vina local_only writes a single conformer without MODEL or affinity remarks.
                        original = (dest / "native_relaxed.pdbqt").read_text()
                        wrapped = dest / "native_relaxed_model.pdbqt"
                        wrapped.write_text(
                            "MODEL 1\nREMARK VINA RESULT: "
                            + str(row["score_kcal_mol"])
                            + " 0 0\n"
                            + original
                            + "\nENDMDL\n"
                        )
                        poses = evaluation.parse_poses(wrapped, pair["ligand_heavy_atoms"])
                        row["native_pose_rmsd_A"] = evaluation.fixed_frame_rmsd(
                            native, poses[0]["xyz"], maps
                        )
                        row["output_sha256"] = evaluation.prep.sha(dest / "native_relaxed.pdbqt")
                    metadata.write_text(json.dumps(row, indent=2))
                records.append(row)
                print(
                    pair["id"],
                    variant["id"],
                    mode,
                    row["score_kcal_mol"],
                    row["native_pose_rmsd_A"],
                    flush=True,
                )
    (OUT / "native_pose_diagnostics.json").write_text(json.dumps(records, indent=2))
    if records:
        evaluation.write_csv(
            OUT / "native_pose_diagnostics.csv",
            [
                {
                    k: r[k]
                    for k in [
                        "pair",
                        "variant",
                        "mode",
                        "post_hoc",
                        "score_kcal_mol",
                        "native_pose_rmsd_A",
                        "validation_rule_changed",
                    ]
                }
                for r in records
            ],
        )


if __name__ == "__main__":
    main()
