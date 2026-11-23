"""
Author: Alexander Rahman
Purpose: Reconstruct missing residue side-chain atoms from protein-only PyMOL rotamers.
Inputs: Preparation records and receptor_heavy.pdb in a docking output directory.
Outputs: Per-complex sidechain_models.json with rotamer scores and proposed atom positions.
"""

from pathlib import Path
import json, hashlib
import numpy as np
import pymol

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/redocking_v1"


def main():
    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd

    for path in sorted(OUT.glob("*/preparation.json")):
        preparation = json.loads(path.read_text())
        missing = preparation["missing_modeled_residue_atoms"]
        if not missing:
            continue
        cmd.reinitialize()
        source = path.parent / "receptor_heavy.pdb"
        cmd.load(str(source), "receptor")
        records = []
        # Score only the missing atoms against retained protein coordinates.
        for res in missing:
            selection = f"receptor and chain {res['chain']} and resi {res['id']}"
            native = {a.name: np.array(a.coord) for a in cmd.get_model(selection).atom}
            assert all(k in native for k in ["N", "CA", "C", "O"]), (
                "Backbone rebuilding is out of scope"
            )
            env = np.array([a.coord for a in cmd.get_model(f"receptor and not ({selection})").atom])
            cmd.select("repair_selection", selection)
            cmd.wizard("mutagenesis")
            wizard = cmd.get_wizard()
            wizard.set_mode(res["residue"])
            wizard.do_select("repair_selection")
            candidates = []
            for state in range(1, cmd.count_states("mutation") + 1):
                model = {a.name: np.array(a.coord) for a in cmd.get_model("mutation", state).atom}
                absent = res["missing_atoms"]
                assert all(k in model for k in absent)
                # Anchor added atoms at the nearest retained side-chain atom.
                anchors = [k for k in native if k not in ["N", "C", "O", "OXT"] and k in model]
                anchor = min(
                    anchors, key=lambda k: min(np.linalg.norm(model[k] - model[n]) for n in absent)
                )
                delta = native[anchor] - model[anchor]
                added = {k: model[k] + delta for k in absent}
                agreement = float(np.mean([np.sum((model[k] - native[k]) ** 2) for k in anchors]))
                distances = np.linalg.norm(
                    np.array(list(added.values()))[:, None, :] - env[None, :, :], axis=2
                )
                # Soft heavy-atom overlap penalty; no drug coordinates or docking result used.
                clash = float(np.maximum(2.0 - distances, 0).sum())
                score = 100 * agreement + 50 * clash + 1e-5 * state
                candidates.append(
                    {
                        "state": state,
                        "anchor": anchor,
                        "retained_sidechain_msd": agreement,
                        "overlap_below_2A_sum": clash,
                        "minimum_other_residue_distance": float(distances.min()),
                        "score": score,
                        "added_atom_positions": {k: v.tolist() for k, v in added.items()},
                    }
                )
            chosen = min(candidates, key=lambda c: c["score"])
            cmd.set_wizard()
            records.append(
                {
                    **res,
                    "chosen": chosen,
                    "candidate_scores": [
                        {k: v for k, v in c.items() if k != "added_atom_positions"}
                        for c in candidates
                    ],
                }
            )
            print(
                preparation["id"],
                res["residue"],
                res["id"],
                "state",
                chosen["state"],
                "clash",
                round(chosen["overlap_below_2A_sum"], 3),
                flush=True,
            )
        output = {
            "method": "PyMOL backbone-dependent rotamers; retain every observed atom; choose by retained-atom agreement and protein-only overlap penalty",
            "pymol_version": cmd.get_version()[0],
            "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "ligand_used_for_selection": False,
            "residues": records,
        }
        (path.parent / "sidechain_models.json").write_text(json.dumps(output, indent=2))
    cmd.quit()


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    args = parser.parse_args()
    OUT = args.output_dir.resolve()
    main()
