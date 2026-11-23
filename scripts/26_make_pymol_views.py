"""
Author: Alexander Rahman
Purpose: Render experimental complexes and evaluated top-ranked ligand poses in PyMOL.
Inputs: Preparation manifest, experimental coordinates and evaluated seed-11 pose files when available.
Outputs: PNG figures, PSE sessions, PML launchers and view metadata in the pymol subfolder.
"""

from pathlib import Path
import argparse, json
import pymol

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/redocking_v1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results/docking/redocking_v1")
    args = parser.parse_args()
    OUT = args.output_dir.resolve()
    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd

    pairs = json.loads((OUT / "preparation_manifest.json").read_text())
    evaluated = (
        json.loads((OUT / "evaluation.json").read_text())
        if (OUT / "evaluation.json").exists()
        else {"pairs": []}
    )
    # Overlay only poses that have a completed fixed-frame evaluation.
    evaluated_ids = {p["pair"] for p in evaluated["pairs"]}
    images = OUT / "pymol"
    images.mkdir(exist_ok=True)
    for pair in pairs:
        if args.pair and args.pair != pair["id"]:
            continue
        folder = OUT / pair["id"]
        cmd.reinitialize()
        receptor = folder / (
            "receptor_completed.pdb"
            if (folder / "receptor_completed.pdb").exists()
            else "receptor_heavy.pdb"
        )
        cmd.load(str(receptor), "receptor")
        cmd.load(str(folder / "experimental_ligand.sdf"), "native_ligand")
        cmd.hide("everything")
        cmd.show("cartoon", "receptor")
        cmd.color("gray75", "receptor")
        cmd.set("cartoon_transparency", 0.65)
        cmd.select("pocket", "byres (receptor within 5 of native_ligand)")
        cmd.show("sticks", "pocket")
        cmd.set("stick_radius", 0.12, "pocket")
        cmd.color("gray70", "pocket and elem C")
        cmd.color("blue", "pocket and elem N")
        cmd.color("red", "pocket and elem O")
        cmd.color("yellow", "pocket and elem S")
        cmd.show("sticks", "native_ligand")
        cmd.set("stick_radius", 0.24, "native_ligand")
        cmd.color("orange", "native_ligand and elem C")
        cmd.color("blue", "native_ligand and elem N")
        cmd.color("red", "native_ligand and elem O")
        cmd.color("green", "native_ligand and elem F+Cl")
        repaired = pair.get("receptor_chemistry_audit", {}).get("modeled_atoms", [])
        if repaired:
            selections = [
                f"(receptor and chain {a['chain']} and resi {a['residue']} and name {a['name']})"
                for a in repaired
            ]
            cmd.select("modeled_atoms", " or ".join(selections))
            cmd.color("violet", "modeled_atoms and pocket")
        docked = pair["id"] in evaluated_ids
        if docked:
            cmd.load(str(folder / "top_scoring_seed11.sdf"), "docked_top_seed11")
            cmd.show("sticks", "docked_top_seed11")
            cmd.color("cyan", "docked_top_seed11 and elem C")
            cmd.load(str(folder / "best_rmsd_seed11.sdf"), "docked_best_rmsd_seed11")
            cmd.disable("docked_best_rmsd_seed11")
        for residue in sorted(
            pair["experimental_contacts_5A"], key=lambda r: r["minimum_distance"]
        )[:5]:
            selection = (
                f"receptor and chain {residue['chain']} and resi {residue['id']} and name CA"
            )
            cmd.label(selection, f'"{residue["residue"]}{residue["id"]}"')
        cmd.set("label_color", "gray20")
        cmd.set("label_size", 17)
        cmd.set("label_outline_color", "white")
        cmd.bg_color("white")
        cmd.set("orthoscopic", 1)
        cmd.set("ray_opaque_background", 1)
        cmd.set("ray_shadows", 0)
        cmd.orient("native_ligand")
        cmd.zoom("native_ligand", 8)
        cmd.deselect()
        session = images / (pair["id"] + ".pse")
        cmd.save(str(session))
        cmd.png(
            str(images / (pair["id"] + ".png")), width=1000, height=720, dpi=150, ray=1, quiet=1
        )
        (images / (pair["id"] + ".pml")).write_text(
            "# Open this script in PyMOL. Orange: experimental ligand; cyan: evaluated top-scoring seed-11 pose when available; violet: modeled pocket atoms.\nload "
            + session.as_posix()
            + "\n"
        )
        metadata = {
            "pair": pair["id"],
            "pymol_version": cmd.get_version()[0],
            "contains_evaluated_docking": docked,
            "display": "Orange: experimental ligand carbon; gray: receptor; violet: modeled pocket atoms"
            + ("; cyan: top-scoring primary seed-11 docking pose" if docked else ""),
            "best_rmsd_pose_loaded_but_hidden": docked,
            "representative_seed": 11 if docked else None,
            "session": str(session.relative_to(OUT)),
        }
        (images / (pair["id"] + "_view.json")).write_text(json.dumps(metadata, indent=2))
        print("Saved", pair["id"], "docking included", docked, flush=True)
    cmd.quit()


if __name__ == "__main__":
    main()
