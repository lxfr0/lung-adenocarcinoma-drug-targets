"""
Author: Alexander Rahman
Purpose: Draw fixed-seed CXCR4 sensitivity and transfer-control comparisons in PyMOL.
Inputs: Experimental ligands, baseline Vina and revised Vinardo poses, protocol summaries.
Outputs: Annotated PNGs, PSE sessions, PML launchers and a view manifest.
"""

from pathlib import Path
import json
import pymol

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"


def main():
    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd

    dest = OUT / "pymol"
    dest.mkdir(exist_ok=True)
    records = []
    for target in ["mavorixafor_8ZPM", "IT1t_3ODU"]:
        folder = OUT / target
        cmd.reinitialize()
        cmd.load(str(folder / "receptor_completed.pdb"), "receptor")
        cmd.load(str(folder / "experimental_ligand.sdf"), "experimental")
        cmd.hide("everything")
        cmd.show("cartoon", "receptor")
        cmd.color("gray80", "receptor")
        cmd.set("cartoon_transparency", 0.75)
        cmd.select("pocket", "byres (receptor within 5 of experimental)")
        cmd.show("sticks", "pocket")
        cmd.set("stick_radius", 0.11, "pocket")
        cmd.color("gray65", "pocket and elem C")
        cmd.color("blue", "pocket and elem N")
        cmd.color("red", "pocket and elem O")
        cmd.color("yellow", "pocket and elem S")
        cmd.show("sticks", "experimental")
        cmd.set("stick_radius", 0.23, "experimental")
        cmd.color("orange", "experimental and elem C")
        cmd.color("blue", "experimental and elem N")
        cmd.color("red", "experimental and elem O")
        cmd.color("yellow", "experimental and elem S")
        # Use the same seed and receptor frame for the illustrative protocol overlays.
        if target == "mavorixafor_8ZPM":
            baseline = (
                ROOT / "results/docking/redocking_v1/CXCR4_mavorixafor_8ZPM/top_scoring_seed11.sdf"
            )
            revised = folder / "runs/vinardo_HIE/top_seed11.sdf"
            cmd.load(str(baseline), "baseline_Vina_seed11")
            cmd.load(str(revised), "revised_Vinardo_seed11")
            cmd.show("sticks", "baseline_Vina_seed11 or revised_Vinardo_seed11")
            cmd.color("cyan", "baseline_Vina_seed11 and elem C")
            cmd.color("forest", "revised_Vinardo_seed11 and elem C")
            cmd.disable("revised_Vinardo_seed11")
            for resi in ["97", "113", "289", "296"]:
                cmd.label("receptor and chain R and resi " + resi + " and name CA", "resn+resi")
        else:
            cmd.load(str(folder / "runs/vina_HIE/top_seed11.sdf"), "baseline_Vina_seed11")
            cmd.show("sticks", "baseline_Vina_seed11")
            cmd.color("cyan", "baseline_Vina_seed11 and elem C")
        cmd.bg_color("white")
        cmd.set("orthoscopic", 1)
        cmd.set("ray_opaque_background", 1)
        cmd.set("ray_shadows", 0)
        cmd.set("label_color", "gray20")
        cmd.set("label_size", 18)
        cmd.set("label_outline_color", "white")
        cmd.orient("experimental")
        cmd.zoom("experimental", 8)
        cmd.deselect()
        cmd.png(
            str(dest / (target + "_baseline.png")), width=1100, height=800, dpi=150, ray=1, quiet=1
        )
        if target == "mavorixafor_8ZPM":
            cmd.disable("baseline_Vina_seed11")
            cmd.enable("revised_Vinardo_seed11")
            cmd.png(
                str(dest / (target + "_vinardo.png")),
                width=1100,
                height=800,
                dpi=150,
                ray=1,
                quiet=1,
            )
        session = dest / (target + ".pse")
        cmd.save(str(session))
        (dest / (target + ".pml")).write_text(
            "# Orange: experimental; cyan: baseline Vina; green: revised Vinardo. Fixed seed 11. See protocol_summary.csv for the computed pose-recovery criteria.\nload "
            + session.as_posix()
            + "\n"
        )
        displayed = "vinardo_HIE" if target == "mavorixafor_8ZPM" else "vina_HIE"
        metrics = json.loads((folder / "evaluation.json").read_text())["summaries"]
        summary = next(row for row in metrics if row["protocol"] == displayed)
        records.append(
            {
                "complex": target,
                "seed": 11,
                "pymol_version": cmd.get_version()[0],
                "session": str(session.relative_to(ROOT)),
                "displayed_protocol": displayed,
                "passed": summary["meets_rule"],
                "no_coordinate_alignment": True,
                "note": "Protocol selection is recorded in selection_lock.json. The mavorixafor session opens on the Vinardo overlay.",
            }
        )
        print("Saved", target, flush=True)
    (dest / "view_manifest.json").write_text(json.dumps(records, indent=2))
    cmd.quit()


if __name__ == "__main__":
    main()
