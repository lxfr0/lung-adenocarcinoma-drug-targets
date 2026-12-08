"""Render the exact Figure 5b,c poses in their CXCR4 pockets using PyMOL 3.1.9.

Run with a Python interpreter containing PyMOL and NumPy, supplying the
Scientific Reports results directory when it differs from the default.
No structures are translated, aligned, or minimized.

Author: Alexander Rahman
"""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pymol
from pymol import cmd


EXPERIMENTAL = "reference"
DOCKED = "closest"
RECEPTOR = "cxcr4"
MATTE_BLUE = [0.09, 0.36, 0.59]
NATIVE_GRAY = [0.64, 0.68, 0.72]
POCKET_BROWN = [0.66, 0.48, 0.30]
POCKET_OXYGEN = [0.73, 0.23, 0.23]


def matching_row(path, **fields):
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle)
                if all(row[key] == value for key, value in fields.items())]
    if len(rows) != 1:
        raise ValueError(f"Expected one metadata row in {path} with {fields}, got {len(rows)}")
    return rows[0]


def coordinates(sdf):
    lines = sdf.splitlines()
    count = int(lines[3][0:3])
    return np.array([
        [float(line[i:i + 10]) for i in (0, 10, 20)]
        for line in lines[4:4 + count]
    ])


def exact_vina_model(path, template, mode, expected_score):
    """Render the selected ordered heavy-atom coordinates on the reference graph."""
    count = len(coordinates(template))
    for model in path.read_text().split("ENDMDL"):
        rows = model.strip().splitlines()
        if not rows or rows[0].split() != ["MODEL", str(mode)]:
            continue
        score, = [float(line.split()[3]) for line in rows if line.startswith("REMARK VINA RESULT:")]
        if not np.isclose(score, expected_score):
            raise ValueError(f"Unexpected score for Vina mode {mode} in {path}")
        atom_positions = {
            int(line[6:11]): [float(line[i:i + 8]) for i in (30, 38, 46)]
            for line in rows if line.startswith(("ATOM  ", "HETATM"))
            and line.split()[-1] not in {"H", "HD"}
        }
        if set(atom_positions) != set(range(1, count + 1)):
            raise ValueError(f"Incorrect heavy-atom numbering for Vina mode {mode} in {path}")
        sdf = template.splitlines()
        for index, line in enumerate(sdf[4:4 + count], 1):
            sdf[index + 3] = "".join(f"{value:10.4f}" for value in atom_positions[index]) + line[30:]
        return "\n".join(sdf) + "\n"
    raise ValueError(f"Missing Vina mode {mode} in {path}")


def verified_pose(selection, expected):
    points = cmd.get_model(selection).get_coord_list()
    if np.shape(points) != expected.shape or not np.allclose(points, expected, atol=0.0001, rtol=0):
        raise ValueError(f"PyMOL changed heavy-atom order or coordinates in {selection}")
    return cmd.get_model(selection).atom


def verify_receptor_frame(pdb, pdbqt):
    """Confirm identical heavy-atom coordinates despite PDBQT renumbering."""
    prepared = Counter(line[30:54] for line in pdb.read_text().splitlines()
                       if line.startswith("ATOM") and line[76:78].strip() != "H")
    docked = Counter(line[30:54] for line in pdbqt.read_text().splitlines()
                     if line.startswith("ATOM") and line.split()[-1] not in {"H", "HD"})
    if not prepared or prepared != docked:
        raise ValueError(f"Receptor heavy-atom coordinates differ in {pdb} and {pdbqt}")


def load_panel(receptor, reference_sdf, docked_sdf):
    cmd.reinitialize()
    cmd.load(str(receptor), RECEPTOR)
    cmd.read_molstr(reference_sdf, EXPERIMENTAL)
    cmd.read_molstr(docked_sdf, DOCKED)
    verified_pose(EXPERIMENTAL, coordinates(reference_sdf))
    docked_atoms = verified_pose(DOCKED, coordinates(docked_sdf))
    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("ambient", 0.55)
    cmd.set("specular", 0.25)
    cmd.set_color("measured_blue", MATTE_BLUE)
    cmd.set_color("experimental_gray", NATIVE_GRAY)
    cmd.set_color("pocket_brown", POCKET_BROWN)
    cmd.set_color("pocket_oxygen", POCKET_OXYGEN)
    cmd.set_color("receptor_gray", [0.63, 0.69, 0.74])
    cmd.set_color("ink", [0.16, 0.20, 0.25])
    cmd.show("cartoon", RECEPTOR)
    cmd.color("receptor_gray", RECEPTOR)
    cmd.set("cartoon_transparency", 0.84, RECEPTOR)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.show("sticks", f"{EXPERIMENTAL} or {DOCKED}")
    cmd.set("stick_radius", 0.19, EXPERIMENTAL)
    cmd.set("stick_radius", 0.21, DOCKED)
    cmd.color("experimental_gray", EXPERIMENTAL)
    cmd.color("measured_blue", DOCKED)
    cmd.set("label_color", "ink")
    cmd.set("label_font_id", 7)
    cmd.set("label_size", 40)
    cmd.set("label_outline_color", "white")
    cmd.set("label_shadow_mode", 0)
    return docked_atoms


def show_residue(number, label, atom, offset):
    residue = f"{RECEPTOR} and chain R and resi {number}"
    side_chain = f"{residue} and not name N+C+O+OXT"
    target = f"{residue} and name {atom}"
    if cmd.count_atoms(target) != 1:
        raise ValueError(f"Expected one receptor label atom at {target}")
    cmd.show("sticks", f"{side_chain} and not elem H")
    cmd.set("stick_radius", 0.15, side_chain)
    cmd.color("pocket_brown", side_chain)
    cmd.color("pocket_oxygen", f"{side_chain} and elem O")
    return label, np.array(cmd.get_atom_coords(target)), offset, 40


def show_contact(name, oxygen, atom_index, docked_atoms, expected, offset):
    nitrogen = f"{DOCKED} and index {docked_atoms[atom_index].index}"
    if docked_atoms[atom_index].symbol != "N":
        raise ValueError(f"Expected a ligand nitrogen for {name}")
    distance = cmd.get_distance(nitrogen, oxygen)
    if not np.isclose(distance, expected, atol=0.0002, rtol=0):
        raise ValueError(f"Unexpected contact for {name}: {distance:.6f} angstrom")
    cmd.distance(name, nitrogen, oxygen, mode=0)
    cmd.set("dash_color", "ink", name)
    cmd.set("dash_width", 2.7, name)
    cmd.set("dash_gap", 0.16, name)
    cmd.set("dash_length", 0.24, name)
    cmd.hide("labels", name)
    midpoint = (np.array(cmd.get_atom_coords(nitrogen)) + cmd.get_atom_coords(oxygen)) / 2
    return distance, (f"{distance:.2f}", midpoint, offset, 37)


def render(selection, path, rotation, labels):
    cmd.viewport(1440, 920)
    cmd.orient(f"{EXPERIMENTAL} or {DOCKED}")
    for axis, degrees in rotation:
        cmd.turn(axis, degrees)
    cmd.zoom(selection, 2.1, complete=1)
    cmd.clip("slab", 25)
    camera_frame = np.array(cmd.get_view()[:9]).reshape(3, 3)
    for index, (label, anchor, offset, size) in enumerate(labels):
        # Shift annotations in the view plane and bring them in front of the
        # scene. Molecular sticks and contact dashes retain native positions.
        position = np.asarray(anchor) + camera_frame @ np.array([*offset, 8.0])
        name = f"panel_label_{index}"
        cmd.pseudoatom(name, pos=position.tolist(), label=label)
        cmd.hide("everything", name)
        cmd.show("labels", name)
        cmd.set("label_size", size, name)
    cmd.deselect()
    cmd.png(str(path), width=1440, height=920, dpi=450, ray=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    parser.add_argument("--mavorixafor-receptor-pdb", type=Path,
                        default=Path(__file__).with_name("frozen_8zpm") / "receptor_completed.pdb")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "results/figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    pymol.finish_launching(["pymol", "-cq"])

    mavo = args.results / "90_docking"
    mavo_inputs = mavo / "CXCR4_mavorixafor_8ZPM"
    mavo_row = matching_row(mavo / "run_metrics.csv", seed="29")
    mode = int(mavo_row["best_sampled_mode"])
    rmsd = float(mavo_row["best_sampled_rmsd_A"])
    if mode != 13 or not np.isclose(rmsd, 1.05219558, atol=1e-7):
        raise ValueError("Figure 5b metadata differs from seed 29, mode 13")
    mavo_reference = (mavo_inputs / "experimental_ligand.sdf").read_text()
    mavo_pose = exact_vina_model(mavo_inputs / "runs/pH7p4/29/poses.pdbqt", mavo_reference,
                                mode, float(mavo_row["best_sampled_score_kcal_mol"]))
    verify_receptor_frame(args.mavorixafor_receptor_pdb, mavo_inputs / "receptor.pdbqt")
    load_panel(args.mavorixafor_receptor_pdb, mavo_reference, mavo_pose)
    mavo_labels = [
        show_residue(94, "Trp94", "CZ2", (2.8, -0.9)),
        show_residue(97, "Asp97", "OD2", (-3.0, 0.5)),
        show_residue(296, "Glu288", "OE2", (-3.0, -2.0)),
    ]
    render(f"({EXPERIMENTAL} or {DOCKED} or ({RECEPTOR} and chain R and resi 94+97+296))",
           args.output / "fig5b_mavorixafor_pocket.png", [("x", -20), ("y", 10)], mavo_labels)
    print(f"Mavorixafor, seed 29, mode {mode}, fixed-frame RMSD {rmsd:.6f} angstrom")

    pleri_inputs = args.results / "91_plerixafor"
    ensemble = args.results / "94_plerixafor_ring_ensemble"
    pleri_row = matching_row(ensemble / "selected_pose_metrics.csv", selection="closest_returned")
    if (pleri_row["variant"], pleri_row["seed"], pleri_row["mode"]) != ("conformer_14", "29", "4"):
        raise ValueError("Figure 5c metadata differs from conformer 14, seed 29, mode 4")
    pleri_reference = (pleri_inputs / "experimental_ligand.sdf").read_text()
    pleri_pose = (ensemble / "closest_returned.sdf").read_text()
    mappings = [entry["symmetry_maps"] for entry in
                json.loads((pleri_inputs / "preparation_manifest.json").read_text())["variants"]
                if entry["id"] == "linker_N_plus4"]
    errors = coordinates(pleri_pose)[np.array(mappings[0])] - coordinates(pleri_reference)
    pleri_rmsd = np.sqrt(np.square(errors).sum(axis=2).mean(axis=1).min())
    if not np.isclose(pleri_rmsd, float(pleri_row["fixed_frame_rmsd_A"]), atol=0.0001):
        raise ValueError("Figure 5c RMSD differs from the run metric")
    verify_receptor_frame(pleri_inputs / "receptor_completed.pdb", ensemble / "receptor.pdbqt")
    atoms = load_panel(pleri_inputs / "receptor_completed.pdb", pleri_reference, pleri_pose)
    pleri_labels = [
        show_residue(270, "Asp262", "CG", (-2.6, -1.3)),
        show_residue(296, "Glu288", "CD", (4.25, 1.8)),
    ]
    asp, asp_label = show_contact("asp_contact", f"{RECEPTOR} and chain R and resi 270 and name OD2",
                                 30, atoms, 3.1302043, (-0.8, 0.75))
    glu, glu_label = show_contact("glu_contact", f"{RECEPTOR} and chain R and resi 296 and name OE2",
                                 34, atoms, 3.2375931, (-0.1, 0.6))
    render(f"({EXPERIMENTAL} or {DOCKED} or ({RECEPTOR} and chain R and resi 270+296))",
           args.output / "fig5c_plerixafor_pocket.png", [("x", 15), ("y", -10)],
           [*pleri_labels, asp_label, glu_label])
    print(f"Plerixafor, conformer 14, seed 29, mode 4, fixed-frame RMSD {pleri_rmsd:.6f} angstrom")
    print(f"Closest charged N–O contacts: Asp262 {asp:.6f}; Glu288 {glu:.6f} angstrom")
    cmd.quit()


if __name__ == "__main__":
    main()
