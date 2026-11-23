"""
Author: Alexander Rahman
Purpose: Prepare neutral histidine-state AutoGrid input files for both CXCR4 complexes.
Inputs: Stage 28 receptors/ligands/boxes and the AutoGrid v4.2.9 bound-state parameter library.
Outputs: Four grid parameter sets and autogrid_input_manifest.json.
"""

from pathlib import Path
from docking_tools import autogrid_source
import json, math, shutil, hashlib

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/docking/cxcr4_revision_v2"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def atom_types(p):
    return sorted(
        {s.split()[-1] for s in p.read_text().splitlines() if s.startswith(("ATOM  ", "HETATM"))}
    )


def main():
    records = []
    for target in ["mavorixafor_8ZPM", "IT1t_3ODU"]:
        folder = OUT / target
        box = {
            line.split("=")[0].strip(): float(line.split("=")[1])
            for line in (folder / "box.txt").read_text().splitlines()
        }
        # Round each grid extent up to an even number of intervals at the fixed spacing.
        spacing = 0.375
        npts = [2 * math.ceil(box["size_" + a] / spacing / 2) for a in "xyz"]
        center = [box["center_" + a] for a in "xyz"]
        for state in ["HIE", "HID"]:
            dest = folder / "maps" / state
            dest.mkdir(parents=True, exist_ok=True)
            shutil.copy2(folder / f"receptor_{state}.pdbqt", dest / "receptor.pdbqt")
            shutil.copy2(folder / "ligand.pdbqt", dest / "ligand.pdbqt")
            parameter_source = autogrid_source() / "ad4_shared/AD4.1_bound.dat"
            shutil.copy2(parameter_source, dest / "AD4.1_bound.dat")
            rt = atom_types(dest / "receptor.pdbqt")
            lt = atom_types(dest / "ligand.pdbqt")
            content = [
                "parameter_file AD4.1_bound.dat",
                "npts " + " ".join(map(str, npts)),
                "gridfld receptor.maps.fld",
                f"spacing {spacing}",
                "receptor_types " + " ".join(rt),
                "ligand_types " + " ".join(lt),
                "receptor receptor.pdbqt",
                "gridcenter " + " ".join(map(str, center)),
                "smooth 0.5",
                *["map receptor." + t + ".map" for t in lt],
                "elecmap receptor.e.map",
                "dsolvmap receptor.d.map",
                "dielectric -0.1465",
            ]
            (dest / "receptor.gpf").write_text("\n".join(content) + "\n")
            records.append(
                {
                    "complex": target,
                    "state": state,
                    "status": "input_only_no_maps_generated",
                    "grid_center": center,
                    "npts": npts,
                    "spacing_A": spacing,
                    "box_extent_A": [n * spacing for n in npts],
                    "original_box_extent_A": [box["size_" + a] for a in "xyz"],
                    "ligand_atom_types": lt,
                    "input_sha256": {
                        str(p.relative_to(ROOT)): sha(p)
                        for p in [
                            dest / "receptor.pdbqt",
                            dest / "ligand.pdbqt",
                            dest / "AD4.1_bound.dat",
                            dest / "receptor.gpf",
                        ]
                    },
                }
            )
    (OUT / "autogrid_input_manifest.json").write_text(json.dumps(records, indent=2))
    print("Prepared four GPF input folders. No AutoGrid maps or AD4 runs were generated.")


if __name__ == "__main__":
    main()
