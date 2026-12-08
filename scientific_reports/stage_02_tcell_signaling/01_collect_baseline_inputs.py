"""
Author: Alexander Rahman
Purpose: Prepare the discovery and cohort-recurrence handoff from regenerated baseline outputs.
"""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import shutil


ROOT = Path(__file__).resolve().parents[1]
DISCOVERY = "results/biology/cellphonedb_v5_discovery_v1"
RECURRENCE = "results/validation/luad_multicohort_v1"
DISCOVERY_FILES = (
    "t_cell_exploratory_calls.csv",
    "statistical_analysis_means_kim_luad.txt",
    "statistical_analysis_deconvoluted_kim_luad.txt",
)
RECURRENCE_FILES = ("all_donor_edge_detection.csv", "study_edge_recurrence.csv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-project", type=Path, default=ROOT.parent)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data/baseline_snapshot")
    args = parser.parse_args()
    project = args.baseline_project
    discovery = project / DISCOVERY
    recurrence = project / RECURRENCE

    script = ROOT.parent / "scripts/38_link_cellphonedb_dgidb.py"
    spec = spec_from_file_location("baseline_endpoint_audit", script)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    module.CALLS = discovery / DISCOVERY_FILES[0]
    module.PVALUES = discovery / "statistical_analysis_pvalues_kim_luad.txt"
    module.DATABASE = project / "data/external/cellphonedb_v5/cellphonedb.zip"
    _, _, proxies = module.endpoint_evidence()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for directory, files in ((discovery, DISCOVERY_FILES), (recurrence, RECURRENCE_FILES)):
        for name in files:
            shutil.copy2(directory / name, args.output_dir / name)
    module.write_rows(
        args.output_dir / "excluded_nonprotein_proxies.csv",
        proxies,
        fields=["id_cp_interaction", "side", "partner", "reason"],
    )
    print(f"Wrote the baseline handoff to {args.output_dir}")


if __name__ == "__main__":
    main()
