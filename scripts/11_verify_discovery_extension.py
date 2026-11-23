"""
Author: Alexander Rahman
Purpose: Verify cell alignment, metrics, training inputs and model artifacts for stages 07–10.
Inputs: Completed benchmark, donor-removal, descriptive marker and model artifacts.
Outputs: Checksum manifest, dependency-source records and discovery verification JSON.
"""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/benchmarks/original_counts_v2"
RUN = ROOT / "results/benchmarks/scanorama_genorefine_v1"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(16 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    meta = pd.read_csv(BASE / "cell_metadata.csv", index_col=0)
    assert meta.equals(pd.read_csv(RUN / "cell_metadata.csv", index_col=0))
    assert len(meta) == 39030 and meta.index.is_unique and meta.donor_id.nunique() == 11
    metrics = pd.read_csv(RUN / "comparison_metrics.csv").set_index("method")
    names = {
        "pca": "PCA",
        "harmony": "Harmony",
        "scanorama": "Scanorama",
        "scanorama_genorefine": "Scanorama + GenoRefine",
    }
    assert set(metrics.index) == set(names.values())
    for stem, name in names.items():
        folder = BASE if stem in ["pca", "harmony"] else RUN
        z = np.load(folder / f"{stem}.npy")
        assert z.shape == (39030, 30) and np.isfinite(z).all()
        labels = pd.read_csv(RUN / "evaluation" / f"{stem}_clusters.csv", index_col=0).iloc[:, 0]
        assert labels.index.equals(meta.index)
        ari = adjusted_rand_score(meta.cell_type_major, labels)
        assert abs(ari - metrics.loc[name, "annotation_ari"]) < 1e-10
        sampled = pd.read_csv(RUN / "evaluation" / f"{stem}_sampled_silhouettes.csv", index_col=0)
        assert sampled.index.equals(meta.index[np.load(BASE / "metric_sample_indices.npy")])
        counts = pd.read_csv(RUN / "evaluation" / f"{stem}_cluster_donor_counts.csv", index_col=0)
        assert counts.to_numpy().sum() == 39030
        assert counts.sum().sort_index().equals(meta.donor_id.value_counts().sort_index())
        boot = pd.read_csv(RUN / "evaluation" / f"{stem}_donor_bootstrap.csv")
        assert len(boot) == 1000 and np.isfinite(boot.to_numpy()).all()
    for stem, report in [
        ("scanorama", "scanorama_run.json"),
        ("scanorama_genorefine", "genorefine_run.json"),
    ]:
        result = json.loads((RUN / report).read_text())
        assert result["status"] == "complete" and not result["validation_used"]
        assert sha(RUN / f"{stem}.npy") == result["output_sha256"]
    # Confirm the study model trained on all 39,030 discovery cells in their recorded order.
    training = pd.read_csv(RUN / "models/training_cell_indices.csv").iloc[:, 0].to_numpy()
    assert np.array_equal(training, np.arange(39030))
    assert np.isfinite(np.load(RUN / "genomap_transfer.npy")).all()
    assert (RUN / "models/model_final.h5").stat().st_size > 0
    records = json.loads((RUN / "dependency_source_hashes.json").read_text())
    expected = {
        "genomap/" + name
        for name in [
            "genomap.py",
            "utils/ConvIDEC.py",
            "utils/ConvDEC.py",
            "utils/FcDEC.py",
            "utils/gTraj_utils.py",
        ]
    }
    assert {row["path"] for row in records} == expected
    assert all(len(row["sha256"]) == 64 for row in records)
    removal = pd.read_csv(RUN / "donor_removal/donor_removal_metrics.csv")
    assert len(removal) == 44 and removal.groupby("method").removed_donor.nunique().eq(11).all()
    for row in removal.itertuples():
        assert row.retained_cells == int(meta.donor_id.ne(row.removed_donor).sum())
    marker_dir = ROOT / "results/discovery/descriptive_markers_v1"
    marker_summary = json.loads((marker_dir / "summary.json").read_text())
    assert marker_summary["complete"] and not marker_summary["config"]["validation_used"]
    statuses = pd.read_csv(marker_dir / "cluster_status.csv")
    for stem in ["scanorama", "scanorama_genorefine"]:
        assert len(statuses[statuses.method.eq(stem)]) == metrics.loc[names[stem], "clusters"]
        top = pd.read_csv(marker_dir / f"{stem}_top_markers.csv")
        assert top.paired_donors.ge(3).all() and top.candidate.all()
        assert top.donor_direction_fraction.ge(0.7).all()
    manifest = []
    paths = list(RUN.rglob("*")) + list(marker_dir.rglob("*"))
    paths += [
        p for p in (ROOT / "scripts").glob("*.py") if p.name[:2] in ["07", "08", "09", "10", "11"]
    ]
    for path in sorted(paths):
        if path.is_file() and path.name not in ["artifact_manifest.csv", "verification.json"]:
            manifest.append(
                {
                    "path": str(path.relative_to(ROOT)),
                    "bytes": path.stat().st_size,
                    "sha256": sha(path),
                }
            )
    pd.DataFrame(manifest).to_csv(RUN / "artifact_manifest.csv", index=False)
    report = {
        "checks_passed": True,
        "cells": 39030,
        "donors": 11,
        "methods": list(names.values()),
        "embedding_shape_and_finiteness": True,
        "cell_alignment": True,
        "metric_ari_recomputed": True,
        "metric_sample_alignment": True,
        "embedding_checksums": True,
        "training_all_discovery_cells": True,
        "donor_removal_runs": 44,
        "descriptive_markers_checked": True,
        "artifacts_hashed": len(manifest),
        "validation_used": False,
        "external_validation_complete": False,
    }
    (RUN / "verification.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
