"""Regression tests for the Wave F4b production final validator."""

from __future__ import annotations

import sys
from pathlib import Path

import h5py
import pytest

from gut_ibm_tools.path_utils import PathValidationError

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "experiments" / "wave_f4"))

import validate_f4b_final_readout as validation

SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
DIGEST = "sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"
BACKEND = "host_forced_delivery"


def _write_provenance_h5(path: Path, *, job_id: str = "parent:0") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        group = handle.create_group("run_provenance")
        group.create_dataset("git_sha", data=SHA)
        group.create_dataset("container_image_digest", data=DIGEST)
        group.create_dataset("chemistry_placement", data=BACKEND)
        group.create_dataset("job_id", data=job_id)
        group.create_dataset("termination_reason_code", data=0)
        group.create_dataset("termination_step", data=14400)
        group.create_dataset("termination_time", data=864000.0)


def _inputs(tmp_path: Path, *, array_size: int = 1) -> tuple[dict, dict, Path]:
    root = tmp_path / "collection"
    h5_path = root / "h5" / "f4b_primary" / "000.h5"
    _write_provenance_h5(h5_path)
    collection = {
        "complete": True,
        "failure_count": 0,
        "readout_valid_arm_count": 1,
        "launch_id": "test",
        "records": [
            {
                "arm_id": "arm0",
                "sub_wave": "F4b_primary",
                "index": 0,
                "batch_status": "SUCCEEDED",
                "batch_job_id": "parent:0",
                "repair_count": 0,
                "batch_run_ms": 3_600_000,
                "h5_path": str(h5_path),
                "output_object": {"size_bytes": 10},
                "execution_metadata": {
                    "backend": BACKEND,
                    "job_definition": "jd:1",
                    "batch_job_id": "parent:0",
                },
                "scientific_integrity": {
                    "failures": [],
                    "conservation_ok": True,
                    "termination_reason_code": 0,
                    "summary_first_step": 0,
                    "summary_final_step": 14400,
                    "summary_missing_rows": 0,
                    "final_n_total": 10,
                },
            }
        ],
        "sub_wave_summaries": {"F4b_primary": {"checkpoints": {"object_count": 0}}},
    }
    launch = {
        "sub_waves": [
            {
                "sub_wave": "F4b_primary",
                "array_size": array_size,
                "parent_job_id": "parent",
                "job_definition": "jd:1",
            }
        ]
    }
    return collection, launch, root


def _validate(collection: dict, launch: dict, root: Path, *, expected_total_arms: int = 1) -> dict:
    return validation.validate_collection(
        collection,
        launch,
        expected_execution_sha=SHA,
        expected_image_digest=DIGEST,
        expected_backend=BACKEND,
        expected_horizon_step=14400,
        expected_horizon_time_s=864000.0,
        spot_rate_per_gpu_hour=0.42,
        collection_dir=root,
        expected_total_arms=expected_total_arms,
    )


def test_validate_collection_rejects_canary_scale_launch(tmp_path: Path) -> None:
    collection, launch, root = _inputs(tmp_path)

    report = _validate(collection, launch, root, expected_total_arms=280)

    assert report["passed"] is False
    assert any("production expected_total_arms=280" in failure for failure in report["failures"])


def test_validate_collection_rejects_h5_outside_collection_root(tmp_path: Path) -> None:
    collection, launch, root = _inputs(tmp_path)
    outside = tmp_path / "outside.h5"
    _write_provenance_h5(outside)
    collection["records"][0]["h5_path"] = str(outside)

    with pytest.raises(PathValidationError, match="outside trusted root"):
        _validate(collection, launch, root)


def test_validate_collection_accepts_one_valid_production_scale_record(tmp_path: Path) -> None:
    collection, launch, root = _inputs(tmp_path)

    report = _validate(collection, launch, root, expected_total_arms=1)

    assert report["passed"] is True
    assert report["validated_arm_count"] == 1
