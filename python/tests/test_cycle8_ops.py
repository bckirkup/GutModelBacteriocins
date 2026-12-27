"""Offline contract tests for Cycle 8 Batch operations and canary staging."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
for path in (str(EXPERIMENTS_DIR), str(REPO_ROOT / "python")):
    if path not in sys.path:
        sys.path.insert(0, path)

from cycle8_ops.batch_ops import (
    CPU_JOB_DEFINITION,
    batch_environment,
    execution_metadata_failures,
    readout_canary_command,
    render_input,
    repair_entries_by_index,
    sha256_text,
    strict_json,
    validate_launch_record_overwrite,
    validate_manifest_shape,
    validated_array_size,
    validated_path_segment,
    wave_spec,
)
from cycle8_ops.repair_jobs import submit_repair, validate_repair_request
from cycle8_ops.stage_canaries import CANARY_SEED_COUNT

EXECUTION_SHA = "5cef4d3617f26aee4b050fcdf96b39324a9a55b6"
CANARY_ROOT = REPO_ROOT / "experiments/cycle8_ops/canaries"


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_staged_canaries_have_twenty_unique_independent_seeds_and_matching_hashes():
    index = load_json(CANARY_ROOT / "CYCLE8_CANARY_STAGE_INDEX.json")
    assert index["submission_status"] == "STAGED_NOT_SUBMITTED"
    assert index["aws_mutation_performed"] is False
    assert {row["wave"] for row in index["canaries"]} == {"f2", "f4"}
    for row in index["canaries"]:
        assert row["total_arms"] == CANARY_SEED_COUNT
        assert row["validation"]["passed"] is True
        manifest_path = Path(row["manifest_path"])
        if not manifest_path.is_absolute():
            manifest_path = REPO_ROOT / manifest_path
        manifest = load_json(manifest_path)
        seeds = [int(arm["seed"]) for arm in manifest["arms"]]
        assert len(seeds) == CANARY_SEED_COUNT
        assert len(set(seeds)) == CANARY_SEED_COUNT
        assert seeds == sorted(seeds)
        assert seeds[-1] - seeds[0] == CANARY_SEED_COUNT - 1
        for arm in manifest["arms"]:
            config_path = manifest_path.parent / arm["relative_config_path"]
            config = json.loads(config_path.read_text(encoding="utf-8"))
            assert int(config["seed"]) == int(arm["seed"])
            assert sha256_text(strict_json(config)) == arm["config_sha256"]


def test_pure_layer2_subwaves_fail_closed_on_entrypoint_artifact_contract():
    root = REPO_ROOT / "experiments/wave_f2/prelaunch_cycle8/manifests"
    f2a = load_json(root / "manifest_f2a_knots_anoxic.json")
    validate_manifest_shape(f2a, "f2", EXECUTION_SHA)
    for name in ("manifest_f2b_spat_microscopy.json", "manifest_f2c_b4_v2_paired.json"):
        manifest = load_json(root / name)
        with pytest.raises(ValueError, match="pure Layer-2 sub-waves"):
            validate_manifest_shape(manifest, "f2", EXECUTION_SHA)


def test_render_input_enforces_exact_hash_and_backend_switch():
    config = {
        "seed": 7,
        "total_time": 60.0,
        "gpu_enabled": True,
        "oxygen.luminal_robin_enabled": True,
        "metabolism.uptake_limit": "delivery",
    }
    expected = sha256_text(strict_json(config))
    payload, payload_hash = render_input(config, expected, "arm", "f2")
    rendered = json.loads(payload)
    assert rendered["gpu_enabled"] is False
    assert len(payload_hash) == 64
    payload, _ = render_input(config, expected, "arm", "f4")
    assert json.loads(payload)["gpu_enabled"] is True
    with pytest.raises(ValueError, match="config sha256 mismatch"):
        render_input(config, "0" * 64, "arm", "f2")


def test_f4_render_input_fail_closed_outside_accepted_oxygen_robin_gate():
    config = {
        "seed": 7,
        "total_time": 60.0,
        "oxygen.luminal_robin_enabled": True,
        "metabolism.uptake_limit": "delivery",
    }
    expected = sha256_text(strict_json(config))
    render_input(config, expected, "arm", "f4")
    for key, value in (
        ("oxygen.luminal_robin_enabled", False),
        ("metabolism.uptake_limit", "none"),
    ):
        bad = dict(config, **{key: value})
        bad_hash = sha256_text(strict_json(bad))
        with pytest.raises(ValueError, match="amended F4 backend gate"):
            render_input(bad, bad_hash, "arm", "f4")


def metadata_for(spec: dict, job_id: str, backend: str) -> dict:
    return {
        "backend": backend,
        "delivery_mode": "delivery",
        "gpu_enabled": bool(spec["gpu_enabled"]),
        "omp_threads": str(spec["omp_threads"]),
        "mpi_ranks": str(spec["mpi_ranks"]),
        "hardware_queue": spec["queue"],
        "job_definition": CPU_JOB_DEFINITION,
        "batch_job_id": job_id,
    }


def test_execution_metadata_wrong_job_and_wrong_backend_fail_closed():
    cpu = wave_spec("f2")
    good = metadata_for(cpu, "job:0", "host")
    assert execution_metadata_failures(good, cpu, CPU_JOB_DEFINITION, "job:0") == []
    wrong_job = dict(good, batch_job_id="other-job")
    failures = execution_metadata_failures(wrong_job, cpu, CPU_JOB_DEFINITION, "job:0")
    assert any("batch_job_id" in failure for failure in failures)
    wrong_backend = dict(good, backend="device_delivery")
    failures = execution_metadata_failures(wrong_backend, cpu, CPU_JOB_DEFINITION, "job:0")
    assert any("backend" in failure for failure in failures)

    gpu = wave_spec("f4")
    gpu_good = metadata_for(gpu, "gpu-job", "host_forced_delivery")
    gpu_good["job_definition"] = "gutibm-cuda-campaign:17"
    assert execution_metadata_failures(gpu_good, gpu, "gutibm-cuda-campaign:17", "gpu-job") == []
    for bad_backend in ("host", "device_delivery"):
        wrong_gpu = dict(gpu_good, backend=bad_backend)
        failures = execution_metadata_failures(wrong_gpu, gpu, "gutibm-cuda-campaign:17", "gpu-job")
        assert any("backend" in failure for failure in failures)


def test_repair_request_rejects_out_of_bounds_indexes_before_mutation():
    launch = {
        "wave": "f2",
        "sub_waves": [{"sub_wave": "F2a_knots_anoxic", "array_size": 20}],
    }
    args = argparse.Namespace(
        wave="f2",
        sub_wave="F2a_knots_anoxic",
        index=[20],
        retry_attempts=3,
    )
    with pytest.raises(ValueError, match="outside array bounds"):
        validate_repair_request(args, launch)
    args.index = [19]
    context = validate_repair_request(args, launch)
    assert context["sub_record"]["array_size"] == 20


def test_canary_readout_requires_exact_success_count_and_zero_termination(tmp_path):
    records = [
        {
            "batch_status": "SUCCEEDED",
            "batch_run_ms": 3_600_000,
            "execution_metadata_failures": [],
            "scientific_integrity": {"termination_reason_code": 0, "final_n_total": 10, "failures": []},
        }
        for _ in range(20)
    ]
    collection = tmp_path / "collection.json"
    report = tmp_path / "readout.json"
    collection.write_text(json.dumps({"records": records}), encoding="utf-8")
    args = argparse.Namespace(collection=str(collection), expected_arms=20, report=str(report))
    result = readout_canary_command(args)
    assert result["passed"] is True
    assert result["readout_valid_arms"] == 20
    assert result["measured_instance_hours"] == pytest.approx(20.0)

    bad_records = list(records)
    bad_records[0] = dict(bad_records[0], batch_status="FAILED")
    collection.write_text(json.dumps({"records": bad_records}), encoding="utf-8")
    result = readout_canary_command(args)
    assert result["passed"] is False
    assert any("succeeded=19" in failure for failure in result["failures"])


def test_checkpoint_environment_is_explicit_and_ordered():
    spec = wave_spec("f4")
    without = batch_environment(spec, "in", "out", "jobdef", None)
    assert all(item["name"] != "CHECKPOINT_S3_PREFIX" for item in without)
    with_checkpoint = batch_environment(
        spec,
        "in",
        "out",
        "jobdef",
        "s3://bucket/ckpt",
        {"RESTART_INTERVAL_STEPS": "120", "CHECKPOINT_ARCHIVE_INTERVAL_STEPS": "1440"},
    )
    checkpoint = next(item for item in with_checkpoint if item["name"] == "CHECKPOINT_S3_PREFIX")
    assert checkpoint["value"] == "s3://bucket/ckpt"
    assert with_checkpoint.index(checkpoint) == 2
    values = {item["name"]: item["value"] for item in with_checkpoint}
    assert values["RESTART_INTERVAL_STEPS"] == "120"
    assert values["CHECKPOINT_ARCHIVE_INTERVAL_STEPS"] == "1440"


def test_launch_array_size_is_bounded_before_scan_or_collection_loops():
    assert validated_array_size(150, "F2a") == 150
    for bad in (-1, 10_001, "many"):
        with pytest.raises(ValueError, match="array_size"):
            validated_array_size(bad, "F2a")


def test_collection_subwave_path_segment_rejects_traversal_and_separators():
    assert validated_path_segment("F2a_knots_anoxic", "sub_wave") == "F2a_knots_anoxic"
    for bad in ("../escape", "a/b", "/tmp/x", ".."):
        with pytest.raises(ValueError, match="unsafe sub_wave path segment"):
            validated_path_segment(bad, "sub_wave")


def test_repair_records_from_another_launch_fail_collection_binding(tmp_path):
    foreign = tmp_path / "foreign_repair.json"
    foreign.write_text(
        json.dumps(
            {
                "schema_version": "cycle8_batch_repair_record.v1",
                "launch_id": "other-launch",
                "wave": "f2",
                "repairs": [],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="launch_id does not match"):
        repair_entries_by_index([str(foreign)], {"launch_id": "this-launch", "wave": "f2"})
    assert repair_entries_by_index([], {"launch_id": "this-launch", "wave": "f2"}) == {}


def test_checkpointed_launch_repairs_restart_from_step_zero_without_checkpoint_env():
    spec = wave_spec("f4")
    launch = {"execution_sha": EXECUTION_SHA, "launch_id": "launch"}
    sub_record = {
        "sub_wave": "F4a",
        "input_prefix": "s3://inputs/prefix",
        "checkpointing_enabled": True,
        "checkpoint_prefix": "s3://outputs/ckpt",
        "checkpoint_options": {"RESTART_INTERVAL_STEPS": "120"},
        "arm_ids": ["arm0"],
    }
    repair = submit_repair(
        None,
        None,
        launch=launch,
        sub_record=sub_record,
        index=0,
        repair_iteration=1,
        spec=spec,
        job_definition="jobdef",
        retry_attempts=None,
        dry_run=True,
    )
    assert repair["checkpointing_enabled"] is False
    assert repair["checkpoint_prefix"] is None
    assert repair["checkpoint_options"] == {}
    assert "restart_from_step0" in repair["checkpoint_policy"]


def test_launch_record_overwrite_guard_protects_submitted_live_records(tmp_path):
    live = tmp_path / "live.json"
    live.write_text(
        json.dumps(
            {
                "schema_version": "cycle8_batch_launch_record.v1",
                "sub_waves": [{"submitted": True}],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="submitted Batch jobs"):
        validate_launch_record_overwrite(live)

    dry = tmp_path / "dry.json"
    dry.write_text(
        json.dumps(
            {
                "schema_version": "cycle8_batch_launch_record.v1",
                "sub_waves": [{"submitted": False}],
            }
        ),
        encoding="utf-8",
    )
    validate_launch_record_overwrite(dry)
    validate_launch_record_overwrite(tmp_path / "new.json")


def test_f4b_subwaves_are_launchable_but_unknown_f4_subwaves_fail_closed():
    base = {
        "schema_version": "wave_f4_gpu_batch_manifest.v1",
        "upstream_git_sha": EXECUTION_SHA,
        "pending_wave_f0_lock": False,
        "total_arms": 0,
        "arms": [],
        "compute": {"job_queue": "gutibm-gpu-campaign"},
    }
    for sub_wave in ("F4a", "F4b_primary", "F4b_interaction"):
        validate_manifest_shape(dict(base, sub_wave=sub_wave), "f4", EXECUTION_SHA)
    with pytest.raises(ValueError, match="unsupported Wave F4 sub-wave"):
        validate_manifest_shape(dict(base, sub_wave="F4c"), "f4", EXECUTION_SHA)
