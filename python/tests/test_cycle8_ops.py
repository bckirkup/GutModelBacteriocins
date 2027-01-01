"""Offline contract tests for Cycle 8 Batch operations and canary staging."""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
for path in (str(EXPERIMENTS_DIR), str(REPO_ROOT / "python")):
    if path not in sys.path:
        sys.path.insert(0, path)

from cycle8_ops import repair_jobs
from cycle8_ops.batch_ops import (
    ARCHIVAL_IMAGE,
    CPU_JOB_DEFINITION,
    LAYER2_WRAPPER_BINARY_SHA256,
    batch_environment,
    collect_layer2_arm_record,
    execution_metadata_failures,
    main,
    readout_canary_command,
    render_input,
    repair_entries_by_index,
    sha256_text,
    strict_json,
    submit_sub_wave,
    validate_launch_record_overwrite,
    validate_layer2_execution_metadata,
    validate_manifest_shape,
    validate_patch_table_bytes,
    validate_patch_table_request,
    validate_submission_image_contract,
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


def test_wave_f2_layer1_and_layer2_subwaves_have_supported_manifest_contracts():
    root = REPO_ROOT / "experiments/wave_f2/prelaunch_cycle8/manifests"
    for name in (
        "manifest_f2a_knots_anoxic.json",
        "manifest_f2b_spat_microscopy.json",
        "manifest_f2c_b4_v2_paired.json",
    ):
        validate_manifest_shape(load_json(root / name), "f2", EXECUTION_SHA)
    unknown = dict(load_json(root / "manifest_f2a_knots_anoxic.json"), sub_wave="F2z_unknown")
    with pytest.raises(ValueError, match="unsupported Wave F2 sub-wave"):
        validate_manifest_shape(unknown, "f2", EXECUTION_SHA)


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
            "completion_receipt_valid": True,
            "completion_receipt_failures": [],
            "downloaded": True,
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


def test_canary_readout_accepts_valid_wrapper_records_without_h5_integrity(tmp_path):
    records = [
        {
            "batch_status": "SUCCEEDED",
            "batch_run_ms": 3_600_000,
            "execution_metadata_failures": [],
            "layer2_provenance_failures": [],
            "completion_receipt_valid": True,
            "completion_receipt_failures": [],
            "layer2_final_manifest_uri": "s3://out/pfx/0/output.layer2_manifest.json",
            "downloaded": True,
        }
    ]
    collection = tmp_path / "collection.json"
    collection.write_text(json.dumps({"records": records}), encoding="utf-8")
    args = argparse.Namespace(
        collection=str(collection), expected_arms=1, report=str(tmp_path / "readout.json")
    )
    result = readout_canary_command(args)
    assert result["passed"] is True
    assert result["readout_valid_arms"] == 1
    assert result["termination_reason_codes"] == []

    status_only = [dict(records[0], downloaded=False)]
    collection.write_text(json.dumps({"records": status_only}), encoding="utf-8")
    result = readout_canary_command(args)
    assert result["passed"] is False
    assert any("readout_valid=0" in failure for failure in result["failures"])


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


WRAPPER_IMAGE = (
    "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm-layer2@sha256:"
    + "b" * 64
)
PATCH_TABLE_SHA256 = "a" * 64


def _valid_patch_table_bytes() -> bytes:
    return json.dumps(
        {
            "schema_version": "2.0.0",
            "format_version": 4,
            "contract_id": "INTERFACES_V2",
            "validation_summary": {"validation_passed": True, "all_knots_n_ge_10": True},
            "colicin_and_prophage_binding": {
                "per_benchmark_cost_override_prohibited": True,
                "t_unit_patch_mol_m3": 2.4e-8,
                "t_unit_recalibration_status": "CALIBRATED_POST_WAVE_F1",
            },
            "provenance": {
                "wave_f0_signed_pass": True,
                "generated_utc": "2026-12-28T00:00:00Z",
                "ecr_archival_tag": "campaign-layer23-test-5cef4d36-20261228",
                "gutibm_git_sha": EXECUTION_SHA,
            },
        },
        sort_keys=True,
    ).encode()


def test_layer2_wrapper_override_and_patch_table_fail_closed_gating():
    raw = _valid_patch_table_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    validated = validate_patch_table_bytes(raw, expected_sha256=sha, context="unit")
    assert validated["sha256"] == sha
    assert validated["selftest_table"] is False

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        validate_patch_table_bytes(raw, expected_sha256="0" * 64, context="unit")
    unlocked = json.loads(raw)
    unlocked["validation_summary"]["validation_passed"] = False
    with pytest.raises(ValueError, match="unlocked"):
        validate_patch_table_bytes(
            json.dumps(unlocked).encode(), expected_sha256=hashlib.sha256(json.dumps(unlocked).encode()).hexdigest(), context="unit"
        )
    selftest = json.loads(raw)
    selftest["provenance"]["ecr_archival_tag"] = "NOT_FOR_PRODUCTION_selftest"
    encoded = json.dumps(selftest).encode()
    with pytest.raises(ValueError, match="self-test"):
        validate_patch_table_bytes(encoded, expected_sha256=hashlib.sha256(encoded).hexdigest(), context="unit")

    def expect_bad_table(mutate, match):
        payload = json.loads(raw)
        mutate(payload)
        bad = json.dumps(payload).encode()
        with pytest.raises(ValueError, match=match):
            validate_patch_table_bytes(
                bad, expected_sha256=hashlib.sha256(bad).hexdigest(), context="unit"
            )

    args = argparse.Namespace(
        wave="f2",
        image=None,
        job_definition=None,
        patch_table_v2_s3_uri=None,
        patch_table_v2_sha256=None,
        dry_run=True,
    )
    manifest = {"sub_wave": "F2b_spat_microscopy"}
    with pytest.raises(ValueError, match="explicit --image"):
        validate_submission_image_contract(args, [manifest])
    args.image = ARCHIVAL_IMAGE
    args.job_definition = "gutibm-layer2-wrapper:1"
    with pytest.raises(ValueError, match="base 5cef4d36"):
        validate_submission_image_contract(args, [manifest])
    args.image = WRAPPER_IMAGE
    args.job_definition = CPU_JOB_DEFINITION
    with pytest.raises(ValueError, match="base entry.sh job definitions"):
        validate_submission_image_contract(args, [manifest])
    args.job_definition = "gutibm-layer2-wrapper:1"
    args.patch_table_v2_s3_uri = "s3://inputs/table.json"
    args.patch_table_v2_sha256 = PATCH_TABLE_SHA256
    with pytest.raises(ValueError, match="forbidden for live-audit F2b"):
        validate_submission_image_contract(args, [manifest])

    tabulated_manifest = {"sub_wave": "F2c_b4_v2_paired"}
    args.patch_table_v2_s3_uri = None
    args.patch_table_v2_sha256 = None
    with pytest.raises(ValueError, match="require --patch-table-v2-s3-uri"):
        validate_submission_image_contract(args, [tabulated_manifest])


def test_layer1_release_image_contract_accepts_explicit_digest_pinned_pair():
    """Layer-1-contract waves may launch on a promoted release wrapper image."""
    release_image = (
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@"
        "sha256:" + "ab" * 32
    )
    release_jobdef = "gutibm-release-cpu-40da7e09:1"
    manifest = {
        "sub_wave": "F2a_knots_anoxic",
        "ecr_image": {"image": release_image},
    }

    def ns(image=None, jobdef=None):
        return argparse.Namespace(
            wave="f2",
            image=image,
            job_definition=jobdef,
            patch_table_v2_s3_uri=None,
            patch_table_v2_sha256=None,
            expected_binary_sha256=None,
            dry_run=True,
        )

    # Both overrides together, manifest pinning the same digest: accepted.
    assert validate_submission_image_contract(ns(release_image, release_jobdef), [manifest]) == release_image

    # --image without --job-definition: rejected.
    with pytest.raises(ValueError, match="given together"):
        validate_submission_image_contract(ns(release_image, None), [manifest])

    # --job-definition alone is legacy archival-path compute wiring: accepted
    # when the manifest pins the archival digest, still enforcing that digest.
    archival_manifest = {"sub_wave": "F4a_ros_scan", "ecr_image": {"image": ARCHIVAL_IMAGE}}
    assert validate_submission_image_contract(ns(None, "gutibm-wavef0-cpu:1"), [archival_manifest]) == ARCHIVAL_IMAGE
    with pytest.raises(ValueError, match="archival digest"):
        validate_submission_image_contract(ns(None, "gutibm-wavef0-cpu:1"), [manifest])

    # The binary pin is Layer-2/3-only enforcement machinery: rejected for
    # both the legacy archival path and the release-image path rather than
    # being silently dropped.
    def ns_bin(image, jobdef):
        base = ns(image, jobdef)
        base.expected_binary_sha256 = "c" * 64
        return base

    with pytest.raises(ValueError, match="only accepted for Layer-2/3"):
        validate_submission_image_contract(ns_bin(release_image, release_jobdef), [manifest])
    with pytest.raises(ValueError, match="only accepted for Layer-2/3"):
        validate_submission_image_contract(ns_bin(None, None), [archival_manifest])

    # Manifest pinning a different digest: rejected.
    mismatched = {"sub_wave": "F2a_knots_anoxic", "ecr_image": {"image": ARCHIVAL_IMAGE}}
    with pytest.raises(ValueError, match="explicit release digest"):
        validate_submission_image_contract(ns(release_image, release_jobdef), [mismatched])

    # Base entry.sh job definitions remain forbidden even for the release path.
    with pytest.raises(ValueError, match="base entry.sh job definitions"):
        validate_submission_image_contract(ns(release_image, CPU_JOB_DEFINITION), [manifest])

    # Without overrides, a non-archival manifest image is still rejected.
    with pytest.raises(ValueError, match="archival digest"):
        validate_submission_image_contract(ns(None, None), [manifest])


def test_layer2_submission_rejects_checkpoint_transport_before_prelaunch(tmp_path):
    manifest = {
        "sub_wave": "F2c_b4_v2_paired",
        "arms": [],
        "upstream_git_sha": EXECUTION_SHA,
    }
    with pytest.raises(ValueError, match="CHECKPOINT_S3"):
        submit_sub_wave(
            _FakeBatch(),
            _FakeS3(),
            manifest,
            wave="f2",
            config_root=tmp_path,
            launch_id="unittest",
            job_definition="gutibm-layer2-wrapper:1",
            dry_run=True,
            retry_attempts=None,
            enable_checkpoints=True,
            checkpoint_options={"RESTART_INTERVAL_STEPS": "60"},
            image=WRAPPER_IMAGE,
        )


class _FakeBatch:
    def __init__(self):
        self.submit_kwargs = None

    def submit_job(self, **kwargs):
        self.submit_kwargs = kwargs
        return {"jobId": "parent-job"}


class _FakeS3:
    def __init__(self):
        self.objects = {}

    def list_objects_v2(self, **_kwargs):
        return {"KeyCount": 0}

    def put_object(self, Bucket, Key, Body):
        self.objects[(Bucket, Key)] = Body.encode() if isinstance(Body, str) else bytes(Body)

    def head_object(self, Bucket, Key):
        if (Bucket, Key) not in self.objects:
            raise FileNotFoundError(Key)
        return {"ContentLength": len(self.objects[(Bucket, Key)]), "ETag": "fake"}

    def download_file(self, Bucket, Key, Filename):
        Path(Filename).write_bytes(self.objects[(Bucket, Key)])

    def get_object(self, Bucket, Key):
        if (Bucket, Key) not in self.objects:
            raise FileNotFoundError(Key)
        return {"Body": io.BytesIO(self.objects[(Bucket, Key)])}


def test_f2c_fake_batch_submission_injects_locked_patch_table_and_wrapper_provenance():
    root = REPO_ROOT / "experiments/wave_f2/prelaunch_cycle8/manifests"
    manifest = load_json(root / "manifest_f2c_b4_v2_paired.json")
    raw = _valid_patch_table_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    patch = validate_patch_table_bytes(raw, expected_sha256=sha, context="unit")
    patch["source_uri"] = "s3://gutibm-inputs-994254241749/patchtables/locked.json"
    batch = _FakeBatch()
    record = submit_sub_wave(
        batch,
        _FakeS3(),
        manifest,
        wave="f2",
        config_root=root,
        launch_id="unittest",
        job_definition="gutibm-layer2-wrapper:1",
        dry_run=False,
        retry_attempts=2,
        enable_checkpoints=False,
        checkpoint_options={},
        manifest_path=str(root / "manifest_f2c_b4_v2_paired.json"),
        image=WRAPPER_IMAGE,
        patch_table=patch,
        expected_binary_sha256="c" * 64,
    )
    assert record["artifact_contract"] == "gutibm_layer2_artifact_manifest.v1"
    assert record["expected_binary_sha256"] == "c" * 64
    env = {
        item["name"]: item["value"]
        for item in batch.submit_kwargs["containerOverrides"]["environment"]
    }
    assert env["PATCH_TABLE_V2_S3_URI"] == patch["source_uri"]
    assert env["PATCH_TABLE_V2_SHA256"] == sha
    assert env["GUTIBM_IMAGE_DIGEST"] == "sha256:" + "b" * 64
    assert env["GUTIBM_EXECUTION_SHA"] == EXECUTION_SHA
    assert env["MPI_RANKS"] == "1"
    assert "CHECKPOINT_S3_PREFIX" not in env
    assert "PATCH_TABLE_V2_ALLOW_SELFTEST" not in env


def test_live_patch_table_validation_uses_s3_not_a_stale_local_copy(tmp_path):
    raw = _valid_patch_table_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    local = tmp_path / "patch.json"
    local.write_bytes(raw)
    args = argparse.Namespace(
        patch_table_v2_s3_uri="s3://inputs/locked.json",
        patch_table_v2_sha256=sha,
        patch_table_v2_local_copy=str(local),
        patch_table_v2_allow_selftest=False,
    )
    fake = _FakeS3()
    with pytest.raises(FileNotFoundError):
        validate_patch_table_request(args, fake)

    _put_fake_s3(fake, "s3://inputs/locked.json", raw)
    assert validate_patch_table_request(args, fake)["sha256"] == sha

    other = json.loads(raw)
    other["provenance"]["generated_utc"] = "2026-12-28T00:00:01Z"
    _put_fake_s3(fake, "s3://inputs/locked.json", json.dumps(other, sort_keys=True).encode())
    with pytest.raises(ValueError, match="SHA-256 mismatch|differ"):
        validate_patch_table_request(args, fake)


def test_submit_command_records_expected_binary_sha256(monkeypatch, tmp_path, capsys):
    root = REPO_ROOT / "experiments/wave_f2/prelaunch_cycle8/manifests"
    patch_copy = tmp_path / "patch_table_v2.json"
    patch_copy.write_bytes(_valid_patch_table_bytes())
    record_path = tmp_path / "launch_record.json"
    rc = main(
        [
            "submit",
            "--wave",
            "f2",
            "--manifest",
            str(root / "manifest_f2c_b4_v2_paired.json"),
            "--config-root",
            str(root),
            "--job-definition",
            "gutibm-layer2-wrapper:1",
            "--image",
            WRAPPER_IMAGE,
            "--patch-table-v2-s3-uri",
            "s3://gutibm-inputs-994254241749/patchtables/locked.json",
            "--patch-table-v2-sha256",
            hashlib.sha256(patch_copy.read_bytes()).hexdigest(),
            "--patch-table-v2-local-copy",
            str(patch_copy),
            "--expected-binary-sha256",
            "c" * 64,
            "--launch-id",
            "commandcontract",
            "--record",
            str(record_path),
            "--dry-run",
            "--no-aws-validation",
        ]
    )
    assert rc == 0
    capsys.readouterr()
    record = json.loads(record_path.read_text(encoding="utf-8"))
    assert record["sub_waves"][0]["expected_binary_sha256"] == "c" * 64


def test_layer2_repair_reuses_wrapper_image_jobdef_and_patch_table_env(monkeypatch):
    monkeypatch.setattr(
        repair_jobs, "s3_object_exists", lambda _s3, uri: uri.endswith("/input.json")
    )

    launch = {"execution_sha": EXECUTION_SHA, "launch_id": "launch"}
    sub_record = {
        "sub_wave": "F2c_b4_v2_paired",
        "artifact_contract": "gutibm_layer2_artifact_manifest.v1",
        "input_prefix": "s3://inputs/prefix",
        "job_definition": "gutibm-layer2-wrapper:1",
        "wrapper_image": WRAPPER_IMAGE,
        "execution_sha": EXECUTION_SHA,
        "patch_table_v2": {
            "source_uri": "s3://inputs/locked_patch_table.json",
            "sha256": PATCH_TABLE_SHA256,
        },
        "arm_ids": ["arm0"],
    }
    batch = _FakeBatch()
    repair = submit_repair(
        batch,
        object(),
        launch=launch,
        sub_record=sub_record,
        index=0,
        repair_iteration=1,
        spec=wave_spec("f2"),
        job_definition="gutibm-layer2-wrapper:1",
        retry_attempts=None,
        dry_run=False,
    )
    assert repair["wrapper_image"] == WRAPPER_IMAGE
    env = {
        item["name"]: item["value"]
        for item in batch.submit_kwargs["containerOverrides"]["environment"]
    }
    assert env["GUTIBM_IMAGE_DIGEST"] == "sha256:" + "b" * 64
    assert env["GUTIBM_EXECUTION_SHA"] == EXECUTION_SHA
    assert env["PATCH_TABLE_V2_S3_URI"] == "s3://inputs/locked_patch_table.json"
    assert env["PATCH_TABLE_V2_SHA256"] == PATCH_TABLE_SHA256
    assert env["MPI_RANKS"] == "1"

    monkeypatch.setattr(
        repair_jobs,
        "s3_object_exists",
        lambda _s3, uri: uri.endswith(("/input.json", "output.layer2_manifest.json")),
    )
    with pytest.raises(ValueError, match="final manifest already exists"):
        submit_repair(
            batch,
            object(),
            launch=launch,
            sub_record=sub_record,
            index=0,
            repair_iteration=1,
            spec=wave_spec("f2"),
            job_definition="gutibm-layer2-wrapper:1",
            retry_attempts=None,
            dry_run=False,
        )
    monkeypatch.setattr(
        repair_jobs, "s3_object_exists", lambda _s3, uri: uri.endswith("/input.json")
    )

    with pytest.raises(ValueError, match="job definition"):
        submit_repair(
            batch,
            object(),
            launch=launch,
            sub_record=sub_record,
            index=0,
            repair_iteration=1,
            spec=wave_spec("f2"),
            job_definition="gutibm-layer2-wrapper:2",
            retry_attempts=None,
            dry_run=True,
        )


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _put_fake_s3(fake: _FakeS3, uri: str, data: bytes) -> None:
    bucket, key = uri.removeprefix("s3://").split("/", 1)
    fake.objects[(bucket, key)] = data


def _layer2_collection_fixture(
    tmp_path: Path,
    sub_wave: str,
    artifact_names: list[str],
    *,
    patch: bool,
) -> tuple[_FakeS3, dict, dict, bytes]:
    layer = "layer3" if sub_wave.startswith("F3") else "layer2"
    input_sha = _sha(b'{"seed":1}\n')
    patch_record = None
    if patch:
        patch_record = {
            "source_uri": "s3://inputs/locked_patch_table.json",
            "sha256": PATCH_TABLE_SHA256,
            "schema_version": "2.0.0",
            "format_version": 4,
            "contract_id": "INTERFACES_V2",
            "ecr_archival_tag": "campaign-layer23-test-5cef4d36-20261228",
        }
    sub_record = {
        "sub_wave": sub_wave,
        "artifact_contract": "gutibm_layer2_artifact_manifest.v1",
        "output_prefix": "s3://out/pfx",
        "input_sha256": {"0": input_sha},
        "job_definition": "gutibm-layer2-wrapper:1",
        "job_queue": "gutibm-cpu-spot",
        "wrapper_image": WRAPPER_IMAGE,
        "execution_sha": EXECUTION_SHA,
        "patch_table_v2": patch_record,
        "array_size": 1,
        "arm_ids": ["arm0"],
        "parent_job_id": "parent",
    }
    output_uri = "s3://out/pfx/0/output.h5.gz"
    stem = output_uri.removesuffix(".gz").removesuffix(".h5")
    attempt_prefix = f"{stem}.layer2/attempt_1/"
    fake = _FakeS3()
    rows = []
    for position, name in enumerate(artifact_names):
        data = f"{name}\nvalue-{position}\n".encode()
        uri = attempt_prefix + name
        _put_fake_s3(fake, uri, data)
        rows.append(
            {
                "config_key": "contract",
                "name": name,
                "declared": True,
                "required": True,
                "present": True,
                "problem": None,
                "uri": uri,
                "size_bytes": len(data),
                "sha256": _sha(data),
                "uploaded": True,
            }
        )
    metadata = {
        "schema": "gutibm_layer2_execution_metadata.v1",
        "layer": layer,
        "array_index": "0",
        "batch_job_id": "parent:0",
        "batch_attempt": "1",
        "job_definition": sub_record["job_definition"],
        "hardware_queue": sub_record["job_queue"],
        "mpi_ranks": "1",
        "omp_threads": "1",
        "gpu_enabled": False,
        "backend": "host",
        "binary_sha256": LAYER2_WRAPPER_BINARY_SHA256,
        "execution_sha": EXECUTION_SHA,
        "exit_code": 0,
        "stop_reason": None,
        "input_sha256": input_sha,
        "image_digest": "sha256:" + "b" * 64,
        "base_image": ARCHIVAL_IMAGE,
        "patch_table_v2": patch_record,
    }
    execution_rows = []
    for name, payload in (
        ("execution_metadata.json", json.dumps(metadata).encode()),
        ("input.effective.json", b'{"seed":1}\n'),
        ("run.log", b"log\n"),
    ):
        uri = attempt_prefix + name
        _put_fake_s3(fake, uri, payload)
        execution_rows.append(
            {
                "name": name,
                "present": True,
                "problem": None,
                "uri": uri,
                "size_bytes": len(payload),
                "sha256": _sha(payload),
                "uploaded": True,
            }
        )
    manifest = {
        "schema": "gutibm_layer2_artifact_manifest.v1",
        "status": "succeeded",
        "exit_code": 0,
        "failures": [],
        "layer": layer,
        "attempt": "1",
        "batch_job_id": "parent:0",
        "created_at": "2026-12-28T00:00:00Z",
        "artifacts": rows,
        "execution_artifacts": execution_rows,
    }
    manifest_bytes = json.dumps(manifest, sort_keys=True).encode()
    _put_fake_s3(fake, attempt_prefix + "attempt_manifest.json", manifest_bytes)
    _put_fake_s3(fake, f"{stem}.layer2_manifest.json", manifest_bytes)
    receipt = {
        "schema": "gutibm_completion_receipt.v1",
        "arm_id": "arm0",
        "seed": 1,
        "termination_reason_code": 0,
        "output_uri": f"{stem}.layer2_manifest.json",
        "output_sha256": _sha(manifest_bytes),
        "byte_size": len(manifest_bytes),
        "batch_job_id": "parent:0",
        "completed_at_utc": "2026-12-28T00:00:00Z",
    }
    _put_fake_s3(
        fake,
        "s3://out/pfx/0/COMPLETION_RECEIPT.json",
        json.dumps(receipt, sort_keys=True).encode(),
    )
    return fake, sub_record, manifest, manifest_bytes


def _collect_fixture(fake: _FakeS3, sub_record: dict, tmp_path: Path):
    return collect_layer2_arm_record(
        fake,
        argparse.Namespace(status_only=False),
        tmp_path,
        sub_record,
        {},
        {"parent:0": {"jobId": "parent:0", "status": "SUCCEEDED"}},
        ["arm0"],
        0,
    )


@pytest.mark.parametrize(
    ("sub_wave", "artifacts", "patch"),
    [
        ("F2b_spat_microscopy", ["timeseries.csv", "provenance.json", "lean_snapshot.h5"], False),
        ("F2c_b4_v2_paired", ["timeseries.csv", "provenance.json"], True),
        ("F3a_primary_heldout", ["timeseries.csv", "strain_timeseries.csv", "provenance.json", "checkpoint.h5"], True),
        (
            "F3a_primary_heldout_col07",
            [
                "timeseries_host_0.csv",
                "timeseries_host_1.csv",
                "timeseries_host_2.csv",
                "strain_timeseries_host_0.csv",
                "strain_timeseries_host_1.csv",
                "strain_timeseries_host_2.csv",
                "col07_cage_timeseries.csv",
                "provenance.json",
                "checkpoint_host_0.h5",
                "checkpoint_host_1.h5",
                "checkpoint_host_2.h5",
            ],
            True,
        ),
        ("F3b_null_and_purge", ["timeseries.csv", "strain_timeseries.csv", "provenance.json"], True),
        ("F3c_global_sensitivity", ["timeseries.csv", "strain_timeseries.csv", "provenance.json"], True),
    ],
)
def test_layer2_collection_downloads_and_hash_verifies_contract_classes(
    tmp_path, sub_wave, artifacts, patch
):
    fixture_wave = "F3a_primary_heldout" if sub_wave == "F3a_primary_heldout_col07" else sub_wave
    fake, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, fixture_wave, artifacts, patch=patch
    )
    record, failures = _collect_fixture(fake, sub_record, tmp_path)
    assert failures == []
    assert record["downloaded"] is True
    assert record["layer2_artifact_count"] == len(artifacts) + 3
    assert record["execution_metadata"]["batch_job_id"] == "parent:0"
    assert len(record["layer2_artifacts"]) == len(artifacts) + 3


def test_layer2_execution_metadata_accepts_uppercase_expected_binary_pin(tmp_path):
    fake, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", ["timeseries.csv"], patch=True
    )
    metadata_row = next(
        row for row in _manifest["execution_artifacts"] if row["name"] == "execution_metadata.json"
    )
    key = tuple(metadata_row["uri"].removeprefix("s3://").split("/", 1))
    metadata = json.loads(fake.objects[key].decode())
    uppercase_pin = LAYER2_WRAPPER_BINARY_SHA256.upper()
    sub_record["expected_binary_sha256"] = uppercase_pin
    failures = validate_layer2_execution_metadata(metadata, sub_record, 0, "parent:0", "1")
    assert not any("binary_sha256" in failure for failure in failures)


def test_layer2_execution_metadata_accepts_newer_digest_only_solver_base(tmp_path):
    fake, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", ["timeseries.csv"], patch=True
    )
    metadata_row = next(
        row for row in _manifest["execution_artifacts"] if row["name"] == "execution_metadata.json"
    )
    key = tuple(metadata_row["uri"].removeprefix("s3://").split("/", 1))
    metadata = json.loads(fake.objects[key].decode())
    metadata["base_image"] = (
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:" + "c" * 64
    )
    failures = validate_layer2_execution_metadata(metadata, sub_record, 0, "parent:0", "1")
    assert not any("base_image" in failure for failure in failures)
    metadata["base_image"] = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:latest"
    failures = validate_layer2_execution_metadata(metadata, sub_record, 0, "parent:0", "1")
    assert any("base_image" in failure for failure in failures)


def test_layer2_collection_fails_closed_wrong_job_hash_and_missing_manifest(tmp_path):
    artifacts = ["timeseries.csv", "provenance.json"]
    fake, sub_record, manifest, manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", artifacts, patch=True
    )
    wrong_job = dict(manifest, batch_job_id="other:0")
    wrong_bytes = json.dumps(wrong_job, sort_keys=True).encode()
    stem = "s3://out/pfx/0/output"
    _put_fake_s3(fake, f"{stem}.layer2/attempt_1/attempt_manifest.json", wrong_bytes)
    _put_fake_s3(fake, f"{stem}.layer2_manifest.json", wrong_bytes)
    _record, failures = _collect_fixture(fake, sub_record, tmp_path / "wrongjob")
    assert any("batch_job_id" in failure for failure in failures)

    fake, sub_record, manifest, manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", artifacts, patch=True
    )
    wrong_array = json.loads(manifest_bytes)
    metadata_row = next(row for row in wrong_array["execution_artifacts"] if row["name"] == "execution_metadata.json")
    metadata = json.loads(fake.objects[tuple(metadata_row["uri"].removeprefix("s3://").split("/", 1))].decode())
    metadata["array_index"] = "1"
    wrong_meta = json.dumps(metadata).encode()
    _put_fake_s3(fake, metadata_row["uri"], wrong_meta)
    metadata_row["sha256"] = _sha(wrong_meta)
    metadata_row["size_bytes"] = len(wrong_meta)
    wrong_bytes = json.dumps(wrong_array, sort_keys=True).encode()
    _put_fake_s3(fake, "s3://out/pfx/0/output.layer2/attempt_1/attempt_manifest.json", wrong_bytes)
    _put_fake_s3(fake, "s3://out/pfx/0/output.layer2_manifest.json", wrong_bytes)
    _record, failures = _collect_fixture(fake, sub_record, tmp_path / "wrongarray")
    assert any("array_index" in failure for failure in failures)

    fake, sub_record, manifest, manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", artifacts, patch=True
    )
    corrupt_uri = next(row["uri"] for row in manifest["artifacts"] if row["name"] == "timeseries.csv")
    _put_fake_s3(fake, corrupt_uri, b"corrupted\n")
    _record, failures = _collect_fixture(fake, sub_record, tmp_path / "hash")
    assert any("SHA-256" in failure for failure in failures)

    fake, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", artifacts, patch=True
    )
    fake.objects = {
        key: value for key, value in fake.objects.items() if not key[1].endswith("output.layer2_manifest.json")
    }
    _record, failures = _collect_fixture(fake, sub_record, tmp_path / "missing")
    assert any("missing final layer2 manifest" in failure for failure in failures)



def test_collect_command_end_to_end_layer2_contract_with_fake_aws(tmp_path, monkeypatch):
    from cycle8_ops import batch_ops

    artifacts = ["timeseries.csv", "provenance.json"]
    fake_s3, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", artifacts, patch=True
    )

    class FakeBatchQuery:
        def list_jobs(self, **_kwargs):
            return {"jobSummaryList": [{"jobId": "parent:0"}], "nextToken": None}

        def describe_jobs(self, jobs):
            return {
                "jobs": [
                    {"jobId": job_id, "status": "SUCCEEDED", "statusReason": "complete"}
                    for job_id in jobs
                ]
            }

    monkeypatch.setattr(batch_ops, "clients", lambda: (FakeBatchQuery(), fake_s3, None))
    launch = {
        "schema_version": "cycle8_batch_launch_record.v1",
        "wave": "f2",
        "launch_id": "fake-launch",
        "sub_waves": [sub_record],
    }
    record_path = tmp_path / "launch.json"
    record_path.write_text(json.dumps(launch), encoding="utf-8")
    output_dir = tmp_path / "collection"
    monkeypatch.chdir(tmp_path)
    result = batch_ops.collect_command(
        argparse.Namespace(
            record=str(record_path),
            repair_record=[],
            wave="f2",
            output_dir=str(output_dir),
            status_only=False,
            require_complete=True,
        )
    )
    assert result["complete"] is True
    assert result["failure_count"] == 0
    collection = json.loads((output_dir / "CYCLE8_COLLECTION.json").read_text(encoding="utf-8"))
    assert collection["readout_valid_arm_count"] == 1
    assert collection["records"][0]["layer2_artifact_count"] == 5


def test_extended_wave_f2_and_f3_subwaves_launch_eligibility_and_layer_contracts():
    from cycle8_ops import batch_ops

    base_f2 = {
        "schema_version": "wave_f2_batch_manifest.v1",
        "upstream_git_sha": EXECUTION_SHA,
        "pending_wave_f0_lock": False,
        "total_arms": 0,
        "arms": [],
        "compute": {"job_queue": batch_ops.CPU_QUEUE},
    }
    base_f3 = dict(base_f2, schema_version="wave_f3_batch_manifest.v1")

    # Extended Wave F2: F2b_uniform_z_control (live-audit Layer-2) & F2a_colicin_robustness_90 (Layer-1).
    validate_manifest_shape(dict(base_f2, sub_wave="F2b_uniform_z_control"), "f2", EXECUTION_SHA)
    validate_manifest_shape(dict(base_f2, sub_wave="F2a_colicin_robustness_90"), "f2", EXECUTION_SHA)
    assert batch_ops.is_layer2_sub_wave("f2", "F2b_uniform_z_control") is True
    assert batch_ops.is_tabulated_layer2_sub_wave("F2b_uniform_z_control") is False
    assert "F2b_uniform_z_control" in batch_ops.LIVE_AUDIT_LAYER2_SUB_WAVES
    assert batch_ops.is_layer2_sub_wave("f2", "F2a_colicin_robustness_90") is False

    # Uniform-z config must be live-audit Layer-2 (no PatchTableV2).
    batch_ops.validate_layer2_arm_config(
        {"layer2": {"enabled": True, "use_patch_table_v2": False}},
        "F2b_uniform_z_control",
        "arm_uz",
    )
    with pytest.raises(ValueError, match="must not use PatchTableV2"):
        batch_ops.validate_layer2_arm_config(
            {"layer2": {"enabled": True, "use_patch_table_v2": True}},
            "F2b_uniform_z_control",
            "arm_uz",
        )

    # Extended Wave F3: F3b_purge_controls, F3d_human_lysogen, F3d_murine_lysogen (Layer-3 tabulated).
    for f3_sub in ("F3b_purge_controls", "F3d_human_lysogen", "F3d_murine_lysogen"):
        validate_manifest_shape(dict(base_f3, sub_wave=f3_sub), "f3", EXECUTION_SHA)
        assert batch_ops.is_layer2_sub_wave("f3", f3_sub) is True
        assert batch_ops.is_tabulated_layer2_sub_wave(f3_sub) is True
        batch_ops.validate_layer2_arm_config(
            {
                "layer3": {
                    "enabled": True,
                    "use_patch_table_v2": True,
                    "patch_table_v2_path": "data/patch_table_v2_locked.json",
                }
            },
            f3_sub,
            "arm_f3",
        )

    # Submission contract gates match Layer-2 live-audit vs Layer-1 vs Layer-3 tabulated.
    l2_args = argparse.Namespace(
        wave="f2",
        image=WRAPPER_IMAGE,
        job_definition="gutibm-layer2-wrapper:1",
        patch_table_v2_s3_uri=None,
        patch_table_v2_sha256=None,
        expected_binary_sha256=None,
        dry_run=True,
    )
    assert validate_submission_image_contract(l2_args, [{"sub_wave": "F2b_uniform_z_control"}]) == WRAPPER_IMAGE

    l1_manifest = {"sub_wave": "F2a_colicin_robustness_90", "ecr_image": {"image": WRAPPER_IMAGE}}
    assert validate_submission_image_contract(l2_args, [l1_manifest]) == WRAPPER_IMAGE

    l3_args = argparse.Namespace(
        wave="f3",
        image=WRAPPER_IMAGE,
        job_definition="gutibm-layer2-wrapper:1",
        patch_table_v2_s3_uri="s3://inputs/table.json",
        patch_table_v2_sha256=PATCH_TABLE_SHA256,
        expected_binary_sha256=None,
        dry_run=True,
    )
    assert validate_submission_image_contract(l3_args, [{"sub_wave": "F3d_human_lysogen"}]) == WRAPPER_IMAGE
