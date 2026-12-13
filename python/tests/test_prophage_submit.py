"""Identity-contract tests for the two-cell prophage Batch submitter."""
from __future__ import annotations

from test_prophage_design import _load_module


def _load_submit_module():
    return _load_module("submit_canary.py", "prophage_submit_canary_test")


def test_default_prefixes_are_isolated_by_execution_sha() -> None:
    submit = _load_submit_module()

    input_prefix, output_prefix, checkpoint_prefix = submit.default_prefixes("abc12345", "run0123456789")

    assert input_prefix.endswith("/prophage_biocontainment_two_cell_canary/abc12345/run0123456789/inputs")
    assert output_prefix.endswith("/prophage_biocontainment_two_cell_canary/abc12345/run0123456789/outputs")
    assert checkpoint_prefix.endswith("/prophage_biocontainment_two_cell_canary/abc12345/run0123456789/checkpoints")
    assert input_prefix != output_prefix


def test_vivo_verification_uses_isolated_prefix_and_job_kind() -> None:
    submit = _load_submit_module()

    input_prefix, output_prefix, checkpoint_prefix = submit.default_prefixes(
        "abc12345", "run0123456789", submit.VIVO_VERIFICATION_PACKAGE,
    )

    assert "/prophage_biocontainment_vivo_verification/" in input_prefix
    assert "/prophage_biocontainment_vivo_verification/" in output_prefix
    assert "/prophage_biocontainment_vivo_verification/" in checkpoint_prefix
    assert submit.VIVO_VERIFICATION_PACKAGE in submit.ACCEPTED_PACKAGES


def test_default_record_path_is_package_scoped() -> None:
    submit = _load_submit_module()

    assert submit.default_aws_record_path(submit.VIVO_VERIFICATION_PACKAGE).name == "VIVO_VERIFICATION_AWS_RECORD.json"
    assert submit.default_aws_record_path("spec14_prophage_biocontainment_two_cell_canary").name == "CANARY_AWS_RECORD.json"


def test_immutable_image_digest_regex_accepts_only_digest_reference() -> None:
    submit = _load_submit_module()
    digest = "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:" + "a" * 64

    assert submit.SHA256_IMAGE_RE.fullmatch(digest)
    assert not submit.SHA256_IMAGE_RE.fullmatch("994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:cuda")


def test_container_environment_uses_array_prefix_contract_and_gpu_requirement() -> None:
    submit = _load_submit_module()

    env = submit.container_environment("s3://in/x", "s3://out/x", "s3://out/ckpt")["environment"]
    values = {item["name"]: item["value"] for item in env}

    assert values["INPUT_S3_PREFIX"] == "s3://in/x"
    assert values["OUTPUT_S3_PREFIX"] == "s3://out/x"
    assert values["CHECKPOINT_S3_PREFIX"] == "s3://out/ckpt"
    assert values["REQUIRE_GPU"] == "1"
    assert values["MPI_RANKS"] == "1"
    assert values["OMP_NUM_THREADS"] == "8"
    assert values["RESTART_INTERVAL_STEPS"] == "60"
    assert values["CHECKPOINT_ARCHIVE_INTERVAL_STEPS"] == "1440"


def test_job_definition_matching_requires_same_timeout() -> None:
    submit = _load_submit_module()
    image = "image@sha256:" + "b" * 64
    definitions = [
        {"jobDefinitionArn": "wrong", "containerProperties": {"image": image}, "timeout": {"attemptDurationSeconds": 7200}},
        {
            "jobDefinitionArn": "right",
            "containerProperties": {"image": image},
            "timeout": {"attemptDurationSeconds": submit.ATTEMPT_TIMEOUT_SECONDS},
        },
    ]

    assert submit.matching_job_definition(definitions, image)["jobDefinitionArn"] == "right"

def test_upload_inputs_rejects_post_packaging_hash_change(tmp_path) -> None:
    submit = _load_submit_module()
    package = tmp_path / "package"
    job_dir = package / "jobs" / "0"
    job_dir.mkdir(parents=True)
    (job_dir / "input.json").write_text("{changed: true}")
    manifest = {
        "array_size": 1,
        "arms": [{"array_index": 0, "input_sha256": "0" * 64}],
    }

    try:
        submit.upload_inputs(None, package, "s3://bucket/prefix", manifest)
    except ValueError as exc:
        assert "input hash changed" in str(exc)
    else:
        raise AssertionError("upload_inputs accepted a changed input")

def test_platform_manifest_digest_skips_attestation_entries() -> None:
    submit = _load_submit_module()
    index = {
        "manifests": [
            {"digest": "sha256:attestation", "platform": {"os": "unknown", "architecture": "unknown"}},
            {"digest": "sha256:image", "platform": {"os": "linux", "architecture": "amd64"}},
        ]
    }

    assert submit.platform_manifest_digest(index) == "sha256:image"



class FakeBatch:
    def __init__(self, instance_types, maxvcpus=16):
        self.instance_types = instance_types
        self.maxvcpus = maxvcpus

    def describe_job_queues(self, jobQueues):
        return {"jobQueues": [{
            "jobQueueName": jobQueues[0],
            "state": "ENABLED",
            "status": "VALID",
            "computeEnvironmentOrder": [{"order": 1, "computeEnvironment": "arn:aws:batch:::compute-environment/pinned"}],
        }]}

    def describe_compute_environments(self, computeEnvironments):
        return {"computeEnvironments": [{
            "computeEnvironmentName": computeEnvironments[0],
            "state": "ENABLED",
            "status": "VALID",
            "computeResources": {
                "instanceTypes": self.instance_types,
                "maxvCpus": self.maxvcpus,
            },
        }]}


def test_g52_packing_queue_validation_accepts_exact_pin() -> None:
    submit = _load_submit_module()

    result = submit.validate_g52x_packing_queue(FakeBatch(["g5.2xlarge"]), "queue")

    assert result["compute_environments"][0]["instanceTypes"] == ["g5.2xlarge"]
    assert result["compute_environments"][0]["maxvCpus"] == 16


def test_g52_packing_queue_validation_rejects_oversized_instances() -> None:
    submit = _load_submit_module()

    try:
        submit.validate_g52x_packing_queue(FakeBatch(["g5.2xlarge", "g5.4xlarge"]), "queue")
    except ValueError as exc:
        assert "pinned to exactly" in str(exc)
    else:
        raise AssertionError("oversized campaign instance types passed validation")


def test_g52_packing_queue_validation_rejects_quota_overflow() -> None:
    submit = _load_submit_module()

    try:
        submit.validate_g52x_packing_queue(FakeBatch(["g5.2xlarge"], maxvcpus=96), "queue")
    except ValueError as exc:
        assert "16-vCPU packing bound" in str(exc)
    else:
        raise AssertionError("over-quota campaign maxvCpus passed validation")
