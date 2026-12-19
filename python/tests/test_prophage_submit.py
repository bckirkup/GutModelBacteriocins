"""Identity-contract tests for the two-cell prophage Batch submitter."""
from __future__ import annotations

import importlib.util
import json
import os
import pathlib
import subprocess
import sys
import types

import pytest
from test_prophage_design import _load_module

from gut_ibm_tools.ecr_guard import verify_archival_ecr_image

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
VALID_DIGEST_HEX = "a" * 64
VALID_ECR_IMAGE = f"994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:{VALID_DIGEST_HEX}"
CAMPAIGN_ARCHIVAL_TAG = "campaign-wavef0-73657eec-20261219"
RELEASE_ARCHIVAL_TAG = "release-v2.0.0-73657eec"


def _load_submit_module():
    return _load_module("submit_canary.py", "prophage_submit_canary_test")


def _load_repo_script(relative_path: str, alias: str):
    script_path = REPO_ROOT / relative_path
    spec = importlib.util.spec_from_file_location(alias, script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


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


class FakeECR:
    def __init__(
        self,
        image_details: list[dict] | None = None,
        error: Exception | None = None,
        region_name: str | None = None,
    ) -> None:
        self.image_details = image_details if image_details is not None else []
        self.error = error
        self.calls: list[dict] = []
        if region_name is not None:
            self.meta = types.SimpleNamespace(region_name=region_name)

    def describe_images(self, **kwargs):
        self.calls.append(kwargs)
        if self.error is not None:
            raise self.error
        return {"imageDetails": self.image_details}


def test_ecr_guard_passes_registry_id_and_rejects_region_mismatch() -> None:
    matching_ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}], region_name="us-east-1")
    result = verify_archival_ecr_image(matching_ecr, VALID_ECR_IMAGE)
    assert result["archival_tags"] == [CAMPAIGN_ARCHIVAL_TAG]
    assert matching_ecr.calls == [
        {
            "registryId": "994254241749",
            "repositoryName": "gutibm",
            "imageIds": [{"imageDigest": f"sha256:{VALID_DIGEST_HEX}"}],
        }
    ]

    wrong_region_ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}], region_name="us-west-2")
    with pytest.raises(ValueError, match="does not match image region"):
        verify_archival_ecr_image(wrong_region_ecr, VALID_ECR_IMAGE)
    assert wrong_region_ecr.calls == []


@pytest.mark.parametrize(
    "bad_image",
    [
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:cuda",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:cpu",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:latest",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:main",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:dev",
        f"994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm:cuda@sha256:{VALID_DIGEST_HEX}",
        f"docker.io/library/gutibm@sha256:{VALID_DIGEST_HEX}",
        "994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:abc123",
    ],
)
def test_ecr_guard_rejects_mutable_or_noncanonical_references(bad_image: str) -> None:
    ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}])
    with pytest.raises(ValueError, match="canonical digest-only URI"):
        verify_archival_ecr_image(ecr, bad_image)
    assert ecr.calls == []


def test_ecr_guard_rejects_absent_or_ambiguous_images() -> None:
    empty_ecr = FakeECR(image_details=[])
    with pytest.raises(ValueError, match="exactly one image detail"):
        verify_archival_ecr_image(empty_ecr, VALID_ECR_IMAGE)
    ambiguous_ecr = FakeECR(
        image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}, {"imageTags": [RELEASE_ARCHIVAL_TAG]}]
    )
    with pytest.raises(ValueError, match="exactly one image detail"):
        verify_archival_ecr_image(ambiguous_ecr, VALID_ECR_IMAGE)


def test_ecr_guard_rejects_untagged_images() -> None:
    empty_tags_ecr = FakeECR(image_details=[{"imageTags": []}])
    with pytest.raises(ValueError, match="untagged"):
        verify_archival_ecr_image(empty_tags_ecr, VALID_ECR_IMAGE)
    missing_tags_ecr = FakeECR(image_details=[{}])
    with pytest.raises(ValueError, match="untagged"):
        verify_archival_ecr_image(missing_tags_ecr, VALID_ECR_IMAGE)


@pytest.mark.parametrize(
    "tags",
    [
        ["cuda"],
        ["latest"],
        ["gputest-123"],
        ["cuda", "gputest-20261219"],
        ["campaign-short"],
        ["release-v2.0-73657eec"],
    ],
)
def test_ecr_guard_rejects_non_archival_tags(tags: list[str]) -> None:
    ecr = FakeECR(image_details=[{"imageTags": tags}])
    with pytest.raises(ValueError, match="permanent archival tag"):
        verify_archival_ecr_image(ecr, VALID_ECR_IMAGE)


@pytest.mark.parametrize(
    "tags",
    [
        [CAMPAIGN_ARCHIVAL_TAG, "gputest-20261219"],
        [RELEASE_ARCHIVAL_TAG, "gputest"],
    ],
)
def test_ecr_guard_rejects_archival_image_with_expiring_gputest_tag(tags: list[str]) -> None:
    ecr = FakeECR(image_details=[{"imageTags": tags}])
    with pytest.raises(ValueError, match="lifecycle-expiring tag"):
        verify_archival_ecr_image(ecr, VALID_ECR_IMAGE)


@pytest.mark.parametrize(
    ("tags", "expected_archival"),
    [
        ([CAMPAIGN_ARCHIVAL_TAG], [CAMPAIGN_ARCHIVAL_TAG]),
        ([RELEASE_ARCHIVAL_TAG], [RELEASE_ARCHIVAL_TAG]),
        (["cuda", CAMPAIGN_ARCHIVAL_TAG], [CAMPAIGN_ARCHIVAL_TAG]),
        ([CAMPAIGN_ARCHIVAL_TAG, RELEASE_ARCHIVAL_TAG], [CAMPAIGN_ARCHIVAL_TAG, RELEASE_ARCHIVAL_TAG]),
    ],
)
def test_ecr_guard_accepts_valid_archival_tags(tags: list[str], expected_archival: list[str]) -> None:
    ecr = FakeECR(image_details=[{"imageTags": tags}])
    result = verify_archival_ecr_image(ecr, VALID_ECR_IMAGE)

    assert result == {
        "image": VALID_ECR_IMAGE,
        "repository": "gutibm",
        "digest": f"sha256:{VALID_DIGEST_HEX}",
        "all_tags": tags,
        "archival_tags": expected_archival,
    }
    assert ecr.calls == [
        {
            "registryId": "994254241749",
            "repositoryName": "gutibm",
            "imageIds": [{"imageDigest": f"sha256:{VALID_DIGEST_HEX}"}],
        }
    ]


def test_submit_canary_verify_image_revision_enforces_archival_guard(monkeypatch: pytest.MonkeyPatch) -> None:
    submit = _load_submit_module()
    sha = "7" * 40
    monkeypatch.setattr(submit, "image_revision", lambda ecr, image: sha)

    bad_ecr = FakeECR(image_details=[{"imageTags": ["cuda", "gputest-20261219"]}])
    with pytest.raises(ValueError, match="permanent archival tag"):
        submit.verify_image_revision(bad_ecr, VALID_ECR_IMAGE, sha)

    good_ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}])
    verified = submit.verify_image_revision(good_ecr, VALID_ECR_IMAGE, sha)
    assert verified["archival_tags"] == [CAMPAIGN_ARCHIVAL_TAG]


def test_submit_core_factorial_revalidates_archival_tag_on_resume() -> None:
    submit_core = _load_module("submit_core_factorial.py", "prophage_submit_core_archival_test")
    existing = {"image": VALID_ECR_IMAGE, "job_queue": "gutibm-gpu-campaign", "job_definition": "def:1"}

    untagged_ecr = FakeECR(image_details=[{"imageTags": []}])
    with pytest.raises(ValueError, match="untagged"):
        submit_core.validate_existing_execution_settings(
            existing,
            VALID_ECR_IMAGE,
            "gutibm-gpu-campaign",
            "def:1",
            ecr=untagged_ecr,
        )

    good_ecr = FakeECR(image_details=[{"imageTags": [RELEASE_ARCHIVAL_TAG]}])
    verified = submit_core.validate_existing_execution_settings(
        existing,
        VALID_ECR_IMAGE,
        "gutibm-gpu-campaign",
        "def:1",
        ecr=good_ecr,
    )
    assert verified is not None
    assert verified["archival_tags"] == [RELEASE_ARCHIVAL_TAG]


def test_validate_core_v2_prelaunch_requires_and_verifies_archival_image(monkeypatch: pytest.MonkeyPatch) -> None:
    prelaunch = _load_module("validate_core_v2_prelaunch.py", "prophage_validate_prelaunch_archival_test")
    parsed = prelaunch.parse_args(["--image", VALID_ECR_IMAGE])
    assert parsed.image == VALID_ECR_IMAGE

    missing_errors: list[str] = []
    missing_report = prelaunch.validate_ecr_image(None, False, "us-east-1", missing_errors)
    assert missing_report["valid"] is False
    assert any("--image is required" in err for err in missing_errors)

    fake_ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}])

    class FakeBoto3:
        @staticmethod
        def client(service: str, region_name: str = ""):
            assert service == "ecr"
            return fake_ecr

    fake_botocore = types.ModuleType("botocore")
    fake_botocore_exc = types.ModuleType("botocore.exceptions")

    class FakeBotoCoreError(Exception):
        pass

    class FakeClientError(Exception):
        pass

    fake_botocore_exc.BotoCoreError = FakeBotoCoreError  # type: ignore[attr-defined]
    fake_botocore_exc.ClientError = FakeClientError  # type: ignore[attr-defined]
    fake_botocore.exceptions = fake_botocore_exc  # type: ignore[attr-defined]

    monkeypatch.setitem(sys.modules, "boto3", FakeBoto3)
    monkeypatch.setitem(sys.modules, "botocore", fake_botocore)
    monkeypatch.setitem(sys.modules, "botocore.exceptions", fake_botocore_exc)

    ok_errors: list[str] = []
    ok_report = prelaunch.validate_ecr_image(VALID_ECR_IMAGE, False, "us-east-1", ok_errors)
    assert ok_errors == []
    assert ok_report["valid"] is True
    assert ok_report["archival_tags"] == [CAMPAIGN_ARCHIVAL_TAG]

    fake_ecr.image_details = [{"imageTags": ["cuda"]}]
    bad_errors: list[str] = []
    bad_report = prelaunch.validate_ecr_image(VALID_ECR_IMAGE, False, "us-east-1", bad_errors)
    assert bad_report["valid"] is False
    assert bad_errors


def test_cpu_spot_submitters_enforce_archival_ecr_guard(monkeypatch: pytest.MonkeyPatch) -> None:
    sha = "9" * 40
    adv013 = _load_repo_script("experiments/adv013_host_colicin_selection/submit_cpu_spot.py", "adv013_submit_archival_test")
    layer2 = _load_repo_script("experiments/layer2_48h_sweep/submit_cpu_spot.py", "layer2_submit_archival_test")
    monkeypatch.setattr(adv013.submit_canary, "image_revision", lambda ecr, image: sha)
    monkeypatch.setattr(layer2.submit_canary, "image_revision", lambda ecr, image: sha)

    bad_ecr = FakeECR(image_details=[{"imageTags": ["cuda", "gputest-20261219"]}])
    good_ecr = FakeECR(image_details=[{"imageTags": [CAMPAIGN_ARCHIVAL_TAG]}])

    with pytest.raises(ValueError, match="permanent archival tag"):
        adv013.verify_image(bad_ecr, VALID_ECR_IMAGE, sha)
    adv013_ok = adv013.verify_image(good_ecr, VALID_ECR_IMAGE, sha)
    assert adv013_ok["archival_tags"] == [CAMPAIGN_ARCHIVAL_TAG]

    with pytest.raises(ValueError, match="permanent archival tag"):
        layer2.verify_image_revision_or_equivalent(bad_ecr, VALID_ECR_IMAGE, sha)
    layer2_ok = layer2.verify_image_revision_or_equivalent(good_ecr, VALID_ECR_IMAGE, sha)
    assert layer2_ok["archival_tags"] == [CAMPAIGN_ARCHIVAL_TAG]


def _write_stub_executable(directory: pathlib.Path, name: str, script: str) -> pathlib.Path:
    path = directory / name
    path.write_text(script, encoding="utf-8")
    path.chmod(0o755)
    return path


def test_ecr_retention_verify_only_accepts_mutable_with_exclusion_and_rejects_plain_mutable(tmp_path: pathlib.Path) -> None:
    script = REPO_ROOT / "deploy" / "aws" / "09_ecr_retention.sh"
    good_payload = json.dumps({
        "mutability": "MUTABLE_WITH_EXCLUSION",
        "filters": [
            {"filterType": "WILDCARD", "filter": "campaign-*"},
            {"filterType": "WILDCARD", "filter": "release-*"},
        ],
    })
    _write_stub_executable(
        tmp_path,
        "aws",
        f"#!/usr/bin/env bash\nprintf '%s\\n' '{good_payload}'\n",
    )
    env = {**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"}
    ok = subprocess.run(["bash", str(script), "--verify-only"], env=env, capture_output=True, text=True, check=False)
    assert ok.returncode == 0, ok.stderr

    bad_payload = json.dumps({"mutability": "MUTABLE", "filters": []})
    _write_stub_executable(
        tmp_path,
        "aws",
        f"#!/usr/bin/env bash\nprintf '%s\\n' '{bad_payload}'\n",
    )
    bad = subprocess.run(["bash", str(script), "--verify-only"], env=env, capture_output=True, text=True, check=False)
    assert bad.returncode != 0
    assert "MUTABLE_WITH_EXCLUSION" in bad.stderr


def test_push_image_script_aborts_on_existing_archival_tag(tmp_path: pathlib.Path) -> None:
    script = REPO_ROOT / "deploy" / "aws" / "01_push_image.sh"
    _write_stub_executable(
        tmp_path,
        "aws",
        (
            "#!/usr/bin/env bash\n"
            "if [[ \"$1 $2\" == 'sts get-caller-identity' ]]; then echo 994254241749; exit 0; fi\n"
            "if [[ \"$1 $2\" == 'ecr describe-repositories' ]]; then exit 0; fi\n"
            "if [[ \"$1 $2\" == 'ecr describe-images' ]]; then exit 0; fi\n"
            "exit 0\n"
        ),
    )
    _write_stub_executable(tmp_path, "docker", "#!/usr/bin/env bash\necho 'docker should not run' >&2\nexit 99\n")
    env = {
        **os.environ,
        "PATH": f"{tmp_path}:{os.environ['PATH']}",
        "ARCHIVAL_TAG": CAMPAIGN_ARCHIVAL_TAG,
    }
    res = subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True, check=False)
    assert res.returncode != 0
    assert "already exists" in res.stderr
    assert "docker should not run" not in res.stderr

