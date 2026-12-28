"""Behaviour of the Layer-2/3 Batch entrypoint with stubbed aws/mpirun commands."""

from __future__ import annotations

import hashlib
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
ENTRY = REPO_ROOT / "deploy" / "aws" / "layer2" / "layer2_entry.py"
OUT = "bucket/out/3"
ATTEMPT = f"{OUT}/output.layer2/attempt_1"

AWS_STUB = """#!/usr/bin/env python3
import os, pathlib, shutil, sys, time
source, target = sys.argv[3:5]
root = pathlib.Path(os.environ["FAKE_S3"])
def local(uri):
    return root / uri[5:] if uri.startswith("s3://") else pathlib.Path(uri)
deny = os.environ.get("FAKE_S3_DENY")
if '"running"' in (local(source).read_text(errors="ignore") if local(source).is_file() else ""):
    time.sleep(float(os.environ.get("FAKE_HEARTBEAT_STALL", "0")))
if target.endswith("attempt_manifest.json") and "FAKE_MANIFEST_STALL" in os.environ:
    print("manifest upload started", flush=True)
    time.sleep(1)
if (deny and deny in target) or not local(source).is_file():
    sys.exit(1)
local(target).parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(local(source), local(target))
"""

MPIRUN_STUB = """#!/usr/bin/env python3
import json, os, pathlib, signal, sys, time
cfg = json.loads(pathlib.Path(sys.argv[-1]).read_text())
print("engine started", flush=True)
if os.environ.get("STUB_HANG"):
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    time.sleep(60)
layer = cfg.get("layer2") or cfg["layer3"]
table = layer.get("patch_table_v2_path")
if table:
    json.loads(pathlib.Path(table).read_text())
skip = os.environ.get("STUB_SKIP", "<none>")
def emit(path):
    if skip in path:
        return
    pathlib.Path(path).write_text("{}" if path.endswith(".json") else "t,n\\n0,1\\n")
for key, value in layer.items():
    if key.endswith("_file"):
        emit(value)
for host in range(layer.get("cohousing_n_hosts", 0)):
    for key in ("timeseries_file", "strain_timeseries_file"):
        path = pathlib.Path(layer[key])
        emit(str(path.with_name(f"{path.stem}_host_{host}{path.suffix}")))
if "cohousing_n_hosts" in layer:
    emit(layer["timeseries_file"].replace("_timeseries.csv", "_cage_timeseries.csv"))
if "STUB_UNREADABLE" in os.environ:
    os.chmod(layer["timeseries_file"], 0)
sys.exit(int(os.environ.get("STUB_EXIT", "0")))
"""


class Harness:
    def __init__(self, root: Path) -> None:
        self.root = root
        self.s3 = root / "s3"
        bin_dir = root / "bin"
        install = root / "opt"
        for path in (self.s3, bin_dir, install):
            path.mkdir()
        for name, body in (("aws", AWS_STUB), ("mpirun", MPIRUN_STUB)):
            (bin_dir / name).write_text(body)
            (bin_dir / name).chmod(0o755)
        self.entry = install / "layer2_entry.py"
        self.entry.write_bytes(ENTRY.read_bytes())
        (install / "entry.sh").write_text('#!/bin/sh\necho "LAYER1 $INPUT_S3_PREFIX"\nexit 17\n')
        (install / "entry.sh").chmod(0o755)
        (install / "annotate_execution_metadata.py").write_text(
            f"import sys\nsys.path.insert(0, {str(REPO_ROOT / 'deploy' / 'aws')!r})\n"
            "import importlib.util as u\n"
            f"s = u.spec_from_file_location('real', {str(REPO_ROOT / 'deploy/aws/annotate_execution_metadata.py')!r})\n"
            "m = u.module_from_spec(s); s.loader.exec_module(m)\n"
            "build_execution_metadata = m.build_execution_metadata\n"
        )
        binary = install / "gut_ibm"
        binary.write_bytes(b"binary")
        self.env = {
            "PATH": f"{bin_dir}:{Path(sys.executable).parent}:{os.environ['PATH']}",
            "FAKE_S3": str(self.s3),
            "GUTIBM_WORK_DIR": str(root / "work"),
            "GUTIBM_BINARY": str(binary),
            "GUTIBM_BINARY_SHA256": hashlib.sha256(b"binary").hexdigest(),
            "INPUT_S3_PREFIX": "s3://bucket/in/",
            "OUTPUT_S3_PREFIX": "s3://bucket/out",
            "AWS_BATCH_JOB_ARRAY_INDEX": "3",
            "AWS_BATCH_JOB_ID": "job-1",
            "LAYER2_STOP_GRACE_SECONDS": "0.5",
        }

    def put(self, key: str, text: str) -> str:
        path = self.s3 / "bucket" / key
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return hashlib.sha256(text.encode()).hexdigest()

    def start(self, config: Any, **env: str) -> subprocess.Popen[str]:
        self.put("in/3/input.json", config if isinstance(config, str) else json.dumps(config))
        return subprocess.Popen(
            [sys.executable, str(self.entry)],
            env={**self.env, **env},
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

    def run(self, config: Any, **env: str) -> tuple[int, str]:
        process = self.start(config, **env)
        output, _ = process.communicate(timeout=60)
        return process.returncode, output

    def json(self, key: str) -> dict[str, Any]:
        return json.loads((self.s3 / key).read_text())

    def final_manifest_exists(self) -> bool:
        return (self.s3 / OUT / "output.layer2_manifest.json").exists()


@pytest.fixture
def harness(tmp_path: Path) -> Harness:
    return Harness(tmp_path)


def layer2_config(**extra: Any) -> dict[str, Any]:
    return {
        "gpu_enabled": False,
        "layer2": {
            "enabled": True,
            "timeseries_file": "out/a_ts.csv",
            "provenance_file": "out/a_prov.json",
            **extra,
        },
    }


def patch_table(tag: str = "campaign-ptv2-5cef4d36-20261224", **summary: Any) -> str:
    return json.dumps(
        {
            "schema_version": "2.0.0",
            "format_version": 4,
            "contract_id": "INTERFACES_V2",
            "provenance": {
                "ecr_archival_tag": tag,
                "gutibm_git_sha": "5cef4d36",
                "generated_utc": "2026-12-26T00:00:00Z",
                "wave_f0_signed_pass": True,
            },
            "colicin_and_prophage_binding": {
                "t_unit_patch_mol_m3": 1e-8,
                "t_unit_recalibration_status": "CALIBRATED_POST_TRACK_D",
            },
            "validation_summary": {"validation_passed": True, "all_knots_n_ge_10": True, **summary},
        }
    )


@pytest.mark.parametrize("config", [{"seed": 1}, {"layer2": {"enabled": False}}, "seed 1"])
def test_configs_without_an_enabled_layer_exec_the_layer1_entrypoint(harness, config):
    code, output = harness.run(config)
    assert code == 17
    assert "LAYER1 s3://bucket/in/" in output
    assert not (harness.s3 / "bucket" / "out").exists()


def test_layer2_uploads_declared_files_metadata_and_final_manifest(harness):
    code, output = harness.run(layer2_config())
    assert code == 0, output
    manifest = harness.json(f"{OUT}/output.layer2_manifest.json")
    assert {row["name"] for row in manifest["artifacts"]} == {"a_ts.csv", "a_prov.json"}
    assert all(
        row["present"] is True and row["required"] is True
        for row in manifest["execution_artifacts"]
    )
    for row in [*manifest["artifacts"], *manifest["execution_artifacts"]]:
        uploaded = (harness.s3 / row["uri"].removeprefix("s3://")).read_bytes()
        assert hashlib.sha256(uploaded).hexdigest() == row["sha256"]
    metadata = harness.json(f"{ATTEMPT}/execution_metadata.json")
    assert (metadata["backend"], metadata["batch_job_id"]) == ("host", "job-1")
    assert harness.json(f"{OUT}/status.json")["state"] == "succeeded"


def test_flat_dotted_keys_follow_the_same_contract(harness):
    config = layer2_config()
    config["layer2.lean_snapshot_file"] = "out/b.csv"
    harness.run(config, STUB_SKIP="b.csv")
    manifest = harness.json(f"{ATTEMPT}/attempt_manifest.json")
    assert manifest["failures"] == ["layer2.lean_snapshot_file (b.csv): missing"]


def test_cage_run_declares_every_derived_host_file(harness):
    config = {
        "layer3": {
            "enabled": True,
            "cohousing_n_hosts": 2,
            "timeseries_file": "outputs/c_timeseries.csv",
            "strain_timeseries_file": "outputs/c_strain_timeseries.csv",
            "provenance_file": "outputs/c_provenance.json",
        }
    }
    code, output = harness.run(config)
    assert code == 0, output
    rows = harness.json(f"{OUT}/output.layer2_manifest.json")["artifacts"]
    assert all(row["declared"] and row["required"] for row in rows)
    assert {row["name"] for row in rows} == {
        "c_timeseries.csv",
        "c_timeseries_host_0.csv",
        "c_timeseries_host_1.csv",
        "c_cage_timeseries.csv",
        "c_strain_timeseries.csv",
        "c_strain_timeseries_host_0.csv",
        "c_strain_timeseries_host_1.csv",
        "c_provenance.json",
    }


@pytest.mark.parametrize(
    ("env", "expected"),
    [
        ({"STUB_SKIP": "a_ts.csv"}, 5),
        ({"STUB_EXIT": "9"}, 9),
        ({"FAKE_S3_DENY": "a_ts.csv"}, 6),
        ({"REQUIRE_GPU": "1"}, 42),
    ],
)
def test_failed_runs_keep_evidence_but_never_publish_a_final_manifest(harness, env, expected):
    code, _ = harness.run(layer2_config(), **env)
    assert code == expected
    assert harness.json(f"{ATTEMPT}/attempt_manifest.json")["status"] == "failed"
    assert (harness.s3 / ATTEMPT / "run.log").exists()
    assert (harness.s3 / ATTEMPT / "a_prov.json").exists()
    assert not harness.final_manifest_exists()
    assert harness.json(f"{OUT}/status.json")["state"] == "failed"


def test_sigterm_kills_an_unresponsive_engine_and_uploads_the_log(harness):
    process = harness.start(layer2_config(), STUB_HANG="1")
    assert process.stdout is not None
    for line in process.stdout:
        if "engine started" in line:
            break
    started = time.monotonic()
    process.send_signal(signal.SIGTERM)
    process.communicate(timeout=30)
    assert process.returncode != 0
    assert time.monotonic() - started < 20
    assert "stopped: SIGTERM" in harness.json(f"{ATTEMPT}/attempt_manifest.json")["failures"]
    assert not harness.final_manifest_exists()


@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores file modes")
def test_unreadable_output_still_uploads_the_other_evidence(harness):
    code, _ = harness.run(layer2_config(), STUB_UNREADABLE="1")
    assert code == 5
    manifest = harness.json(f"{ATTEMPT}/attempt_manifest.json")
    uploaded = {row["name"]: row["uploaded"] for row in manifest["artifacts"]}
    assert uploaded == {"a_ts.csv": False, "a_prov.json": True}
    assert not harness.final_manifest_exists()


def test_sigterm_after_the_engine_finished_still_publishes_consistently(harness):
    process = harness.start(layer2_config(), FAKE_MANIFEST_STALL="1")
    assert process.stdout is not None
    for line in process.stdout:
        if "manifest upload started" in line:
            break
    process.send_signal(signal.SIGTERM)
    process.communicate(timeout=30)
    assert process.returncode == 0
    assert harness.json(f"{OUT}/output.layer2_manifest.json")["status"] == "succeeded"
    assert harness.json(f"{OUT}/status.json")["state"] == "succeeded"


def test_stalled_heartbeat_does_not_block_shutdown(harness):
    process = harness.start(
        layer2_config(), STUB_HANG="1", FAKE_HEARTBEAT_STALL="50", CHECKPOINT_INTERVAL_SECONDS="0.1"
    )
    assert process.stdout is not None
    for line in process.stdout:
        if "engine started" in line:
            break
    time.sleep(1)
    started = time.monotonic()
    process.send_signal(signal.SIGTERM)
    process.communicate(timeout=60)
    assert time.monotonic() - started < 20
    assert harness.json(f"{ATTEMPT}/attempt_manifest.json")["status"] == "failed"


def test_locked_patch_table_is_injected_over_the_configured_path(harness):
    sha = harness.put("tables/t.json", patch_table())
    config = layer2_config(
        use_patch_table_v2=True, patch_table_v2_path="data/patch_table_v2_locked.json"
    )
    code, output = harness.run(
        config, PATCH_TABLE_V2_S3_URI="s3://bucket/tables/t.json", PATCH_TABLE_V2_SHA256=sha
    )
    assert code == 0, output
    table = harness.json(f"{ATTEMPT}/execution_metadata.json")["patch_table_v2"]
    assert table["sha256"] == sha
    assert table["configured_path"] == "data/patch_table_v2_locked.json"
    effective = harness.json(f"{ATTEMPT}/input.effective.json")
    assert effective["layer2"]["patch_table_v2_path"] == table["container_path"]


@pytest.mark.parametrize(
    ("body", "sha", "uri", "message"),
    [
        (patch_table(), None, None, "requires a valid PATCH_TABLE_V2_S3_URI"),
        (patch_table(), "", "s3://bucket/tables/t.json", "must be the 64-hex"),
        (patch_table(), "0" * 64, "s3://bucket/tables/t.json", "SHA-256 mismatch"),
        (patch_table(), None, "s3://bucket/tables/none.json", "could not download"),
        (patch_table(validation_passed=False), None, "s3://bucket/tables/t.json", "not locked"),
        (patch_table("campaign-selftest-5cef4d36-20261224"), None, "s3://bucket/tables/t.json", "self-test"),
        ("{}", None, "s3://bucket/tables/t.json", "schema_version"),
        ("[]", None, "s3://bucket/tables/t.json", "malformed"),
    ],
)
def test_bad_patch_table_injection_stops_before_the_engine(harness, body, sha, uri, message):
    actual = harness.put("tables/t.json", body)
    env = {"PATCH_TABLE_V2_SHA256": actual if sha is None else sha}
    if uri:
        env["PATCH_TABLE_V2_S3_URI"] = uri
    config = layer2_config(use_patch_table_v2=True, patch_table_v2_path="data/t.json")
    code, output = harness.run(config, **env)
    assert code == 2
    assert message in output
    assert "engine started" not in output
    assert harness.json(f"{OUT}/status.json")["state"] == "failed"


@pytest.mark.parametrize(
    ("config", "env", "message"),
    [
        (layer2_config(), {"PATCH_TABLE_V2_S3_URI": "s3://b/t.json"}, "is not true"),
        (layer2_config(), {"CHECKPOINT_S3_PREFIX": "s3://b/c/"}, "not supported"),
        (layer2_config(), {"MPI_RANKS": "2"}, "MPI_RANKS=1"),
        (layer2_config(), {"GUTIBM_BINARY_SHA256": "0" * 64}, "!= pinned"),
        (layer2_config(checkpoint_file="other/a_ts.csv"), {}, "collides"),
        ({"layer2": {"enabled": True}}, {}, "declares no output"),
        ({"layer2": {"enabled": True}, "layer3": {"enabled": True}}, {}, "mutually exclusive"),
        ({"seed": 1}, {"PATCH_TABLE_V2_S3_URI": "s3://b/t.json"}, "not Layer-2/3"),
    ],
)
def test_contract_violations_fail_before_the_engine(harness, config, env, message):
    code, output = harness.run(config, **env)
    assert code == 2
    assert message in output
    assert "engine started" not in output
