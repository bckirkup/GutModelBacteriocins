"""PR-A tests: container signal traps, atomic completion receipts, collector fail-closed validation,
recovery requeuing, and CPU 6-hour timeout floor (closes ADV-052, ADV-022).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS_DIR = REPO_ROOT / "experiments"
PYTHON_DIR = REPO_ROOT / "python"
for _p in (str(EXPERIMENTS_DIR), str(PYTHON_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from cycle8_ops import batch_ops, repair_jobs

ENTRY_SH = REPO_ROOT / "deploy/aws/entry.sh"
LAYER2_ENTRY = REPO_ROOT / "deploy/aws/layer2/layer2_entry.py"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_executable(path: Path, body: str) -> Path:
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def _make_stub_aws_and_mpirun(bin_dir: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    _write_executable(
        bin_dir / "aws",
        """#!/usr/bin/env python3
import os, shutil, sys
from pathlib import Path

store = Path(os.environ["FAKE_S3_DIR"])
log_path = Path(os.environ["FAKE_S3_LOG"])
args = sys.argv[1:]

def to_path(uri: str) -> Path:
    assert uri.startswith("s3://"), uri
    return store / uri[len("s3://"):]

if len(args) >= 4 and args[0] == "s3" and args[1] == "cp":
    src, dst = args[2], args[3]
    if src.startswith("s3://"):
        src_p = to_path(src)
        if not src_p.is_file():
            sys.exit(1)
        Path(dst).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src_p, dst)
        sys.exit(0)
    if dst.startswith("s3://"):
        dst_p = to_path(dst)
        dst_p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst_p)
        with log_path.open("a", encoding="utf-8") as handle:
            handle.write(f"PUT {dst}\\n")
        sys.exit(0)
elif len(args) >= 3 and args[0] == "s3" and args[1] == "ls":
    target = to_path(args[2])
    if target.is_file():
        print(f"2027-01-01 00:00:00 {target.stat().st_size} {target.name}")
        sys.exit(0)
    sys.exit(1)
elif len(args) >= 3 and args[0] == "s3" and args[1] == "rm":
    target = to_path(args[2])
    if target.exists():
        target.unlink()
    sys.exit(0)
sys.exit(0)
""",
    )
    _write_executable(
        bin_dir / "mpirun",
        """#!/usr/bin/env bash
set -euo pipefail
while [[ $# -gt 0 ]]; do
  case "$1" in
    -np) shift 2 ;;
    *) break ;;
  esac
done
exec "$@"
""",
    )


def _make_fake_layer1_binary(bin_dir: Path) -> Path:
    return _write_executable(
        bin_dir / "fake_gut_ibm",
        """#!/usr/bin/env python3
import json, os, signal, sys, time
from pathlib import Path
import h5py, numpy as np

cfg = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
h5_path = Path(cfg["hdf5_file"])
mode = os.environ.get("FAKE_SIM_MODE", "normal")
ready_file = os.environ.get("FAKE_SIM_READY")
sig_log = os.environ.get("FAKE_SIM_SIGLOG")

def write_h5(term_code: int, step: int) -> None:
    h5_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(h5_path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(term_code))
        prov.create_dataset("termination_step", data=np.int64(step))
        prov.create_dataset("termination_time", data=np.float64(step * 60.0))
        prov.create_dataset("completed_total_time", data=np.bool_(term_code == 0))
        summary = handle.create_group("summary")
        for s in sorted({0, step}):
            grp = summary.create_group(f"step_{s:06d}")
            grp.create_dataset("time", data=np.float64(s * 60.0))
            grp.create_dataset("n_total", data=np.int64(10))
            grp.create_dataset("n_by_type", data=np.array([10], dtype=np.int64))

if mode == "trap_signal_exit_0":
    caught = {"sig": None}
    def handler(signum, _frame):
        caught["sig"] = signum
        if sig_log:
            Path(sig_log).write_text(str(signum), encoding="utf-8")
    signal.signal(signal.SIGTERM, handler)
    signal.signal(signal.SIGINT, handler)
    if ready_file:
        Path(ready_file).write_text(str(os.getpid()), encoding="utf-8")
    deadline = time.monotonic() + 15.0
    while caught["sig"] is None and time.monotonic() < deadline:
        time.sleep(0.05)
    # Reproduces PR #665 arm-29: child traps SIGTERM and exits 0.
    write_h5(term_code=2, step=3)
    sys.exit(0)
elif mode == "incomplete_h5":
    write_h5(term_code=2, step=4)
    sys.exit(0)
else:
    write_h5(term_code=0, step=10)
    sys.exit(0)
""",
    )


def _make_fake_layer2_binary(bin_dir: Path) -> Path:
    return _write_executable(
        bin_dir / "fake_gut_ibm_l2",
        """#!/usr/bin/env python3
import json, os, signal, sys, time
from pathlib import Path

cfg = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
l2 = cfg["layer2"]
mode = os.environ.get("FAKE_SIM_MODE", "normal")
ready_file = os.environ.get("FAKE_SIM_READY")
sig_log = os.environ.get("FAKE_SIM_SIGLOG")

def write_artifacts() -> None:
    Path(l2["timeseries_file"]).write_text("step,pop\\n0,10\\n10,12\\n", encoding="utf-8")
    Path(l2["provenance_file"]).write_text(
        json.dumps({"final_step": 10, "seed": cfg.get("seed")}) + "\\n", encoding="utf-8"
    )

if mode == "trap_signal_exit_0":
    caught = {"sig": None}
    def handler(signum, _frame):
        caught["sig"] = signum
        if sig_log:
            Path(sig_log).write_text(str(signum), encoding="utf-8")
    signal.signal(signal.SIGTERM, handler)
    signal.signal(signal.SIGINT, handler)
    if ready_file:
        Path(ready_file).write_text(str(os.getpid()), encoding="utf-8")
    deadline = time.monotonic() + 15.0
    while caught["sig"] is None and time.monotonic() < deadline:
        time.sleep(0.05)
    write_artifacts()
    sys.exit(0)
write_artifacts()
sys.exit(0)
""",
    )


# ---------------------------------------------------------------------------
# (a) & (b) deploy/aws/entry.sh signal traps & atomic completion receipts
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("sig", "expected_rc"),
    [
        (signal.SIGTERM, 143),
        (signal.SIGINT, 130),
    ],
)
def test_entry_sh_forced_signal_exits_nonzero_and_emits_zero_receipts(
    tmp_path: Path, sig: signal.Signals, expected_rc: int
):
    bin_dir = tmp_path / "bin"
    _make_stub_aws_and_mpirun(bin_dir)
    sim_bin = _make_fake_layer1_binary(bin_dir)
    s3_dir = tmp_path / "s3"
    s3_log = tmp_path / "s3.log"
    work_dir = tmp_path / "work"
    ready = tmp_path / "ready"
    sig_log = tmp_path / "sig.log"

    inp = s3_dir / "inputs/arm29/input.json"
    inp.parent.mkdir(parents=True, exist_ok=True)
    inp.write_text(
        json.dumps({"_arm_id": "arm_029", "seed": 2929, "total_time": 600.0, "bio_dt": 60.0}),
        encoding="utf-8",
    )

    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:{env['PATH']}",
            "FAKE_S3_DIR": str(s3_dir),
            "FAKE_S3_LOG": str(s3_log),
            "FAKE_SIM_MODE": "trap_signal_exit_0",
            "FAKE_SIM_READY": str(ready),
            "FAKE_SIM_SIGLOG": str(sig_log),
            "GUTIBM_BINARY": str(sim_bin),
            "GUTIBM_WORK_DIR": str(work_dir),
            "INPUT_S3_URI": "s3://inputs/arm29/input.json",
            "OUTPUT_S3_URI": "s3://outputs/arm29/output.h5.gz",
            "AWS_BATCH_JOB_ID": "batch-parent:29",
            "AWS_BATCH_JOB_ARRAY_INDEX": "29",
            "MEMORY_GUARD": "0",
            "CHECKPOINT_INTERVAL_SECONDS": "60",
        }
    )

    proc = subprocess.Popen(
        ["bash", str(ENTRY_SH)],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    deadline = time.monotonic() + 10.0
    while not ready.is_file() and time.monotonic() < deadline:
        assert proc.poll() is None, f"entry.sh exited early: {proc.stderr.read()}"
        time.sleep(0.05)
    assert ready.is_file(), "simulation did not signal readiness"

    proc.send_signal(sig)
    _stdout, _stderr = proc.communicate(timeout=15)

    assert proc.returncode == expected_rc
    assert sig_log.is_file() and int(sig_log.read_text().strip()) == int(sig)
    assert not (s3_dir / "outputs/arm29/COMPLETION_RECEIPT.json").exists()
    assert not (work_dir / "COMPLETION_RECEIPT.json").exists()
    assert not (s3_dir / "outputs/arm29/output.h5.gz").exists()


def test_entry_sh_normal_completion_emits_atomic_receipt_with_matching_sha256(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    _make_stub_aws_and_mpirun(bin_dir)
    sim_bin = _make_fake_layer1_binary(bin_dir)
    s3_dir = tmp_path / "s3"
    s3_log = tmp_path / "s3.log"
    work_dir = tmp_path / "work"

    inp = s3_dir / "inputs/arm0/input.json"
    inp.parent.mkdir(parents=True, exist_ok=True)
    inp.write_text(
        json.dumps({"_arm_id": "arm_000", "seed": 777, "total_time": 600.0, "bio_dt": 60.0}),
        encoding="utf-8",
    )

    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:{env['PATH']}",
            "FAKE_S3_DIR": str(s3_dir),
            "FAKE_S3_LOG": str(s3_log),
            "FAKE_SIM_MODE": "normal",
            "GUTIBM_BINARY": str(sim_bin),
            "GUTIBM_WORK_DIR": str(work_dir),
            "INPUT_S3_URI": "s3://inputs/arm0/input.json",
            "OUTPUT_S3_URI": "s3://outputs/arm0/output.h5.gz",
            "AWS_BATCH_JOB_ID": "batch-parent:0",
            "AWS_BATCH_JOB_ARRAY_INDEX": "0",
            "MEMORY_GUARD": "0",
            "CHECKPOINT_INTERVAL_SECONDS": "60",
        }
    )

    completed = subprocess.run(
        ["bash", str(ENTRY_SH)],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr

    gz_path = s3_dir / "outputs/arm0/output.h5.gz"
    receipt_path = s3_dir / "outputs/arm0/COMPLETION_RECEIPT.json"
    assert gz_path.is_file() and gz_path.stat().st_size > 0
    assert receipt_path.is_file() and receipt_path.stat().st_size > 0

    uploads = [line.strip() for line in s3_log.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert uploads[-1] == "PUT s3://outputs/arm0/COMPLETION_RECEIPT.json"
    assert "PUT s3://outputs/arm0/output.h5.gz" in uploads[:-1]

    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    gz_bytes = gz_path.read_bytes()
    h5_bytes = gzip.decompress(gz_bytes)
    assert receipt["schema"] == "gutibm_completion_receipt.v1"
    assert receipt["arm_id"] == "arm_000"
    assert receipt["seed"] == 777
    assert receipt["termination_reason_code"] == 0
    assert receipt["byte_size"] == len(gz_bytes)
    assert receipt["output_sha256"] == _sha256_bytes(gz_bytes)
    assert receipt["output_h5_byte_size"] == len(h5_bytes)
    assert receipt["output_h5_sha256"] == _sha256_bytes(h5_bytes)
    assert receipt["final_step"] == 10
    assert receipt["expected_steps"] == 10


def test_entry_sh_refuses_receipt_when_termination_reason_code_nonzero(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    _make_stub_aws_and_mpirun(bin_dir)
    sim_bin = _make_fake_layer1_binary(bin_dir)
    s3_dir = tmp_path / "s3"
    s3_log = tmp_path / "s3.log"
    work_dir = tmp_path / "work"

    inp = s3_dir / "inputs/arm1/input.json"
    inp.parent.mkdir(parents=True, exist_ok=True)
    inp.write_text(
        json.dumps({"_arm_id": "arm_001", "seed": 11, "total_time": 600.0, "bio_dt": 60.0}),
        encoding="utf-8",
    )

    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:{env['PATH']}",
            "FAKE_S3_DIR": str(s3_dir),
            "FAKE_S3_LOG": str(s3_log),
            "FAKE_SIM_MODE": "incomplete_h5",
            "GUTIBM_BINARY": str(sim_bin),
            "GUTIBM_WORK_DIR": str(work_dir),
            "INPUT_S3_URI": "s3://inputs/arm1/input.json",
            "OUTPUT_S3_URI": "s3://outputs/arm1/output.h5.gz",
            "AWS_BATCH_JOB_ID": "batch-parent:1",
            "AWS_BATCH_JOB_ARRAY_INDEX": "1",
            "MEMORY_GUARD": "0",
            "CHECKPOINT_INTERVAL_SECONDS": "60",
        }
    )

    completed = subprocess.run(
        ["bash", str(ENTRY_SH)],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode != 0
    assert not (s3_dir / "outputs/arm1/COMPLETION_RECEIPT.json").exists()


# ---------------------------------------------------------------------------
# deploy/aws/layer2/layer2_entry.py signal traps & completion receipt tests
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("sig", "expected_rc"),
    [
        (signal.SIGTERM, 143),
        (signal.SIGINT, 130),
    ],
)
def test_layer2_entry_forced_signal_exits_nonzero_and_emits_zero_receipts(
    tmp_path: Path, sig: signal.Signals, expected_rc: int
):
    bin_dir = tmp_path / "bin"
    _make_stub_aws_and_mpirun(bin_dir)
    sim_bin = _make_fake_layer2_binary(bin_dir)
    s3_dir = tmp_path / "s3"
    s3_log = tmp_path / "s3.log"
    work_dir = tmp_path / "work"
    ready = tmp_path / "ready"
    sig_log = tmp_path / "sig.log"

    inp = s3_dir / "inputs/l2/input.json"
    inp.parent.mkdir(parents=True, exist_ok=True)
    inp.write_text(
        json.dumps(
            {
                "_arm_id": "f2b_arm_007",
                "seed": 707,
                "total_time": 600.0,
                "bio_dt": 60.0,
                "layer2": {
                    "enabled": True,
                    "timeseries_file": "timeseries.csv",
                    "provenance_file": "provenance.json",
                },
            }
        ),
        encoding="utf-8",
    )

    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:{env['PATH']}",
            "PYTHONPATH": str(REPO_ROOT / "deploy/aws"),
            "FAKE_S3_DIR": str(s3_dir),
            "FAKE_S3_LOG": str(s3_log),
            "FAKE_SIM_MODE": "trap_signal_exit_0",
            "FAKE_SIM_READY": str(ready),
            "FAKE_SIM_SIGLOG": str(sig_log),
            "GUTIBM_BINARY": str(sim_bin),
            "GUTIBM_BINARY_SHA256": _sha256_bytes(sim_bin.read_bytes()),
            "GUTIBM_WORK_DIR": str(work_dir),
            "INPUT_S3_URI": "s3://inputs/l2/input.json",
            "OUTPUT_S3_URI": "s3://outputs/l2/output.h5.gz",
            "AWS_BATCH_JOB_ID": "l2-parent:7",
            "AWS_BATCH_JOB_ARRAY_INDEX": "7",
            "LAYER2_SPOT_POLL_SECONDS": "60",
        }
    )

    proc = subprocess.Popen(
        [sys.executable, str(LAYER2_ENTRY)],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    deadline = time.monotonic() + 10.0
    while not ready.is_file() and time.monotonic() < deadline:
        assert proc.poll() is None, f"layer2_entry exited early: {proc.stderr.read()}"
        time.sleep(0.05)
    assert ready.is_file(), "layer2 child did not reach ready state"

    proc.send_signal(sig)
    _stdout, _stderr = proc.communicate(timeout=15)

    assert proc.returncode == expected_rc
    assert sig_log.is_file() and int(sig_log.read_text().strip()) == int(sig)
    assert not (s3_dir / "outputs/l2/output.layer2_manifest.json").exists()
    assert not (s3_dir / "outputs/l2/COMPLETION_RECEIPT.json").exists()


def test_layer2_entry_normal_completion_uploads_receipt_last_with_matching_sha256(tmp_path: Path):
    bin_dir = tmp_path / "bin"
    _make_stub_aws_and_mpirun(bin_dir)
    sim_bin = _make_fake_layer2_binary(bin_dir)
    s3_dir = tmp_path / "s3"
    s3_log = tmp_path / "s3.log"
    work_dir = tmp_path / "work"

    inp = s3_dir / "inputs/l2ok/input.json"
    inp.parent.mkdir(parents=True, exist_ok=True)
    inp.write_text(
        json.dumps(
            {
                "_arm_id": "f2b_arm_008",
                "seed": 808,
                "total_time": 600.0,
                "bio_dt": 60.0,
                "layer2": {
                    "enabled": True,
                    "timeseries_file": "timeseries.csv",
                    "provenance_file": "provenance.json",
                },
            }
        ),
        encoding="utf-8",
    )

    env = os.environ.copy()
    env.update(
        {
            "PATH": f"{bin_dir}:{env['PATH']}",
            "PYTHONPATH": str(REPO_ROOT / "deploy/aws"),
            "FAKE_S3_DIR": str(s3_dir),
            "FAKE_S3_LOG": str(s3_log),
            "FAKE_SIM_MODE": "normal",
            "GUTIBM_BINARY": str(sim_bin),
            "GUTIBM_BINARY_SHA256": _sha256_bytes(sim_bin.read_bytes()),
            "GUTIBM_WORK_DIR": str(work_dir),
            "INPUT_S3_URI": "s3://inputs/l2ok/input.json",
            "OUTPUT_S3_URI": "s3://outputs/l2ok/output.h5.gz",
            "AWS_BATCH_JOB_ID": "l2-parent:8",
            "AWS_BATCH_JOB_ARRAY_INDEX": "8",
            "LAYER2_SPOT_POLL_SECONDS": "60",
        }
    )

    completed = subprocess.run(
        [sys.executable, str(LAYER2_ENTRY)],
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr

    manifest_path = s3_dir / "outputs/l2ok/output.layer2_manifest.json"
    receipt_path = s3_dir / "outputs/l2ok/COMPLETION_RECEIPT.json"
    assert manifest_path.is_file()
    assert receipt_path.is_file()

    uploads = [line.strip() for line in s3_log.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert uploads[-1] == "PUT s3://outputs/l2ok/COMPLETION_RECEIPT.json"
    assert "PUT s3://outputs/l2ok/output.layer2_manifest.json" in uploads[:-1]

    manifest_bytes = manifest_path.read_bytes()
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert receipt["schema"] == "gutibm_completion_receipt.v1"
    assert receipt["arm_id"] == "f2b_arm_008"
    assert receipt["seed"] == 808
    assert receipt["termination_reason_code"] == 0
    assert receipt["byte_size"] == len(manifest_bytes)
    assert receipt["output_sha256"] == _sha256_bytes(manifest_bytes)
    assert receipt["final_step"] == 10
    assert receipt["expected_steps"] == 10


# ---------------------------------------------------------------------------
# (c) Collector fail-closed receipt verification & recovery requeuing
# ---------------------------------------------------------------------------


class _FakeS3:
    def __init__(self) -> None:
        self.objects: dict[tuple[str, str], bytes] = {}

    def put(self, uri: str, data: bytes) -> None:
        bucket, key = uri.removeprefix("s3://").split("/", 1)
        self.objects[(bucket, key)] = data

    def head_object(self, Bucket: str, Key: str) -> dict:
        if (Bucket, Key) not in self.objects:
            raise FileNotFoundError(Key)
        return {"ContentLength": len(self.objects[(Bucket, Key)]), "ETag": "fake"}

    def download_file(self, Bucket: str, Key: str, Filename: str) -> None:
        Path(Filename).write_bytes(self.objects[(Bucket, Key)])

    def get_object(self, Bucket: str, Key: str) -> dict:
        if (Bucket, Key) not in self.objects:
            raise FileNotFoundError(Key)
        return {"Body": io.BytesIO(self.objects[(Bucket, Key)])}

    def list_objects_v2(self, **_kwargs) -> dict:
        return {"KeyCount": 0, "Contents": []}


class _FakeBatchSucceeded:
    def __init__(self, job_ids: list[str]) -> None:
        self.job_ids = job_ids
        self.submitted: list[dict] = []

    def list_jobs(self, **_kwargs) -> dict:
        return {"jobSummaryList": [{"jobId": j} for j in self.job_ids], "nextToken": None}

    def describe_jobs(self, jobs: list[str]) -> dict:
        return {
            "jobs": [
                {"jobId": job_id, "status": "SUCCEEDED", "statusReason": "Essential container in task exited"}
                for job_id in jobs
            ]
        }

    def submit_job(self, **kwargs) -> dict:
        self.submitted.append(kwargs)
        return {"jobId": f"repair-job-{len(self.submitted)}"}


def _build_valid_layer1_h5_gz(tmp_path: Path, *, job_id: str, job_def: str) -> tuple[bytes, bytes]:
    raw_h5 = tmp_path / "valid_arm.h5"
    exec_meta = {
        "gpu_enabled": False,
        "omp_threads": "1",
        "mpi_ranks": "1",
        "hardware_queue": batch_ops.CPU_QUEUE,
        "job_definition": job_def,
        "batch_job_id": job_id,
        "backend": "host",
        "delivery_mode": "delivery",
    }
    with h5py.File(raw_h5, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(0))
        prov.create_dataset("termination_step", data=np.int64(10))
        prov.create_dataset("execution_metadata", data=json.dumps(exec_meta))
        summary = handle.create_group("summary")
        for step in (0, 5, 10):
            grp = summary.create_group(f"step_{step:06d}")
            grp.create_dataset("time", data=np.float64(step * 60.0))
            grp.create_dataset("n_total", data=np.int64(10))
            grp.create_dataset("n_by_type", data=np.array([10], dtype=np.int64))
            flux = grp.create_group("nutrient_flux")
            flux.create_dataset("species_names", data=np.array([b"glucose", b"oxygen"]))
            flux.create_dataset("reaction_clip_cumulative", data=np.array([0.0, 0.0], dtype=np.float64))
            flux.create_dataset("boundary_cumulative", data=np.array([1.0, 1.0], dtype=np.float64))
            flux.create_dataset("gradient_source_cumulative", data=np.array([0.0, 0.0], dtype=np.float64))
            flux.create_dataset("agent_uptake_cumulative", data=np.array([0.5, 0.5], dtype=np.float64))
    h5_bytes = raw_h5.read_bytes()
    gz_bytes = gzip.compress(h5_bytes)
    return h5_bytes, gz_bytes


def _run_layer1_collect(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    receipt_override: dict | None | str = "valid",
    corrupt_gz: bool = False,
) -> tuple[dict, dict, Path, Path]:
    job_def = batch_ops.CPU_JOB_DEFINITION
    job_id = "parent-l1:0"
    h5_bytes, gz_bytes = _build_valid_layer1_h5_gz(tmp_path, job_id=job_id, job_def=job_def)

    fake_s3 = _FakeS3()
    output_uri = "s3://out/f2/0/output.h5.gz"
    receipt_uri = "s3://out/f2/0/COMPLETION_RECEIPT.json"
    fake_s3.put(output_uri, b"corrupted-gz-payload" if corrupt_gz else gz_bytes)

    valid_receipt = {
        "schema": batch_ops.COMPLETION_RECEIPT_SCHEMA,
        "arm_id": "f2a_arm_000",
        "seed": 1234,
        "termination_reason_code": 0,
        "output_uri": output_uri,
        "output_sha256": _sha256_bytes(gz_bytes),
        "byte_size": len(gz_bytes),
        "output_h5_sha256": _sha256_bytes(h5_bytes),
        "output_h5_byte_size": len(h5_bytes),
        "final_step": 10,
        "expected_steps": 10,
        "batch_job_id": job_id,
        "completed_at_utc": "2027-01-01T00:00:00Z",
    }
    if receipt_override == "valid":
        fake_s3.put(receipt_uri, json.dumps(valid_receipt, sort_keys=True).encode())
    elif isinstance(receipt_override, dict):
        merged = dict(valid_receipt, **receipt_override)
        fake_s3.put(receipt_uri, json.dumps(merged, sort_keys=True).encode())
    # receipt_override is None -> omit COMPLETION_RECEIPT.json entirely

    sub_record = {
        "sub_wave": "F2a_grid_sweep",
        "array_size": 1,
        "arm_ids": ["f2a_arm_000"],
        "arm_seeds": {"0": 1234},
        "parent_job_id": "parent-l1",
        "job_definition": job_def,
        "job_queue": batch_ops.CPU_QUEUE,
        "input_prefix": "s3://in/f2",
        "output_prefix": "s3://out/f2",
        "expected_execution_backend": "host",
    }
    launch = {
        "schema_version": "cycle8_batch_launch_record.v1",
        "wave": "f2",
        "launch_id": "pr-a-test",
        "execution_sha": batch_ops.EXECUTION_SHA,
        "ecr_image": batch_ops.ARCHIVAL_IMAGE,
        "sub_waves": [sub_record],
    }
    launch_path = tmp_path / "launch.json"
    launch_path.write_text(json.dumps(launch), encoding="utf-8")
    out_dir = tmp_path / "collected"

    fake_batch = _FakeBatchSucceeded([job_id])
    monkeypatch.setattr(batch_ops, "clients", lambda: (fake_batch, fake_s3, None))
    monkeypatch.chdir(tmp_path)

    result = batch_ops.collect_command(
        argparse.Namespace(
            record=str(launch_path),
            repair_record=[],
            wave="f2",
            output_dir=str(out_dir),
            status_only=False,
            require_complete=True,
        )
    )
    collection_path = out_dir / "CYCLE8_COLLECTION.json"
    collection = json.loads(collection_path.read_text(encoding="utf-8"))
    return result, collection, launch_path, collection_path


def test_collector_accepts_succeeded_with_valid_matching_receipt(tmp_path: Path, monkeypatch):
    result, collection, _launch_path, _collection_path = _run_layer1_collect(
        tmp_path, monkeypatch, receipt_override="valid"
    )
    assert result["complete"] is True
    assert result["failure_count"] == 0
    assert result["readout_valid_arm_count"] == 1
    assert collection["recovery_candidate_count"] == 0
    assert collection["records"][0]["completion_receipt_valid"] is True
    assert collection["records"][0]["needs_recovery"] is False


def test_collector_rejects_succeeded_with_missing_receipt_and_flags_recovery(
    tmp_path: Path, monkeypatch
):
    result, collection, launch_path, collection_path = _run_layer1_collect(
        tmp_path, monkeypatch, receipt_override=None
    )
    assert result["complete"] is False
    assert result["readout_valid_arm_count"] == 0
    assert any("missing COMPLETION_RECEIPT.json" in f for f in collection["failures"])
    rec = collection["records"][0]
    assert rec["batch_status"] == "SUCCEEDED"
    assert rec["completion_receipt_valid"] is False
    assert rec["needs_recovery"] is True
    assert collection["recovery_candidate_count"] == 1
    assert collection["recovery_candidates"][0]["index"] == 0
    assert "missing_completion_receipt" in collection["recovery_candidates"][0]["reasons"]

    # Verify readout-canary also fails closed on missing receipt
    readout_path = tmp_path / "readout.json"
    readout = batch_ops.readout_canary_command(
        argparse.Namespace(collection=str(collection_path), expected_arms=1, report=str(readout_path))
    )
    assert readout["passed"] is False
    assert readout["readout_valid_arms"] == 0

    # Verify repair_jobs auto-selects this Batch-SUCCEEDED arm from CYCLE8_COLLECTION.json
    indices = repair_jobs.recovery_indices_from_collection(collection, "F2a_grid_sweep")
    assert indices == [0]

    repair_record_path = tmp_path / "repair.json"
    rc = repair_jobs.main(
        [
            "--wave",
            "f2",
            "--launch-record",
            str(launch_path),
            "--repair-record",
            str(repair_record_path),
            "--sub-wave",
            "F2a_grid_sweep",
            "--from-collection",
            str(collection_path),
            "--job-definition",
            batch_ops.CPU_JOB_DEFINITION,
            "--dry-run",
            "--no-aws-validation",
        ]
    )
    assert rc == 0


@pytest.mark.parametrize(
    ("bad_override", "expected_fragment"),
    [
        ({"output_sha256": "0" * 64}, "output_sha256"),
        ({"byte_size": 0}, "byte_size"),
        ({"byte_size": 999999}, "byte_size"),
        ({"arm_id": "wrong_arm"}, "arm_id"),
        ({"seed": 9999}, "seed"),
        ({"termination_reason_code": 2}, "termination_reason_code"),
        ({"batch_job_id": "other-parent:0"}, "batch_job_id"),
    ],
)
def test_collector_rejects_succeeded_with_mismatched_receipt_fields(
    tmp_path: Path, monkeypatch, bad_override: dict, expected_fragment: str
):
    result, collection, _launch_path, _collection_path = _run_layer1_collect(
        tmp_path, monkeypatch, receipt_override=bad_override
    )
    assert result["complete"] is False
    assert result["readout_valid_arm_count"] == 0
    rec = collection["records"][0]
    assert rec["batch_status"] == "SUCCEEDED"
    assert rec["completion_receipt_valid"] is False
    assert rec["needs_recovery"] is True
    assert any(expected_fragment in f for f in rec["completion_receipt_failures"])
    assert collection["recovery_candidate_count"] == 1


# ---------------------------------------------------------------------------
# CPU Batch job timeout ceiling >= 6 h (21600 s) enforcement
# ---------------------------------------------------------------------------


def test_cpu_job_definition_timeout_floor_21600s_enforced():
    class _FakeBatchJobDef:
        def __init__(self, timeout_block):
            self.timeout_block = timeout_block

        def describe_job_definitions(self, jobDefinitions):
            definition = {
                "jobDefinitionArn": f"arn:aws:batch:us-east-1:123:job-definition/{jobDefinitions[0]}",
                "jobDefinitionName": "gutibm-stage0-cpu",
                "revision": 2,
                "status": "ACTIVE",
                "containerProperties": {
                    "image": batch_ops.ARCHIVAL_IMAGE,
                    "vcpus": 2,
                    "memory": 3500,
                    "resourceRequirements": [],
                },
            }
            if self.timeout_block is not None:
                definition["timeout"] = self.timeout_block
            return {"jobDefinitions": [definition]}

    assert batch_ops.MIN_CPU_JOB_TIMEOUT_SECONDS == 21600
    assert batch_ops.WAVE_SPECS["f2"]["default_timeout_seconds"] >= 21600
    assert batch_ops.WAVE_SPECS["f3"]["default_timeout_seconds"] >= 21600

    # Missing timeout or 3600 s (< 21600 s) fails closed for CPU waves.
    with pytest.raises(ValueError, match="attemptDurationSeconds"):
        batch_ops.validate_job_definition(
            _FakeBatchJobDef(None), "f2", batch_ops.CPU_JOB_DEFINITION, batch_ops.ARCHIVAL_IMAGE
        )
    with pytest.raises(ValueError, match="attemptDurationSeconds"):
        batch_ops.validate_job_definition(
            _FakeBatchJobDef({"attemptDurationSeconds": 3600}),
            "f3",
            batch_ops.CPU_JOB_DEFINITION,
            batch_ops.ARCHIVAL_IMAGE,
        )

    # >= 21600 s passes.
    ok = batch_ops.validate_job_definition(
        _FakeBatchJobDef({"attemptDurationSeconds": 21600}),
        "f2",
        batch_ops.CPU_JOB_DEFINITION,
        batch_ops.ARCHIVAL_IMAGE,
    )
    assert ok["timeout_seconds"] == 21600


def test_repair_submission_enforces_cpu_timeout_floor_and_passes_arm_id(monkeypatch):
    fake_batch = _FakeBatchSucceeded([])
    sub_record = {
        "sub_wave": "F2a_grid_sweep",
        "array_size": 30,
        "arm_ids": [f"arm_{i:03d}" for i in range(30)],
        "arm_seeds": {"29": 2929},
        "input_prefix": "s3://in/f2",
        "output_prefix": "s3://out/f2",
        "job_definition": batch_ops.CPU_JOB_DEFINITION,
    }
    launch = {
        "launch_id": "pr-a-repair",
        "wave": "f2",
        "execution_sha": batch_ops.EXECUTION_SHA,
        "ecr_image": batch_ops.ARCHIVAL_IMAGE,
        "sub_waves": [sub_record],
    }

    # Sub-floor CPU timeout fails closed.
    with pytest.raises(ValueError, match="21600s"):
        repair_jobs.submit_repair(
            fake_batch,
            None,
            launch=launch,
            sub_record=sub_record,
            index=29,
            repair_iteration=1,
            spec=batch_ops.wave_spec("f2"),
            job_definition=batch_ops.CPU_JOB_DEFINITION,
            retry_attempts=None,
            dry_run=True,
            timeout_seconds=3600,
        )

    # Default CPU repair submission sets timeout >= 21600s and passes GUTIBM_ARM_ID.
    monkeypatch.setattr(
        repair_jobs, "s3_object_exists", lambda _s3, uri: uri.endswith("/input.json")
    )
    rec = repair_jobs.submit_repair(
        fake_batch,
        object(),
        launch=launch,
        sub_record=sub_record,
        index=29,
        repair_iteration=1,
        spec=batch_ops.wave_spec("f2"),
        job_definition=batch_ops.CPU_JOB_DEFINITION,
        retry_attempts=2,
        dry_run=False,
    )
    assert rec["timeout_seconds"] == 21600
    assert rec["seed"] == 2929
    assert fake_batch.submitted[0]["timeout"] == {"attemptDurationSeconds": 21600}
    env = {
        item["name"]: item["value"]
        for item in fake_batch.submitted[0]["containerOverrides"]["environment"]
    }
    assert env["GUTIBM_ARM_ID"] == "arm_029"

    # Existing COMPLETION_RECEIPT.json at repair target refuses collision.
    monkeypatch.setattr(
        repair_jobs,
        "s3_object_exists",
        lambda _s3, uri: uri.endswith(("/input.json", "COMPLETION_RECEIPT.json")),
    )
    with pytest.raises(ValueError, match="COMPLETION_RECEIPT.json already exists"):
        repair_jobs.submit_repair(
            fake_batch,
            object(),
            launch=launch,
            sub_record=sub_record,
            index=29,
            repair_iteration=1,
            spec=batch_ops.wave_spec("f2"),
            job_definition=batch_ops.CPU_JOB_DEFINITION,
            retry_attempts=2,
            dry_run=False,
        )


def test_layer2_collector_rejects_succeeded_with_missing_or_mismatched_receipt(tmp_path: Path):
    from test_cycle8_ops import (
        _collect_fixture,
        _layer2_collection_fixture,
        _put_fake_s3,
    )

    # Missing COMPLETION_RECEIPT.json on Batch SUCCEEDED Layer-2 arm fails closed.
    fake, sub_record, _manifest, _manifest_bytes = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", ["timeseries.csv", "provenance.json"], patch=True
    )
    fake.objects = {
        k: v for k, v in fake.objects.items() if not k[1].endswith("COMPLETION_RECEIPT.json")
    }
    record, failures = _collect_fixture(fake, sub_record, tmp_path / "l2_missing_receipt")
    assert record["batch_status"] == "SUCCEEDED"
    assert record["completion_receipt_valid"] is False
    assert any("missing COMPLETION_RECEIPT.json" in f for f in failures)

    # Mismatched output_sha256 in COMPLETION_RECEIPT.json on Batch SUCCEEDED Layer-2 arm fails closed.
    fake2, sub_record2, _manifest2, manifest_bytes2 = _layer2_collection_fixture(
        tmp_path, "F2c_b4_v2_paired", ["timeseries.csv", "provenance.json"], patch=True
    )
    bad_receipt = {
        "schema": batch_ops.COMPLETION_RECEIPT_SCHEMA,
        "arm_id": "arm0",
        "seed": 1,
        "termination_reason_code": 0,
        "output_uri": "s3://out/pfx/0/output.layer2_manifest.json",
        "output_sha256": "0" * 64,
        "byte_size": len(manifest_bytes2),
        "batch_job_id": "parent:0",
    }
    _put_fake_s3(
        fake2,
        "s3://out/pfx/0/COMPLETION_RECEIPT.json",
        json.dumps(bad_receipt, sort_keys=True).encode(),
    )
    record2, failures2 = _collect_fixture(fake2, sub_record2, tmp_path / "l2_bad_sha")
    assert record2["batch_status"] == "SUCCEEDED"
    assert record2["completion_receipt_valid"] is False
    assert any("output_sha256" in f for f in failures2)
