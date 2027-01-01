#!/usr/bin/env python3
"""Batch entrypoint adding a Layer-2/Layer-3 artifact contract to the GutIBM image.

A config that enables neither ``layer2`` nor ``layer3`` is handed to the unmodified
``entry.sh`` with ``execv``, so the Layer-1 ``output.h5.gz`` path is unchanged.

Layer-2/3 runs honour the same INPUT_S3_* / OUTPUT_S3_* / STATUS_S3_URI variables.
With ``OUTPUT_S3_URI=<stem>.h5.gz`` they produce:

  <stem>.layer2/attempt_<N>/<artifact>            every declared (and stray) output
  <stem>.layer2/attempt_<N>/execution_metadata.json, input.effective.json, run.log
  <stem>.layer2/attempt_<N>/attempt_manifest.json written on success and failure
  <stem>.layer2_manifest.json                     written last, on success only

Additional environment:
  PATCH_TABLE_V2_S3_URI   locked PatchTableV2 JSON; required iff the config sets
                          use_patch_table_v2=true
  PATCH_TABLE_V2_SHA256   required with the URI; hex SHA-256 of the locked file
  PATCH_TABLE_V2_ALLOW_SELFTEST  1 = accept a synthetic self-test table (smoke only)
  LAYER2_SPOT_POLL_SECONDS       Spot-notice poll interval (default 15)
  LAYER2_STOP_GRACE_SECONDS      SIGTERM-to-SIGKILL grace (default 10)

Layer-2/3 runs in this image do not poll for stop requests and are not resumed: a
retry restarts from step 0, and CHECKPOINT_S3_* is rejected.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
from collections.abc import Iterator
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
from typing import Any, NamedTuple

SCRIPT_DIR = Path(__file__).resolve().parent
LAYER1_ENTRY = SCRIPT_DIR / "entry.sh"
MANIFEST_SCHEMA = "gutibm_layer2_artifact_manifest.v1"
METADATA_SCHEMA = "gutibm_layer2_execution_metadata.v1"
COMPLETION_RECEIPT_SCHEMA = "gutibm_completion_receipt.v1"
COMPLETION_RECEIPT_NAME = "COMPLETION_RECEIPT.json"
EFFECTIVE_INPUT_NAME = "input.effective.json"
EXIT_CONTRACT = 2
HEARTBEAT_TIMEOUT_S = 5.0
EXIT_ARTIFACT = 5
EXIT_UPLOAD = 6
EXIT_NO_GPU = 42
TRUE_WORDS = frozenset({"1", "true", "yes", "on"})
SHA256_RE = re.compile(r"[0-9a-f]{64}")
IMDS = "http://169.254.169.254/latest"

LAYER2_FILE_KEYS = (
    "timeseries_file",
    "provenance_file",
    "checkpoint_file",
    "lean_snapshot_file",
    "audit.lineage_file",
)
LAYER3_FILE_KEYS = (
    "timeseries_file",
    "strain_timeseries_file",
    "provenance_file",
    "checkpoint_file",
)
KEY_ALIASES = {"layer2.audit_lineage_file": "layer2.audit.lineage_file"}


class ContractError(RuntimeError):
    """A violation of the artifact or injection contract; the job must fail."""

    def __init__(self, message: str, exit_code: int = EXIT_CONTRACT) -> None:
        super().__init__(message)
        self.exit_code = exit_code


class Leaf(NamedTuple):
    """One scalar config value and the mutable mapping that holds it."""

    holder: dict[str, Any]
    key: str

    @property
    def value(self) -> Any:
        return self.holder[self.key]


class Artifact(NamedTuple):
    config_key: str
    configured_path: str
    local_path: Path
    required: bool
    absent_reason: str | None


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(message: str) -> None:
    print(f"[layer2-entry] {message}", flush=True)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def write_json_atomic(path: Path, payload: Any) -> None:
    tmp_path = path.with_name(f"{path.name}.tmp")
    with tmp_path.open("w", encoding="utf-8") as handle:
        handle.write(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp_path, path)


# --- config -----------------------------------------------------------------


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ContractError(f"duplicate JSON key {key!r} in input config")
        result[key] = value
    return result


def _walk(node: dict[str, Any], prefix: str = "") -> Iterator[tuple[str, Leaf]]:
    for key, value in node.items():
        dotted = f"{prefix}{key}"
        if isinstance(value, dict):
            yield from _walk(value, f"{dotted}.")
        else:
            yield KEY_ALIASES.get(dotted, dotted), Leaf(node, key)


def index_layer_keys(config: dict[str, Any]) -> dict[str, Leaf]:
    """Index nested and flat-dotted ``layer2.*``/``layer3.*`` spellings by dotted key."""
    leaves: dict[str, Leaf] = {}
    for dotted, leaf in _walk(config):
        if not dotted.startswith(("layer2.", "layer3.")):
            continue
        if dotted in leaves:
            raise ContractError(f"config sets {dotted} more than once")
        leaves[dotted] = leaf
    return leaves


def is_true(leaves: dict[str, Leaf], key: str) -> bool:
    return key in leaves and str(leaves[key].value).strip().lower() in TRUE_WORDS


def as_int(leaves: dict[str, Leaf], key: str) -> int:
    if key not in leaves:
        return 0
    try:
        return int(leaves[key].value)
    except (TypeError, ValueError) as exc:
        raise ContractError(f"{key} is not an integer") from exc


def active_layer(leaves: dict[str, Leaf]) -> str | None:
    enabled = [layer for layer in ("layer2", "layer3") if is_true(leaves, f"{layer}.enabled")]
    if len(enabled) > 1:
        raise ContractError("layer2.enabled and layer3.enabled are mutually exclusive")
    return enabled[0] if enabled else None


# --- artifacts --------------------------------------------------------------


def cage_derived_names(leaves: dict[str, Leaf], basenames: dict[str, str]) -> dict[str, str]:
    """Mirror MultiHostCageDriver::derive_{host_file,cage_timeseries}_path."""
    n_hosts = as_int(leaves, "layer3.cohousing_n_hosts")
    if n_hosts <= 1:
        return {}
    derived: dict[str, str] = {}
    for key in ("timeseries_file", "strain_timeseries_file", "checkpoint_file"):
        key = f"layer3.{key}"
        if key not in basenames:
            continue
        name = PurePosixPath(basenames[key])
        for host in range(n_hosts):
            derived[f"{key}#host_{host}"] = f"{name.stem}_host_{host}{name.suffix}"
    if "layer3.timeseries_file" in basenames:
        stem = PurePosixPath(basenames["layer3.timeseries_file"]).stem
        if stem == "timeseries":
            cage = "cage_timeseries.csv"
        else:
            cage = f"{stem.removesuffix('_timeseries')}_cage_timeseries.csv"
        derived["layer3.timeseries_file#cage"] = cage
    return derived


def absent_reason(leaves: dict[str, Leaf], dotted: str) -> str | None:
    """Explain why the engine will not (or may not) write a declared file."""
    layer, name = dotted.split(".", 1)
    if name == "checkpoint_file" and not is_true(leaves, f"{layer}.checkpoint_final"):
        if as_int(leaves, f"{layer}.checkpoint_interval_steps") > 0:
            return "checkpoint_final is false; written only if the interval is reached"
        return "checkpoint_final is false and checkpoint_interval_steps is 0"
    if dotted == "layer2.audit.lineage_file":
        return "written only when live audit patches exist"
    return None


def declared_paths(leaves: dict[str, Leaf], layer: str) -> dict[str, str]:
    names = LAYER2_FILE_KEYS if layer == "layer2" else LAYER3_FILE_KEYS
    configured: dict[str, str] = {}
    for dotted in (f"{layer}.{name}" for name in names):
        value = leaves[dotted].value if dotted in leaves else ""
        if not isinstance(value, str):
            raise ContractError(f"{dotted} must be a string path")
        if value:
            configured[dotted] = value
    return configured


def check_artifact_names(names: dict[str, str]) -> None:
    seen: set[str] = set()
    for dotted, name in names.items():
        if not re.fullmatch(r"\w[\w.-]*", name, re.ASCII):
            raise ContractError(f"{dotted}: unsafe artifact file name {name!r}")
        if name in RESERVED_NAMES or name in seen:
            raise ContractError(f"{dotted}: artifact name {name!r} collides")
        seen.add(name)


def plan_artifacts(leaves: dict[str, Leaf], layer: str, artifact_dir: Path) -> list[Artifact]:
    """Redirect every declared output into ``artifact_dir`` and list what to collect."""
    configured = declared_paths(leaves, layer)
    basenames = {dotted: PurePosixPath(path).name for dotted, path in configured.items()}
    derived = cage_derived_names(leaves, basenames)
    check_artifact_names({**basenames, **derived})

    artifacts = []
    for dotted, name in basenames.items():
        leaf = leaves[dotted]
        leaf.holder[leaf.key] = str(artifact_dir / name)
        reason = absent_reason(leaves, dotted)
        artifacts.append(
            Artifact(dotted, configured[dotted], artifact_dir / name, reason is None, reason)
        )
    for dotted, name in derived.items():
        source = dotted.split("#", 1)[0]
        path = str(PurePosixPath(configured[source]).with_name(name))
        reason = absent_reason(leaves, source)
        artifacts.append(Artifact(dotted, path, artifact_dir / name, reason is None, reason))
    if not any(item.required for item in artifacts):
        raise ContractError(f"{layer} config declares no output that the run will write")
    return artifacts


RESERVED_NAMES = frozenset(
    {
        "attempt_manifest.json",
        "execution_metadata.json",
        EFFECTIVE_INPUT_NAME,
        "run.log",
        "output.h5",
    }
)


def content_problem(path: Path) -> str | None:
    """Return why a produced file is unusable, or None."""
    if path.is_symlink() or not path.is_file():
        return "not a regular file"
    if path.stat().st_size == 0:
        return "empty"
    try:
        if path.suffix == ".json":
            json.loads(path.read_text(encoding="utf-8"))
        elif path.suffix == ".csv":
            with path.open(encoding="utf-8") as handle:
                if sum(1 for _, _ in zip(range(2), handle)) < 2:
                    return "no data rows"
        elif path.suffix in {".h5", ".hdf5"}:
            import h5py

            with h5py.File(path, "r") as handle:
                if len(handle) == 0:
                    return "HDF5 file has no objects"
    except (OSError, ValueError) as exc:
        return f"unreadable: {exc}"
    return None


# --- S3 ---------------------------------------------------------------------


def s3_cp(source: str, target: str, timeout_s: float | None = None) -> bool:
    command = ["aws", "s3", "cp", source, target, "--only-show-errors"]
    try:
        return subprocess.run(command, check=False, timeout=timeout_s).returncode == 0
    except subprocess.TimeoutExpired:
        return False


def is_s3_uri(uri: str) -> bool:
    return re.fullmatch(r"s3://[^/\s]+/\S*[^/\s]", uri) is not None


def resolve_uri(name: str, leaf: str) -> str:
    """Apply the same URI/PREFIX/array-index precedence as entry.sh."""
    explicit = os.environ.get(f"{name}_S3_URI", "")
    prefix = os.environ.get(f"{name}_S3_PREFIX", "")
    index = os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX", "")
    if explicit or not (prefix and index):
        return explicit
    return f"{prefix.removesuffix('/')}/{index}/{leaf}"


# --- PatchTableV2 -----------------------------------------------------------


def validate_patch_table(path: Path) -> dict[str, Any]:
    """Check the locked-table header; the C++ loader performs the full schema check."""
    try:
        table = json.loads(path.read_text(encoding="utf-8"))
        expected = {"schema_version": "2.0.0", "format_version": 4, "contract_id": "INTERFACES_V2"}
        for key, value in expected.items():
            if table.get(key) != value:
                raise ContractError(f"PatchTableV2 {key}={table.get(key)!r}, expected {value!r}")
        summary = table["validation_summary"]
        provenance = table["provenance"]
        for name, passed in (
            ("validation_passed", summary["validation_passed"]),
            ("all_knots_n_ge_10", summary["all_knots_n_ge_10"]),
            ("wave_f0_signed_pass", provenance["wave_f0_signed_pass"]),
        ):
            if passed is not True:
                raise ContractError(f"PatchTableV2 is not locked: {name} is {passed!r}")
        tag = str(provenance["ecr_archival_tag"])
        binding = table["colicin_and_prophage_binding"]
        result = {
            "schema_version": table["schema_version"],
            "format_version": table["format_version"],
            "contract_id": table["contract_id"],
            "ecr_archival_tag": tag,
            "gutibm_git_sha": provenance["gutibm_git_sha"],
            "generated_utc": provenance["generated_utc"],
            "t_unit_patch_mol_m3": binding["t_unit_patch_mol_m3"],
            "t_unit_recalibration_status": binding["t_unit_recalibration_status"],
            "selftest_table": "selftest" in tag,
        }
    except (KeyError, TypeError, AttributeError, ValueError) as exc:
        raise ContractError(f"PatchTableV2 is malformed: {exc!r}") from exc
    if result["selftest_table"] and os.environ.get("PATCH_TABLE_V2_ALLOW_SELFTEST") != "1":
        raise ContractError(f"PatchTableV2 is a synthetic self-test table ({tag}); refusing to run")
    return result


def inject_patch_table(leaves: dict[str, Leaf], layer: str, work: Path) -> dict[str, Any] | None:
    """Fetch the hash-pinned table and point the config at it."""
    uri = os.environ.get("PATCH_TABLE_V2_S3_URI", "")
    expected_sha = os.environ.get("PATCH_TABLE_V2_SHA256", "").lower()
    if not is_true(leaves, f"{layer}.use_patch_table_v2"):
        if uri or expected_sha:
            raise ContractError(f"PATCH_TABLE_V2_* is set but {layer}.use_patch_table_v2 is not true")
        return None
    if not is_s3_uri(uri):
        raise ContractError(f"{layer}.use_patch_table_v2=true requires a valid PATCH_TABLE_V2_S3_URI")
    if not SHA256_RE.fullmatch(expected_sha):
        raise ContractError("PATCH_TABLE_V2_SHA256 must be the 64-hex SHA-256 of the locked table")
    path_key = f"{layer}.patch_table_v2_path"
    if path_key not in leaves or not leaves[path_key].value:
        raise ContractError(f"{path_key} must be declared when use_patch_table_v2=true")

    target = work / "data" / "patch_table_v2_locked.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    if not s3_cp(uri, str(target)):
        raise ContractError(f"could not download PatchTableV2 from {uri}")
    actual_sha = sha256_file(target)
    if actual_sha != expected_sha:
        raise ContractError(f"PatchTableV2 SHA-256 mismatch: expected {expected_sha}, got {actual_sha}")
    provenance = validate_patch_table(target)
    leaf = leaves[path_key]
    configured_path = leaf.value
    leaf.holder[leaf.key] = str(target)
    target.chmod(0o444)
    log(f"Injected PatchTableV2 {uri} sha256={actual_sha} -> {target}")
    return {
        "source_uri": uri,
        "sha256": actual_sha,
        "configured_path": configured_path,
        "container_path": str(target),
        **provenance,
    }


# --- process supervision ----------------------------------------------------


class Supervisor:
    """Run gut_ibm in its own process group and stop it on Spot/termination signals."""

    def __init__(self, on_heartbeat: Any) -> None:
        self.stop_reason: str | None = None
        self.stop_signal: int | None = None
        self.engine_done = False
        self.on_heartbeat = on_heartbeat
        self.spot_poll_s = float(os.environ.get("LAYER2_SPOT_POLL_SECONDS", "15"))
        self.grace_s = float(os.environ.get("LAYER2_STOP_GRACE_SECONDS", "10"))
        self.heartbeat_s = float(os.environ.get("CHECKPOINT_INTERVAL_SECONDS", "300"))
        for signum in (signal.SIGTERM, signal.SIGINT):
            signal.signal(signum, self._on_signal)

    def _on_signal(self, signum: int, _frame: Any) -> None:
        # Once the engine has finished, its results are complete: keep publishing them.
        if not self.engine_done and self.stop_reason is None:
            self.stop_reason = signal.Signals(signum).name
            self.stop_signal = signum

    def _tee(self, process: subprocess.Popen[bytes], run_log: Path) -> None:
        assert process.stdout is not None
        with run_log.open("wb") as handle:
            for line in process.stdout:
                handle.write(line)
                handle.flush()
                sys.stdout.buffer.write(line)
                sys.stdout.buffer.flush()

    def _terminate(self, process: subprocess.Popen[bytes]) -> None:
        initial_signal = signal.Signals(self.stop_signal) if self.stop_signal else signal.SIGTERM
        for signum in (initial_signal, signal.SIGKILL):
            try:
                os.killpg(process.pid, signum)
                process.wait(timeout=self.grace_s)
            except ProcessLookupError:
                return
            except subprocess.TimeoutExpired:
                log(f"gut_ibm still running {self.grace_s}s after {signum.name}")

    def run(self, command: list[str], cwd: Path, run_log: Path) -> int:
        if self.stop_reason:
            self.engine_done = True
            return 128 + (self.stop_signal or int(signal.SIGTERM))
        process = subprocess.Popen(
            command,
            cwd=cwd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        reader = threading.Thread(target=self._tee, args=(process, run_log), daemon=True)
        reader.start()
        next_spot = time.monotonic() + self.spot_poll_s
        next_heartbeat = time.monotonic() + self.heartbeat_s
        while process.poll() is None and self.stop_reason is None:
            time.sleep(0.2)
            now = time.monotonic()
            if now >= next_spot:
                next_spot = now + self.spot_poll_s
                if spot_interruption_pending():
                    self.stop_reason = "spot_notice"
            if now >= next_heartbeat:
                next_heartbeat = now + self.heartbeat_s
                self.on_heartbeat()
        if process.poll() is None:
            log(f"Stopping gut_ibm: {self.stop_reason}")
            self._terminate(process)
        else:
            self.stop_reason = None
            self.stop_signal = None
        self.engine_done = True
        reader.join(timeout=self.grace_s)
        code = process.wait()
        if self.stop_signal is not None:
            return 128 + self.stop_signal
        return code if code >= 0 else 128 - code


def spot_interruption_pending() -> bool:
    try:
        token_request = urllib.request.Request(
            f"{IMDS}/api/token",
            method="PUT",
            headers={"X-aws-ec2-metadata-token-ttl-seconds": "60"},
        )
        with urllib.request.urlopen(token_request, timeout=1) as response:
            token = response.read().decode("ascii")
        action = urllib.request.Request(
            f"{IMDS}/meta-data/spot/instance-action",
            headers={"X-aws-ec2-metadata-token": token},
        )
        with urllib.request.urlopen(action, timeout=1) as response:
            return bool(response.read().strip())
    except (OSError, ValueError):
        return False


# --- job --------------------------------------------------------------------


class Layer2Job:
    def __init__(self, work: Path, input_uri: str, output_uri: str) -> None:
        self.work = work
        self.input_uri = input_uri
        self.output_uri = output_uri
        attempt = os.environ.get("AWS_BATCH_JOB_ATTEMPT", "1")
        self.attempt = attempt if re.fullmatch(r"[1-9]\d*", attempt) else "1"
        self.stem = output_uri.removesuffix(".gz").removesuffix(".h5")
        self.attempt_prefix = f"{self.stem}.layer2/attempt_{self.attempt}"
        self.final_manifest_uri = f"{self.stem}.layer2_manifest.json"
        self.receipt_uri = (
            os.environ.get("COMPLETION_RECEIPT_S3_URI")
            or f"{output_uri.rsplit('/', 1)[0]}/{COMPLETION_RECEIPT_NAME}"
        )
        self.status_uri = os.environ.get("STATUS_S3_URI") or f"{output_uri.rsplit('/', 1)[0]}/status.json"
        self.artifact_dir = work / "layer2_artifacts"
        self.run_log = work / "run.log"
        self.started_at = utc_now()
        self.started = time.monotonic()
        self.layer: str | None = None
        self.config: dict[str, Any] = {}
        self.input_sha256 = ""
        self.effective_sha256 = ""
        self.patch_table: dict[str, Any] | None = None
        self.artifacts: list[Artifact] = []
        self.exit_code: int | None = None
        self.supervisor = Supervisor(
            lambda: self.put_status("running", timeout_s=HEARTBEAT_TIMEOUT_S)
        )

    def put_status(
        self, state: str, error: str | None = None, timeout_s: float | None = None
    ) -> None:
        path = self.work / "status.json"
        write_json(
            path,
            {
                "job_id": os.environ.get("AWS_BATCH_JOB_ID"),
                "array_index": os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX"),
                "attempt": self.attempt,
                "state": state,
                "layer": self.layer,
                "total_time_s": self.config.get("total_time"),
                "wall_elapsed_s": round(time.monotonic() - self.started),
                "exit_code": self.exit_code,
                "spot_interruption": self.supervisor.stop_reason == "spot_notice",
                "resume_from_checkpoint": False,
                "error": error,
                "updated_at": utc_now(),
            },
        )
        if not s3_cp(str(path), self.status_uri, timeout_s):
            log(f"WARNING: status upload failed: {self.status_uri}")

    def check_environment(self) -> None:
        for name in ("CHECKPOINT_S3_PREFIX", "CHECKPOINT_S3_URI"):
            if os.environ.get(name):
                raise ContractError(f"{name} is not supported for Layer-2/3 runs; unset it")
        if os.environ.get("MPI_RANKS", "1") != "1":
            raise ContractError("Layer-2/3 runs require MPI_RANKS=1")
        for uri in (self.input_uri, self.output_uri):
            if not is_s3_uri(uri):
                raise ContractError(f"not an S3 object URI: {uri!r}")

    def prepare(self, config: dict[str, Any], input_path: Path) -> None:
        self.config = config
        self.input_sha256 = sha256_file(input_path)
        self.check_environment()
        self.verify_binary()
        leaves = index_layer_keys(config)
        assert self.layer is not None
        shutil.rmtree(self.artifact_dir, ignore_errors=True)
        self.artifact_dir.mkdir()
        self.artifacts = plan_artifacts(leaves, self.layer, self.artifact_dir)
        self.patch_table = inject_patch_table(leaves, self.layer, self.work)
        config["hdf5_file"] = str(self.artifact_dir / "output.h5")
        effective = self.work / EFFECTIVE_INPUT_NAME
        write_json(effective, config)
        self.effective_sha256 = sha256_file(effective)

    def verify_binary(self) -> None:
        self.binary = Path(os.environ.get("GUTIBM_BINARY", "/opt/gutibm/gut_ibm"))
        self.binary_sha256 = sha256_file(self.binary)
        expected = os.environ.get("GUTIBM_BINARY_SHA256", "")
        if self.binary_sha256 != expected:
            raise ContractError(f"{self.binary} SHA-256 {self.binary_sha256} != pinned {expected!r}")

    def execute(self) -> None:
        command = [
            "mpirun",
            "-np",
            "1",
            *shlex.split(os.environ.get("EXTRA_MPIRUN_ARGS", "")),
            str(self.binary),
            str(self.work / EFFECTIVE_INPUT_NAME),
        ]
        log(f"Running {shlex.join(command)}")
        self.exit_code = self.supervisor.run(command, self.work, self.run_log)

    def execution_metadata(self) -> dict[str, Any]:
        sys.path.insert(0, str(SCRIPT_DIR))
        from annotate_execution_metadata import build_execution_metadata

        backend = "host" if self.config.get("gpu_enabled") is False else ""
        return {
            **build_execution_metadata(self.config, backend),
            "schema": METADATA_SCHEMA,
            "layer": self.layer,
            "array_index": os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX"),
            "base_image": os.environ.get("GUTIBM_BASE_IMAGE"),
            "image_digest": os.environ.get("GUTIBM_IMAGE_DIGEST"),
            "execution_sha": os.environ.get("GUTIBM_EXECUTION_SHA"),
            "binary_path": str(self.binary),
            "binary_sha256": self.binary_sha256,
            "wrapper_sha256": sha256_file(Path(__file__)),
            "input_uri": self.input_uri,
            "input_sha256": self.input_sha256,
            "effective_input_sha256": self.effective_sha256,
            "patch_table_v2": self.patch_table,
            "exit_code": self.exit_code,
            "stop_reason": self.supervisor.stop_reason,
            "started_at": self.started_at,
            "finished_at": utc_now(),
            "wall_elapsed_s": round(time.monotonic() - self.started, 3),
        }

    def collect(self) -> tuple[list[dict[str, Any]], list[str]]:
        """Describe every declared and stray output; list contract failures."""
        rows: list[dict[str, Any]] = []
        failures: list[str] = []
        for item in self.artifacts:
            exists = item.local_path.exists()
            problem = content_problem(item.local_path) if exists else None
            row = {
                "config_key": item.config_key,
                "configured_path": item.configured_path,
                "name": item.local_path.name,
                "declared": True,
                "required": item.required,
                "present": exists,
                "problem": problem,
            }
            if not exists:
                row["absent_reason"] = item.absent_reason or "MISSING"
            if problem or (item.required and not exists):
                failures.append(f"{item.config_key} ({item.local_path.name}): {problem or 'missing'}")
            rows.append(row)
        declared = {item.local_path for item in self.artifacts}
        for path in sorted(self.artifact_dir.iterdir()):
            if path not in declared:
                rows.append(
                    {
                        "config_key": None,
                        "name": path.name,
                        "declared": False,
                        "required": False,
                        "present": True,
                        "problem": content_problem(path),
                    }
                )
        return rows, failures

    def upload(self, path: Path, row: dict[str, Any]) -> bool:
        row["uri"] = f"{self.attempt_prefix}/{path.name}"
        try:
            row.update({"size_bytes": path.stat().st_size, "sha256": sha256_file(path)})
            row["uploaded"] = s3_cp(str(path), row["uri"])
        except OSError as exc:
            row.update({"uploaded": False, "problem": f"unreadable: {exc}"})
        log(f"{'Uploaded' if row['uploaded'] else 'UPLOAD FAILED'} {row['uri']}")
        return bool(row["uploaded"])

    def finalize(self) -> int:
        rows, failures = self.collect()
        metadata_path = self.work / "execution_metadata.json"
        write_json(metadata_path, self.execution_metadata())
        execution_rows = []
        uploads_ok = True
        for row in rows:
            path = self.artifact_dir / row["name"]
            if row["present"] and path.is_file() and not path.is_symlink():
                uploads_ok &= self.upload(path, row)
        for path in (metadata_path, self.work / EFFECTIVE_INPUT_NAME, self.run_log):
            if path.is_file():
                row = {"name": path.name, "present": True, "required": True}
                uploads_ok &= self.upload(path, row)
                execution_rows.append(row)

        code = self.outcome(failures, uploads_ok)
        manifest = {
            "schema": MANIFEST_SCHEMA,
            "status": "failed" if code else "succeeded",
            "exit_code": code,
            "failures": failures,
            "layer": self.layer,
            "attempt": self.attempt,
            "batch_job_id": os.environ.get("AWS_BATCH_JOB_ID"),
            "created_at": utc_now(),
            "artifacts": rows,
            "execution_artifacts": execution_rows,
        }
        manifest_path = self.work / "attempt_manifest.json"
        write_json(manifest_path, manifest)
        if not s3_cp(str(manifest_path), f"{self.attempt_prefix}/attempt_manifest.json"):
            code = code or EXIT_UPLOAD
        if code == 0 and not s3_cp(str(manifest_path), self.final_manifest_uri):
            code = EXIT_UPLOAD
        self._final_manifest_path = manifest_path
        self._final_artifact_rows = rows
        return code

    def _resolve_arm_id(self) -> str | None:
        arm_id = (
            os.environ.get("GUTIBM_ARM_ID")
            or os.environ.get("ARM_ID")
            or self.config.get("_arm_id")
            or self.config.get("arm_id")
        )
        if not arm_id:
            for meta_key in ("_wave_f2_metadata", "_wave_f3_metadata", "_wave_f4_metadata", "_metadata"):
                meta = self.config.get(meta_key)
                if isinstance(meta, dict) and meta.get("arm_id"):
                    arm_id = meta.get("arm_id")
                    break
        if not arm_id:
            arm_id = os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX") or None
        return str(arm_id) if arm_id is not None else None

    def _resolve_seed(self) -> int | None:
        raw = self.config.get("seed")
        if raw is None or isinstance(raw, bool):
            return None
        try:
            return int(raw)
        except (TypeError, ValueError):
            return None

    def _resolve_step_metadata(self, rows: list[dict[str, Any]]) -> tuple[int | None, int | None]:
        final_step: int | None = None
        for row in rows:
            if row.get("present") and str(row.get("name", "")).endswith(".json"):
                candidate = self.artifact_dir / str(row["name"])
                try:
                    data = json.loads(candidate.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    continue
                if isinstance(data, dict):
                    for key in ("final_step", "termination_step", "steps_completed", "n_steps"):
                        val = data.get(key)
                        if isinstance(val, int) and not isinstance(val, bool):
                            final_step = val
                            break
                    if final_step is not None:
                        break
        expected_steps: int | None = None
        try:
            total_time = float(self.config["total_time"])
            bio_dt_raw = self.config.get("bio_dt")
            if bio_dt_raw is None:
                bio_dt_raw = self.config.get("dt")
            if bio_dt_raw is not None:
                bio_dt = float(bio_dt_raw)
                if bio_dt > 0.0 and total_time >= 0.0:
                    expected_steps = int(round(total_time / bio_dt))
        except (KeyError, TypeError, ValueError):
            expected_steps = None
        return final_step, expected_steps

    def _emit_completion_receipt(self, manifest_path: Path, rows: list[dict[str, Any]]) -> int:
        if not manifest_path.is_file() or manifest_path.stat().st_size <= 0:
            log("Refusing completion receipt: final manifest is missing or empty")
            return EXIT_ARTIFACT
        final_step, expected_steps = self._resolve_step_metadata(rows)
        receipt = {
            "schema": COMPLETION_RECEIPT_SCHEMA,
            "arm_id": self._resolve_arm_id(),
            "seed": self._resolve_seed(),
            "termination_reason_code": 0,
            "output_uri": self.final_manifest_uri,
            "output_sha256": sha256_file(manifest_path),
            "byte_size": int(manifest_path.stat().st_size),
            "final_step": final_step,
            "expected_steps": expected_steps,
            "total_time_s": self.config.get("total_time"),
            "bio_dt_s": self.config.get("bio_dt"),
            "artifact_contract": MANIFEST_SCHEMA,
            "layer": self.layer,
            "batch_job_id": os.environ.get("AWS_BATCH_JOB_ID"),
            "array_index": os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX"),
            "batch_attempt": self.attempt,
            "completed_at_utc": utc_now(),
        }
        receipt_path = self.work / COMPLETION_RECEIPT_NAME
        write_json_atomic(receipt_path, receipt)
        if not s3_cp(str(receipt_path), self.receipt_uri):
            log(f"UPLOAD FAILED {self.receipt_uri}")
            return EXIT_UPLOAD
        log(f"Uploaded atomic completion receipt {self.receipt_uri}")
        return 0

    def outcome(self, failures: list[str], uploads_ok: bool) -> int:
        if self.supervisor.stop_reason:
            failures.append(f"stopped: {self.supervisor.stop_reason}")
            if self.supervisor.stop_signal is not None:
                return 128 + self.supervisor.stop_signal
            return self.exit_code or 1
        if self.exit_code:
            failures.append(f"gut_ibm exited {self.exit_code}")
            return self.exit_code
        if os.environ.get("REQUIRE_GPU") == "1" and b"GPU: ON" not in self.run_log.read_bytes():
            failures.append("REQUIRE_GPU=1 but the run log has no 'GPU: ON'")
            return EXIT_NO_GPU
        if failures:
            return EXIT_ARTIFACT
        if not uploads_ok:
            failures.append("one or more artifact uploads failed")
            return EXIT_UPLOAD
        return 0

    def run(self, config: dict[str, Any], input_path: Path) -> int:
        self.layer = active_layer(index_layer_keys(config))
        try:
            self.prepare(config, input_path)
        except ContractError as exc:
            self.exit_code = exc.exit_code
            self.put_status("failed", str(exc))
            raise
        self.put_status("starting")
        self.execute()
        code = self.finalize()
        self.exit_code = code
        if code == 0:
            self.put_status("succeeded")
            code = self._emit_completion_receipt(
                self._final_manifest_path, self._final_artifact_rows
            )
            if code != 0:
                self.exit_code = code
                self.put_status("failed", "completion receipt upload failed")
        else:
            state = "spot_notice" if self.supervisor.stop_reason == "spot_notice" else "failed"
            self.put_status(state)
        log(f"Finished with exit code {code}")
        return code


def run_layer1() -> None:
    os.execv(str(LAYER1_ENTRY), [str(LAYER1_ENTRY)])


def main() -> int:
    input_uri = resolve_uri("INPUT", "input.json")
    output_uri = resolve_uri("OUTPUT", "output.h5.gz")
    if not input_uri or not output_uri:
        run_layer1()

    work = Path(os.environ.get("GUTIBM_WORK_DIR") or tempfile.mkdtemp(prefix="gutibm_layer2_"))
    work.mkdir(parents=True, exist_ok=True)
    input_path = work / "input.submitted.json"
    if not s3_cp(input_uri, str(input_path)):
        raise ContractError(f"could not download input config {input_uri}", 1)
    try:
        config = json.loads(input_path.read_text(encoding="utf-8"))
    except ValueError:
        config = None
    if not isinstance(config, dict) or active_layer(index_layer_keys(config)) is None:
        if os.environ.get("PATCH_TABLE_V2_S3_URI"):
            raise ContractError("PATCH_TABLE_V2_S3_URI is set for a config that is not Layer-2/3")
        input_path.unlink()
        run_layer1()
    config = json.loads(
        input_path.read_text(encoding="utf-8"), object_pairs_hook=_reject_duplicate_keys
    )
    return Layer2Job(work, input_uri, output_uri).run(config, input_path)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ContractError as error:
        print(f"[layer2-entry] ERROR: {error}", file=sys.stderr, flush=True)
        sys.exit(error.exit_code)
