#!/usr/bin/env python3
"""Local container smoke of the Layer-2/3 artifact-contract wrapper image.

Builds production-shaped F2b, F2c, and Wave F3 configs (truncated horizon only), serves
their S3 inputs from a local moto server, and runs the wrapper image's real entrypoint.
The container's own AWS CLI performs every transfer; a shim only adds ``--endpoint-url``,
so nothing can reach AWS. A Layer-1 F2a arm is run in both images to compare uploads.

    docker build -f deploy/aws/layer2/Dockerfile -t gutibm:layer2-wrapper-local deploy/aws/layer2
    python/.venv311/bin/python experiments/cycle8_ops/verify_layer2_wrapper_smoke.py \
      --output-dir build/layer2_smoke --report experiments/cycle8_ops/LAYER2_WRAPPER_SMOKE.json
"""

from __future__ import annotations

import argparse
import copy
import gzip
import hashlib
import io
import json
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import h5py

REPO_ROOT = Path(__file__).resolve().parents[2]
for _path in (str(REPO_ROOT / "experiments"), str(REPO_ROOT / "python")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file
from wave_f2.configs import (
    build_wave_f2_sub_wave,
    load_post_wave_f1_t_unit_patch,
    load_ptv2_campaign_module,
)
from wave_f2.verify_local_startup_smoke import (
    ARCHIVAL_IMAGE,
    TOPOLOGY_XML,
    docker_inspect_digest,
)
from wave_f3.configs import build_wave_f3_sub_wave
from wave_f3.manifests import build_calibration_provenance

T_UNIT_ARTIFACT = (
    REPO_ROOT
    / "experiments/wave_f1/launch_f1c_20261225T193005Z/readout/T_UNIT_PATCH_POST_WAVE_F1C.json"
)
PROPHAGE_ARTIFACT = (
    REPO_ROOT
    / "experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/F4B_PROPHAGE_HAZARD_HANDOFF.json"
)
BINARY = "/opt/gutibm/gut_ibm"
UNCHANGED_FILES = (
    BINARY,
    "/opt/gutibm/entry.sh",
    "/opt/gutibm/checkpoint_retention.sh",
    "/opt/gutibm/annotate_execution_metadata.py",
    "/opt/gutibm/merge_hdf5_trajectories.py",
)
WRAPPER_IMAGE = "gutibm:layer2-wrapper-local"
MOTO_PORT = 5599
BUCKET = "smoke"
TABLE_URI = f"s3://{BUCKET}/tables/patch_table_v2_locked.json"
F2_HORIZON_S = 7200.0
F3_HORIZON_S = 172800.0
HARNESS_METADATA = {
    "OMP_NUM_THREADS": "1",
    "MPI_RANKS": "1",
    "REQUIRE_GPU": "0",
    "BATCH_JOB_QUEUE": "local-smoke-queue",
    "BATCH_JOB_DEFINITION": "local-smoke-definition",
    "AWS_BATCH_JOB_ID": "local-smoke-job",
    "AWS_BATCH_JOB_ATTEMPT": "1",
    "AWS_BATCH_JOB_ARRAY_INDEX": "0",
}


class LocalS3:
    """Minimal client for the moto endpoint."""

    def __init__(self) -> None:
        self.endpoint = f"http://127.0.0.1:{MOTO_PORT}"
        self.process = subprocess.Popen(
            ["uvx", "--from", "moto[server,s3]==5.1.4", "moto_server", "-H", "127.0.0.1", "-p", str(MOTO_PORT)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        for _ in range(240):
            try:
                self._request("GET", "/moto-api/")
                break
            except OSError:
                time.sleep(0.5)
        else:
            raise RuntimeError("moto server did not start")
        self._request("PUT", f"/{BUCKET}")

    def _request(self, method: str, path: str, data: bytes | None = None) -> bytes:
        request = urllib.request.Request(
            f"{self.endpoint}{path}",
            data=data,
            method=method,
            headers={
                "Content-Type": "application/octet-stream",
                # moto does not verify signatures but rejects anonymous reads.
                "Authorization": "AWS4-HMAC-SHA256 Credential=smoke/20260101/us-east-1/s3/"
                "aws4_request, SignedHeaders=host, Signature=0",
            },
        )
        with urllib.request.urlopen(request, timeout=30) as response:
            return response.read()

    def put(self, key: str, body: str) -> None:
        self._request("PUT", f"/{BUCKET}/{key}", body.encode())

    def get(self, key: str) -> bytes:
        return self._request("GET", f"/{BUCKET}/{key}")

    def keys(self, prefix: str) -> list[str]:
        listing = ET.fromstring(self._request("GET", f"/{BUCKET}?list-type=2&prefix={prefix}"))
        return sorted(node.text or "" for node in listing.iter() if node.tag.endswith("}Key"))


def image_hashes(image: str) -> dict[str, str]:
    completed = subprocess.run(
        ["docker", "run", "--rm", "--entrypoint", "sha256sum", image, *UNCHANGED_FILES],
        check=True,
        capture_output=True,
        text=True,
    )
    return {line.split()[1]: line.split()[0] for line in completed.stdout.splitlines()}


def binaries_byte_identical(workspace: Path, wrapper: str) -> bool:
    copies = []
    for label, image in (("base", ARCHIVAL_IMAGE), ("wrapper", wrapper)):
        container = subprocess.run(
            ["docker", "create", image], check=True, capture_output=True, text=True
        ).stdout.strip()
        target = workspace / f"gut_ibm.{label}"
        subprocess.run(["docker", "cp", "-q", f"{container}:{BINARY}", str(target)], check=True)
        subprocess.run(["docker", "rm", container], check=True, capture_output=True)
        copies.append(target)
    identical = subprocess.run(["cmp", *map(str, copies)], check=False).returncode == 0
    for path in copies:
        path.unlink()
    return identical


def container_command(
    workspace: Path, s3: LocalS3, image: str, name: str, env: dict[str, str]
) -> list[str]:
    settings = {
        **HARNESS_METADATA,
        "INPUT_S3_PREFIX": f"s3://{BUCKET}/{name}/inputs",
        "OUTPUT_S3_PREFIX": f"s3://{BUCKET}/{name}/outputs",
        "SMOKE_S3_ENDPOINT": s3.endpoint,
        "AWS_ACCESS_KEY_ID": "smoke",
        "AWS_SECRET_ACCESS_KEY": "smoke",
        "AWS_DEFAULT_REGION": "us-east-1",
        "OMPI_MCA_hwloc_base_topo_file": "/smoke/hwloc_topology.xml",
        "PMIX_MCA_pmix_hwloc_topo_file": "/smoke/hwloc_topology.xml",
        **env,
    }
    command = ["docker", "run", "--rm", "--network", "host"]
    command += ["-v", f"{workspace / 'mount'}:/smoke:ro"]
    command += ["-v", f"{workspace / 'mount' / 'aws'}:/usr/local/bin/aws:ro"]
    for key, value in settings.items():
        command += ["-e", f"{key}={value}"]
    return [*command, image]


def run_container(
    workspace: Path, s3: LocalS3, image: str, name: str, env: dict[str, str]
) -> tuple[int, str]:
    completed = subprocess.run(
        container_command(workspace, s3, image, name, env),
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=1800,
    )
    write_text_file(workspace / f"{name}.log", completed.stdout)
    return completed.returncode, completed.stdout


def run_sigterm_case(
    workspace: Path, s3: LocalS3, image: str, config: dict[str, Any]
) -> dict[str, Any]:
    """Terminate a full-horizon run; partial files must upload without a final manifest."""
    name = "sigterm_f2b"
    s3.put(f"{name}/inputs/0/input.json", json.dumps(config))
    command = container_command(workspace, s3, image, name, {"LAYER2_STOP_GRACE_SECONDS": "3"})
    command[2:2] = ["--name", "gutibm-layer2-sigterm-smoke"]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert process.stdout is not None
    for line in process.stdout:
        if "Running mpirun" in line:
            break
    time.sleep(5)
    subprocess.run(
        ["docker", "kill", "--signal", "TERM", "gutibm-layer2-sigterm-smoke"],
        check=True,
        capture_output=True,
    )
    process.communicate(timeout=120)
    keys = s3.keys(f"{name}/outputs/")
    manifest = json.loads(s3.get(f"{name}/outputs/0/output.layer2/attempt_1/attempt_manifest.json"))
    return {
        "passed": process.returncode != 0
        and manifest["status"] == "failed"
        and f"{name}/outputs/0/output.layer2_manifest.json" not in keys,
        "returncode": process.returncode,
        "failures": manifest["failures"],
        "uploaded_keys": keys,
    }


def harness_config(config: dict[str, Any], total_time_s: float) -> dict[str, Any]:
    """Apply the Batch harness CPU override and truncate the horizon; nothing else."""
    rendered = copy.deepcopy(config)
    rendered["gpu_enabled"] = False
    rendered["total_time"] = total_time_s
    return rendered


def smoke_configs(workspace: Path) -> tuple[dict[str, dict[str, Any]], str]:
    injection = load_post_wave_f1_t_unit_patch(T_UNIT_ARTIFACT)
    table = load_ptv2_campaign_module().build_synthetic_reference_table(
        t_unit_patch_mol_m3=float(injection.value_mol_m3),
        t_unit_recalibration_status="CALIBRATED_POST_WAVE_F1",
    )
    table_text = json.dumps(table, indent=2, sort_keys=True) + "\n"
    table_path = workspace / "synthetic_patch_table_v2.json"
    write_text_file(table_path, table_text)

    f2a = build_wave_f2_sub_wave("F2a_knots_healthy_dtn", t_unit_injection=injection)[0]
    f2b = build_wave_f2_sub_wave("F2b_spat_microscopy", t_unit_injection=injection)[0]
    f2c = build_wave_f2_sub_wave("F2c_b4_v2_paired", t_unit_injection=injection)
    provenance = build_calibration_provenance(
        patch_table_v2_path=table_path,
        t_unit_artifact_path=T_UNIT_ARTIFACT,
        prophage_artifact_path=PROPHAGE_ARTIFACT,
    )
    f3_arms = {
        wave: build_wave_f3_sub_wave(wave, provenance=provenance)
        for wave in ("F3a_primary_heldout", "F3b_null_and_purge", "F3c_global_sensitivity")
    }

    def single(wave: str) -> dict[str, Any]:
        return next(a.config for a in f3_arms[wave] if "cohousing_n_hosts" not in a.config["layer3"])

    cage = next(
        a.config for a in f3_arms["F3a_primary_heldout"] if "cohousing_n_hosts" in a.config["layer3"]
    )
    configs = {
        "f2a_layer1": harness_config(f2a.config, 600.0),
        "f2b": harness_config(f2b.config, F2_HORIZON_S),
        "sigterm_f2b": harness_config(f2b.config, float(f2b.config["total_time"])),
        "f3a_single_host": harness_config(single("F3a_primary_heldout"), F3_HORIZON_S),
        "f3a_col07_cage": harness_config(cage, F3_HORIZON_S),
        "f3b": harness_config(single("F3b_null_and_purge"), F3_HORIZON_S),
        "f3c": harness_config(single("F3c_global_sensitivity"), F3_HORIZON_S),
    }
    for treatment in ("cole2_producer", "kill_null"):
        arm = next(a for a in f2c if a.treatment == treatment)
        configs[f"f2c_{treatment}"] = harness_config(arm.config, F2_HORIZON_S)
    return configs, table_text


def check_layer23_case(s3: LocalS3, name: str, returncode: int, table_sha: str) -> dict[str, Any]:
    """Re-download every upload and check it against the final manifest."""
    prefix = f"{name}/outputs/0/output"
    keys = s3.keys(f"{name}/outputs/")
    manifest_key = f"{prefix}.layer2_manifest.json"
    if manifest_key not in keys:
        return {"passed": False, "returncode": returncode, "uploaded_keys": keys}
    manifest = json.loads(s3.get(manifest_key))
    rows = [*manifest["artifacts"], *manifest["execution_artifacts"]]
    uploaded = [row for row in rows if row.get("uploaded")]
    hashes_match = all(
        hashlib.sha256(s3.get(row["uri"].removeprefix(f"s3://{BUCKET}/"))).hexdigest() == row["sha256"]
        for row in uploaded
    )
    attempt = f"{prefix}.layer2/attempt_1"
    metadata = json.loads(s3.get(f"{attempt}/execution_metadata.json"))
    provenance_row = next(r for r in rows if str(r.get("config_key")).endswith("provenance_file"))
    provenance = json.loads(s3.get(provenance_row["uri"].removeprefix(f"s3://{BUCKET}/")))
    accounted = {row["uri"].removeprefix(f"s3://{BUCKET}/") for row in uploaded} | {
        manifest_key,
        f"{attempt}/attempt_manifest.json",
        f"{name}/outputs/0/status.json",
    }
    table = metadata["patch_table_v2"]
    checks = {
        "exit_zero": returncode == 0,
        "manifest_succeeded": manifest["status"] == "succeeded",
        "all_required_uploaded": all(r["uploaded"] for r in manifest["artifacts"] if r["required"]),
        "sha256_of_every_upload_matches": hashes_match,
        "no_undeclared_outputs": all(r["declared"] for r in manifest["artifacts"]),
        "no_unaccounted_objects": accounted == set(keys),
        "status_succeeded": json.loads(s3.get(f"{name}/outputs/0/status.json"))["state"] == "succeeded",
        "table_injection_recorded": table is None if name == "f2b" else table["sha256"] == table_sha,
    }
    result: dict[str, Any] = {
        "passed": all(checks.values()),
        "returncode": returncode,
        "checks": checks,
        "termination_cause": provenance.get("termination_cause"),
        "manifest": manifest,
        "execution_metadata": metadata,
        "uploaded_keys": keys,
    }
    if name == "f2b":
        lean = next(r for r in rows if r.get("config_key") == "layer2.lean_snapshot_file")
        body = s3.get(lean["uri"].removeprefix(f"s3://{BUCKET}/"))
        with h5py.File(io.BytesIO(body), "r") as handle:
            result["lean_snapshot_groups"] = sorted(handle["snapshots"])
    return result


def layer1_signature(s3: LocalS3, name: str, returncode: int) -> dict[str, Any]:
    keys = s3.keys(f"{name}/outputs/")
    body = gzip.decompress(s3.get(f"{name}/outputs/0/output.h5.gz"))
    datasets: dict[str, str] = {}

    def visit(path: str, node: Any) -> None:
        if isinstance(node, h5py.Dataset):
            raw = node[()]
            content = raw.tobytes() if hasattr(raw, "tobytes") else repr(raw).encode()
            datasets[path] = hashlib.sha256(content).hexdigest()

    with h5py.File(io.BytesIO(body), "r") as handle:
        handle.visititems(visit)
        metadata = json.loads(handle["run_provenance/execution_metadata"][()])
    return {
        "returncode": returncode,
        "keys": [key.removeprefix(f"{name}/") for key in keys],
        "execution_metadata": metadata,
        "datasets": datasets,
    }


def compare_layer1(base: dict[str, Any], wrapped: dict[str, Any]) -> dict[str, Any]:
    names = set(base["datasets"]) | set(wrapped["datasets"])
    differing = sorted(n for n in names if base["datasets"].get(n) != wrapped["datasets"].get(n))
    checks = {
        "both_exit_zero": base["returncode"] == wrapped["returncode"] == 0,
        "same_uploaded_keys": base["keys"] == wrapped["keys"],
        "same_execution_metadata": base["execution_metadata"] == wrapped["execution_metadata"],
        "same_datasets_except_wall_clock": all("wall" in n for n in differing),
    }
    return {
        "passed": all(checks.values()),
        "checks": checks,
        "uploaded_keys": wrapped["keys"],
        "n_datasets": len(names),
        "differing_datasets": differing,
    }


def run_rejections(
    workspace: Path, s3: LocalS3, image: str, config_text: str, table_sha: str
) -> dict[str, Any]:
    """Each malformed injection must exit 2 before the solver starts."""
    allow = {"PATCH_TABLE_V2_ALLOW_SELFTEST": "1"}
    cases = {
        "reject_no_table_uri": {},
        "reject_no_sha": {"PATCH_TABLE_V2_S3_URI": TABLE_URI, **allow},
        "reject_sha_mismatch": {
            "PATCH_TABLE_V2_S3_URI": TABLE_URI,
            "PATCH_TABLE_V2_SHA256": "0" * 64,
            **allow,
        },
        "reject_missing_object": {
            "PATCH_TABLE_V2_S3_URI": f"{TABLE_URI}.absent",
            "PATCH_TABLE_V2_SHA256": table_sha,
            **allow,
        },
        "reject_selftest_table": {
            "PATCH_TABLE_V2_S3_URI": TABLE_URI,
            "PATCH_TABLE_V2_SHA256": table_sha,
        },
    }
    results = {}
    for name, env in cases.items():
        s3.put(f"{name}/inputs/0/input.json", config_text)
        returncode, output = run_container(workspace, s3, image, name, env)
        errors = [line for line in output.splitlines() if "ERROR:" in line]
        keys = s3.keys(f"{name}/outputs/")
        results[name] = {
            "passed": returncode == 2
            and "Running mpirun" not in output
            and keys == [f"{name}/outputs/0/status.json"],
            "returncode": returncode,
            "error": errors[-1] if errors else None,
            "uploaded_keys": keys,
        }
    return results


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    workspace = prepare_output_directory(args.output_dir).resolve()
    mount = workspace / "mount"
    mount.mkdir(exist_ok=True)
    write_text_file(mount / "hwloc_topology.xml", TOPOLOGY_XML)
    write_text_file(
        mount / "aws", '#!/bin/sh\nexec /usr/bin/aws --endpoint-url "$SMOKE_S3_ENDPOINT" "$@"\n'
    )
    (mount / "aws").chmod(0o755)

    base_hashes = image_hashes(ARCHIVAL_IMAGE)
    wrapper_hashes = image_hashes(WRAPPER_IMAGE)
    configs, table_text = smoke_configs(workspace)
    table_sha = hashlib.sha256(table_text.encode()).hexdigest()
    s3 = LocalS3()
    try:
        s3.put("tables/patch_table_v2_locked.json", table_text)
        cases: dict[str, Any] = {}
        layer1 = {}
        for label, image in (("base", ARCHIVAL_IMAGE), ("wrapper", WRAPPER_IMAGE)):
            name = f"layer1_{label}"
            s3.put(f"{name}/inputs/0/input.json", json.dumps(configs["f2a_layer1"]))
            returncode, _ = run_container(workspace, s3, image, name, {})
            layer1[label] = layer1_signature(s3, name, returncode)
        cases["layer1_f2a_base_vs_wrapper"] = compare_layer1(layer1["base"], layer1["wrapper"])

        for name, config in configs.items():
            if name in {"f2a_layer1", "sigterm_f2b"}:
                continue
            env = (
                {}
                if name == "f2b"
                else {
                    "PATCH_TABLE_V2_S3_URI": TABLE_URI,
                    "PATCH_TABLE_V2_SHA256": table_sha,
                    "PATCH_TABLE_V2_ALLOW_SELFTEST": "1",
                }
            )
            s3.put(f"{name}/inputs/0/input.json", json.dumps(config))
            returncode, _ = run_container(workspace, s3, WRAPPER_IMAGE, name, env)
            cases[name] = check_layer23_case(s3, name, returncode, table_sha)
        cases["sigterm_f2b"] = run_sigterm_case(workspace, s3, WRAPPER_IMAGE, configs["sigterm_f2b"])
        cases.update(
            run_rejections(workspace, s3, WRAPPER_IMAGE, json.dumps(configs["f2c_kill_null"]), table_sha)
        )
    finally:
        s3.process.terminate()

    identity = {
        "base_image": docker_inspect_digest(),
        "base_sha256": base_hashes,
        "wrapper_sha256": wrapper_hashes,
        "all_sha256_match": base_hashes == wrapper_hashes,
        "gut_ibm_cmp_byte_identical": binaries_byte_identical(workspace, WRAPPER_IMAGE),
    }
    failures = [name for name, case in cases.items() if not case["passed"]]
    if not (identity["all_sha256_match"] and identity["gut_ibm_cmp_byte_identical"]):
        failures.append("binary_identity")
    report = {
        "schema": "cycle8_layer2_wrapper_smoke.v1",
        "passed": not failures,
        "failures": failures,
        "identity": identity,
        "scope": {
            "s3": "local moto server through the container's own AWS CLI; no AWS access",
            "patch_table_v2": "synthetic self-test table; not calibration evidence",
            "horizon_s": {"layer1": 600.0, "f2": F2_HORIZON_S, "f3": F3_HORIZON_S},
            "config_changes": "total_time truncated and gpu_enabled=false; output paths as shipped",
            "local_hwloc_topology_xml_workaround": True,
        },
        "cases": cases,
    }
    write_text_file(args.report, json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": not failures, "failures": failures}))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
