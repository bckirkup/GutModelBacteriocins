#!/usr/bin/env python3
"""Focused local smoke of the v2.2.0 Branch-C wrapper candidate.

Runs one production-shaped F3a human longitudinal config inside the exact local
candidate wrapper image against a moto S3 endpoint.  The run uses the real locked
PatchTableV2 artifact (not a self-test table), production PatchTable injection,
and the same `_arm_id` receipt binding injected by Batch submission.  Only the
horizon is truncated and GPU is disabled for local CPU execution.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
for path in (
    REPO_ROOT / "experiments",
    REPO_ROOT / "experiments" / "cycle8_ops",
    REPO_ROOT / "python",
):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from gut_ibm_tools.path_utils import prepare_output_directory, write_text_file
from verify_layer2_wrapper_smoke import LocalS3, run_container
from wave_f2.verify_local_startup_smoke import TOPOLOGY_XML
from wave_f3.configs import build_wave_f3_sub_wave
from wave_f3.manifests import build_calibration_provenance

FULL_SHA = "fceb08b1b818569da6914d32d70d4367e1845837"
CANDIDATE_BINARY_SHA256 = "56a424289cfaaecb9292c2100151f1a5d40d842ddfa11d8c0c6c2f104e05c0e8"
WRAPPER_IMAGE = "gutibm-candidate-successor-wrapper:fceb08b1"
WRAPPER_DIGEST = "sha256:f2f43cf547f724aab2558fcf3723876fa20693fc6eb4bd8b028b354806d964b7"
TABLE_PATH = REPO_ROOT / "data/patch_table_v2_locked.json"
T_UNIT_ARTIFACT = (
    REPO_ROOT
    / "experiments/wave_f1/launch_f1c_20261225T193005Z/readout/T_UNIT_PATCH_POST_WAVE_F1C.json"
)
PROPHAGE_ARTIFACT = (
    REPO_ROOT
    / "experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/F4B_PROPHAGE_HAZARD_HANDOFF.json"
)
SMOKE_NAME = "f3a_branch_c_v220"
SMOKE_HORIZON_S = 3600.0


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--report", required=True)
    return parser.parse_args()


def build_smoke_config() -> tuple[dict[str, Any], str, int]:
    provenance = build_calibration_provenance(
        patch_table_v2_path=TABLE_PATH,
        t_unit_artifact_path=T_UNIT_ARTIFACT,
        prophage_artifact_path=PROPHAGE_ARTIFACT,
    )
    arms = build_wave_f3_sub_wave("F3a_primary_heldout", provenance=provenance)
    arm = next(a for a in arms if a.arm_id == "human_longitudinal_mech_r00")
    config = dict(arm.config)
    config["gpu_enabled"] = False
    config["total_time"] = SMOKE_HORIZON_S
    config["_arm_id"] = arm.arm_id
    return config, arm.arm_id, int(arm.seed)


def main() -> int:
    args = parse_args()
    workspace = prepare_output_directory(args.output_dir).resolve()
    mount = workspace / "mount"
    mount.mkdir(exist_ok=True)
    write_text_file(mount / "hwloc_topology.xml", TOPOLOGY_XML)
    write_text_file(
        mount / "aws", '#!/bin/sh\nexec /usr/bin/aws --endpoint-url "$SMOKE_S3_ENDPOINT" "$@"\n'
    )
    (mount / "aws").chmod(0o755)

    config, arm_id, seed = build_smoke_config()
    table_raw = TABLE_PATH.read_bytes()
    table_sha = sha256_bytes(table_raw)
    table_uri = "s3://smoke/tables/patch_table_v2_locked.json"
    config_text = json.dumps(config, indent=1, sort_keys=True, allow_nan=False) + "\n"
    write_text_file(workspace / "input.smoke.json", config_text)

    s3 = LocalS3()
    try:
        s3._request("PUT", "/smoke/tables/patch_table_v2_locked.json", table_raw)
        s3.put(f"{SMOKE_NAME}/inputs/0/input.json", config_text)
        returncode, output = run_container(
            workspace,
            s3,
            WRAPPER_IMAGE,
            SMOKE_NAME,
            {
                "PATCH_TABLE_V2_S3_URI": table_uri,
                "PATCH_TABLE_V2_SHA256": table_sha,
                "GUTIBM_IMAGE_DIGEST": WRAPPER_DIGEST,
                "GUTIBM_EXECUTION_SHA": FULL_SHA,
            },
        )
        keys = s3.keys(f"{SMOKE_NAME}/outputs/")

        manifest_key = f"{SMOKE_NAME}/outputs/0/output.layer2_manifest.json"
        receipt_key = f"{SMOKE_NAME}/outputs/0/COMPLETION_RECEIPT.json"
        result: dict[str, Any] = {
            "schema": "release_v220_branch_c_wrapper_smoke.v1",
            "image": WRAPPER_IMAGE,
            "image_digest": WRAPPER_DIGEST,
            "execution_sha": FULL_SHA,
            "arm_id": arm_id,
            "seed": seed,
            "horizon_s": SMOKE_HORIZON_S,
            "returncode": returncode,
            "uploaded_keys": keys,
        }
        if returncode != 0 or manifest_key not in keys or receipt_key not in keys:
            result.update(
                {
                    "passed": False,
                    "failure": "container nonzero or missing final manifest/completion receipt",
                    "output_tail": output[-4000:],
                }
            )
            write_text_file(args.report, json.dumps(result, indent=2, sort_keys=True) + "\n")
            print(json.dumps({"passed": False, "failure": result["failure"]}))
            return 1

        # Re-download through the same moto endpoint and verify every uploaded row.
        manifest_raw = s3.get(manifest_key)
        manifest = json.loads(manifest_raw)
        receipt = json.loads(s3.get(receipt_key))
        rows = [*manifest["artifacts"], *manifest["execution_artifacts"]]
        uploaded = [row for row in rows if row.get("uploaded")]
        hash_mismatches = []
        bodies: dict[str, bytes] = {}
        for row in uploaded:
            key = str(row["uri"]).removeprefix("s3://smoke/")
            body = s3.get(key)
            bodies[row["name"]] = body
            if sha256_bytes(body) != row.get("sha256"):
                hash_mismatches.append(row["name"])
    finally:
        s3.process.terminate()

    metadata = json.loads(bodies["execution_metadata.json"].decode())
    provenance_row = next(
        row for row in rows if str(row.get("config_key", "")).endswith("provenance_file")
    )
    provenance_text = bodies[provenance_row["name"]].decode()
    attempt_prefix = f"{SMOKE_NAME}/outputs/0/output.layer2/attempt_1/"
    accounted = {
        *(str(row["uri"]).removeprefix("s3://smoke/") for row in uploaded),
        manifest_key,
        receipt_key,
        f"{attempt_prefix}attempt_manifest.json",
        f"{SMOKE_NAME}/outputs/0/status.json",
    }
    patch_meta = metadata.get("patch_table_v2") or {}
    checks = {
        "exit_zero": returncode == 0,
        "manifest_succeeded": manifest.get("status") == "succeeded" and manifest.get("exit_code") == 0,
        "manifest_layer3": manifest.get("layer") == "layer3",
        "all_required_uploaded": all(
            row.get("uploaded") for row in manifest["artifacts"] if row.get("required", True)
        ),
        "sha256_of_every_upload_matches": not hash_mismatches,
        "no_undeclared_outputs": all(row.get("declared") for row in manifest["artifacts"]),
        "no_unaccounted_objects": accounted == set(keys),
        "execution_sha_bound": metadata.get("execution_sha") == FULL_SHA,
        "binary_sha256_bound": metadata.get("binary_sha256") == CANDIDATE_BINARY_SHA256,
        "image_digest_bound": metadata.get("image_digest") == WRAPPER_DIGEST,
        "patch_table_uri_bound": patch_meta.get("source_uri") == table_uri,
        "patch_table_sha256_bound": patch_meta.get("sha256") == table_sha,
        "patch_table_not_selftest": patch_meta.get("selftest") is not True,
        "branch_c_ecology_version_present": "patch_table_v2_coupled_ecology_v2" in provenance_text,
        "structured_patch_table_provenance_present": "patch_table_v2_provenance" in provenance_text,
        "receipt_schema_valid": receipt.get("schema") == "gutibm_completion_receipt.v1",
        "receipt_arm_bound": receipt.get("arm_id") == arm_id,
        "receipt_seed_bound": receipt.get("seed") == seed,
        "receipt_output_sha_bound": receipt.get("output_sha256") == sha256_bytes(manifest_raw),
        "receipt_success_code": receipt.get("termination_reason_code") == 0,
    }
    failures = sorted(name for name, passed in checks.items() if not passed)
    result.update(
        {
            "passed": not failures,
            "checks": checks,
            "failures": failures,
            "hash_mismatches": hash_mismatches,
            "manifest_status": manifest.get("status"),
            "patch_table_sha256": table_sha,
            "receipt": receipt,
            "execution_metadata_selected": {
                "binary_sha256": metadata.get("binary_sha256"),
                "execution_sha": metadata.get("execution_sha"),
                "image_digest": metadata.get("image_digest"),
                "patch_table_v2": patch_meta,
            },
        }
    )
    write_text_file(args.report, json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": not failures, "failures": failures}))
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
