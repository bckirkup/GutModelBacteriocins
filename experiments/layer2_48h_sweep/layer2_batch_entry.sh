#!/usr/bin/env bash
# CPU Batch artifact-preserving entrypoint for Layer-2 MucusSegment runs.
# The stock GPU entrypoint expects a Simulation output.h5. Layer-2 runs instead
# write CSV/JSON sidecars, so this wrapper rewrites those sidecar paths into a
# writable work directory, executes one CPU-only singleton rank, and uploads a
# complete gzipped artifact bundle plus hashes. It deliberately does not create
# a fake HDF5 file.
set -euo pipefail

WORK="${GUTIBM_WORK_DIR:-/tmp/gutibm_layer2_job}"
export GUTIBM_WORK_DIR="${WORK}"
INPUT_S3_URI="${INPUT_S3_URI:-}"
ARTIFACT_S3_PREFIX="${ARTIFACT_S3_PREFIX:-}"
CELL_TAG="${CELL_TAG:-cell}"
BINARY="${GUTIBM_BINARY:-/opt/gutibm/gut_ibm}"
OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export OMP_NUM_THREADS

if [[ -z "${INPUT_S3_URI}" ]]; then
  echo "INPUT_S3_URI is required" >&2
  exit 2
fi
if [[ -z "${ARTIFACT_S3_PREFIX}" ]]; then
  echo "ARTIFACT_S3_PREFIX is required" >&2
  exit 2
fi
if [[ "${INPUT_S3_URI}" != s3://* || "${ARTIFACT_S3_PREFIX}" != s3://* ]]; then
  echo "input and artifact locations must be s3:// URIs" >&2
  exit 2
fi
if [[ ! "${CELL_TAG}" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$ ]]; then
  echo "unsafe CELL_TAG: ${CELL_TAG}" >&2
  exit 2
fi

mkdir -p "${WORK}"
RUN_LOG="${WORK}/run.log"
: >"${RUN_LOG}"

echo "Downloading ${INPUT_S3_URI}" | tee -a "${RUN_LOG}"
aws s3 cp "${INPUT_S3_URI}" "${WORK}/input.source.json" >>"${RUN_LOG}" 2>&1

python3 - <<'PY' >>"${RUN_LOG}" 2>&1
import hashlib
import json
import os
from pathlib import Path

work = Path(os.environ.get("GUTIBM_WORK_DIR", "/tmp/gutibm_layer2_job"))
source = work / "input.source.json"
target = work / "input.json"
cfg = json.loads(source.read_text(encoding="utf-8"))
layer2 = cfg.get("layer2")
if not isinstance(layer2, dict) or layer2.get("enabled") is not True:
    raise SystemExit("layer2_batch_entry requires layer2.enabled=true")
cfg["gpu_enabled"] = False
layer2["timeseries_file"] = str(work / "layer2_timeseries.csv")
layer2["provenance_file"] = str(work / "layer2_provenance.json")
layer2["checkpoint_final"] = False
layer2["checkpoint_file"] = ""
audit = layer2.setdefault("audit", {})
if isinstance(audit, dict):
    audit["lineage_file"] = str(work / "layer2_lineage.csv")
source_sha = hashlib.sha256(source.read_bytes()).hexdigest()
rendered = json.dumps(cfg, indent=1, sort_keys=True) + "\n"
target.write_text(rendered, encoding="utf-8")
print(f"input_sha256={source_sha}")
print(f"rewritten_input_sha256={hashlib.sha256(rendered.encode()).hexdigest()}")
PY

start_epoch="$(date -u +%s)"
set +e
"${BINARY}" "${WORK}/input.json" > >(tee -a "${RUN_LOG}") 2> >(tee -a "${RUN_LOG}" >&2)
rc=$?
set -e
end_epoch="$(date -u +%s)"

python3 - "${start_epoch}" "${end_epoch}" "${rc}" <<'PY' >>"${RUN_LOG}" 2>&1
import hashlib
import json
import os
import sys
from pathlib import Path

start_epoch, end_epoch, rc = map(int, sys.argv[1:4])
work = Path(os.environ.get("GUTIBM_WORK_DIR", "/tmp/gutibm_layer2_job"))
artifacts = {}
for name in ("layer2_timeseries.csv", "layer2_provenance.json", "layer2_lineage.csv"):
    path = work / name
    if path.is_file():
        artifacts[name] = {
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "bytes": path.stat().st_size,
        }
provenance = {}
prov_path = work / "layer2_provenance.json"
if prov_path.is_file():
    try:
        provenance = json.loads(prov_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        provenance = {"decode_error": True}
status = {
    "artifact_schema": "layer2_cpu_batch_v1",
    "cell_tag": os.environ.get("CELL_TAG", "cell"),
    "batch_job_id": os.environ.get("AWS_BATCH_JOB_ID", ""),
    "exit_code": rc,
    "start_epoch": start_epoch,
    "end_epoch": end_epoch,
    "wall_seconds": max(0, end_epoch - start_epoch),
    "spot_checkpoint_resume": "unsupported_for_live_audit_layer2_fail_closed",
    "termination_cause": provenance.get("termination_cause", "missing_provenance"),
    "termination_detail": provenance.get("termination_detail", ""),
    "steps": provenance.get("steps"),
    "time_s": provenance.get("time_s"),
    "ledger_closed": provenance.get("ledger_closed"),
    "artifacts": artifacts,
}
(work / "status.json").write_text(json.dumps(status, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(json.dumps(status, sort_keys=True))
PY

prefix="${ARTIFACT_S3_PREFIX%/}"
for artifact in run.log status.json layer2_timeseries.csv layer2_provenance.json layer2_lineage.csv; do
  if [[ -f "${WORK}/${artifact}" ]]; then
    gzip -c "${WORK}/${artifact}" > "${WORK}/${artifact}.gz"
    aws s3 cp "${WORK}/${artifact}.gz" "${prefix}/${artifact}.gz" >>"${RUN_LOG}" 2>&1
  fi
done

if [[ "${rc}" -ne 0 ]]; then
  echo "Layer-2 run failed rc=${rc}" >&2
  exit "${rc}"
fi
for required in layer2_timeseries.csv layer2_provenance.json layer2_lineage.csv; do
  if [[ ! -s "${WORK}/${required}" ]]; then
    echo "required Layer-2 artifact missing after successful rc: ${required}" >&2
    exit 1
  fi
done
