#!/usr/bin/env bash
# Serial CPU-only Batch entrypoint for ADV-013 Layer-1 chemostat runs.
set -euo pipefail

WORK="${GUTIBM_WORK_DIR:-/tmp/gutibm_adv013_job}"
export GUTIBM_WORK_DIR="${WORK}"
INDEX="${AWS_BATCH_JOB_ARRAY_INDEX:-}"
INPUT_S3_PREFIX="${INPUT_S3_PREFIX:-}"
OUTPUT_S3_PREFIX="${OUTPUT_S3_PREFIX:-}"
BINARY="${GUTIBM_BINARY:-/opt/gutibm/gut_ibm}"

if [[ -z "${INDEX}" || ! "${INDEX}" =~ ^[0-9]+$ ]]; then
  echo "AWS_BATCH_JOB_ARRAY_INDEX must be a nonnegative integer" >&2
  exit 2
fi
if [[ ! "${INPUT_S3_PREFIX}" =~ ^s3://[A-Za-z0-9][A-Za-z0-9._/-]+$ || ! "${OUTPUT_S3_PREFIX}" =~ ^s3://[A-Za-z0-9][A-Za-z0-9._/-]+$ ]]; then
  echo "INPUT_S3_PREFIX and OUTPUT_S3_PREFIX must be safe s3:// prefixes" >&2
  exit 2
fi

mkdir -p "${WORK}"
RUN_LOG="${WORK}/run.log"
: >"${RUN_LOG}"
INPUT_URI="${INPUT_S3_PREFIX%/}/${INDEX}/input.json"
OUTPUT_URI="${OUTPUT_S3_PREFIX%/}/${INDEX}/output.h5.gz"
STATUS_URI="${OUTPUT_S3_PREFIX%/}/${INDEX}/status.json.gz"
LOG_URI="${OUTPUT_S3_PREFIX%/}/${INDEX}/run.log.gz"

echo "Downloading ${INPUT_URI}" | tee -a "${RUN_LOG}"
aws s3 cp "${INPUT_URI}" "${WORK}/input.source.json" >>"${RUN_LOG}" 2>&1

python3 - <<'PY' >>"${RUN_LOG}" 2>&1
import hashlib
import json
import os
from pathlib import Path

work = Path(os.environ.get("GUTIBM_WORK_DIR", "/tmp/gutibm_adv013_job"))
source = work / "input.source.json"
target = work / "input.json"
cfg = json.loads(source.read_text(encoding="utf-8"))
cfg["gpu_enabled"] = False
cfg["gpu.enabled"] = False
cfg["hdf5_file"] = str(work / "output.h5")
if isinstance(cfg.get("hdf5"), dict):
    cfg["hdf5"]["file"] = str(work / "output.h5")
source_sha = hashlib.sha256(source.read_bytes()).hexdigest()
rendered = json.dumps(cfg, indent=1, sort_keys=True) + "\n"
target.write_text(rendered, encoding="utf-8")
print(f"input_sha256={source_sha}")
print(f"rewritten_input_sha256={hashlib.sha256(rendered.encode()).hexdigest()}")
print("gpu_forced_off=true")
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
work = Path(os.environ.get("GUTIBM_WORK_DIR", "/tmp/gutibm_adv013_job"))
output = work / "output.h5"
artifacts = {}
for name in ("input.source.json", "input.json", "output.h5"):
    path = work / name
    if path.is_file():
        artifacts[name] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size}
status = {
    "artifact_schema": "adv013_cpu_batch_v1",
    "array_index": int(os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX", "-1")),
    "batch_job_id": os.environ.get("AWS_BATCH_JOB_ID", ""),
    "exit_code": rc,
    "start_epoch": start_epoch,
    "end_epoch": end_epoch,
    "wall_seconds": max(0, end_epoch - start_epoch),
    "gpu_hours": 0.0,
    "compute": "serial CPU only",
    "artifacts": artifacts,
}
(work / "status.json").write_text(json.dumps(status, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(json.dumps(status, sort_keys=True))
PY

if [[ -f "${WORK}/output.h5" ]]; then
  gzip -c "${WORK}/output.h5" > "${WORK}/output.h5.gz"
  aws s3 cp "${WORK}/output.h5.gz" "${OUTPUT_URI}" >>"${RUN_LOG}" 2>&1
fi
gzip -c "${WORK}/status.json" > "${WORK}/status.json.gz"
aws s3 cp "${WORK}/status.json.gz" "${STATUS_URI}" >>"${RUN_LOG}" 2>&1
gzip -c "${RUN_LOG}" > "${WORK}/run.log.gz"
aws s3 cp "${WORK}/run.log.gz" "${LOG_URI}" >>"${RUN_LOG}" 2>&1 || true

if [[ "${rc}" -ne 0 ]]; then
  echo "ADV-013 run failed rc=${rc}" >&2
  exit "${rc}"
fi
if [[ ! -s "${WORK}/output.h5" ]]; then
  echo "required output.h5 missing after successful rc" >&2
  exit 1
fi
