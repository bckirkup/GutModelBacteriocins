#!/usr/bin/env bash
# Verify deploy/aws/entry.sh signal traps and atomic COMPLETION_RECEIPT.json contract:
#   (a) Forced SIGTERM (even when the child traps SIGTERM and exits 0) exits 143 and emits 0 receipts.
#   (b) Forced SIGINT exits 130 and emits 0 receipts.
#   (c) Normal completion writes and uploads COMPLETION_RECEIPT.json last with matching SHA-256.
#   (d) Incomplete HDF5 (termination_reason_code != 0) exits non-zero and emits 0 receipts.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENTRY="${ROOT}/deploy/aws/entry.sh"

fail() {
  echo "FAIL: $1" >&2
  exit 1
}

# Static check: strict mode and signal traps must be present.
grep -Fq 'set -euo pipefail' "${ENTRY}" || fail "entry.sh missing set -euo pipefail"
grep -Fq "trap 'on_signal TERM' TERM" "${ENTRY}" || fail "entry.sh missing SIGTERM trap"
grep -Fq "trap 'on_signal INT' INT" "${ENTRY}" || fail "entry.sh missing SIGINT trap"

TMP_ROOT="$(mktemp -d)"
trap 'rm -rf "${TMP_ROOT}"' EXIT

STUB_BIN="${TMP_ROOT}/bin"
mkdir -p "${STUB_BIN}"

# Stub aws CLI backed by a local filesystem mirror + upload log.
cat > "${STUB_BIN}/aws" <<'EOF'
#!/usr/bin/env python3
import os
import shutil
import sys
from pathlib import Path

store = Path(os.environ["FAKE_S3_DIR"])
log_path = Path(os.environ["FAKE_S3_LOG"])
args = sys.argv[1:]

def uri_to_path(uri: str) -> Path:
    assert uri.startswith("s3://"), f"unexpected uri: {uri}"
    return store / uri[len("s3://"):]

if len(args) >= 4 and args[0] == "s3" and args[1] == "cp":
    src, dst = args[2], args[3]
    if src.startswith("s3://"):
        src_path = uri_to_path(src)
        if not src_path.is_file():
            sys.exit(1)
        Path(dst).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src_path, dst)
        sys.exit(0)
    if dst.startswith("s3://"):
        dst_path = uri_to_path(dst)
        dst_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst_path)
        with log_path.open("a", encoding="utf-8") as handle:
            handle.write(f"PUT {dst}\n")
        sys.exit(0)
elif len(args) >= 3 and args[0] == "s3" and args[1] == "ls":
    target = uri_to_path(args[2])
    if target.is_file():
        print(f"2027-01-01 00:00:00 {target.stat().st_size} {target.name}")
        sys.exit(0)
    sys.exit(1)
elif len(args) >= 3 and args[0] == "s3" and args[1] == "rm":
    target = uri_to_path(args[2])
    if target.exists():
        target.unlink()
    sys.exit(0)
sys.exit(0)
EOF
chmod +x "${STUB_BIN}/aws"

# Stub mpirun that execs the simulation binary directly (preserving PID/PGID signal delivery).
cat > "${STUB_BIN}/mpirun" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
while [[ $# -gt 0 ]]; do
  case "$1" in
    -np) shift 2 ;;
    *) break ;;
  esac
done
exec "$@"
EOF
chmod +x "${STUB_BIN}/mpirun"

# Stub gut_ibm with controllable mode: normal | trap_sigterm_exit_0 | incomplete_h5
cat > "${STUB_BIN}/fake_gut_ibm" <<'EOF'
#!/usr/bin/env python3
import json
import os
import signal
import sys
import time
from pathlib import Path
import h5py
import numpy as np

cfg_path = Path(sys.argv[1])
cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
h5_path = Path(cfg["hdf5_file"])
mode = os.environ.get("FAKE_SIM_MODE", "normal")
ready_file = os.environ.get("FAKE_SIM_READY")
sig_log = os.environ.get("FAKE_SIM_SIGLOG")

def write_h5(term_code: int, step: int, t_val: float) -> None:
    h5_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(h5_path, "w") as handle:
        prov = handle.create_group("run_provenance")
        prov.create_dataset("termination_reason_code", data=np.int32(term_code))
        prov.create_dataset("termination_step", data=np.int64(step))
        prov.create_dataset("termination_time", data=np.float64(t_val))
        prov.create_dataset("completed_total_time", data=np.bool_(term_code == 0))
        summary = handle.create_group("summary")
        for s in sorted({0, step}):
            grp = summary.create_group(f"step_{s:06d}")
            grp.create_dataset("time", data=np.float64(s * 60.0))
            grp.create_dataset("n_total", data=np.int64(42))
            grp.create_dataset("n_by_type", data=np.array([42], dtype=np.int64))

if mode == "trap_sigterm_exit_0":
    caught = {"sig": None}
    def handler(signum, _frame):
        caught["sig"] = signum
        if sig_log:
            Path(sig_log).write_text(f"{signum}\n", encoding="utf-8")
    signal.signal(signal.SIGTERM, handler)
    signal.signal(signal.SIGINT, handler)
    if ready_file:
        Path(ready_file).write_text(str(os.getpid()), encoding="utf-8")
    deadline = time.monotonic() + 15.0
    while caught["sig"] is None and time.monotonic() < deadline:
        time.sleep(0.05)
    # Reproduces the exact PR #665 arm-29 failure mode: child catches SIGTERM and exits 0.
    write_h5(term_code=2, step=3, t_val=180.0)
    sys.exit(0)
elif mode == "incomplete_h5":
    write_h5(term_code=2, step=4, t_val=240.0)
    sys.exit(0)
else:
    print("Step 10  t=600s  dt=60s  global_agents=42  local_agents=42  mu_avg=5e-4  pct=100  rate=1.0  eta_s=0", flush=True)
    write_h5(term_code=0, step=10, t_val=600.0)
    sys.exit(0)
EOF
chmod +x "${STUB_BIN}/fake_gut_ibm"

setup_case() {
  local case_dir="$1"
  mkdir -p "${case_dir}/s3/inputs/arm0" "${case_dir}/work"
  : > "${case_dir}/s3.log"
  cat > "${case_dir}/s3/inputs/arm0/input.json" <<'JSON'
{
  "_arm_id": "f2_arm_029",
  "seed": 4242,
  "total_time": 600.0,
  "bio_dt": 60.0
}
JSON
}

# --- Case (a): Forced SIGTERM where child traps SIGTERM and exits 0 ---
CASE_TERM="${TMP_ROOT}/case_term"
setup_case "${CASE_TERM}"
READY_TERM="${CASE_TERM}/ready"
SIGLOG_TERM="${CASE_TERM}/siglog"
set +e
PATH="${STUB_BIN}:${PATH}" \
  FAKE_S3_DIR="${CASE_TERM}/s3" \
  FAKE_S3_LOG="${CASE_TERM}/s3.log" \
  FAKE_SIM_MODE="trap_sigterm_exit_0" \
  FAKE_SIM_READY="${READY_TERM}" \
  FAKE_SIM_SIGLOG="${SIGLOG_TERM}" \
  GUTIBM_BINARY="${STUB_BIN}/fake_gut_ibm" \
  GUTIBM_WORK_DIR="${CASE_TERM}/work" \
  INPUT_S3_URI="s3://inputs/arm0/input.json" \
  OUTPUT_S3_URI="s3://outputs/arm0/output.h5.gz" \
  AWS_BATCH_JOB_ID="job-term:29" \
  AWS_BATCH_JOB_ARRAY_INDEX="29" \
  MEMORY_GUARD="0" \
  CHECKPOINT_INTERVAL_SECONDS="60" \
  bash "${ENTRY}" >"${CASE_TERM}/stdout.log" 2>"${CASE_TERM}/stderr.log" &
ENTRY_PID=$!
for _ in $(seq 1 100); do
  [[ -f "${READY_TERM}" ]] && break
  sleep 0.05
done
[[ -f "${READY_TERM}" ]] || fail "Case (a): fake simulation did not reach ready state"
kill -TERM "${ENTRY_PID}"
wait "${ENTRY_PID}"
RC_TERM=$?
set -e
[[ "${RC_TERM}" -eq 143 ]] || fail "Case (a): expected exit 143 on SIGTERM, got ${RC_TERM}"
[[ -f "${SIGLOG_TERM}" ]] || fail "Case (a): child did not receive forwarded SIGTERM"
[[ ! -e "${CASE_TERM}/s3/outputs/arm0/COMPLETION_RECEIPT.json" ]] \
  || fail "Case (a): COMPLETION_RECEIPT.json was uploaded on SIGTERM"
[[ ! -e "${CASE_TERM}/work/COMPLETION_RECEIPT.json" ]] \
  || fail "Case (a): local COMPLETION_RECEIPT.json remained on SIGTERM"
[[ ! -e "${CASE_TERM}/s3/outputs/arm0/output.h5.gz" ]] \
  || fail "Case (a): final output.h5.gz was uploaded on SIGTERM"

# --- Case (b): Forced SIGINT ---
CASE_INT="${TMP_ROOT}/case_int"
setup_case "${CASE_INT}"
READY_INT="${CASE_INT}/ready"
SIGLOG_INT="${CASE_INT}/siglog"
set +e
PATH="${STUB_BIN}:${PATH}" \
  FAKE_S3_DIR="${CASE_INT}/s3" \
  FAKE_S3_LOG="${CASE_INT}/s3.log" \
  FAKE_SIM_MODE="trap_sigterm_exit_0" \
  FAKE_SIM_READY="${READY_INT}" \
  FAKE_SIM_SIGLOG="${SIGLOG_INT}" \
  GUTIBM_BINARY="${STUB_BIN}/fake_gut_ibm" \
  GUTIBM_WORK_DIR="${CASE_INT}/work" \
  INPUT_S3_URI="s3://inputs/arm0/input.json" \
  OUTPUT_S3_URI="s3://outputs/arm0/output.h5.gz" \
  AWS_BATCH_JOB_ID="job-int:29" \
  AWS_BATCH_JOB_ARRAY_INDEX="29" \
  MEMORY_GUARD="0" \
  CHECKPOINT_INTERVAL_SECONDS="60" \
  python3 -c 'import os, signal, sys; signal.signal(signal.SIGINT, signal.SIG_DFL); os.execvp(sys.argv[1], sys.argv[1:])' \
  bash "${ENTRY}" >"${CASE_INT}/stdout.log" 2>"${CASE_INT}/stderr.log" &
ENTRY_PID=$!
for _ in $(seq 1 100); do
  [[ -f "${READY_INT}" ]] && break
  sleep 0.05
done
[[ -f "${READY_INT}" ]] || fail "Case (b): fake simulation did not reach ready state"
kill -INT "${ENTRY_PID}"
wait "${ENTRY_PID}"
RC_INT=$?
set -e
[[ "${RC_INT}" -eq 130 ]] || fail "Case (b): expected exit 130 on SIGINT, got ${RC_INT}"
[[ ! -e "${CASE_INT}/s3/outputs/arm0/COMPLETION_RECEIPT.json" ]] \
  || fail "Case (b): COMPLETION_RECEIPT.json was uploaded on SIGINT"

# --- Case (c): Normal completion emits atomic COMPLETION_RECEIPT.json last ---
CASE_OK="${TMP_ROOT}/case_ok"
setup_case "${CASE_OK}"
PATH="${STUB_BIN}:${PATH}" \
  FAKE_S3_DIR="${CASE_OK}/s3" \
  FAKE_S3_LOG="${CASE_OK}/s3.log" \
  FAKE_SIM_MODE="normal" \
  GUTIBM_BINARY="${STUB_BIN}/fake_gut_ibm" \
  GUTIBM_WORK_DIR="${CASE_OK}/work" \
  INPUT_S3_URI="s3://inputs/arm0/input.json" \
  OUTPUT_S3_URI="s3://outputs/arm0/output.h5.gz" \
  AWS_BATCH_JOB_ID="job-ok:29" \
  AWS_BATCH_JOB_ARRAY_INDEX="29" \
  MEMORY_GUARD="0" \
  CHECKPOINT_INTERVAL_SECONDS="60" \
  bash "${ENTRY}" >"${CASE_OK}/stdout.log" 2>"${CASE_OK}/stderr.log"

python3 - "${CASE_OK}" <<'PY'
import hashlib, json, sys
from pathlib import Path

case = Path(sys.argv[1])
gz = case / "s3/outputs/arm0/output.h5.gz"
receipt_path = case / "s3/outputs/arm0/COMPLETION_RECEIPT.json"
puts = [line.strip() for line in (case / "s3.log").read_text().splitlines() if line.strip()]
assert gz.is_file() and gz.stat().st_size > 0, "missing output.h5.gz"
assert receipt_path.is_file() and receipt_path.stat().st_size > 0, "missing COMPLETION_RECEIPT.json"
assert puts[-1] == "PUT s3://outputs/arm0/COMPLETION_RECEIPT.json", f"receipt was not last upload: {puts}"
assert "PUT s3://outputs/arm0/output.h5.gz" in puts[:-1], f"output.h5.gz not uploaded before receipt: {puts}"

receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
gz_sha = hashlib.sha256(gz.read_bytes()).hexdigest()
assert receipt["schema"] == "gutibm_completion_receipt.v1"
assert receipt["arm_id"] == "f2_arm_029"
assert receipt["seed"] == 4242
assert receipt["termination_reason_code"] == 0
assert receipt["byte_size"] == gz.stat().st_size
assert receipt["output_sha256"] == gz_sha
assert receipt["final_step"] == 10
assert receipt["expected_steps"] == 10
assert receipt["batch_job_id"] == "job-ok:29"
PY

# --- Case (d): Non-zero termination_reason_code refuses completion receipt ---
CASE_BAD="${TMP_ROOT}/case_bad"
setup_case "${CASE_BAD}"
set +e
PATH="${STUB_BIN}:${PATH}" \
  FAKE_S3_DIR="${CASE_BAD}/s3" \
  FAKE_S3_LOG="${CASE_BAD}/s3.log" \
  FAKE_SIM_MODE="incomplete_h5" \
  GUTIBM_BINARY="${STUB_BIN}/fake_gut_ibm" \
  GUTIBM_WORK_DIR="${CASE_BAD}/work" \
  INPUT_S3_URI="s3://inputs/arm0/input.json" \
  OUTPUT_S3_URI="s3://outputs/arm0/output.h5.gz" \
  AWS_BATCH_JOB_ID="job-bad:29" \
  AWS_BATCH_JOB_ARRAY_INDEX="29" \
  MEMORY_GUARD="0" \
  CHECKPOINT_INTERVAL_SECONDS="60" \
  bash "${ENTRY}" >"${CASE_BAD}/stdout.log" 2>"${CASE_BAD}/stderr.log"
RC_BAD=$?
set -e
[[ "${RC_BAD}" -ne 0 ]] || fail "Case (d): expected non-zero exit for termination_reason_code=2"
[[ ! -e "${CASE_BAD}/s3/outputs/arm0/COMPLETION_RECEIPT.json" ]] \
  || fail "Case (d): COMPLETION_RECEIPT.json was emitted despite termination_reason_code=2"

echo "PASS: entry.sh signal traps and atomic COMPLETION_RECEIPT.json contract verified"
