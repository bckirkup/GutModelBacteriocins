#!/usr/bin/env bash
# Reproduce the bounded SPD010_SURF0 L0 exact-state/container regression.
# The wrappers force OMP_NUM_THREADS=1: concurrent OpenMP scheduling is outside
# the exact-state contract.  This gate must pass before any AWS array submission.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "${REPO_ROOT}"

SHA="${1:?usage: run_spd010_l0_exact.sh <full-40-hex-candidate-sha> [work-root]}"
SHA8="${SHA:0:8}"
WORK_ROOT="${2:-/tmp/gutibm_spd010_l0}"
CANDIDATE_IMAGE="${CANDIDATE_IMAGE:-gutibm-candidate-successor:${SHA8}}"
ARCHIVAL_IMAGE="${ARCHIVAL_IMAGE:-994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f}"
BUILD_DIR="${BUILD_DIR:-/tmp/gutibm-spd010-l0-build}"
VENV_PYTHON="${VENV_PYTHON:-${REPO_ROOT}/python/.venv311/bin/python}"
RUN_WORKERS="${RUN_WORKERS:-2}"

if ! docker image inspect "${CANDIDATE_IMAGE}" >/dev/null 2>&1; then
  echo "candidate image ${CANDIDATE_IMAGE} is not cached locally; pulling it" >&2
  docker pull "${CANDIDATE_IMAGE}"
fi
image_revision="$(docker image inspect -f '{{ index .Config.Labels "org.opencontainers.image.revision" }}' "${CANDIDATE_IMAGE}" 2>/dev/null || true)"
if [[ "${image_revision}" != "${SHA}" ]]; then
  echo "error: CANDIDATE_IMAGE revision '${image_revision:-missing}' does not match requested evidence SHA '${SHA}'" >&2
  exit 2
fi

mkdir -p "${WORK_ROOT}"
WORK_ROOT="$(cd "${WORK_ROOT}" && pwd)"
mkdir -p "${WORK_ROOT}/bin" "${WORK_ROOT}/ref" "${WORK_ROOT}/runs"

# Always refresh the digest/crypt-test targets from the checked-out source.
# CMake makes this a no-op for an unchanged tree, while a new candidate SHA can
# never silently reuse executables left by an earlier checkout.
CC=gcc-13 CXX=g++-13 cmake -S . -B "${BUILD_DIR}" \
  -DCMAKE_CXX_COMPILER=g++-13 -DCMAKE_BUILD_TYPE=Release -DGUTIBM_USE_MPI=OFF -DGUTIBM_USE_HDF5=ON \
  -DGUTIBM_USE_OPENMP=OFF -DHDF5_ROOT=/usr/lib/x86_64-linux-gnu/hdf5/serial \
  -DHDF5_PREFER_PARALLEL=OFF
cmake --build "${BUILD_DIR}" -j2 --target exact_hdf5_digest test_crypt_capacity

if [ ! -f "${WORK_ROOT}/ref/reference_patch_table_v2.json" ]; then
  "${VENV_PYTHON}" - <<PY
import sys
from pathlib import Path
repo = Path(r"${REPO_ROOT}")
for part in (repo, repo / "experiments", repo / "python", repo / "experiments/wave_f2/local_verification"):
    sys.path.insert(0, str(part))
import run_successor_verification as succ
succ.write_synthetic_reference_table(Path(r"${WORK_ROOT}/ref/reference_patch_table_v2.json"))
PY
fi

write_wrapper() {
  local name="$1"
  local image="$2"
  cat > "${WORK_ROOT}/bin/${name}" <<EOF
#!/bin/bash
set -euo pipefail
cfg="\$1"
run_dir="\$(dirname "\$cfg")"
exec docker run --rm \
  -v "\$run_dir:\$run_dir" \
  -v "${WORK_ROOT}/runs:${WORK_ROOT}/runs" \
  -v "${WORK_ROOT}/ref:${WORK_ROOT}/ref:ro" \
  -w "\$run_dir" \
  -e OMP_NUM_THREADS=1 \
  -e HWLOC_COMPONENTS=synthetic \
  -e 'HWLOC_SYNTHETIC=package:1 core:2 pu:1' \
  --entrypoint /opt/gutibm/gut_ibm \
  "${image}" "\$cfg"
EOF
  chmod +x "${WORK_ROOT}/bin/${name}"
}

write_wrapper baseline_wrap "${ARCHIVAL_IMAGE}"
write_wrapper candidate_wrap "${CANDIDATE_IMAGE}"

mkdir -p experiments/wave_f2/local_verification/ledgers/spd010
"${VENV_PYTHON}" experiments/wave_f2/local_verification/run_spd010_l0.py \
  --baseline-binary "${WORK_ROOT}/bin/baseline_wrap" \
  --candidate-binary "${WORK_ROOT}/bin/candidate_wrap" \
  --baseline-digest-tool "${BUILD_DIR}/tests/exact_hdf5_digest" \
  --candidate-digest-tool "${BUILD_DIR}/tests/exact_hdf5_digest" \
  --reference-table "${WORK_ROOT}/ref/reference_patch_table_v2.json" \
  --crypt-test-binary "${BUILD_DIR}/tests/test_crypt_capacity" \
  --workdir "${WORK_ROOT}/runs" \
  --ledger "experiments/wave_f2/local_verification/ledgers/spd010/l0_exact_state_${SHA8}.json" \
  --execution-sha "${SHA}" \
  --run-workers "${RUN_WORKERS}"
