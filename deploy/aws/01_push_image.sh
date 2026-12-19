#!/usr/bin/env bash
# LOCAL ONLY — build CUDA image and push to ECR (us-east-1).
# CloudShell cannot build this image. Run from your laptop at the repo root:
#
#   bash deploy/aws/01_push_image.sh
#   ARCHIVAL_TAG=campaign-wavef0-73657eec-20261219 bash deploy/aws/01_push_image.sh
#
# Needs: Docker running, AWS CLI logged in, internet.

set -euo pipefail

ARCHIVAL_TAG_REGEX='^(campaign-[a-z0-9][a-z0-9._-]{1,48}-[0-9a-f]{8}-[0-9]{8}|release-v[0-9]+\.[0-9]+\.[0-9]+-[0-9a-f]{8})$'

check_archival_tag_absent() {
  local tag="$1"
  local err_output
  if err_output="$(aws ecr describe-images \
    --repository-name gutibm \
    --region "${AWS_REGION}" \
    --image-ids "imageTag=${tag}" 2>&1 >/dev/null)"; then
    echo "ERROR: archival ECR tag '${tag}' already exists in repository gutibm; refusing to overwrite." >&2
    exit 1
  fi
  if [[ "${err_output}" != *"ImageNotFoundException"* ]]; then
    echo "ERROR: failed to verify absence of archival ECR tag '${tag}': ${err_output}" >&2
    exit 1
  fi
}

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ ! -f "${SCRIPT_DIR}/env.sh" ]]; then
  echo "ERROR: env.sh is missing beside this script. Clone the repository and run it from the clone." >&2
  exit 1
fi
# shellcheck source=env.sh
source "${SCRIPT_DIR}/env.sh"

if [[ -n "${ARCHIVAL_TAG:-}" ]]; then
  if [[ ! "${ARCHIVAL_TAG}" =~ ${ARCHIVAL_TAG_REGEX} ]]; then
    echo "ERROR: ARCHIVAL_TAG '${ARCHIVAL_TAG}' does not match permanent archival tag format." >&2
    exit 1
  fi
  PUSH_TAG="${ARCHIVAL_TAG}"
  PUSH_URI="${REPO}:${PUSH_TAG}"
else
  PUSH_URI="${IMAGE_URI}"
  PUSH_TAG="${PUSH_URI##*:}"
fi

if ! command -v docker >/dev/null 2>&1; then
  echo "ERROR: docker not found. Install Docker Desktop and start it." >&2
  exit 1
fi

cd "${ROOT}"

GUTIBM_GIT_SHA="$(git rev-parse HEAD 2>/dev/null || true)"
if [[ -z "${GUTIBM_GIT_SHA}" ]]; then
  GUTIBM_GIT_SHA="unknown"
fi

echo "==> Ensure ECR repository exists"
aws ecr describe-repositories --repository-names gutibm --region "${AWS_REGION}" >/dev/null 2>&1 \
  || aws ecr create-repository --repository-name gutibm --region "${AWS_REGION}" >/dev/null

if [[ "${PUSH_TAG}" == campaign-* || "${PUSH_TAG}" == release-* ]]; then
  echo "==> Verify archival tag '${PUSH_TAG}' does not already exist in ECR"
  check_archival_tag_absent "${PUSH_TAG}"
fi

echo "==> Docker login to ECR"
aws ecr get-login-password --region "${AWS_REGION}" \
  | docker login --username AWS --password-stdin "${ACCOUNT}.dkr.ecr.${AWS_REGION}.amazonaws.com"

echo "==> docker build (this can take a long time the first time)"
docker build -f deploy/aws/Dockerfile -t gutibm:cuda \
  --build-arg 'CUDA_ARCHS=75;86;89' \
  --build-arg "GUTIBM_GIT_SHA=${GUTIBM_GIT_SHA}" .

if [[ "${PUSH_TAG}" == campaign-* || "${PUSH_TAG}" == release-* ]]; then
  check_archival_tag_absent "${PUSH_TAG}"
fi

echo "==> tag + push ${PUSH_URI}"
docker tag gutibm:cuda "${PUSH_URI}"
docker push "${PUSH_URI}"

echo "OK: pushed ${PUSH_URI}"
