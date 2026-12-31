#!/usr/bin/env bash
# Build, receipt-verify, push, and register the Wave F2 successor candidate
# container chain (RFC: PATCHTABLE_V2_SUCCESSOR_PHYSICS_RFC.md Phase 1).
#
# Chain:
#   1. base image already built locally as gutibm-candidate-successor:<sha8>
#      from a clean checkout of the candidate SHA (deploy/aws/Dockerfile, CUDA on).
#   2. extract /opt/gutibm/gut_ibm sha256 from the image.
#   3. build the layer2 wrapper image with GUTIBM_BINARY_SHA256 build-arg; the
#      wrapper Dockerfile fails its own build if the base binary hash mismatches.
#   4. push both images to ECR under candidate-wave-f2-successor-<sha8>[-wrapper].
#   5. register the digest-pinned CPU job definition gutibm-successor-cpu-<sha8>.
#   6. write the receipt JSON consumed by the launch record and readout.
#
# Never touches the immutable archival image release-v2.0.0-5cef4d36
# (sha256:31b7ab35...).
set -euo pipefail

FULL_SHA="${1:?usage: build_candidate_image.sh <full-40-hex-candidate-sha> <receipt-out.json>}"
RECEIPT_OUT="${2:?usage: build_candidate_image.sh <full-40-hex-candidate-sha> <receipt-out.json>}"
SHA8="${FULL_SHA:0:8}"
REGION=us-east-1
ACCOUNT=994254241749
REPO="${ACCOUNT}.dkr.ecr.${REGION}.amazonaws.com/gutibm"
BASE_LOCAL="gutibm-candidate-successor:${SHA8}"
WRAPPER_LOCAL="gutibm-candidate-successor-wrapper:${SHA8}"
BASE_TAG="candidate-wave-f2-successor-${SHA8}"
WRAPPER_TAG="candidate-wave-f2-successor-${SHA8}-wrapper"
JOBDEF_NAME="gutibm-successor-cpu-${SHA8}"
ARCHIVAL_DIGEST="sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"

echo "==> verifying local base image ${BASE_LOCAL}"
docker image inspect "${BASE_LOCAL}" >/dev/null

echo "==> extracting binary sha256 from base image"
BINARY_SHA256="$(docker run --rm --entrypoint /bin/sh "${BASE_LOCAL}" -c 'sha256sum /opt/gutibm/gut_ibm' | awk '{print $1}')"
ENTRY_SHA256="$(docker run --rm --entrypoint /bin/sh "${BASE_LOCAL}" -c 'sha256sum /opt/gutibm/entry.sh' | awk '{print $1}')"
echo "    binary sha256: ${BINARY_SHA256}"
echo "    entry.sh sha256: ${ENTRY_SHA256}"

echo "==> verifying baked git sha matches ${FULL_SHA}"
# gut_ibm has no --version flag (argv[1] is always a config path), so the compile-time
# embedded revision is extracted by scanning the binary for the exact requested SHA.
# The binary is the same artifact whose sha256 was just pinned, so this binds the
# requested revision to the published content hash; absence fails closed.
BIN_EXTRACT="$(mktemp -d)/gut_ibm"
docker run --rm --entrypoint /bin/sh "${BASE_LOCAL}" -c 'cat /opt/gutibm/gut_ibm' > "${BIN_EXTRACT}"
# grep -q closes the pipe on first match; under pipefail the resulting SIGPIPE of
# strings would flip a match into a failure, so scan a materialized string table.
STRINGS_OUT="${BIN_EXTRACT}.strings"
strings "${BIN_EXTRACT}" > "${STRINGS_OUT}"
if grep -qF "${FULL_SHA}-dirty" "${STRINGS_OUT}"; then
  echo "ERROR: candidate binary embeds ${FULL_SHA}-dirty — built from an unclean tree;"
  echo "       the receipt may never claim a clean revision for dirty content"
  exit 1
fi
if grep -qF "${FULL_SHA}" "${STRINGS_OUT}"; then
  echo "    baked sha confirmed embedded in binary: ${FULL_SHA}"
else
  echo "ERROR: requested git sha ${FULL_SHA} is not embedded in the candidate binary"
  echo "       (the receipt may never claim a revision the binary does not carry)"
  exit 1
fi
rm -f "${STRINGS_OUT}"
rm -f "${BIN_EXTRACT}"

echo "==> building wrapper image (build fails closed on hash mismatch)"
docker build \
  -f deploy/aws/layer2/Dockerfile \
  --build-arg "BASE_IMAGE=${BASE_LOCAL}" \
  --build-arg "GUTIBM_BINARY_SHA256=${BINARY_SHA256}" \
  --build-arg "LAYER1_ENTRY_SHA256=${ENTRY_SHA256}" \
  -t "${WRAPPER_LOCAL}" \
  deploy/aws/layer2

echo "==> pushing base image as ${BASE_TAG}"
docker tag "${BASE_LOCAL}" "${REPO}:${BASE_TAG}"
docker push "${REPO}:${BASE_TAG}" >/dev/null
BASE_DIGEST="$(docker inspect --format='{{index .RepoDigests 0}}' "${REPO}:${BASE_TAG}" | sed 's/.*@//')"
# RepoDigests is only populated after push; fall back to ECR describe-images.
if [ -z "${BASE_DIGEST}" ]; then
  BASE_DIGEST="$(aws ecr describe-images --region "${REGION}" --repository-name gutibm \
    --image-ids imageTag="${BASE_TAG}" --query 'imageDetails[0].imageDigest' --output text)"
fi

echo "==> pushing wrapper image as ${WRAPPER_TAG}"
docker tag "${WRAPPER_LOCAL}" "${REPO}:${WRAPPER_TAG}"
docker push "${REPO}:${WRAPPER_TAG}" >/dev/null
WRAPPER_DIGEST="$(aws ecr describe-images --region "${REGION}" --repository-name gutibm \
  --image-ids imageTag="${WRAPPER_TAG}" --query 'imageDetails[0].imageDigest' --output text)"

echo "    base digest:    ${BASE_DIGEST}"
echo "    wrapper digest: ${WRAPPER_DIGEST}"
[ "${WRAPPER_DIGEST}" != "${ARCHIVAL_DIGEST}" ] || { echo "ERROR: wrapper digest collides with archival digest"; exit 1; }

echo "==> registering job definition ${JOBDEF_NAME} (digest-pinned wrapper)"
JD_JSON="$(mktemp)"
cat > "${JD_JSON}" <<EOF
{
  "image": "${REPO}@${WRAPPER_DIGEST}",
  "vcpus": 2,
  "memory": 3500,
  "jobRoleArn": "arn:aws:iam::${ACCOUNT}:role/gutibm-batch-job-role",
  "executionRoleArn": "arn:aws:iam::${ACCOUNT}:role/gutibm-batch-execution-role",
  "privileged": true,
  "linuxParameters": {"sharedMemorySize": 2048}
}
EOF
REGISTER_OUT="$(aws batch register-job-definition \
  --job-definition-name "${JOBDEF_NAME}" \
  --type container \
  --platform-capabilities EC2 \
  --container-properties "file://${JD_JSON}" \
  --retry-strategy '{"attempts":3,"evaluateOnExit":[{"onExitCode":"1","action":"retry"},{"onExitCode":"143","action":"retry"},{"onStatusReason":"Host EC2*","action":"retry"},{"onReason":"*","action":"exit"}]}' \
  --timeout attemptDurationSeconds="${JOBDEF_TIMEOUT_SECONDS:-3600}" \
  --region "${REGION}")"
rm -f "${JD_JSON}"
JOBDEF_ARN="$(echo "${REGISTER_OUT}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["jobDefinitionArn"])')"
JOBDEF_REV="$(echo "${REGISTER_OUT}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["revision"])')"
echo "    jobdef: ${JOBDEF_NAME}:${JOBDEF_REV}"

echo "==> writing receipt ${RECEIPT_OUT}"
python3 - "${RECEIPT_OUT}" <<EOF
import json, sys, time
receipt = {
    "schema": "wave_f2_successor_candidate_receipt_v1",
    "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "candidate_git_sha": "${FULL_SHA}",
    "binary_sha256": "${BINARY_SHA256}",
    "entry_sh_sha256": "${ENTRY_SHA256}",
    "base_image": {"tag": "${REPO}:${BASE_TAG}", "digest": "${BASE_DIGEST}"},
    "wrapper_image": {"tag": "${REPO}:${WRAPPER_TAG}", "digest": "${WRAPPER_DIGEST}"},
    "canonical_jobdef_image": "${REPO}@${WRAPPER_DIGEST}",
    "job_definition": {"name": "${JOBDEF_NAME}", "revision": ${JOBDEF_REV}, "arn": "${JOBDEF_ARN}"},
    "archival_digest_untouched": "${ARCHIVAL_DIGEST}",
}
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    json.dump(receipt, fh, indent=2)
    fh.write("\n")
print(json.dumps({"receipt": sys.argv[1], "jobdef": "${JOBDEF_NAME}:${JOBDEF_REV}"}, indent=2))
EOF
echo "OK: candidate chain complete"
