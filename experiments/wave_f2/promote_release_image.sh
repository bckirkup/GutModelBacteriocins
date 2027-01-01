#!/usr/bin/env bash
# Promote the verified Wave F2 successor candidate artifact to a permanent
# release ECR archival tag + digest-pinned CPU-Spot Batch job definition.
#
# The promotion never rebuilds or re-pushes image content: it re-tags the exact
# digest recorded in the candidate receipt, then verifies post-tag digest parity
# against the live ECR artifact.  This binds the release tag to the same bits
# that passed the SPD010_SURF0 verification campaign (PR #657).
#
# Never touches the immutable archival image release-v2.0.0-5cef4d36
# (sha256:31b7ab35...); the script fails closed if any digest it is about to
# tag collides with the archival digest, and it only ever adds the new
# release-v2.1.0-<sha8> tag.
set -euo pipefail

FULL_SHA="${1:?usage: promote_release_image.sh <full-40-hex-candidate-sha> <candidate-receipt.json> <receipt-out.json>}"
CANDIDATE_RECEIPT="${2:?usage: promote_release_image.sh <full-40-hex-candidate-sha> <candidate-receipt.json> <receipt-out.json>}"
RECEIPT_OUT="${3:?usage: promote_release_image.sh <full-40-hex-candidate-sha> <candidate-receipt.json> <receipt-out.json>}"
RELEASE_VERSION="${4:-2.1.0}"
# Verification provenance written into the receipt.  For release 2.1.0 the
# historical SPD010_SURF0 campaign text is the correct default; any later
# release must pass its own references explicitly or the receipt would cite
# evidence for a different artifact.
if [[ "${RELEASE_VERSION}" == "2.1.0" ]]; then
  RECEIPT_EXECUTION_SHA_SOURCE="${RECEIPT_EXECUTION_SHA_SOURCE:-40da7e096649084341a703ed917a0b04020e4e3e is tree-identical to the PR #657 merge commit in all C++/Docker/entry content; the verified candidate artifact bit-identically represents main physics}"
  RECEIPT_VERIFICATION_REF="${RECEIPT_VERIFICATION_REF:-https://github.com/bckirkup/GutModelBacteriocins/pull/657}"
else
  : "${RECEIPT_EXECUTION_SHA_SOURCE:?non-2.1.0 release must set RECEIPT_EXECUTION_SHA_SOURCE describing this candidate's own verification evidence}"
  : "${RECEIPT_VERIFICATION_REF:?non-2.1.0 release must set RECEIPT_VERIFICATION_REF describing this candidate's own verification evidence}"
fi
SHA8="${FULL_SHA:0:8}"
REGION=us-east-1
ACCOUNT=994254241749
REPO="${ACCOUNT}.dkr.ecr.${REGION}.amazonaws.com/gutibm"
RELEASE_TAG="release-v${RELEASE_VERSION}-${SHA8}"
JOBDEF_NAME="gutibm-release-cpu-${SHA8}"
ARCHIVAL_DIGEST="sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f"

echo "==> reading candidate receipt ${CANDIDATE_RECEIPT}"
RECEIPT_VARS="$(python3 - "${CANDIDATE_RECEIPT}" "${FULL_SHA}" <<'EOF'
import json, sys
with open(sys.argv[1], encoding="utf-8") as fh:
    r = json.load(fh)
if r["candidate_git_sha"] != sys.argv[2]:
    raise SystemExit(f"ERROR: receipt sha {r['candidate_git_sha']} != requested {sys.argv[2]}")
print(json.dumps({
    "wrapper_digest": r["wrapper_image"]["digest"],
    "wrapper_tag": r["wrapper_image"]["tag"].split(":")[-1],
    "base_digest": r["base_image"]["digest"],
    "base_tag": r["base_image"]["tag"].split(":")[-1],
    "binary_sha256": r["binary_sha256"],
    "entry_sh_sha256": r["entry_sh_sha256"],
}))
EOF
)"
WRAPPER_DIGEST="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["wrapper_digest"])')"
WRAPPER_TAG="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["wrapper_tag"])')"
BASE_DIGEST="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["base_digest"])')"
BASE_TAG="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["base_tag"])')"
BINARY_SHA256="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["binary_sha256"])')"
ENTRY_SHA256="$(echo "${RECEIPT_VARS}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["entry_sh_sha256"])')"
echo "    wrapper digest: ${WRAPPER_DIGEST}"
echo "    base digest:    ${BASE_DIGEST}"
[[ "${WRAPPER_DIGEST}" != "${ARCHIVAL_DIGEST}" ]] || { echo "ERROR: wrapper digest collides with archival digest"; exit 1; }
[[ "${BASE_DIGEST}" != "${ARCHIVAL_DIGEST}" ]] || { echo "ERROR: base digest collides with archival digest"; exit 1; }

retag() {
  local src_tag="$1" expected_digest="$2" kind="$3" new_tag="$4"
  echo "==> verifying live ECR digest parity for candidate ${kind} tag ${src_tag}"
  local live_digest
  live_digest="$(aws ecr describe-images --region "${REGION}" --repository-name gutibm \
    --image-ids imageTag="${src_tag}" --query 'imageDetails[0].imageDigest' --output text)"
  [[ "${live_digest}" = "${expected_digest}" ]] || {
    echo "ERROR: live ${kind} digest ${live_digest} != receipt ${expected_digest}"; exit 1; }

  echo "==> tagging ${kind} digest as ${new_tag}"
  local manifest
  manifest="$(aws ecr batch-get-image --region "${REGION}" --repository-name gutibm \
    --image-ids imageDigest="${expected_digest}" \
    --query 'images[0].imageManifest' --output text)"
  [[ -n "${manifest}" && "${manifest}" != "None" ]] || { echo "ERROR: empty manifest for ${expected_digest}"; exit 1; }
  aws ecr put-image --region "${REGION}" --repository-name gutibm \
    --image-tag "${new_tag}" \
    --image-manifest "${manifest}" >/dev/null

  echo "==> verifying post-tag digest parity for ${new_tag}"
  local tagged_digest
  tagged_digest="$(aws ecr describe-images --region "${REGION}" --repository-name gutibm \
    --image-ids "imageTag=${new_tag}" --query 'imageDetails[0].imageDigest' --output text)"
  [[ "${tagged_digest}" = "${expected_digest}" ]] || {
    echo "ERROR: post-tag digest ${tagged_digest} != receipt ${expected_digest}"; exit 1; }
  echo "    parity confirmed: ${tagged_digest}"
}

# Wrapper carries the runnable artifact; tag it under the canonical release tag.
retag "${WRAPPER_TAG}" "${WRAPPER_DIGEST}" "wrapper" "${RELEASE_TAG}"
# Base is tagged under a suffixed tag for full chain traceability.
retag "${BASE_TAG}" "${BASE_DIGEST}" "base" "${RELEASE_TAG}-base"

echo "==> verifying archival release-v2.0.0 digest metadata is untouched"
ARCHIVAL_TAGS="$(aws ecr describe-images --region "${REGION}" --repository-name gutibm \
  --image-ids imageDigest="${ARCHIVAL_DIGEST}" --query 'imageDetails[0].imageTags' --output text)"
echo "    archival tags: ${ARCHIVAL_TAGS}"
case "${ARCHIVAL_TAGS}" in
  *"${RELEASE_TAG}"*) echo "ERROR: release tag appears on archival digest"; exit 1 ;;
esac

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
  --timeout attemptDurationSeconds="${JOBDEF_TIMEOUT_SECONDS:-${CPU_JOB_TIMEOUT_SECONDS:-21600}}" \
  --region "${REGION}")"
rm -f "${JD_JSON}"
JOBDEF_ARN="$(echo "${REGISTER_OUT}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["jobDefinitionArn"])')"
JOBDEF_REV="$(echo "${REGISTER_OUT}" | python3 -c 'import json,sys; print(json.load(sys.stdin)["revision"])')"
echo "    jobdef: ${JOBDEF_NAME}:${JOBDEF_REV}"

echo "==> writing release receipt ${RECEIPT_OUT}"
python3 - "${RECEIPT_OUT}" "${RECEIPT_EXECUTION_SHA_SOURCE}" "${RECEIPT_VERIFICATION_REF}" <<EOF
import json, sys, time
receipt = {
    "schema": "wave_f2_release_image_receipt_v1",
    "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "release_tag": "${RELEASE_TAG}",
    "release_version": "${RELEASE_VERSION}",
    "promoted_from_candidate_receipt": "${CANDIDATE_RECEIPT}",
    "candidate_git_sha": "${FULL_SHA}",
    "execution_sha_source": sys.argv[2],
    "verification_campaign_pr": sys.argv[3],
    "binary_sha256": "${BINARY_SHA256}",
    "entry_sh_sha256": "${ENTRY_SHA256}",
    "base_image": {"tag": "${REPO}:${RELEASE_TAG}-base", "digest": "${BASE_DIGEST}"},
    "wrapper_image": {"tag": "${REPO}:${RELEASE_TAG}", "digest": "${WRAPPER_DIGEST}"},
    "canonical_jobdef_image": "${REPO}@${WRAPPER_DIGEST}",
    "job_definition": {"name": "${JOBDEF_NAME}", "revision": ${JOBDEF_REV}, "arn": "${JOBDEF_ARN}"},
    "archival_digest_untouched": "${ARCHIVAL_DIGEST}",
}
with open(sys.argv[1], "w", encoding="utf-8") as fh:
    json.dump(receipt, fh, indent=2)
    fh.write("\n")
print(json.dumps({"receipt": sys.argv[1], "jobdef": "${JOBDEF_NAME}:${JOBDEF_REV}"}, indent=2))
EOF
echo "OK: release promotion complete"
