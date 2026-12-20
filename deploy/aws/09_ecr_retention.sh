#!/usr/bin/env bash
# Install and preview the gutibm ECR retention and tag-immutability policy.
#
# Run this with administrator credentials in CloudShell. The Devin role cannot
# put an ECR lifecycle policy or tag mutability policy until widened.
# Pass --verify-only to verify MUTABLE_WITH_EXCLUSION without modifying ECR.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
POLICIES="${HERE}/policies"
REPO_NAME="${REPO_NAME:-gutibm}"
AWS_REGION="${AWS_REGION:-us-east-1}"
POLICY_FILE="${POLICIES}/ecr-lifecycle-gutibm.json"
VERIFY_ONLY=0

for arg in "$@"; do
  case "${arg}" in
    --verify-only)
      VERIFY_ONLY=1
      ;;
    *)
      echo "ERROR: unknown argument: ${arg}" >&2
      exit 2
      ;;
  esac
done

verify_tag_mutability() {
  local mutability_json
  mutability_json="$(
    aws ecr describe-repositories \
      --region "${AWS_REGION}" \
      --repository-names "${REPO_NAME}" \
      --query 'repositories[0].{mutability:imageTagMutability,filters:imageTagMutabilityExclusionFilters}' \
      --output json
  )"
  echo "ECR tag mutability for ${REPO_NAME}: ${mutability_json}"
  python3 -c '
import json, sys

data = json.loads(sys.argv[1])
mutability = data.get("mutability")
if mutability != "MUTABLE_WITH_EXCLUSION":
    sys.exit(f"ERROR: expected MUTABLE_WITH_EXCLUSION, got {mutability!r}")
filters = data.get("filters") or []
expected = {("WILDCARD", "campaign-*"), ("WILDCARD", "release-*")}
actual = {
    (item.get("filterType"), item.get("filter"))
    for item in filters
    if isinstance(item, dict)
}
missing = sorted(expected - actual)
if missing:
    sys.exit(f"ERROR: missing required ECR mutability exclusion filters: {missing}")
' "${mutability_json}"
}

if [[ "${VERIFY_ONLY}" -eq 1 ]]; then
  verify_tag_mutability
  exit 0
fi

aws ecr put-lifecycle-policy \
  --region "${AWS_REGION}" \
  --repository-name "${REPO_NAME}" \
  --lifecycle-policy-text "file://${POLICY_FILE}" \
  >/dev/null

aws ecr put-image-tag-mutability \
  --region "${AWS_REGION}" \
  --repository-name "${REPO_NAME}" \
  --image-tag-mutability MUTABLE_WITH_EXCLUSION \
  --image-tag-mutability-exclusion-filters \
    filterType=WILDCARD,filter='campaign-*' \
    filterType=WILDCARD,filter='release-*' \
  >/dev/null

verify_tag_mutability

PREVIEW_STATUS="$(
  aws ecr get-lifecycle-policy-preview \
    --region "${AWS_REGION}" \
    --repository-name "${REPO_NAME}" \
    --query 'status' \
    --output text 2>/dev/null || true
)"
if [[ "${PREVIEW_STATUS}" != "IN_PROGRESS" ]]; then
  aws ecr start-lifecycle-policy-preview \
    --region "${AWS_REGION}" \
    --repository-name "${REPO_NAME}" \
    >/dev/null
fi

for ((attempt = 0; attempt < 60; attempt++)); do
  PREVIEW_STATUS="$(
    aws ecr get-lifecycle-policy-preview \
      --region "${AWS_REGION}" \
      --repository-name "${REPO_NAME}" \
      --query 'status' \
      --output text 2>/dev/null || true
  )"
  case "${PREVIEW_STATUS}" in
    COMPLETE)
      break
      ;;
    FAILED)
      echo "ECR lifecycle policy preview failed." >&2
      exit 1
      ;;
    IN_PROGRESS|"")
      sleep 2
      ;;
    *)
      echo "Unexpected ECR lifecycle policy preview status: ${PREVIEW_STATUS}" >&2
      exit 1
      ;;
  esac
done

if [[ "${PREVIEW_STATUS}" != "COMPLETE" ]]; then
  echo "Timed out waiting for the ECR lifecycle policy preview." >&2
  exit 1
fi

EXPIRE_COUNT="$(
  aws ecr get-lifecycle-policy-preview \
    --region "${AWS_REGION}" \
    --repository-name "${REPO_NAME}" \
    --query 'length(previewResults[?action==`EXPIRE`])' \
    --output text
)"
echo "ECR lifecycle policy installed for ${REPO_NAME}."
echo "Lifecycle preview: ${EXPIRE_COUNT} image(s) would expire."
aws ecr get-lifecycle-policy-preview \
  --region "${AWS_REGION}" \
  --repository-name "${REPO_NAME}" \
  --query 'previewResults[?action==`EXPIRE`].[imageDigest, imageTags, appliedRulePriority]' \
  --output table
echo "Next: rerun bash deploy/aws/06_setup_devin_role.sh so Devin can prune future leftovers."
