#!/usr/bin/env bash
# Repoint the campaign queue at a compute environment pinned to g5.2xlarge.
#
# ADMIN ONLY — this creates a Batch compute environment and updates the campaign
# queue. Run from any working directory in a clone:
#
#   bash deploy/aws/10_pin_campaign_g52.sh --dry-run
#   bash deploy/aws/10_pin_campaign_g52.sh
#
# Rationale: AWS Batch job definitions cannot select an EC2 instance type. The
# previous campaign CE admitted g5.4xlarge and larger, so one 8-vCPU/1-GPU job
# could consume the account's whole 16-vCPU L-3819A6DF Spot quota. This CE has
# exactly one instance type and maxvCpus=16, so two jobs pack side by side and
# no single job can land on a larger instance.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=env.sh
source "${SCRIPT_DIR}/env.sh"

DRY_RUN=0
for arg in "$@"; do
  case "${arg}" in
    --dry-run) DRY_RUN=1 ;;
    --help|-h)
      echo "Usage: bash deploy/aws/10_pin_campaign_g52.sh [--dry-run]"
      exit 0
      ;;
    *) echo "ERROR: unknown argument '${arg}'" >&2; exit 2 ;;
  esac
done
command -v jq >/dev/null 2>&1 || { echo "ERROR: jq is required" >&2; exit 1; }

SOURCE_CE="${SOURCE_CE:-gutibm-gpu-campaign-spot-v2}"
PINNED_CE="${PINNED_CE:-gutibm-gpu-campaign-spot-g52}"
QUEUE="${JOB_QUEUE_CAMPAIGN}"
MAX_VCPUS="${CAMPAIGN_MAX_VCPUS:-16}"
if [[ "${MAX_VCPUS}" != "16" ]]; then
  echo "ERROR: packing verification requires CAMPAIGN_MAX_VCPUS=16, got ${MAX_VCPUS}" >&2
  exit 1
fi

ce_json() {
  local name="$1"
  aws batch describe-compute-environments \
    --compute-environments "${name}" --region "${AWS_REGION}" --output json
}

queue_json() {
  aws batch describe-job-queues \
    --job-queues "${QUEUE}" --region "${AWS_REGION}" --output json
}

wait_valid_enabled() {
  local name="$1" data state status
  for _ in $(seq 1 90); do
    data="$(ce_json "${name}")"
    state="$(jq -r '.computeEnvironments[0].state // empty' <<<"${data}")"
    status="$(jq -r '.computeEnvironments[0].status // empty' <<<"${data}")"
    if [[ "${state}" == "ENABLED" && "${status}" == "VALID" ]]; then
      return 0
    fi
    if [[ "${status}" == "INVALID" ]]; then
      jq -r '.computeEnvironments[0].statusReason // empty' <<<"${data}" >&2
      return 1
    fi
    echo "  ${name}: state=${state} status=${status}"
    sleep 5
  done
  echo "ERROR: ${name} did not become VALID/ENABLED" >&2
  return 1
}

echo "==> Inspect source campaign compute environment ${SOURCE_CE}"
SOURCE_JSON="$(ce_json "${SOURCE_CE}")"
if [[ "$(jq '.computeEnvironments | length' <<<"${SOURCE_JSON}")" != "1" && "${SOURCE_CE}" == "gutibm-gpu-campaign-spot-v2" ]]; then
  echo "  replacement source ${SOURCE_CE} not found; falling back to original ${COMPUTE_ENV_CAMPAIGN}"
  SOURCE_CE="${COMPUTE_ENV_CAMPAIGN}"
  SOURCE_JSON="$(ce_json "${SOURCE_CE}")"
fi
if [[ "$(jq '.computeEnvironments | length' <<<"${SOURCE_JSON}")" != "1" ]]; then
  echo "ERROR: source compute environment ${SOURCE_CE} was not found uniquely" >&2
  exit 1
fi
RESOURCES="$(jq -c '.computeEnvironments[0].computeResources' <<<"${SOURCE_JSON}")"
SUBNETS="$(jq -c '.subnets // []' <<<"${RESOURCES}")"
SECURITY_GROUPS="$(jq -c '.securityGroupIds // []' <<<"${RESOURCES}")"
INSTANCE_ROLE="$(jq -r '.instanceRole // empty' <<<"${RESOURCES}")"
SPOT_ROLE="$(jq -r '.spotIamFleetRole // empty' <<<"${RESOURCES}")"
EC2_CONFIG="$(jq -c '[.ec2Configuration[]? | select(.imageType != null) | {imageType: .imageType}]' <<<"${RESOURCES}")"
if [[ "${SUBNETS}" == "[]" || "${SECURITY_GROUPS}" == "[]" || -z "${INSTANCE_ROLE}" || -z "${SPOT_ROLE}" || "${EC2_CONFIG}" == "[]" ]]; then
  echo "ERROR: ${SOURCE_CE} lacks required subnet/security/IAM/AMI fields to copy" >&2
  exit 1
fi

PAYLOAD="$(mktemp)"
trap 'rm -f "${PAYLOAD}"' EXIT
jq -n \
  --argjson subnets "${SUBNETS}" \
  --argjson security_groups "${SECURITY_GROUPS}" \
  --argjson ec2_configuration "${EC2_CONFIG}" \
  --arg instance_role "${INSTANCE_ROLE}" \
  --arg spot_role "${SPOT_ROLE}" \
  '{
    type: "SPOT",
    allocationStrategy: "SPOT_CAPACITY_OPTIMIZED",
    minvCpus: 0,
    maxvCpus: 16,
    desiredvCpus: 0,
    instanceTypes: ["g5.2xlarge"],
    subnets: $subnets,
    securityGroupIds: $security_groups,
    instanceRole: $instance_role,
    spotIamFleetRole: $spot_role,
    ec2Configuration: $ec2_configuration
  }' >"${PAYLOAD}"

echo "==> Required pinned compute environment payload"
jq '.' "${PAYLOAD}"

EXISTING="$(ce_json "${PINNED_CE}" 2>/dev/null || true)"
if [[ -z "${EXISTING}" || "$(jq '.computeEnvironments | length' <<<"${EXISTING}")" == "0" ]]; then
  echo "==> Create ${PINNED_CE}"
  if ((DRY_RUN)); then
    echo "  dry-run: would create ${PINNED_CE}"
  else
    aws batch create-compute-environment \
      --compute-environment-name "${PINNED_CE}" \
      --type MANAGED \
      --state ENABLED \
      --compute-resources "file://${PAYLOAD}" \
      --region "${AWS_REGION}" >/dev/null
  fi
else
  echo "==> Validate existing ${PINNED_CE}"
  jq -e \
    '.computeEnvironments[0]
     | (.computeResources.instanceTypes == ["g5.2xlarge"])
       and (.computeResources.maxvCpus == 16)' \
    <<<"${EXISTING}" >/dev/null || {
      echo "ERROR: existing ${PINNED_CE} is not pinned to exactly g5.2xlarge/maxvCpus=16" >&2
      exit 1
    }
fi
if ((DRY_RUN)); then
  echo "  dry-run: would wait for ${PINNED_CE} VALID/ENABLED"
else
  wait_valid_enabled "${PINNED_CE}"
fi

QUEUE_JSON="$(queue_json)"
if [[ "$(jq '.jobQueues | length' <<<"${QUEUE_JSON}")" != "1" ]]; then
  echo "ERROR: campaign queue ${QUEUE} was not found uniquely" >&2
  exit 1
fi
PRIORITY="$(jq -r '.jobQueues[0].priority' <<<"${QUEUE_JSON}")"

echo "==> Repoint queue ${QUEUE} exclusively to ${PINNED_CE}"
if ((DRY_RUN)); then
  echo "  dry-run: would update queue ${QUEUE} order=1,computeEnvironment=${PINNED_CE}"
else
  aws batch update-job-queue \
    --job-queue "${QUEUE}" \
    --state ENABLED \
    --priority "${PRIORITY}" \
    --compute-environment-order "order=1,computeEnvironment=${PINNED_CE}" \
    --region "${AWS_REGION}" >/dev/null
fi

if ((DRY_RUN)); then
  echo "OK: dry-run completed without AWS mutations"
  exit 0
fi

QUEUE_PINNED=0
for _ in $(seq 1 60); do
  QUEUE_JSON="$(queue_json)"
  if jq -e --arg ce "${PINNED_CE}" \
    '.jobQueues[0]
     | .state == "ENABLED" and .status == "VALID"
       and (.computeEnvironmentOrder | length == 1)
       and ((.computeEnvironmentOrder[0].computeEnvironment | split("/") | .[-1]) == $ce)' \
    <<<"${QUEUE_JSON}" >/dev/null; then
    QUEUE_PINNED=1
    break
  fi
  echo "  queue ${QUEUE}: waiting for VALID/ENABLED pinned order"
  sleep 5
done
if [[ "${QUEUE_PINNED}" != "1" ]]; then
  echo "ERROR: queue ${QUEUE} did not become VALID/ENABLED with exclusive pinned CE ${PINNED_CE}" >&2
  exit 1
fi

FINAL_CE="$(ce_json "${PINNED_CE}")"
FINAL_QUEUE="$(queue_json)"
jq -e -n --arg pinned_ce "${PINNED_CE}" \
  --argjson ce "${FINAL_CE}" --argjson queue "${FINAL_QUEUE}" \
  '($ce.computeEnvironments[0].computeResources.instanceTypes == ["g5.2xlarge"])
   and ($ce.computeEnvironments[0].computeResources.maxvCpus == 16)
   and ($queue.jobQueues[0].computeEnvironmentOrder | length == 1)
   and (($queue.jobQueues[0].computeEnvironmentOrder[0].computeEnvironment | split("/") | .[-1]) == $pinned_ce)' \
  >/dev/null || {
    echo "ERROR: final pinned CE/queue validation failed" >&2
    exit 1
  }
jq -n \
  --argjson ce "${FINAL_CE}" \
  --argjson queue "${FINAL_QUEUE}" \
  '{
    compute_environment: $ce.computeEnvironments[0] | {
      name: .computeEnvironmentName,
      state: .state,
      status: .status,
      instanceTypes: .computeResources.instanceTypes,
      maxvCpus: .computeResources.maxvCpus
    },
    queue: $queue.jobQueues[0] | {
      name: .jobQueueName,
      state: .state,
      status: .status,
      computeEnvironmentOrder: .computeEnvironmentOrder
    }
  }'
echo "OK: ${QUEUE} is pinned to ${PINNED_CE}; old compute environments were left untouched but are no longer in this queue"
