#!/usr/bin/env bash
# Regenerate and validate the deterministic v2.2.0 Wave F3 launch package.
# Run from the repository root on a checkout containing PR #674.
set -euo pipefail

PYTHON_BIN="${PYTHON_BIN:-python3}"
OUT_ROOT="experiments/release_v2_2_0_fceb08b1/work_campaign"
FULL="$OUT_ROOT/generated_f3_full"
PACKAGE="$OUT_ROOT/launch_package"
IMAGE="994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:f2f43cf547f724aab2558fcf3723876fa20693fc6eb4bd8b028b354806d964b7"
EXECUTION_SHA="fceb08b1b818569da6914d32d70d4367e1845837"

mkdir -p "$FULL"
"$PYTHON_BIN" experiments/wave_f3/orchestrate.py generate-manifests \
  --output-dir "$FULL" \
  --patch-table-v2 data/patch_table_v2_locked.json \
  --t-unit-artifact experiments/wave_f1/launch_f1c_20261225T193005Z/readout/T_UNIT_PATCH_POST_WAVE_F1C.json \
  --prophage-artifact experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/F4B_PROPHAGE_HAZARD_HANDOFF.json \
  --f4a-artifact experiments/cycle8_ops/f4a_full_launch_20261226T184214Z/WAVE_F4A_EVALUATION.json \
  --t-unit-artifact-sha256 cd61aa87bd6129875061682173c4745bddfa14b3934c54b0a6a778035477d046 \
  --prophage-artifact-sha256 fd7a39edf432a62bb328d307f5f98f6beb7ecc793961f6a88230f3d0ae5613ac \
  --f4a-artifact-sha256 c1f65c6f950aea6f68a66b3d0425c8c8597cde06465eb7b0f806df1f8708cedc \
  --image "$IMAGE" \
  --upstream-git-sha "$EXECUTION_SHA" \
  > "$OUT_ROOT/generate_stdout.json"

"$PYTHON_BIN" "$OUT_ROOT/prepare_v220_launch_manifests.py" \
  --input-dir "$FULL" \
  --output-dir "$PACKAGE" \
  > "$OUT_ROOT/prepare_launch_package_stdout.json"

"$PYTHON_BIN" "$OUT_ROOT/validate_v220_geometry_seed_gate.py" \
  --package "$PACKAGE" \
  --full-dir "$FULL" \
  --report "$OUT_ROOT/GEOMETRY_SEED_GATE.json"

mkdir -p "$OUT_ROOT/prelaunch_validation"
for manifest in "$PACKAGE"/manifest_*.json; do
  base="$(basename "$manifest" .json)"
  "$PYTHON_BIN" experiments/wave_f3/orchestrate.py validate-prelaunch \
    --manifest "$manifest" \
    --config-root "$PACKAGE" \
    > "$OUT_ROOT/prelaunch_validation/${base}.json"
done

echo "regenerated and validated $PACKAGE"
