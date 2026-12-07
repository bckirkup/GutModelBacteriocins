#!/usr/bin/env bash
# Run one Workstream-2 factorial cell serially at >=20 seeds, then emit the
# lightweight CSV/JSON readout. Intended for the pre-Batch canary gate only.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$ROOT/../.." && pwd)"
EXE="$(realpath "${1:-$REPO/build-serial/gut_ibm}")"
OUT="${2:-$ROOT/canary_ws2}"
PYTHON="$REPO/python/.venv311/bin/python"
if [[ -e "$OUT" && -n "$(find "$OUT" -mindepth 1 -print -quit 2>/dev/null)" ]]; then
  echo "refusing to delete non-empty canary output directory: $OUT" >&2
  exit 2
fi
mkdir -p "$OUT"
"$PYTHON" "$ROOT/prepare_workstream2.py" --output-dir "$OUT/arms" \
  --assay vitro_chemostat --sos-mode nutrient_hetero60 \
  --carriage-cost 0.003 --effective-b12 10e-6 --free-fraction 0.1 \
  --corrinoid-total 44.3e-6 --iron-mode normal \
  --treatments producer kill_null null --seeds $(seq 20261201 20261220)
for cfg in "$OUT"/arms/*/input.json; do
  arm="$(dirname "$cfg")"
  (cd "$arm" && "$EXE" input.json > run.log 2>&1)
  [[ -s "$arm/output.h5" ]]
done
"$PYTHON" "$ROOT/analyze_workstream2.py" "$OUT/arms" --output "$OUT/canary_summary.csv"
