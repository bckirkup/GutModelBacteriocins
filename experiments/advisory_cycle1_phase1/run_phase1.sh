#!/usr/bin/env bash
# Usage: run_phase1.sh canary|live_rest|live_bf30|live_off|inherit_default|chain|chain_low   (local CPU; outputs under out/)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BIN="${BIN:-$REPO/build-serial/tests/advisory_phase1}"
OUT="$HERE/out"; mkdir -p "$OUT/logs"
JOBS="${JOBS:-$(nproc)}"
jobs_for() {
  local stage="$1"
  case "$stage" in
    # live <mode> <bloom_factor> <shelter_scale> <seed>
    canary)   for s in $(seq 1 20); do echo "live inherit 10 1 $s"; done ;;
    live_rest)
      for s in $(seq 1 20); do echo "live inherit 1e6 1 $s"; done
      for s in $(seq 1 10); do echo "live ladder_compat 10 0 $s"; done
      for s in $(seq 1 10); do echo "live ladder_compat 1e6 0 $s"; done ;;
    # bloom guard relaxed 3x (bloom_factor 30). The guard-off arm (1e6)
    # was OOM-killed on a 7 GB VM within 15 min; 1e9 overflows the int32 bound.
    live_bf30)
      for s in $(seq 1 10); do echo "live inherit 30 1 $s"; done ;;
    live_off)
      for s in $(seq 1 20); do echo "live inherit 1e6 1 $s"; done
      for s in $(seq 1 10); do echo "live ladder_compat 1e6 0 $s"; done ;;
    inherit_default) for s in $(seq 1 10); do echo "live inherit 10 0 $s"; done ;;
    chain)
      for l2 in 0.05 0; do for p0 in 0 0.0005 0.005 0.05 0.5; do
        for s in 1 2 3 4 5; do echo "chain $l2 $p0 $s"; done; done; done ;;
    chain_low)
      for p0 in 0.000005 0.00005 0.00015; do
        for s in 1 2 3 4 5; do echo "chain 0.05 $p0 $s"; done; done ;;
    *) echo "unknown stage $stage" >&2; exit 2 ;;
  esac
}
run_one() {
  local spec="$1"
  set -- $spec
  local mode="$1"
  if [[ "$mode" = live ]]; then
    local live_mode="$2"
    local bloom_factor="$3"
    local shelter_scale="$4"
    local seed="$5"
    local tag="live_${live_mode}_bf${bloom_factor}_sh${shelter_scale}_s${seed}"
    "$BIN" --mode live --live-mode "$live_mode" --bloom-factor "$bloom_factor" \
      --shelter-scale "$shelter_scale" --seed "$seed" \
      --horizon-h 48 --out "$OUT/$tag.json" >"$OUT/logs/$tag.log" 2>&1 ||
      { echo "FAIL $tag" >&2; return 1; }
  else
    local layer2_reattach="$2"
    local reattach_p0="$3"
    local seed="$4"
    local tag="chain_l2${layer2_reattach}_p0${reattach_p0}_s${seed}"
    "$BIN" --mode chain --layer2-reattach "$layer2_reattach" --reattach-p0 "$reattach_p0" --seed "$seed" \
      --horizon-h 72 --out "$OUT/$tag.json" >"$OUT/logs/$tag.log" 2>&1 ||
      { echo "FAIL $tag" >&2; return 1; }
  fi
  echo "done $tag"
}
export -f run_one; export BIN OUT
stage="${1:-}"
jobs_for "$stage" | xargs -P "$JOBS" -I{} bash -c 'run_one "{}"'
