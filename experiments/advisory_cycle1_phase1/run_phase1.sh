#!/usr/bin/env bash
# Usage: run_phase1.sh canary|live_rest|live_bf30|live_off|inherit_default|chain|chain_low   (local CPU; outputs under out/)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BIN="${BIN:-$REPO/build-serial/tests/advisory_phase1}"
OUT="$HERE/out"; mkdir -p "$OUT/logs"
JOBS="${JOBS:-$(nproc)}"
jobs_for() {
  case "$1" in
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
    *) echo "unknown stage $1" >&2; exit 2 ;;
  esac
}
run_one() {
  set -- $1
  if [[ "$1" = live ]]; then
    tag="live_${2}_bf${3}_sh${4}_s${5}"
    "$BIN" --mode live --live-mode "$2" --bloom-factor "$3" \
      --shelter-scale "$4" --seed "$5" \
      --horizon-h 48 --out "$OUT/$tag.json" >"$OUT/logs/$tag.log" 2>&1 ||
      { echo "FAIL $tag" >&2; return 1; }
  else
    tag="chain_l2${2}_p0${3}_s${4}"
    "$BIN" --mode chain --layer2-reattach "$2" --reattach-p0 "$3" --seed "$4" \
      --horizon-h 72 --out "$OUT/$tag.json" >"$OUT/logs/$tag.log" 2>&1 ||
      { echo "FAIL $tag" >&2; return 1; }
  fi
  echo "done $tag"
}
export -f run_one; export BIN OUT
jobs_for "$1" | xargs -P "$JOBS" -I{} bash -c 'run_one "{}"'
