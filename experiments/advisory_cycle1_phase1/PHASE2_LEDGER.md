# Advisory Cycle 1 Phase 2 — post-fix measured readout

Engine: Phase-1 harness (`advisory_phase1`) built from the Phase-2 working tree
(the three fixes applied on top of main @ `d506ef4`, the SHA the binary stamps).
Local CPU, 2 vCPU VM. Raw analyzer output: `POSTFIX_ANALYSIS.txt`;
JSON records under `out_postfix/` are not committed (31 files, regenerate with
the commands below). Phase-1 baseline: `PHASE1_LEDGER.md`.

```
./build/tests/advisory_phase1 --mode live --live-mode inherit --bloom-factor 10 \
  --shelter-scale 0 --seed <1..10> --horizon-h 48 --out out_postfix/live_inherit_default_s<seed>.json
./build/tests/advisory_phase1 --mode chain --reattach-p0 <p0> --layer2-reattach 0.05 \
  --seed <1..3> --horizon-h 72 --out out_postfix/chain_p0_<p0>_s<seed>.json
```

## Measured

### Layer 2 — shipped `live_physics_mode=inherit` default (shelter_scale 0), bf 10, 10 seeds, 120 live crypts

| Metric | Phase 1 (pre-fix) | Phase 2 (post-fix) |
|---|---|---|
| Live crypts with N>=10 at 6 h | 0/120 | 112/120 |
| Live crypts with N>=10 at 48 h | 0/120 (7/10 seeds hit population_stop) | 117/120 |
| Median live-crypt N at 48 h | n/a (extinct) | 304 |
| Pool->live patches reached | 98% (median 5 cells) | 100% (mean 11.3 cells) |
| Neutral false exclusion at 6 h / 48 h | n/a at shelter 0; 73% / 82% at shelter 1 | 15.2% / 12.8% |
| BloomHalted by 12 h / 48 h | 0 / 0 | 68% / 98% (median halt 11.0 h, p10-p90 9.4-13.8 h) |

All 10 seeds closed their ledgers; no closure failures.

### Layer 3 — `reattach_p0` sweep, 3 seeds per value, 48-72 h mean, crypt occupancy (>=1 cell)

| reattach_p0 | Cecum | Transverse | Descending | Phase 1 transverse/descending |
|---|---|---|---|---|
| 0 | 0 | 0 | 0.009 | 0-0.005 |
| 5e-6 | 0 | 0.000 | 0.040 | 0.99 |
| 5e-5 | 0.000 | 0.034 | 0.082 | 1.00 |
| 5e-4 | 0.005 | 0.319 | 0.448 | 1.00 |
| 5e-3 | 0.027 | 0.935 | 0.980 | — |
| 0.05 (default) | 0.206 | 1.000 | 1.000 | 1.00 |
| 0.5 | 0.816 | 1.000 | 1.000 | 1.00 |

Crypt > exposed holds at every nonzero p0 (e.g. descending at 5e-4:
crypt 0.448 vs exposed 0.040/0.038). Lumen pools (2.55/1.70/1.97e9 cells) and
stool (2e7 CFU/g) are unchanged by p0, as in Phase 1. All ledgers closed.

## Inferred

- The area fraction moves the desaturation point by about two to three decades:
  the 0.1-15% crypt-occupancy band that Phase 1 reached only in the cecum at
  p0 = 5e-6 is now reached in the transverse and descending colon at
  p0 = 5e-5, with crypt > exposed preserved.
- The shipped `reattach_p0 = 0.05` still saturates transverse and descending
  crypts. Choosing a default inside the plausible band is a parameter decision
  (roughly 5e-5 to 5e-4 on these numbers), not a code fix, and is not taken here.
- The 10-12 h bloom freeze that ADV-007 reported is reproduced now that live
  crypts survive contraction: at `bloom_factor = 10` a crypt reaches 10x its
  20-cell baseline in about 11 h. Whether that bound is the intended incubator
  ceiling is a separate parameter question.

## Not measured

- Guard-off Layer-2 arm (`bloom_factor` large enough to disable the halt) still
  exceeds this VM's memory, so halted-vs-unhalted drift is untested.
- Per-region mucosal areas: the 0.10 m2 default is an equal split of a sourced
  colonic total, not a measured segmental area.
- Mix/washout coupling, host transit/stool-mass scaling, and the ADV-012
  bioenergetic sensitivities remain open.
