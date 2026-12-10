# Workstream 2 pre-Batch phase-boundary diagnostic ledger

Status: COMPLETE local diagnostic. No AWS Batch job was submitted, no shipped C++ default was changed, and no MPI/OpenMP/GPU execution was used. The serial executable was built from a clean tree at `1bb5174c5ab2719ca76e6d58e8bcf222d08a50ce`; every new simulation row in the per-arm CSV reports that exact non-dirty `/run_provenance/git_sha` (no `-dirty`). Raw HDF5 remains local-only under `/home/ubuntu/spec14_ws2_runs/`; committed artifacts are this ledger, the per-arm CSV, and provenance JSON.

Prior PR #522 context is physics-comparable: `git diff b5624d578acd6bf3e069ad285530eeab8e1808ed..1bb5174c5ab2719ca76e6d58e8bcf222d08a50ce -- src tests cmake CMakeLists.txt` is empty, and `prepare.py` did not change between those commits. The prior clean `cfeed=5e-3`, 24 h, founder-60 `nutrient_hetero60` rows are therefore used as settled context rather than repeated.

## Verdict

**Pivot / investigator decision under the strict pre-specified readout; no Batch mechanism-mapping sweep is warranted yet.**

Measured:

- The clean `cfeed=5e-3`, 24 h, `60 founders/type`, legacy-SOS, `[B12]eff=1 pM` corner strongly excludes in 3/3 paired seeds: median paired tail contrast `+1.116 dec`, median paired final raw contrast `+1.349 dec`, and median paired slope `+0.217 dec/h`, with no `dysbiosis_guard` termination.
- That same clean corner does **not** sustain the conservative whole-run `kill/net >= 1` criterion: median `0.938`, aggregate `0.883` across the three producer arms. The final-2 h ratio is above 1 in all three seeds (median `3.282`), but that late denominator is small and seed-sensitive once the sensitive population is rare, so it is evidence of a sustained late hazard rather than a clean whole-run pass.
- Raising producer source flux or feed makes producer killing/exclusion stronger, but the paired carriage-matched controls leave the valid unjammed regime. At `cfeed=6e-3`, the producer reaches whole-run `kill/net=1.105`, tail `+2.142 dec`, and only 2 final sensitive cells in seed `20261201`, but its kill-null control hits `dysbiosis_guard` at 23.58 h/10,917 agents; that pair is invalid as clean chemostat evidence.
- The positive clean corner is mechanism-specific, not generic lysis/carriage noise: increasing cobalamin-equivalent BtuB competition from `[B12]eff=1 pM` to `3 nM` leaves lysis nearly unchanged (median 160 vs 158) but reduces median kills 995 to 98, whole-run `kill/net` 0.938 to 0.037, and paired tail exclusion `+1.116` to `+0.028 dec`.

Inferred:

- Well-mixed chemostat exclusion is real in the model, but only in a narrow low-feed, legacy-SOS, weak-corrinoid-competition regime. Pushing feed or founder flux toward the regime that clearly crosses `kill/net >= 1` also pushes the control population toward the dysbiosis-density boundary.
- A Batch mechanism map would therefore mostly map investigator parameter choices (SOS delay/gating, corrinoid competition, and what density/horizon counts as valid chemostat physics), not a robust model-intrinsic exclusion regime.

Hypothesis, not established:

- A narrow feed between `5e-3` and `6e-3 mol/m^3` might cross whole-run `kill/net=1` while staying below the guard in some seeds. This was not pursued because the diagnostic was bounded and because seed `20261201` already shows that `6e-3` is not robustly unjammed.

## Low-iron Fur-derepression control

Measured dose response (12 h chemostat, seed `20261201`, ColB producer; division rate is type-1 divisions/producer-hour):

| iron mol/m^3 | FepA/CirA | type-1 div/producer-h | type-1 divisions | phage | lyses | kills | final agents |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-8 | 5.000 | 0.000 | 0 | 0 | 0 | 0 | 2 |
| 1e-7 | 5.000 | 0.000 | 0 | 0 | 0 | 0 | 2 |
| 1e-6 | 5.000 | 0.000 | 0 | 0 | 0 | 0 | 2 |
| 1e-5 | 5.000 | 0.120 | 23 | 0 | 0 | 0 | 7 |
| 2e-5 | 4.370 | 0.274 | 101 | 0 | 0 | 0 | 44 |
| 3e-5 | 3.555 | 0.350 | 180 | 0 | 0 | 0 | 87 |
| 4e-5 | 3.041 | 0.409 | 216 | 0 | 0 | 0 | 150 |
| 5e-5 | 2.706 | 0.478 | 421 | 2 | 2 | 1 | 275 |
| 7.5e-5 | 2.241 | 0.532 | 786 | 1 | 1 | 0 | 629 |
| 1e-4 | 1.959 | 0.570 | 1443 | 1 | 1 | 0 | 1046 |

Validation of the selected operating point, `5e-5 mol/m^3`, used three seeds (`20261201..20261203`) and all five required control arms at `cfeed=5e-3`, `[B12]eff=1 pM`, and `nutrient_hetero60` SOS. All 15 arms reached the 12 h horizon. Median divisions remained hundreds per type, and FepA/CirA were reproducibly derepressed:

| treatment | median type-1 divisions | median type-2 divisions | total phage | total lyses | total colicin kills | median FepA/CirA |
|---|---:|---:|---:|---:|---:|---:|
| ColIa producer | 417 | 509 | 1 | 1 | 2 | 2.707 |
| ColIa kill-null | 411 | 513 | 1 | 1 | 0 | 2.707 |
| ColB producer | 421 | 537 | 2 | 2 | 1 | 2.707 |
| ColB kill-null | 411 | 513 | 1 | 1 | 0 | 2.707 |
| null | 362 | 444 | 0 | 0 | 0 | 2.711 |

Readout:

- **Measured:** iron `1e-8` remains invalid: zero divisions, lyses, and kills despite cap-level receptor expression.
- **Measured:** `5e-5` preserves 84% of the normal-iron type-1 division rate (0.478 vs 0.570 per producer-hour) while increasing FepA/CirA from 1.959 to 2.706. This is substantial derepression, but not near-cap derepression; the ladder shows the intrinsic growth/Fur tradeoff. If cap-like expression were required, no growth-permissive operating point was found.
- **Measured:** both ColIa and ColB producer arms exercised receptor-mediated killing in the induced seed (ColIa 2 kills/1 lysis; ColB 1 kill/2 lyses), while all kill-null and null arms had zero kills. Thus the preset exercises killing physiology rather than starvation.
- **Measured:** induction is sparse at this scale: two of three producer seeds had zero phage inductions for both ColIa and ColB. The preset is valid as a physiological control but is not a high-power positive control.
- **Action:** `LOW_IRON` in `prepare_workstream2.py` is updated from `1e-8` to `5e-5 mol/m^3`, with a regression test.

## Clean unjammed boundary probe

Primary corner: `cfeed=5e-3 mol/m^3`, 24 h chemostat, `60 founders/type`, legacy SOS, `[B12]eff=1 pM`, three paired seeds. All six arms reached `horizon_reached`; none hit `dysbiosis_guard`.

| seed | producer kills/lyses | whole-run kill/net | late kill/net | paired tail dec | paired final raw dec | paired slope dec/h |
|---|---:|---:|---:|---:|---:|---:|
| 20261201 | 995/160 | 0.938 | 3.282 | +1.116 | +1.349 | +0.286 |
| 20261202 | 493/195 | 0.974 | 10.000 | +1.765 | +1.908 | +0.217 |
| 20261203 | 1032/124 | 0.802 | 1.314 | +0.946 | +1.011 | +0.141 |
| median | 995/160 | 0.938 | 3.282 | +1.116 | +1.349 | +0.217 |

The aggregate whole-run kill/net across the three producer arms is 0.883. The conservative whole-run ratio therefore remains just below 1, while the late-time sustained ratio is above 1 in every seed and the paired exclusion contrast is >=0.946 dec in every seed.

Settled context from PR #522 at the same physics, feed, horizon, founder count, and `[B12]eff`: `nutrient_hetero60` had median whole-run kill/net 0.411 (aggregate 0.432), paired tail +0.360 dec, and paired slope +0.046 dec/h across five clean seed pairs. Thus SOS timing/gating is the largest measured configuration difference associated with the new positive corner.

## Density/guard boundary

High founder flux or increased feed is not a robust clean unjammed regime at the tested corners:

| corner | arm | termination | time h | final/halt agents | arm raw ratio | kills | whole-run kill/net |
|---|---|---|---:|---:|---:|---:|---:|
| cfeed=7.5e-3, f600, legacy, 1 pM | kill-null | dysbiosis_guard | 9.83 | 10402 | -0.021 | 0 | 0 |
| cfeed=7.5e-3, f600, legacy, 1 pM | producer | stop_requested scout | 9.47 | 5726 | +1.802 | 1597 | 1.446 |
| cfeed=5e-3, f600, legacy, 1 pM | kill-null | dysbiosis_guard | 18.00 | 10824 | +0.088 | 0 | 0 |
| cfeed=5e-3, f600, legacy, 1 pM | producer | stop_requested scout | 17.78 | 5646 | +3.052 | 1126 | 2.021 |
| cfeed=6e-3, f60, legacy, 1 pM | kill-null | dysbiosis_guard | 23.58 | 10917 | -0.246 | 0 | 0 |
| cfeed=6e-3, f60, legacy, 1 pM | producer | horizon_reached scout | 24.00 | 6780 | +3.530 | 1144 | 1.105 |

These producer scouts demonstrate that the killing mechanism can be very strong at higher producer density/feed, but they are not clean paired corners because the carriage-matched controls leave the valid chemostat density regime. They are not counted as Go evidence. The c6 producer's final raw ratio is also a small-number statistic (2 final sensitive cells), even though its tail median is +2.142 dec before that final endpoint.

## B12-shielding mechanism control

`[B12]eff=3 nM` at the otherwise positive clean corner (`cfeed=5e-3`, f60, legacy SOS) was replicated in three paired seeds. All six arms reached `horizon_reached`.

| [B12]eff | clean pairs | median producer kills/lyses | median whole-run kill/net | median late kill/net | median paired tail dec | median paired final raw dec | median paired slope dec/h |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 pM | 3/3 | 995/160 | 0.938 | 3.282 | +1.116 | +1.349 | +0.217 |
| 3 nM | 3/3 | 98/158 | 0.037 | 0.075 | +0.028 | +0.071 | +0.029 |

**Measured:** BtuB-corrinoid competition attenuates killing by about 10x, whole-run kill/net by about 25x, and paired tail exclusion by about 40x while barely changing SOS lysis. Residual kills at 3 nM do not produce exclusion because they are far below sensitive net replacement. This is strong evidence that the positive 1 pM corner is receptor-competition dependent.

## Go / Pivot readout

**Decision: Pivot / investigator decision. No AWS Batch mechanism-mapping grid is warranted under the strict criteria.**

The strict factual answer is mixed but decisive for planning:

1. **Strong exclusion:** yes, in a clean unjammed corner (`cfeed=5e-3`, f60, legacy SOS, `[B12]eff=1 pM`), replicated 3/3 at >=0.946 paired tail dec and median +1.116 dec.
2. **Whole-run `kill/net >= 1`:** no valid clean corner crosses it. The best clean corner is median 0.938 / aggregate 0.883. Corners that do cross it in the producer arm are paired with kill-null controls that hit `dysbiosis_guard`.
3. **Late sustained `kill/net >= 1`:** yes at the clean c5 corner (median 3.282), but this is a different, less conservative estimator with a small denominator and rare-sensitive noise.
4. **Mechanism specificity:** yes; the effect collapses under 3 nM effective corrinoid competition and is much weaker under nutrient-gated SOS in the settled prior rows.

Before buying a Batch sweep, the investigator must decide which of these is the intended model/parameter regime:

- whether late-window quasi-steady `kill/net` is an acceptable criterion even though whole-run `kill/net` remains below 1;
- whether legacy SOS timing rather than nutrient-gated `nutrient_hetero60` is the intended biological model;
- whether `[B12]eff=1 pM` rather than `3 nM` is the intended mucosal corrinoid-competition regime;
- whether near-guard/high-density operation is scientifically valid, or whether the domain/feed/dilution model must be changed before interpreting those stronger regimes.

If the investigator explicitly accepts the late-window criterion and the low-corrinoid/legacy-SOS parameter regime, the smallest defensible next measurement is a specificity canary, not a broad mechanism map: two cells (`[B12]eff=1 pM` and `3 nM`) at `cfeed=5e-3`, f60, legacy SOS, producer vs kill-null, 20 paired seeds per cell, 24 h (80 runs total). Stop after that canary and re-decide; do not expand directly to a mechanism-mapping sweep.

## Validation and provenance

- Python tests: `364 passed, 4 deselected` for `cd python && pytest tests/ -q -m "not integration"`.
- Ruff: `uvx --from ruff==0.16.0 ruff check .` passed in `python/` (the CI-pinned version). Focused Ruff also passed for the modified experiment/test files.
- New simulation rows: 50 summarized arms in the per-arm CSV; 44 `horizon_reached`, 3 `dysbiosis_guard`, 3 deliberate `stop_requested` scouts.
- Binary/provenance SHA for all summarized rows: `1bb5174c5ab2719ca76e6d58e8bcf222d08a50ce`; dirty-SHA count 0.
- AWS Batch submissions: 0.
