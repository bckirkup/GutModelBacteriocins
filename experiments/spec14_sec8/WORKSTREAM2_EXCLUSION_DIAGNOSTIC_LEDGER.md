# Workstream 2 unjammed-regime diagnostic ledger

Status: COMPLETE local diagnostic. No AWS Batch job was submitted, no shipped C++ default was changed, and the tree was clean before the serial executable was built and before every simulation process was started.

Base commit: `b5624d578acd6bf3e069ad285530eeab8e1808ed`. All included HDF5 rows report that exact non-dirty `git_sha`. Raw HDF5 remains local-only; this directory commits only this ledger, the per-arm CSV, and provenance JSON.

## Verdict

**Measured: no tested corner approaches competitive exclusion.** The Spec 14 6 h target is +2 dec, or +0.333 dec/h. The strongest paired, time-aligned effect measured here is **+0.520 dec** tail separation and **+0.101 dec/h** at the unshielded ColE2/cfeed=1e-2 corner, but that corner reaches the dysbiosis guard before a full 24 h readout. In the clean full-24 h cfeed=5e-3 corner, the paired contrast is **+0.360 dec** and **+0.046 dec/h** over n=5 seed pairs. Thus longer time helps, but no genuinely unjammed full-horizon corner produces strong exclusion.

**Measured: the adjusted canary's 248 kills were not a large rate budget.** 248 kills over 20 arms is only 12.4 kills/arm; the local matched 5-seed reproduction has median 13 kills/arm. In that shielded nutrient-gated corner the aggregate colicin mortality hazard is **0.012 per sensitive-hour**, while type-2 birth throughput is **0.911 per sensitive-hour** and chemostat dilution is 0.4 per hour. Killing is therefore only **0.02×** the sensitive net-growth margin (`birth - dilution`). Receptor killing occurred, but it was far too sparse relative to replacement growth to move the ratio.

## Paired 6 h diagnostic matrix

All rows use five paired seeds (`20261201..20261205`), cfeed `1e-2 mol/m^3`, and the existing Workstream 2 surfaces. Counts are medians per producer arm; rate ratios are aggregate totals across the five producer arms. `kill/net` is `(colicin kills / sensitive-hour) / (type-2 divisions / sensitive-hour - 0.4/h dilution)`.

| corner | lyses | kills | kills/lysis | lysis/producer-h | kill/net | producer-kill_null tail dec | slope dec/h |
|---|---:|---:|---:|---:|---:|---:|---:|
| ColE2 3 nM, nutrient_hetero60, cfeed 1e-2 | 6 | 13 | 2.15 | 0.0060 | 0.02 | +0.0092 | +0.0078 |
| ColE2 1 pM, nutrient_hetero60, cfeed 1e-2 | 4 | 36 | 7.56 | 0.0042 | 0.07 | +0.0644 | +0.0060 |
| ColE2 1 pM, legacy SOS, cfeed 1e-2 | 13 | 99 | 6.30 | 0.0135 | 0.19 | +0.1159 | +0.0600 |
| ColE2 1 pM, sync60, cfeed 1e-2 | 116 | 9 | 0.08 | 0.9296 | 0.18 | +0.0000 | +0.0000 |

Readout:

- **BtuB shielding is contributory, not primary.** Removing shielding raises aggregate kills/lysis from 2.15 to 7.56 and kill/net from 0.02 to 0.07, but the tail contrast rises only from +0.0092 to +0.0644 dec.
- **Nutrient-gated SOS timing is a major 6 h throttle.** Aggregate lysis/producer-hour is 0.0042 under `nutrient_hetero60` versus 0.0135 under legacy SOS, about a 3.2x reduction. Legacy gives the best 6 h contrast but still only +0.116 tail dec and +0.060 dec/h.
- **sync60 is not a viable positive regime.** Division-synchronized induction produces a lysis avalanche (median 116 lyses), only 9 median kills, and producer extinction in every producer arm; the apparent ratio rows are post-extinction artifacts rather than exclusion selection. Ten sync60 arms were manually stopped after producer extinction rather than consuming the post-extinction tail, so that cell is a negative/degenerate control rather than a complete-horizon exclusion test.
- **The specified low-iron non-BtuB control is invalid as configured.** ColB/ColIa producers show Fur-derepressed receptor expression at the cap (median FepA 5.0), but across ten producer arms there are 0 kills, 0 lyses, and 0 total divisions at iron `1e-8 mol/m^3`. The growth-coupled PHAGE induction path is never exercised; this tests iron starvation, not non-BtuB colicin potency.

## Extended chemostat horizon

Long-horizon contrasts below are strictly time-aligned to the common producer/kill_null endpoint because the high-density arms terminate at different times.

| corner | paired n | common end h | lyses | kills | kills/lysis | kill/net | aligned tail dec | aligned slope dec/h | producer+kill_null terminations |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| ColE2 1 pM, nutrient_hetero60, cfeed 1e-2 | 5 | 12.83 | 118 | 3714 | 33.44 | 0.72 | +0.520 | +0.101 | dysbiosis_guard 9, stop_requested 1 |
| ColE2 1 pM, nutrient_hetero60, cfeed 5e-3 | 5 | 24.00 | 42 | 885 | 22.14 | 0.43 | +0.360 | +0.046 | horizon_reached 10 |

Readout:

- At cfeed=1e-2, the five aligned seed pairs are all positive, with median **+0.520 dec** and median slope **+0.101 dec/h** at 12.7-14.1 h. This exceeds the +0.083 dec/h average needed for +2 dec over 24 h but remains far below the original +0.333 dec/h, 6 h criterion. It is not a clean full-horizon unjammed regime: 14/15 arms in the full producer/kill_null/null set hit `dysbiosis_guard` at 12.25-15.17 h, and one producer was manually stopped after its paired control ended.
- At cfeed=5e-3, the completed seed matrix provides a genuine horizon readout without the guard. The effect develops mostly after ~15 h. All five pairs are positive, with aligned tail range +0.233..+0.428 dec, but this remains only partial exclusion over 24 h.
- In the final 2 h, median colicin mortality hazard is 0.474 per sensitive-hour at cfeed=1e-2 versus 0.132 at cfeed=5e-3, against type-2 birth rates of 0.751 and 0.605 per sensitive-hour. Thus the high-density corner transiently crosses the `birth - dilution` replacement margin only immediately before the guard; the clean low-feed corner does not sustain that regime.
- Aggregate lysis/producer-hour remains the same order between the two long corners (0.0031 vs 0.0024). What changes is producer abundance/exposure duration: producer-hours are about 2.1x higher at cfeed=1e-2, and kills/lysis rise from 22.1 to 33.4. This supports a density-dependent source-flux/exposure bottleneck rather than a change in per-producer induction probability.

## Rate-budget diagnosis

Measured rates, aggregated over producer arms:

| corner | type-2 birth/sensitive-h | dilution/h | net growth/h | colicin kill/sensitive-h | kill/net |
|---|---:|---:|---:|---:|---:|
| 6 h, 3 nM nutrient | 0.911 | 0.4 | 0.511 | 0.012 | 0.02 |
| 6 h, 1 pM nutrient | 0.903 | 0.4 | 0.503 | 0.033 | 0.07 |
| 6 h, 1 pM legacy | 0.900 | 0.4 | 0.500 | 0.093 | 0.19 |
| long, cfeed 1e-2 pre-guard | 0.754 | 0.4 | 0.354 | 0.255 | 0.72 |
| long, cfeed 5e-3 full 24 h | 0.567 | 0.4 | 0.167 | 0.072 | 0.43 |

A simple hazard conversion is `H / ln(10)` dec/h for sustained kill hazard `H` per sensitive-hour: the original +0.333 dec/h criterion corresponds to 0.767 kills per sensitive-hour, while +2 dec averaged over 24 h corresponds to 0.191. Compensatory division means this conversion is a scale estimate rather than an exact selector, but it shows why the measured 6 h hazards of 0.012-0.093 per sensitive-hour cannot exclude.

Interpretation, separated by evidence class:

- **Measured:** kill/net increases monotonically with the strength of exclusion across these corners: about 0.02 for the adjusted canary reproduction, 0.07 for unshielded nutrient-gated 6 h, 0.19 for legacy 6 h, 0.43-0.72 for the 24 h corners. No corner sustains a whole-run kill/net above 1; the high-density corner crosses that marginal rate only in its terminal pre-guard window.
- **Measured:** burst-toxin washout is not the bottleneck in the current implementation. QSSA burst sources use the plasmid protease decay but do not receive the chemostat/`protease.dilution_rate` decay term that continuous microcin sources receive.
- **Measured:** lysis sacrifice is not the primary long-horizon bottleneck. Aggregate kills/lysis is 22-33 in the long corners, far above the previously bracketed break-even range, yet exclusion is still partial.
- **Measured:** carriage cost is controlled by the kill_null contrast and is small relative to the high-density selection signal (median aligned kill_null-null final difference about -0.016 dec at cfeed=1e-2). It is not the primary reason the producer-kill_null benefit is weak.
- **Measured:** spatial segregation is real but not sufficient as the primary explanation. Final same-type nearest-neighbor fractions are ~1.0, yet the low-feed 24 h producer still records hundreds of kills while the final sensitive-within-5-µm-of-producer fraction is only 0.05. ColE2 is nearly unretarded and diffuses beyond microcolony interfaces.
- **Inferred:** the controlling bottleneck is insufficient sustained colicin mortality hazard relative to sensitive replacement (`birth - dilution`). Nutrient-gated SOS sparsity sets source frequency; corrinoid shielding reduces per-burst potency; low producer abundance early in the chemostat further limits total source flux. Longer time and higher density help by accumulating producer-hours, but the tested clean corner still does not cross the exclusion threshold.

## Batch-axis recommendation

**Do not design or submit the first AWS Batch campaign as a broad exclusion sweep on the current evidence: there is no validated positive exclusion corner.** If Batch is used, it should be a mechanism-mapping campaign whose primary design criterion is whether `kill/net` approaches or exceeds 1 while remaining unjammed.

Recommended axes, in priority order:

1. **Density/cfeed x horizon:** include cfeed `5e-3`, an intermediate untested value such as `7.5e-3`, and `1e-2 mol/m^3`, at 24 h and optionally 48 h. Treat `dysbiosis_guard` as a failed clean-horizon readout, not as biological exclusion.
2. **Producer source flux / founder count:** sweep founder count or initial producer frequency (for example 60 vs 300 vs 600 per type) because total lysis flux scales with producer-hours and the early chemostat is source-limited.
3. **SOS timing/gating:** compare `nutrient_hetero60` with legacy/immediate and explicit delay/gating perturbations. The measured ~3x induction-frequency difference directly controls source frequency, so it is a higher-priority axis than additional broad shielding scans.
4. **BtuB shielding as a control axis, not the main sweep:** retain 1 pM and 3 nM `[B12]_eff`; unshielding increases potency but is insufficient for exclusion.
5. **Non-BtuB only after an iron dose-response:** do not use iron `1e-8 mol/m^3` as a positive control. First identify a growth-permissive iron concentration that still derepresses FepA/CirA, then test ColB/ColIa.
6. **Do not sweep toxin washout as an explanation for these runs** unless the burst-source model is changed: burst toxin dilution is currently absent, so the model already gives burst toxin a persistence best case.

Artifacts: `WORKSTREAM2_EXCLUSION_DIAGNOSTIC_SUMMARY.csv` and `WORKSTREAM2_EXCLUSION_DIAGNOSTIC_PROVENANCE.json`.
