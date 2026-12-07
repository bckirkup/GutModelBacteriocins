# Workstream 2 canary ledger

Status: COMPLETE local single-cell canary — measured readout below. No AWS Batch job was submitted.

Implementation measured by the local canary executable: `b80c5487565e531e2caa2453802d9e0580280af5` (verified from `/run_provenance/git_sha`; subsequent PR commits alter canary/analyzer robustness, CUDA receptor parity, tests, and quality-gate refactors, not the measured serial CPU mechanism).

Canonical lightweight artifacts:
- `experiments/spec14_sec8/WORKSTREAM2_CANARY_SUMMARY.csv` — one row per arm, 60 rows.
- `experiments/spec14_sec8/WORKSTREAM2_CANARY_PROVENANCE.json` — cell parameters, completion provenance, aggregate contrasts, and event totals.
- Raw HDF5 remains local-only under `/tmp/ws2canary` and is not a campaign artifact.

## Canary cell

- assay `vitro_chemostat`, dilution `0.4 h^-1`, carbon boundary `5e-3 mol/m^3`
- SOS preset `nutrient_hetero60` (60 min mean delay, CV 0.5, growth gate exponent 1)
- carriage cost `0.003` per BI locus
- bulk corrinoid `44.3e-6 mol/m^3`, free fraction `0.1`, target effective `[B12]_eff = 10e-6 mol/m^3`, derived analog Kd ratio `0.443`
- normal iron, receptor Kd scale `1.0`; treatments `producer`, `kill_null`, `null`
- seeds `20261201..20261220` (20 seeds per treatment, 60 total arms)
- local serial executable `build-serial/gut_ibm`; output root `/tmp/ws2canary`

## Completion and density gate (measured)

- 60/60 arms reached `horizon_reached` after rerun of the one SIGINT-interrupted seed; no jamming or density-guard termination occurred.
- Median final total density was approximately `3.4e8–3.5e8 cells/mL` across treatments, about 29-fold below the `1e10 cells/mL` jamming guard.
- Median per-arm divisions were `627.0` null, `634.0` kill_null, and `635.5` producer; median dilution removals were `405.0`, `408.0`, and `408.5`, respectively. The chemostat pathway was therefore exercised rather than being a static dilute batch.

## Event exercise (measured totals over 20 seeds)

| treatment | receptor kills | lysis deaths | SOS inductions |
|---|---:|---:|---:|
| producer | 1 | 13 | 24 |
| kill_null | 0 | 20 | 30 |
| null | 0 | 0 | 0 |

Eight of 20 producer arms had nonzero BtuB-toxin maxima at summary times. The maximum sampled BtuB toxin concentration across all producer arms was `2.97 nM`; the per-arm median maximum was zero because most arms had no lysis pulse.

## Paired tail-ratio contrasts (measured; 20 complete seed triplets)

Tail statistic is the within-arm median `log10(producer-type/sensitive-type)` over the last valid samples. Contrasts are subtracted within seed.

| contrast | median dec | mean dec | range dec | sign distribution |
|---|---:|---:|---:|---|
| producer − kill_null | `0.0000` | `+0.0155` | `-0.0477 .. +0.1314` | 5 positive / 12 zero / 3 negative |
| producer − null | `-0.0353` | `-0.0540` | `-0.3286 .. +0.2006` | 8 positive / 12 negative |
| kill_null − null | `-0.0342` | `-0.0695` | `-0.3410 .. +0.2092` | 8 positive / 12 negative |

Paired late-slope producer − kill_null contrast: median `0.0000 dec/h`, mean `+0.0113 dec/h`. The +2.0 decade six-hour exclusion target corresponds to about `+0.333 dec/h`, so this cell is far below the exclusion gate.

## Interpretation

Measured:
- The unjammed chemostat assay itself works as an engineering substrate: it reached horizon in every seed, stayed far below jamming, and exercised balanced division/dilution.
- The nutrient-heterogeneous SOS pathway was exercised (nonzero inductions/lysis only in plasmid-carrying arms).
- At `[B12]_eff = 10 nM`, receptor-mediated ColE2 killing was nearly absent (1 kill in 20 producer seeds), and the median producer−kill_null toxin-benefit contrast was exactly zero.

Inferred:
- BtuB shielding plus sparse/transient toxin exposure is sufficient to prevent a measurable ColE2 exclusion benefit at this single speciation/SOS point.
- The negative kill_null−null median is consistent with a small carriage cost, but the wide paired range means the mean is outlier-sensitive; treat the exact cost magnitude as unresolved.

Hypothesis, not established:
- Lower effective free corrinoid, high-stress synchronous SOS induction, or low-iron non-BtuB ColIa/ColB controls may still carry exclusion. Those axes were generated and unit-tested but intentionally not exercised in this one-cell canary.
- This is not a route-dead claim for ColE2: only 8/20 producer arms had any sampled toxin pulse, so the canary does not prove the pathway fails across the speciation ladder.

Next decision: whether to run the full factorial AWS campaign as configured, or first adjust the canary cell density/SOS/speciation corner. Do not submit Batch without explicit sign-off.
