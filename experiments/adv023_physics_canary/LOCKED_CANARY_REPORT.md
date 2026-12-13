# ADV-023 locked-physics operating-point diagnosis and bounded canary

## Verdict before the replacement canary

**Re-anchoring is warranted as an experiment-only operating-point correction, not as a claim that the corrected yield changes the physical carbon supply.** The inherited vivo Robin transfer coefficient and Workstream-2A chemostat feed were selected while the engine implicitly used `yield_carbon = 0.5 mol hexose/kg wet`. Locked physics uses `3.18`, a `6.36x` larger carbon cost per unit wet biomass. Because the vivo transfer coefficient was explicitly chosen as an operational density-ladder setting rather than an independently measured mucosal carbon permeability, keeping it fixed changes the ecological operating point rather than revealing an independently anchored physiological one.

The bounded canary therefore tests both operating points at a matched 24 h horizon:

| family | unadjusted inherited point | re-anchored point | seeds / arms |
|---|---:|---:|---|
| vivo prophage | `carbon.epithelial_transfer_coeff = 1.3445e-7 m/s` | `8.55102e-7 m/s` (`6.36x`) | 5 seeds x null/cole2/cole2_kill_null x both points = 30 |
| vitro prophage | `carbon.boundary_conc = 1.0e-2 mol/m^3` | `6.36e-2 mol/m^3` | 10 seeds x null/cole2/cole2_kill_null x both points = 60 |
| WS2A `vitro_chemostat` | `carbon.boundary_conc = 5.0e-3 mol/m^3` | `3.18e-2 mol/m^3` | 10 seeds x producer/kill_null/null x both points = 60 |

This is bounded at 150 jobs and is not authorization for any full campaign or replacement array.

## Mechanistic trace from the already committed pre/locked measurements

### Vivo prophage, same murine-monoxenic seed set and 10-day horizon

Measured, from `experiments/prophage_biocontainment/vivo_verification_snapshot/` and `experiments/adv023_adv026/PROPHAGE_LOCKED_BRIDGE.csv` (medians across the five matched cole2 seeds):

| quantity | pre-lock `yield=0.5` | locked `yield=3.18` | pre/locked |
|---|---:|---:|---:|
| final `n_total` | 7169 | 194 | 36.21x |
| cumulative divisions | 40293 | 6722 | 5.98x |
| lysis mortality | 9447 | 387 | 22.88x |
| prophage bacterium-seconds | 2.984e9 | 1.672e8 | 17.31x |
| raw prophage inductions | 5965 | 298 | 18.35x |
| inducible rate / bacterium-day | 0.1768 | 0.1693 | 1.04x |

The decisive comparison is the last two rows. Raw induction counts fell about `18.4x`, but population exposure (`prophage_bacterium_seconds`) fell about `17.3x`; the per-bacterium-day induction hazard changed only about `4%`. Thus the measured collapse in raw inductions is primarily a population/exposure collapse, not a collapse in per-lysogen induction propensity.

Measured carbon-cost arithmetic directly explains the division shift: locking `yield_carbon` from `0.5` to `3.18` multiplies substrate required per unit wet biomass by `6.36x`; measured cumulative divisions fell by `5.98x`. The larger final-population and lysis reductions are nonlinear consequences of lower steady-state biomass, turnover, and fewer producer/lysogen lineages exposed over the horizon.

### Workstream 2A, matched 24 h `vitro_chemostat`

Measured distribution medians from `experiments/spec14_sec8/WORKSTREAM2A_CONFIRMATION_PER_ARM.csv` and `experiments/adv023_adv026/WS2A24_LOCKED_BRIDGE.csv`; unlike vivo, the pre and locked seed windows differ, so these are distributional rather than paired-seed ratios. For the eff1pM null rows:

| quantity | pre-lock | locked | pre/locked |
|---|---:|---:|---:|
| final total agents | 5539 | 1658 | 3.34x |
| cumulative divisions | 19774 | 7685 | 2.57x |
| final mean carbon | 0.003594 mol/m^3 | 0.003190 mol/m^3 | 1.126x |
| mean type-1 growth rate | 1.585e-4 /s | 1.440e-4 /s | 1.101x |
| implied type-1 doubling time | 1.214 h | 1.337 h | 0.908x |

The same direction holds in the producer rows: at eff1pM, final agents fell from 2661 to 1222 and divisions from 12172 to 6703.5; at eff1pM nutrient-hetero60, final agents fell from 3864.5 to 1506 and divisions from 16541.5 to 7091.5. Final mean carbon is lower under locked yield because the smaller standing population equilibrates at a different drawdown point, but the dominant shift is not complete carbon exhaustion: it is reduced biomass productivity per unit delivered carbon and a slower realized growth/turnover state.

## Interpretation

- **Measured:** locked yield reduces division throughput and population exposure; vivo raw induction counts collapse in proportion to bacterium-seconds, while the normalized induction hazard is nearly unchanged.
- **Measured:** WS2A cell density, divisions, growth rate, lysis counts, and effect sizes shift downward at the inherited feed.
- **Inferred:** the inherited carbon operating points are not physiological anchors independent of the yield correction. The vivo coefficient in particular was a numerically selected density-ladder value; it must either be re-anchored or the locked-yield low-density state must be accepted as the new operating point.
- **Hypothesis:** re-anchoring feed/transfer by the `6.36x` yield-cost ratio should restore much of the division throughput and exposure, but nonlinear turnover, dilution, lysis, and nutrient-drawdown feedbacks mean it is not expected to reproduce the legacy operating point exactly.

## Canary status

`prepare_locked_canary.py` generates the bounded package and pins all locked physics keys explicitly in every input JSON. For the vivo rows the generator also removes the inherited monoxenic-template `oxygen.vbf_sink = 0.0` override when the named healthy Robin preset is pinned; otherwise alphabetically serialized JSON would silently disable the very mucosal oxygen sink under test.

Batch execution is bounded exactly as specified. The campaign queue was first repointed exclusively to `gutibm-gpu-campaign-spot-g52`, a Spot compute environment admitting only `g5.2xlarge` with `maxvCpus = 16`. The two-job packing smoke passed: Batch array `6f9d16fa-45bd-48bf-929a-6a3993074c81` children `:0` and `:1` both ran on `g5.2xlarge`, succeeded in one attempt, had container wall times of 6.987 s and 6.978 s, and overlapped for 1.025 s. Full evidence is in `BATCH_PACKING_SMOKE.json`.

The bounded locked-physics canary was then submitted as exactly one 150-child array, `832fe9d8-9cf0-40f1-b467-7fba132bc130`, using image digest `sha256:dd0b0e80dc6a9c4db761ead0ea5eb2316e7e634da4321fd5cc59ce403502252c` built from merged-main execution SHA `984e762676f540c51dc465c68fefb8ad23754832`. No full campaign or multi-thousand-arm replacement array was launched. Post-run measurements are pending completion of that bounded array.
