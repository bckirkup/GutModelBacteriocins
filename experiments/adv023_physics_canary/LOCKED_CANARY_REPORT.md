# ADV-023 locked-physics operating-point diagnosis and bounded canary

## Final verdict

**Vivo re-anchoring is warranted as an experiment-only operating-point correction; simple linear `6.36x` re-anchoring is not viable for the tested in-vitro boundary-fed patch or WS2A chemostat.** The inherited vivo Robin transfer coefficient and WS2A/vitro feed settings were selected while the engine implicitly used `yield_carbon = 0.5 mol hexose/kg wet`. Locked physics uses `3.18`, a `6.36x` larger carbon cost per unit wet biomass. The bounded canary measured that scaling the vivo Robin transfer coefficient by that ratio restores much of the lost mucosal density/division throughput while leaving normalized prophage induction hazard nearly unchanged. In contrast, the same linear feed scaling drives both in-vitro geometries into the physical crowding guard well before the matched 24 h horizon, so it cannot define a valid matched-horizon operating point there.

This is a bounded operating-point canary only. It is not evidence for launching a full campaign, and no full campaign or replacement array was launched.

## Bounded execution provenance

- Batch array: `832fe9d8-9cf0-40f1-b467-7fba132bc130`, exactly 150 children; final status 150 `SUCCEEDED`, 0 `FAILED`.
- Shape: 30 vivo prophage jobs (5 seeds x null/cole2/cole2_kill_null x 2 operating points), 60 vitro prophage jobs (10 seeds x 3 arms x 2 points), and 60 WS2A `vitro_chemostat` jobs (10 seeds x producer/kill_null/null x 2 points).
- Matched horizon: 86400 s (24 h). Runs reaching `dysbiosis_guard` earlier are censored from matched-horizon medians.
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:dd0b0e80dc6a9c4db761ead0ea5eb2316e7e634da4321fd5cc59ce403502252c`.
- Execution source SHA: `984e762676f540c51dc465c68fefb8ad23754832`. The post-PR-#538 C++ delta in that merged-main SHA is the CirA coefficient dispatch for ColIa/MccV exposure; these canary arms use ColE2/BtuB or no colicin and do not exercise that CirA path.
- First output inspection confirmed `git_sha=984e762...`, `termination_time=86400 s`, `termination_cause=horizon_reached`, `gpu_compiled=1`, and `chemistry_placement=device_delivery`.
- Queue packing proof is in `BATCH_PACKING_SMOKE.json`: two 8-vCPU/1-GPU jobs both ran on `g5.2xlarge` inside the 16-vCPU quota and overlapped.
- Raw HDF5 files are not committed. Committed analysis artifacts are `LOCKED_CANARY_SUMMARY.csv`, `LOCKED_CANARY_ANALYSIS.json`, `LOCKED_CANARY_RESULTS.md`, and `LOCKED_CANARY_WS2A_UNADJUSTED_PAIRED_CONTRASTS.csv`.

## Prior mechanistic trace

Measured, from the already committed pre/locked vivo rows (medians across the five matched cole2 seeds):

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

## Canary measurements

### Vivo prophage: re-anchoring is viable and restorative

All 30 vivo jobs reached the matched 24 h horizon; none was censored. Medians across 5 seeds:

| arm | point | final `n_total` | divisions | prophage bacterium-s | raw inductions | inducible hazard / bacterium-day |
|---|---|---:|---:|---:|---:|---:|
| null | unadjusted | 211 | 677 | 1.8145e7 | 24 | 0.16311 |
| null | reanchored | 607 | 3165 | 4.8944e7 | 74 | 0.15801 |
| cole2 | unadjusted | 211 | 684 | 1.8176e7 | 25 | 0.16748 |
| cole2 | reanchored | 599 | 3078 | 4.5029e7 | 80 | 0.17636 |
| cole2 kill-null | unadjusted | 208 | 673 | 1.8055e7 | 21 | 0.13719 |
| cole2 kill-null | reanchored | 644 | 3198 | 4.9530e7 | 75 | 0.15888 |

Reanchored/unadjusted median ratios across the three arms:

| quantity | ratio range |
|---|---:|
| final `n_total` | 2.84-3.10x |
| divisions | 4.50-4.75x |
| prophage bacterium-seconds | 2.48-2.74x |
| raw inductions | 3.08-3.57x |
| inducible hazard / bacterium-day | 0.969-1.16x |

**Interpretation:** measured vivo re-anchoring restores substantial division throughput and population exposure but does not change the normalized induction hazard materially. This supports the exposure mechanism and justifies using the re-anchored vivo Robin coefficient when the intended experiment is the legacy operational density regime. It does not prove that `8.55102e-7 m/s` is an independently measured physiological mucosal permeability.

### Vitro prophage: linear re-anchoring is not a valid 24 h operating point

All 60 vitro jobs completed successfully in Batch, but matched-horizon completeness differs sharply:

| point | horizon-reached | dysbiosis guard | median termination | median divisions | median final `n_total` |
|---|---:|---:|---:|---:|---:|
| unadjusted | 12/30 | 18/30 | 22.58 h | 42432 | 10281 |
| reanchored | 0/30 | 30/30 | 7.67 h | 26381.5 | 12880.5 |

Every reanchored vitro run hit `dysbiosis_guard` between 7.00 h and 9.17 h (25200-33000 s), so all reanchored vitro effect-size rows are censored at the matched 24 h horizon. The unadjusted null also mostly jams; unadjusted lysis-active arms are the only rows that often reach 24 h.

**Interpretation:** the linearly re-anchored feed is ecologically invalid in this closed boundary-fed patch because it drives the population into the physical crowding guard. A 24 h in-vitro effect-size comparison does not exist at that operating point. Any future vitro re-anchoring must target a density/flux operating point explicitly, perhaps with an intermediate feed or altered geometry/dilution, rather than applying the full `6.36x` carbon-cost ratio mechanically.

### WS2A chemostat: unadjusted locked point is feasible; linear re-anchoring is not

All 30 unadjusted WS2A jobs reached 24 h. All 30 reanchored WS2A jobs hit `dysbiosis_guard` before 24 h, at median 9.58 h and range 8.42-14.08 h (30300-50700 s). Therefore no reanchored WS2A matched-horizon effect size exists.

For the unadjusted locked point, paired within-seed producer-minus-kill-null tail separation at eff1pM/`nutrient_hetero60` was:

| statistic | value |
|---|---:|
| paired seeds | 10 |
| median | +0.3047 dec |
| range | -0.3361 to +0.4153 dec |
| positive seeds | 8/10 |

The corresponding medians of the underlying tail log10 producer/sensitive ratios were producer +0.3097, kill-null -0.0047, and null -0.2015. Median divisions were producer 8547, kill-null 8777.5, and null 9150.

**Interpretation:** the earlier locked-bridge median of -0.043 dec for eff1pM/`nutrient_hetero60` was measured on seeds 20261211-20261220, while this canary used seeds 20261201-20261210. The new +0.3047 dec median shows that the sign/magnitude is highly seed-window-dependent at the same unadjusted locked-feed operating point; it should not be treated as a stable locked-physics inversion without paired-seed replication. Since linear re-anchoring jams the chemostat before 24 h, the unadjusted inherited feed is currently the only valid matched-horizon WS2A operating point tested here.

## Operating-point decision

- **Vivo prophage:** use the re-anchored Robin transfer coefficient when the scientific target is the legacy mucosal density/division regime, while labeling it an operational re-anchor rather than independent physiology.
- **Vitro prophage:** do not use the full linearly re-anchored feed for a 24 h matched-horizon campaign under the current geometry. Either retain the unadjusted feed and accept the locked-yield low-throughput state or design an intermediate, density-targeted feed point.
- **WS2A:** retain the unadjusted `5.0e-3 mol/m^3` feed for matched 24 h work unless a future density-targeted re-anchor is validated. Treat prior sign flips as unstable until replicated in paired seed windows.
- **Next decision, not executed here:** if investigators want a re-anchored in-vitro/WS2A state, choose an intermediate feed or co-vary dilution/geometry and run another explicitly authorized bounded canary. No such array was launched here.

## Configuration pinning and oxygen audit status

`prepare_locked_canary.py` generated exactly 150 inputs. Every generated JSON explicitly pins `metabolism.yield_carbon=3.18`, `metabolism.acid_inhibition_enabled=false`, `metabolism.acid_inhibition_Ki=2.0`, `layer3.reattach_p0=5e-4`, `layer2.bloom_factor=100`, and `oxygen.preset`. For vivo rows the generator removes the inherited monoxenic-template `oxygen.vbf_sink = 0.0` override when `tissue_robin_healthy` is pinned; otherwise alphabetically serialized JSON would silently disable the oxygen sink under test.

The independent dynamic oxygen audit remains `PASS`: attenuation length 144.9 um, 0.822 mmHg at 200 um, 0.204 mmHg at 500 um, and 4.427 mmHg patch mean. See `OXYGEN_PRESET_AUDIT.md` and `OXYGEN_PRESET_AUDIT.json`.
