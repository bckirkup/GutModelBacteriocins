# Wave F1 CPU-Spot readout — launch `20261225T010733Z`
## Executive verdict
- **Batch execution:** 400/400 effective arms succeeded on `gutibm-cpu-spot` using the immutable digest-pinned image and `gutibm-stage0-cpu-5cef4d36:2`; zero wrong-job provenance mismatches.
- **Validated inferential population:** 340/340 non-Group-B arms pass conservation, continuity, metadata, and `termination_reason_code == 0` after the explicit user-approved `WASHED_OUT_LOW_FE_HIGH_D` exclusion of the 60 low-Fe/high-dilution Group B arms.
- **F1a evaluator gate:** `PASS` on 190/190 expected non-excluded arms; **F1b evaluator gate:** `PASS` on 150/150 arms.
- **`T_unit_patch` recalibration gate:** `FAIL` — status `REJECTED_GATE_FAILED`. The bootstrap artifact is measurement evidence only and must not be locked as calibrated.
- **Scientific consequence:** Wave F1 supplies valid benchmark readouts, but it does not close the post-Wave-F1 `T_unit_patch` calibration gate.

## Execution provenance
- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` (`release-v2.0.0-5cef4d36`)
- Batch queue/CE: `gutibm-cpu-spot` / `gutibm-cpu-spot-ce`; job definition `gutibm-stage0-cpu-5cef4d36:2`; no `CHECKPOINT_S3_PREFIX`; retry attempts 3.
- Raw `.h5` / `.h5.gz` outputs are **not** committed. Per-output gzip and decompressed-HDF5 SHA-256 values are committed in `WAVE_F1_OUTPUT_SHA256_MANIFEST.json`.

## `T_unit_patch` bootstrap refit
| Quantity | Value |
|---|---:|
| Prior placeholder | `3.139272000e-08 mol/m^3` (`PENDING_POST_TRACK_D_RECALIBRATION`) |
| Post-Wave-F1 point estimate | `8.617710769552757e-08 mol/m^3` |
| 95% bootstrap CI | `[5.489559959739557e-08, 1.367771512200026e-07] mol/m^3` |
| Ratio to prior placeholder | `2.745130x` (`174.5%` higher) |
| CI95 ratio | `2.4916` (gate `<= 1.5`) |
| BtuB log RMSE | `0.3172` (gate `<= 0.15`) |
| Calibration arms | `22/50` usable; `12` BtuB fit arms; `10` hetero60 arms |
| HETERO60 spatial overlap median [CI95] | `0.253905` `[0.195596, 0.268423]` |

Gate failures:
- `unusable calibration observations on 28 arm(s): f1a_col01_b12_1pM_cole2_producer_s20270101, f1a_col01_b12_1pM_cole2_producer_s20270102, f1a_col01_b12_1pM_cole2_producer_s20270103, f1a_col01_b12_1pM_cole2_producer_s20270104, f1a_col01_b12_1pM_cole2_producer_s20270108`
- `bootstrap 95% CI ratio 2.4916 exceeds 1.5`
- `btub_log_rmse 0.3172 exceeds 0.15`

## F1a benchmark metrics
Evaluator completeness: `190/190` expected non-excluded arms; conservation `True`; horizon `True`; evaluator `passed=True`. The 60 excluded Group B arms are disclosed below and are not counted as passing science.

### COL-01 B12 titration
Metric is paired `log10(producer invader count / kill-null invader count)`; negative values mean lower producer-treatment invader abundance than the paired null.
| B12 | n pairs | median log10 difference [bootstrap CI95] | positive-advantage proportion [Wilson CI95] | Holm p |
|---|---:|---:|---:|---:|
| `1pM` | 10 | `-1.529213` `[-2.012837, -0.573064]` | `0.000` `[0.000, 0.278]` | `0.03125` |
| `1uM` | 10 | `-1.529213` `[-1.929419, -0.655877]` | `0.000` `[0.000, 0.278]` | `0.03125` |
| `3nM` | 10 | `-1.244275` `[-2.012837, -0.561108]` | `0.000` `[0.000, 0.278]` | `0.03125` |
| `44p3nM` | 10 | `-1.529213` `[-1.929419, -0.573064]` | `0.000` `[0.000, 0.278]` | `0.03125` |

### TR-12 turnover gradient
| Quantity | Value |
|---|---:|
| Monotone positive gradient | `False` |
| Spearman rho / p | `0.0` / `1.0` |
| Slow-transit mean producer frequency | `0.933945` |
| Fast-transit mean producer frequency | `0.918043` |
| Slow-minus-fast delta | `0.015902` |
| Empirical switch tau | `3.96 h` |
| Quantitative threshold status | `pending_wave_f1_t_unit_patch_recalibration` |

Per-dilution mean producer frequency: `D=0.0333 h^-1`: `0.911706`, `D=0.15 h^-1`: `0.956183`, `D=0.4 h^-1`: `0.889593`, `D=0.6 h^-1`: `0.946492`.

## F1b benchmark metrics
Evaluator completeness: `150/150` arms; conservation `True`; horizon `True`; evaluator `passed=True`.

### COL-04 closed batch
Metric is paired producer-abundance log10 difference (`cole2_producer` minus paired `kill_null`).
| Founder label | Tier | n pairs | median log10 decades | bootstrap CI95 | positive proportion [Wilson CI95] | Holm p | TOST equivalent |
|---|---|---:|---:|---:|---:|---:|---|
| `0p5pct` | `tier2` | 20 | `-0.172617` | `[-0.216452, -0.124410]` | `0.050` `[0.009, 0.236]` | `1.14441e-05` | `False` |
| `1p0pct` | `tier2` | 20 | `-0.148879` | `[-0.180959, -0.132682]` | `0.000` `[0.000, 0.161]` | `7.62939e-06` | `None` |
| `2p0pct` | `tier1` | 10 | `-0.150125` | `[-0.184286, -0.131621]` | `0.000` `[0.000, 0.278]` | `0.00390625` | `None` |
| `50pct` | `tier1` | 10 | `-0.032530` | `[-0.038004, -0.021952]` | `0.000` `[0.000, 0.278]` | `0.00390625` | `None` |

### COL-05 exogenous filtrate
- Median kill fraction `0.4425` with bootstrap CI95 `[0.4050, 0.4650]` across `n=10`.
- Arms meeting `>=40%` kill: `9/10` (`0.900`, Wilson CI95 `[0.596, 0.982]`).

### COL-06 lattice coexistence
| Regime | n | coexistence proportion [Wilson CI95] |
|---|---:|---:|
| `mixed_control` | 10 | `0.300` `[0.108, 0.603]` |
| `static_2d` | 10 | `0.000` `[0.000, 0.278]` |

## Group B exclusion: `WASHED_OUT_LOW_FE_HIGH_D`
The 60 low-Fe Group B sensitivity arms are excluded from completeness, horizon, and inferential metrics under the explicit user-approved diagnostic classification. They are not hidden: all 60 normal-exit outputs terminated early with `population_stop`, and the full per-arm evidence is in `../GROUPB_POPULATION_STOP_REPORT_20261225.json`.

Resolved regime values: `Fe = 1e-07 mol/m^3` (`100 pM`), `D = 0.4 h^-1` from `culture.dilution_rate = 1.1111111111111112e-04 s^-1`, `K_Fe = km_iron_primary = 1e-05 mol/m^3` (`10 nM`), and `mu_max = 5.5e-04 s^-1` (`1.98 h^-1`). The resolved multi-receptor iron factor gives `mu(Fe) = 0.006630895857455281 h^-1 < D`; even the generous FepA-only upper approximation gives `0.0196039603960396 h^-1 < D`. See `../GROUPB_WASHOUT_DIAGNOSTIC.md`.

## Runtime, cost, and storage accounting
| Measure | Value |
|---|---:|
| Measured Batch instance runtime | `342.445001` instance-hours across `404` measured jobs |
| Planning estimate | `137.617` CPU-hours |
| Measured/planning ratio | `2.488x` (`+204.828` h) |
| Estimated Spot cost | `$11.643130` at fallback `$0.034/instance-hour` |
| Cost basis | repo-documented conservative c6i.large Spot planning bound; live EC2 price query unavailable |
| Checkpoint objects retained | `3.139991` GiB (all from pre-disable canary artifacts; no checkpoints were written for the final no-checkpoint arms) |

| Sub-wave | Arms | measured instance-h | estimated Spot USD | checkpoint GiB |
|---|---:|---:|---:|---:|
| `F1a_core_hetero` | 20 | `24.641` | `$0.838` | `3.140` |
| `F1a_core_part1` | 40 | `52.240` | `$1.776` | `0.000` |
| `F1a_core_part2` | 40 | `52.465` | `$1.784` | `0.000` |
| `F1a_groupb_part1` | 80 | `146.679` | `$4.987` | `0.000` |
| `F1a_groupb_part2` | 70 | `36.464` | `$1.240` | `0.000` |
| `F1b` | 150 | `29.956` | `$1.019` | `0.000` |

## Artifact index
- `T_UNIT_PATCH_POST_WAVE_F1.json` — bootstrap refit artifact, status `REJECTED_GATE_FAILED`.
- `F1A_EVALUATION.json` — full F1a evaluator output with `WASHED_OUT_LOW_FE_HIGH_D` exclusion metadata.
- `F1B_EVALUATION.json` — full F1b evaluator output.
- `WAVE_F1_OUTPUT_SHA256_MANIFEST.json` — 400 per-output S3-gzip and decompressed-HDF5 SHA-256 pairs.
- `WAVE_F1_COLLECTION.json` / `WAVE_F1_COLLECTION_SUMMARY.json` — collection/provenance/runtime evidence.
- `../GROUPB_POPULATION_STOP_REPORT_20261225.json` and `../GROUPB_WASHOUT_DIAGNOSTIC.md` — excluded Group B diagnostic evidence.
