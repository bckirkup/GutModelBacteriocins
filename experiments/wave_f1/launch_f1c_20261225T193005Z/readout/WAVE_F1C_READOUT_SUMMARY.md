# Wave F1c CPU-Spot readout — launch `20261225T193005Z`

## Executive verdict

- **Batch execution:** 140/140 arms succeeded on `gutibm-cpu-spot` using the immutable digest-pinned image and `gutibm-stage0-cpu-5cef4d36:2`; zero repair resubmissions, zero terminal failures, and zero wrong-job provenance mismatches.
- **Validated inferential population:** 140/140 outputs pass conservation, continuous step-0-to-final trajectory, valid execution metadata, and `termination_reason_code == 0` gates.
- **`T_unit_patch` recalibration gate:** `PASS` — status `CALIBRATED_POST_WAVE_F1` on 50/50 calibration observations (40 F1c BtuB titration + 10 HETERO60 spatial-overlap arms).
- **Clean `kill_null` operational contract:** `PASS` on 100/100 same-seed pairs. Every clean-null arm preserved `BtuB = 1.0`, resolved `kill_rate_colicin = 0.0`, and recorded zero cumulative colicin kills.
- **Scientific caution:** the strict F1c estimate is `1.4383708693178797e-08 mol/m^3`, only `0.2335x` the offline COL-01 aggregate estimate `6.16e-08 mol/m^3` discussed during diagnosis. The F1c result is the gate-passing measurement; the earlier offline value is not treated as locked.
- **Human decision boundary:** this readout reports the passing machine gate. Final scientific adoption/lock of the value remains with the repository owner.

## Execution provenance

- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` (`release-v2.0.0-5cef4d36`)
- Batch queue/CE: `gutibm-cpu-spot` / `gutibm-cpu-spot-ce`; job definition `gutibm-stage0-cpu-5cef4d36:2`; no `CHECKPOINT_S3_PREFIX`; Batch retry attempts 3.
- Parent arrays: `F1c_cal_btub` `7bcd146f-effb-40f8-a3c5-ad3c617abc0e` (40 arms); `F1c_clean_kill_null` `8902b91b-4ca8-47c9-85f5-3525225fcc75` (100 arms).
- Spot interruptions: 2/140 jobs required a second Batch attempt (`f1c_cal_btub_b12_100nM_s20270802`, `f1c_col04_50pct_clean_kill_null_s20270504`); both self-healed and succeeded without repair resubmission.
- Raw `.h5` / `.h5.gz` outputs are **not** committed. Per-output gzip and decompressed-HDF5 SHA-256 values are committed in `WAVE_F1C_OUTPUT_SHA256_MANIFEST.json`.

## `T_unit_patch` bootstrap refit

| Quantity | Value |
|---|---:|
| Prior placeholder | `3.139272000e-08 mol/m^3` (`PENDING_POST_TRACK_D_RECALIBRATION`) |
| F1c point estimate | `1.4383708693178797e-08 mol/m^3` |
| Bootstrap median | `1.4370106621732902e-08 mol/m^3` |
| 95% bootstrap CI | `[1.3378151071340742e-08, 1.5498380677702686e-08] mol/m^3` |
| Ratio to prior placeholder | `0.458186x` (`54.2%` lower) |
| Ratio to offline aggregate estimate `6.16e-08` | `0.233502x` (`76.6%` lower) |
| CI95 ratio | `1.158485` (gate `<= 1.5`) |
| BtuB log RMSE | `0.102434` (gate `<= 0.15`) |
| Calibration observations | `50/50` usable; `40` BtuB fit arms; `10` hetero60 arms |
| HETERO60 spatial overlap median [CI95] | `1.393456` `[1.082181, 1.472794]` |

Gate failures: none.

Per-level extraction summary (`k` units are model extracted kill events per sensitive-cell-hour; predictions use each arm's measured producer fraction):

| B12 | n | mean producer fraction | mean observed k | mean predicted k |
|---|---:|---:|---:|---:|
| `1 pM` | 10 | `0.625787` | `0.057578` | `0.063594` |
| `3 nM` | 10 | `0.497087` | `0.012951` | `0.012824` |
| `20 nM` | 10 | `0.446032` | `0.002470` | `0.002198` |
| `100 nM` | 10 | `0.452695` | `0.000494` | `0.000464` |

## Clean `kill_null` closure

Comparison is same-seed original `cole2_producer` versus F1c clean `kill_null` at the exact shared final summary step, using the established `max(1, count)` pseudocount. COL-01 windows ended at 259200 s; COL-04 windows ended at 86400 s; all 100 pairs had matching producer/null final steps.

Operational contract:

| Check | Result |
|---|---:|
| Expected/evaluated pairs | `100/100` |
| Missing pair IDs | `0` |
| Clean-null colicin kills | `0` in all 100 arms |
| Generated `kill_rate_colicin == 0` | `100/100` |
| Resolved-output `kill_rate_colicin == 0` | `100/100` |
| Initial-strain `BtuB == 1.0` | `100/100` |
| Operational contract | `PASS` |

### Paired biological contrast

`Original null median` is the confounded BtuB-knockout Wave F1 benchmark contrast. `Clean median` is the new clean-null contrast; positive means higher producer abundance than clean null.

| Benchmark/group | n pairs | original null median log10 decades | clean median log10 decades | clean mean | clean bootstrap CI95 |
|---|---:|---:|---:|---:|---:|
| `COL-01:1pM` | 10 | `-1.529213` | `0.000000` | `-0.008715` | `[0.000000, 0.000000]` |
| `COL-01:3nM` | 10 | `-1.244275` | `0.000000` | `0.051491` | `[0.000000, 0.000000]` |
| `COL-01:44p3nM` | 10 | `-1.529213` | `0.000000` | `-0.019629` | `[0.000000, 0.000000]` |
| `COL-01:1uM` | 10 | `-1.529213` | `0.000000` | `-0.074036` | `[0.000000, 0.000000]` |
| `COL-04:0p5pct` | 20 | `-0.172617` | `0.000000` | `-0.000044` | `[-0.017848, 0.000000]` |
| `COL-04:1p0pct` | 20 | `-0.148879` | `0.000000` | `-0.007745` | `[-0.023172, 0.009653]` |
| `COL-04:2p0pct` | 10 | `-0.150125` | `-0.018497` | `-0.015760` | `[-0.033108, 0.000471]` |
| `COL-04:50pct` | 10 | `-0.032530` | `0.036313` | `0.036150` | `[0.034037, 0.041660]` |

Interpretation bounded to the measured evidence: the clean null removes the systematic large negative artifact produced by the BtuB-knockout/metE-confounded baseline. It does **not** show a positive COL-01 invader-abundance advantage at any tested B12 level despite aggregate producer-arm colicin kills (`362` at 1 pM, `215` at 3 nM, `10` at 44.3 nM, `0` at 1 uM). COL-04 is null-centered at low founder fractions and shows a small positive median advantage only at 50% founders.

## Runtime, cost, and storage accounting

| Measure | Value |
|---|---:|
| Measured Batch job-duration runtime | `114.389658` instance-hours across `140` measured jobs |
| Planning estimate | `99.716` c6i.large instance-hours |
| Measured/planning ratio | `1.147x` (`+14.674` h) |
| Estimated Spot cost | `$3.889248` at fallback `$0.034/instance-hour` |
| Cost basis | repo-documented conservative c6i.large Spot planning bound; live EC2 price query unavailable |
| Checkpoint storage | `0.000000` GiB (checkpoints disabled as required) |
| Maximum single-job duration | `1.616334` h |

| Sub-wave | Arms | measured instance-h | estimated Spot USD | checkpoint GiB |
|---|---:|---:|---:|---:|
| `F1c_cal_btub` | 40 | `40.725788` | `$1.384677` | `0.000` |
| `F1c_clean_kill_null` | 100 | `73.663869` | `$2.504572` | `0.000` |

## Artifact index

- `T_UNIT_PATCH_POST_WAVE_F1C.json` — strict bootstrap refit artifact, status `CALIBRATED_POST_WAVE_F1`.
- `CLEAN_KILL_NULL_CLOSURE.json` — all 100 pair-level records and grouped closure statistics.
- `F1C_COMBINED_CALIBRATION_INDEX.json` — explicit producer/sensitive/type/window calibration index used by the refit.
- `WAVE_F1C_OUTPUT_SHA256_MANIFEST.json` — 140 per-output S3-gzip and decompressed-HDF5 SHA-256 pairs.
- `WAVE_F1C_COLLECTION.json` / `WAVE_F1C_COLLECTION_SUMMARY.json` — collection, validation, provenance, runtime, and cost evidence.
- `../WAVE_F1C_CPU_SPOT_AWS_RECORD.json` and `../remediation_scan_*.json` — launch and scan-only monitoring evidence.
