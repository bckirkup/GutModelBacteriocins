# ADV-012 post-fix measurement ledger

Measured post-fix rerun for the Advisory Cycle 1 bioenergetics and lumen/transit questions at `main` SHA `2ee5ba4` (`2ee5ba479877e4f73a047711b54d8314c7341a5c`, after PR #512 crypt-aware live harvest, area-scaled Layer-3 reattachment at `layer3.<region>_mucosal_area_m2 = 0.10 m^2`, and `Real` bloom bound). Executed with the unmodified `experiments/adv012_checks/run_adv012_checks.py` harness on a clean serial Release+HDF5 build (`build-serial/gut_ibm`, `--jobs 2`). Pre-fix baseline remains untouched in `ADV012_PREFIX_BASELINE_LEDGER.md`.

Interpretation boundary: measured here means these bounded local arms only. These results do not validate host biology, do not settle literature parameter values, and do not authorize AWS Batch submission. `transit_murine_provisional4h` uses a provisional 1.5 g/day stool denominator and inherits human `lumen_volume_L` and `mucosal_area_m2`; `maintenance_irrelevance_counterfactual` is a structural control because Layer-3 lumen growth has no maintenance sink.

## Patch-scale bioenergetics endpoints (2 h)

| scenario | seed | final N | divisions | mean fermentation | mean carbon mol/m3 | mean acetate mol/m3 | mean O2 mol/m3 | C uptake mol | C maintenance mol | C maint shortfall mol | O2 clip mol | rc |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| maintenance_amf15 | 20261201 | 33 | 13 | 0.8647 | 0.001853 | 8.555e-06 | 0 | 2.889e-14 | 3.087e-14 | 6.376e-18 | 2.885e-13 | 0 |
| maintenance_amf15 | 20261202 | 33 | 13 | 0.8647 | 0.001847 | 9.529e-06 | 0 | 2.601e-14 | 2.967e-14 | 2.446e-18 | 2.766e-13 | 0 |
| maintenance_amf1p0 | 20261201 | 33 | 13 | 0.8647 | 0.001892 | 9.157e-06 | 0 | 2.91e-14 | 3.132e-15 | 0 | 2.889e-13 | 0 |
| maintenance_amf1p0 | 20261202 | 33 | 13 | 0.8647 | 0.00189 | 9.891e-06 | 0 | 2.657e-14 | 3.031e-15 | 0 | 2.776e-13 | 0 |
| maintenance_amf5p5 | 20261201 | 33 | 13 | 0.8647 | 0.00188 | 8.716e-06 | 0 | 2.921e-14 | 1.209e-14 | 0 | 2.89e-13 | 0 |
| maintenance_amf5p5 | 20261202 | 33 | 13 | 0.8647 | 0.001876 | 9.774e-06 | 0 | 2.639e-14 | 1.163e-14 | 0 | 2.773e-13 | 0 |
| maintenance_off | 20261201 | 33 | 13 | 0.8647 | 0.001896 | 9.18e-06 | 0 | 2.916e-14 | 0 | 0 | 2.89e-13 | 0 |
| maintenance_off | 20261202 | 33 | 13 | 0.8647 | 0.001893 | 9.926e-06 | 0 | 2.663e-14 | 0 | 0 | 2.777e-13 | 0 |
| po2_apical_anoxic_dirichlet | 20261201 | 46 | 26 | 0.4325 | 0.001886 | 3.987e-06 | 5.5e-05 | 2.68e-14 | 8.434e-15 | 0 | 4.253e-13 | 0 |
| po2_apical_anoxic_dirichlet | 20261202 | 44 | 24 | 0.4047 | 0.001883 | 4.077e-06 | 5.5e-05 | 2.411e-14 | 7.87e-15 | 0 | 4.079e-13 | 0 |
| po2_apical_murine_surface_dirichlet | 20261201 | 46 | 26 | 0.4248 | 0.001886 | 3.885e-06 | 0.00393 | 2.671e-14 | 8.36e-15 | 0 | 4.281e-13 | 0 |
| po2_apical_murine_surface_dirichlet | 20261202 | 44 | 24 | 0.3965 | 0.001884 | 3.967e-06 | 0.00393 | 2.402e-14 | 7.794e-15 | 0 | 4.102e-13 | 0 |
| po2_tissue_robin_healthy | 20261201 | 46 | 26 | 0.4259 | 0.001886 | 3.892e-06 | 0.05463 | 2.675e-14 | 8.391e-15 | 0 | 4.174e-13 | 0 |
| po2_tissue_robin_healthy | 20261202 | 44 | 24 | 0.3976 | 0.001884 | 3.975e-06 | 0.0547 | 2.406e-14 | 7.827e-15 | 0 | 4.009e-13 | 0 |
| scfa_ki10 | 20261201 | 23 | 3 | 0.8647 | 0.001914 | 80 | 0 | 1.109e-14 | 0 | 0 | 1.945e-13 | 0 |
| scfa_ki10 | 20261202 | 22 | 2 | 0.8647 | 0.001913 | 80 | 0 | 1.028e-14 | 0 | 0 | 1.911e-13 | 0 |
| scfa_ki50_shipped | 20261201 | 32 | 12 | 0.8647 | 0.001904 | 80 | 0 | 2.151e-14 | 0 | 0 | 2.545e-13 | 0 |
| scfa_ki50_shipped | 20261202 | 31 | 11 | 0.8647 | 0.001902 | 80 | 0 | 1.976e-14 | 0 | 0 | 2.444e-13 | 0 |
| scfa_ki900_control | 20261201 | 33 | 13 | 0.8647 | 0.001896 | 80 | 0 | 2.858e-14 | 0 | 0 | 2.868e-13 | 0 |
| scfa_ki900_control | 20261202 | 33 | 13 | 0.8647 | 0.001894 | 80 | 0 | 2.612e-14 | 0 | 0 | 2.756e-13 | 0 |
| yield_carbonatom_20 | 20261201 | 51 | 31 | 0 | 0.001616 | 80 | n/a | 5.019e-13 | 0 | 0 | 0 | 0 |
| yield_carbonatom_20 | 20261202 | 31 | 11 | 0 | 0.001696 | 80 | n/a | 3.146e-13 | 0 | 0 | 0 | 0 |
| yield_glucose_3p33 | 20261201 | 58 | 38 | 0 | 0.001808 | 80 | n/a | 1.158e-13 | 0 | 0 | 0 | 0 |
| yield_glucose_3p33 | 20261202 | 54 | 34 | 0 | 0.001804 | 80 | n/a | 1.039e-13 | 0 | 0 | 0 | 0 |
| yield_shipped_0p5 | 20261201 | 58 | 38 | 0 | 0.001905 | 80 | n/a | 1.774e-14 | 0 | 0 | 0 | 0 |
| yield_shipped_0p5 | 20261202 | 54 | 34 | 0 | 0.001904 | 80 | n/a | 1.609e-14 | 0 | 0 | 0 | 0 |

## Layer-3 lumen/transit endpoints (72 h)

| scenario | seed | mean occupancy | patch cells | pool cells | luminal cells | stool cells/g | descending carbon mol/m3 | descending acetate mol/m3 | descending mu /s | ledger | rc |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| lumen_reference | 20261201 | 0.46 | 3194 | 1.3e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_reference | 20261202 | 0.4683 | 3098 | 1.202e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_scfa_ki10 | 20261201 | 0.46 | 3194 | 1.3e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_scfa_ki10 | 20261202 | 0.4683 | 3098 | 1.202e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_scfa_ki900_control | 20261201 | 0.46 | 3194 | 1.3e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_scfa_ki900_control | 20261202 | 0.4683 | 3098 | 1.202e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| lumen_yield_carbonatom_20 | 20261201 | 0.1183 | 384 | 1591 | 1.54e+08 | 6.106e+05 | 2.89e-06 | 0.007986 | 1.589e-07 | closed | 0 |
| lumen_yield_carbonatom_20 | 20261202 | 0.1467 | 450 | 1406 | 1.54e+08 | 6.106e+05 | 2.89e-06 | 0.007986 | 1.589e-07 | closed | 0 |
| lumen_yield_glucose_3p33 | 20261201 | 0.345 | 2200 | 7185 | 9.257e+08 | 3.507e+06 | 2.883e-06 | 0.007986 | 1.585e-07 | closed | 0 |
| lumen_yield_glucose_3p33 | 20261202 | 0.3333 | 1124 | 5112 | 9.257e+08 | 3.507e+06 | 2.883e-06 | 0.007986 | 1.585e-07 | closed | 0 |
| maintenance_irrelevance_counterfactual | 20261201 | 0.46 | 3194 | 1.3e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| maintenance_irrelevance_counterfactual | 20261202 | 0.4683 | 3098 | 1.202e+04 | 6.171e+09 | 2.215e+07 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| stool_denominator_murine_only | 20261201 | 0.46 | 3194 | 1.3e+04 | 6.171e+09 | 1.891e+09 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| stool_denominator_murine_only | 20261202 | 0.4683 | 3098 | 1.202e+04 | 6.171e+09 | 1.89e+09 | 2.874e-06 | 0.007986 | 1.58e-07 | closed | 0 |
| transit_fast15h | 20261201 | 0.5283 | 3729 | 1.608e+04 | 6.008e+09 | 4.325e+07 | 2.193e-05 | 0.007978 | 1.201e-06 | closed | 0 |
| transit_fast15h | 20261202 | 0.53 | 3234 | 1.512e+04 | 6.008e+09 | 4.324e+07 | 2.193e-05 | 0.007978 | 1.201e-06 | closed | 0 |
| transit_murine_provisional4h | 20261201 | 0 | 0 | 0 | 7463 | 2.081e+05 | 0.008 | 2.897e-08 | 0.0001692 | closed | 0 |
| transit_murine_provisional4h | 20261202 | 0 | 0 | 0 | 7404 | 2.072e+05 | 0.008 | 2.874e-08 | 0.0001692 | closed | 0 |

## Post-fix vs pre-fix comparison (`2ee5ba4` vs `ADV012_PREFIX_BASELINE_LEDGER.md`)

### Patch-scale arms (26 runs: 13 scenarios x 2 seeds)

- **Zero movement (exact bit-for-bit match across every column and seed):** final N, divisions, mean fermentation, mean carbon, mean acetate, mean O2, cumulative C uptake, cumulative C maintenance, C maintenance shortfall, and O2 reaction clip are identical to `ADV012_PREFIX_BASELINE_LEDGER.md`. PR #512 modified Layer-2 (`segment.cpp`, `layer2_config.h`) and Layer-3 (`chain.cpp`, `lumen.cpp`), leaving standalone Layer-1 patch physics unchanged. All 26 HDF5 runs stamped `git_sha = 2ee5ba479877e4f73a047711b54d8314c7341a5c` and `termination_cause = horizon_reached` (`termination_reason_code = 0`, `completed_total_time = 1`).

### Layer-3 chain arms (18 runs: 9 scenarios x 2 seeds)

With area-scaled reattachment active (`200 * (300 um)^2 / 0.10 m^2 = 1.8e-4`), mucosal occupancy desaturated across every chain scenario and exposed strong coupling between `yield_carbon` and mucosal occupancy, while driving the mismatched murine-transit arm to mucosal extinction. All 18 runs closed their ledgers (`ledger_ok = 1`, `rc = 0`).

| scenario | seed | mean occ (pre -> post) | patch cells (pre -> post) | pool cells (pre -> post) | luminal cells (pre -> post) | stool cells/g (pre -> post) |
|---|---:|---:|---:|---:|---:|---:|
| lumen_reference | 20261201 | 0.9883 -> 0.4600 (-53.5%) | 20040 -> 3194 (-84.1%) | 103400 -> 13000 (-87.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_reference | 20261202 | 0.9767 -> 0.4683 (-52.1%) | 18310 -> 3098 (-83.1%) | 88090 -> 12020 (-86.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_scfa_ki10 | 20261201 | 0.9883 -> 0.4600 (-53.5%) | 20040 -> 3194 (-84.1%) | 103400 -> 13000 (-87.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_scfa_ki10 | 20261202 | 0.9767 -> 0.4683 (-52.1%) | 18310 -> 3098 (-83.1%) | 88090 -> 12020 (-86.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_scfa_ki900_control | 20261201 | 0.9883 -> 0.4600 (-53.5%) | 20040 -> 3194 (-84.1%) | 103400 -> 13000 (-87.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_scfa_ki900_control | 20261202 | 0.9767 -> 0.4683 (-52.1%) | 18310 -> 3098 (-83.1%) | 88090 -> 12020 (-86.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| lumen_yield_glucose_3p33 | 20261201 | 1.0000 -> 0.3450 (-65.5%) | 17550 -> 2200 (-87.5%) | 89590 -> 7185 (-92.0%) | 9.257e8 -> 9.257e8 (0.00%) | 3.504e6 -> 3.507e6 (+0.09%) |
| lumen_yield_glucose_3p33 | 20261202 | 0.9967 -> 0.3333 (-66.6%) | 15840 -> 1124 (-92.9%) | 82780 -> 5112 (-93.8%) | 9.257e8 -> 9.257e8 (0.00%) | 3.504e6 -> 3.507e6 (+0.09%) |
| lumen_yield_carbonatom_20 | 20261201 | 0.9850 -> 0.1183 (-88.0%) | 13030 -> 384 (-97.1%) | 67000 -> 1591 (-97.6%) | 1.541e8 -> 1.540e8 (-0.06%) | 6.103e5 -> 6.106e5 (+0.05%) |
| lumen_yield_carbonatom_20 | 20261202 | 0.9883 -> 0.1467 (-85.2%) | 14130 -> 450 (-96.8%) | 67380 -> 1406 (-97.9%) | 1.541e8 -> 1.540e8 (-0.06%) | 6.102e5 -> 6.106e5 (+0.07%) |
| maintenance_irrelevance_counterfactual | 20261201 | 0.9883 -> 0.4600 (-53.5%) | 20040 -> 3194 (-84.1%) | 103400 -> 13000 (-87.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| maintenance_irrelevance_counterfactual | 20261202 | 0.9767 -> 0.4683 (-52.1%) | 18310 -> 3098 (-83.1%) | 88090 -> 12020 (-86.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 2.213e7 -> 2.215e7 (+0.09%) |
| stool_denominator_murine_only | 20261201 | 0.9883 -> 0.4600 (-53.5%) | 20040 -> 3194 (-84.1%) | 103400 -> 13000 (-87.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 1.889e9 -> 1.891e9 (+0.11%) |
| stool_denominator_murine_only | 20261202 | 0.9767 -> 0.4683 (-52.1%) | 18310 -> 3098 (-83.1%) | 88090 -> 12020 (-86.4%) | 6.172e9 -> 6.171e9 (-0.02%) | 1.889e9 -> 1.890e9 (+0.05%) |
| transit_fast15h | 20261201 | 0.9917 -> 0.5283 (-46.7%) | 23430 -> 3729 (-84.1%) | 124600 -> 16080 (-87.1%) | 6.008e9 -> 6.008e9 (0.00%) | 4.315e7 -> 4.325e7 (+0.23%) |
| transit_fast15h | 20261202 | 0.9883 -> 0.5300 (-46.4%) | 18370 -> 3234 (-82.4%) | 107800 -> 15120 (-86.0%) | 6.008e9 -> 6.008e9 (0.00%) | 4.315e7 -> 4.324e7 (+0.21%) |
| transit_murine_provisional4h | 20261201 | 0.2017 -> 0.0000 (-100%) | 4329 -> 0 (-100%) | 9740 -> 0 (-100%) | 3.169e4 -> 7.463e3 (-76.5%) | 2.828e5 -> 2.081e5 (-26.4%) |
| transit_murine_provisional4h | 20261202 | 0.2500 -> 0.0000 (-100%) | 2246 -> 0 (-100%) | 6954 -> 0 (-100%) | 2.846e4 -> 7.404e3 (-74.0%) | 2.670e5 -> 2.072e5 (-22.4%) |

### Key post-fix structural observations

1. **Area scaling unmasked `yield_carbon` control over mucosal occupancy:** Pre-fix saturation pinned occupancy at `0.985–1.000` regardless of `yield_carbon`. Post-fix, raising `yield_carbon` from `0.5` -> `3.33` -> `20.0` lowers luminal stock (`6.17e9` -> `9.26e8` -> `1.54e8`) AND drops mean occupancy from `0.464` -> `0.339` (-27%) -> `0.133` (-71%) and patch cells from `3146` -> `1662` (-47%) -> `417` (-87%).
2. **Mismatched host scaling drove `transit_murine_provisional4h` to complete mucosal extinction:** Because the harness ran murine `1/1.5/1.5 h` transit against the shipped human `mucosal_area_m2 = 0.10 m^2` (~240x larger than a mouse colon) and human `lumen_volume_L = 1.05 L`, area scaling reduced reattachment flux by `5556x`, driving patch and pool cells to `0` and cutting luminal cells by ~75% (`3.0e4` -> `7.4e3`). See `experiments/advisory_cycle1_phase3/PHASE3_LEDGER.md` for consistent murine/porcine/human host parameterization.
3. **Unchanged structural controls:** `lumen_scfa_ki10` / `lumen_scfa_ki900_control` remain identical to `lumen_reference` (descending acetate `0.007986 mol/m^3` is 4 orders below physiological colonic SCFA), and `maintenance_irrelevance_counterfactual` remains identical to `lumen_reference` (Layer-3 lumen has no maintenance sink).

Harness wall time: 122.7 s (2 vCPU, `--jobs 2`). Raw generated configs, logs, HDF5/CSV outputs, and provenance are local artifacts under `experiments/adv012_checks/out/`; this file is the committed post-fix readout.
