# ADV-012 pre-fix baseline ledger

Measured pre-fix baseline for the Advisory Cycle 1 bioenergetics and lumen/transit questions. The patch arms are controlled single-patch sensitivity measurements with VBF coupling and washout disabled; they isolate carbon cost, maintenance, mucosal oxygen boundary, and SCFA inhibition. The chain arms measure Layer-3 integration at the existing pre-fix reattach/harvest structure.

Interpretation boundary: measured here means these bounded local arms only. These results do not validate host biology, do not settle literature parameter values, and do not authorize AWS Batch submission. `transit_murine_provisional4h` uses a provisional 1.5 g/day stool denominator; `maintenance_irrelevance_counterfactual` is a structural control because Layer-3 lumen growth has no maintenance sink.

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
| lumen_reference | 20261201 | 0.9883 | 2.004e+04 | 1.034e+05 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_reference | 20261202 | 0.9767 | 1.831e+04 | 8.809e+04 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_scfa_ki10 | 20261201 | 0.9883 | 2.004e+04 | 1.034e+05 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_scfa_ki10 | 20261202 | 0.9767 | 1.831e+04 | 8.809e+04 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_scfa_ki900_control | 20261201 | 0.9883 | 2.004e+04 | 1.034e+05 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_scfa_ki900_control | 20261202 | 0.9767 | 1.831e+04 | 8.809e+04 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| lumen_yield_carbonatom_20 | 20261201 | 0.985 | 1.303e+04 | 6.7e+04 | 1.541e+08 | 6.103e+05 | 2.887e-06 | 0.007986 | 1.587e-07 | closed | 0 |
| lumen_yield_carbonatom_20 | 20261202 | 0.9883 | 1.413e+04 | 6.738e+04 | 1.541e+08 | 6.102e+05 | 2.887e-06 | 0.007986 | 1.587e-07 | closed | 0 |
| lumen_yield_glucose_3p33 | 20261201 | 1 | 1.755e+04 | 8.959e+04 | 9.257e+08 | 3.504e+06 | 2.883e-06 | 0.007986 | 1.585e-07 | closed | 0 |
| lumen_yield_glucose_3p33 | 20261202 | 0.9967 | 1.584e+04 | 8.278e+04 | 9.257e+08 | 3.504e+06 | 2.883e-06 | 0.007986 | 1.585e-07 | closed | 0 |
| maintenance_irrelevance_counterfactual | 20261201 | 0.9883 | 2.004e+04 | 1.034e+05 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| maintenance_irrelevance_counterfactual | 20261202 | 0.9767 | 1.831e+04 | 8.809e+04 | 6.172e+09 | 2.213e+07 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| stool_denominator_murine_only | 20261201 | 0.9883 | 2.004e+04 | 1.034e+05 | 6.172e+09 | 1.889e+09 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| stool_denominator_murine_only | 20261202 | 0.9767 | 1.831e+04 | 8.809e+04 | 6.172e+09 | 1.889e+09 | 2.873e-06 | 0.007986 | 1.579e-07 | closed | 0 |
| transit_fast15h | 20261201 | 0.9917 | 2.343e+04 | 1.246e+05 | 6.008e+09 | 4.315e+07 | 2.193e-05 | 0.007978 | 1.201e-06 | closed | 0 |
| transit_fast15h | 20261202 | 0.9883 | 1.837e+04 | 1.078e+05 | 6.008e+09 | 4.315e+07 | 2.193e-05 | 0.007978 | 1.201e-06 | closed | 0 |
| transit_murine_provisional4h | 20261201 | 0.2017 | 4329 | 9740 | 3.169e+04 | 2.828e+05 | 0.008 | 1.15e-07 | 0.0001692 | closed | 0 |
| transit_murine_provisional4h | 20261202 | 0.25 | 2246 | 6954 | 2.846e+04 | 2.67e+05 | 0.008 | 1.037e-07 | 0.0001692 | closed | 0 |

## Pre-fix structural observations

- `mix = washout` in Layer-3 couples cell washout and scalar transit to the same regional first-order rate. The transit arms above measure consequences; they do not independently vary scalar mixing because no independent scalar-mixing control exists pre-fix.
- The maintenance counterfactual arm is expected to be luminal-identical to the reference in the pre-fix structure: carbon maintenance is charged in agent-scale metabolism but is not a Layer-3 lumen sink. Any difference is seed noise or indirect exchange, not direct lumen maintenance.
- The Layer-3 SCFA arms are endpoint-identical here because descending acetate remains near `0.008 mol/m^3`, far below the `Ki=10..900 mol/m^3` sweep. In the pre-fix lumen they are therefore a measured no-effective-inhibition control, not a dose response.
- Mucosal pO2 comparisons remain boundary-condition sensitivity measurements. With VBF oxygen consumption disabled in the controlled patch, the 60 um patch remains near the imposed boundary concentration; they are not a resolution of the shipped `epithelial_conc` mmHg/unit inconsistency.

Harness wall time: 821.0 s. Raw generated configs, logs, HDF5/CSV outputs, and provenance are local artifacts under `experiments/adv012_checks/out/`; this file is the committed measured readout.
