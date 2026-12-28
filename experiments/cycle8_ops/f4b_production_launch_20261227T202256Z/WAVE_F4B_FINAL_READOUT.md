# Wave F4b production campaign final readout

## Verdict

**FAILED the predeclared Tier-2 confirmatory gate.** The production execution itself was operationally and provenance-valid: 280/280 Batch children succeeded, strict collection accepted 280/280 outputs, every arm reached the 10-day horizon with `termination_reason_code=0`, continuous trajectories, clean conservation, exact embedded execution SHA/container digest/backend, zero wrong-job mismatches, zero repairs, and zero checkpoint objects.

The scientific evaluator nevertheless returned `passed=false`. Two exact Poisson telemetry gates failed, so the Layer-3 hazard handoff is **`REJECTED_GATE_FAILED`** and must not be consumed as a calibrated post-Wave-F4 artifact:

| Exact gate failure |
|---|
| `f4b_interaction_indlys_cole2_1uM_s20280515: prophage: exact Poisson p=0.00190142 < 0.01 (obs=21, exp=9.85055, z=+3.55); prophage: \|z\|=3.552 > 3.0 (obs=21, exp=9.85055, p=0.00190142)` |
| `pooled_sos: exact Poisson p=0.00741524 < 0.01 (obs=1767, exp=1657.28668, z=+2.70)` |

The second pooled failure is specifically `inducible_lysogen:matched_non_dnase_comparator:1uM` pooled SOS telemetry. The first is the single arm `f4b_interaction_indlys_cole2_1uM_s20280515`. No gate was weakened or reinterpreted.

This readout does **not** authorize repair jobs, replacement jobs, checkpoint-enabled jobs, additional production arms, F2/F3 jobs, or any downstream use of the rejected hazard handoff.

## Immutable execution identity

| Field | Value |
|---|---:|
| Launch ID | `20261227T202256Z` |
| `F4b_primary` parent array | `a2c3a1fe-3d7f-4038-bd66-a482d98c269d` |
| `F4b_interaction` parent array | `19175f5e-3edb-46e5-80a4-206216737e2c` |
| Queue | `gutibm-gpu-campaign` |
| Job definition | `gutibm-cuda-campaign:17` |
| Immutable image digest | `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` |
| Execution SHA | `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` |
| `F4b_primary` manifest SHA-256 | `8c3b4ba79f64dfa76f0fe811158e788d90325e574f0c4c4c704bc9ef55149831` |
| `F4b_interaction` manifest SHA-256 | `9ef46a16d9ecdeab15b9751a7e8c5a05129d15f783aa68adda8babef65f2d669` |
| Signed comparator | `cole1_pI6p5_burst1e5` |
| Comparator artifact file SHA-256 | `660e9aa9e0587983f400eac86777ec798e36a20301eb24f5639d2c85cb60864a` |
| `bio_dt` | 60.0 s |
| Checkpointing | disabled / absent |

## Collection and provenance validation

| Gate | Result |
|---|---:|
| Batch children succeeded | 280/280 |
| Strict collection complete | true |
| Collection failure count | 0 |
| Readout-valid arms | 280/280 |
| Independent provenance validation | PASS |
| Wrong-job mismatches | 0 |
| Repair jobs | 0 |
| Checkpoint objects | 0 |
| Execution backend | `host_forced_delivery` in 280/280 arms |
| Exact execution SHA | 280/280 |
| Exact container digest | 280/280 |
| Conservation valid | 280/280 |
| Continuous trajectories | 280/280 |
| Horizon reached (`step=14400`, `time=864000 s`, `termination_reason_code=0`) | 280/280 |
| Final population min/median/max | 10 / 67.0 / 156 |
| Zero-final-population arms | 0 |
| Compressed output bytes | 947,033,186 B (0.8820 GiB) |

Per-sub-wave final populations: `F4b_primary` min/median/max 10 / 69.5 / 156; `F4b_interaction` min/median/max 24 / 65.0 / 148.

## Tier-2 cell summaries (descriptive under failed gate)

These values are reported transparently but remain non-confirmatory because the global evaluator gate failed.

| Cell | n | Mean primary induction | Pooled nuclease hazard (`s^-1`) | Mean secondary lytic kills | Mean lysogenic conversions | Competitor survival | Day-5 lysogen-retention median |
|---|---:|---:|---:|---:|---:|---:|---:|
| `inducible_lysogen:cole2:1pM` | 20 | 19.75 | 5.67533e-08 | 131.3 | 31.4 | 0.85 | 1.35703 |
| `inducible_lysogen:cole2:1uM` | 20 | 11.85 | 7.29963e-14 | 125.9 | 30.95 | 0.95 | 1.20433 |
| `inducible_lysogen:cole2_kill_null:1pM` | 20 | 11.9 | 0 | 140.5 | 31.8 | 1 | 1.15835 |
| `inducible_lysogen:cole2_kill_null:1uM` | 20 | 12.8 | 0 | 122.65 | 30.65 | 1 | 1.26636 |
| `inducible_lysogen:matched_non_dnase_comparator:1pM` | 20 | 11.95 | 0 | 89.3 | 19.75 | 0.85 | 1.25941 |
| `inducible_lysogen:matched_non_dnase_comparator:1uM` | 20 | 11.6 | 0 | 128.8 | 27.6 | 1 | 1.04895 |
| `susceptible:cole2:1pM` | 20 | 12.95 | 6.33047e-08 | 224.55 | 54.75 | 1 | 2.6747 |
| `susceptible:cole2:1uM` | 20 | 6.25 | 9.69006e-14 | 136.85 | 33 | 0.95 | 2.14 |
| `susceptible:cole2_kill_null:1pM` | 20 | 5.95 | 0 | 117.85 | 28.75 | 1 | 2.61915 |
| `susceptible:cole2_kill_null:1uM` | 20 | 4.75 | 0 | 131.8 | 31 | 1 | 1.80566 |
| `susceptible:cole2_sublethal_dnase:1pM` | 20 | 12.3 | 6.22375e-08 | 239.7 | 56.25 | 1 | 2.53191 |
| `susceptible:matched_non_dnase_comparator:1pM` | 20 | 6.7 | 0 | 157.6 | 38 | 0.95 | 2.01111 |
| `susceptible:matched_non_dnase_comparator:1uM` | 20 | 5.65 | 0 | 133.45 | 32.1 | 1 | 2.40076 |
| `susceptible:null:1pM` | 20 | 4.85 | 0 | 107.2 | 25.45 | 1 | 1.10531 |

## 2x2 interaction statistics (descriptive under failed gate)

| Endpoint | Interaction | Mean difference | paired `d_z` | Holm paired-t p | Holm Wilcoxon p | TOST equivalent | Holm worst-case MDE `d_z` |
|---|---|---:|---:|---:|---:|---:|---:|
| `primary_prophage_induction` | `inducible_lysogen:b12_x_cole2_vs_comparator` | 7.55 | 0.926776 | 0.000550631 | 0.00234017 | False | 0.73907 |
| `primary_prophage_induction` | `inducible_lysogen:b12_x_cole2_vs_kill_null` | 8.8 | 1.01181 | 0.000463362 | 0.00234017 | False | 0.73907 |
| `primary_prophage_induction` | `susceptible:b12_x_cole2_vs_comparator` | 5.65 | 0.370163 | 0.114264 | 0.140033 | False | 0.73907 |
| `primary_prophage_induction` | `susceptible:b12_x_cole2_vs_kill_null` | 5.5 | 0.459595 | 0.107703 | 0.0658213 | False | 0.73907 |
| `lysogen_normalized_hazard` | `inducible_lysogen:b12_x_cole2_vs_comparator` | 5.46415e-08 | 2.628 | 7.3591e-10 | 3.8147e-06 | False | 0.73907 |
| `lysogen_normalized_hazard` | `inducible_lysogen:b12_x_cole2_vs_kill_null` | 5.46415e-08 | 2.628 | 7.3591e-10 | 3.8147e-06 | False | 0.73907 |
| `lysogen_normalized_hazard` | `susceptible:b12_x_cole2_vs_comparator` | 7.41011e-08 | 1.44363 | 6.9116e-06 | 3.8147e-06 | False | 0.73907 |
| `lysogen_normalized_hazard` | `susceptible:b12_x_cole2_vs_kill_null` | 7.41011e-08 | 1.44363 | 6.9116e-06 | 3.8147e-06 | False | 0.73907 |
| `secondary_lytic_kills` | `inducible_lysogen:b12_x_cole2_vs_comparator` | 44.9 | 0.7289 | 0.0082449 | 0.0143582 | False | 0.73907 |
| `secondary_lytic_kills` | `inducible_lysogen:b12_x_cole2_vs_kill_null` | -12.45 | -0.172891 | 0.448921 | 0.311794 | False | 0.73907 |
| `secondary_lytic_kills` | `susceptible:b12_x_cole2_vs_comparator` | 63.55 | 0.271666 | 0.239277 | 0.409098 | False | 0.73907 |
| `secondary_lytic_kills` | `susceptible:b12_x_cole2_vs_kill_null` | 101.65 | 0.368976 | 0.230709 | 0.280549 | False | 0.73907 |
| `lysogenic_conversions` | `inducible_lysogen:b12_x_cole2_vs_comparator` | 8.3 | 0.593799 | 0.0312276 | 0.0371779 | False | 0.73907 |
| `lysogenic_conversions` | `inducible_lysogen:b12_x_cole2_vs_kill_null` | -0.7 | -0.0445627 | 0.844153 | 0.970209 | False | 0.73907 |
| `lysogenic_conversions` | `susceptible:b12_x_cole2_vs_comparator` | 15.85 | 0.272111 | 0.28628 | 0.614144 | False | 0.73907 |
| `lysogenic_conversions` | `susceptible:b12_x_cole2_vs_kill_null` | 24 | 0.341535 | 0.28628 | 0.609088 | False | 0.73907 |

## B12 shielding and hazard handoff

The measured B12 shielding attenuation passed its numerical threshold: `0.9999984692982362` versus minimum `0.95`. Pooled nuclease hazard fell from `6.330470032686596e-08 s^-1` at 1 pM to `9.690061644411517e-14 s^-1` at 1 uM. However, because the Poisson telemetry gates failed, the hazard handoff status remains **`REJECTED_GATE_FAILED`** and the calibrated values are not a valid Layer-3 production input.

## Measured cost

| Quantity | Value |
|---|---:|
| `F4b_primary` measured GPU-instance-hours | 19.573442222222223 |
| `F4b_interaction` measured GPU-instance-hours | 19.802119722222212 |
| Total measured GPU-instance-hours | 39.375561944444435 |
| Fallback Spot estimate at $0.42/GPU-instance-hour | **$16.537736016666663** |
| Prelaunch measured-anchor projection | 39.83350544444445 GPU-h / $16.73007228666667 |

This is a job-duration fallback Spot estimate, not a Cost Explorer invoice reconciliation.

## Readout artifacts

| Artifact | SHA-256 |
|---|---|
| `F4B_ARMS_INDEX.json` | `2366bd6aaec0cc91793735a15f0cefd81bc60d4a2a01ad6a89a4b3f557802695` |
| `WAVE_F4B_EVALUATION.json` | `bea93b35a86be64d9c6ad9335fd379d1362857ba12aa4c8a8cf149c8449ccb54` |
| `F4B_PROPHAGE_HAZARD_HANDOFF.json` | `7315bef7b6db6907c16a9627a46c529653d67494b517085c2eca3e08e3a101a6` |
| `WAVE_F4B_FINAL_VALIDATION.json` | `e1ce8ce1ce5488523958063be65d542ad39cd08c116df55d097b000167454781` |
| `f4b_collection/CYCLE8_COLLECTION.json` | `e45ba348d6e684449ad883c23d130435c90be23377a64493cb9d48c05046b359` |

Raw `.h5`/`.h5.gz` payloads are deliberately not committed. The arm index references local extracted HDF5 paths only as evaluator inputs; the durable scientific outputs are the JSON/MD artifacts above plus the immutable S3 output objects.

## Boundary

No repair jobs, replacement jobs, checkpoint-enabled jobs, additional production arms, F2/F3 AWS Batch jobs, ECR pushes, or production F2a config/gate edits were performed. Any repair/rerun or downstream use of these measurements requires separate explicit authorization and review.
