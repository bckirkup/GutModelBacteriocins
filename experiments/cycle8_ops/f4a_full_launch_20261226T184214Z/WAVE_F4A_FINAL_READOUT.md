# Wave F4a full campaign final readout

## Verdict

**PASSED.** The full 100-arm Wave F4a campaign completed with 100/100 readout-valid arms, zero collection failures, zero repair jobs, zero checkpoint objects, continuous trajectories, `termination_reason_code=0` for every arm, valid immutable execution metadata under the amended oxygen-Robin `host_forced_delivery` gate, and a signed production comparator-selection artifact.

`evaluate-f4a` selected **`cole1_pI6p5_burst1e5`** as the ColE1 mechanistic comparator and signed it as `PASSED_F4A_COMPARATOR_GATE` / `PRODUCTION_SIGNED_F4A`. Selection artifact SHA-256: `f65cc928c3a5b401e8a5a4994c6d37071d51317aa0442ccadeeb6f8a7342b7f1`.

This readout does **not** authorize or submit Wave F4b. It only completes the explicitly authorized F4a execution and evaluation.

## Immutable execution identity

| Field | Value |
|---|---:|
| Launch ID | `20261226T184214Z` |
| Parent array job | `7820ba19-7712-457b-b7fe-607205cefc5d` |
| Queue | `gutibm-gpu-campaign` |
| Job definition | `gutibm-cuda-campaign:17` |
| Immutable image digest | `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` |
| Execution SHA | `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` |
| Manifest SHA-256 | `a3e7549cd52d0a185ecbf00d680a0b8c90c6ba2cad4ff35918565d453f18a744` |
| `bio_dt` | 60.0 s |
| Checkpoint prefix | disabled / absent |
| Output prefix | `s3://gutibm-outputs-994254241749/wavef4/5cef4d36/20261226T184214Z/f4a/outputs` |

## Collection and validation

| Gate | Result |
|---|---:|
| Batch children succeeded | 100/100 |
| Strict collection complete | true |
| Collection failure count | 0 |
| Readout-valid arms | 100/100 |
| Wrong-job mismatches | 0 |
| Repair jobs | 0 |
| Checkpoint objects | 0 |
| Execution backend | `host_forced_delivery` in 100/100 arms |
| Conservation valid | 100/100 |
| Continuous trajectories | 100/100 |
| Horizon reached (`termination_reason_code=0`) | 100/100 |
| Final population min/median/max | 2 / 56.5 / 268 |
| Compressed output bytes | 337,802,063 B (0.3146 GiB) |

The `host_forced_delivery` backend is the accepted oxygen-Robin F4a backend encoded in PR #626; it is not treated as a defect for this campaign. Non-oxygen-Robin or non-delivery F4 inputs remain fail-closed.

## Comparator decomposition

| Candidate | Gate | Competitor survival | Day-5 lysogen-retention median | Retention-pass fraction |
|---|---:|---:|---:|---:|
| `cole1_pI6p5_burst1e5` | PASS | 1.0 | 1.2160603371783496 | 1.0 |
| `cole1_pI6p5_burst5e4` | PASS | 1.0 | 0.8070652173913043 | 0.9 |
| `cole1_pI9p0_burst1e5` | FAIL | 0.1 | 0.07407407407407407 | 0.5 |
| `cole1_pI9p0_burst5e4` | PASS | 0.9 | 0.9722222222222223 | 1.0 |

The evaluator selected `cole1_pI6p5_burst1e5` because it is the pI-6.5 charge-matched low-retardation comparator candidate with maximal competitor survival and day-5 lysogen retention under the signed gate. The high-burst/high-pI candidate failed both reservoir-preservation thresholds.

## B12 shielding and phase-boundary readout

The paired human ColE2 B12 shielding gate passed: pooled attenuation `0.9999983228700676` versus minimum `0.95`, with pooled nuclease hazard falling from `5.62590030505529e-08 s^-1` at 1 pM to `9.435365797959534e-14 s^-1` at 1 uM.

| Phase-screen group | Classification | Pooled nuclease hazard (`s^-1`) | Day-5 retention median | Mean primary induction | Mean secondary lytic kills |
|---|---|---:|---:|---:|---:|
| human ColE2 1pM | MIXED_TRANSITION | 5.62590030505529e-08 | 2.1520833333333336 | 10.5 | 218.2 |
| human ColE2 1uM | SHIELDED_BASAL | 9.435365797959534e-14 | 1.3694444444444445 | 5.5 | 127.8 |
| human ColE2 3nM | SHIELDED_BASAL | 4.470153054835122e-09 | 1.5699999999999998 | 5.4 | 175.9 |
| human ColE2 44p3nM | SHIELDED_BASAL | 3.8739834865217105e-11 | 1.2362040133779264 | 5.7 | 167.8 |
| human ColE2 kill-null 1pM | SHIELDED_BASAL | 0.0 | 1.890468227424749 | 5.9 | 152.3 |
| murine ColE2 1pM | SHIELDED_BASAL | 1.662164510803099e-07 | 4.324999999999999 | 558.4 | 328.1 |

The report remains `EXPLORATORY_TIER1`, reservoir-depletion-stratified, and barred from manuscript null or interaction claims. It co-reports primary prophage induction, lysogen-normalized `h_nuclease`/`h_spont`/`h_ros`, secondary lytic kills, and lysogenic conversions.

## Measured cost

| Quantity | Value |
|---|---:|
| Measured Batch job-duration GPU-instance-hours | 14.226251944444444 |
| Mean/max per job | 0.14226251944444446 h / 0.1594375 h |
| Theoretical wall time at measured 2x packing | 7.113125972222222 h |
| Fallback Spot estimate at $0.42/GPU-instance-hour | **$5.975025816666666** |
| Prelaunch measured-scale estimate | 14.406842 GPU-instance-hours / $6.0509 |

This is a job-duration fallback Spot estimate, not a Cost Explorer invoice reconciliation.

## Readout artifacts

| Artifact | SHA-256 |
|---|---|
| `F4A_ARMS_INDEX.json` | `4f876bd338032ffb4cd1a8eebb4ede1bd3605c3f4f40b7fbeac42d507db13bf4` |
| `WAVE_F4A_EVALUATION.json` | `c1f65c6f950aea6f68a66b3d0425c8c8597cde06465eb7b0f806df1f8708cedc` |
| `F4A_COMPARATOR_SELECTION.json` | `660e9aa9e0587983f400eac86777ec798e36a20301eb24f5639d2c85cb60864a` |
| `f4a_collection/CYCLE8_COLLECTION.json` | `2e7071507f163767abcbd6ae0ff8170977ae4faabd78a552d25c462854f89742` |
| `WAVE_F4A_FINAL_VALIDATION.json` | `3ad237bdd3de6b80286f052a514d9d0c30c97fe9fdea46e78daad92a4cdd1d4e` |

Raw `.h5`/`.h5.gz` payloads are deliberately not committed. The arm index references local extracted HDF5 paths only as evaluator inputs; the durable scientific outputs are the JSON/MD artifacts above plus the immutable S3 output objects.

## Boundary

No Wave F4b jobs, repair jobs, F2/F3 AWS Batch jobs, ECR pushes, or production F2a config/gate edits were performed. Any F4b generation/submission requires separate explicit authorization and review.
