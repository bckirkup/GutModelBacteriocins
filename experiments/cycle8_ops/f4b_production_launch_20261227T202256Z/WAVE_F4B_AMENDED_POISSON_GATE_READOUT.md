# Wave F4b amended Poisson-gate readout

## Verdict

**PASSED under the amended Poisson telemetry reconciliation gate.** Re-running `evaluate-f4b` on the already collected, hash-validated production artifacts from launch `20261227T202256Z` returned `passed=true` with zero gate failures, and `F4B_PROPHAGE_HAZARD_HANDOFF.json` now carries status **`CALIBRATED_POST_WAVE_F4`**.

This is explicitly a **post hoc statistical-gate amendment**, not a new simulation result and not a retroactive claim that the original predeclared gate passed. The original production readout remains historically valid: under the earlier unadjusted exact-Poisson hard gates it failed on one per-arm prophage test and one pooled-cell SOS test. This amendment documents and implements the requested separation of global/dispersion calibration from family-wise outlier detection, then re-evaluates the unchanged production measurements.

No AWS Batch jobs, repairs, replacements, checkpoint runs, extra arms, new simulations, C++ changes, ECR pushes, or production F2a/F4b configuration edits were performed.

## Amended gate definition

The amended gate has two distinct components:

1. **Global/dispersion calibration** — hard gates:
   - grand-total Poisson z-score per channel across active per-arm tests must satisfy `|z| <= 3.0`;
   - each active producer-state x treatment x B12 cell x channel must pass Pearson chi-square goodness-of-fit with `p >= 0.01`;
   - cumulative expected events must exactly match the independently summed per-output-interval expected events within relative tolerance `1e-12`.
2. **Family-wise outlier detection** — hard gates:
   - Holm-Bonferroni step-down correction at FWER `alpha=0.01` (reject when adjusted `p <= alpha`) across **all active per-arm prophage and SOS tests as one family**;
   - Holm-Bonferroni step-down correction at FWER `alpha=0.01` (same rejection rule) across **all active pooled-cell prophage and SOS tests as a second family**;
   - unadjusted exact-Poisson and z-score flags are retained as diagnostic warnings only and are not hard failures unless they survive the applicable Holm correction.

A test is active when `expected > 0` or `observed > 0`; degenerate `expected=0, observed=0` tests are inactive. For the cell-level Pearson chi-square test, degrees of freedom equal the number of active replicate tests because the expected means are model-specified rather than fitted from the observed counts. The two Holm families combine prophage and SOS tests so that the channel count itself does not multiply uncontrolled false-positive risk.

## Input artifacts and provenance boundary

The evaluator input was the existing `F4B_ARMS_INDEX.json` joined to the strict collection of the already archived production S3 artifacts. The prior independent final validation remains unchanged and passed: 280/280 readout-valid arms, exact execution SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`, exact immutable image digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`, `host_forced_delivery` in 280/280 arms, clean conservation, continuous 10-day horizons, zero wrong-job mismatches, zero repairs, and zero checkpoints.

| Input artifact | SHA-256 |
|---|---|
| `F4B_ARMS_INDEX.json` | `2366bd6aaec0cc91793735a15f0cefd81bc60d4a2a01ad6a89a4b3f557802695` |
| `f4b_collection/CYCLE8_COLLECTION.json` | `e45ba348d6e684449ad883c23d130435c90be23377a64493cb9d48c05046b359` |
| `WAVE_F4B_FINAL_VALIDATION.json` | `e1ce8ce1ce5488523958063be65d542ad39cd08c116df55d097b000167454781` |
| `manifest_f4b_primary.json` | `8c3b4ba79f64dfa76f0fe811158e788d90325e574f0c4c4c704bc9ef55149831` |
| `manifest_f4b_interaction.json` | `9ef46a16d9ecdeab15b9751a7e8c5a05129d15f783aa68adda8babef65f2d669` |

Raw `.h5`/`.h5.gz` files remain uncommitted.

## Amended-gate results

| Gate component | Result |
|---|---:|
| Overall amended Poisson reconciliation | **PASS** |
| Grand-total prophage observed / expected | 2785 / 2829.870576755762 |
| Grand-total prophage z | -0.8434869446876455 |
| Grand-total SOS observed / expected | 19043 / 19171.96436917213 |
| Grand-total SOS z | -0.9314004245112403 |
| Active per-arm tests | 540 prophage+SOS tests (280 prophage, 260 SOS) |
| Inactive degenerate per-arm tests | 20 SOS tests |
| Exact integral consistency | prophage 280/280 pass; SOS 280/280 pass; max abs diff 2.842170943040401e-14 / 1.7053025658242404e-13 |
| Active pooled-cell tests | 27 |
| Inactive degenerate pooled-cell tests | 1 |
| Active cell-level chi-square tests | 27 |
| Minimum cell-level chi-square p | 0.04827879989393939 (`inducible_lysogen:cole2:1uM`, prophage) |
| Per-arm Holm rejections | 0 |
| Pooled-cell Holm rejections | 0 |
| Unadjusted diagnostic warnings | 2 |

## Multiplicity-adjusted treatment of the original flags

The two original exact-Poisson hard failures are preserved as unadjusted diagnostic warnings but do **not** survive the amended family-wise correction:

| Warning | Unadjusted p | Holm-adjusted family result |
|---|---:|---:|
| Per-arm prophage, `f4b_interaction_indlys_cole2_1uM_s20280515`, obs=21 vs exp=9.85055224588569 | 0.0019014247974307185 | not rejected; minimum Holm-adjusted per-arm p = 1.0 across 540 active tests |
| Pooled SOS, `inducible_lysogen:matched_non_dnase_comparator:1uM`, obs=1767 vs exp=1657.286679331742 | 0.007415238137323511 | not rejected; adjusted p = 0.2002114297077348 across 27 active pooled-cell tests |

These remain diagnostics that should be examined in any future mechanistic or model-misspecification analysis. They are not hidden or erased.

## Calibrated Layer-3 hazard handoff

`F4B_PROPHAGE_HAZARD_HANDOFF.json` now reports **`CALIBRATED_POST_WAVE_F4`** under the amended gate. The principal calibrated quantities are unchanged measurements from the production artifacts:

| Quantity | Value |
|---|---:|
| `h_nuclease_1pM_per_s` | 6.330470032686596e-08 |
| bootstrap 95% CI for `h_nuclease_1pM_per_s` | [5.2319301467518174e-08, 7.395045151069871e-08] |
| `h_nuclease_1uM_per_s` | 9.690061644411517e-14 |
| `h_spont_per_s` | 1.1999999999999012e-07 |
| `h_ros_per_s` | 0.0 |
| `h_total_1pM_per_s` | 1.8330470032685602e-07 |
| `h_total_1uM_per_s` | 1.2000009690060793e-07 |
| B12 shielding attenuation | 0.9999984692982362 |
| paired arms at each B12 level | 20 |

## Re-evaluation command

```bash
PYTHONPATH=experiments:python python/.venv311/bin/python experiments/wave_f4/orchestrate.py evaluate-f4b \
  --arms-index experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/F4B_ARMS_INDEX.json \
  --manifest experiments/wave_f4/prelaunch_cycle8/f4b/manifest_f4b_primary.json \
    experiments/wave_f4/prelaunch_cycle8/f4b/manifest_f4b_interaction.json \
  --output experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/WAVE_F4B_EVALUATION_AMENDED_GATE.json \
  --hazard-handoff-output experiments/cycle8_ops/f4b_production_launch_20261227T202256Z/F4B_PROPHAGE_HAZARD_HANDOFF.json \
  --n-bootstrap 2000 \
  --upstream-git-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --ecr-image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f
```

## Output artifact hashes

| Output artifact | SHA-256 |
|---|---|
| `WAVE_F4B_EVALUATION_AMENDED_GATE.json` | `b783b63b4c4fbeca2de0da3ab38eda1c7803a191f34bf2ac8e2860365ec88ce8` |
| `F4B_PROPHAGE_HAZARD_HANDOFF.json` | `fd7a39edf432a62bb328d307f5f98f6beb7ecc793961f6a88230f3d0ae5613ac` |

The original evaluation and readout remain in git history and in the current tree for audit: `WAVE_F4B_EVALUATION.json` SHA-256 `bea93b35a86be64d9c6ad9335fd379d1362857ba12aa4c8a8cf149c8449ccb54` and `WAVE_F4B_FINAL_READOUT.md` SHA-256 `600396d87507bd3fa48b699ac7a444f8fe05ae78db6a1b9a000b1598ce6d8ff7`. The superseded rejected hazard handoff remains in git history with SHA-256 `7315bef7b6db6907c16a9627a46c529653d67494b517085c2eca3e08e3a101a6`.

## Boundary and interpretation

This readout authorizes the calibrated hazard artifact for the next explicitly reviewed Layer-3 sensitivity step only insofar as the amended statistical gate is accepted. Because the amendment postdates the production data, downstream manuscripts or confirmatory claims should disclose it as an amended analysis gate rather than presenting it as the original fully predeclared analysis. No additional AWS launch or downstream campaign step is authorized by this readout.
