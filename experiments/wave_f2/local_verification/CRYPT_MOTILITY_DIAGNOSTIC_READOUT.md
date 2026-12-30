# Crypt-capacity / mucus-motility diagnostic readout

**Verdict: diagnostic PASS.** After the unconditional crypt carrying-capacity/confinement fix, a stratum-uniform strong mucus-motility-damping regime produces a measured passing plateau under the pre-registered screen. The recommended diagnostic successor corner for a separately pre-registered verification campaign is:

| Parameter | Recommended diagnostic value |
|---|---:|
| motility case | `SPD010_SURF0` |
| `motility.swim_speed` | `0.776e-6 m/s` |
| `surface_sensing_enabled` | `false` |
| `c_site` | `1.7e13 sites/m³` |
| `theta_arrest` | `0.045` |

This is **not** L1/L2/L3/L4 confirmation, not a release-image promotion, and not authorization for production Wave F2a/F2b/F2c. It is the pre-registered diagnostic identification of a candidate regime that is ready to be tested by a separately pre-registered verification campaign.

## 1. Evidence identity

- **Candidate source SHA:** `f4039bb0bfdfbc04bdbd5377f8b8d45f02b3be8f` on the crypt-fix branch.
- **Candidate binary SHA-256:** `b405c0bd4fbba65e0809c451ce11911ac27e98d7c38dd2b338d98d731296219d`.
- **Canonical wrapper image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:3822df70d33e93c29af950a7929c8566727b61eb0e101b89c2502609521ece5d`.
- **Batch job definition:** `gutibm-successor-cpu-f4039bb0:1`.
- **Receipt verification:** 6/6 checks passed in `ledgers/cryptdiag/candidate_receipt_verification_f4039bb0.json`.
- **Committed scan evidence:** `ledgers/cryptdiag/scan_collection_ledger_v1.json`, `scan_mechanism_diagnostics_v1.json`, and `cryptdiag_aws_execution_ledger_v1.json`.
- **Immutable archival `release-v2.0.0` image:** untouched and never retagged.

## 2. Pre-registered screen scorecard

The scan covered 16 combinations: four motility cases × two `c_site` values × two `theta_arrest` values, each over three strata, two oxygen regimes, three supplies, and five seeds (`1440` diagnostic arms). All 1440 rows passed the amended per-arm hard gates. The combination-level result is:

| Motility / coefficients | cells | INV-A2 | dynamic range | worst cell CV | lowest INV-A2 CI95 lower | verdict |
|---|---:|---:|---:|---:|---:|---|
| `SPD010_SURF0`, `c_site=1.0e13`, `theta=0.015` | 18/18 | 12/12 | 4/4 | 0.197 | +75 cells/mm² | **PASS** |
| `SPD010_SURF0`, `c_site=1.0e13`, `theta=0.045` | 18/18 | 12/12 | 4/4 | 0.214 | +775 cells/mm² | **PASS** |
| `SPD010_SURF0`, `c_site=1.7e13`, `theta=0.015` | 18/18 | 10/12 | 4/4 | 0.190 | -82 cells/mm² | FAIL |
| `SPD010_SURF0`, `c_site=1.7e13`, `theta=0.045` | 18/18 | 12/12 | 4/4 | 0.189 | **+1712 cells/mm²** | **PASS — recommended** |
| `SPD010_SURF30F10`, all four coefficient pairs | 65/72 total | 7/48 total | 16/16 total | up to 0.441 | negative | FAIL |
| `SPD100_SURF0`, all four coefficient pairs | 71/72 total | 48/48 | 0/16 total | up to 0.216 | positive but supply-flat | FAIL |
| `SPD100_SURF30F10`, all four coefficient pairs | 72/72 total | 48/48 | 0/16 total | up to 0.068 | positive but supply-flat | FAIL |

Thus the diagnostic does not rest on one isolated corner: three of four strong-damping/no-surface-sensing coefficient pairs pass the full screen. The recommended pair is the strongest passing corner by the minimum paired INV-A2 CI95 lower bound. The lower-`c_site`/lower-`theta` passing pair is much closer to zero margin (+75 cells/mm² lower CI95), so it is not preferred as the first verification target.

## 3. Recommended-corner measured results

For `SPD010_SURF0`, `c_site=1.7e13`, `theta_arrest=0.045`:

| Screen | Measured result | Gate |
|---|---:|---|
| Complete hard/stationary cells | 18/18 | pass |
| Positive paired INV-A2 comparisons | 12/12 | pass |
| Dynamic-range comparisons | 4/4 | pass |
| Minimum mean `K(4.0)/K(0.25)` | 4.33× | pass, screen minimum 1.5× |
| Worst between-seed cell CV | 0.189 | pass, maximum 0.25 |
| Maximum mean-cell `K_micro` | 25,023 cells/mm² | pass, 0.385× the 65,000 cells/mm² packing ceiling |
| Maximum per-arm `K_micro` in this combination | 25,586 cells/mm² | pass |
| Maximum `n_in_crypt` | exactly 50 in all scan arms | pass, cap 50 |
| Minimum final population in scan | 27 | pass, no `<20` collapse |
| Maximum absolute terminal slope in this combination | 0.0362 h⁻¹ per arm; ensemble CI95 inside ±0.05 h⁻¹ in all 18 cells | pass |

Dynamic-range means at the recommended corner are 4.33× (`ExposedDistal`, anoxic), 4.77× (`ExposedDistal`, healthy DtN), 4.35× (`ExposedProximal`, anoxic), and 4.70× (`ExposedProximal`, healthy DtN). All per-seed ratios are at least 3.64×.

The weakest recommended-corner INV-A2 comparison remains clearly positive: `ExposedDistal - Crypt`, healthy DtN, `s=0.25`, paired mean `+2916 cells/mm²`, CI95 lower `+1712 cells/mm²`, with all five seeds positive.

## 4. Crypt-capacity fix validation — measured

The crypt defect measured after PR #653 is absent in this scan. Across all 1440 diagnostic arms, `max(n_in_crypt)` is exactly `50`, the configured `crypt_carrying_capacity`; the canary also showed `max(n_in_crypt)=50` in all 20 operational seeds. There are zero crypt-capacity hard-gate failures. High-supply Crypt populations can still grow outside the crypt through extruded daughters, but the immune in-crypt compartment itself no longer exceeds capacity.

The regression suite covers division-at-capacity extrusion, below-capacity retention, motility confinement, determinism, and checkpoint/restart parity. Before AWS launch, the MPICH build completed with zero compiler warnings; the full local CTest run passed 203/203 executed tests (excluding the local `mpi_four_rank` harness/runtime mismatch), and the full Python test suite passed 901 tests.

## 5. Mechanistic readout

Measured facts:

1. **Undamped mucus swimming remains supply-blind.** At `SPD100_SURF0`, `c_site=1.7e13`, `theta=0.045`, representative healthy-DtN `ExposedDistal` mean terminal population changes only from 224 at `s=0.25` to 249 at `s=4.0`; `K_micro` changes only from 2510 to 2800 cells/mm². At tight supply, washout/divisions is 0.980. This reproduces the PR #653 supply-flat failure mode even though crypt capacity is fixed.
2. **Strong damping without surface sensing restores supply-responsive exposed populations.** At the recommended corner, healthy-DtN `ExposedDistal` mean terminal population rises from 506 at `s=0.25` to 2222 at `s=4.0`, and mean `K_micro` rises from 5285 to 24,532 cells/mm². Mean z rises from 40.3 µm to 53.7 µm, showing that the dense state is not simply a near-epithelial monolayer.
3. **Strong epithelial surface sensing over-retains the dense state.** Adding `SURF30F10` to strong damping raises healthy-DtN `ExposedDistal` tight-supply mean `K_micro` to 50,922 cells/mm² and lowers mean z to 14.6 µm; Crypt tight-supply mean `K_micro` reaches 56,018 cells/mm². Those cases have high dynamic ratios but fail because the exposed-minus-Crypt ordering is inverted and several cells exceed variance/stationarity limits.
4. **Surface sensing with undamped speed still does not solve responsiveness.** `SPD100_SURF30F10` has positive INV-A2 and low CV, but mean supply dynamic ratios remain only about 1.1-1.3×, so it fails the core supply-response requirement.

Inference, separated from the gate evidence: the diagnostic pattern is consistent with mucus swimming speed controlling exposed-stratum residence time. Undamped swimmers are exported before carbon supply can differentiate accumulation; strong effective damping allows density to accumulate in proportion to supply; adding a strong near-epithelial speed floor then over-concentrates both exposed and crypt-associated populations near the boundary and recreates inversion through retention rather than crypt-capacity overflow.

The `0.776 µm/s` value remains a pre-declared effective-exploration sensitivity bound, not a directly sourced mean instantaneous flagellar-speed calibration. The pass is evidence that this stratum-uniform model hook can produce the required ecology; it is not yet literature calibration of the numerical speed. A future explicit mucin-trapping/rheology model may be scientifically preferable, but no such new physics was added or smuggled into this diagnostic.

## 6. Closure and execution evidence

AWS execution completed cleanly. The combined canary plus scan ledger records 1460/1460 arms succeeded, zero Batch failures, 1465 container attempts, five Spot interruptions retried cleanly, 149.836 instance-hours, and 299.672 vCPU-hours. Exact dollar cost is not asserted.

Across all 1440 scan rows:

- 1440/1440 rows pass all per-arm hard gates.
- Final populations are all at least 27; there are zero population-floor failures.
- `max(n_in_crypt)=50` everywhere.
- Strict-zero clipping violations: 0.
- Maximum all-species clip-to-flux ratio: 0.
- Oxygen-delivery-infeasible nonzero arms: 0.
- Internal negative-O₂ excursion events: 0.
- In oxygenated regimes, minimum terminal grid O₂ is `5.658e-4 mol/m³`, with zero negative terminal cells.

## 7. Caveats carried into verification design

1. **48 h passes the pre-registered stationarity screen, but low-supply exposed strata still have positive mean terminal drift.** At the recommended corner the largest low-supply exposed mean terminal slopes are about `+0.014` to `+0.018 h⁻¹`, within the broad ±0.05 h⁻¹ diagnostic tolerance but not zero. Verification should therefore measure horizon sensitivity rather than assume 48 h is final.
2. **`theta=0.045` permits higher density than low-theta corners.** The recommended pair remains far below the packing ceiling (maximum mean-cell 25,023 cells/mm², 0.385× ceiling), but it is not the sparsest passing pair. It is recommended because its INV-A2 margins are statistically strongest, not because it minimizes density.
3. **The high-adhesion/low-theta strong-damping corner fails.** `SPD010_SURF0`, `c_site=1.7e13`, `theta=0.015` passes cells and dynamic range but only 10/12 INV-A2 comparisons because seed-dependent low-supply margins cross zero. This is evidence of a bounded plateau, not proof that every strong-damping coefficient pair is safe.
4. **`mucin_drag` remains untested.** It was excluded because enabling the current mucin species also changes dynamic mucin carbon liberation, confounding motility and nutrient-source physics. It remains a follow-up mechanistic refinement candidate.
5. **`energy_taxis` remains enabled in all scan arms.** The scan does not measure energy-taxis sensitivity independently.

## 8. Recommendation

Proceed to a **new, separately pre-registered L1/L2/L3/L4 verification campaign** for exactly:

`SPD010_SURF0` + `c_site=1.7e13` + `theta_arrest=0.045`,

with explicit horizon sensitivity around 48 h before any production replicate-sizing decision. Do not treat this diagnostic as confirmation. No L2/L3/L4 confirmation array, release promotion, or production Wave F2a/F2b/F2c campaign was launched here.
