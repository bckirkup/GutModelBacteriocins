# Crypt-capacity / mucus-motility diagnostic readout

**Verdict: diagnostic PASS.** After the unconditional crypt carrying-capacity/confinement fix and the post-review delivery-state corrections, a stratum-uniform strong mucus-motility-damping regime produces a measured passing plateau under the pre-registered screen. The recommended diagnostic successor corner for a separately pre-registered verification campaign is:

| Parameter | Recommended diagnostic value |
|---|---:|
| motility case | `SPD010_SURF0` |
| `motility.swim_speed` | `0.776e-6 m/s` |
| `surface_sensing_enabled` | `false` |
| `c_site` | `1.7e13 sites/m³` |
| `theta_arrest` | `0.045` |

This is **not** L1/L2/L3/L4 confirmation, not a release-image promotion, and not authorization for production Wave F2a/F2b/F2c. It is the pre-registered diagnostic identification of a candidate regime that is ready to be tested by a separately pre-registered verification campaign.

## 1. Evidence identity

- **Decision-grade candidate source SHA:** `410ae01cefe5cd626af3f61763815d7cd84f8fc4`.
- **Candidate binary SHA-256:** `a72395b419afbe2b401bd0dd0f871eb91dcabcb69b56a3f750a29c612bda5a9d`.
- **Canonical wrapper image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:6b0ff5b77a931daf0a2ea6c353e29a33a207ec713b82f00386724bea8b6f6ff6`.
- **Batch job definition:** `gutibm-successor-cpu-410ae01c:1`.
- **Receipt verification:** 6/6 checks passed in `ledgers/cryptdiag/candidate_receipt_verification_410ae01c.json`.
- **Decision-grade committed scan evidence:** `ledgers/cryptdiag/scan_collection_ledger_v2.json`, `scan_mechanism_diagnostics_v2.json`, and `cryptdiag_aws_execution_ledger_v2.json`.
- **Immutable archival `release-v2.0.0` image:** untouched and never retagged.

The `_v1` ledgers are retained as immutable preliminary audit evidence only. They used the pre-review `f4039bb0` candidate. Devin Review subsequently identified real delivery-state defects in division: daughters inherited pending carbon/oxygen delivery requests and, in delivery mode, unfunded newborn `pending_biomass`/`mu_realized`. Those defects were fixed before the `410ae01c` candidate. Because the diagnostic uses spatial delivery mode, the `_v1` scan is superseded and is not decision-grade evidence for the final physics.

## 2. Pre-registered screen scorecard

The post-review scan covered 16 combinations: four motility cases × two `c_site` values × two `theta_arrest` values, each over three strata, two oxygen regimes, three supplies, and five seeds (`1440` diagnostic arms). All 1440 rows passed the amended per-arm hard gates. The combination-level result is:

| Motility / coefficients | cells | INV-A2 | dynamic range | worst cell CV | lowest INV-A2 CI95 lower | verdict |
|---|---:|---:|---:|---:|---:|---|
| `SPD010_SURF0`, `c_site=1.0e13`, `theta=0.015` | 18/18 | 9/12 | 4/4 | 0.244 | -61 cells/mm² | FAIL |
| `SPD010_SURF0`, `c_site=1.0e13`, `theta=0.045` | 18/18 | 12/12 | 4/4 | 0.210 | +1097 cells/mm² | **PASS** |
| `SPD010_SURF0`, `c_site=1.7e13`, `theta=0.015` | 17/18 | 11/12 | 4/4 | 0.254 | -311 cells/mm² | FAIL |
| `SPD010_SURF0`, `c_site=1.7e13`, `theta=0.045` | 18/18 | 12/12 | 4/4 | 0.168 | **+1579 cells/mm²** | **PASS — recommended** |
| `SPD010_SURF30F10`, all four coefficient pairs | 68/72 total | 9/48 total | 16/16 total | up to 0.394 | negative | FAIL |
| `SPD100_SURF0`, all four coefficient pairs | 70/72 total | 48/48 | 0/16 total | up to 0.198 | positive but supply-flat | FAIL |
| `SPD100_SURF30F10`, all four coefficient pairs | 72/72 total | 48/48 | 0/16 total | up to 0.092 | positive but supply-flat | FAIL |

Thus the post-review diagnostic still passes, but the measured plateau is narrower than in the superseded pre-review scan: exactly two combinations pass, both at `theta_arrest=0.045` in the `SPD010_SURF0` strong-damping/no-surface-sensing family. The recommended pair is the strongest passing corner by the minimum paired INV-A2 CI95 lower bound. The lower-adhesion passing pair is also positive (`+1097 cells/mm²` minimum lower CI95) but is not preferred as the first verification target.

## 3. Recommended-corner measured results

For `SPD010_SURF0`, `c_site=1.7e13`, `theta_arrest=0.045`:

| Screen | Measured result | Gate |
|---|---:|---|
| Complete hard/stationary cells | 18/18 | pass |
| Positive paired INV-A2 comparisons | 12/12 | pass |
| Dynamic-range comparisons | 4/4 | pass |
| Minimum mean `K(4.0)/K(0.25)` | 4.40× | pass, screen minimum 1.5× |
| Worst between-seed cell CV | 0.168 | pass, maximum 0.25 |
| Maximum mean-cell `K_micro` | 25,085 cells/mm² | pass, 0.386× the 65,000 cells/mm² packing ceiling |
| Maximum per-arm `K_micro` in this combination | 25,354 cells/mm² | pass |
| Maximum `n_in_crypt` | exactly 50 in all scan arms | pass, cap 50 |
| Minimum final population in this combination | 216 | pass |
| Maximum absolute terminal slope in this combination | 0.0295 h⁻¹ per arm; ensemble CI95 inside ±0.05 h⁻¹ in all 18 cells | pass |

Dynamic-range means at the recommended corner are 4.40× (`ExposedDistal`, anoxic), 4.87× (`ExposedDistal`, healthy DtN), 4.42× (`ExposedProximal`, anoxic), and 4.76× (`ExposedProximal`, healthy DtN). All per-seed ratios are at least 3.85×.

The weakest recommended-corner INV-A2 comparison remains clearly positive: `ExposedProximal - Crypt`, healthy DtN, `s=0.25`, paired mean `+2818 cells/mm²`, CI95 lower `+1579 cells/mm²`, with all five seeds positive.

## 4. Crypt-capacity fix validation — measured

The crypt defect measured after PR #653 is absent in this scan. Across all 1440 diagnostic arms, `max(n_in_crypt)` is exactly `50`, the configured `crypt_carrying_capacity`; the post-review canary also showed `max(n_in_crypt)=50` in all 20 operational seeds. There are zero crypt-capacity hard-gate failures. High-supply Crypt populations can still grow outside the crypt through extruded daughters, but the immune in-crypt compartment itself no longer exceeds capacity.

The regression suite covers division-at-capacity extrusion, below-capacity retention, motility confinement, determinism, checkpoint/restart parity, newborn delivery-state reset, and global multi-rank crypt capacity/vacancy accounting. CI for execution SHA `410ae01c` was green before the post-review candidate build and scan.

## 5. Mechanistic readout

Measured facts:

1. **Undamped mucus swimming remains supply-blind.** At `SPD100_SURF0`, `c_site=1.7e13`, `theta=0.045`, representative healthy-DtN `ExposedDistal` mean terminal population changes only from 231 at `s=0.25` to 250 at `s=4.0`; `K_micro` changes only from 2479 to 2761 cells/mm² (1.11×). At tight supply, mean washout/divisions is 0.980. This reproduces the PR #653 supply-flat failure mode even though crypt capacity is fixed.
2. **Strong damping without surface sensing restores supply-responsive exposed populations.** At the recommended corner, healthy-DtN `ExposedDistal` mean terminal population rises from 527 at `s=0.25` to 2240 at `s=4.0`, and mean `K_micro` rises from 5136 to 24,774 cells/mm². Mean z rises from 40.9 µm to 54.5 µm, showing that the dense state is not simply a near-epithelial monolayer.
3. **Strong epithelial surface sensing over-retains the dense state.** Adding `SURF30F10` to strong damping raises healthy-DtN `ExposedDistal` tight-supply mean `K_micro` to 51,176 cells/mm² and lowers mean z to 14.2 µm at the high-adhesion/high-theta corner; Crypt tight-supply mean `K_micro` reaches 56,307 cells/mm² with mean z 4.7 µm. Those cases have high dynamic ratios but fail because the exposed-minus-Crypt ordering is inverted and several cells exceed variance/stationarity limits.
4. **Surface sensing with undamped speed still does not solve responsiveness.** `SPD100_SURF30F10` has positive INV-A2 and low CV, but mean supply dynamic ratios remain only about 1.05-1.29×, so it fails the core supply-response requirement.

Inference, separated from the gate evidence: the diagnostic pattern is consistent with mucus swimming speed controlling exposed-stratum residence time. Undamped swimmers are exported before carbon supply can differentiate accumulation; strong effective damping allows density to accumulate in proportion to supply; adding a strong near-epithelial speed floor then over-concentrates both exposed and crypt-associated populations near the boundary and recreates inversion through retention rather than crypt-capacity overflow.

The `0.776 µm/s` value remains a pre-declared effective-exploration sensitivity bound, not a directly sourced mean instantaneous flagellar-speed calibration. The pass is evidence that this stratum-uniform model hook can produce the required ecology; it is not yet literature calibration of the numerical speed. A future explicit mucin-trapping/rheology model may be scientifically preferable, but no such new physics was added or smuggled into this diagnostic.

## 6. Closure and execution evidence

AWS execution completed cleanly. The combined post-review canary plus scan ledger records 1460/1460 arms succeeded, zero Batch failures, 1460 container attempts, zero Spot interruptions, zero retried arms, 149.315 instance-hours, and 298.630 vCPU-hours. Exact dollar cost is not asserted.

Across all 1440 post-review scan rows:

- 1440/1440 rows pass all per-arm hard gates.
- Final populations are all at least 23; there are zero population-floor failures.
- `max(n_in_crypt)=50` everywhere.
- Strict-zero clipping violations: 0.
- Maximum all-species clip-to-flux ratio: 0.
- Oxygen-delivery-infeasible nonzero arms: 0.
- Internal negative-O₂ excursion events: 0.
- In oxygenated regimes, minimum terminal grid O₂ is `5.968e-4 mol/m³`, with zero negative terminal cells.

## 7. Caveats carried into verification design

1. **48 h passes the pre-registered stationarity screen, but low-supply exposed strata still have positive terminal drift.** At the recommended corner, the largest low-supply exposed ensemble mean terminal slope is `+0.0217 h⁻¹` (`ExposedProximal`, healthy DtN, `s=0.25`), with CI95 `+0.0141` to `+0.0292 h⁻¹`. This is inside the broad ±0.05 h⁻¹ diagnostic tolerance but is not statistically indistinguishable from zero. Verification must measure horizon sensitivity rather than assume 48 h is final.
2. **The passing plateau is bounded, not broad.** Only the two `theta=0.045` strong-damping/no-surface-sensing pairs pass. The high-adhesion/low-theta corner has only 17/18 passing cells, worst CV 0.254, and one healthy-DtN `s=0.5` `ExposedProximal-Crypt` margin with paired mean `+1367 cells/mm²` but CI95 lower `-311 cells/mm²` (4/5 seeds positive).
3. **`theta=0.045` permits higher density than low-theta corners.** The recommended pair remains far below the packing ceiling (maximum mean-cell 25,085 cells/mm², 0.386× ceiling), but it is not the sparsest scanned pair. It is recommended because its INV-A2 margins are statistically strongest, not because it minimizes density.
4. **Surface-sensing failures approach the packing ceiling.** The highest failed-combination mean-cell density is 56,772 cells/mm² and the scan-wide maximum single-arm density is 57,203 cells/mm². These remain below the 65,000 cells/mm² ceiling but are mechanistically over-retentive.
5. **`mucin_drag` remains untested.** It was excluded because enabling the current mucin species also changes dynamic mucin carbon liberation, confounding motility and nutrient-source physics. It remains a follow-up mechanistic refinement candidate.
6. **`energy_taxis` remains enabled in all scan arms.** The scan does not measure energy-taxis sensitivity independently.

## 8. Recommendation

Proceed to a **new, separately pre-registered L1/L2/L3/L4 verification campaign** for exactly:

`SPD010_SURF0` + `c_site=1.7e13` + `theta_arrest=0.045`,

with explicit horizon sensitivity around 48 h before any production replicate-sizing decision. Do not treat this diagnostic as confirmation. No L2/L3/L4 confirmation array, release promotion, or production Wave F2a/F2b/F2c campaign was launched here.
