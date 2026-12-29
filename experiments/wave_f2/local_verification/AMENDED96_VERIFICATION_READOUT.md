# Amended 96 h Wave F2 Successor Verification Readout — GO/NO-GO

**Verdict: GO under the pre-registered amended verification gates.** The fresh 96 h confirmation campaign passes **211/211 arms** with zero collection failures at execution SHA `19568a0db9032d920e5901598af5d28ae7e4140f`: L2 passes **64/64 cells** and **40/40 INV-A2 comparisons**, L3 passes all hard gates, both ensemble stationarity tests, and the paired mean-margin INV-A2 gate, and L4 passes **8/8** cross-layer arms. This is a verification-gate decision only. It is **not** authorization to launch production Wave F2a/F2b/F2c; production remains held for separate researcher approval.

The measured replicate results also expose a production-calibration sizing problem: low-supply Crypt carrying capacity is strongly branchy across seeds. The existing production plan's `n=10` base / maximum `n=15` escalation cannot realistically satisfy the locked `CI95 <= 15%` acceptance criterion in those cells. That does not alter the amended verification verdict, but it must be resolved before any Wave F2a `PatchTableV2` build is launched.

## 1. Evidence identity and provenance

- **Candidate under test:** unchanged successor implementation at `19568a0db9032d920e5901598af5d28ae7e4140f`; no solver/C++ change.
- **Candidate wrapper image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:9e5d14d300c0f55a0699f39d95f6b57e85b4ac5fd14b8cd926b4778749005476`.
- **Binary SHA-256 carried forward:** `c9f67235613f4cd3cb087370d8464573ef1901ea76d98fcaa5249b7f457be755`.
- **Selected successor coefficients:** `c_site = 1.0e13 sites/m³`, `theta_arrest = 0.030`.
- **Immutable archival oracle:** `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`; archival image `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` untouched.
- **Campaign:** launch `amended96_20261229T151237Z`, 211 AWS CPU-Spot arms on `gutibm-cpu-spot`; no GPU jobs.
- **Horizon:** all demographic arms simulated 96 h; gated equilibrium regression used 86–92 h; completion through 96 h was mandatory; 90–96 h regression is reported below as non-gating robustness evidence.
- **Committed evidence:** `ledgers/successor/amended96_launch_record.json`, `ledgers/successor/amended96_collection_ledger.json`, and `ledgers/successor/amended96_aws_execution_ledger.json`.
- **Carried-forward evidence:** PR #648 exact-state regression, enabled restart/determinism, F4a GPU exact-state non-interference, original L1 plateau selection, and Phase-1 receipt parity.

## 2. Gate scorecard

| Gate | Amended criterion | Measured | Result |
|---|---|---|---|
| L0 exact-state vs `5cef4d36` | bit-for-bit, carried forward | 40/40 comparisons in PR #648 evidence | **PASS** |
| L0 enabled restart/determinism | bit-for-bit repeat + restart, carried forward | passed in PR #648 evidence | **PASS** |
| F4a GPU non-interference | amended exact-state tolerance, carried forward | 4/4 cross pairs in PR #648 evidence | **PASS** |
| Phase-1 receipt parity | 100%, carried forward | image digest, binary hash, job definition all match | **PASS** |
| L1 plateau selection | pre-existing plateau evidence, selected pair fixed | `(1.0e13, 0.030)` from PR #648 | **PASS / carried forward** |
| L2 primary breadth + midpoints | 60/60 primary cells + 4/4 midpoint cells; hard gates + stationarity | 64/64 cell groups pass | **PASS** |
| L2 INV-A2 | 40/40 fixed-seed mean-`K_micro` comparisons | 40/40; minimum margin +1347.6 cells/mm² | **PASS** |
| L3 stochastic canary | 40 hard-passing arms + ensemble stationarity + positive paired-margin lower CI | 40/40 hard arms; paired margin CI95 `[1221.8, 2623.6]` cells/mm² | **PASS** |
| L4 F2b/F2c parity | 6 F2b + clean F2c + dead-key rejection | 8/8 pass | **PASS** |
| Collection completeness | complete L2/L3/L4 evidence required | 211/211 rows collected and evaluated | **PASS** |

## 3. L2 breadth and stationarity — measured

### 3.1 Fixed-seed cells

All 53 non-replicate fixed-seed rows passed every hard gate and the fixed-seed 86–92 h slope binary. The largest absolute fixed-seed slope was only **+0.0249 h⁻¹** (`ExposedDistal / anoxic / s=0.25`). There were no marginal fixed-seed convergence failures at the amended horizon.

The four healthy-regime midpoint arms also passed. The `ExposedProximal / healthy` `K_micro` sequence is smooth and monotone across primary knots and held-out midpoints:

| supply | 0.25 | 0.35 | 0.5 | 0.71 | 1.0 | 1.41 | 2.0 | 2.83 | 4.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K_micro` (cells/mm²) | 2589 | 4583 | 6775 | 9403 | 11105 | 13160 | 14413 | 15811 | 16883 |

### 3.2 Static replicate tier

All 11 pre-registered replicate-tier cells passed their ensemble stationarity gate; every one of the 110 replicate arms also passed the per-arm hard completion, positivity, packing, physical-rate, zero-immigration, population-stop, species-closure, and oxygen-closure gates.

| Cell | slope CI95 (86–92 h, h⁻¹) | per-seed slope range | mean `K_micro` | `K_micro` CV | `K_micro` range | final N range |
|---|---:|---:|---:|---:|---:|---:|
| Crypt / anoxic / 0.25 | `[-0.0029, +0.0252]` | `-0.027…+0.048` | 1801 | 0.775 | 503–4849 | 43–515 |
| Crypt / anoxic / 0.5 | `[+0.0001, +0.0189]` | `-0.005…+0.028` | 8622 | 1.008 | 779–22243 | 78–2054 |
| Crypt / antibiotic / 0.25 | `[+0.0027, +0.0192]` | `-0.006…+0.025` | 1363 | 0.601 | 516–3035 | 52–310 |
| Crypt / antibiotic / 0.5 | `[-0.0053, +0.0139]` | `-0.013…+0.028` | 8455 | 1.001 | 657–21533 | 57–1995 |
| Crypt / healthy / 0.25 | `[-0.0005, +0.0165]` | `-0.011…+0.028` | 1605 | 0.679 | 614–3951 | 53–407 |
| Crypt / healthy / 0.5 | `[-0.0180, +0.0127]` | `-0.052…+0.023` | 8416 | 1.020 | 570–21405 | 50–1954 |
| Crypt / inflamed / 0.25 | `[-0.0075, +0.0204]` | `-0.027…+0.025` | 2000 | 0.747 | 462–5162 | 32–539 |
| Crypt / inflamed / 0.5 | `[-0.0080, +0.0099]` | `-0.017…+0.028` | 9047 | 0.994 | 983–23694 | 84–2143 |
| ExposedDistal / healthy / 1.0 | `[-0.0036, +0.0019]` | `-0.006…+0.006` | 12751 | 0.315 | 7962–22059 | 746–2012 |
| ExposedDistal / inflamed / 0.5 | `[-0.0067, +0.0029]` | `-0.016…+0.009` | 8036 | 0.479 | 4910–17332 | 434–1527 |
| ExposedDistal / inflamed / 1.0 | `[-0.0042, +0.0058]` | `-0.011…+0.012` | 12583 | 0.311 | 8765–22079 | 775–1968 |

Two per-seed slopes exceeded the old fixed-seed binary magnitude but are correctly not hard failures under the amended replicate/ensemble gate: L2 `Crypt/healthy/s=0.5` seed `20262001` was `-0.0525 h⁻¹`, and L3 Crypt seed `20262108` was `+0.0571 h⁻¹`. Their ensemble CIs pass. This is the intended operation of the approved stochastic-stationarity amendment, not a hidden exemption.

### 3.3 Physical bounds and L2 INV-A2

Across all 203 demographic arms, maximum terminal-window `K_micro` was **23,694 cells/mm²**, far below the **65,000 cells/mm²** packing ceiling. Minimum final population was **32** cells; there were zero immigrations, zero population-stop events, zero mass-closure violations, and no invalid growth/shedding statistics.

All 40 fixed-seed L2 INV-A2 comparisons passed. The minimum margin was `ExposedProximal - Crypt = +1347.6 cells/mm²` in the inflamed `s=0.25` comparison; the minimum ExposedDistal margin was `+1431.7 cells/mm²` in the healthy `s=0.25` comparison.

## 4. L3 paired stochastic canary — measured

| Stratum | hard arms | slope CI95 (86–92 h, h⁻¹) | per-seed slope range | mean `K_micro` | `K_micro` CV |
|---|---:|---:|---:|---:|---:|
| Crypt | 20/20 | `[+0.0019, +0.0196]` | `-0.0208…+0.0571` | 1534.8 | 0.651 |
| ExposedDistal | 20/20 | `[+0.0011, +0.0138]` | `-0.0155…+0.0339` | 3457.5 | 0.573 |

Paired stochastic INV-A2 passes on the approved mean-margin criterion: mean margin **+1922.7 cells/mm²**, CI95 `[+1221.8, +2623.6]`, lower bound positive.

Per-seed realization outcomes are explicitly not hidden: **18/20** pairs were positive. The two realization-level inversions were:

| seed | Crypt `K_micro` | ExposedDistal `K_micro` | paired margin |
|---:|---:|---:|---:|
| 20262111 | 2257.1 | 2106.3 | -150.8 cells/mm² |
| 20262120 | 2585.7 | 1782.5 | -803.2 cells/mm² |

These are genuine realization-level stochastic inversions, not estimator formatting artifacts. The amended gate nevertheless passes because the paired mean margin's lower CI is positive, exactly as pre-registered.

## 5. Oxygen closure — measured

The amended end-of-step/closure contract passed in every oxygenated arm:

- final post-step oxygen grid present with **zero negative cells** in every oxygenated arm;
- minimum final oxygen-grid value **+0.000690 mol/m³**;
- cumulative oxygen `delivery_infeasible` total **0**;
- oxygen delivery retry total **0**;
- strict-zero `reaction_clip` violations **0**;
- maximum all-species clip-to-flux ratio **0.0**;
- minimum oxygen interval rationing factor **0.609** (diagnostic only).

Internal negative-delivery events remain large in the highest-biomass inflamed branches and are reported as diagnostics, exactly as required:

| Location | Internal negative-delivery events | Nonzero seeds/arms |
|---|---:|---:|
| Crypt / inflamed / s=0.5 replicate cell | 138,421,889 | 4/10 |
| ExposedDistal / inflamed / s=1.0 seed 20262208 | 2,253,522 | 1/10 |
| Crypt / inflamed / s=4.0 fixed seed | 1,117,628 | 1/1 |
| ExposedProximal / inflamed / s=4.0 fixed seed | 810 | 1/1 |
| ExposedDistal / inflamed / s=4.0 fixed seed | 494 | 1/1 |
| ExposedDistal / inflamed / s=0.5 seed 20262208 | 280 | 1/10 |
| **All demographic arms** | **141,794,623** | **9/203** |

Measured interpretation: these counts are not isolated to the original `ExposedProximal / inflamed / s=4.0` arm, but they co-occur with strictly positive end-of-step oxygen, zero infeasible delivery, zero retries, strict-zero reaction clipping, and exact mass closure. Under the researcher-approved amendment they quantify solver-internal directional-splitting stress; they are not independent hard failures. This is consistent with the PR #649 source/diagnostic record that the solver implementation is pre-existing and byte-identical between baseline and successor.

Zero-oxygen anoxic controls omit oxygen from the species table by physical design. Their oxygen-specific positivity/delivery clauses are therefore vacuous, while the mandatory final nutrient-flux species table, strict-zero all-species clip, and mass-closure evidence were present and passing in every anoxic arm.

## 6. 90–96 h robustness diagnostic — non-gating

The 90–96 h window broadly corroborates the 86–92 h result but is noisier, as expected for small-`N` stochastic realizations:

- all replicate-tier and L3 ensemble 90–96 h slope CIs remained inside `[-0.05, +0.05] h⁻¹`;
- 201/203 individual demographic rows were within the same non-gating interval;
- the two individual excursions were small-`N` Crypt rows, most notably `Crypt/healthy/s=0.5` seed `20262001` at `-0.0765 h⁻¹` while remaining extant at final `N=50`.

This diagnostic supports operational plateau behavior but also confirms that terminal demographic oscillations remain realization-level noise/branching rather than a uniquely fixed trajectory.

## 7. PatchTableV2 replicate-sizing guidance — measured implication

The important production-calibration measurement is not the slope mean; it is the carrying-capacity distribution. Low-supply Crypt populations branch across seeds into low- and high-density realizations even though both branches equilibrate. For example, `Crypt / anoxic / s=0.5` ranges from `K_micro=779` cells/mm² (`N=78`) to `22,243` cells/mm² (`N=2054`) across the 10 matched seeds; similar branching occurs in healthy and inflamed `s=0.5`.

A rough Student-t calculation for a 15% relative CI95 half-width gives these seed requirements if the production target remains the scalar mean across independent realizations:

| Measured population class | measured CV range | approximate seeds required for CI95 half-width <=15% |
|---|---:|---:|
| ExposedDistal marginal replicate cells | 0.31–0.48 | ~19–42 |
| Crypt low-supply (`s=0.25`) cells | 0.60–0.78 | ~65–105 |
| Crypt `s=0.5` cells | 0.99–1.02 | ~172–181 |
| L3 Crypt / anoxic / s=0.25 canary | 0.651 | ~75 |

These are approximate because `n=10` CV estimates are uncertain and the observed distributions are branchy/non-Gaussian. They are nevertheless sufficient to reject the current production sizing assumption: the existing escalation ceiling of `n=15` cannot meet a 15% mean-precision gate when CV is materially above ~0.27. At CV ~1, `n=15` gives a relative CI half-width of roughly 55%, not 15%.

Recommended pre-production decision: do **not** launch Wave F2a `PatchTableV2` generation under the current `n=10` base / maximum `n=15` escalation plan. Either (a) pre-register much larger cell-specific escalation for branchy Crypt knots, with cost explicitly approved, or (b) amend the calibration target to represent the realization-level branch distribution rather than only a scalar across-seed mean. Option (b) is a scientific/schema-design decision, not something this verification campaign can silently implement. This guidance is a production-calibration blocker only; it does not negate the amended verification pass.

## 8. AWS execution ledger

Measured directly from AWS Batch `startedAt`/`stoppedAt` timestamps:

| Array | Arms | Status | Measured instance-hours |
|---|---:|---|---:|
| `A96_B1_L2_REPLICATE` | 110 | 110 succeeded | 15.611 |
| `A96_B2_L2_REPLICATE_FIXED` | 53 | 53 succeeded | 11.880 |
| `A96_B3_L3_L4/plain` | 46 | 46 succeeded | 5.579 |
| `A96_B3_L3_L4/tabulated` | 2 | 1 succeeded + 1 intentional rc=2 rejection | 0.003 |
| **Total** | **211** | zero Spot losses after retry | **33.073 instance-hours / 66.147 vCPU-hours** |

One L3 arm (`array_index=38`) experienced two Spot host terminations and succeeded on the third attempt; there were zero interruption losses after retry. The tabulated dead-key arm is intentionally `rc=2`, so AWS Batch marks the child and parent array as failed even though the validation rejection is the expected pass condition. Exact AWS dollar cost is not asserted because same-day Cost Explorer allocation is not yet final; the committed execution ledger records the measured instance/vCPU hours.

## 9. Transparency — post-launch harness corrections and deviations

1. **Anoxic oxygen absence correction.** The first completed anoxic probe showed that oxygen is physically absent from the species table when epithelial oxygen, consumption, and VBF sink are all zero. Before collection/grading, the collector was corrected so oxygen-specific positivity/delivery gates are vacuous only for genuinely oxygen-free arms, while applying whenever oxygen is present. This was not relaxation of any measured failure: the approved O₂ closure contract is meaningless for a species that does not exist in the zero-oxygen control. The same pre-collection fix added a hard requirement that every arm carry a final nutrient-flux species table as closure evidence.
2. **Post-calibration RFC consistency.** After launch, the historical post-calibration acceptance text was aligned with the already approved amended oxygen-closure semantics so future `PatchTableV2` documentation does not contradict §6.8. This documentation correction does not affect confirmation grading.
3. **No solver/C++ change.** The binary and image are unchanged from the PR #648 verified candidate; no GPU job was run because F4a evidence is carried forward.
4. **Production hold.** No production Wave F2a/F2b/F2c manifest/config was edited, no production image was promoted, and no production campaign was launched.

## 10. Bottom line

Measured at `19568a0db9032d920e5901598af5d28ae7e4140f` with the pre-registered seeds above, the unchanged successor candidate satisfies the amended 96 h verification contract. The successor mechanisms produce bounded, positive, mass-closed, cross-layer-consistent populations with mean-level INV-A2 support and operational stationarity at the approved horizon.

**Gate decision: GO for amended successor-physics verification.**

**Production decision remains separate and unapproved.** Before production Wave F2a can responsibly launch, the researcher must resolve the measured Crypt branch-variance sizing problem documented in §7. Until then, production Wave F2a/F2b/F2c remains held.
