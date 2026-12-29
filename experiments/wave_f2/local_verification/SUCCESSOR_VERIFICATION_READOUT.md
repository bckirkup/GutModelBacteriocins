# Wave F2 Successor-Physics Verification Readout — GO/NO-GO

**Verdict: NO-GO per the pre-registered release gates as written.** Gates L2 and L3 fail their exact pass thresholds (L2 primary 55/60 cells vs required 60/60; L3 canary 37/40 seeds vs required 40/40). Per RFC §8 and the campaign plan, no gate relaxation, re-execution, or masking was applied. The measured failure structure is documented in full below: it is qualitatively different from the PR #641 mechanism failure — the successor mechanisms demonstrably produce bounded, INV-A2-respecting, cross-layer-consistent populations, and the gate failures are marginal terminal-window drift in converging-but-not-converged transients plus one localized oxygen-closure excursion arm.

- **Candidate under test:** merged successor implementation at `19568a0db9032d920e5901598af5d28ae7e4140f` (PR #646 lineage), image `gutibm@sha256:9e5d14d300c0f55a0699f39d95f6b57e85b4ac5fd14b8cd926b4778749005476` (tag `candidate-wave-f2-successor-19568a0d-wrapper`), binary sha256 `c9f67235613f4cd3cb087370d8464573ef1901ea76d98fcaa5249b7f457be755`.
- **Baseline oracle:** immutable `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` (archival image `sha256:31b7ab35...`, untouched throughout).
- **Campaign:** 248 AWS CPU-Spot arms in three batches, launch `launch_20261229T010319Z`, all jobs terminal within ~75 minutes; zero Spot-interruption losses after retry.
- **Ledgers:** `ledgers/successor/` — exact-state, enabled-restart, GPU, receipt, launch records, and per-batch collection ledgers.

## 1. Gate scorecard

| Gate | Criterion (pre-registered) | Measured | Result |
|---|---|---|---|
| L0 exact-state vs `5cef4d36` | bit-for-bit, all CPU fixtures | 40/40 comparisons pass across all 8 fixtures incl. np4, F2b live-inherit, both F2c smokes; dead-key rejections correct (plain rc=0 vs explicit-false rc=2) | **PASS** |
| L0 enabled restart/determinism | bit-for-bit repeat + restart-split | pass at c_site 1.35e13, theta 0.045 | **PASS** |
| F4a GPU non-interference | amended gate (§6.1) | 4/4 cross pairs within bound; zero structural/integer/counter diffs; CPU parity 40/40 | **PASS (amended)** |
| Phase-1 receipt parity | 100% | binary sha256, image digests, jobdef all match | **PASS** |
| L1 plateau | >= 3 passing pairs, >= 1 edge-adjacent | 5/9 pairs pass, contiguous 4-pair block; selected (1.0e13, 0.03) with 2 edge-adjacent neighbors | **PASS** |
| L2 primary breadth | 60/60 cells + INV-A2 40/40 | 55/60 cells; INV-A2 40/40 | **FAIL** |
| L2 midpoints | 4/4 + monotone bracketing | 4/4; K monotone 2273 -> 4852 -> 10379 -> 14362 cells/mm² across s = 0.35/0.71/1.41/2.83 | **PASS** |
| L2a OFAT tails | report matrix; cliff fragility -> NO-GO | 53/64 pass; no cliff-like instability (§4) | report |
| L3 canary | 40/40 seeds survival + stationarity | 37/40; paired INV-A2 20/20 | **FAIL** |
| L4 F2b/F2c parity | 6/6 F2b inherit + F2c smoke rc=0 + dead-key rc=2 | 8/8 pass (dead-key arm correctly exits rc=2 naming all three key families) | **PASS** |

## 2. What the campaign establishes positively (measured)

These are the properties the successor RFC was designed to produce, and all are measured in the collected artifacts:

1. **INV-A2 holds everywhere.** 40/40 L2 contexts (ExposedProximal >= Crypt and ExposedDistal >= Crypt across all 4 oxygen regimes x 5 primary knots) and 20/20 paired L3 canary seeds. In L1 the invariant holds in all 9 coefficient pairs with margins +1089 to +1992 cells/mm². The PR #641 capture-asymmetry reversal (24/24 low-supply inversions) is absent at every measured context.
2. **Populations are stationary or converging, bounded far below packing.** Across all 248 arms the maximum observed K_micro is ~24,500 cells/mm² vs the 65,000 packing bound; there is no overpacking anywhere (PR #641 reached 615,000).
3. **Carrying capacity scales with supply monotonically and physically.** L2 K(s=4)/K(s=0.25) ratios span 7.3x–13.8x; midpoint knots bracket smoothly and monotonically.
4. **Plateaus are geometric crowding arrests, not carbon-diffusion artifacts.** The mandated z-resolved carbon diagnostic at s = 4.0/anoxic (18/18 L1 arms) shows vertically flat carbon profiles at t = 24 h (epithelial-to-top ratio 1.0006 Crypt, 0.9987 ExposedDistal at the selected pair) — carbon is nowhere diffusion-limited at plateau, so the arrest is the intended 2D projected crowding mechanism.
5. **Saturating adhesion behaves as designed.** Attached fraction is 53–63% at low supply (sparse populations, unsaturated sites) and falls to 6–7% at high supply (large populations, Langmuir-saturated sites) — the intended B_max saturation signature, not a defect.
6. **Cross-layer parity is clean.** All 6 F2b live-inherit microscopy arms pass with live_physics_mode="inherit"; the pure-tabulated F2c smoke runs clean and the explicit-false dead-key arm fails closed with rc=2 naming mucosal_adhesion/mucosal_retention/space_limited_growth.
7. **Non-interference is exact.** 40/40 bit-for-bit exact-state comparisons vs `5cef4d36` across F1a/F1b/F1c, F2a np1/np4, F2b live-inherit, F2c smokes, and the F4a CPU control; enabled-mode repeat and checkpoint/restart bit-identical; zero RNG-draw interference when disabled.

## 3. Gate failures — measured structure

### 3.1 L2 primary breadth: 5 failing cells of 60

Gate slopes are the harness ledger's terminal-window values; the windowed columns are an independent inclusive-6h-window fit on the hourly summary snapshots (minor endpoint-convention differences account for small numerical discrepancies between the two columns).

| Cell | Failure | Gate slope (18–24 h) | Windowed ln-N slopes (0–6/6–12/12–18/18–24 h) | Final N |
|---|---|---|---|---|
| Crypt / healthy / s=0.5 | nonstationary | +0.057 | +0.023 / -0.003 / -0.003 / +0.044 | 59 |
| ExposedDistal / healthy / s=1.0 | nonstationary | +0.061 | +0.294 / +0.123 / +0.051 / +0.056 | 744 |
| ExposedDistal / inflamed / s=0.5 | nonstationary | +0.051 | +0.194 / +0.109 / +0.031 / +0.039 | 352 |
| ExposedDistal / inflamed / s=1.0 | nonstationary | +0.057 | +0.295 / +0.086 / +0.088 / +0.060 | 710 |
| ExposedProximal / inflamed / s=4.0 | negative_o2_excursions (75) | +0.012 (stationary) | +0.425 / +0.156 / +0.030 / +0.014 | 1456 |

Measured: the four nonstationarity failures are marginal (slopes 0.051–0.061 vs the 0.05/h bound; the primary-cell median is 0.022/h) and every failing trajectory decelerates monotonically window-over-window — the signature of a converging transient that has not fully equilibrated by 24 h, not of unbounded growth. The Crypt/healthy/s=0.5 cell is flat through the middle windows with a small-N noise fluctuation in the terminal window (N=59). The negative-O2 arm is stationary and well inside every other gate; its failure is 75 negative-oxygen excursions, a closure-numerics violation discussed in §5.

### 3.2 L3 stochastic canary: 3 failing seeds of 40

All three failures are Crypt/anoxic/s=0.25 seeds (20262107/110/117) with terminal slopes +0.057 to +0.066 vs the 0.05 bound. Measured trajectory analysis across all 40 canary seeds:

- Every Crypt seed crashes during 0–6 h (founder die-off, slopes -0.01 to -0.08), then regrows. Terminal-window slopes distribute as mean +0.029 +/- 0.020 (sd) with 18/20 positive; final N of 33–70 cells matches the stratum carrying capacity (mean K 488 cells/mm² over a 0.09 mm² footprint).
- Every ExposedDistal seed shows textbook convergence: growth +0.07 to +0.13/h in 0–12 h decaying to +0.007 to +0.048 in 12–18 h and mean +0.017 +/- 0.015 in 18–24 h; all 20 pass.
- Terminal residual slope magnitude scales inversely with population size (Crypt mean |slope| 0.029 at N~50 vs ExposedDistal 0.017 at N~155), consistent with demographic-noise amplification of the slope estimator in small populations.

Inference (strong, but not a gate input): the positive terminal drifts are the slow tail of post-founder-crash transient convergence plus small-N estimation noise, not mechanism instability — no seed anywhere shows constant or accelerating positive drift. The gate, however, is written against the 24 h terminal window and counts what it counts: 3 seeds exceed it. Whether a longer horizon (48 h) or a noise-aware slope gate would pass these cells is a hypothesis this campaign does not test — it is the natural subject of a narrow follow-on amendment, and it is deliberately NOT assumed here.

### 3.3 Statistical quality of the canary (passing measurements)

- Crypt/anoxic/s=0.25: mean K 487.9 cells/mm², CV 0.186 (within the CV <= 0.21 adaptive-escalation band), CI95 relative half-width 0.081.
- ExposedDistal/anoxic/s=0.25: mean K 1651.4 cells/mm², CV 0.092, CI95 half-width 0.040.
- Paired INV-A2: 20/20 seeds satisfy ExposedDistal >= Crypt.

## 4. L2a OFAT sensitivity tails — no cliff fragility

| Tail | Pass | Failing cells |
|---|---|---|
| k_off = 0.05/h | 8/8 | — |
| k_off = 0.20/h | 5/8 | Crypt anoxic s0.25/s4.0, Crypt healthy s4.0 |
| k_on = 3/h | 7/8 | Crypt anoxic s0.25 |
| k_on = 12/h | 7/8 | Crypt anoxic s4.0 |
| R_2D = 5 um | 8/8 | — |
| R_2D = 10 um | 6/8 | Crypt anoxic s0.25, Crypt healthy s0.25 |
| slab_height = 10 um | 5/8 | Crypt anoxic s4.0, Crypt healthy s4.0, ExposedDistal healthy s4.0 |
| slab_height = 30 um | 7/8 | Crypt healthy s4.0 |

Every failure in every tail is the same marginal-terminal-drift mode as L2/L3 (never packing, positivity, closure, or INV-A2). Both extreme values of every perturbed parameter retain passing majorities — behavior varies smoothly with parameter value; there is no single-point fragility or cliff. Sensitivity direction is physically sensible: stronger unbinding (k_off 0.20/h) and larger probe radius / taller slab (more crowding pressure) shift more cells into the slow-convergence regime.

## 5. The negative-O2 excursion arm (isolated)

`L2_primary_ExposedProximal/inflamed/s4.0` records 75 negative-oxygen excursions over 1440 steps with max clip-to-flux ratio 0.00 (the reaction-clip guard never fired) and is otherwise fully passing. Across all 15 inflamed-regime arms and all 248 campaign arms this is the ONLY arm with nonzero excursions — it is confined to the single highest-supply x highest-oxygen-demand corner. Measured facts stop here. Hypothesis (untested): at s=4.0/inflamed the robin-boundary oxygen influx and the large population's respiratory demand drive the implicit solver into occasional small negative undershoots that the closure records but the clip guard does not classify as clip events. Whether the same corner produces excursions under baseline Wave F1 physics (i.e. whether this is successor-specific at all) is unknown and testable; it is not assumed either way in this readout. Under the pre-registered zero-tolerance criterion the arm fails regardless of interpretation.

## 6. Transparency — amendments, deviations, observations

### 6.1 F4a GPU gate amendment (user-approved, verbatim scope)

The RFC's bitwise GPU non-interference gate is unsatisfiable on T4 hardware: measured baseline-vs-baseline repeat divergence of 13 float paths at max relative diff 3.26e-15 — intrinsic CUDA reduction-order noise pre-existing in the immutable baseline. The user approved an amended gate: (1) zero differences in structural keys, integer datasets, and event counters across all 6 pairwise runs — measured **zero**; (2) every cross-binary float max_rel_diff <= max(1e-13, 10x baseline-self) = 1e-13 — measured max 4.51e-15, **PASS 4/4**; (3) exact bitwise CPU parity — 40/40 PASS. Full 6-pair table in `ledgers/successor/f4a_gpu_exact_state_ledger.json`:

| pair | max_rel_diff | result |
|---|---:|---|
| baseline A vs baseline B | 3.26e-15 | repeat diagnostic |
| candidate A vs candidate B | 3.38e-15 | repeat diagnostic |
| baseline A vs candidate A | 1.89e-15 | PASS |
| baseline A vs candidate B | 3.26e-15 | PASS |
| baseline B vs candidate A | 4.51e-15 | PASS |
| baseline B vs candidate B | 1.89e-15 | PASS |

Noted observation: candidate artifacts add a zero-valued uint64 observability dataset (`negative_o2_excursions_cumulative`) absent in baseline artifacts — additive verification observability, not simulated state; the canonical digest intentionally excludes it.

### 6.2 Ordering deviation — ECR push before GPU readout

The candidate image was pushed to ECR before the GPU gate readout completed, contrary to the RFC's verification-before-ECR ordering. Impact assessment: the push is an immutable candidate-namespaced tag, inert until referenced; no production manifest, job definition, or archival tag was affected, and the gate subsequently passed. The deviation is recorded here per the user's instruction.

### 6.3 Other deviations and observations

- Jobdef memory 3500 MB vs the plan text's 4 GB — within the observed arm memory envelope (no arm approached the limit; zero memory failures in 248 arms).
- RFC key-naming deviation: implementation uses `site_density_per_m3` where the RFC text wrote `binding_site_density_per_m3` — cosmetic, consistent across harness/configs/jobdef.
- np4 exact-state fixture: archival-vs-candidate raw digests differ under default-off at np4 in non-canonical supplemental artifact paths; the harness's archival comparison contract is rc-level + canonical-state, which passes — recorded as an observation, not a failure.
- Reference-table regeneration is non-deterministic in provenance bytes only (`generated_utc`, `gutibm_git_sha`, derived tag): physics content is byte-identical across regenerations; all AWS arms used the single pinned S3 object `dd3f8cf1...` with correct candidate-sha provenance.
- Devin Review of this evidence PR found the initial collection harness graded F2b arms against a hardcoded `attempt_1` and skipped its extinction check because segment provenance emits `segment_mean_cfu_ml`/`segment_cfu_cm2` rather than the population keys the harness read. Verified immaterial to the campaign evidence (all 6 F2b arms succeeded on attempt 1; no retries occurred), fixed in this PR, and the B3 ledger re-collected with the corrected harness: the L4 8/8 pass now carries explicit survival evidence (segment mean 6.7e6–4.4e7 CFU/mL in every arm) with the verdict unchanged.
- Pre-ECR local validation substituted the RFC's gate structure (L0 regression + full-horizon container smoke + 20-seed canary in-batch) for a separate pre-launch canary readout; the central-pair container smoke passed all per-cell gates before any submission.

## 7. Bottom line

The successor mechanism pair is measurably closer to a viable PatchTableV2 calibration substrate than anything previously tested: retention/crowding produce bounded stationary plateaus with correct stratum ordering everywhere, exact non-interference, smooth sensitivity, and clean cross-layer parity. But the verification release gate is conjunctive and pre-registered, and two gates fail exactly as written. The verdict is therefore **NO-GO for production promotion** — with a precise, narrow failure characterization: terminal-window convergence timescale at 24 h in slow-growing cells, plus one oxygen-closure excursion corner. A follow-on amendment decision (extended-horizon re-test of the failing cell classes vs a noise-aware slope gate vs accepting the failure) is the researcher's, and production Wave F2a/F2b/F2c remains prohibited absent that separate explicit approval.
