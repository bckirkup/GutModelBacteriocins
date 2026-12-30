# Post-Fix Motility Wave F2 CPU-Spot Verification Pre-Registration

**Status:** pre-registered before the first post-fix AWS submission. Execution SHA `c7fc536ab1b2d0f1b9718b51af80180c819d7d0d` (clean merged `main` after PR #651 and PR #652). No production Wave F2a/F2b/F2c launch, `v2.1.0` promotion, or modification/retagging of immutable archival `release-v2.0.0-5cef4d36` is authorized.

## 1. Purpose

The unconditional motility correction changes the execution physics relative to the amended 96 h evidence at `19568a0d`: detached swimmers now reorient in 3D rather than remaining locked to inherited one-dimensional run directions. Therefore the prior `(c_site, theta_arrest) = (1.0e13, 0.030)` pair and 96 h horizon are inputs to be re-measured, not assumptions.

This campaign has exactly one deliverable: a review-ready GO/NO-GO readout PR containing the candidate receipt, launch/collection ledgers, gate evaluation, and empirical Wave F2a replicate-sizing estimates under the fixed physics.

## 2. Candidate identity and hard boundaries

- Candidate binary/container are built only from clean `main` SHA `c7fc536ab1b2d0f1b9718b51af80180c819d7d0d`.
- Candidate tags remain in the `candidate-wave-f2-successor-c7fc536a*` namespace.
- The immutable archival image digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` is never modified or retagged.
- No legacy broken-motility parity is required. Non-interference evidence is limited to non-motile/default-off successor-flag fixtures where exact parity remains meaningful, plus candidate determinism and checkpoint/restart parity.
- AWS CPU-Spot is authorized. GPU-heavy confirmation is out of scope.
- Measured results, inferences, and proposed parameter/horizon updates are reported separately. No gate is relaxed after measurement.

## 3. L0 checks before the first AWS array

L0 uses the clean candidate image/binary and records a committed ledger.

| Check | Pass criterion |
|---|---|
| Candidate repeat determinism | bitwise canonical HDF5 equality for repeated candidate runs |
| Candidate checkpoint/restart parity | bitwise canonical equality between continuous and split restart trajectories, excluding only the pre-declared non-checkpointed additive counters already documented in the harness |
| Non-motile/default-off successor non-interference | exact-state equality against the archival oracle where the fixture is non-motile and successor mechanisms are absent/default-off; explicitly false successor keys behave identically in Layer-1 and fail closed in pure-tabulated F2c |
| F2b/F2c sanity | representative F2b live-inherit and F2c smoke/dead-key fixtures execute with the expected return codes and artifact contracts |
| Container receipt parity | clean git SHA embedded in the binary; binary SHA-256, base/wrapper image digests, and digest-pinned job definition match the actual artifacts 100% |

## 4. L1 plateau, dynamics, stochasticity, and horizon scan

### 4.1 Arm inventory

The scan is multi-seed from the outset:

- `c_site in {1.00e13, 1.35e13, 1.70e13} sites/m^3`
- `theta_arrest in {0.030, 0.045, 0.060}`
- strata `{Crypt, ExposedDistal}`
- oxygen regimes `{anoxic, tissue_robin_healthy_dtn}`
- supplies `{0.25, 4.0}`
- ten matched seeds `{20262001, 20262201..20262209}`

Total: `9 x 2 x 2 x 2 x 10 = 720` arms, partitioned into five 144-arm arrays. Every demographic arm simulates 96 h with hourly summaries. The final grid records oxygen; `s=4.0/anoxic` arms additionally record carbon for the z-resolved carbon diagnostic.

### 4.2 Per-arm hard gates

The amended closure semantics are carried forward unchanged:

1. horizon reached;
2. final population and terminal-window mean population at least 20;
3. terminal-window mean `K_micro < 65,000 cells/mm^2`;
4. finite non-negative growth and shedding statistics;
5. zero immigrations and zero population-stop events;
6. final nutrient-flux species table present;
7. when oxygen is present, final end-of-step oxygen grid positive, oxygen `delivery_infeasible == 0`, strict-zero reaction clipping, and all-species `max_clip_to_flux_ratio <= 1e-4`;
8. zero-oxygen anoxic controls have vacuous oxygen-specific clauses but still satisfy species-table, strict-zero clip, and mass-closure requirements.

Internal negative-O2 excursion counts are diagnostics, not independent hard gates. Slope is evaluated at ensemble level for replicate cells, not as a per-seed hard failure.

### 4.3 Pair and plateau gate

For each coefficient pair there are 80 arms: eight cells x ten seeds. A cell passes when all ten arms pass hard gates and the Student-t 95% CI of the mean 86-92 h log-population regression slope lies entirely inside `[-0.05, +0.05] h^-1`.

A pair passes when:

- all eight cells pass; and
- for every one of the four `(oxygen regime, supply)` contexts, the paired `ExposedDistal - Crypt` mean `K_micro` margin across matched seeds has a positive lower 95% CI.

The plateau gate passes when at least three pairs pass and the selected pair has at least one orthogonally edge-adjacent passing neighbor. Selection prefers central `(1.35e13, 0.045)` when eligible; otherwise it chooses the passing pair with maximal passing-neighbor count, tie-broken by lower maximum absolute ensemble mean slope and then larger minimum INV-A2 lower-CI margin.

### 4.4 Empirical horizon rule

Candidate evaluation horizons are `{24, 48, 72, 92} h`, each using the preceding 6 h regression window. For each horizon and each of the eight selected-pair cells, the ten-seed ensemble slope CI must lie entirely inside `[-0.05, +0.05] h^-1`. The selected horizon is the shortest candidate whose gate passes at that horizon **and remains passing at every later candidate horizon** in the same 96 h scan. If no candidate satisfies this sustained rule, the campaign is NO-GO rather than adaptively inventing another horizon.

Between-seed `K_micro` mean, SD, CV, CI95, and approximate seed count for a 15% relative CI half-width are reported at each horizon. These are measurements; any production sizing consequence is labelled as a proposal.

## 5. L2/L3/L4 confirmation at the selected pair and horizon

The confirmation uses the L1-selected pair and empirically selected horizon. Simulation continues 4 h beyond the evaluation horizon for non-gating robustness evidence.

| Stage | Inventory | Gate |
|---|---:|---|
| L2 primary breadth | 3 strata x 4 oxygen regimes x 5 primary supplies x 10 matched seeds = 600 arms | all 60 cells complete; all hard gates pass; every cell ensemble slope CI inside the bound; 40/40 paired `ExposedProximal/ExposedDistal - Crypt` INV-A2 margins have positive lower CI95 |
| L2 midpoints | 4 fixed-seed `ExposedProximal/healthy` midpoint arms | 4/4 hard and fixed-seed slope passes; monotone supply bracketing across primary knots and midpoints |
| L3 stochastic canary | 20 paired seeds x Crypt/ExposedDistal at anoxic/s=0.25 = 40 arms | 40/40 hard gates; ensemble stationarity in both strata; positive paired lower-CI95 ExposedDistal-Crypt margin |
| L4 cross-layer parity | 6 F2b live-inherit + 1 clean F2c smoke + 1 F2c dead-key arm | 6/6 F2b inheritance/survival/snapshot gates; clean smoke succeeds; dead-key arm exits rc=2 naming all three rejected key families |

The confirmation total is 652 arms in five arrays (`4 x 150` primary plus one 52-arm final array).

## 6. Wave F2a replicate-sizing estimates

For every L2 primary cell, report the ten-seed `K_micro` mean, SD, CV, range, CI95, and approximate `ceil((1.96 CV / 0.15)^2)` seed requirement for a 15% relative CI half-width. Explicitly call out `s=0.5` and `s=4.0`. These estimates are empirical measurements under the fixed motility physics. They do not authorize production and do not silently alter the locked PatchTableV2 schema or escalation policy.

## 7. Stop conditions

Stop and report NO-GO without launching confirmation if receipt parity or L0 fails, if the L1 plateau gate fails, or if no horizon satisfies the sustained rule. After confirmation, grade exactly against this document and open the readout PR unmerged. Production remains prohibited regardless of the verification verdict.
