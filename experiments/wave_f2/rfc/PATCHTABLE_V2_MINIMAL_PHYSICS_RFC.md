# RFC: Minimal Layer-1 Physics for a Stationary PatchTableV2

**Status:** proposal only. This document is a design and acceptance-test plan; it does not authorize C++ edits, Docker/ECR builds, AWS use, or production Wave F2 config edits.

**Decision requested:** approve or reject this remediation design as the bounded scope for a later implementation PR. Approval would authorize only implementation and local verification. A separate explicit approval is still required before any ECR push or AWS Wave F2 launch.

## 1. Evidence and constraints

### Measured at the immutable execution SHA

The zero-rebuild feasibility campaign in PR #634 used the exact archival image `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` (binary SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`) and reached **NO-GO** because:

- Shipped movement/loss levers (`surface_sensing`, mucin drag, radial turnover, crypt migration, EPS adhesion) do not control division. EPS adhesion is pairwise cell-cell adhesion, not epithelial or mucus anchoring.
- The best zero-rebuild low-knot survivor (`SS30_F10`) still failed INV-A2 at anoxic/`s=0.25`: `ExposedDistal K=293.60 < Crypt K=339.55 cells/mm2`.
- High-supply witnesses continued positive terminal growth; for example Crypt/healthy/`s=4` reached `N=9069` at 12.67 h with `mu=1.82e-4/s`.
- `vbf.agent_carbon_coupling` at the upper tested sensitivity did not measurably brake growth. This is consistent with the structural finding that boundary re-equilibration dominates nutrient feedback in these patches.
- The measured mandatory configuration corrections are: `carbon_z_gradient=false` only on `lumen_top_carbon_robin=true` exposed strata, while keeping it true on Crypt; and A5 anoxic metabolic-switch parity (`oxygen.enabled=true`, zero epithelial/luminal oxygen, zero oxygen consumption/maintenance/VBF sink, z-gradient off, metabolic switch on).

### Inference and hypothesis

**Inference:** nutrient-only feedback is not a credible minimal remediation path for PatchTableV2 in this geometry. The missing stationary-state mechanism is a local density-dependent restriction on positive growth/division, paired with a physical retention mechanism that keeps enough founders in the mucosal niche at low supply.

**Hypothesis, not yet measured:** the two additive mechanisms below are sufficient. This RFC deliberately does not claim they are validated. Their acceptance is entirely determined by the local gates in Sections 5-7.

### Contracts preserved exactly

This design does not change:

- PatchTableV2 Schema v2 / format version 4 / `INTERFACES_V2`.
- Primary supply knots `{0.25, 0.5, 1.0, 2.0, 4.0}` or heldout midpoints `{0.35, 0.71, 1.41, 2.83}`.
- The 3 strata x 4 Stage-0 DtN/anoxic oxygen regimes, canonical oxygen hash `7bfe901346d98657`, `yield_carbon=3.18`, disabled acid inhibition, `grid_dx=4.0e-6 m`, or `bio_dt=60 s`.
- INV-A2 (`ExposedProximal >= Crypt` and `ExposedDistal >= Crypt` in mean `K_micro`), `n>=10`, CI95 half-width `<=15%`, midpoint error `<=15%`, `CV > 0.21` adaptive escalation to n=14/15, clip/flux `<=1e-4`, and zero negative oxygen excursions.
- F2b `live_physics_mode="inherit"` and CPU-only live audit patches.
- F2c as a pure tabulated consumer with no live audit patches.

## 2. Minimal mechanism design

Both mechanisms are physically generic Layer-1 mechanisms, not PatchTable-specific hacks. They are additive, deterministic, and default-off. Neither consumes RNG.

### 2.1 Mucosal retention: mean-field epithelial/mucus adhesion

Add an optional deterministic inward drift representing the population-averaged effect of reversible adhesion to epithelial/mucus matrix binding sites:

\[
\Delta z_i^{\mathrm{ret}} =
-U_{\mathrm{ret}}\,
\max\left(0,1-\frac{z_i^{\mathrm{rel}}}{\lambda_{\mathrm{ret}}}\right)\,\Delta t,
\qquad
z_i^{\mathrm{rel}}=\max(0,z_i-z_{\mathrm{lo}}) .
\]

Here `z_lo` is the epithelial/domain lower boundary and positive z points toward the lumen.

Proposed keys:

```text
mucosal_retention.enabled=false                  # shipped default
mucosal_retention.inward_velocity_m_per_s=0.0    # U_ret; required >0 when enabled
mucosal_retention.depth_m=0.0                    # lambda_ret; required >0 when enabled
```

Execution contract:

1. Apply once per biological step to living, non-ghost agents, including crypt-resident agents, inside the existing physics displacement pass before periodic/boundary wrapping.
2. The existing nonperiodic z-boundary logic clamps positions; the mechanism may not create wall penetration, NaNs, extra washout events, or extra RNG draws.
3. The displacement is part of the pre-barrier motion, so the existing `mucus_dualzone` steric barrier still adjudicates outer-to-inner crossings. This avoids bypassing the locked inner-mucus penetration contract.
4. The coefficients are global and stratum-independent. No per-stratum hidden overrides are allowed.
5. Because `MucusSegment::live_config_for` starts with `SimulationConfig live = *cfg_`, the exact same keys and values are inherited by F2b live audit patches when `live_physics_mode="inherit"`.

**Physical interpretation.** This is a mean-field closure for reversible mucus/epithelial association, not literal active inward swimming and not a molecularly resolved attachment state. The imposed drift represents the net transport bias produced by spatially varying reversible binding/residence time near the epithelial mucus matrix. Uropathogenic *E. coli* type-1-pili FimH was reported to bind throughout secreted colonic mucus layers and epithelial cells, and disruption reduced mucus association [Azimzadeh et al. 2025](https://doi.org/10.1126/sciadv.adp7066) (Abstract; no rate constant adopted). A separate physicochemical study found *E. coli* among the higher-adhesion tested gut bacteria and explicitly framed adhesion as a multistep transport/attachment process [Phung et al. 2025](https://doi.org/10.1002/mnfr.202400705) (Abstract/full-text excerpts; no rate constant adopted).

**Rejected for v1:** a reversible attached/detached agent state. It is more mechanistic but requires new per-agent state, RNG streams, checkpoint/MPI serialization, GPU mirrors, and audit semantics. If the mean-field closure fails the acceptance gates, that failure is a NO-GO for v1 and any stateful adhesion design requires a new RFC rather than silent scope expansion.

**Known structural uncertainty.** With the default dual-zone inner thickness of 100 um, a 30 um retention prior acts only on cells already in the inner/surface region; it cannot directly retain outer-mucus cells before the steric barrier admits them. The low-knot gates therefore test whether the penetrating/inner subpopulation is sufficient. If it is not, the correct result is NO-GO, not a hidden relaxation of the barrier or a per-stratum retention override.

### 2.2 Space-limited positive growth and division

Add an optional local occupied-volume fraction around each mechanically participating agent:

\[
\phi_i =
\frac{\sum_{j\in \mathcal N(x_i,R_c)} V_j}{V_{\mathrm{probe,acc}}(x_i,R_c)},
\qquad
V_j = \frac{m_j}{\rho_{\mathrm{cell}}},
\]

where `m_j` is agent biomass, `\rho_{\mathrm{cell}}` is the existing cell density constant, and `V_probe,acc` is the volume of the radius-`R_c` probe intersected with the nonperiodic domain. x/y use the existing periodic minimum-image convention. The neighborhood includes the focal agent itself and every mechanically participating neighbor whose center lies inside the probe; each owned particle counts once and ghosts are included only through the existing ownership/ghost rules. Mechanically participating corpses count while they persist because they occupy volume. The implementation must use the existing spatial hash rather than an O(N^2) scan.

The positive-growth rate is multiplied by a linear free-volume factor:

\[
f_{\mathrm{space}}(\phi_i)=\max\left(0,1-\frac{\phi_i}{\phi_{\mathrm{arrest}}}\right),
\qquad
\mu_{\mathrm{pos,eff}}=\mu_{\mathrm{pos}} f_{\mathrm{space}} .
\]

Proposed keys:

```text
space_limited_growth.enabled=false                  # shipped default
space_limited_growth.probe_radius_m=0.0             # R_c; required >0 when enabled
space_limited_growth.arrest_volume_fraction=0.0     # phi_arrest; required in (0, 0.64] when enabled
```

Execution contract:

1. Apply `f_space` only to positive growth before carbon-demand/accounting integration. Maintenance remains unchanged. Consequently carbon uptake demand, biomass increment, and division propensity remain internally consistent.
2. Division remains biomass-thresholded. Because biomass accumulation is space-limited, division is space-limited without a hard population cap or population-dependent RNG.
3. At `\phi >= \phi_arrest`, positive growth stops but maintenance can shrink biomass, lower occupancy, and reopen growth. This produces a feedback-controlled stationary state rather than a hard ceiling.
4. The same calculation must be used in every CPU metabolism path that executes positive growth, including delivery and non-delivery paths. If device execution cannot implement the identical neighbor occupancy in v1, the parser must fail closed when `gpu.enabled=true` and `space_limited_growth.enabled=true`. Wave F2a/F2b are CPU paths; Wave F4 GPU production remains default-off.
5. Parser/runtime validation rejects nonfinite values and, when enabled, requires positive depths/radii that fit inside the simulation domain and `0 < phi_arrest <= 0.64`.
6. No arbitrary maximum agent count, forced mortality, immigration, acid inhibition, or nutrient-boundary retuning may be added as a substitute.

**Physical interpretation.** Excluded-volume crowding is an observed determinant of spatial microbial growth, not just a modeling convenience. A microfluidic/lineage study reported nonuniform growth in crowded populations and growth concentrated in a thin layer because of nutrient, waste, mechanical-pressure, or quorum constraints [Schreck et al. 2023](https://doi.org/10.1073/pnas.2208361120) (full-text excerpt; qualitative mechanism only). A biofilm modeling sensitivity study reported that crowding effects become important once cells/macromolecules occupy more than about 14% of volume in its tested E. coli scenarios [Angeles-Martinez and Hatzimanikatis 2021](https://doi.org/10.1371/journal.pcbi.1009158) (Abstract/full-text excerpts; model-system result, not adopted as a GutIBM constant). A confinement study reported that proliferating *E. coli* generates hundreds-of-kPa mechanical pressure and that crowding induces division arrest and decreased protein synthesis [Le Blanc et al. 2026](https://doi.org/10.1038/s41467-026-76492-6) (Abstract; qualitative mechanism only). These citations justify the direction and mechanism class; they do not fit `\phi_arrest` to make PatchTableV2 pass.

**Known structural uncertainty.** The patch-average occupied-volume fraction at the packing-warning density is far below `\phi_arrest` if cells are uniformly dispersed. This mechanism can cap `K_micro` below the warning threshold only when growth produces dense local microcolonies within the small probe volume. That is an inference from the geometry, not a measured claim. If the accepted F2a physics remains spatially dispersed, the crowding closure will not pass L1/L2 and the correct result is NO-GO rather than inflating `phi_arrest` or adding an artificial global cap.

## 3. Parameter identification protocol

The v1 response shape is linear. Initial structural priors are `\lambda_ret=30 um` and `R_c=3 um`: the former is the smallest locked inner-mucus thickness among the PatchTableV2 strata (Crypt), not a fitted optimum, and the latter is a local mechanical-neighborhood scale of three default cell diameters. They are not literature constants and must remain labeled structural priors.

Only two coefficients are scanned initially:

| Coefficient | Candidate values | Rationale |
|---|---:|---|
| `U_ret` | `{3e-9, 1e-8, 3e-8} m/s` (`0.003, 0.010, 0.030 um/s`) | Bracket the same order as radial mucus transport (`~0.01-0.03 um/s`) without prescribing a molecular binding rate |
| `phi_arrest` | `{0.14, 0.25, 0.50}` | Bracket the lower crowding-onset scale reported in biofilm modeling through mechanically dense but sub-close-packed states |

Selection rules:

1. Run the complete `3 x 3` factorial; do not choose values because they make one target knot pass.
2. A coefficient pair is admissible only if it satisfies the extreme-cell survival/stationarity/INV-A2 screen in Section 6.2.
3. Require an admissible plateau rather than an isolated lucky point: at least three passing coefficient pairs in the `3 x 3` factorial, with the selected central pair having at least one edge-adjacent passing neighbor. A single pass or checkerboard pattern is NO-GO.
4. After selecting the center of the admissible region, perturb only the structural priors one factor at a time: `lambda_ret in {15, 30, 60} um` at fixed `R_c=3 um`, and `R_c in {2, 3, 5} um` at fixed `lambda_ret=30 um` (the central combination is shared). Record wide admissible intervals if found; do not sharpen them by anchor fitting.
5. The same coefficient set must be used for every stratum, oxygen regime, supply knot, F2a calibration arm, and inherited F2b live patch.

## 4. Strict opt-in scoping and cross-layer parity

1. **Default-off engine scope.** Both mechanisms ship disabled. Explicit `enabled=false` must be exactly equivalent to omitting the keys. Enabling either mechanism is a deliberate config-level scientific decision.
2. **Wave F2 pairing rule.** Wave F2a/F2b production configs must enable both mechanisms together after calibration. One-factor-at-a-time local tests may enable either independently, but production harness validation must reject a mixed production state.
3. **F2b inheritance.** Because live configs copy the outer `SimulationConfig`, inheritance is automatic only if the keys are ordinary top-level parser keys. The implementation must serialize the effective values into live-patch provenance and unit-test exact equality for every patch type.
4. **F2c purity.** Pure tabulated F2c must not carry these Layer-1 keys. Its parity is inherited only through a validated PatchTableV2 generated under the approved immutable rebuild and coefficient manifest.
5. **No schema escape.** Do not add coefficient fields to PatchTableV2 format 4. Coefficient provenance lives in the Wave F2 config manifest SHA and reduction ledger adjacent to the table. F2c launch validation must compare that sidecar hash before accepting the table.
6. **Wave F1/F4 isolation.** Wave F1 and Wave F4 generators/manifests must contain zero occurrences of the new keys. Their validators do not need to learn the keys because the keys must never appear there.
7. **A5/carbon-z corrections are Wave F2 config scope.** The measured exposed-stratum `carbon_z_gradient=false` and A5 anoxic parity corrections belong to the later approved Wave F2 implementation/config PR, not to Wave F1/F4 and not to this RFC PR.
8. **CPU-only enabled scope in v1.** F2a/F2b use CPU. If GPU execution is requested with either mechanism enabled, fail closed unless identical device execution and parity evidence are implemented in the same PR. Default-off GPU behavior must still be regression-tested.

## 5. Bit-for-bit regression gates for Wave F1 and Wave F4

The burden of proof is exact state parity, not statistical similarity. The primary oracle is a clean source build of the immutable execution SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` with a test-only exact-state digest harness compiled against that source. The same harness is compiled against the implementation branch; the harness is observational and must not alter production physics. Before relying on this oracle, the implementation PR must record the `git diff 5cef4d36..merge-base -- src tests CMakeLists.txt` result and any compiler/toolchain differences.

The exact archival image `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` is also required as an end-to-end smoke oracle when it is already present locally: run the unchanged fixture configurations in archival and rebuilt binaries and compare every deterministic native output artifact available from both. Because the archival binary may not expose the test-only digest, artifact comparison is supplemental rather than a substitute for the source-oracle digest. If the image is absent locally, the implementation stops and asks whether to continue on a VM that already has it or whether the user explicitly approves a one-time pull; the zero-AWS gate must not silently substitute a weaker oracle. The implementation PR must record the baseline SHA/image digest, fixture hashes, compiler/image provenance, and command lines in a committed regression ledger.

### 5.1 Fixture matrix

| Fixture | Mode | Canonical representative | Horizon for parity | Required comparison |
|---|---|---|---:|---|
| F1a Track D Robin B12 titration | CPU MPI np1 | first `COL-01` arm, seed `20270101`, regime-locked `bio_dt=15 s` | 300 steps | canonical exact-state digest, event counters, raw chemical grids |
| F1b closed batch | CPU MPI np1 | first `COL-04 0p5pct` arm, seed `20270501`, `bio_dt=60 s` | 300 steps | same |
| F4a vivo production comparator | GPU-enabled CUDA host, exact production config (`host_forced_delivery` backend) | `f4a_cole1_pI6p5_burst1e5_1pM_s20280401`, `bio_dt=60 s` | 60 steps | same, baseline-vs-rebuild on the same GPU model |
| F4a vivo CPU control | CPU MPI np1 | same comparator arm with GPU disabled only for backend isolation | 60 steps | same |
| F2a mucosal CPU representative | CPU MPI np1 and np4 | Crypt/healthy/`s=1`, seed `20262001` | 100 steps each rank count | baseline-vs-rebuild exact at fixed rank count |
| F2b live inherit representative | CPU MPI np1 | `spat08_09_healthy_proximal`, seed `20262501` | 100 steps | exact segment state, live-patch state, lean-record counters |
| F2c pure tabulated smoke | CPU MPI np1 | existing producer/kill-null synthetic reference pair | existing 600 s smoke | exact checkpoint metrics and termination state |

### 5.2 Required equalities

The test-only canonical exact-state digest must use raw IEEE bit patterns after canonical ordering (including live and dead/corpse agents, positions, biomass, realized rates, relevant subtype/genotype state, owned chemical grids, event counters, and RNG/checkpoint state where serialized). The existing `simulation_fingerprint` helper is a useful starting point but its floating-point quantization and chemical sums alone are not sufficient evidence for this gate.

For every fixture:

1. Baseline binary with no new keys == rebuilt binary with no new keys, bit-for-bit in the canonical exact-state digest and counters.
2. Rebuilt binary with keys omitted == rebuilt binary with both keys explicitly `enabled=false`, bit-for-bit.
3. A continuous run == checkpoint/restart split run with mechanisms disabled, bit-for-bit where the existing engine already guarantees restart parity.
4. Repeated same-rank-count executions are deterministic bit-for-bit.

Any mismatch is a hard implementation failure. There are no tolerance-based exceptions. If the mismatch is caused by an intentional bugfix outside the remediation scope, the implementation PR is out of scope and must be split or reverted.

### 5.3 No-reexecution conclusion

If all fixture equalities pass and generated Wave F1/F4 manifests remain byte-identical with zero new keys, then the physics paths executed by completed Wave F1 and Wave F4 (`5cef4d36`) campaigns are unchanged. Those campaigns do **not** require re-execution. If any gate fails, there is no ECR push and no claim of non-interference.

## 6. Zero-AWS local verification matrix

All runs below use the locally built implementation binary/image after RFC approval. No AWS Batch, no ECR push/pull requirement, no production config mutation, and no network-dependent validation is part of the gate. The matrix is a pre-release canary; it does not replace the full statistical Wave F2 calibration campaign.

### 6.1 Gate L0: build, parser, and unit behavior

Required before any 24 h local run:

- Serial, MPI, and CUDA builds complete with the repository-required warning flags; full CTest and non-integration pytest pass, or any pre-existing failure is byte-identical to the recorded merge-base failure and explicitly not masked. The CUDA build and F4a GPU fixture require a CUDA-capable local VM/runner; if none is available, the gate is incomplete rather than waived.
- Strict parser accepts the new keys in both flat and object form, rejects nonfinite/out-of-range values, and preserves exact default-off behavior.
- Retention graded sensitivity: `U_ret in {0, 3e-9, 1e-8, 3e-8} m/s` gives ordered, distinct epithelial residence/depth outcomes; `U_ret=0` is bit-identical to disabled.
- Crowding graded sensitivity: synthetic sparse/intermediate/arrested/super-arrested occupancies produce ordered distinct `f_space` values, `f_space(0)=1`, and `f_space(phi>=phi_arrest)=0` without NaN or negative growth sign inversion.
- High-nutrient population sensitivity at `phi_arrest in {0.14, 0.25, 0.50}` produces strictly ordered terminal densities in the expected direction.
- Negative controls: no hard population cap is present; growth resumes when occupancy falls; carbon uptake demand is consistent with the attenuated positive-growth rate; dead-key/unrelated config perturbations do not activate either mechanism.
- F2b inheritance unit test: exact effective retention/crowding values in live configs for Crypt, ExposedProximal, and ExposedDistal; live patches remain CPU-only with immigration, HDF5, restart, and checkpoint behavior unchanged.
- Checkpoint/restart and repeated-seed determinism pass with mechanisms both disabled and enabled.
- MPI ghost ownership test: cells straddling a rank boundary are counted exactly once in occupancy.

### 6.2 Gate L1: parameter-screen matrix

For each of the 9 `(U_ret, phi_arrest)` factorial candidates, run the exact PatchTable geometry/physics at 24 h, `bio_dt=60 s`, seed `20262001`, with the measured exposed `carbon_z_gradient` and A5 corrections:

- 2 extreme strata: Crypt and ExposedDistal.
- 2 oxygen extremes: A5 anoxic parity and tissue_robin_healthy_dtn.
- 2 supply extremes: `s=0.25` and `s=4.0`.

This is `9 x 2 x 2 x 2 = 72` local arms. Immigration must remain disabled in every PatchTableV2 local arm so that all surviving populations are endogenous; any nonzero cumulative immigration invalidates the arm. A candidate passes only when every cell reaches `horizon_reached`, remains positive (`final N >= 20` and terminal-window mean >=20), is stationary (`|dlnN/dt| <= 0.05/h` over the final 6 h), stays below the packing-warning density (`K_micro < 65000 cells/mm2`, where `K_micro` is the existing PR #634 terminal-window mean live count divided by `0.09 mm2`), reports finite non-negative `mu_gross` and shedding statistics, has zero negative oxygen excursions, and has all-species clip/flux `<=1e-4`. INV-A2 is evaluated for the matched Crypt/ExposedDistal pair at each oxygen/supply point.

If no candidate passes, or if the passing set fails the plateau rule in Section 3, the result is NO-GO; do not broaden scope silently.

### 6.3 Gate L2: release-candidate breadth matrix

Using the selected central coefficient set, run exact 24 h arms for:

- **Primary breadth:** 3 strata x 4 oxygen regimes x 5 primary supply knots x seed `20262001` = **60 arms**.
- **Heldout midpoint breadth:** ExposedProximal/healthy at `{0.35, 0.71, 1.41, 2.83}` x seed `20262001` = **4 arms**.

Every one of the 64 arms must satisfy the same completion, positivity, stationarity, packing, oxygen, and clip/flux criteria as L1. INV-A2 must hold at every oxygen x primary-knot combination for both exposed strata using the matched seed. This is `4 x 5 = 20` comparisons per exposed stratum, 40 total.

The endpoint supply response must be reported for every stratum/regime (`K(s=4)` versus `K(s=0.25)`). A nonmonotone endpoint is not hidden: it is either justified as a measured oxygen/stratum-specific mechanism in the readout or treated as a calibration failure if it reflects noise/loss of sensitivity.

### 6.3a Structural-prior sensitivity tails

Repeat the 8-cell extreme matrix from Gate L1 (Crypt/ExposedDistal x anoxic/healthy x `s=0.25`/`s=4.0`, seed `20262001`, 24 h) for the four noncentral structural combinations `(lambda_ret,R_c) = (15 um,3 um), (60 um,3 um), (30 um,2 um), (30 um,5 um)`: **32 additional arms**. These tails are required evidence of robustness and must be reported pass/fail with the same metrics. A tail failure does not automatically invalidate a passing central coefficient set, but a cliff-like loss of the contiguous admissible region, nonphysical sensitivity, or dependence on one exact structural value is a NO-GO rationale rather than something to hide.

### 6.4 Gate L3: worst-cell stochastic canary

Run ExposedDistal/A5-anoxic/`s=0.25` for the separate local-verification seed stream `20262101..20262120` (20 seeds, disjoint from the locked production calibration/escalation stream). All 20 must reach `horizon_reached`, remain positive, be stationary, and remain below packing. This strict criterion is deliberate: a PatchTableV2 knot representing endogenous persistent mucosal capacity cannot be calibrated from a population that usually goes extinct.

### 6.5 Gate L4: F2b/F2c cross-layer smoke

- **F2b:** seed `20262501` for each of the 6 production `F2b_spat_microscopy` conditions, exact 24 h horizon. All must reach `horizon_reached`, emit complete hourly lean snapshots, preserve CPU-only live patches, and serialize identical inherited mechanism coefficients in live-patch provenance. Audit discrepancies are reported but are not pass/fail before a real calibrated PatchTableV2 exists.
- **F2c:** run the existing local producer/kill-null synthetic-reference smoke pair at seed `20263001`. It must preserve identical initial strains, zero kill-null colicin kills with nonzero SOS lyses, nonzero producer colicin kills and SOS lyses, final checkpoints, and must reject any attempt to carry the new Layer-1 mechanism keys as dead knobs.

### 6.6 Local release verdict

The rebuilt binary may be proposed for ECR only when L0-L4 all pass and the complete raw outputs, config hashes, coefficient set, structural-prior sensitivity tails, and regression ledger are committed. ECR push and AWS Wave F2 launch remain separate approval decisions.

## 7. Acceptance after the eventual AWS calibration

Local success does not weaken any existing Wave F2 acceptance gate. The AWS calibration must still produce a PatchTableV2 with:

- `n>=10` base seeds per knot, plus deterministic adaptive escalation exactly under the existing bands: no escalation at `CV <= 0.21`, +4 seeds to n=14 for `0.21 < CV <= 0.24`, and +5 seeds to n=15 for `CV > 0.24`.
- CI95 relative half-width `<=15%` for primary gated knot statistics.
- Heldout midpoint interpolation error `<=15%` for both `K_micro` and `mu_gross`.
- Loader/gate-enforced INV-A2, exact 5-knot/4-midpoint axes, canonical oxygen hash, locked yield/acid/grid/uniform-`bio_dt` pins, `wave_f0_signed_pass=true`, immutable archival-tag provenance, zero negative oxygen excursions, all-species clip/flux `<=1e-4`, and zero supercritical takeover pathologies.
- F2b live-patch coefficient inheritance matching the F2a calibration coefficient manifest; F2c consumes only the validated table and never dead Layer-1 keys.

If these statistical gates fail after the local matrix, the correct result is another NO-GO/readout, not post-hoc relaxation.

## 8. Explicit non-goals and prohibitions for the implementation bounded by this RFC

- No PatchTableV2 schema/version/knot/midpoint/interpolation change.
- No Wave F1 or Wave F4 re-execution claim unless a regression gate fails, in which case remediation stops.
- No production F2a/F2b/F2c config edit before RFC approval; no such edit in this RFC PR.
- No ECR push, mutable image tag, overwrite of `release-v2.0.0-5cef4d36`, AWS Batch submission, or AWS spend before L0-L4 pass and a separate approval.
- No immigration, acid inhibition, hard population cap, per-stratum coefficient tuning, or arbitrary nutrient-boundary rescaling as hidden substitutes.
- No test edits solely to make failures pass.
