# INV-A2 Reversal Diagnosis — Layer-1 Scan Evidence (PR #641)

Status: post-merge diagnosis of the 30/46 evaluable-context INV-A2
(`Exposed >= Crypt` endogenous K_micro) violations measured in the merged
L1 scan (`l1_l3_verification.json`, binary SHA256 `a03ed21d…ce50`,
execution tree `35d6feb1`-dirty). Every number below is measured from the
committed ledger or the local scan artifacts unless explicitly labeled
inference or hypothesis.

## 1. The violation pattern is two distinct regimes, not one

All 48 comparisons pair Crypt vs ExposedDistal at matched
(u_ret, phi_arrest, oxygen_regime, supply_mult, seed). Measured statuses:

| supply | regime | violations | passes | notes |
|---|---|---|---|---|
| s = 0.25 | both | **24 / 24 contexts** | 0 | ratio E/C 0.34–0.84; improves with U_ret but never closes |
| s = 4.0 | tissue_robin_healthy_dtn | 0 | 10 (+2 unevaluable) | inverted the other way: E/C up to 22.1, exposed strata overpacked |
| s = 4.0 | anoxic | 6 | 6 | weak inversion E/C 0.67–0.93, clustered at u_ret >= 1e-7, both strata 2–7x above the 65,000 cells/mm² packing ceiling |

The 30 violations decompose as **24 low-supply + 6 high-supply-anoxic**
contexts (the table counts ledger contexts; the readout's 30/46 counts
the same underlying comparisons). The two regimes have different mechanisms
and must not be conflated.

## 2. Low-supply regime: a founding-transient capture asymmetry (measured)

### 2.1 The demographic decomposition

Windowed per-capita rates from the scan artifacts
(`summary/step_*/events` and `mean_z_by_type`), anoxic s = 0.25:

| u_ret | stratum | 0–6 h division /d | 0–6 h loss /d | 6–12 h div /d | 12–24 h div /d | 12–24 h loss /d |
|---|---|---|---|---|---|---|
| 1e-8 | Crypt | 0.00 | 5.41 | 1.42 | 3.12 | 0.26 |
| 1e-8 | ExposedDistal | 0.00 | **10.04** | 2.15 | 2.94 | 0.49 |
| 1e-7 | Crypt | 0.00 | 3.48 | 2.33 | 2.48 | 0.13 |
| 1e-7 | ExposedDistal | 0.00 | **5.14** | 2.23 | 2.62 | 0.25 |

Healthy s = 0.25 shows the same structure (crypt 6.13 vs exposed 10.02
per-day early loss at u_ret = 1e-8; 3.07 vs 6.59 at 1e-7).

Measured facts:

1. **Early loss rates in exposed are 1.7–2x the crypt rates** in every
   matched pair, concentrated in the 0–6 h founding window.
2. **Late per-capita division rates are statistically indistinguishable
   across strata** (12–24 h: crypt 2.48–4.21/d vs exposed 2.62–4.23/d).
   The inversion is not a growth-rate or starvation effect in the
   compressed state.
3. **Both populations compress against the epithelial wall**: terminal
   mean z is 0.05–0.16 um (crypt) and 0.44–2.23 um (exposed) — a fraction
   of one cell diameter. Loss rates collapse toward zero in both strata
   once compressed.
4. Population troughs: at u_ret = 1e-8 anoxic, crypt bottoms at n ~ 10–12
   of 40 founders, exposed at n ~ 2 of 40. Exponential regrowth over the
   remaining 18 h amplifies this founding deficit into the measured
   inversion ratios.
5. The loss channel is `outflow_boundary` (transport past the luminal
   boundary); `outflow_washout` and `outflow_dilution` are zero in these
   rows, and death counts are zero everywhere.

### 2.2 The structural cause (code + configuration evidence)

Three geometric facts, all verified in the merged sources and scan
configs:

1. **Founders seed uniform in the bottom half of the domain.**
   `Simulation::init_population` with the default `legacy` placement uses
   `z_max = domain.hi()[2] * 0.5`. Crypt (Lz = 60 um) seeds z in
   [0, 30 um]; ExposedDistal (Lz = 150 um) seeds z in [0, 75 um].
2. **The retention drift vanishes beyond lambda_ret = 30 um**
   (`CENTRAL_LAMBDA_RET_M` fixed throughout the scan; drift
   `U_ret (1 - z_rel/lambda_ret)` for `z_rel < lambda_ret`, exactly zero
   outside). In crypt the drift zone covers **100%** of the founder
   seeding zone; in exposed it covers only **40%** (z < 30 of [0, 75] um).
   Founders seeded at z in [30, 75] um feel no retention at any U_ret.
3. **The steric barrier is a one-way valve amplifying escape in
   exposed.** `apply_mucus_dualzone_barrier` reflects downward
   (outer-to-inner) crossings with probability `1 - inner_penetration`.
   ExposedDistal: penetration 0.05 at z = 100 um — a founder that
   random-walks above 100 um is effectively locked out of the inner mucus
   and can only exit at z = 150 um. Crypt: penetration 0.90 at z = 30 um —
   its barrier barely impedes re-entry, and its whole inner zone coincides
   with the retention depth.

Escape transport is motility-driven diffusion with an absorbing luminal
boundary (inference: no advection keys are set in the scan configs;
`check_washout` removes agents at z >= z_hi; the measured ~2 h founding
loss half-life implies an effective diffusivity of order 4e-10 m^2/s,
consistent with run-and-tumble motility, not with any configured
advection — no advection velocity is configured at all).

### 2.3 Why stronger U_ret cannot close the gap (measured + structural)

The inversion ratio improves monotonically with retention strength
(E/C 0.34–0.53 at u_ret = 1e-8 to 0.77–0.84 at 3e-7) but never reaches 1.
This is exactly the expected signature of a capture-zone-limited
mechanism: raising U_ret steepens the drift inside the same 30 um zone,
rescuing marginal founders that random-walk into the zone edge, but does
nothing for the ~60% of exposed founders seeded outside it. Because the
RFC prohibits per-stratum coefficient overrides and the scan held
lambda_ret fixed, no scanned coefficient pair could repair the asymmetry.

## 3. High-supply anoxic regime: weak inversion of two saturated states

At s = 4.0 both strata overpack far beyond the 65,000 cells/mm² ceiling
(crypt 105k–465k, exposed 109k–434k at u_ret >= 1e-7), so these
comparisons contrast two already-failed states; INV-A2 there is
second-order for the NO-GO. Measured: violations are anoxic-only and
moderate (E/C 0.67–0.93), while healthy high-supply inverts the other way
(E/C 1.09–22.1: exposed overpacks to 385k–484k cells/mm² while crypt stays
at 5.7k–27k, below the packing ceiling).

Hypothesis (not yet measured at cell resolution): the asymmetry here is
imposed-vs-emergent carbon. Crypt keeps the shipped `carbon_z_gradient =
true` imposed profile, which the CARBON_LADDER measurements show behaves
as an inexhaustible epithelial reservoir that uptake cannot bend;
exposed runs the PR #632-corrected `carbon_z_gradient = false` emergent
field, which a wall-compressed overpacked population can locally deplete.
In anoxic (no oxygen rescue of yield anywhere), exposed self-limitation
is slightly stronger than crypt's, inverting the ratio; in healthy the
much larger exposed growth volume dominates instead. Testing this
requires z-resolved carbon fields in the compressed layer, which the
summary-only scan artifacts do not carry.

## 4. Consequences for a redesign

Measured-backed conclusions:

1. The dominant low-supply inversion is **not** a retention-strength
   problem and cannot be repaired by any global U_ret: it is a
   capture-geometry mismatch between a fixed 30 um epithelial drift zone
   and a stratum whose founder-relevant escape region extends to 75–150
   um behind a 95%-reflecting one-way barrier.
2. The compressed stationary state, once formed, is demographically
   identical across strata (same per-capita division rates, near-zero
   loss) — the mechanism *works* for cells it captures. The failure is
   upstream: which founders the mechanism ever gets to act on.
3. Any mean-field retention redesign must reckon with three coupled
   levers rather than one: drift-zone depth vs stratum depth, the
   penetration-0.05 barrier as a one-way valve that actively produces
   the exposed escape flux, and founder/regrowth dynamics that amplify
   small capture differences exponentially over the 24 h horizon.
4. A stratum-independent lambda_ret large enough to cover the exposed
   escape region (>= 75–100 um) would also cover the entire crypt domain
   (60 um), converting retention into a global anti-washout bias — a
   different physical closure (whole-mucus adhesion, closer to the
   Azimzadeh et al. binding picture cited in the RFC) that needs its own
   RFC and acceptance plan rather than a parameter tweak.
5. The high-supply anoxic inversion, if the carbon-reservoir hypothesis
   confirms, is a PatchTableV2 contract question (imposed vs emergent
   carbon stratification across strata), independent of the retention
   closure.

## 5. Evidence index

- Ledger: `experiments/wave_f2/local_verification/ledgers/l1_l3_verification.json`
  (96 rows, inv_a2_comparisons block).
- Artifacts: local `/home/ubuntu/verification/layer1/l1_l3/*.h5`
  (summary-only; windowed per-capita rates and mean z trajectories in
  Section 2.1 recomputed directly from `summary/step_*/events` and
  `mean_z_by_type`).
- Code references: `src/core/simulation.cpp` `init_population` (legacy
  z_max = hi/2), `module_physics` (retention profile inside the physics
  pass), `apply_mucus_dualzone_barrier` (reflection rule, in-crypt
  exemption), `check_washout` / `apply_outer_mucus_turnover` (loss
  channels); `scripts/generate_patch_table_v2_campaign.py`
  `GEOMETRY_STRATA` (stratum depths, inner thicknesses, penetration
  refs); scan configs in `run_l1_l3_verification.py`.
