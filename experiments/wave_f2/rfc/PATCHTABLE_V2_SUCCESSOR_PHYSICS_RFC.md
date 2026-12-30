# RFC: Successor Layer-1 Physics for a Stationary PatchTableV2 — 2D Projected Epithelial Crowding & Reversible Saturating Mucosal Adhesion

**Status:** proposal only. This document is a successor design and acceptance-test specification building directly on PR #641 (`GO_NO_GO_READOUT.md`), PR #644 (`INV_A2_REVERSAL_DIAGNOSIS.md`, merged at `f876aa76288999057c3f9f389431956590bba743`), and PR #645 (`WAVE_F4B_AMENDED_POISSON_GATE_READOUT.md`, merged at `5297870bc06fe20d85836f1d2d7894d2e86874f1`). It does not perform C++ edits, Docker/ECR builds, AWS submissions, or production Wave F2 configuration edits.

**Decision requested:** approve or reject this successor mechanism pair as the bounded scope for an implementation and verification PR replacing the rejected PR #636 mechanisms (`space_limited_growth` 3D spherical probe and `mucosal_retention` unbounded inward drift). Approval authorizes implementation, L0 local/CI verification (plus CUDA/F4a GPU verification pre-ECR), and L1–L4 verification execution (including routine low-cost AWS CPU-Spot fan-out on a clean-git-SHA candidate container verified by 100% receipt parity without touching the immutable Wave F1/F4 archival image). A separate explicit approval remains required before promoting any container for production Wave F2 calibration or launching the full statistical AWS Wave F2a/F2b/F2c campaign.

---

## 0. SPD010_SURF0 Verification Amendment (pre-registered 2026-12-30)

This amendment supersedes the coefficient grid and fixed-horizon verification plan below wherever they conflict. It is the executable contract for the post-PR #655 clean-main verification campaign.

1. **Fixed motility regime.** The successor physics is the three-part regime
   `mucosal_adhesion` + `space_limited_growth.mode="projected_2d"` + `SPD010_SURF0` motility. Motility is fixed, not scanned: `motility.swim_speed = 0.776e-6 m/s` (10% effective mucus-damped swimming speed), `motility.surface_sensing_enabled = false`, `motility.energy_taxis_enabled = true`, and `motility.energy_taxis_floor = 0.1`. No surface-sensing or hidden stratum-specific override is permitted.
2. **Coefficient scan.** The L1 coefficient scan is centered on the crypt/motility diagnostic recommended corner `(c_site = 1.7e13 sites/m³, theta_arrest = 0.045)` and scans `c_site ∈ {1.0e13, 1.7e13, 2.4e13}` with `theta_arrest ∈ {0.015, 0.045, 0.075}`. These values bracket the diagnostic passing corner in both directions while remaining below the `65,000 cells/mm²` packing ceiling. The production generator calibration contract is the central pair `(1.7e13, 0.045)`, not the historical exploratory `(1.0e13, 0.030)` or `(1.35e13, 0.045)` values quoted in older sections.
3. **Replicates and horizons.** Every L1 cell uses 10 matched seeds. Runs simulate 96 h and extract terminal 6 h windows at candidate evaluation horizons `{48, 60, 72, 92} h` from the same immutable outputs. The selected horizon is the shortest candidate whose ensemble stationarity CI95 is both inside `±0.05 h⁻¹` and compatible with zero in all 8 selected-pair L1 cells and remains passing at every later candidate horizon. This zero-compatibility requirement directly addresses the positive 48 h low-supply drift caveat measured in PR #655.
4. **L1 acceptance.** A coefficient pair passes only when all 80 arms are complete and hard-passing, all 8 cell-level ensemble stationarity gates pass, all 4 paired `ExposedDistal-Crypt` INV-A2 margins have positive lower CI95, both `ExposedDistal` oxygen-context mean paired `K(4.0)/K(0.25)` ratios are at least `1.5`, and every arm satisfies `max(n_in_crypt) <= 50`. At least 3 pairs must pass, and the selected pair must have at least one orthogonally edge-adjacent passing neighbor.
5. **Gated confirmation.** Only after the complete L1 scan passes does confirmation run at the selected pair/horizon: L2 covers all 4 matched-DtN oxygen regimes × 3 strata × 5 primary knots plus 4 midpoints with 10 seeds per cell (640 Layer-1 arms), L3 uses the 40-arm paired low-supply canary, and L4 uses 6 F2b live-inherit arms plus clean F2c smoke and rc=2 dead-key rejection. L2 primary cells additionally require positive paired lower-CI95 INV-A2 margins in all 40 comparisons and mean paired `K(4.0)/K(0.25) >= 1.5` in all 12 stratum/regime contexts. The Wave F2a sizing recommendation is the maximum per-primary-cell `ceil((1.96*CV/0.15)^2)`, floored at the 10-seed verification base; it is evidence for the next production decision, not a launch authorization.
6. **Schema/provenance.** `PatchTableV2` Schema v2 provenance now carries `motility_swim_speed_m_per_s` and `motility_surface_sensing_enabled` as required fields locked to `0.776e-6` and `false` for this verification generation. These are calibration provenance only; they introduce no tabulated ecology coefficient and do not weaken the pure-tabulated F2c dead-key rejection contract. F2b live-patch provenance must serialize the inherited motility regime.
7. **Stop gate.** This amendment authorizes verification evidence only. It does not promote a release image and does not authorize production Wave F2a/F2b/F2c launches.
8. **L0 archival parity boundary for delivery-active fixtures (approved 2026-12-30).** The PR #655 delivery corrections (`c86ed840`, `410ae01c`, merged 2026-12-30) intentionally changed delivery-funded growth/division numerics after the immutable archival image was built. Delivery-active fixtures (e.g. `f1a_col01_cpu` with `metabolism.uptake_limit = delivery`) therefore cannot bitwise-reproduce archival execution by design, exactly parallel to the existing post-fix motility waiver. For such fixtures the L0 gate is: both binaries must execute cleanly, all within-candidate strict gates (repeat determinism, restart parity) apply unchanged, and positive non-interference evidence is the delivery-isolation supplement — the same fixture with `metabolism.uptake_limit = none` must remain bitwise identical between the archival and candidate images, isolating the intentional delivery correction as the sole divergence source. Measured at execution SHA `40da7e09`: delivery-active divergence onset by step 10 (agent count 3129 vs 3118 at step 300), while `uptake_limit=none` is bitwise identical over all 300 steps.

---

## 1. Empirical Diagnosis, Post-PR #645 Context & Preserved Contracts

### 1.1 Why PR #636 reached NO-GO (PR #641 & PR #644 measured evidence)

The PR #636 mechanism pair—a 3D spherical volume-fraction probe (`R_c = 3 µm`, `phi_arrest in {0.14, 0.25, 0.50}`) plus an unbounded inward drift velocity (`U_ret in {1e-8, 3e-8, 1e-7, 3e-7} m/s`, fixed `lambda_ret = 30 µm`)—was implemented as default-off CPU physics and verified in PR #641 (`l1_l3_verification.json`, candidate binary SHA-256 `a03ed21d40421080235d4b71ad69715dcad32420f74fb5ed3dc7fb72705cce50`). It passed strict default-off non-interference (`30/30` exact-state comparisons bit-identical against clean `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`, `2/2` F2c dead-key rejections, `203/203` OpenMPI CTests) but reached a decisive **NO-GO** on the widened `12 × 8 = 96`-arm L1 screen (`93/96` `horizon_reached`, `3/96` `timeout_7200s`, `11/96` individually passing cells, **`0/12` admissible pairs**, plateau size `0`, and **`30/46` evaluable `INV-A2` violations**).

Measured L1 group summaries from `l1_l3_verification.json` (`96` rows, seed `20262001`, 24 h horizon):

| Supply (`s`) | Stratum | Oxygen regime | Passing / 12 | Timeouts | `K_micro` range (`cells/mm²`) | Terminal log-slope (`h⁻¹`, 18–24 h) | `mu_gross` (`s⁻¹`) | `shed_rate` (`s⁻¹`) |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| `0.25` | `Crypt` | `anoxic` | 0 | 0 | `207.9 – 1,385.7` | `+0.0903 to +0.1155` | `2.31e-5 – 2.61e-5` | `0.00e+0 – 6.11e-6` |
| `0.25` | `ExposedDistal` | `anoxic` | 0 | 0 | `100.0 – 1,136.5` | `+0.0000 to +0.1155` | `2.34e-5 – 2.66e-5` | `0.00e+0 – 3.09e-5` |
| `0.25` | `Crypt` | `tissue_robin_healthy_dtn` | 0 | 0 | `1,236.5 – 5,225.4` | `+0.0720 to +0.1877` | `4.44e-5 – 5.17e-5` | `3.74e-6 – 1.33e-5` |
| `0.25` | `ExposedDistal` | `tissue_robin_healthy_dtn` | 0 | 0 | `431.7 – 3,171.4` | `+0.0733 to +0.2310` | `4.88e-5 – 5.41e-5` | `0.00e+0 – 1.30e-5` |
| `4.0` | `Crypt` | `anoxic` | 3 | 0 | `3,346.0 – 465,542.9` | `-0.0084 to +0.2754` | `4.94e-5 – 1.05e-4` | `1.83e-6 – 1.00e-4` |
| `4.0` | `ExposedDistal` | `anoxic` | 2 | 0 | `325.4 – 434,222.2` | `+0.0000 to +0.3068` | `6.81e-5 – 1.37e-4` | `6.68e-6 – 1.34e-4` |
| `4.0` | `Crypt` | `tissue_robin_healthy_dtn` | 4 | 1 | `5,682.5 – 614,961.9` | `-0.0016 to +0.1391` | `1.70e-5 – 1.80e-4` | `5.67e-7 – 1.69e-4` |
| `4.0` | `ExposedDistal` | `tissue_robin_healthy_dtn` | 2 | 2 | `36,228.6 – 483,961.9` | `+0.0411 to +0.2081` | `1.81e-5 – 2.31e-4` | `4.88e-6 – 2.32e-4` |

PR #641 and PR #644 established **three coupled structural failure modes** that cannot be repaired by parameter tuning inside PR #636:

1. **Geometric mismatch of the 3D spherical volume probe (`R_c = 3 µm`) against epithelial monolayer packing.** Under inward retention, cells accumulate into a quasi-2D sheet `0.078–0.185 µm` above `z = 0` (thinner than one cell radius `R_0 = 0.50 µm`). Even at `614,962 cells/mm²` (`9.5×` the `65,000 cells/mm²` packing ceiling; `Crypt/healthy/s=4`, `U_ret = 3e-7`, `phi_arrest = 0.25`, `N = 64,762`), a hemisphere of radius `R_c = 3 µm` (`V_hemi = 56.55 µm³`) contains mostly empty lumen above the sheet, so `phi_3D` never reaches `phi_arrest` and realized growth remains positive (`7.4e-6 s⁻¹`, terminal slope `+0.067 h⁻¹`).
2. **Unbounded drift-induced low-supply exponential drift (`47/48` `s = 0.25` rows nonstationary).** Because `U_ret` pulls every captured cell into the wall with no site-capacity limit, loss collapses toward zero (`0–1.3e-5 s⁻¹`) once compressed while growth remains positive (`2.3e-5–5.4e-5 s⁻¹`, i.e., `0.08–0.19 h⁻¹`), driving unending exponential regrowth (`+0.072 to +0.231 h⁻¹`) that cannot reach density arrest within 24 h. The single flat `s = 0.25` row (`ExposedDistal/anoxic`, `U_ret = 1e-8`, `phi = 0.50`) failed positivity (`K = 100.0 cells/mm²`, `final N = 8`).
3. **Low-supply `INV-A2` founding-transient capture asymmetry (`24/24` `s = 0.25` violations, `E/C = 0.34–0.84`).** PR #644 proved that `Simulation::init_population` (`legacy`, `z_max = L_z / 2`) seeds founders across `[0, 30 µm]` in `Crypt` (`L_z = 60 µm`) vs `[0, 75 µm]` in `ExposedDistal` (`L_z = 150 µm`). A fixed `lambda_ret = 30 µm` drift zone therefore captures **100%** of `Crypt` founders but only **40%** of `ExposedDistal` founders, while the `alpha_in = 0.05` inner-mucus barrier at `z = 100 µm` acts as a 95%-reflecting one-way escape valve. Consequently, 0–6 h loss in `ExposedDistal` is `1.7–2×` `Crypt` (`10.04` vs `5.41 d⁻¹` at `U_ret = 1e-8`; `5.14` vs `3.48 d⁻¹` at `U_ret = 1e-7`), dropping `ExposedDistal` to `n ~ 2` vs `Crypt n ~ 10–12`; identical 12–24 h per-capita division rates (`2.48–4.21` vs `2.62–4.23 d⁻¹`) then amplify that founding deficit across 24 h.
4. **High-supply anoxic `INV-A2` inversion (`6/12` `s = 4.0` anoxic violations, `E/C = 0.67–0.93`, clustered at `U_ret >= 1e-7`).** Both strata were `2–7×` overpacked (`105k–465k cells/mm²`). PR #644 hypothesized that this secondary inversion reflects imposed (`carbon_z_gradient = true` in `Crypt`) vs emergent depletable (`carbon_z_gradient = false` in `Exposed`) carbon fields under extreme overpacking. This RFC pre-registers a direct z-resolved carbon-field diagnostic at `t = 24 h` on `s = 4.0 / anoxic` (Section 3.4) to test whether eliminating overpacking eliminates this inversion or exposes an independent carbon-boundary contract issue.

### 1.2 Post-PR #645 Wave F4 closure context

PR #645 (`5297870bc06fe20d85836f1d2d7894d2e86874f1`) closed Wave F4b under the amended Poisson telemetry reconciliation gate (`280/280` GPU-Spot arms from launch `20261227T202256Z`, execution SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`, archival image digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`): grand prophage `2785 / 2829.87` (`z = -0.8435`), grand SOS `19043 / 19171.96` (`z = -0.9314`), `0` per-arm Holm rejections (`540` active tests, FWER `alpha = 0.01`), `0` pooled-cell Holm rejections (`27` active tests, min chi-square `p = 0.0483`), and `F4B_PROPHAGE_HAZARD_HANDOFF.json` status **`CALIBRATED_POST_WAVE_F4`**. Wave F2 (`PatchTableV2`) is now the sole upstream blocker to Layer-2/Layer-3 execution, making strict bit-for-bit non-interference against `5cef4d36` (preserving zero re-execution of Wave F1 and Wave F4) mandatory.

### 1.3 Contracts preserved verbatim

This successor RFC does **not** alter:

- `PatchTableV2` Schema v2 / format version 4 / `INTERFACES_V2` (`src/layer2/patch_table_v2.cpp` fail-closed loader).
- Primary supply knots `{0.25, 0.5, 1.0, 2.0, 4.0}` and held-out midpoints `{0.35, 0.71, 1.41, 2.83}`.
- The 3 strata (`Crypt`, `ExposedProximal`, `ExposedDistal`) × 4 Stage-0 DtN/anoxic oxygen regimes, canonical oxygen hash `7bfe901346d98657`, `yield_carbon = 3.18 mol/kg`, `acid_inhibition_enabled = false`, `grid_dx = 4.0e-6 m`, `bio_dt = 60 s`.
- Mandatory PR #632 Wave F2 config corrections: `carbon_z_gradient = false` on exposed strata (`lumen_top_carbon_robin = true`) only, `true` on `Crypt`; A5 anoxic metabolic-switch parity.
- `INV-A2` (`ExposedProximal >= Crypt` and `ExposedDistal >= Crypt` in mean `K_micro`), packing ceiling `K_micro < 65,000 cells/mm²` (`<= 6.5e4 cells/mm²`), 24 h terminal 6 h (`18–24 h`) stationarity `|d ln N / dt| <= 0.05 h⁻¹`, positivity (`final N >= 20`, terminal-window mean `>= 20`), `0% population_stop`, zero immigration, zero negative O₂ excursions, all-species clip/flux `<= 1e-4`.
- `F2b` `live_physics_mode = "inherit"` on CPU-only `60 × 60 µm` live audit patches (`MucusSegment::live_config_for`), and `F2c` pure-tabulated execution rejecting dead Layer-1 mechanism keys (`rc = 2`).
- Strict default-off bit-for-bit non-interference against immutable `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`.

---

## 2. Successor Mechanism Design

Both successor mechanisms are physically generic Layer-1 mucosal mechanisms, stratum-independent (no per-stratum coefficient overrides), strictly opt-in (default-off), deterministic under OpenMP/MPI/checkpoint-restart, and non-interfering with `Simulation::rng_`.

**Hypothesis (not yet measured in full GutIBM C++):** pairing (A) a 2D projected epithelial areal-occupancy crowding brake calibrated directly to `<= 6.5e4 cells/mm²` monolayer packing with (B) a reversible saturating inner-mucus attachment-detachment equilibrium stabilizes both `s = 0.25` (bound-site-limited equilibrium) and `s = 4.0` (2D crowding-limited equilibrium) within 24 h while preserving `INV-A2` and `F2b` `live_physics_mode = "inherit"` parity. Validation rests entirely on Gates L0–L4 (Sections 5–6).

### 2.1 Mechanism A: 2D Projected Epithelial Areal-Occupancy / Thin-Slab Crowding Brake (`space_limited_growth` v2)

#### Mathematical formulation

Replace the 3D spherical probe (`volume_3d`) with a **2D projected epithelial areal-occupancy** observable around each mechanically participating focal agent $i$ over a periodic-XY circular disk of radius $R_{2\mathrm{D}}$ and configurable axial window $H_{\mathrm{slab}}$ (`slab_height_m`):

$$\theta_{2\mathrm{D},i} = \frac{\sum_{j \in \mathcal{N}_{xy}(x_i, y_i;\, R_{2\mathrm{D}}, H_{\mathrm{slab}}),\; j \neq i} \pi R_j^2}{\pi R_{2\mathrm{D}}^2}, \qquad R_j = \left(\frac{3 m_j}{4\pi \rho_{\mathrm{cell}}}\right)^{1/3},$$

$$f_{\mathrm{space}}(\theta_{2\mathrm{D},i}) = \max\!\left(0,\; 1 - \frac{\theta_{2\mathrm{D},i}}{\theta_{\mathrm{arrest}}}\right), \qquad \mu_{\mathrm{pos,eff}} = \mu_{\mathrm{pos}} \, f_{\mathrm{space}}(\theta_{2\mathrm{D},i}),$$

where:
- $m_j$ is neighbor biomass from the pre-step `biomass_snapshot` (matching `space_limited_growth.cpp` OpenMP race-free semantics) and $\rho_{\mathrm{cell}} = 1{,}100\;\mathrm{kg/m}^3$ (`CELL_DENSITY_DEFAULT`).
- $\mathcal{N}_{xy}(x_i, y_i; R_{2\mathrm{D}}, H_{\mathrm{slab}})$ is the set of mechanically participating agents (live cells and mechanically participating corpses, deduplicated by `identity.tag`, excluding focal agent $j = i$) whose lateral minimum-image distance satisfies $\Delta x_{\mathrm{pbc}}^2 + \Delta y_{\mathrm{pbc}}^2 \le R_{2\mathrm{D}}^2$ and whose axial coordinate satisfies:
  - **Full-column epithelial projection (`slab_height_m = 0.0`, primary mode):** all $z_j \in [z_{\mathrm{lo}}, z_{\mathrm{hi}}]$. Every cell in the mucosal column projects onto the epithelial footprint, directly matching the column-integrated observable `K_micro = N / (L_x L_y)` and preventing vertical buckling or multilayer stacking from bypassing the `65,000 cells/mm²` ceiling.
  - **Thin-slab projection (`slab_height_m > 0`, L2 sensitivity mode):** $|z_j - z_i| \le H_{\mathrm{slab}} / 2$ (non-periodic in $z$). Preserved as a parameterized generalization to test whether finite axial interaction thickness (`H_slab in {10, 30} µm`) alters crowding arrest or multilayering.
- **Neighbor-only summation ($j \neq i$):** eliminates single-cell self-occupancy bias at low supply (`s = 0.25`), guaranteeing $\theta_{2\mathrm{D},i} = 0$ and $f_{\mathrm{space}} = 1.0$ for an isolated founder.
- Because lateral boundaries $(x, y)$ are periodic in all PatchTableV2 and F2b patches (with $R_{2\mathrm{D}} < \min(L_x, L_y)/2$), the disk area $\pi R_{2\mathrm{D}}^2$ requires no boundary clipping. (If a non-periodic $x$ or $y$ domain ever enables `projected_2d`, exact circle-rectangle intersection area is used.)

#### Direct calibration to physical monolayer packing (`<= 6.5e4 cells/mm²`)

Using exact GutIBM cell geometry (`CELL_RADIUS_DEFAULT` $R_0 = 0.50\;\mu\mathrm{m}$, division at $2 m_0$, steady-state asynchronous exponential age distribution $p(m) = 2 m_0 / m^2$ on $[m_0, 2 m_0]$):
- Newborn projected sphere area: $A_{\mathrm{birth}} = \pi R_0^2 = 0.7854\;\mu\mathrm{m}^2$.
- Pre-division projected sphere area: $A_{\mathrm{prediv}} = \pi R_0^2 \cdot 2^{2/3} = 1.2467\;\mu\mathrm{m}^2$.
- Steady-state population-mean projected sphere area:
  $$\bar{A}_{\mathrm{cell}} = \pi R_0^2 \cdot 6\left(1 - 2^{-1/3}\right) = 0.9722\;\mu\mathrm{m}^2.$$
- At the mandated packing ceiling $K_{\mathrm{warn}} = 65{,}000\;\mathrm{cells/mm}^2$ ($N_{\mathrm{patch}} = 5{,}850$ on $0.09\;\mathrm{mm}^2$), the mean bare-sphere 2D projected area fraction is:
  $$\theta_{2\mathrm{D}}(65{,}000\;\mathrm{cells/mm}^2) = 0.065\;\mathrm{cells/\mu m}^2 \times 0.9722\;\mu\mathrm{m}^2 = \mathbf{0.0632}.$$

Therefore, choosing $\theta_{\mathrm{arrest}} < 0.0632$ directly calibrates growth arrest below `65,000 cells/mm²` via a purely local physical observable:

| $\theta_{\mathrm{arrest}}$ (bare sphere) | Asymptotic arrest $K_{\mathrm{eq}} = \theta_{\mathrm{arrest}} / \bar{A}_{\mathrm{cell}}$ (`cells/mm²`) | Headroom vs `65,000 cells/mm²` | Equivalent effective monolayer packing for physiological rod+glycocalyx *E. coli* ($A_{\mathrm{rod+EPS}} = 3\text{--}5\;\mu\mathrm{m}^2$) |
|---:|---:|---:|---:|
| `0.030` | `30,859` | `-52.5%` | `9.3% – 15.4%` |
| `0.045` | `46,289` | `-28.8%` | `13.9% – 23.1%` |
| `0.060` | `61,718` | `-5.0%` | `18.5% – 30.9%` |

*Physical interpretation & literature grounding:* Because GutIBM represents rod-shaped *E. coli* + EPS glycocalyx (`~3–5 µm²` real surface footprint) as equivalent-volume `0.5 µm` spheres (`0.9722 µm²` projected area), bare-sphere $\theta_{\mathrm{arrest}} \in \{0.030, 0.045, 0.060\}$ corresponds to `~9–31%` effective monolayer areal occupancy—the regime where bacterial monolayers transition into mechanical crowding, interfacial morphogenesis, and thin-layer division arrest: [Meacock et al. 2020](https://doi.org/10.1038/s41567-020-01070-6) (Metadata/Abstract; bacterial monolayer crowding and motility-packing transition), [Amchin et al. 2022](https://doi.org/10.1371/journal.pcbi.1010063) (Metadata/Abstract; confinement effects on bacterial population spreading), [Martínez-Calvo et al. 2025](https://doi.org/10.1103/physrevx.15.011016) (Metadata/Abstract; interfacial morphodynamics of proliferating microbial communities), [Angeles-Martinez & Hatzimanikatis 2021](https://doi.org/10.1371/journal.pcbi.1009158) (Abstract/full-text excerpts cited in PR #636; crowding onset above ~14% volume fraction in tested *E. coli* biofilm scenarios), [Schreck et al. 2023](https://doi.org/10.1073/pnas.2208361120) (full-text excerpt cited in PR #636; thin-layer growth concentration under crowding), and [Le Blanc et al. 2026](https://doi.org/10.1038/s41467-026-76492-6) (Abstract cited in PR #636; confinement pressure and division arrest in proliferating *E. coli*). These citations support the 2D/thin-layer crowding mechanism class; no numeric constant is copied directly from them.

#### Structural prior for $R_{2\mathrm{D}}$ and exact MPI halo compatibility

- Central structural prior: **$R_{2\mathrm{D}} = 8.0\;\mu\mathrm{m}$** (sensitivity tails `{5.0, 10.0} µm`).
- **Statistical sufficiency:** At $K = 65{,}000\;\mathrm{cells/mm}^2$, a disk of radius $R_{2\mathrm{D}} = \{5, 8, 10\}\;\mu\mathrm{m}$ contains on average $\{5.11,\; 13.07,\; 20.42\}$ neighbors, avoiding extreme Poisson quantization at $R = 3\;\mu\mathrm{m}$ (`1.84` cells) while remaining strictly local ($R_{2\mathrm{D}} \ll 30\;\mu\mathrm{m} = L_{\min,\mathrm{F2b}}/2$).
- **Exact 1-halo MPI invariance:** `Domain::decompose()` (`src/core/domain.cpp`) performs pure **1D x-slab decomposition** (`ghost_width = 10.0e-6 m`, zero y- or z-decomposition). Therefore every ghost exchange already transfers full-column `[z_lo, z_hi]` agents within `10 µm` of the x-rank seam. Enforcing `probe_radius_m <= domain.ghost_width` (matching PR #641 post-scan hardening) guarantees bit-exact `np=1 == np=4` occupancy for both `slab_height_m = 0.0` (full-column) and any finite `slab_height_m > 0`.
- **Spatial hash query:** Add `SpatialHash::query_cylinder_periodic_xy(pos, radius, slab_height_m, periodic_x, periodic_y)` inheriting PR #641's periodic-seam `+1` widening in `ix`/`iy` and scanning `iz` across all populated z-buckets when `slab_height_m == 0.0` (only `60/10 = 6` buckets in `Crypt` and `150/10 = 15` buckets in `Exposed`, preserving $O(N)$ complexity) or `[iz_min, iz_max]` spanning `pos.z ± slab_height_m/2` when `slab_height_m > 0`.

#### Configuration schema (`space_limited_growth` v2)

```text
space_limited_growth.enabled=false                   # shipped default
space_limited_growth.mode="projected_2d"             # "projected_2d" (default when enabled) | "volume_3d" (deprecated legacy)
space_limited_growth.probe_radius_m=0.0              # R_2D; required in (0, min(ghost_width, Lx/2, Ly/2)]
space_limited_growth.arrest_areal_fraction=0.0       # theta_arrest; required in (0, 0.9069] when mode="projected_2d"
space_limited_growth.slab_height_m=0.0               # 0.0 = full column [z_lo, z_hi]; >0 = thin slab |dz| <= H_slab/2
# Deprecated PR #636 key (accepted only when mode="volume_3d", rejected in Wave F2 production validators):
space_limited_growth.arrest_volume_fraction=0.0
```

Validation rules (fail-closed):
- When `enabled = true` and `mode = "projected_2d"`: require finite `probe_radius_m > 0`, `probe_radius_m <= domain.ghost_width`, `probe_radius_m <= 0.5 * min(Lx, Ly)`, finite `arrest_areal_fraction in (0, 0.9069]` (2D hexagonal close-packing limit $\pi/(2\sqrt{3})$), finite `slab_height_m >= 0`, and reject non-zero `arrest_volume_fraction` (preventing silent misconfiguration).
- When `enabled = true` and `gpu.enabled = true`: fail closed unless identical device parity is implemented and tested.
- `f_space` applies strictly to positive growth before carbon-demand accounting in every CPU metabolism path (delivery and non-delivery); maintenance is unchanged; no hard population cap or forced mortality is permitted.

---

### 2.2 Mechanism B: Reversible Inner-Mucus / Epithelial Attachment-Detachment Equilibrium with Saturating Binding Sites (`mucosal_adhesion`, replacing `mucosal_retention`)

#### Retirement of unbounded drift (`mucosal_retention`)

Unbounded inward drift (`mucosal_retention.inward_velocity_m_per_s`) is structurally retired for PatchTableV2:
- `mucosal_adhesion.enabled = true` and `mucosal_retention.enabled = true` are **mutually exclusive** (parser fails closed).
- Wave F2 production config validators reject `mucosal_retention.enabled = true` and reject `space_limited_growth.mode = "volume_3d"`.
- `mucosal_retention` keys remain default-off in the parser solely so PR #641's historical ledger can be audited and F2c dead-key rejection tests continue to reject all Layer-1 keys (`mucosal_adhesion`, `mucosal_retention`, `space_limited_growth`).

#### Mathematical formulation

Each living non-ghost agent carries one explicit boolean adhesion state: `bool a.flags.mucosal_attached = false`.

1. **Binding zone definition ($z_{\mathrm{rel}} = z_i - z_{\mathrm{lo}} < z_{\mathrm{bind}}$):**
   - `binding_zone_mode = "inner_mucus"` (primary mode): binds cells throughout the locked inner mucus layer `z_rel < z_bind`, where `z_bind = mucus_dualzone.inner_thickness_m` (`30 µm` in `Crypt`, `100 µm` in `ExposedProximal` / `ExposedDistal`).
   - **F2b inheritance resolution:** Because `experiments/wave_f2/configs.py` does not set `mucus_dualzone.enabled` on the outer Layer-2 `SimulationConfig` (it configures `layer2.use_dualzone_150um_stratum` and `layer2.patch_depth_m` instead), `MucusSegment::live_config_for(patch)` resolves `live.mucosal_adhesion.resolved_binding_zone_depth_m` deterministically from the patch stratum when `binding_zone_mode == "inner_mucus"` and `!live.mucus_dualzone.enabled`: `min(30e-6, Lz)` for `PatchType::Crypt` and `min(100e-6, Lz)` for `ExposedProximal`/`ExposedDistal` when `use_dualzone_150um_stratum == true` (failing closed if ambiguous). Standalone Layer-1 runs (`!layer2.enabled`) with `binding_zone_mode = "inner_mucus"` and `mucus_dualzone.enabled = false` fail closed unless `binding_zone_depth_m > 0` is explicitly supplied (`binding_zone_mode = "explicit_depth"`).
   - **Crypt-resident orthogonality:** Agents with `a.flags.in_crypt == true` (`crypt_migration`) are exempt from mucosal adhesion (any cell entering a crypt detaches immediately and cannot bind while `in_crypt == true`).

2. **Intensive volumetric saturating binding-site pool:**
   Define a stratum-independent volumetric concentration of available mucin/epithelial adhesion sites $c_{\mathrm{site}}$ (`binding_site_density_per_m3`, units $\mathrm{sites/m}^3$) across the patch's binding volume $V_{\mathrm{bind}} = L_x L_y z_{\mathrm{bind}}$:
   $$B_{\max}^{\mathrm{patch}} = c_{\mathrm{site}} \, L_x L_y \, z_{\mathrm{bind}}, \qquad \psi(t) = \frac{N_{\mathrm{attached}}^{\mathrm{global}}(t)}{B_{\max}^{\mathrm{patch}}},$$
   where $N_{\mathrm{attached}}^{\mathrm{global}}(t)$ is the exact step-start count of living attached agents across all MPI ranks (`MPI_Allreduce(..., MPI_SUM)` — one `int64_t` scalar per step, exact `np=1 == np=4`).

3. **Reversible first-order attachment-detachment transitions (once per `bio_dt` step):**
   - **Detachment (attached agents, `a.flags.mucosal_attached == true`):**
     - Forced immediate detachment if `z_rel >= z_bind` (e.g., pushed past the inner-mucus boundary by mechanical repulsion) or `a.flags.in_crypt == true`.
     - Otherwise stochastic dissociation with probability:
       $$p_{\mathrm{off}} = 1 - \exp(-k_{\mathrm{off}}\,\Delta t).$$
   - **Attachment (free agents inside binding zone, `!mucosal_attached && !in_crypt && z_rel < z_bind`):**
     - Saturating Langmuir association rate using the step-start global occupancy $\psi(t)$:
       $$k_{\mathrm{on,eff}}(t) = k_{\mathrm{on}} \max\!\left(0,\; 1 - \psi(t)\right), \qquad p_{\mathrm{on}}(t) = 1 - \exp\!\left(-k_{\mathrm{on,eff}}(t)\,\Delta t\right).$$
   - **Deterministic simultaneous-step evaluation:** Both transitions are evaluated from the step-start snapshot `psi(t)` using a **stateless counter-based PRNG** (`SplitMix64` keyed on `(cfg.seed, step_count, agent.identity.tag, kMucosalAdhesionSalt)`). This guarantees:
     - **Zero consumption of `Simulation::rng_`** (preserving exact RNG stream isolation).
     - **Zero rank-order or OpenMP-schedule dependence** (`np=1 == np=4` bit-exact, continuous == checkpoint/restart bit-exact with no extra checkpoint RNG state).

4. **Physical behavior of attached agents and division daughter release:**
   - **Motility & advection:** Attached agents (`mucosal_attached == true`) skip `FixMotility::update_agent` (zero active swimming displacement and zero motility RNG draws) and skip `advection_.advect`, remaining anchored at their bound coordinate inside the mucin gel.
   - **Mechanics preserved:** Attached agents **remain active in `FixMechanics` soft-sphere repulsion** (and contribute to `space_limited_growth` projected occupancy). Because there is no unbounded inward drift velocity, cells remain distributed throughout the `30–100 µm` inner mucus layer rather than collapsing into PR #641's `0.078 µm` singular wall sheet.
   - **Daughter release rule (`FixMetabolism::perform_divisions`):** When a bound mother divides, the mother retains `mucosal_attached = true` (occupying its existing binding site) while the **daughter is born detached (`daughter.flags.mucosal_attached = false`)** at the standard `2 * a.radius` offset (subject to existing `apply_daughter_dualzone_barrier`).

#### Why this solves low supply (`s = 0.25`), high supply (`s = 4.0`), `INV-A2`, and `F2b` parity simultaneously

1. **Resolves PR #644's `100% vs 40%` founder capture asymmetry with zero per-stratum overrides.** Because `init_population` (`legacy`, `[0, L_z/2]`) seeds `Crypt` in `[0, 30 µm]` and `Exposed` in `[0, 75 µm]`, binding across `z < z_inner` (`30 µm` in `Crypt`, `100 µm` in `Exposed`) covers **100% of founders in all three strata** at $t = 0$. At $k_{\mathrm{on}} = 6.0\;\mathrm{h}^{-1}$ (`t_1/2 = 6.9 min`), founders attach rapidly across the entire inner mucus layer before motility diffusion can push them past the `alpha = 0.05` one-way valve.
2. **Stabilizes low supply (`s = 0.25`) within 24 h without a hard cap.** When $\mu < \gamma_{\mathrm{free}}$ (free-cell escape exceeds growth, e.g., `anoxic s = 0.25`: $\mu \approx 0.09\;\mathrm{h}^{-1} < \gamma_{\mathrm{free}} \approx 0.35\text{--}0.40\;\mathrm{h}^{-1}$), the bound pool saturates near $N_b^* \approx B_{\max}^{\mathrm{patch}}$ within `~6–14 h`. All surplus divisions from bound mothers are released as free daughters that wash out at rate $\gamma_{\mathrm{free}} - \mu > 0$, yielding the smooth endogenous analytical equilibrium:
   $$N_b^* \approx B_{\max}^{\mathrm{patch}}\left(1 - \frac{k_{\mathrm{off}}}{k_{\mathrm{on}}\,\phi_f^*}\right), \qquad N_f^* \approx \frac{\mu + k_{\mathrm{off}}}{\gamma_{\mathrm{free}} - \mu} N_b^*, \qquad N_{\mathrm{eq}}(s=0.25) = N_b^* + N_f^* \propto B_{\max}^{\mathrm{patch}}.$$
   Because $N_{\mathrm{eq}}$ is strictly proportional to $B_{\max}^{\mathrm{patch}} / (L_x L_y) = c_{\mathrm{site}} z_{\mathrm{bind}}$, `Exposed` (`z_bind = 100 µm`) naturally holds a **`~3.0–3.3×` higher endogenous density than `Crypt` (`z_bind = 30 µm`)** from locked anatomy alone—satisfying **`INV-A2` structurally** without per-stratum tuning.
3. **Stabilizes high supply (`s = 4.0`) below `65,000 cells/mm²` while preserving `INV-A2`.** When $\mu > \gamma_{\mathrm{free}}$ (`s = 4.0`: measured weak-retention $\mu \approx 0.37\text{--}0.56\;\mathrm{h}^{-1}$ in `Crypt` and `0.48–0.80 h⁻¹` in `ExposedDistal`), the free subpopulation grows until Mechanism A reduces $\mu_{\mathrm{pos,eff}} = \mu_{\max} f_{\mathrm{space}}(\theta_{2\mathrm{D}})$ down to $\gamma_{\mathrm{free}}$:
   $$K_{\mathrm{eq}}(s = 4.0) \approx K_{\mathrm{arrest}}\left(1 - \frac{\gamma_{\mathrm{free}}}{\mu_{\max}}\right) < 65{,}000\;\mathrm{cells/mm}^2.$$
   Both strata equilibrate smoothly within 18–24 h well below `65,000 cells/mm²`, and because `Exposed` has both a deeper inner-mucus reservoir (`100 µm`) and higher measured luminal-Robin growth rate ($\mu_{\max,\mathrm{Exp}} > \mu_{\max,\mathrm{Crypt}}$), `Exposed >= Crypt` (`INV-A2`) holds across both supply regimes.
4. **Exact scale invariance between `F2a` (`300 × 300 µm`) and `F2b` (`60 × 60 µm`).** Because $B_{\max}^{\mathrm{patch}} = c_{\mathrm{site}} L_x L_y z_{\mathrm{bind}}$ scales linearly with patch area $L_x L_y$, the intensive equilibrium density $K_{\mathrm{eq}} = N_{\mathrm{eq}} / (L_x L_y)$ is identical on `0.09 mm²` (`F2a`) and `0.0036 mm²` (`F2b`), ensuring exact `live_physics_mode = "inherit"` parity.

*Physical interpretation & literature grounding:* Secreted colonic MUC2 mucin forms a dense, stratified inner mucus matrix (`~30–100 µm`) with finite glycan binding capacity for *E. coli* adhesins (including type-1 pili FimH and mucin-binding adhesins): [Azimzadeh et al. 2025](https://doi.org/10.1126/sciadv.adp7066) (Abstract; *E. coli* FimH binding throughout secreted colonic mucus layers and epithelial cells), [Phung et al. 2025](https://doi.org/10.1002/mnfr.202400705) (Abstract/full-text excerpts; multistep transport and mucosal adhesion of gut *E. coli*), [Johansson et al. 2013](https://doi.org/10.1136/gutjnl-2012-303207) (Metadata/Abstract; inner colonic mucus layer structural organization), [Ringot-Destrez et al. 2017](https://doi.org/10.1042/bst20160167) (Metadata/Abstract; bacterial adhesins binding human gastrointestinal mucins), [Mack & Sherman 1991](https://doi.org/10.1128/iai.59.3.1015-1023.1991) (Metadata/Abstract; saturable colonic mucin binding inhibition of *E. coli*), and [Hayes et al. 2018](https://doi.org/10.1038/s41598-018-32366-6) (Metadata/Abstract; commensal microbiota interactions with colonic mucus structure). These works justify reversible saturable inner-mucus binding as a physical mechanism class; no kinetic constant is adopted directly from literature.

#### Rejected design alternatives (documented explicitly)

1. **Continuous deterministic Langmuir mobility damping (`v_eff = (1 - f_bound) v_motility`, no agent flag):** Rejected because uniform motility reduction scales effective diffusion quadratically as $(1 - f_{\mathrm{bound}})^2$, alters `FixMotility` Weber–Fechner aerotaxis / `cluster_suppress_threshold` nonlinearly for every cell simultaneously, and cannot represent discrete bound-mother / free-daughter release at site saturation.
2. **Local-disk binding-site saturation (`R_bind <= 10 µm` inside 1-halo ghost width):** Rejected because at $B_{\max} = 300\text{--}1{,}700\;\mathrm{sites/mm}^2$, mean inter-site spacing is `24–58 µm`; a `10 µm` disk holds only `0.09–0.53` sites (`< 1`), causing integer discretization / random-sequential-adsorption quantization (`~7,000 cells/mm²`) that destroys sensitivity to `c_site`. Global patch `V_bind` occupancy via a single scalar `MPI_Allreduce` eliminates discretization artifacts, preserves `np=1 == np=4` exactness, and stays strictly scale-invariant across `F2a` and `F2b`.

#### Configuration schema (`mucosal_adhesion`)

```text
mucosal_adhesion.enabled=false                     # shipped default
mucosal_adhesion.binding_zone_mode="inner_mucus"   # "inner_mucus" (default) | "explicit_depth"
mucosal_adhesion.binding_zone_depth_m=0.0          # required in (0, Lz] when mode="explicit_depth"
mucosal_adhesion.binding_site_density_per_m3=0.0   # c_site (sites/m^3); required >0 when enabled
mucosal_adhesion.attach_rate_per_s=0.0             # k_on (1/s); required >0 when enabled
mucosal_adhesion.detach_rate_per_s=0.0             # k_off (1/s); required >0 when enabled
```

#### C++ execution, MPI transfer, and HDF5 persistence contract

- **`AgentFlags` (`src/core/agent.h`):** Add `bool mucosal_attached = false;` (zero behavioral change when `mucosal_adhesion.enabled == false`).
- **MPI serialization (`src/core/agent_transfer.cpp`):** Bump transfer magic from `kAgentTransferV3Magic = -3` to `kAgentTransferV4Magic = -4` (adding `int32_t mucosal_attached` to `AgentLifecycleXfer`, while keeping V2/V3 reader compatibility).
- **HDF5 serialization (`src/io/hdf5_writer.cpp`, `src/io/hdf5_reader.cpp`):** Write per-agent `mucosal_attached` dataset and summary scalar `attached_fraction` **conditionally only when `cfg.mucosal_adhesion.enabled == true`**. When disabled, HDF5 output schema and bytes remain 100% identical to `5cef4d36`. On restart, missing `mucosal_attached` defaults to `false` (and fails closed if `mucosal_adhesion.enabled == true` on a checkpoint lacking the dataset).
- **Step order (`src/core/simulation.cpp`):** Run `apply_mucosal_adhesion()` once per biological step at the start of `module_physics` (before `FixMotility`, `advection_.advect`, and `FixMechanics`), followed by existing `apply_mucus_dualzone_barrier` and `check_washout`.
- **GPU fail-closed guard:** Parser rejects `gpu.enabled == true && mucosal_adhesion.enabled == true` until identical device parity is implemented and verified.

#### Known structural uncertainties (flagged upfront for L1 testing)

1. **Aerotaxis-depressed free escape at `healthy s = 0.25`:** Under `tissue_robin_healthy_dtn`, downward Weber–Fechner aerotaxis (`aerotaxis_sensitivity = 4.0`, `energy_taxis_floor = 0.1`) can bias free cells toward the oxygenated epithelium, reducing effective $\gamma_{\mathrm{free}}$. If $\gamma_{\mathrm{free}}$ drops below $\mu_{\mathrm{healthy}}(s = 0.25) \approx 0.16\text{--}0.19\;\mathrm{h}^{-1}$, free cells leave the bound-site equilibrium and enter slow exponential regrowth toward Mechanism A's crowding ceiling, potentially exceeding `+0.05 h⁻¹` at 24 h. Gate L1 directly tests whether `healthy s = 0.25` remains stationary within 24 h without modifying aerotaxis.
2. **High-supply anoxic carbon-boundary asymmetry (PR #644 Section 3):** If `Crypt` (`carbon_z_gradient = true`) still exceeds `ExposedDistal` (`carbon_z_gradient = false`) on `s = 4.0 / anoxic` even after Mechanism A holds both strata below `65,000 cells/mm²`, the mandatory z-resolved carbon diagnostic (Section 3.4) will isolate whether that residual inversion is a PatchTableV2 carbon-contract issue rather than an adhesion/crowding defect.
3. **Small-patch site quantization in `F2b` (`60 × 60 µm`):** At `c_site = 1.35e13 sites/m³`, `B_max` on `F2b` (`0.0036 mm²`) is `1.46` sites (`Crypt`, `30 µm`) and `4.86` sites (`Exposed`, `100 µm`). Because `psi(t) = N_attached / B_max` is continuous in floating point (clamped at `1.0`), `N_attached` can fluctuate across `{1, 2}` in `Crypt` and `{4, 5}` in `Exposed`—preserving exact mean density scaling, while `F2b` Gate L4 explicitly verifies small-patch stability and variance.
4. **Finite-`N` stochastic shot noise at `s = 0.25`:** At `c_site = 1.35e13 sites/m³`, `Crypt/anoxic/s=0.25` equilibrates around `N ~ 45–50` cells (`K ~ 510 cells/mm²`). Over a 6 h terminal window (`18–24 h`), finite-`N` birth-death fluctuations can occasionally perturb the 6 h log-linear slope near `±0.05 h⁻¹` even when the underlying deterministic mean is flat (quantified transparently in Section 3.3).

---

## 3. Pre-Registered Analytical Grounding & Parameter Identification Protocol

### 3.1 Structural and kinetic priors

Central priors (labeled explicitly as priors, not fitted literature constants):
- Mechanism A: `mode = "projected_2d"`, `R_2D = 8.0 µm` (`<= 10 µm` MPI ghost halo), `slab_height_m = 0.0` (full-column 2D projection).
- Mechanism B: `binding_zone_mode = "inner_mucus"`, `k_on = 1.667e-3 s⁻¹` (`6.0 h⁻¹`, binding half-time `6.9 min`—fast compared to the `~2 h` founding escape time measured in PR #644), `k_off = 2.778e-5 s⁻¹` (`0.10 h⁻¹`, mean bound residence `10 h`, $K_{\mathrm{eq}} = k_{\mathrm{on}}/k_{\mathrm{off}} = 60$).

### 3.2 Primary `3 × 3` factorial scan (two free parameters only)

Only two coefficients are scanned initially:

| Parameter | Candidate values | Derived physical scale | Rationale |
|---|---:|---|---|
| `c_site` (`binding_site_density_per_m3`) | `{1.00e13, 1.35e13, 1.70e13} sites/m³` | `Crypt` (`30 µm`): `B_max = {300, 405, 510} /mm²` (`27.0, 36.4, 45.9` sites on F2a; `1.08, 1.46, 1.84` on F2b)<br>`Exposed` (`100 µm`): `B_max = {1000, 1350, 1700} /mm²` (`90.0, 121.5, 153.0` sites on F2a; `3.60, 4.86, 6.12` on F2b) | Keeps `Crypt/anoxic/s=0.25` safely above the `N >= 20` positivity floor (`~40–60` cells) while preserving `>10×` dynamic range between `s = 0.25` and `s = 4.0` |
| `theta_arrest` (`arrest_areal_fraction`) | `{0.030, 0.045, 0.060}` | `K_eq = {30,859; 46,289; 61,718} cells/mm²` (equivalent to `9.3%–30.9%` rod+EPS monolayer packing) | Brackets monolayer crowding onset strictly below the `65,000 cells/mm²` packing ceiling (`theta_2D = 0.0632`) |

### 3.3 Pre-implementation analytical & stochastic design verification (non-binding theoretical check)

To verify mathematical admissibility prior to C++ implementation, a reduced two-state ODE and discrete birth-death-binding canary were evaluated directly at the measured weak-retention (`U_ret = 1e-8`) gross growth rates from PR #641's ledger (`Crypt`: `0.088, 0.165, 0.368, 0.558 h⁻¹`; `ExposedDistal`: `0.091, 0.188, 0.481, 0.799 h⁻¹` across `{anoxic, healthy} × {s=0.25, s=4.0}`) with conservative free escape rates (`gamma_free = 0.35 h⁻¹` in `Crypt`, `0.40 h⁻¹` in `ExposedDistal`; sensitivity check at equal `0.40 h⁻¹`):

- **`3 × 3` factorial plateau:** **9/9** pairs pass under `(g_c = 0.35, g_e = 0.40 h⁻¹)` (`max|slope| = 0.0281–0.0476 h⁻¹`, `min(E/C) = 1.49–1.73`, `max K = 16,327–32,342 cells/mm²`) and **8/9** pairs pass under equal `(g_c = g_e = 0.40 h⁻¹)` (only `(1.00e13, 0.060)` drifts to `+0.0546 h⁻¹`).
- **Central candidate `(c_site = 1.35e13 sites/m³, theta_arrest = 0.045)` regime summary (conservative `g_c = 0.35, g_e = 0.40 h⁻¹`):**

| Regime | `Crypt K` (`cells/mm²`) | `Crypt` slope (`h⁻¹`) | `Crypt` bound frac | `ExposedDistal K` (`cells/mm²`) | `ExposedDistal` slope (`h⁻¹`) | `Exposed` bound frac | `E/C` ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| `anoxic, s = 0.25` | `510.3` | `+0.0006` | `0.75` | `1,428.0` | `+0.0262` | `0.82` | `2.80` |
| `healthy, s = 0.25` | `732.5` | `+0.0020` | `0.54` | `2,313.6` | `+0.0067` | `0.56` | `3.16` |
| `anoxic, s = 4.00` | `3,337.0` | `+0.0339` | `0.11` | `10,703.5` | `+0.0199` | `0.12` | `3.21` |
| `healthy, s = 4.00` | `15,370.4` | `+0.0314` | `0.02` | `24,339.4` | `+0.0009` | `0.06` | `1.58` |

- **Kinetic OFAT robustness (4/4 pass around central pair):** `k_on in {3.0, 12.0} h⁻¹` and `k_off in {0.05, 0.20} h⁻¹` all remain well within gates (`max|slope| = 0.0335–0.0346 h⁻¹`, `min(E/C) = 1.58–1.59`, `max K = 24,333–24,344 cells/mm²`).
- **20-seed stochastic canary (`anoxic s = 0.25`, seeds `20262101..20262120`, theoretical pre-check):**
  - `ExposedDistal` (`B_patch = 121.5`): `19/20` pass (`K = 1,413.8 ± 107.1 cells/mm²`, `CV = 0.076`, `CI95 = 3.3%`, `min_trough = 36`, `N_fin = [122, 146]`, `slope = [-0.0084, +0.0574] h⁻¹`; 1/20 brief shot-noise slope overshoot with zero extinction).
  - `Crypt` (`B_patch = 36.4`): `19/20` pass (`K = 508.3 ± 31.0 cells/mm²`, `CV = 0.061`, `CI95 = 2.7%`, `min_trough = 32`, `N_fin = [37, 52]`, `slope = [-0.0629, +0.0404] h⁻¹`).
  - *Implication:* This pre-check confirms zero founder-extinction risk (`min_trough >= 32` across 40 trajectories) while transparently flagging that `c_site = 1.70e13` may show lower finite-`N` slope variance than `1.00e13` on `Crypt/anoxic/s=0.25` in the real GutIBM L1/L3 screen. These theoretical results do **not** substitute for GutIBM C++ verification.

### 3.4 Selection rules & mandatory `s = 4.0 / anoxic` z-resolved carbon diagnostic

1. Run the complete `3 × 3` factorial (`72` arms); never cherry-pick a single knot.
2. **Admissible plateau rule:** Require at least **3 passing coefficient pairs** in the `3 × 3` grid, with the selected central pair having at least **1 edge-adjacent passing neighbor**. An isolated passing cell or checkerboard pattern is **NO-GO**.
3. **OFAT kinetic & structural sensitivity tails (Gate L2a):** Around the selected central pair, perturb one factor at a time:
   - Kinetic tails (4): `k_on in {3.0, 12.0} h⁻¹` (at fixed `k_off = 0.10 h⁻¹`), `k_off in {0.05, 0.20} h⁻¹` (at fixed `k_on = 6.0 h⁻¹`).
   - Spatial/crowding tails (4): `R_2D in {5.0, 10.0} µm` (at fixed `slab_height_m = 0.0`), and finite thin-slab `slab_height_m in {10.0, 30.0} µm` (at fixed `R_2D = 8.0 µm`).
4. **Mandatory z-resolved carbon-field diagnostic (PR #644 Section 3):** On the central candidate's `s = 4.0 / anoxic` `Crypt` and `ExposedDistal` arms, dump full chemical grid snapshots at `t = 24 h` (recording z-binned carbon concentration, epithelial-layer depletion ratio `C(z=0)/C_boundary`, and z-binned agent density). This directly resolves whether imposed vs emergent carbon causes any residual anoxic high-supply inversion.
5. **Single global parameter set:** Identical coefficients apply across every stratum, oxygen regime, supply knot, F2a calibration arm, and inherited F2b live patch.

---

## 4. Strict Opt-In Scoping & Cross-Layer Parity

1. **Default-off engine scope:** Both mechanisms ship disabled (`enabled = false`). Explicit `enabled = false` must be bit-identical to omitting the keys (except on pure-tabulated F2c, which rejects even explicit-false dead Layer-1 keys with `rc = 2`).
2. **Wave F2 pairing & deprecation rule:** Wave F2a/F2b production configs must enable `space_limited_growth` (`mode = "projected_2d"`) and `mucosal_adhesion` together after calibration, and must reject deprecated `mucosal_retention` or `volume_3d`. Local L0 unit tests may enable either mechanism independently.
3. **F2b `live_physics_mode = "inherit"` parity:** Top-level `space_limited_growth` and `mucosal_adhesion` structs copy automatically via `SimulationConfig live = *cfg_` in `MucusSegment::live_config_for`. `live_config_for` resolves `mucosal_adhesion.resolved_binding_zone_depth_m` per patch stratum (`30 µm` Crypt / `100 µm` Exposed when `use_dualzone_150um_stratum == true`), validates `probe_radius_m <= 0.5 * patch_lateral_m` (`8 µm <= 30 µm`), and serializes all effective parameters (`mode`, `probe_radius_m`, `arrest_areal_fraction`, `slab_height_m`, `binding_zone_mode`, `effective_binding_zone_depth_m`, `binding_site_density_per_m3`, `attach_rate_per_s`, `detach_rate_per_s`) into live-patch provenance.
4. **F2c purity & no schema escape:** Pure tabulated F2c carries zero Layer-1 mechanism keys (`mucosal_adhesion`, `mucosal_retention`, `space_limited_growth`, and `motility` all rejected with `rc = 2`). `PatchTableV2` format 4 gains only calibration-provenance fields under the SPD010_SURF0 amendment (`motility_swim_speed_m_per_s`, `motility_surface_sensing_enabled`); it gains no tabulated ecology coefficient. Coefficient and image provenance remain verified in the reduction ledger and F2c launch validation.
5. **Wave F1 / Wave F4 isolation:** Wave F1 and Wave F4 manifest generators contain zero occurrences of the new keys; `git diff` on Wave F1/F4 sources remains empty.
6. **CPU-only enabled scope:** Both mechanisms fail closed when `gpu.enabled = true`. Default-off GPU behavior remains regression-tested on `F4a`.

---

## 5. Bit-for-Bit Non-Interference & Regression Gates (Wave F1 & Wave F4 Protection)

The burden of proof is **strict raw IEEE/integer/string exact-state parity** against a clean source build of immutable execution SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` using the committed test-only canonical exact-state digest harness from PR #641 (plus supplemental end-to-end smoke comparison against archival image `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` when present).

### 5.1 Fixture matrix (identical to PR #636 / #641)

| Fixture | Mode | Canonical representative | Horizon | Required comparison |
|---|---|---|---:|---|
| F1a Track D Robin B12 | CPU MPI `np=1` | `COL-01`, seed `20270101`, `bio_dt = 15 s` | 300 steps | canonical exact-state digest, event counters, raw chemical grids |
| F1b closed batch | CPU MPI `np=1` | `COL-04 0p5pct`, seed `20270501`, `bio_dt = 60 s` | 300 steps | same |
| F4a vivo production | CUDA GPU (`host_forced_delivery`) | `f4a_cole1_pI6p5_burst1e5_1pM_s20280401`, `bio_dt = 60 s` | 60 steps | same, baseline vs rebuild on identical GPU model |
| F4a vivo CPU control | CPU MPI `np=1` | same arm, GPU disabled | 60 steps | same |
| F2a mucosal CPU | CPU MPI `np=1` and `np=4` | `Crypt/healthy/s=1`, seed `20262001` | 100 steps each | exact at fixed rank count |
| F2b live inherit | CPU MPI `np=1` | `spat08_09_healthy_proximal`, seed `20262501` | 100 steps | exact segment state, live-patch state, lean-record counters |
| F2c pure tabulated | CPU MPI `np=1` | producer / kill-null synthetic reference pair | 600 s smoke | exact checkpoint metrics, termination state, dead-key `rc=2` rejection |

### 5.2 Required equalities

1. Baseline `5cef4d36` (omitted keys) == candidate build (omitted keys), bit-for-bit across every fixture (`8/8`).
2. Candidate build (omitted keys) == candidate build (explicit `space_limited_growth.enabled = false` and `mucosal_adhesion.enabled = false`), bit-for-bit (`6/6`; F2c instead rejects explicit-false keys with `rc = 2`).
3. Repeat same-rank-count determinism (`8/8`) and continuous vs checkpoint/restart split parity (`8/8`) with mechanisms disabled.
4. Enabled-mechanism determinism (`np=1 == np=4` bit-exact for `mucosal_adhesion` + `projected_2d`, repeat determinism, and continuous == checkpoint/restart split parity including `mucosal_attached` state restoration).
5. Zero occurrences of any Layer-1 mechanism key across all generated Wave F1 and Wave F4 manifests.

**No-reexecution conclusion:** Passing all equalities above proves that the execution paths of completed Wave F1 and `CALIBRATED_POST_WAVE_F4` (PR #645) campaigns are mathematically unchanged and require **zero re-execution**. Any mismatch halts remediation immediately.

---

## 6. Verification Matrix & Execution Strategy (L0–L4)

### 6.1 Execution venue & container provenance policy

- **Gate L0 & exact-state regression:** Run locally / in CI (Serial `-Wall -Wextra`, OpenMPI CTest, non-integration pytest, Ruff, exact-state regression against `5cef4d36`). CUDA build + `F4a` GPU exact-state fixture run on a CUDA-capable host prior to any production ECR promotion (never waived).
- **Gates L1–L4 (248 CPU-only arms, 24 h simulated horizon each):** Rather than bottlenecking on a 2-CPU local VM (~16 h wall clock in PR #641 for 96 arms alone), routine low-cost AWS CPU-Spot execution is authorized upon RFC approval using a **clean-git-SHA candidate container image** tagged separately from production (never mutating or overwriting `release-v2.0.0-5cef4d36`), verified via **clean git SHA and 100% receipt parity against the built container artifact**. Production Wave F2 calibration launch remains a separate explicit approval step.

### 6.2 Gate L0: Build, parser, and unit behavior

Required before any 24 h L1 run:
- Clean Serial (`-Wall -Wextra`) and OpenMPI builds with zero warnings in modified files; full CTest and non-integration pytest pass; CUDA build + F4a GPU exact-state fixture completed pre-ECR.
- Parser unit tests: flat and nested JSON ingestion for `space_limited_growth` (`projected_2d` / `slab_height_m` / `arrest_areal_fraction`) and `mucosal_adhesion`; mutual exclusion between `mucosal_adhesion` and `mucosal_retention`; fail-closed checks for out-of-range parameters, `probe_radius_m > ghost_width`, `probe_radius_m > min(Lx, Ly)/2`, `gpu.enabled = true` with either mechanism enabled, and pure-tabulated F2c dead-key rejection (`rc = 2`) for all three key families.
- Mechanism A (`projected_2d`) unit tests:
  - Isolated founder yields $\theta_{2\mathrm{D}} = 0$ and $f_{\mathrm{space}} = 1.0$ (neighbor-only exclusion verified).
  - Full-column (`slab_height_m = 0`) vs finite thin-slab (`slab_height_m > 0`) separation: vertically stacked agents at identical `(x, y)` and `|dz| = 20 µm` contribute to `slab_height_m = 0` but are excluded by `slab_height_m = 10 µm`.
  - Graded crowding endpoints (`0`, intermediate, `>= theta_arrest`), recovery upon density drop, carbon-demand consistency, maintenance invariance, periodic-seam partial-cell coverage, and exact MPI `np=1 == np=4` ghost-boundary counting (every straddling cell counted exactly once).
  - Monotonic high-nutrient terminal density ordering across `theta_arrest in {0.030, 0.045, 0.060}`.
- Mechanism B (`mucosal_adhesion`) unit tests:
  - Saturating occupancy: `N_attached` equilibrates around `B_max` and never suffers unbounded growth when $\mu < \gamma_{\mathrm{free}}$.
  - Attached agents skip `FixMotility` (zero displacement, zero motility RNG draws) and `advection`, remain subject to `FixMechanics` soft-sphere repulsion, detach immediately if pushed to `z_rel >= z_bind` or entering a crypt (`in_crypt = true`), and release newborn daughters in the detached state (`daughter.flags.mucosal_attached = false`).
  - Zero consumption of `Simulation::rng_` (`SplitMix64` counter stream); exact `np=1 == np=4` bit-for-bit parity (testing `AgentTransferData` V4 across rank seams); exact checkpoint/restart parity when enabled (and zero HDF5 diff when disabled).
- `F2b` inheritance unit test: verifies exact inherited `space_limited_growth` and `mucosal_adhesion` values plus stratum-resolved `effective_binding_zone_depth_m` (`30 µm` Crypt, `100 µm` Exposed) in live configs and serialized live-patch provenance across all three strata; confirms CPU-only execution and unchanged lean-snapshot schema.

### 6.3 Gate L1: Primary `3 × 3` factorial parameter screen (`72` arms)

For all `9` `(c_site, theta_arrest)` pairs at central priors (`k_on = 6.0 h⁻¹`, `k_off = 0.10 h⁻¹`, `R_2D = 8.0 µm`, `slab_height_m = 0.0`, `binding_zone_mode = "inner_mucus"`), run exact PatchTableV2 geometry/physics at 24 h, `bio_dt = 60 s`, seed `20262001`, with PR #632 exposed `carbon_z_gradient = false` and A5 anoxic parity:
- 2 extreme strata (`Crypt`, `ExposedDistal`) × 2 oxygen extremes (`anoxic`, `tissue_robin_healthy_dtn`) × 2 supply extremes (`s = 0.25`, `s = 4.0`) = **`72` arms**.
- **Per-cell pass criteria:** `horizon_reached`, `final N >= 20`, terminal-window (`18–24 h`) mean `>= 20`, `|d ln N / dt| <= 0.05 h⁻¹` over `18–24 h`, `K_micro < 65,000 cells/mm²`, finite non-negative `mu_gross` and `shed_rate`, `cumulative_immigrations == 0`, `negative_o2_excursions == 0`, `max_clip_to_flux_ratio <= 1e-4`.
- **Pair pass criteria:** All 8 cells pass **and** `INV-A2` (`ExposedDistal >= Crypt`) passes at all 4 matched `(oxygen, supply)` contexts.
- **Plateau gate:** At least 3 passing pairs with at least 1 edge-adjacent passing pair around the selected center. Failure is an immediate **NO-GO** (plus commit of the mandatory `s = 4.0 / anoxic` z-resolved carbon-field diagnostic from Section 3.4).

### 6.4 Gate L2 & L2a: Breadth, midpoints, and kinetic/structural sensitivity tails (`128` arms)

Using the selected central `(c_site, theta_arrest)` pair (seed `20262001`, 24 h):
- **L2 Primary breadth (`60` arms):** `3 strata × 4 oxygen regimes × 5 primary supply knots`. Every arm must pass all per-cell gates, and `INV-A2` must hold at all `4 × 5 = 20` contexts for `ExposedProximal >= Crypt` and all `20` contexts for `ExposedDistal >= Crypt` (`40/40` comparisons). Report endpoint supply response `K(s=4) / K(s=0.25)` for every stratum/regime.
- **L2 Held-out midpoint breadth (`4` arms):** `ExposedProximal / tissue_robin_healthy_dtn` at `{0.35, 0.71, 1.41, 2.83}`.
- **L2a OFAT kinetic & structural tails (`64` arms):** Repeat the 8-cell extreme matrix across 8 noncentral combinations: `k_on in {3.0, 12.0} h⁻¹`, `k_off in {0.05, 0.20} h⁻¹`, `R_2D in {5.0, 10.0} µm`, and `slab_height_m in {10.0, 30.0} µm`. Report full pass/fail metrics; cliff-like loss of stability or single-point fragility is a NO-GO rationale.

### 6.5 Gate L3: Dual-stratum worst-cell stochastic canary (`40` arms — upgraded from PR #636)

Run the disjoint verification seed stream `20262101..20262120` (`20` seeds) at `anoxic / s = 0.25` (24 h) for **both** `ExposedDistal` (`20` arms) and `Crypt` (`20` arms — added to verify both the low-`B_max` `Crypt` positivity/variance boundary and paired stochastic `INV-A2` distribution):
- Every arm (`40/40`) must reach `horizon_reached`, remain positive (`final N >= 20`, terminal mean `>= 20`), stay stationary (`|d ln N / dt| <= 0.05 h⁻¹`), and remain below packing (`< 65,000 cells/mm²`).
- Report empirical `CV`, `CI95` relative half-width, minimum population trough, and paired `ExposedDistal >= Crypt` mean and per-seed pass rates.

*(Note: Total L1–L3 arms = `72 + 64 + 64 + 40 = 240` arms, plus `8` L4 smokes below = `248` total verification arms.)*

### 6.6 Gate L4: `F2b` / `F2c` cross-layer smoke (`8` arms)

- **`F2b` (`6` arms):** Seed `20262501` across all 6 production `F2b_spat_microscopy` conditions (24 h). All must reach `horizon_reached`, emit complete hourly lean snapshots, remain CPU-only, preserve `live_physics_mode = "inherit"` with exact inherited `space_limited_growth` + `mucosal_adhesion` parameters (and stratum-resolved `effective_binding_zone_depth_m`) serialized in live-patch provenance, and show zero live-patch extinction or packing collapse.
- **`F2c` (`2` arms):** Producer / kill-null synthetic-reference smoke pair (seed `20263001`), verifying identical initial strains, zero kill-null colicin kills, nonzero producer colicin kills and SOS lyses, and `rc = 2` fail-closed rejection of `mucosal_adhesion`, `mucosal_retention`, and `space_limited_growth` keys.

### 6.7 Verification release verdict

A clean-git-SHA candidate container may be proposed for production Wave F2 calibration **only** when L0–L4 all pass (including CUDA build + F4a GPU exact-state fixture), all committed ledgers/config hashes/provenance receipts achieve 100% parity against the built artifact, and the `s = 4.0 / anoxic` z-resolved carbon diagnostic is recorded. Production AWS Wave F2 launch remains a separate explicit approval gate.

---

### 6.8 Approved amended confirmation gate (researcher-approved 2026-12-29)

This subsection is the operative pre-registration for the fresh confirmation campaign following the PR #648/PR #649 diagnostic record. Where the historical text above states the original 24 h fixed-seed binary or a literal `negative_o2_excursions == 0` acceptance criterion, this subsection supersedes it for confirmation and future `PatchTableV2` calibration. It does **not** retroactively alter the PR #648 NO-GO verdict, which remains correct against the original gates.

**Approved scope and execution SHA.** The confirmation uses the already verified successor candidate built from clean execution SHA `19568a0db9032d920e5901598af5d28ae7e4140f` and the selected plateau pair `c_site = 1.0e13 sites/m³`, `theta_arrest = 0.030`. No solver or C++ change is permitted; L0 CPU exact-state, F4a GPU exact-state non-interference, and Phase-1 container receipt parity are carried forward by reference to the committed PR #648 evidence. The immutable archival image is not touched.

**Horizon.** Every demographic arm simulates 96 h. The pre-registered equilibrium evaluation horizon is 92 h: stationarity is evaluated by log-linear regression over the 86–92 h terminal window. Completion through 96 h remains a hard completion gate; 90–96 h regression is reported as a non-gating robustness diagnostic. This resolves the prior ambiguity between a 96 h confirmation run and a 92 h equilibrium horizon without silently changing either number.

**O₂ closure semantics.** The hard literal internal counter `negative_o2_excursions == 0` is replaced by the physically meaningful end-of-step/closure contract:

- final post-step oxygen grid exists and contains zero negative cells;
- cumulative oxygen `delivery_infeasible == 0`;
- oxygen `reaction_clip` is strict-zero within floating-point serialization (`strict_zero_clip_violation == false`);
- the unchanged all-species mass-closure guard `max_clip_to_flux_ratio <= 1e-4` passes.

Internal negative-delivery counts, retry counts, reduction factors, and rationing factors continue to be logged as diagnostics. They explain solver stress but are not independently hard-failing when the end-of-step state and closure contract pass. In the zero-oxygen anoxic controls, oxygen is absent from the chemical species table by design; the oxygen-specific positivity/delivery clauses are vacuous there, while the all-species strict-zero clip and mass-closure clauses remain hard, and a final nutrient-flux species table is required closure evidence for every arm. If oxygen is present in the species table, these clauses apply regardless of regime label.

**L2 breadth and replicate tier.** The confirmation covers all `3 × 4 × 5 = 60` primary breadth cells plus the four held-out midpoints. The static replicate tier is pre-registered from PR #648 fixed-seed evidence, not selected after inspecting confirmation output:

1. the eight primary Crypt cells whose terminal-window mean population `N` was `< 100` cells in PR #648; and
2. the four marginal fixed-seed slope cells (`Crypt/healthy/s=0.5`, `ExposedDistal/healthy/s=1.0`, `ExposedDistal/inflamed/s=0.5`, `ExposedDistal/inflamed/s=1.0`).

The union contains 11 cells because `Crypt/healthy/s=0.5` belongs to both classes. Each replicate-tier cell runs the fixed seed `20262001` plus `20262201..20262209` (`10` matched seeds). All other L2 cells run the fixed seed.

Every arm must pass hard completion/positivity/packing/physical-rate/immigration/population-stop/O₂ gates. Fixed-seed cells additionally require `|regression slope| <= 0.05 h⁻¹` over 86–92 h. Replicate-tier cells pass when the mean of the matched per-seed regression slopes has a Student-t 95% CI entirely inside `[-0.05, +0.05] h⁻¹`; per-seed slopes and hard-gate failures remain visible in the ledger. L2 `INV-A2` continues to be evaluated on terminal-window mean `K_micro` for all `40` matched breadth comparisons using the fixed-seed rows.

**L3 paired stochastic canary.** The canary remains `anoxic / s = 0.25`, paired disjoint seeds `20262101..20262120` for Crypt and ExposedDistal. Every arm must pass the hard completion/positivity/packing/physical-rate/immigration/population-stop/O₂ gates. The ensemble stationarity criterion is the same regression-slope CI rule as the L2 replicate tier. Paired stochastic `INV-A2` passes when the paired mean `K_micro` margin (`ExposedDistal - Crypt`) has a positive lower 95% CI bound. Per-seed pass rates and every realization-level inversion are explicitly reported.

**L4 cross-layer parity.** L4 covers the six F2b production microscopy conditions, one clean F2c tabulated smoke, and one dead-key rejection. F2b/F2c execution is extended to the same 96 h horizon for contract parity; dead-key rejection remains immediate `rc = 2` evidence.

**Campaign size.** The pre-registered confirmation contains `211` arms: `110` L2 replicate-tier arms, `53` fixed-seed L2 primary/midpoint arms, `40` L3 arms, and `8` L4 arms, partitioned as `110 + 53 + 48` arms in three AWS Batch arrays, each below the `150`-arm cap.

## 7. Post-Calibration AWS Acceptance Criteria (Unchanged)
The historical post-calibration text below remains the original acceptance framework, but any literal 24 h horizon, fixed-seed-only stationarity, or `negative_o2_excursions == 0` wording is superseded by the amended semantics in Section 6.8.


Passing L0–L4 does not weaken any locked Wave F2 statistical acceptance criterion:

- `n >= 10` base seeds per knot with deterministic adaptive escalation (`CV <= 0.21`: no escalation; `0.21 < CV <= 0.24`: `+4` seeds to `n = 14`; `CV > 0.24`: `+5` seeds to `n = 15`).
- `CI95` relative half-width `<= 15%` for primary gated knot statistics.
- Held-out midpoint interpolation error `<= 15%` for both `K_micro` and `mu_gross`.
- Loader/gate-enforced `INV-A2`, exact 5-knot / 4-midpoint axes, canonical oxygen hash `7bfe901346d98657`, locked yield/acid/grid/uniform-`bio_dt` pins, `wave_f0_signed_pass = true`, immutable container provenance, the amended end-of-step oxygen closure contract in Section 6.8 (rather than literal zero internal negative-delivery events), all-species clip/flux `<= 1e-4`, `0% population_stop`, and zero supercritical takeover pathologies.
- Exact coefficient manifest parity between F2a calibration and F2b inherited live patches; pure-tabulated F2c consuming only the validated table with zero Layer-1 keys.

---

## 8. Explicit Non-Goals and Prohibitions

- No `PatchTableV2` schema, version, knot, midpoint, or interpolation changes.
- No re-execution of completed Wave F1 or `CALIBRATED_POST_WAVE_F4` campaigns (if any non-interference gate fails, remediation halts immediately).
- No overwrites or re-tagging of the immutable archival image `release-v2.0.0-5cef4d36` (`sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`).
- No production Wave F2a/F2b/F2c manifest/config edits or production calibration launch before L0–L4 pass and receive separate approval.
- No hard population cap, forced mortality, immigration, acid inhibition, per-stratum hidden coefficient overrides, or arbitrary nutrient-boundary rescaling.
- No test edits or gate relaxations to mask failures.
