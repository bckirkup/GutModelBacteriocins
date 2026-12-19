# Track D Layer-1 *In Vitro* Smoke (`F0-4`) & `bio_dt` Convergence (`F0-3`) Specification

- **Repository Anchor:** `bckirkup/GutModelBacteriocins`, `origin/main @ 73657eec`
- **Purpose:** Self-contained, repo-committed specification for `Wave F0` gates **`F0-3`** (Track D `bio_dt` convergence) and **`F0-4`** (Track D `S1–S4` smokes), replacing the previously external Track D smoke handoff dependency.
- **Note on `PR-D1` Washout Coupling:** `cfg.fixes.bacteriocin.couple_dilution_washout` (`tests/test_bacteriocin_dilution_washout.cpp`) is **already merged** on `origin/main @ 73657eec`.

---

## 1. Common Locked Physics & Numerics Pins (All `F0-3` and `F0-4` Runs)

Every JSON input generated for `F0-3` and `F0-4` must pass `validate_locked_physics_pins` and `pin_and_validate_campaign_numerics` with the following exact base configuration:

- **Domain & Geometry:** `100 x 100 x 100 um` (`50^3` grid, `dx = 2.0e-6 m`), `motility.enabled = false`, `peristaltic_enabled = false`, `crypts_enabled = false`, `advection.radial_turnover = 1.0e9`, `advection.distal_transit_time = 1.0e9`.
- **Locked Physics Pins:** `metabolism.yield_carbon = 3.18`, `metabolism.acid_inhibition_enabled = false`, `metabolism.acid_inhibition_Ki = 2.0`, `layer3.reattach_p0 = 5.0e-4`, `layer2.bloom_factor = 100.0`, `oxygen.preset = "o2_off"`, `metabolism.b12_growth_essential = false`, `b12.initial_conc = 1.0e-9` (`1 pM` low-B₁₂ *in vitro* floor).
- **Locked Numerics Pins:** `metabolism.uptake_limit = "delivery"`, `closure.enforce_reaction_clip = true`, `closure.reaction_clip_tolerance_fraction = 0.0`, `closure.enforce_all_species_reaction_clip = true`, `closure.all_species_clip_to_flux_max = 1.0e-4`, `qssa.use_fmm = true`, `qssa.fmm_near_cutoff = 20.0e-6`, `qssa.drift_envelope_policy = "auto"`, `dysbiosis_threshold = 1.0e10`.
- **Mandatory Zero-VBF Continuum Terms (*In Vitro* Minimal Media):**
  `vbf_density = 0.0`, `vbf_nutrient_sink = 0.0`, `vbf_mucin_liberation = 0.0`, `vbf_carbon_sink_vmax = 0.0`, `vbf.agent_carbon_coupling = 0.0`.
- **Mandatory Carbon Gradient Setting:** `"carbon_z_gradient": false` (required by `src/io/input_parser.cpp:196–202` on Robin and Zero-Flux carbon boundary modes).
- **Exact Mass-Balance Robin Formula:** For dilution rate `D_per_h` (`h^-1`), set `D_s = D_per_h / 3600.0` (`s^-1`), `culture.dilution_rate = D_s`, and `carbon.epithelial_transfer_coeff = D_s * L_z` with `L_z = 1.0e-4 m`, so diffusive replenishment matches volumetric dilution (`k_transfer / L_z == D_s`). Under locked `yield_carbon = 3.18 mol/kg`, `1.0 mol/m^3` (`1 mM`) glucose supports `~393.85` steady-state cells in `10^-6 mL` (`100^3 um^3`).

---

## 2. Gate `F0-4`: Track D `S1–S4` Smoke Suite (Local or Single-Node CPU, `4` Single-Seed Runs)

Execute all `4` single-seed CPU smoke checks (`bio_dt = 60.0 s`, fixed seed `20261201`) on the Stage 0 production binary (`campaign-wavef0-<sha8>-<YYYYMMDD>`):

| Smoke ID | Benchmark Analog | Duration | Carbon BC & Feed | Dilution Rate `D` (`h^-1` / `s^-1`) | `carbon.epithelial_transfer_coeff` (`m/s`) | Founders & Special Settings | Exact Fail-Closed Pass Criteria |
| :--- | :--- | ---: | :--- | :--- | ---: | :--- | :--- |
| **S1** | `COL-04` Closed Batch | `24 h` (`86,400 s`) | `flux`, `epithelial_flux = 0.0`, `boundary_conc = 10.0` (`10 mM`) | `0.0` / `0.0` | `0.0` | `N0 = 1,000` (`500` null + `500` null, or `10` ColE2 + `990` S) | `termination == "horizon_reached"`; `0` dysbiosis halts; `0.0` reaction clip across all strict-zero species; `final_total_agents in [2500, 6500]`; `final_mean_carbon < 0.05 mol/m^3` (`> 99.5%` depletion). |
| **S2** | `TR-12` Low-Turnover Robin | `24 h` (`86,400 s`) | `robin`, `boundary_conc = 5.0` (`5 mM`) | `0.0333` / `9.250000e-6` | `9.250000e-10` | `N0 = 120` neutral | `termination == "horizon_reached"`; `0` dysbiosis halts; `0.0` reaction clip across all strict-zero species; `final_total_agents in [1000, 2600]`. |
| **S3** | `COL-01 Part A` Pre-Equilibrated Robin + `+8 h` Pulse | `72 h` (`259,200 s`) | `robin`, `boundary_conc = 5.0` (`5 mM`), `z_amplitude = 5.0e-3` (omit if parser ignores `z_amplitude` and start `N0 = 120` cold-equilibrated) | `0.40` / `1.111111e-4` | `1.111111e-8` | Resident `N0 = 1,950` (strain `0`), `immigration.enabled = true`, `schedule = "pulse"`, `step = 480` (`8 h`), `count = 10`, `strain_index = 1` | `termination == "horizon_reached"` at `72 h`; `0` dysbiosis halts; `0.0` reaction clip; resident count at `t = 8 h` in `[1200, 2600]`; `abs(tail_drift(60..72 h)) <= 0.01 h^-1`; invader count jumps from `0` before `8 h` to `~10` immediately after `8 h`. |
| **S4** | `TR-12` High-Turnover Robin + Coupled ColE2 Washout | `24 h` (`86,400 s`) | `robin`, `boundary_conc = 5.0` (`5 mM`) | `0.60` / `1.666667e-4` | `1.666667e-8` | `N0 = 120` (`60` ColE2 + `60` S); enable `bacteriocin.couple_dilution_washout = true` (default `protease_half_life = 1800.0 s`, which gives exact effective half-life `ln(2)/(ln(2)/1800 + 1.666667e-4) = 1256.3 s`; do **not** double-count by also overriding `protease_half_life = 1256.3`) | `termination == "horizon_reached"`; `0` dysbiosis halts; `0.0` reaction clip; `qssa.drift_envelope_policy == "auto"` clean; nonzero ColE2 lyses and toxin kills logged. |

**Fail-Closed Stop Rule for `F0-4`:** If any of `S1–S4` trips `closure.enforce_reaction_clip`, `validate_hdf5_species_conservation()`, `qssa.drift_envelope_policy`, or `DysbiosisGuard`, stop immediately and archive the exact log and HDF5 summary.

---

## 3. Gate `F0-3`: Track D `bio_dt` Convergence Sweep

### 3.1 Experimental Design
Measure temporal discretization stability of the Track D Robin chemostat across biological timestep refinement `bio_dt in {60.0, 15.0, 5.0} s` with `bacteriocin.couple_dilution_washout = true`:

- **Base Physics:** Identical to Section 1 (`100^3 um^3`, `dx = 2.0e-6 m`, zero VBF, `carbon_z_gradient = false`, `carbon.epithelial_boundary = "robin"`, `carbon.boundary_conc = 5.0 mol/m^3` (`5 mM`, consistent with `S2–S4`), `total_time = 259200.0 s` (`72 h`), `N0 = 120` (`60` ColE2 producer + `60` sensitive)).
- **Dilution-Rate Grid (`3` regimes):**
  1. `D = 0.0333 h^-1`: `D_s = 9.250000e-6 s^-1`, `carbon.epithelial_transfer_coeff = 9.250000e-10 m/s`
  2. `D = 0.40 h^-1`: `D_s = 1.111111e-4 s^-1`, `carbon.epithelial_transfer_coeff = 1.111111e-8 m/s`
  3. `D = 0.60 h^-1`: `D_s = 1.666667e-4 s^-1`, `carbon.epithelial_transfer_coeff = 1.666667e-8 m/s`
- **Timestep & Seed Grid:** `3` timesteps (`bio_dt in {60.0, 15.0, 5.0} s`) x `3` dilution rates x `n = 3` seeds (`20261201`, `20261202`, `20261203`) = **`27` CPU runs** (`gutibm-cpu-spot` `c6i.large` or multi-core CPU; scale `hdf5.schedule` steps inversely with `bio_dt` so summary output interval stays constant at `300 s` wall-sim cadence).

### 3.2 Exact Metrics & Fail-Closed Acceptance Criteria
For each `(D, bio_dt)` cell, compute ensemble means across `n = 3` seeds over the steady-state window `t in [48 h, 72 h]`:
1. **Steady-state total cell count `N*(D, bio_dt)`:** Time-averaged `total_agents` over `[48 h, 72 h]`.
2. **Realized toxin kill rate `r_kill(D, bio_dt)` (`h^-1`):** `Delta(toxin_kill_deaths[48..72 h]) / (24.0 * mean_sensitive_agents[48..72 h])` (reported as `NA` if sensitive agents go extinct before `48 h`, in which case compare `t_extinct` or `0..24 h` integrated kill rate).
3. **Minimum delivery funding scale `min_funding_scale(D, bio_dt)`:** Minimum across all steps in `[0, 72 h]` of the recorded delivery uptake funding scale (from HDF5 summary / delivery telemetry).
4. **Pass Criteria (relative to `bio_dt = 5.0 s` reference):**
   - `abs(N*(D, 60 s) - N*(D, 5 s)) / max(N*(D, 5 s), 1.0) <= 0.05` and `abs(N*(D, 15 s) - N*(D, 5 s)) / max(N*(D, 5 s), 1.0) <= 0.05` across all `3` dilution rates.
   - Kill-rate drift across `60 / 15 / 5 s` `<= 5%` (or document exact `bio_dt` at which `<= 5%` holds if `60 s` exceeds `5%`, locking the tighter `bio_dt` before Track D production).
   - `min_funding_scale >= 0.90` at the locked `bio_dt`.
   - `27/27` runs reach `horizon_reached` with `0` `DysbiosisGuard` halts and `0.0` strict-zero species reaction clips.
