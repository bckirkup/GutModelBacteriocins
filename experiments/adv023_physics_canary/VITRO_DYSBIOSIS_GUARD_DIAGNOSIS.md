# ADV-023 In-Vitro Density-Guard Diagnosis (PR #540 Review)

## 1. Decision Memo (Executive Summary)

**Do not modify the engine, `DysbiosisGuard`, or feed settings yet.** The 18/30 `dysbiosis_guard` stops in the original-feed `prophage_vitro` patch runs (`carbon.boundary_conc = 0.01 mol/m³`, `vbf_density = 0.0`) and 60/60 stops in the linearly `6.36x`-reanchored in-vitro runs are **genuine biomass accumulation past `1.0e10 cells/mL` (`10,000` live cells in `100³ µm`), not Batch failures and not a guard implementation bug.**

1. **Primary driver (Rank 1):** Configured carbon supply exceeds `0.4 h⁻¹` dilution plus biological losses. Under executed Fur+Monod iron kinetics (`monod_iron = 0.6837`), break-even carbon for `0.4 h⁻¹` dilution plus maintenance is `2.38 mM`. Original-feed `prophage_vitro` (`10 mM`, VBF off, `180` founders) provides `2.91x` the driving headroom above break-even of original-feed `workstream2a` (`5 mM`, VBF net carbon sink active, `120` founders) and `1.93x` the initial net growth rate (`+0.466` vs `+0.241 h⁻¹`). Within original-feed `prophage_vitro`, guard incidence scales monotonically with biological mortality: `null` `10/10` (`0.0180 h⁻¹` bio loss) → `cole2_kill_null` `8/10` (`0.0220 h⁻¹`) → `cole2` `0/10` (`0.0437 h⁻¹`).
2. **Contributing structural amplifier (Rank 2):** There is **no unit or volume-conversion bug** in the guard (`100³ µm = 1.0e-6 mL` → `10,000` cells), **but** there is a physical geometry/feeding mismatch: the `100 µm` cube is labeled an unjammed chemostat (`culture.dilution_rate` dilutes agents only), yet carbon enters exclusively through a single `z = 0` Dirichlet plane into non-motile, unadvected cells. A uniform-density 1D diffusion budget at `10 mM` supports only `~3,895` cells (`< 10,000`), so reaching `10,104–10,795` cells strongly implicates wall-proximal accumulation near `z = 0`, where `10,000` cells form only a ~1–2 cell-diameter layer over `100 × 100 µm`. Committed CSV/JSON discarded `mean_z_by_type` and `nutrient_flux/*`, so wall clustering is inferred rather than directly observed here.
3. **Ruled out as primary driver (Rank 3):** `DysbiosisGuard` executed cleanly and exactly as coded (`78/78` stop times are exact `300 s` sampling multiples; `78/78` stopped runs end `> 1.0e10 cells/mL`; `0/72` 24 h completers end `> 1.0e10 cells/mL`). Its 7-sample (`30 min`) non-decelerating window adds only a minor threshold-boundary sensitivity near `10,000` cells (`cole2_kill_null` seed `20261205` finished 24 h at `9,992` cells).
4. **Comparison validity:** Original-feed `workstream2a` (`0/30` stops) is **not a matched control** for original-feed `prophage_vitro` (`18/30` stops) — it differs in `carbon.boundary_conc` (`0.005` vs `0.01`), active vs zeroed VBF carbon/iron sinks, founder count (`120` vs `180`), strain count, prophage module, fix list, SOS gating, and plasmid carriage cost.
5. **Usability rule:** Treat all `78/150` guard stops as informative ecological outcomes, never missing jobs. At 24 h, **only `prophage_vivo` (`30/30`) and unadjusted `workstream2a` (`30/30`)** support uncensored paired contrasts. Original-feed `prophage_vitro` has `0/10` paired 24 h seeds vs `null` and only `2/10` survivor-biased seeds vs `cole2_kill_null`; do not report terminal-vs-24 h contrasts or the `2/10` completers as representative.

---

## 2. Provenance, Execution Revision, and Input Manifest

| Provenance item | Recorded value / status |
|---|---|
| **Pinned review commit** | `1aa950b91c0f3792e87a189ffaf4f836fa9afe5a` (PR #540: *Record ADV-023 locked-physics canary evidence*) |
| **Actual execution revision** | `984e762676f540c51dc465c68fefb8ad23754832` (confirmed in `150/150` rows of `LOCKED_CANARY_SUMMARY.csv`: `90/90` `prophage_*` via `git_sha_full` + 12-char `git_sha`, `60/60` `workstream2a` via 40-char `git_sha`) |
| **Code delta (`984e7626..1aa950b9`)** | **Zero** C++ or Python script changes (`git diff --stat` touches only the 7 committed canary evidence files in `experiments/adv023_physics_canary/`). Executed engine and config generators are byte-identical to the pinned review tree. |
| **Container image** | `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:dd0b0e80dc6a9c4db761ead0ea5eb2316e7e634da4321fd5cc59ce403502252c` |
| **AWS Batch array / run ID** | Array job `832fe9d8-9cf0-40f1-b467-7fba132bc130` (`150` children), `run_id = e0b85ac21e75`, `job_definition = gutibm-adv023-locked-canary:1` |
| **Input manifest** | **Not committed in repo.** Uploaded by `submit_locked_canary.py:124-128` to `s3://gutibm-inputs-994254241749/adv023_locked_physics_canary/984e7626/e0b85ac21e75/inputs/manifest.json` (per-arm inputs at `.../inputs/<idx>/input.json`). |
| **Committed `input_sha256` coverage** | Present for **`90/150`** rows (`30/30` `prophage_vivo`, `60/60` `prophage_vitro`, reloaded from `arm_metadata.json` by `experiments/prophage_biocontainment/analyze.py`); **missing for `60/150`** rows (`0/60` `workstream2a`, because `analyze_locked_canary.py:269` strips `input_sha256` and `analyze_workstream2.py` does not read `arm_metadata.json`). |
| **Executed config reconstruction** | Reconstructed deterministically from `prepare_locked_canary.py`, `experiments/prophage_biocontainment/design.py`, and `experiments/spec14_sec8/prepare.py` at the identical revision `984e7626` (distinct from directly reading S3 `manifest.json`). |

---

## 3. Completion Reconciliation (150/150 Canary Runs)

AWS Batch reported **`150/150` `SUCCEEDED`** (`0/150` `FAILED`, all `status_reason = "Essential container in task exited"`) and `analyze_locked_canary.py` reported **`150/150` `analysis_status = ok`**. Batch success only proves clean process exit; reaching the matched `86400 s` (`24 h`) horizon succeeded in only **`72/150`** runs, while **`78/150`** halted early at `dysbiosis_guard`.

| Setup | Feed condition | Arm | Seeds (`n`) | Batch `SUCCEEDED` | Reached 24 h (`horizon_reached`) | Stopped (`dysbiosis_guard`) | Time to guard (h): med [min–max] | Terminal density (`cells/mL`, reconstructed): med [min–max] |
|---|---|---|---:|---:|---:|---:|---|---|
| **`prophage_vitro`** | **unadjusted (`10 mM`, VBF off)** | `null` | 10 | 10/10 | **0/10** | **10/10** | `21.08` [`17.75–22.42`] | `1.041e10` [`1.015e10–1.080e10`] |
| **`prophage_vitro`** | **unadjusted (`10 mM`, VBF off)** | `cole2_kill_null` | 10 | 10/10 | **2/10** | **8/10** | `20.46` [`19.17–23.42`] *(8 stopped)* | Stopped: `1.042e10` [`1.010e10–1.065e10`]; 24 h (2): `9.408e9` [`8.824e9–9.992e9`] |
| **`prophage_vitro`** | **unadjusted (`10 mM`, VBF off)** | `cole2` | 10 | 10/10 | **10/10** | **0/10** | n/a | `6.900e9` [`4.290e9–9.248e9`] |
| *Subtotal: `prophage_vitro` unadjusted* | *`10 mM`, VBF off* | *all 3* | *30* | *30/30* | ***12/30*** | ***18/30*** | *`21.08` [`17.75–23.42`] (18 stopped)* | *Stopped (18): `1.042e10` [`1.010e10–1.080e10`]; 24 h (12): `7.316e9` [`4.290e9–9.992e9`]* |
| `prophage_vitro` | `reanchored_y6p36x` (`63.6 mM`, VBF off) | `null` | 10 | 10/10 | 0/10 | 10/10 | `7.21` [`7.00–7.67`] | `1.279e10` [`1.214e10–1.459e10`] |
| `prophage_vitro` | `reanchored_y6p36x` (`63.6 mM`, VBF off) | `cole2_kill_null` | 10 | 10/10 | 0/10 | 10/10 | `7.67` [`7.17–7.75`] | `1.298e10` [`1.219e10–1.388e10`] |
| `prophage_vitro` | `reanchored_y6p36x` (`63.6 mM`, VBF off) | `cole2` | 10 | 10/10 | 0/10 | 10/10 | `8.42` [`8.25–9.17`] | `1.274e10` [`1.201e10–1.533e10`] |
| **`workstream2a`** | **unadjusted (`5 mM`, VBF on)** | `null` | 10 | 10/10 | **10/10** | **0/10** | n/a | `2.213e9` [`1.613e9–2.856e9`] |
| **`workstream2a`** | **unadjusted (`5 mM`, VBF on)** | `kill_null` | 10 | 10/10 | **10/10** | **0/10** | n/a | `1.946e9` [`1.551e9–3.422e9`] |
| **`workstream2a`** | **unadjusted (`5 mM`, VBF on)** | `producer` | 10 | 10/10 | **10/10** | **0/10** | n/a | `1.806e9` [`1.306e9–2.866e9`] |
| *Subtotal: `workstream2a` unadjusted* | *`5 mM`, VBF on* | *all 3* | *30* | *30/30* | ***30/30*** | ***0/30*** | *n/a* | *`2.014e9` [`1.306e9–3.422e9`]* |
| `workstream2a` | `reanchored_y6p36x` (`31.8 mM`, VBF on) | `null` | 10 | 10/10 | 0/10 | 10/10 | `9.21` [`8.42–10.75`] | `1.182e10` [`1.077e10–1.291e10`] |
| `workstream2a` | `reanchored_y6p36x` (`31.8 mM`, VBF on) | `kill_null` | 10 | 10/10 | 0/10 | 10/10 | `9.29` [`8.67–10.42`] | `1.238e10` [`1.087e10–1.316e10`] |
| `workstream2a` | `reanchored_y6p36x` (`31.8 mM`, VBF on) | `producer` | 10 | 10/10 | 0/10 | 10/10 | `10.08` [`9.67–14.08`] | `1.171e10` [`1.041e10–1.338e10`] |
| `prophage_vivo` | unadjusted (`k_ep = 1.3445e-7 m/s`) | `null` / `cole2_kill_null` / `cole2` | 15 (5×3) | 15/15 | 15/15 | 0/15 | n/a | `5.275e7` [`3.875e7–6.050e7`] (`V = 4e-6 mL`) |
| `prophage_vivo` | `reanchored_y6p36x` (`8.551e-7 m/s`) | `null` / `cole2_kill_null` / `cole2` | 15 (5×3) | 15/15 | 15/15 | 0/15 | n/a | `1.518e8` [`1.370e8–1.762e8`] (`V = 4e-6 mL`) |
| **Total** | **All** | **All** | **150** | **150/150** | **72/150** | **78/150** | — | **`>1e10`: `78/78` stopped, `0/72` 24 h** |

### Why Original-Feed `workstream2a` (`0/30` stops) Is Not a Matched Control for `prophage_vitro` (`18/30` stops)

Both setups share `domain = 100 × 100 × 100 µm` (`V = 1.0e-6 mL`), `grid_dx = 2 µm`, `carbon.epithelial_boundary = "dirichlet"`, `carbon_z_gradient = false`, `culture.dilution_rate = 0.4/3600 s⁻¹`, `dysbiosis_threshold = 1.0e10 cells/mL`, `metabolism.yield_carbon = 3.18`, `metabolism.uptake_limit = "delivery"`, `oxygen.preset = "o2_off"`, and `motility.enabled = false`. However, their executed inputs differ on **eight material axes**:

| Executed parameter | `prophage_vitro` (unadjusted) | `workstream2a` (`vitro_chemostat`, unadjusted) | Mechanistic impact on density |
|---|---|---|---|
| `carbon.boundary_conc` | **`0.01 mol/m³` (`10 mM`)** | **`0.005 mol/m³` (`5 mM`)** | **2× boundary concentration; `2.91x` headroom $\Delta C = C_0 - C^*$ above `2.38 mM` break-even** |
| VBF continuum carbon sink & mucin liberation | **All zeroed** (`vbf_density=0`, `vbf_carbon_sink_vmax=0`, `vbf_mucin_liberation=0`, `vbf_nutrient_sink=0`) | **Active** (`vbf_density=1e11`, `vbf_carbon_sink_vmax=5.5e-5`, `vbf_mucin_liberation=5e-5` with default `mucin_z_gradient_lambda=25 µm`) | Net volumetric carbon sink `4.27e-5 mol/(m³·s)` in WS2A (drops mean `[C]` by `0.285 mM` before agents) vs `0` in `prophage_vitro` |
| Initial population | **180 founders** (`60` type 1 `μ=5.5e-4`, `60` type 2 `5.5e-4`, `60` type 3 `5.0e-4`) | **120 founders** (`60` type 1, `60` type 2, both `5.5e-4`) | `1.5x` starting biomass (`0.58` doublings closer to `10,000`) |
| `prophage` module | **Enabled** (`k_spont=2e-6`, `k_max_damage=2e-3`, `burst=12.1`) | **Disabled** (C++ default `false`) | Adds `~0.018 h⁻¹` baseline prophage induction + lytic mortality in `prophage_vitro` |
| `fixes` list | Explicit 5 fixes: `metabolism, bacteriocin, receptor, prophage, mechanics` | Default full registry (includes `quorum_sensing`, `conjugation`, `cdi`, `mutation`; `motility` off) | Different active auxiliary modules |
| SOS lysis timing | C++ default (legacy immediate/ungated) | `nutrient_hetero60` (`delay_mean=3600 s`, `cv=0.5`, `sos_growth_gate_exponent=1.0`) | Higher SOS lysis throughput in `prophage_vitro` `cole2` / `cole2_kill_null` |
| `metabolism.plasmid_cost_per_locus` | `0.02` (C++ default, `fix_metabolism.h:62`) | `0.003` (explicit override) | Larger carriage penalty on plasmid-bearing type 1 in `prophage_vitro` |
| B12 / BtuB competitor setup | `b12_initial_conc = 1e-9`, `receptor.btub_competitor_conc = 1e-9` | Default `b12 = 1e-3`, `b12_free_fraction = 0.1`, `corrinoid_analog_kd_ratio = 4430` | Different effective free BtuB shielding parameterization |

### Missing Fields and Denominators in Committed CSV/JSON

| Quantity | Retained in committed CSV/JSON? | Exact missing field / artifact | Workaround used (and limits) |
|---|---|---|---|
| Direct guard density | **No (`0/150`)** | `run_provenance/halt_density_cells_per_mL`, `halt_step`, `halt_time`, `halt_reason_code` in S3 `output.h5.gz` | Reconstructed via `n_total / V_mL` (algebraically identical by `simulation.cpp:1830-1860`; for WS2A `n_total = final_producers + final_sensitives`, verified to `0.0` residual across `60/60` runs) |
| Per-step trajectories | **No (`0/150`)** | `summary/step_NNNNNN/{time, n_total, n_by_type, mean_z_by_type, mean_mu_by_type}` in S3 `output.h5.gz` (`analyze_locked_canary.py` discarded temp `summary.csv` on exit) | Cannot slice trajectories at a shared horizon `t = min(T_A, T_B)`; only window-averaged rates over `[0, T]` are computable from CSV |
| Carbon availability & fluxes | **No (`0/150`)** | `summary/step_NNNNNN/nutrient_flux/*` in S3 `output.h5.gz` (note `hdf5.schedule.grid = 0`, so 3D `[carbon]` grids were not saved even in `output.h5`) | Analytical Monod + 1D diffusion budget from executed C++ constants + prior WS2A `final_mean_carbon` (`3.19–3.53 mM`) in `LOCKED_OPERATING_POINT_DIAGNOSIS.json` |
| Dilution / boundary / washout outflow | **`60/150`** (`workstream2a` only; **`0/90`** `prophage_*`) | `summary/step_*/events/cumulative_outflow_{dilution, boundary, washout}` not extracted by `prophage_biocontainment/analyze.py` | Implied unrecorded outflow `N0 + divisions - n_total - m_col - m_lys - ph_kil` cross-checked against `(0.4/3600) * prophage_bacterium_seconds` (ratio `0.994–0.999`) |
| Direct `n_total`, `termination_step`, `summary_row_count`, `termination_wall_seconds`, `input_sha256` | **`90/150`** (`prophage_*` only; **`0/60`** `workstream2a`) | Omitted by `analyze_workstream2.py` / `analyze_locked_canary.py:269`; `manifest.json` on S3 only | `final_producers + final_sensitives` for WS2A `n_total`; Batch container timestamps in `LOCKED_CANARY_ANALYSIS.json` for wall time |

---

## 4. Code Trace of `DysbiosisGuard` at Execution Revision `984e7626`

All line references below are verified identical at execution SHA `984e762676f540c51dc465c68fefb8ad23754832` and pinned merge `1aa950b91c0f3792e87a189ffaf4f836fa9afe5a`:

1. **Which cells are counted:** At the end of `Simulation::step(dt)` (`src/core/simulation.cpp:2179-2184`), after `clear_ghost_agents()` (`2148`), `apply_culture_dilution(dt)` (`2179`), `check_washout()` (`2180`), and `remove_dead_agents()` (`2181`), `Simulation::allreduce_global_stats()` (`2830-2873`) counts every agent with `a.state != PhenoState::DEAD` and sums across ranks into `mpi_ghost_.stats.global_agent_count`. Thus the guard counts **all live non-ghost agents of every strain and live phenotype (`NORMAL`, `RESISTANT`, `SOS_INDUCED`)**, excluding `DEAD`/diluted/lysed/washed-out agents.
2. **Conversion volume:** `global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count)` (`src/core/simulation.cpp:165-171`) computes `volume_mL = (size[0] * size[1] * size[2]) * 1.0e6` using `Domain::size()` (`src/core/domain.h:62-64`). For `prophage_vitro` and `workstream2a`, `100 µm × 100 µm × 100 µm = 1.0e-12 m³ = 1.0e-6 mL`, so `dysbiosis_threshold = 1.0e10 cells/mL` is **`10,000` live cells**. For `prophage_vivo`, `200 × 200 × 100 µm = 4.0e-6 mL` → `40,000` live cells.
3. **Global vs local and temporal trigger:** The threshold is **strictly global (domain-mean density)**, evaluated after each step's HDF5 write (`simulation.cpp:1835, 1853`) by `DysbiosisGuard::observe()` (`src/core/dysbiosis_guard.cpp:31-91`) using defaults `dysbiosis_sampling_interval = 300.0 s` and `dysbiosis_sample_count = 7` (`src/io/input_parser.h:195-197`, a **30-minute** trailing window across 6 intervals):
   - Samples only when `current_time >= next_sample_time_` (advancing in exact `300 s` steps from `t = 0`).
   - Halts iff **all 7 consecutive samples** satisfy `density_history_[i] > threshold_` (`> 1.0e10`), net window change `back > front`, `first_half_mean > 0`, `second_half_mean > 0`, and `second_half_mean >= first_half_mean` (non-decelerating rise).
   - **Empirical verification in the 150-run archive:** `78/78` guard stop times are exact multiples of `300 s` (`0` exceptions); `78/78` stopped runs have `n_total > 10,000`; `0/72` 24 h completers have `n_total > 10,000`. The mandatory 30-minute confirmation window also explains why slow-crossing original-feed `prophage_vitro` stops tightly at `10,104–10,795`, whereas fast-surging reanchored runs overshoot to `12,008–15,332` (`prophage_vitro`) and `10,411–13,380` (`workstream2a`) during the 30 min after crossing `10,000`.

---

## 5. Trajectory, Conservation, and Rate Comparison (Stopped vs Completed)

Because per-step `summary/step_NNNNNN/` series were not retained in committed CSV/JSON, stopped and completed runs **cannot** be compared at an identical truncated clock time `t = min(T_stopped, T_completed)` from the committed archive alone. Two exact checks remain possible from the committed cumulative ledgers:

1. **Dilution and mass-balance verification:**
   - In `workstream2a` (`60/60`), `120 + divisions - mortality_colicin - mortality_lysis - mortality_cdi - outflow_dilution - outflow_boundary - outflow_washout - (final_producers + final_sensitives)` equals **`0.0` exact** on every run (`min = 0.0`, `max = 0.0`). `outflow_boundary` is negligible (median `2` cells unadjusted, `16–20` reanchored); `outflow_washout = 0`.
   - In `prophage_vitro` (`60/60`), `FixProphage::compute` (`src/fixes/fix_prophage.cpp:147`) accumulates `prophage_bacterium_seconds = Σ(live_owned * dt)`, so expected chemostat dilution is `(0.4 / 3600) * prophage_bacterium_seconds`. Across all 6 `prophage_vitro` cells, the ratio of implied unrecorded outflow (`180 + divisions - n_total - m_col - m_lys - ph_kil`) to expected dilution is **`0.9938–0.9994`**. Dilution at `0.4 h⁻¹` operated identically and accurately in both stopped and completed runs.
2. **Observed-window rate comparison (medians; note different window lengths `[0, T]`):**

| Setup & feed | Arm & outcome (`n`) | Med `T` (h) | Med `N_end` | Med `N_avg` over `[0, T]` | Med `div / cell / h` | Med bio loss `/ cell / h` (`m_col` / `sos_lys` / `ph_ind` / `ph_kil`) | Net `div - 0.4 - bio` (`/h`) |
|---|---|---:|---:|---:|---:|---|---:|
| `prophage_vitro` unadj (`10 mM`) | `null` — **guard (10/10)** | 21.08 | 10,409 | 3,933 | `0.5402` | `0.0180` (`0` / `0` / `0.0066` / `0.0112`) | **`+0.1227`** |
| `prophage_vitro` unadj (`10 mM`) | `cole2_kill_null` — **guard (8/10)** | 20.46 | 10,424 | 3,723 | `0.5609` | `0.0218` (`0` / `0.0040` / `0.0065` / `0.0117`) | **`+0.1363`** |
| `prophage_vitro` unadj (`10 mM`) | `cole2_kill_null` — **24 h (2/10)** | 24.00 | 9,408 | 3,843 | `0.5212` | `0.0222` (`0` / `0.0042` / `0.0067` / `0.0113`) | **`+0.0989`** |
| `prophage_vitro` unadj (`10 mM`) | `cole2` — **24 h (10/10)** | 24.00 | 6,900 | 2,945 | `0.5388` | `0.0437` (`0.0203` / `0.0093` / `0.0083` / `0.0057`) | **`+0.0963`** |
| `workstream2a` unadj (`5 mM`) | `null` — **24 h (10/10)** | 24.00 | 2,213 | 734 | `0.5165` | `0.0000` (`0` / `0` / — / —) | `+0.1165` *(early phase)* |
| `workstream2a` unadj (`5 mM`) | `kill_null` — **24 h (10/10)** | 24.00 | 1,946 | 722 | `0.5070` | `0.0010` (`0` / `0.0010` / — / —) | `+0.1060` |
| `workstream2a` unadj (`5 mM`) | `producer` — **24 h (10/10)** | 24.00 | 1,806 | 690 | `0.5162` | `0.0156` (`0.0144` / `0.0012` / — / —) | `+0.1006` |
| `prophage_vitro` reanch (`63.6 mM`) | `null` / `kill_null` / `cole2` — **guard (30/30)** | 7.21 / 7.67 / 8.42 | 12,790–12,978 | 3,346–3,461 | `0.954–1.007` | `0.0866–0.1393` | `+0.440–0.520` |
| `workstream2a` reanch (`31.8 mM`) | `null` / `kill_null` / `producer` — **guard (30/30)** | 9.21 / 9.29 / 10.08 | 11,710–12,383 | 3,662–3,788 | `0.745–0.828` | `0.0000–0.1171` | `+0.311–0.352` |

*Key insight:* In original-feed `prophage_vitro`, `cole2` did **not** avoid the guard by growing slower (`div/cell/h = 0.5388` vs `null` `0.5402`); it avoided the guard by doubling biological mortality (`0.0437` vs `0.0180 h⁻¹`: `1,151–2,539` colicin kills + extra SOS cross-induction lysis + DNase-boosted prophage induction). The 2 completed `cole2_kill_null` runs (`s20261205`, `s20261210`) simply drew slightly lower stochastic division rates (`0.5212` vs `0.5609 h⁻¹`) and still ended at `9,992` and `8,824` cells.

---

## 6. Ranked Explanations (Evidence For, Against, and Distinguishing Tests)

### Rank 1 (Primary): Accumulation Under Configured Carbon Supply and Loss Rates
- **Mechanism:** Under executed `FixMetabolism` (`src/fixes/fix_metabolism.cpp:1075-1138`) with default `FurConfig` (`fur_factor = 1.9091` at `[Fe] = 1e-4 mol/m³`) and 4-receptor graded iron uptake (`monod_iron = 0.6837`), effective $\mu_{\max} = 3.760\times 10^{-4}\text{ s}^{-1}$ (`1.354 h⁻¹`) for types 1–2 and `1.231 h⁻¹` for type 3. Break-even carbon for `D = 0.4 h⁻¹` + `maint = 1e-5 s⁻¹` (`0.036 h⁻¹`) is **`[C]* = 2.38 mM`** (consistent with prior WS2A `final_mean_carbon = 3.19–3.53 mM` in `LOCKED_OPERATING_POINT_DIAGNOSIS.json`). Raising `carbon.boundary_conc` from `5 mM` (WS2A unadjusted) to `10 mM` (`prophage_vitro` unadjusted) multiplies driving headroom $\Delta C = C_0 - C^*$ by **`2.91x`** (`2.62` → `7.62 mM`), doubles initial net growth (`+0.241` → `+0.466 h⁻¹`), removes WS2A's net VBF carbon sink (`4.27e-5 mol/(m³·s)`), and starts with `180` vs `120` founders.
- **Evidence FOR:**
  1. Monotonic dose-response across all 4 in-vitro carbon feeds (`5.0` → `10.0` → `31.8` → `63.6 mM`): guard rate `0/30` → `18/30` → `30/30` (med `9.58 h`) → `30/30` (med `7.67 h`).
  2. Monotonic mortality response within `10 mM` `prophage_vitro`: `null` (`0.0180 h⁻¹`) stops `10/10`, `cole2_kill_null` (`0.0220 h⁻¹`) stops `8/10`, `cole2` (`0.0437 h⁻¹`) stops `0/10`; and in both reanchored setups active killing delays guard (`10/10` seeds in `prophage_vitro`, med `+1.17 h`; `8/10` in WS2A, med `+1.08 h`).
  3. Chemostat dilution is verified working at full `0.4 h⁻¹` (`imp_out / exp_dil = 0.994–0.999` in `prophage_vitro`; exact `0.0` balance residual in WS2A).
- **Evidence AGAINST / unresolved gap:** A 1D *uniform-density* diffusion budget at `C0 = 10 mM` (`D_C = 5e-10 m²/s`, `L = 100 µm`, `Y_c = 3.18 mol/kg`, `m_bar = m0/ln(2) = 8.31e-16 kg`) yields a steady-state carrying capacity of only **`~3,895` cells** (`< 10,000`), yet `prophage_vitro` unadjusted reaches `10,104–10,795`. Rank 1 alone cannot explain exceeding the uniform-slab diffusion ceiling without Rank 2.

### Rank 2 (Secondary / Structural Amplifier): Geometry & Single-Wall Dirichlet Feeding Mismatch (Not a Volume-Normalization Bug)
- **Mechanism:** There is **no density-normalization bug** (`100³ µm = 1.0e-6 mL` is exact). The mismatch is physical: `prophage_vitro` and `workstream2a` are framed as well-mixed chemostats (`culture.dilution_rate` removes agents uniformly in space, `simulation.cpp:2391-2411`, and does not replenish bulk carbon), yet carbon enters solely through a fixed-concentration **`z = 0` Dirichlet wall** (`set_epithelial_boundary`, `chemical_field.cpp:1178-1192`) into non-motile (`motility.enabled = false`), unadvected cells. Cells near `z = 0` see near-full `C0 = 10 mM` (plus `delivery_far_field_radius = 10 µm`) and outgrow upper-`z` cells; `10,000` cells (`r = 0.5 µm`) occupy only ~1–2 cell diameters over the `100 × 100 µm` floor, shrinking the effective diffusion distance $h \ll 100\,\mu\text{m}$ and pushing carrying capacity well above the `~3,895`-cell uniform-slab limit (`N_ss ∝ L / h`).
- **Evidence FOR:** Explains quantitatively why `10 mM` `prophage_vitro` crosses `10,000` despite the `~3,895`-cell uniform-slab ceiling, and why WS2A unadjusted (`5 mM`) finishes at `1,806–2,213` vs its `~1,195`-cell uniform-slab ceiling (`~1.6–1.9x` above uniform).
- **Evidence AGAINST (why secondary, not sole cause):** `prophage_vitro` and `workstream2a` use the exact same geometry, grid, Dirichlet `z = 0` boundary, and `1.0e10` threshold, yet WS2A unadjusted had `0/30` stops while `prophage_vitro` unadjusted had `18/30` and WS2A reanchored had `30/30`. Geometry amplifies carbon excess rather than causing stops independently.
- **Archive evidence needed to distinguish Rank 1 vs Rank 2:** Committed CSV omitted `summary/step_NNNNNN/mean_z_by_type`, `summary/step_NNNNNN/nutrient_flux/{boundary_cumulative, agent_uptake_cumulative}`, and `/agents/<step>/z` (all present in S3 `output.h5.gz`). Observing `mean_z ≪ 50 µm` and `boundary_cumulative` exceeding the uniform-slab bound directly confirms wall-biofilm amplification.

### Rank 3 (Ruled Out as Bug; Minor Threshold-Window Nuance): Guard Implementation Problem
- **Evidence AGAINST:** Complete code trace at `984e7626` shows zero counting, ghost, MPI, or unit errors; `78/78` stop times are exact `300 s` multiples; `78/78` stopped runs are strictly `> 1.0e10 cells/mL`; `0/72` 24 h completers exceed `1.0e10 cells/mL`.
- **Evidence FOR a minor behavioral nuance (not a bug):** Because `DysbiosisGuard::is_accelerating_window()` requires 7 consecutive samples `> 1e10` AND `second_half_mean >= first_half_mean`, trajectories hovering right at `10,000` under synchronized division waves can sharply bifurcate into "completer" (`cole2_kill_null` `s20261205` at `9,992`) vs "guard stop" (`s20261203` at `10,104` at `23.42 h`).
- **Archive evidence needed to test this nuance:** Per-step `n_total(t)` and `run_provenance/halt_density_cells_per_mL` in S3 `output.h5.gz` for `s20261205` (completed at `9,992`) vs stopped `cole2_kill_null` runs.

---

## 7. Seed-Level Table (Original-Feed `prophage_vitro`, All 30 Runs)

The complete **150-row** seed-level reconciliation across all setups, feeds, arms, and seeds (with explicit denominators and `missing_fields` per row) is saved in [`VITRO_DYSBIOSIS_GUARD_SEED_TABLE.csv`](VITRO_DYSBIOSIS_GUARD_SEED_TABLE.csv). Below is the focused 30-row original-feed `prophage_vitro` table (`10 mM`, VBF off, `V = 1.0e-6 mL`, Batch `SUCCEEDED` `30/30`; `run_provenance/halt_density_cells_per_mL`, `outflow_*`, and `nutrient_flux/*` not retained in committed CSV):

| Seed | Arm | Idx | Cause | `T` (h) | Step | `n_total` | Reconstructed density (`10¹⁰/mL`) | Divisions | `m_col` | `m_lys` (`ph_ind`) | `ph_kil` | Implied outflow (`exp_dil`) | `div/cell/h` | `bio/cell/h` |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20261201 | `null` | 30 | `dysbiosis_guard` | 19.00 | 1140 | 10,610 | 1.0610 | 37,823 | 0 | 409 (409) | 868 | 26,116 (26,268) | 0.5760 | 0.0194 |
| 20261201 | `cole2_kill_null` | 32 | `dysbiosis_guard` | 22.75 | 1365 | 10,338 | 1.0338 | 48,308 | 0 | 840 (598) | 1,055 | 36,255 (36,169) | 0.5342 | 0.0210 |
| 20261201 | `cole2` | 31 | `horizon_reached` | 24.00 | 1440 | 4,997 | 0.4997 | 29,676 | 1,503 | 917 (490) | 466 | 21,973 (21,905) | 0.5419 | 0.0527 |
| 20261202 | `null` | 33 | `dysbiosis_guard` | 22.42 | 1345 | 10,302 | 1.0302 | 47,655 | 0 | 595 (595) | 929 | 36,009 (36,398) | 0.5237 | 0.0167 |
| 20261202 | `cole2_kill_null` | 35 | `dysbiosis_guard` | 19.75 | 1185 | 10,376 | 1.0376 | 37,905 | 0 | 653 (406) | 1,124 | 25,932 (25,990) | 0.5833 | 0.0273 |
| 20261202 | `cole2` | 34 | `horizon_reached` | 24.00 | 1440 | 6,373 | 0.6373 | 33,285 | 1,574 | 1,114 (568) | 576 | 23,828 (23,983) | 0.5551 | 0.0544 |
| 20261203 | `null` | 36 | `dysbiosis_guard` | 20.92 | 1255 | 10,507 | 1.0507 | 44,425 | 0 | 562 (562) | 973 | 32,563 (32,933) | 0.5396 | 0.0186 |
| 20261203 | `cole2_kill_null` | 38 | `dysbiosis_guard` | 23.42 | 1405 | 10,104 | 1.0104 | 51,287 | 0 | 1,089 (686) | 1,016 | 39,258 (39,664) | 0.5172 | 0.0212 |
| 20261203 | `cole2` | 37 | `horizon_reached` | 24.00 | 1440 | 7,535 | 0.7535 | 41,582 | 1,583 | 1,384 (649) | 400 | 30,860 (31,314) | 0.5312 | 0.0430 |
| 20261204 | `null` | 39 | `dysbiosis_guard` | 21.42 | 1285 | 10,154 | 1.0154 | 46,193 | 0 | 576 (576) | 917 | 34,726 (34,804) | 0.5309 | 0.0172 |
| 20261204 | `cole2_kill_null` | 41 | `dysbiosis_guard` | 23.25 | 1395 | 10,439 | 1.0439 | 50,715 | 0 | 974 (625) | 1,143 | 38,339 (38,713) | 0.5240 | 0.0219 |
| 20261204 | `cole2` | 40 | `horizon_reached` | 24.00 | 1440 | 4,290 | 0.4290 | 28,604 | 2,539 | 938 (566) | 655 | 20,362 (20,588) | 0.5557 | 0.0803 |
| 20261205 | `null` | 42 | `dysbiosis_guard` | 17.75 | 1065 | 10,260 | 1.0260 | 34,443 | 0 | 392 (392) | 720 | 23,251 (23,480) | 0.5868 | 0.0189 |
| 20261205 | `cole2_kill_null` | 44 | `horizon_reached` | 24.00 | 1440 | **9,992** | **0.9992** | 50,654 | 0 | 1,107 (670) | 1,155 | 38,580 (38,556) | 0.5255 | 0.0235 |
| 20261205 | `cole2` | 43 | `horizon_reached` | 24.00 | 1440 | 7,096 | 0.7096 | 38,526 | 1,359 | 1,240 (584) | 258 | 28,753 (28,615) | 0.5385 | 0.0399 |
| 20261206 | `null` | 45 | `dysbiosis_guard` | 21.25 | 1275 | 10,350 | 1.0350 | 45,316 | 0 | 577 (577) | 807 | 33,762 (33,511) | 0.5409 | 0.0165 |
| 20261206 | `cole2_kill_null` | 47 | `dysbiosis_guard` | 19.17 | 1150 | 10,645 | 1.0645 | 39,623 | 0 | 769 (448) | 731 | 27,658 (27,487) | 0.5765 | 0.0218 |
| 20261206 | `cole2` | 46 | `horizon_reached` | 24.00 | 1440 | **9,248** | **0.9248** | 48,636 | 1,354 | 1,635 (750) | 311 | 36,268 (36,093) | 0.5390 | 0.0366 |
| 20261207 | `null` | 48 | `dysbiosis_guard` | 18.17 | 1090 | 10,795 | 1.0795 | 36,519 | 0 | 400 (400) | 912 | 24,592 (24,752) | 0.5901 | 0.0212 |
| 20261207 | `cole2_kill_null` | 50 | `dysbiosis_guard` | 19.83 | 1190 | 10,522 | 1.0522 | 38,806 | 0 | 689 (420) | 1,005 | 26,770 (26,974) | 0.5754 | 0.0251 |
| 20261207 | `cole2` | 49 | `horizon_reached` | 24.00 | 1440 | 6,704 | 0.6704 | 37,579 | 1,424 | 1,234 (567) | 434 | 27,963 (27,927) | 0.5383 | 0.0443 |
| 20261208 | `null` | 51 | `dysbiosis_guard` | 19.92 | 1195 | 10,629 | 1.0629 | 42,733 | 0 | 512 (512) | 733 | 31,039 (31,105) | 0.5496 | 0.0160 |
| 20261208 | `cole2_kill_null` | 53 | `dysbiosis_guard` | 20.92 | 1255 | 10,410 | 1.0410 | 43,308 | 0 | 853 (513) | 844 | 31,381 (31,254) | 0.5543 | 0.0217 |
| 20261208 | `cole2` | 52 | `horizon_reached` | 24.00 | 1440 | 9,088 | 0.9088 | 46,931 | 1,301 | 1,511 (660) | 368 | 34,843 (35,054) | 0.5355 | 0.0363 |
| 20261209 | `null` | 54 | `dysbiosis_guard` | 21.33 | 1280 | 10,338 | 1.0338 | 46,640 | 0 | 538 (538) | 1,213 | 34,731 (34,668) | 0.5381 | 0.0202 |
| 20261209 | `cole2_kill_null` | 56 | `dysbiosis_guard` | 20.00 | 1200 | 10,551 | 1.0551 | 42,131 | 0 | 807 (478) | 1,232 | 29,721 (29,694) | 0.5675 | 0.0275 |
| 20261209 | `cole2` | 55 | `horizon_reached` | 24.00 | 1440 | 8,143 | 0.8143 | 40,456 | 1,151 | 1,324 (621) | 382 | 29,636 (29,689) | 0.5450 | 0.0385 |
| 20261210 | `null` | 57 | `dysbiosis_guard` | 21.83 | 1310 | 10,468 | 1.0468 | 45,697 | 0 | 565 (565) | 916 | 33,928 (34,310) | 0.5327 | 0.0173 |
| 20261210 | `cole2_kill_null` | 59 | `horizon_reached` | 24.00 | 1440 | **8,824** | **0.8824** | 45,512 | 0 | 913 (572) | 935 | 35,020 (35,226) | 0.5168 | 0.0210 |
| 20261210 | `cole2` | 58 | `horizon_reached` | 24.00 | 1440 | 5,320 | 0.5320 | 31,614 | 1,765 | 964 (515) | 377 | 23,368 (23,502) | 0.5382 | 0.0529 |

---

## 8. What Remains Usable (and What Must Not Be Reported)

Guard stops are **treatment-dependent ecological outcomes**, not missing jobs. Never compare a stopped run's terminal state (`T < 24 h`) to another arm's `24 h` state, and never report the `2/10` completing `cole2_kill_null` runs as representative of the 10-seed stratum (dropping the 8 faster-growing runs introduces severe survivor bias; `LOCKED_CANARY_ANALYSIS.json`'s `matched_horizon_n = 2` cell for `prophage_vitro` unadjusted `cole2_kill_null` must not be cited as a paired 24 h control).

| Comparison | Usable at 24 h from committed CSV/JSON? | Paired seeds reaching 24 h | Shared uncensored horizon (requires existing S3 `output.h5.gz`) |
|---|---|---:|---|
| **`prophage_vivo`: unadjusted vs reanchored & all arm contrasts** | **Yes — fully valid at 24 h** | **5/5** (30/30 runs) | `24.00 h` (already complete) |
| **`workstream2a` unadjusted (`5 mM`): `producer` vs `kill_null` vs `null`** | **Yes — fully valid at 24 h** (`+0.3047 dec` med, 8/10 positive) | **10/10** (30/30 runs) | `24.00 h` (already complete) |
| **Time-to-guard survival outcomes (all 150 runs)** | **Yes — valid event-time outcome** (`cole2` prevents guard `10/10` vs `2/10` / `0/10` unadj; delays guard `10/10` reanch `prophage_vitro` med `+1.17 h`, `8/10` reanch WS2A med `+1.08 h`) | Event-time (not 24 h state) | Valid immediately from committed CSV |
| `prophage_vitro` unadjusted (`10 mM`): `cole2` vs `null` | **No** (do not compare 24 h vs `17.75–22.42 h`) | **0/10** | `17.75 h` (`63,900 s`; or `17.00 h` pre-guard-window) across `10/10` seeds |
| `prophage_vitro` unadjusted (`10 mM`): `cole2` vs `cole2_kill_null` | **No** (only `2/10` seeds: `20261205`, `20261210`; survivor-biased) | **2/10** | `19.17 h` (`69,000 s`; or `18.50 h` pre-guard-window) across `10/10` seeds |
| `prophage_vitro` reanchored (`63.6 mM`) & unadj vs reanch | **No** | **0/10** | `7.00 h` (`25,200 s`; or `6.50 h` pre-guard-window) across `10/10` seeds |
| `workstream2a` reanchored (`31.8 mM`) & unadj vs reanch | **No** | **0/10** | `8.42 h` (`30,300 s`; or `7.92 h` pre-guard-window) across `10/10` seeds |

---

## 9. Smallest Next Check That Would Change the Decision (Not Executed)

**Do not submit new jobs or export all 150 HDF5 files.** Perform a single **read-only inspection of 5 already-archived S3 `output.h5.gz` files** under `s3://gutibm-outputs-994254241749/adv023_locked_physics_canary/984e7626/e0b85ac21e75/outputs/<idx>/output.h5.gz` plus `inputs/manifest.json`:

- **Indices `42`, `43`, `44`** (original-feed `prophage_vitro`, seed `20261205`: `null` guard at `17.75 h`, `cole2` 24 h at `7,096`, `cole2_kill_null` 24 h at `9,992`),
- **Index `47`** (original-feed `prophage_vitro`, seed `20261206`: earliest-stopping `cole2_kill_null`, guard at `19.17 h` at `10,645`),
- **Index `104`** (original-feed `workstream2a`, same seed `20261205`: `null` 24 h at `2,213`).

Read only these exact existing HDF5 datasets:
1. `run_provenance/{halt_density_cells_per_mL, halt_step, halt_time}` (verifies exact identity with `n_total / 1e-6 mL` and closes Rank 3 completely).
2. `summary/step_NNNNNN/{time, n_total, mean_z_by_type, mean_mu_by_type}` (tests whether biomass collapsed onto the `z = 0` Dirichlet wall, whether `cole2_kill_null` `s20261205` transiently crossed `10,000` while decelerating, and whether `cole2` had plateaued or was still climbing at `24 h`).
3. `summary/step_NNNNNN/nutrient_flux/{boundary_cumulative, agent_uptake_cumulative, vbf_sink_cumulative, delivery_rationing_factor_interval}` and `events/cumulative_outflow_{dilution, boundary, washout}` (directly measures carbon supply vs the `~3,895`-cell uniform-slab diffusion ceiling and confirms dilution counts directly).

**How this check changes the decision:**
- If `mean_z_by_type ≪ 50 µm` (wall biofilm at `z = 0`) and `boundary_cumulative` exceeds the uniform-slab diffusion bound while `cole2` is still climbing at `24 h`, the fix is **structural** (replace single-wall Dirichlet feeding with Robin or bulk well-mixed carbon supply for chemostat assays, rather than tuning `carbon.boundary_conc` alone).
- If `mean_z_by_type ≈ 50 µm` (well-distributed) and `boundary_cumulative` stays near the bulk bound, a simple **experiment-only feed reduction** (bringing `prophage_vitro` down toward `5 mM` or harmonizing VBF/feed with WS2A) suffices with zero engine changes.
