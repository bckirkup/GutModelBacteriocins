# ADV-048 Forensic Diagnosis: Coupled Mucosal-Density Floor, Zero `shed_rate_per_s`, and O₂ Invariance

**Status:** Root causes verified to exact code lines across `experiments/wave_f2/coupled_takeover.py`, `src/layer3/chain.cpp`, `src/layer2/segment_lattice.cpp`, `src/core/simulation.cpp`, and `experiments/wave_f2/local_verification/amended_successor_verification.py`. Denominator upscaling and explicit non-collapse lower-bound checks added to `experiments/wave_f2/coupled_takeover.py`.

## Executive Summary

1. **Why `takeover_gate_records.json` logged `mucosa_frac_of_1e8 = 6.37e-6 – 7.35e-6`:**
   - **Primary cause — Collector denominator / area-upscaling mismatch (`4,166.67×` missing scale factor):** `coupled_takeover.py:364,373` summed the **raw unscaled focal cell census** (`636.77 – 734.77` cells across `60` patches of `60 µm × 60 µm`, total biopsy area `A_sim = 0.216 mm²`) from `src/layer3/chain.cpp:2159-2162` and divided directly by the **whole-colon** reference `1.0e8` (`MUCOSA_FRAC_CEILING = 0.05` = `5.0e6` whole-colon mucosal cells).
   - Under the locked `PatchTableV2` sparse microcolony coupling law (`data/patch_table_v2_locked.json:microcolony_coupling_law`: `f_ecoli = 0.003`, human MRI total mucosal area `A_colon = 0.087 + 0.098 + 0.115 = 0.300 m² = 300,000 mm²`), the exact focal-to-whole-colon area upscaling factor is:
     `S_mucosa = f_ecoli * (A_colon / A_sim) = 0.003 * (300,000 mm² / 0.216 mm²) = 4,166.67`.
   - Applying `S_mucosa = 4,166.67` maps the observed `636.77 – 734.77` raw focal cells to **`2.653e6 – 3.062e6` whole-colon mucosal cells**, i.e. **`upscaled_mucosa_frac_of_1e8 = 0.02653 – 0.03062`** (`53.1% – 61.2%` of the `0.05` takeover ceiling), confirming the coupled chain was **NOT collapsed** — it was mis-normalized by `4,166.67×` in the collector!
   - **Secondary (real biological/parametric) effect — Moderate focal sub-`K_micro` equilibrium (`5.32× – 6.14×` below focal `K_micro`, NOT extinction):** On the `0.216 mm²` biopsy panel, healthy `s = 1.0` stratum-weighted `PatchTableV2` `K_micro = 18,106.24 cells/mm²` (`0.10 × 7,238.10 [Crypt] + 0.45 × 19,338.25 [ExposedProximal] + 0.45 × 19,289.37 [ExposedDistal]`) predicts focal capacity `K_focal(60 patches) = 3,910.95 cells` (and whole-colon `K_macro = f_ecoli * K_micro * A_colon = 1.630e7 cells`, or `0.1630` of `1e8`). Observed focal density (`2,948 – 3,402 cells/mm²`, i.e. `636.77 – 734.77` cells across `0.216 mm²`, compared to `1,200` initial founders) equilibrates `5.32× – 6.14×` below `K_micro` due to continuous contraction attrition (`contraction_rate_per_min = 0.5`, `agent_loss_fraction = 0.2`, `edge_shed_fraction = 0.2`) plus ColE2 SOS lysis and sensitive-strain killing (`src/layer2/segment_lattice.cpp:311-411`). Note also that `coupled_takeover.py:133` configured legacy `host_preset = "human_mri"` (`src/layer3/chain.cpp:73-74`, `scale_pool_exit_by_area_fraction = false`, `is_v2_preset = false` -> `applied_exit_scale = 1.0` at `chain.cpp:1169-1177`) rather than `human_mri_v2`.
2. **Why `shed_rate_per_s == 0.0` across `60/60` `PatchTableV2` knots:**
   - **Telemetry/mode mismatch in Layer-1 washout counter:** `amended_successor_verification.py:497` derives `shed_rate_per_s` from the HDF5 `events/outflow_washout` counter. In `src/core/simulation.cpp:3001-3054` (`Simulation::check_washout`), `outflow_washout` is incremented **only** when `cfg_.advection.washout_trap == WashoutTrapMode::IMPOSED` (lines `3033, 3041`). Under the default `WashoutTrapMode::EMERGENT` (`src/fields/advection.h:26`), cells exiting `z >= z_max` increment `outflow_boundary++` (line `3020`) and **never** increment `outflow_washout`.
   - Layer-2 tabulated runs still shed cells normally via `effective_single_cell_loss_per_s` and contraction disruption (`src/layer2/segment_lattice.cpp:1152-1156`), while the Layer-1 washout-rate field stored in `PatchTableV2` reads `0.0` identically across all 60 knots.
3. **O₂ Invariance (`< 3%` at `s >= 1.0`) & `inflamed_dtn` Sub-Step O₂ Excursions:**
   - Across all 4 DtN oxygen regimes, `k_micro_per_mm2.mean` relative spread `(max - min) / min` is `1.51% – 3.28%` across all 9 knots with `s >= 1.0` (`3.62% – 5.02%` at `s = 0.5`; `5.27% – 9.66%` at `s = 0.25`), because carbon-delivery limits and `projected_2d` areal crowding (`theta_arrest = 0.045`) dominate steady-state carrying capacity once `s >= 1.0`.
   - Internal sub-step `negative_o2_excursions` is `0/45` across `anoxic`, `healthy_dtn`, and `antibiotic_dtn`, and nonzero in `8/15` `inflamed_dtn` knots (max `23,968,036` at `Crypt s = 4.0`), while the RFC-amended end-of-step O₂ closure contract passes `100%` (`max_terminal_o2_negative_cells = 0`, `max_delivery_infeasible_steps = 0`, `strict_zero_reaction_clip_violations = 0`, `max_all_species_clip_to_flux_ratio = 0.0`).

---

## Quantitative Scale Reconciliation (`takeover_gate_records.json` vs `data/patch_table_v2_locked.json`)

| Quantity | Value (`n = 10` seeds `20264001..20264010`) | Reference / Basis | Ratio vs Reference |
| --- | --- | --- | --- |
| Raw focal mucosal cells (max over 96 h) | `636.77 – 734.77` cells | `60` patches × `60 µm × 60 µm` (`A_sim = 0.216 mm²`) | `1.63× – 1.88×` below `1,200` initial founders |
| Raw focal areal density | `2,948 – 3,402` cells/mm² | Weighted healthy `s = 1.0` `K_micro = 18,106.24` cells/mm² (`K_focal = 3,910.95` cells) | **`5.32× – 6.14×` below focal `K_micro`** |
| Legacy unscaled `mucosa_frac_of_1e8` | `6.3677e-6 – 7.3477e-6` | Whole-colon `K_macro / 1e8 = 0.1630` (`1.630e7` cells); `f_ecoli = 0.003` (`3.0e5 / 1e8`) | **`22,178× – 25,591×` below whole-colon `K_macro`** (compounding `4,166.67×` missing upscale × `5.32–6.14×` focal sub-`K_micro`); `408× – 471×` below `f_ecoli = 0.003` |
| Area-upscaled whole-colon mucosal cells (`× 4,166.67`) | `2.653e6 – 3.062e6` cells | `f_ecoli × A_colon / A_sim = 0.003 × 300,000 / 0.216 = 4,166.67` | **`5.32× – 6.14×` below whole-colon `K_macro` (`1.630e7`)** |
| **Corrected `mucosa_frac_of_1e8` (upscaled)** | **`0.02653 – 0.03062`** | Gate band `[MUCOSA_FRAC_FLOOR = 1e-3, MUCOSA_FRAC_CEILING = 0.05]` | **53.1% – 61.2% of ceiling; `26.5× – 30.6×` above collapse floor** |
| Luminal `lumen_log10_cfu_ml` (max over 96 h) | `5.94664 – 5.94748` (`8.84e5 – 8.86e5` CFU/mL) | Ceiling `7.5` (`V_lumen = 0.561 L`; `~4.96e8` luminal cells) | Well below `7.5` ceiling (`0/10` takeovers) |

---

## Exact Code-Line Audit Trail

1. **Collector denominator bug:**
   - `experiments/wave_f2/coupled_takeover.py:79-84`: defines `N_PATCHES_PER_REGION = 20`, `PATCH_LATERAL_M = 60.0e-6`, `MUCOSA_FRAC_CEILING = 0.05`, without defining `HUMAN_MRI_TOTAL_MUCOSAL_AREA_M2`, `F_ECOLI_DEFAULT_HUMAN`, or any mucosal non-collapse lower bound.
   - `experiments/wave_f2/coupled_takeover.py:131-134`: configures `host_preset = "human_mri"` (`src/layer3/chain.cpp:73-74`, `scale_pool_exit_by_area_fraction = false`), so `applied_exit_scale()` returns `1.0` (`src/layer3/chain.cpp:1169-1177`).
   - `src/layer3/chain.cpp:2159-2162`: `ColonicChain::region_phenotype_census()` exports raw unscaled `eco.inner_cells` and `eco.outer_cells` (`mucosa_inner_cells`, `mucosa_outer_cells`).
   - `experiments/wave_f2/coupled_takeover.py:364,373`: sums raw 60-patch focal cells and divides by `1.0e8` with no biopsy-to-colon upscaling (`f_ecoli * A_colon / A_sim`).
2. **Zero `shed_rate_per_s` across `60/60` `PatchTableV2` knots:**
   - `src/fields/advection.h:26`: default `WashoutTrapMode::EMERGENT`.
   - `src/core/simulation.cpp:3012-3053`: `Simulation::check_washout()` routes boundary crossings (`z >= z_max`) to `outflow_boundary++` (line `3020`), incrementing `outflow_washout++` only inside `WashoutTrapMode::IMPOSED` (lines `3033, 3041`).
   - `experiments/wave_f2/local_verification/amended_successor_verification.py:497`: computes `shed_rate_per_s` strictly from `events/outflow_washout`, producing `0.0 ± 0.0` across all `60/60` knots.
   - `src/layer2/segment_lattice.cpp:1152-1156`: Layer-2 tabulated execution still applies contraction shedding (`contraction_rate_per_s * disruption_prob * agent_loss_fraction`) and `effective_single_cell_loss_per_s(patch.type)`.
3. **O₂ invariance & `inflamed_dtn` sub-step excursions (`data/patch_table_v2_locked.json`):**

| Stratum | `supply_mult` | Min `K_micro` (`cells/mm²`) | Max `K_micro` (`cells/mm²`) | 4-Regime Spread `(max-min)/min` | `inflamed_dtn` Sub-Step `negative_o2_excursions` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `0.25` | `2,520.0` | `2,652.9` | `5.27%` | `0` |
| `Crypt` | `0.50` | `4,805.7` | `5,047.1` | `5.02%` | `0` |
| `Crypt` | `1.00` | `7,238.1` | `7,417.1` | `2.47%` | `0` |
| `Crypt` | `2.00` | `9,424.3` | `9,665.1` | `2.56%` | `453,833` |
| `Crypt` | `4.00` | `11,519.0` | `11,721.4` | `1.76%` | `23,968,036` |
| `ExposedProximal` | `0.25` | `7,180.5` | `7,719.5` | `7.51%` | `0` |
| `ExposedProximal` | `0.50` | `14,032.7` | `14,540.6` | `3.62%` | `0` |
| `ExposedProximal` | `1.00` | `19,319.0` | `19,898.1` | `3.00%` | `6,614` |
| `ExposedProximal` | `2.00` | `22,803.5` | `23,261.6` | `2.01%` | `688,068` |
| `ExposedProximal` | `4.00` | `24,669.2` | `25,041.7` | `1.51%` | `5,117,738` |
| `ExposedDistal` | `0.25` | `6,942.7` | `7,613.2` | `9.66%` | `0` |
| `ExposedDistal` | `0.50` | `13,920.8` | `14,446.7` | `3.78%` | `0` |
| `ExposedDistal` | `1.00` | `19,289.4` | `19,922.7` | `3.28%` | `6,872` |
| `ExposedDistal` | `2.00` | `22,707.0` | `23,396.0` | `3.03%` | `850,367` |
| `ExposedDistal` | `4.00` | `24,551.4` | `25,078.3` | `2.15%` | `4,849,224` |

*(Across all `60/60` knots: `max_terminal_o2_negative_cells = 0`, `max_delivery_infeasible_steps = 0`, `strict_zero_reaction_clip_violations = 0`, `max_all_species_clip_to_flux_ratio = 0.0`.)*

---

## Implemented Fix in `experiments/wave_f2/coupled_takeover.py`

1. **Corrected whole-colon area upscaling:** `extract_takeover_metrics()` now computes `mucosa_area_upscale_factor = f_ecoli * host_mucosal_area_m2 / simulated_biopsy_area_m2` (`4,166.67` for default `human_mri`, `60` patches × `60 µm × 60 µm`, `f_ecoli = 0.003`), reports `mucosa_frac_of_1e8` on the properly upscaled whole-colon denominator (`upscaled_whole_colon_mucosa_cells_max / 1e8`), and retains `raw_focal_mucosa_cells_max` / `raw_focal_mucosa_frac_of_1e8` alongside terminal-step counts (`terminal_raw_focal_mucosa_cells`, `terminal_mucosa_frac_of_1e8`) for full auditability.
2. **Explicit fail-closed non-collapse lower bound:** Added `MUCOSA_FRAC_FLOOR = 1.0e-3` (upscaled whole-colon fraction of `1e8`, i.e., `1.0e5` mucosal cells) and `FOCAL_MUCOSA_CELLS_FLOOR = 100.0` (raw focal cells across 60 patches) evaluated on the **terminal** timestep via `evaluate_takeover_record()` alongside `MUCOSA_FRAC_CEILING = 0.05` and `LUMEN_LOG10_CEILING = 7.5`. Any run collapsing below the floor at horizon (`t = 96 h`) now sets `mucosal_collapse = True` and fails `overall_pass` even if `t = 0` founders were above the floor.
