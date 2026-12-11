# Phase 3 Locked Defaults & Multi-Host Presets — Verification Ledger

Base commit: `8754279` (`origin/main`, post-PR #526).
Branch: `devin/1796923487-phase3-defaults-presets`.
Machine: 2 vCPU CPU-only VM (no GPU attached; 23 CUDA device tests skipped in CTest).
Scripts: `verify_phase3_locked.py`, `run_phase3_layer2_canary.py`.
Readout files: `phase3_locked_host_lhs_summary.json`, `phase3_locked_lhs_24.csv`,
`phase3_locked_layer2_canary_20seed.json`, `phase3_locked_layer2_canary_20seed.csv`.

## 1. Locked Defaults & Presets Verified (P3-1 through P3-6)

| ID | Parameter / Preset | Locked Default | Unit / Regression Coverage |
|---|---|---|---|
| P3-1 | `layer3.reattach_p0` | `5.0e-4` | `test_layer3_chain` (`test_phase3_locked_defaults_and_presets`) |
| P3-2 | `layer2.bloom_factor` | `100.0` (`0.0` disables relative-founder halt) | `test_layer2_segment` (`test_phase3_bloom_factor_and_oxygen_presets`) |
| P3-3 | `yield_carbon` | `3.18` mol hexose/kg wet (C6 basis, synchronized across `FixMetabolism` and `LumenPhysio`) | `test_layer3_chain`, `test_uptake_limit` |
| P3-4 | `acid_inhibition_Ki`, regional VBF SCFA, luminal maintenance | `2.0 mM` undissociated (`1.0–2.5 mM` configurable); `125 / 100 / 80 mM` C/T/D; `lumen_carbon_maintenance_rate = 2.1e-5 mol glc/(s·kg)` (`amf = 5.5`) | `test_layer3_chain` graded luminal sensitivity |
| P3-5 | `layer3.host_preset` | `human_mri` default; `murine_consistent` (with `1/area_fraction` `pool_exit_sink -> lumen.add_cells` scaling); `porcine_consistent`; extensible registry (`layer3_host_presets()`) | `test_layer3_chain` (presets, unknown-name rejection, mixed-host warning, murine upscale & checkpoint roundtrip) |
| P3-6 | `layer2.live_oxygen_preset` / `oxygen.preset` | `tissue_robin_healthy` (`55 µM`, `k = 1.2e-6 m/s`, `vbf_sink = 1.0e-3 /s`, Robin, funded); named `tissue_robin_inflamed` (`k = 3.6e-6 m/s`) & `anoxic`/`o2_off` | `test_layer2_segment`, `test_config_ingestion` |

## 2. Build & Test Gates

- Serial-HDF5 CTest (`build-serial`): **144/144 non-GPU tests passed**, **23/23 GPU tests skipped** (no GPU device on VM), **0 failed** (out of 167 total).
- Python `pytest` (`python/.venv311/bin/pytest tests/ -v -m "not integration"`): **402/402 passed**, 4 deselected.
- Ruff on new verification scripts: **0 errors**.

## 3. Host Preset Consistency & `human_mri` Mucosal Occupancy (72 h, 5 seeds/host)

Seeds: `20261211..20261215`, `n_patches_per_region = 400`, 48–72 h mean window.

| Host Preset | `host_scale_warning` | `hydraulic_to_stool_ratio` | `scale_pool_exit_by_area_fraction` | Ledgers Closed | Cecum Occ | Transverse Occ | Descending Occ | Mean Occ | Stool (CFU/g) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `human_mri` (default) | `false` (0/5) | `3.0` | `false` | 5/5 | `0.22%` | `0.61%` | `0.90%` | **`0.58%`** | `1.50e6` |
| `murine_consistent` | `false` (0/5) | `3.0` | `true` | 5/5 | `0.00%` | `0.00%` | `0.16%` | `0.05%` | `2.00e5` |
| `porcine_consistent` | `false` (0/5) | `1.6` | `false` | 5/5 | `0.30%` | `1.61%` | `1.87%` | `1.26%` | `7.52e5` |

- Target check: `host_scale_warning = false` on all 3 hosts (**PASS**); `human_mri` mucosal occupancy `0.22%–0.90%` (mean `0.58%`) inside `0.1%–15%` target band (**PASS**).

## 4. Bounded Out-of-Sample LHS Check (ADV-015, 24 draws × 2 paired seeds = 48 runs)

6-parameter LHS on `human_mri` (`reattach_p0` `[1e-4, 2e-3]`, `acid_inhibition_Ki` `[1.0, 2.5] mM`, `yield_carbon` `[2.5, 4.5]`, `background_scfa` scale `[0.6, 1.4]`, `lumen_carbon_maintenance_rate` `[1.0e-5, 3.5e-5]`, `transit_h` scale `[0.7, 1.3]`):

- All 48/48 ledgers closed (`all_ledgers_closed = true`).
- Mucosal occupancy: Spearman `rho = 0.9443`, pairwise rank-reversal = **`8.33%`** (target `<20%`, **PASS**).
- Stool CFU/g: Spearman `rho = 1.0000`, pairwise rank-reversal = **`0.00%`** (target `<20%`, **PASS**).
- Occupancy range across out-of-sample LHS draws: `0.04%–2.81%`.

## 5. Layer-2 Unhalted Ensemble Canary (ADV-007/019)

Harness: `advisory_phase1 --mode live --live-mode inherit --bloom-factor 100 --n-live 12 --shelter-scale 0`.

### 5a. 20-Seed × 12-Live-Patch (240 Live Crypts) 12 h Canary (past Phase-2 median halt of 11.0 h)

- Seeds: `1..20` (240 live crypts total); `closure_failures = 0` (20/20 ledgers closed).
- **`BloomHalted` = `0 / 240` (`0.00%`)** — target `<5%` (**PASS**; vs `68%` at 12 h / `98%` at 48 h in Phase 2 at `bloom_factor = 10`).
- Occupied live crypts (`N >= 10`): `235 / 240` (`97.92%`); `pool->live` reseeding reached `240 / 240` (`100%`).
- **Segment-level neutral false exclusion = `0 / 20` (`0.00%`)** — target `0%` (**PASS**). (Per-patch demographic drift in 20-founder patches: `34 / 235 = 14.47%`, matching Phase 2's `15.2%` at 6 h / `12.8%` at 48 h.)
- Carrying capacity naturally regulated by `yield_carbon = 3.18` + `acid_inhibition_Ki = 2.0`: median patch `N = 94`, max `N = 165` (well below `bloom_factor = 100` guard of `2000`).
- Mean 12 h wall-clock time: `187.9 s` (~3.1 min) per seed on 1 vCPU; peak RSS `~282 MB`.

### 5b. Full 48 h Local Smoke (Seed 1) & AWS Batch Sizing for Multi-Cell 48 h Arrays

- Seed 1 at 48 h: `0 / 12` `BloomHalted` (`0.0%`), `11 / 12` occupied (`N >= 10`), `segment_neutral_false_excl = false` (`n1 = 721`, `n2 = 568`), `median_N = 107`, `max_N = 154`, `closure_failures = 0`.
- Measured 48 h runtime: **`1,464 s` (24.4 min) per seed on 1 vCPU**; peak RSS **`288 MB`** (no OOM; previously exceeded 7 GB VM memory at `yield_carbon = 0.5`).
- **AWS Batch sizing (paused before any multi-cell array launch)**:
  - Recommended instance: `c6i.large` (2 vCPU, 4 GB RAM, Spot ~$0.034/hr, On-Demand ~$0.085/hr).
  - Per 20-seed 48 h cell: **8.13 core-hours**, wall-clock ~25 min across 20 parallel Spot tasks, estimated **~$0.28 Spot** (**~$0.69 On-Demand**) per cell.
  - Note: AWS credentials are not provisioned on this VM; ready for user approval and Batch submission if a full 48 h multi-cell sweep is desired.
