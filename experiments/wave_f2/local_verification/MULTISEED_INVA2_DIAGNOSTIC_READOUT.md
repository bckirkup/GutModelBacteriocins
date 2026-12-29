# Wave F2 Multi-Seed `INV-A2`, High-Supply CV, and Crypt Seed-Locking Diagnostic Readout & Decision Memo

**Execution identity:** `execution_sha = 19568a0db9032d920e5901598af5d28ae7e4140f`, wrapper image `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:9e5d14d300c0f55a0699f39d95f6b57e85b4ac5fd14b8cd926b4778749005476`, job definition `gutibm-successor-cpu-19568a0d:1`, queue `gutibm-cpu-spot`, selected coefficients `c_site = 1.0e13 sites/m^3`, `theta_arrest = 0.030`, 96 h simulation / 92 h evaluation (86–92 h terminal window).

**Committed artifacts:**
- Pre-registered pilot manifest: `experiments/wave_f2/local_verification/multiseed_inva2_pilot_manifest/manifest.json`
- Launch record: `experiments/wave_f2/local_verification/ledgers/successor/multiseed_inva2_pilot_launch_record.json` (191/191 new arms succeeded, 0 failed; 69 exact-config-hash reused arms from `amended96_collection_ledger.json`)
- Collection ledger: `experiments/wave_f2/local_verification/ledgers/successor/multiseed_inva2_pilot_collection_ledger.json`
- Loader-alignment inventory: `experiments/wave_f2/local_verification/PATCHTABLE_V2_LOADER_ALIGNMENT_INVENTORY.md`

**Hard boundaries respected:** No C++/solver code modified, no image rebuilt/retagged, immutable archival baseline `release-v2.0.0-5cef4d36` untouched, no GPU jobs, no production Wave F2a/F2b/F2c launched.

---

## Executive Verdict

**Recommendation: Option (a) — fix the C++ motility reorientation bug before Wave F2a sizing or schema redesign.**

1. **Multi-seed `INV-A2` fails at all 4 `s = 0.5` pairs** (12/16 pass overall across `healthy`/`inflamed` × `s = 0.5–4.0`), so Schema v2 / format 4 `PatchTableV2::verify_loaded_inv_a2()` would hard-reject a Wave F2a table built from `19568a0d`.
2. **Root cause is a fixable C++ motility bug, not stochastic ecology:** `FixMotility::complete_run()` (`src/fixes/fix_motility.cpp:247-250`) implements reorientation as an exact 180° reversal (`swim_direction = -swim_direction`) with zero 3D angular dispersion/tumbling, `stop` resumes the same vector, and daughters inherit `swim_direction` verbatim. Every founder lineage is permanently trapped on a 1D line with invariant `|dir_z|` drawn at `t = 0`.
3. **Why this simultaneously drives Crypt seed-locking (`CV = 0.54–1.02`), `Exposed` `s = 0.5` CV (`0.48–0.52`), and the `INV-A2` inversion:** At `swim_speed = 7.76 um/s` (`466 um/min`), vertical washout selects the single founder with the smallest `t = 0` `|dir_z|` (`97–100%` of all `t = 96 h` cells in every inspected snapshot). `min(|dir_z|)` across 40 `Uniform[-1, 1]` draws is an extreme-value order statistic with theoretical `CV ~ 1.0`. In `Crypt`, horizontal swimmers (`|dir_z| ~ 0.014`) are amplified `3–4x` by the `z < 10 um` zero-flow crypt floor, pushing Crypt mean above Exposed at `s = 0.5` and producing `56,270 cells/mm^2` outliers at `s = 4.0`.

---

## 1. Measured Results (10 Matched Seeds: `20262001`, `20262201..20262209`)

### 1.1 Multi-Seed `INV-A2` (`Exposed mean K_micro >= Crypt mean K_micro`)

| Regime | `s` | Exposed Stratum | Crypt Mean (`cells/mm²`) | Exposed Mean (`cells/mm²`) | Paired Mean Diff | Neg Pairs | Multi-Seed Pass |
|---|---:|---|---:|---:|---:|---:|---|
| `healthy` | 0.5 | `ExposedProximal` | 8,415.7 | 7,407.5 | -1,008.3 | 5/10 | **FAIL** |
| `healthy` | 0.5 | `ExposedDistal` | 8,415.7 | 7,955.7 | -460.0 | 5/10 | **FAIL** |
| `healthy` | 1.0 | `ExposedProximal` | 11,252.5 | 13,446.5 | +2,194.0 | 4/10 | PASS |
| `healthy` | 1.0 | `ExposedDistal` | 11,252.5 | 12,750.6 | +1,498.1 | 4/10 | PASS |
| `healthy` | 2.0 | `ExposedProximal` | 14,358.1 | 17,023.2 | +2,665.1 | 4/10 | PASS |
| `healthy` | 2.0 | `ExposedDistal` | 14,358.1 | 17,218.3 | +2,860.2 | 4/10 | PASS |
| `healthy` | 4.0 | `ExposedProximal` | 19,644.6 | 19,686.0 | +41.4 | 4/10 | PASS (marginal) |
| `healthy` | 4.0 | `ExposedDistal` | 19,644.6 | 20,181.9 | +537.3 | 3/10 | PASS |
| `inflamed` | 0.5 | `ExposedProximal` | 9,046.5 | 7,544.1 | -1,502.4 | 5/10 | **FAIL** |
| `inflamed` | 0.5 | `ExposedDistal` | 9,046.5 | 8,036.2 | -1,010.3 | 5/10 | **FAIL** |
| `inflamed` | 1.0 | `ExposedProximal` | 11,278.4 | 13,138.3 | +1,859.8 | 4/10 | PASS |
| `inflamed` | 1.0 | `ExposedDistal` | 11,278.4 | 12,582.5 | +1,304.1 | 4/10 | PASS |
| `inflamed` | 2.0 | `ExposedProximal` | 13,651.0 | 18,049.0 | +4,398.1 | 4/10 | PASS |
| `inflamed` | 2.0 | `ExposedDistal` | 13,651.0 | 17,387.9 | +3,737.0 | 4/10 | PASS |
| `inflamed` | 4.0 | `ExposedProximal` | 17,473.8 | 20,132.5 | +2,658.7 | 4/10 | PASS |
| `inflamed` | 4.0 | `ExposedDistal` | 17,473.8 | 19,422.1 | +1,948.3 | 4/10 | PASS |

### 1.2 Between-Seed CV Across All 24 Pilot Cells (`n = 10` per cell)

| Stratum | Regime | `s = 0.5` CV (`est N`) | `s = 1.0` CV (`est N`) | `s = 2.0` CV (`est N`) | `s = 4.0` CV (`est N`) | Max `K_micro` (`s = 4.0`) |
|---|---|---:|---:|---:|---:|---:|
| `Crypt` | `healthy` | 1.020 (178) | 1.015 (176) | 0.943 (152) | 0.789 (107) | 56,270 |
| `Crypt` | `inflamed` | 0.994 (169) | 0.933 (149) | 0.864 (128) | 0.544 (51) | 32,216 |
| `ExposedProximal` | `healthy` | 0.506 (44) | 0.308 (17) | 0.231 (10) | 0.197 (7) | 26,303 |
| `ExposedProximal` | `inflamed` | 0.503 (44) | 0.303 (16) | 0.219 (9) | 0.205 (8) | 27,303 |
| `ExposedDistal` | `healthy` | 0.522 (47) | 0.315 (17) | 0.241 (10) | 0.218 (9) | 26,703 |
| `ExposedDistal` | `inflamed` | 0.479 (40) | 0.311 (17) | 0.255 (12) | 0.217 (9) | 26,816 |

*(`est N` = normal-approx seeds required for 95% CI relative half-width `<= 15%`, i.e., `ceil((1.96 * CV / 0.15)^2)`.)*

### 1.3 Direct Agent-Snapshot Evidence (`t = 0` vs `t = 96 h`)

| Snapshot Arm | `K_micro` (`cells/mm²`) | `t = 0` `min(\|dir_z\|)` | `t = 96 h` Dominant `\|dir_z\|` | Dominant Share | `t = 96 h` `N` (`z < 10 um`, `crypt`, `att`) |
|---|---:|---:|---:|---:|---|
| `Crypt / healthy / 0.5 / 20262202` | 570 | 0.17849 | 0.24916 | 56/57 (98.2%) | 57 (`16`, `10`, `26`) |
| `Crypt / healthy / 0.5 / 20262001` | 906 | 0.11810 | 0.17696 | 50/50 (100.0%) | 50 (`7`, `8`, `27`) |
| `Crypt / healthy / 0.5 / 20262206` | 11,790 | 0.02244 | 0.02244 | 1107/1119 (98.9%) | 1,119 (`557`, `49`, `29`) |
| `Crypt / healthy / 0.5 / 20262208` | 18,652 | 0.01654 | 0.01654 | 1678/1678 (100.0%) | 1,678 (`1150`, `50`, `30`) |
| `Crypt / healthy / 0.5 / 20262207` | 21,405 | 0.01362 | 0.01362 | 1935/1954 (99.0%) | 1,954 (`1473`, `50`, `28`) |
| `Crypt / inflamed / 0.5 / 20262207` | 23,694 | 0.01362 | 0.01362 | 2143/2143 (100.0%) | 2,143 (`1633`, `50`, `34`) |
| `ExposedDistal / inflamed / 0.5 / 20262202` | 5,392 | 0.17849 | 0.17849 | 504/520 (96.9%) | 520 (`68`, `0`, `90`) |
| `ExposedDistal / inflamed / 0.5 / 20262208` | 17,332 | 0.01654 | 0.01654 | 1484/1527 (97.2%) | 1,527 (`465`, `0`, `90`) |

### 1.4 Config-Only Mechanistic Ablations (`Crypt / healthy / s = 0.5`)

| Seed | Baseline `K_micro` | `no_crypt_refuge` (`crypts_enabled=False`) | `exposed_carbon` (`lumen_top_carbon_robin=True`) | `zslab_above_crypt` (`z in [12, 30] um`) |
|---|---:|---:|---:|---:|
| `20262202` (low) | 570 | 576 | 2,341 | 605 |
| `20262001` (low) | 906 | 787 | 3,949 | 1,389 |
| `20262207` (high) | 21,405 | **4,960** (-77%) | 20,451 | 10,633 |
| `20262208` (high) | 18,652 | **7,635** (-59%) | 21,087 | 18,513 |

---

## 2. Mechanistic Root Cause (Separated: Verified vs Inferred vs Hypothesis)

### Verified (directly observed in C++ source and HDF5 snapshots)
1. **Lock-in bug (`src/fixes/fix_motility.cpp:247-250`, `:101-110`, and daughter inheritance):** `FixMotility::complete_run()` only negates `mot.swim_direction` (`dir = -dir`) on run completion, `advance_stopped_interval()` resumes the exact same `swim_direction` after a stop, and daughters inherit `mot.swim_direction` verbatim. No 3D tumble or rotational diffusion is applied, so `|dir_z|` is a permanent, heritable founder trait across all 96 h.
2. **Second 3D-sampling bug (`src/fixes/fix_motility.cpp:20-26`):** `random_unit_direction()` samples polar angle uniformly via `phi = rng.uniform(0.0, PI)` instead of area-uniform `cos_phi = rng.uniform(-1.0, 1.0)`. That produces a polar pile-up along `±z` (`E[u_z^2] = 1/2` vs isotropic `1/3`, inflating vertical diffusivity by 50%).
3. **Observed clonal `min(|dir_z|)` sweep:** In all 8 agent-snapshot HDF5s (both `Crypt` and `ExposedDistal`), 97–100% of all `t = 96 h` cells share the single smallest (or near-smallest) `|dir_z|` drawn at `t = 0`.
4. **Crypt floor amplification:** Disabling `crypts_enabled` drops `2207`/`2208` by 59–77% (`21,405 -> 4,960`, `18,652 -> 7,635`), proving the `z < 10 um` zero-flow crypt floor acts as a 3–4x amplifier for horizontal swimmers, while `2207`/`2208` still exceed `2202`/`2001` by 7–13x even with `crypts_enabled = False` because of the `|dir_z|` lock.

### Inferred (from measured ablations + order-statistic math)
1. **Why Crypt CV is `~1.0` across `s = 0.5–2.0` and `Exposed` `s = 0.5` CV is `~0.50`:** Under `phi ~ Uniform(0, pi)`, `|dir_z| = |cos(phi)|` has positive density at 0 (`p(0) = 2/pi`), so across 40 independent founders the winning `min(|dir_z|)` is an exponential-like extreme-value order statistic with `CV ~ 1.0`. Every seed's steady-state `K_micro` is therefore locked to its single `t = 0` extreme-value draw across all oxygen regimes (`Pearson r = 0.999` across Crypt anoxic/healthy/inflamed, `r = 0.727` between Crypt and ExposedDistal).
2. **Why `INV-A2` inverts at `s = 0.5`:** In `Crypt` (`Lz = 60 um`), a horizontal swimmer (`|dir_z| ~ 0.014`) trapped near `z < 10 um` spreads across 88% of the `300x300 um` XY plane (escaping local 2D crowding arrest) without swimming vertically into washout, pushing the 10-seed Crypt mean (`8,416–9,047`) above Exposed (`7,408–8,036`).

### Hypothesis (requires verification after the motility fix)
1. Adding realistic 3D reorientation (isotropic tumble or directional perturbation around `-dir` / Berg-Brown ~68° tumble angle in `FixMotility::complete_run()`, plus fresh or perturbed daughter direction on division) should **eliminate the `|dir_z|` founder sweep**, **collapse between-seed CV** in both `Crypt` (from `~1.0` toward `~0.15–0.25`) and `Exposed` `s = 0.5` (from `~0.50` toward `~0.15–0.25`), and **eliminate the `Crypt > Exposed` high-`K` overshoot** so multi-seed `INV-A2` holds cleanly under Schema v2 / format 4 with modest seed counts (`n = 10–15`).
2. Whether `Crypt` still requires a secondary parameter adjustment (e.g., `c_site` or `theta_arrest` re-check) after fixing motility cannot be assumed in advance; a small post-fix CPU-Spot canary (`healthy` + `inflamed` × `s = 0.5, 4.0`, 10 seeds) must verify both CV collapse and `INV-A2` before launching Wave F2a.

---

## 3. Loader-Alignment Inventory Summary

Full audit in `experiments/wave_f2/local_verification/PATCHTABLE_V2_LOADER_ALIGNMENT_INVENTORY.md`. Four concrete contracts block loading an amended 96 h Wave F2a table today:
1. **O₂ negative-excursion hard gate (`!= 0` throws):** `src/layer2/patch_table_v2.cpp:798-803, 2426-2431`, `scripts/generate_patch_table_v2_campaign.py:953-964, 1206-1210`, `data/patch_table_v2_schema_v2.json:102, 807`.
2. **Adaptive escalation exact-equality constants (`0.21`, `15.0`, `14`, `15`):** `src/layer2/patch_table_v2.cpp:1376-1394`, `data/patch_table_v2_schema_v2.json:496-499`.
3. **`INV-A2` hard gate (`Exposed < Crypt` throws):** `src/layer2/patch_table_v2.cpp:2132-2155, 2680`. (No loader relaxation needed once the motility bug is fixed and multi-seed `INV-A2` passes.)
4. **Python generator/reducer 24 h pin & legacy retention:** `scripts/generate_patch_table_v2_campaign.py:113-116` (C++ loader already accepts `calibration_horizon_h >= 24.0`).

---

## 4. Recommended Path Forward & Implementation Plan (Next Scoped C++ PR)

### Recommended Path: Option (a) — Unconditional Motility Fix + Bundled `PatchTableV2` Loader Alignment (Preserves Schema v2 / Format 4)

1. **Fix both motility bugs unconditionally in `src/fixes/fix_motility.cpp` (no legacy `reverse_180` compatibility toggle):**
   - Fix `random_unit_direction()` (`src/fixes/fix_motility.cpp:20-26`) to draw area-uniform 3D unit vectors (`cos_phi = rng.uniform(-1.0, 1.0)`, `sin_phi = std::sqrt(std::max(0.0, 1.0 - cos_phi * cos_phi))`), removing the `±z` polar pile-up (`E[u_z^2] = 1/3` instead of `1/2`).
   - Apply true 3D reorientation / angular dispersion across all three lock-in points:
     1. end-of-run reorientation (`FixMotility::complete_run()`, `:247-250`);
     2. post-stop resumption (`advance_stopped_interval()`, `:101-110`);
     3. daughter-cell direction on division (`FixMetabolism` / division path).
   - Keep the immutable archival `release-v2.0.0-5cef4d36` container untouched for historical Wave F1/F4b provenance, and document the intentional motility bug-fix divergence cleanly.
   - Scope L0 verification for the new candidate around: determinism, checkpoint/restart parity, non-motile / default-off successor-flag non-interference, and updated motility unit tests — specifically auditing `tests/test_motility.cpp` (notably `test_biological_timestep_subcycling()` at `:78-117`, which currently asserts exact `+x` displacement after `stop_timer` expiry, and `test_aerotaxis_bias_toward_oxygen()` at `:251+`, which tests `-z` O₂ drift) plus adding isotropy (`E[u_z^2] ~ 1/3`) and `|dir_z|`-mixing tests.
2. **Bundle `src/layer2/patch_table_v2.cpp` (and Python builder/schema) loader alignment into the same scoped C++ PR:**
   - Align the hard-coded `max_negative_o2_excursions != 0` gate with the approved amended O₂ closure semantics (`final_o2_min > 0` and mass-closed) and relax the exact-equality `adaptive_escalation` metadata checks (`escalated_seeds_min >= 14`) per `PATCHTABLE_V2_LOADER_ALIGNMENT_INVENTORY.md`.
   - Rebuild, verify (clean git SHA + 100% receipt parity against the built image), and pin **one** clean candidate container image.
3. **Run an AWS CPU-Spot re-verification pass before Wave F2a sizing:**
   - Because restoring 3D tumbling will increase detached-swimmer vertical washout and eliminate the clonal single-founder sweep, re-verify `(c_site, theta_arrest)` L1 plateau behavior, multi-seed `INV-A2` (including `s = 0.5`), between-seed CV collapse, and the **equilibration horizon** (which may shorten substantially from 96 h) on `gutibm-cpu-spot` before committing Wave F2a sizing.
   - Retain Schema v2 / format 4 without needing a branch-aware Schema v3 or 175-seed brute-force sizing.

### Alternative (Not Recommended): Option (b) — Keep `19568a0d` Unchanged
Not viable without waiving `INV-A2` at `s = 0.5` (4/4 pairs inverted) AND spending ~10,000+ CPU-Spot arms (`n ~ 170–180` seeds/knot across 16–20 Crypt knots) just to average over an unphysical 1D-swimming founder artifact.
