# ADV-047 Forensic Audit: Wave F2b & F2c Seed-Collision & Bit-Identical Trajectory Diagnosis

**Status:** Root causes proven via C++ source inspection and exact PRNG replay; **no C++ PRNG bug exists** (`src/layer2/segment*.cpp` intentionally unmodified). Fail-closed pairwise trajectory-uniqueness guard (`min_{i<j} |x_i - x_j| > 1e-12`) added to `experiments/wave_f2/evaluators.py`.

## Executive Verdict

Neither the `1–2 ULP` near-collision in `F2c B4 v2` nor the bit-identical trajectories in `F2b` R2 stem from a seed-hashing or PRNG collision in `src/layer2/segment.cpp`. The C++ `splitmix64` + `std::mt19937_64` seed mixer produces distinct, independent streams for every seed (`20263001..20263020` and `20262501..20262510`). All three observed anomalies arise from **structural and configurational degeneracies** in discrete `t = 0` patch-state initialization:

| Finding | Production Artifact | Observed Discrepancy | Proven Root Cause | C++ PRNG Bug? |
| --- | --- | --- | --- | --- |
| **(a)** `F2c B4 v2` seeds `20263009` vs `20263016` | `production_20261231/f2c_r2_b4v2_readout.json` | `|Δf_c_prod| = 2.775558e-17` (1 ULP), `|Δf_c_null| = 5.551115e-17` (2 ULPs), `|Δ(delta_f_c)| = 8.326673e-17` | Exact multinomial birthday-paradox draw of identical `(crypt_seeded=4, crypt_empty=5, prox=46, dist=45)` counts on `100` deterministic pure-tabulated patches; Pass-2 sums identical patch multisets in different index orders | **No** |
| **(b1)** `F2b` R2 `spat03_lattice_local_seeded` vs `spat03_lattice_well_mixed_null` | `production_20261231/f2b_r2_spat_readout.json` | `10/10` paired seeds bit-identical across all 9 metrics (`occupancy = 1.0`, `morans_i = 0.0`) | R2 pinned `initial_patch_fraction = 1.0` (saturating occupancy to `1.0` and binary Moran's I to `0.0` at `t = 0`), while the 4 live audit patches are decoupled from `lattice_p_local` (`0.80` vs `0.0`) | **No** |
| **(b2)** `F2b` R2 `healthy_proximal` vs `healthy_distal` seed `20262504` | `production_20261231/f2b_r2_spat_readout.json` | `1/10` seed (`20262504`) bit-identical across all 9 metrics (`n_agents = 53`, `spat08_gt_outer_inner_ratio = 7.63636363636364`, `spat09_sterile_inner_mucus_depth_um = 3.477771043777466`) | On the `6×6` (`36`-patch) lattice (`p_crypt = 0.10`), seed `20262504` uniquely drew `n_crypt_total = 0` (`P = 0.9^36 = 2.25%`); `inner_penetration` (`0.40` vs `0.05`) enters exclusively via `patch_access_weight(PatchType::Crypt)` (`src/layer2/segment.cpp:310-321`) | **No** |

---

## Detailed Code-Line Forensics

### (a) `F2c B4 v2`: `1–2 ULP` Collision Between Seeds `20263009` and `20263016`

Observed values in `experiments/wave_f2/production_20261231/f2c_r2_b4v2_readout.json`:

- Seed `20263009`: `f_c_producer = 0.1733576499046535`, `f_c_kill_null = 0.17221624923803122`, `delta_f_c = 0.001141400666622272`.
- Seed `20263016`: `f_c_producer = 0.17335764990465347`, `f_c_kill_null = 0.17221624923803128`, `delta_f_c = 0.0011414006666221888`.
- Absolute differences: `|Δf_c_prod| = 2.775558e-17` (`1 ULP` near `0.173`), `|Δf_c_null| = 5.551115e-17` (`2 ULPs` near `0.172`), `|Δ(delta_f_c)| = 8.326673e-17`.
- Next-closest pair among all `C(20, 2) = 190` pairs: seeds `20263002` vs `20263008` with `|Δf_c_prod| = 6.310439e-4`, `|Δf_c_null| = 6.301403e-4`, `|Δ(delta_f_c)| = 9.036680e-7`.

**Mechanism:**
1. `F2c B4 v2` runs pure-tabulated Layer-2 (`genotype_aware_tabulated = true`, `n_patches = 100`, `lattice_enabled = false`, zero live audit patches; `experiments/wave_f2/configs.py:1282-1323`).
2. At initialization (`src/layer2/segment.cpp:581-600`, `693-745`), the PRNG assigns each of the `100` patches a `PatchType` (`Crypt` 10%, `ExposedProximal` 45%, `ExposedDistal` 45%) and an initial seeded status gated by `patch_access_weight(type)` (`inner_penetration = 0.40` for `Crypt`, `outer_retention = 0.50` for exposed strata).
3. Once initialized, every step of `MucusSegment::step_genotype_tabulated()` (`src/layer2/segment_lattice.cpp:1121-1208`) evaluates `evaluate_patch_step()` (`src/layer2/segment_lattice.cpp:311-411`) **deterministically** from the patch's current continuous strain counts and `PatchTableV2` entry. With `lattice_enabled = false`, patches interact solely via the global pool sum in Pass-2 (`src/layer2/segment_lattice.cpp:1171-1196`), which is permutation-invariant over patch indices up to IEEE-754 floating-point addition ordering.
4. Exact C++ PRNG replay across `20263001..20263020` confirms that seeds `20263009` and `20263016` draw distinct spatial layouts of the 100 patches, but happen to realize the **exact same 4-class multinomial count tuple** `(crypt_seeded=4, crypt_empty=5, prox=46, dist=45)` — the unique count collision among all 190 pairs. Summing those 100 identical patch trajectories in two different index orders (`0..99`) yields final `f_c` values differing solely by `1–2 ULPs` (`2.78e-17` / `5.55e-17`).

**Statistical implication:** Because pure-tabulated `F2c` stochasticity resides exclusively in the discrete `t = 0` multinomial draw across `100` patches, occasional count-tuple collisions occur at birthday-paradox rates (~0.5% per pair; ~1 expected collision in 190 pairs). Downstream evaluators must detect and fail closed on trajectory collisions (`|x_i - x_j| <= 1e-12`) rather than silently treating duplicate realizations as independent observations.

---

### (b1) `F2b` R2: `10/10` Bit-Identical `spat03_lattice_local_seeded` vs `spat03_lattice_well_mixed_null`

Observed in `experiments/wave_f2/production_20261231/f2b_r2_spat_readout.json`: all `10/10` seeds (`20262501..20262510`) have bit-identical outputs across all 9 metrics between `spat03_lattice_local_seeded` (`lattice_p_local = 0.80`) and `spat03_lattice_well_mixed_null` (`lattice_p_local = 0.0`), with `spat03_lattice_occupancy_frac = 1.0` and `spat03_morans_i = 0.0` for every arm.

**Mechanism:**
1. The R2 production run pinned `initial_patch_fraction = 1.0` on the `10×10` lattice, initializing all 100 patches as occupied at `t = 0`.
2. Binary lattice occupancy Moran's I is mathematically degenerate (`0.0`) whenever occupancy saturates at `1.0`, so `lattice_p_local` cannot alter binary occupancy or Moran's I.
3. The 4 live audit slots (`layer2.audit.patch_indices`) evolve via their own Layer-1 QSSA micro-simulations seeded independently of `lattice_p_local`, producing identical agent snapshots for both arms at each seed.
4. **Remediation status:** Already fixed in `experiments/wave_f2/configs.py:154,168` (`initial_patch_fraction = 0.05` for both `spat03` conditions), verified in `production_20261231/f2b_spat03_readout.json` where `spat03_lattice_local_seeded` and `spat03_lattice_well_mixed_null` diverge cleanly.

---

### (b2) `F2b` R2: Bit-Identical `healthy_proximal` vs `healthy_distal` on Seed `20262504`

Observed in `experiments/wave_f2/production_20261231/f2b_r2_spat_readout.json`: seed `20262504` is bit-identical across all 9 metrics (`n_agents = 53`, `spat08_gt_outer_inner_ratio = 7.63636363636364`, `spat08_gt_log2fc = 2.932885804141464`, `spat08_optical_superficial_to_deep_ratio = 6.034087455940243`, `spat08_optical_outer_vs_inner_log2fc = 2.593135606550398`, `spat09_sterile_inner_mucus_depth_um = 3.477771043777466`, `spat09_frac_outside_inner_50um = 0.8490566037735849`, `spat03_lattice_occupancy_frac = 1.0`, `spat03_morans_i = 0.0`), while the other 9 seeds (`20262501..20262503`, `20262505..20262510`) all differ.

**Mechanism:**
1. Comparing the condition definitions (`experiments/wave_f2/configs.py:85-110`), `spat08_09_healthy_proximal` and `spat08_09_healthy_distal` share identical `oxygen_regime = "tissue_robin_healthy_dtn"`, `outer_retention = 0.50`, `lattice_nx = 6`, `lattice_ny = 6` (`36` patches), `lattice_p_local = 0.80`, and `patch_depth_m = 150e-6`. They differ **solely** in `inner_penetration` (`0.40` vs `0.05`).
2. In `src/layer2/segment.cpp:310-321`, `inner_penetration` enters exclusively through `patch_access_weight(PatchType::Crypt)`; exposed patches (`ExposedProximal`, `ExposedDistal`) depend only on `outer_retention`.
3. On a `36`-patch lattice with `10%` Crypt patch probability, the exact probability of drawing zero Crypt patches is `(1 - 0.10)^36 = 0.02253` (`2.25%`, or `~0.225` expected seeds per 10-seed sweep). Exact C++ PRNG replay confirms seed `20262504` uniquely drew `n_crypt_total = 0`, rendering `inner_penetration` dead code on that realization so both conditions executed identical operations and identical PRNG draws.

---

## Implemented Remediation

1. **No C++ PRNG modification:** `src/layer2/segment*.cpp` is proven bug-free and left unmodified.
2. **Fail-closed pairwise trajectory-uniqueness check in `experiments/wave_f2/evaluators.py`:**
   - Added `check_pairwise_trajectory_uniqueness()` enforcing `min_{i<j} |x_i - x_j| > 1e-12` (`PAIRWISE_TRAJECTORY_UNIQUENESS_TOL = 1e-12`) across distinct seeds.
   - Wired fail-closed (`require_pairwise_uniqueness=True` by default) into:
     - `evaluate_f2c_b4_v2()`: checks `f_c_producer`, `f_c_kill_null`, and `delta_f_c` across all distinct seed pairs (flags `20263009` vs `20263016` immediately).
     - `evaluate_f2b_spat_microscopy()`: checks both within-condition distinct-seed uniqueness (`L_inf > 1e-12` over continuous spatial metrics) and cross-condition same-seed non-identity (flags both R2 `spat03_local` vs `spat03_null` `10/10` and `healthy_proximal` vs `healthy_distal` seed `20262504`).
