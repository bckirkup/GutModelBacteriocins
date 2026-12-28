# Campaign Plan: Wave F2 Successor Layer-1 Physics Verification (L0–L4) and Post-Gate Production Readiness

**Companion RFC:** `experiments/wave_f2/rfc/PATCHTABLE_V2_SUCCESSOR_PHYSICS_RFC.md`  
**Scope:** End-to-end verification campaign for the successor Layer-1 mechanism pair — 2D projected epithelial areal-occupancy / thin-slab crowding (`space_limited_growth.mode = "projected_2d"`) plus reversible inner-mucus / epithelial attachment-detachment with saturating binding sites (`mucosal_adhesion`) — replacing the rejected PR #636 mechanisms (`volume_3d` spherical probe and `mucosal_retention` unbounded inward drift).  
**Status:** Ready for post-merge execution. **Zero AWS Batch submissions, zero ECR pushes, and zero production Wave F2 manifest edits are performed by the implementation PR.**

---

## 1. Preserved Invariants & Non-Interference Boundaries

Every stage below preserves the locked Cycle 8 contracts verbatim:

1. **Zero Wave F1 / Wave F4 Re-Execution:** All completed Wave F1 runs and the `CALIBRATED_POST_WAVE_F4` Wave F4b handoff (PR #645, `5297870bc06fe20d85836f1d2d7894d2e86874f1`) remain untouched. The archival execution container `release-v2.0.0-5cef4d36` (`sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`, git SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`) is **never overwritten or re-tagged**.
2. **Bit-for-Bit Default-Off Non-Interference:** When `mucosal_adhesion.enabled = false` and `space_limited_growth.enabled = false` (or keys absent), engine trajectories, `ConfigJson` serialization, MPI transfers, and HDF5 datasets/attributes remain bit-for-bit identical to `5cef4d36`.
3. **Locked `PatchTableV2` Contract:** Schema v2 / format 4 / `INTERFACES_V2`; 5 primary supply knots `{0.25, 0.5, 1.0, 2.0, 4.0}` and 4 held-out midpoints `{0.35, 0.71, 1.41, 2.83}`; 3 strata (`Crypt`, `ExposedProximal`, `ExposedDistal`) × 4 oxygen regimes (`anoxic`, `tissue_robin_healthy_dtn`, `tissue_robin_antibiotic_dtn`, `tissue_robin_inflamed_dtn`); canonical oxygen preset hash `7bfe901346d98657`; `yield_carbon = 3.18`; `acid_inhibition_enabled = false`; `grid_dx = 4.0e-6 m`; `bio_dt = 60 s`; PR #632 exposed-stratum `carbon_z_gradient = false` and A5 anoxic parity.
4. **Physical Fidelity Prohibitions:** No hard population cap, forced mortality, immigration, acid inhibition, per-stratum hidden coefficient overrides, or arbitrary nutrient-boundary rescaling.
5. **Container Provenance Policy:** Candidate containers are built from a clean merged git SHA, tagged separately from production (`candidate-wave-f2-successor-<short_sha>-<YYYYMMDD>`), and verified via **clean git SHA plus 100% receipt parity against the actual built container artifact** (no pre-dictated local tree SHA-256 hashes or hardcoded commit SHAs).

---

## 2. Campaign Architecture & Execution Phases

Rather than running reduced-sample local campaigns on a 2-vCPU sandbox (which required ~16 h for 96 arms in PR #641), this plan runs **Gate L0** in CI/local verification and shunts the full **248-arm L1–L4 verification campaign** to routine low-cost **AWS Batch CPU-Spot** (`c6i`/`c7i` Spot, 2 vCPUs / 4 GB RAM per arm, wall-clock ~15–25 min per batch with full parallelism).

```mermaid
flowchart LR
    P0["Phase 0: PR Merge & Gate L0<br/>CI (10 jobs + SonarQube) +<br/>Exact-State Regression vs 5cef4d36 +<br/>F4a GPU Fixture"] --> P1["Phase 1: Candidate ECR Build<br/>Clean git SHA + 100% receipt parity<br/>(Archival 5cef4d36 untouched)"]
    P1 --> B1["Phase 2 / Batch B1: Gate L1<br/>72 arms (3x3 grid x 8 extreme cells)<br/>AWS CPU-Spot + t=24h carbon grid"]
    B1 --> G1{"L1 Selection &<br/>Plateau Gate<br/>(>=3 pairs, >=1 adj)"}
    G1 -- "FAIL" --> HALT["NO-GO Halt +<br/>Commit carbon diagnostic"]
    G1 -- "PASS: winning (c_site, theta_arrest)" --> B2["Phase 3 / Batch B2: Gates L2 + L2a<br/>128 arms (60 primary + 4 mid + 64 OFAT)<br/>AWS CPU-Spot"]
    G1 -- "PASS: winning (c_site, theta_arrest)" --> B3["Phase 3 / Batch B3: Gates L3 + L4<br/>48 arms (40 dual-stratum canary + 8 F2b/F2c)<br/>AWS CPU-Spot"]
    B2 --> G2{"L2 + L2a + L3 + L4<br/>Verification Release Gate"}
    B3 --> G2
    G2 -- "FAIL" --> HALT2["NO-GO Halt +<br/>Full Diagnostic Readout PR"]
    G2 -- "PASS" --> APP["Researcher Sign-Off Gate:<br/>Production ECR Promotion &<br/>Wave F2a/F2b/F2c Launch"]
%% caption: Figure 1: End-to-end execution DAG for Wave F2 successor-physics verification (L0–L4) and post-gate Wave F2 production readiness.
```

---

## 3. Detailed Phase Breakdown & Quantitative Gates

### Phase 0 — Gate L0: Build, Unit/MPI/Sanitizer Parity, and Exact-State Non-Interference

Executed across GitHub Actions CI on the implementation PR plus pre-ECR exact-state verification on a CUDA-capable host:

| Verification Check | Venue | Pass Criterion |
|---|---|---|
| Serial (`-Wall -Wextra`) & Release Unit CTest | GitHub Actions CI | Zero warnings in modified files; 100% CTest pass including `test_agent_transfer` (V2/V3/V4), `test_space_retention` (parser, `projected_2d`, `mucosal_adhesion`, `F2b` inheritance), and `test_mpi_four_rank` (cross-rank `projected_2d` + `MPI_Allreduce` site saturation) |
| CUDA / GPU Build & GPU Parity | GitHub Actions CI | Clean CUDA compilation; GPU parity tests pass; `gpu.enabled=true` + `mucosal_adhesion`/`space_limited_growth` fails closed |
| OpenMP Parity, ASan+UBSan, TSan, Integration | GitHub Actions CI | 100% green across all sanitizer, OpenMP, and integration suites |
| Python Ruff (`ruff==0.16.0`) & Pytest | GitHub Actions CI | Zero lint issues; 100% `python/tests/` pass including successor schema, mutual-exclusion, dead-key, and 248-arm manifest tests |
| SonarQube Cloud Quality Gate | SonarQube Cloud | Quality Gate **PASSED** (`0` new bugs/vulnerabilities/security hotspots, low cognitive complexity) |
| Disabled Exact-State Regression vs `5cef4d36` | Local / Staging Host (`exact_state_regression.py`) | Bit-for-bit identical canonical state digest, event counters, and raw chemical grids across F1a Track D Robin B12 (`np=1`), F1b/F1c (`np=4`), F2a default-off (`np=1`), F2b default-off (`np=1`), F2c pure-tabulated (`rc=0` clean; `rc=2` on explicit-false `mucosal_adhesion`/`mucosal_retention`/`space_limited_growth`), and **F4a GPU fixture (never waived prior to ECR promotion)** |
| Enabled Restart & Determinism (`run_l0_enabled_restart.py --physics successor`) | Local / Staging Host | Bit-for-bit repeat-run determinism, `np=1 == np=4` MPI parity, and checkpoint/restart exact parity at `c_site = 1.35e13`, `theta_arrest = 0.045`, `mode = "projected_2d"` |

### Phase 1 — Candidate Container Build & Receipt Parity

1. Build candidate image from the clean merged `main` commit SHA (recording exact `git rev-parse HEAD` and `git status --porcelain == ""` inside the build receipt).
2. Tag exclusively under candidate namespace (e.g. `candidate-wave-f2-successor-<short_sha>-<YYYYMMDD>`), never modifying `release-v2.0.0-5cef4d36`.
3. Verify **100% receipt parity** against the built container artifact (binary SHA-256, compiled feature flags, embedded git SHA, and container image digest recorded in the verification receipt).

### Phase 2 — Batch `B1_L1_grid`: Primary `3 × 3` Factorial Screen (`72` Arms)

- **Manifest generator:** `python3 experiments/wave_f2/local_verification/run_successor_verification.py --mode generate-aws-manifest --stage L1 --output-dir <dir>`
- **Parameter grid (2 free parameters only):**
  - `mucosal_adhesion.site_density_per_m3` (`c_site`) $\in \{1.00 \times 10^{13},\ 1.35 \times 10^{13},\ 1.70 \times 10^{13}\}\ \text{sites/m}^3$
  - `space_limited_growth.arrest_areal_fraction` ($\theta_{\text{arrest}}$) $\in \{0.030,\ 0.045,\ 0.060\}$
- **Fixed central priors:** `k_on_per_s = 1.6667e-3 s⁻¹` (`6.0 h⁻¹`), `k_off_per_s = 2.7778e-5 s⁻¹` (`0.10 h⁻¹`), `binding_zone_mode = "inner_mucus"` (resolving to `30 µm` Crypt / `100 µm` Exposed), `mode = "projected_2d"`, `probe_radius_m = 8.0e-6 m`, `slab_height_m = 0.0 m`.
- **Condition matrix:** `9` pairs × `2` extreme strata (`Crypt`, `ExposedDistal`) × `2` extreme oxygen regimes (`anoxic`, `tissue_robin_healthy_dtn`) × `2` extreme supplies (`s = 0.25`, `s = 4.0`) = **`72` arms** (seed `20262001`, 24 h, `bio_dt = 60 s`).
- **Mandatory carbon-field diagnostic:** All `18` L1 arms at `s = 4.0 / anoxic` write the `t = 24 h` (step `1440`) 3D `carbon` chemical grid (`hdf5.schedule.grid = 1440`, `hdf5.schedule.grid_species = ["carbon"]`) to distinguish mucosal carbon-diffusion saturation from geometric crowding if `ExposedDistal` plateaus early.
- **Per-cell Go/No-Go criteria (RFC §6.3):**
  - `horizon_reached == true` (`t = 24 h`)
  - `final N >= 20` and terminal-window (`18–24 h`) mean `N >= 20`
  - Stationarity: `|d ln N / dt| <= 0.05 h⁻¹` over `18–24 h`
  - Physical packing bound: `K_micro < 65,000 cells/mm²`
  - Finite non-negative `mu_gross` and `shed_rate`
  - `cumulative_immigrations == 0`, `negative_o2_excursions == 0`, `max_clip_to_flux_ratio <= 1e-4`
- **Pair & Plateau Selection Gate:**
  - A `(c_site, theta_arrest)` pair passes iff all `8/8` cells pass **and** `INV-A2` (`ExposedDistal >= Crypt`) holds at all `4/4` matched `(oxygen, supply)` contexts.
  - **Plateau gate:** At least **`3` passing pairs** with at least **`1` edge-adjacent passing pair** around the selected center.
  - **Selection rule:** Prefer the central pair `(1.35e13, 0.045)` if passing with an edge-adjacent passing neighbor; otherwise pick the passing pair with maximal passing-neighbor count (tie-broken by minimum `max |d ln N / dt|`, then largest `INV-A2` margin).
  - **Failure action:** Immediate **NO-GO**; commit L1 ledger + z-resolved `s = 4.0 / anoxic` carbon diagnostic readout without launching `B2` or `B3`.

### Phase 3 — Batches `B2_L2_L2a` (`128` Arms) and `B3_L3_L4` (`48` Arms)

Launched concurrently on AWS CPU-Spot **only after `B1_L1_grid` passes** and sets the selected `(c_site*, theta_arrest*)`:

- **Manifest generator:**
  `python3 experiments/wave_f2/local_verification/run_successor_verification.py --mode generate-aws-manifest --stage L2,L2a,L3,L4 --c-site <c_site*> --theta-arrest <theta_arrest*> --output-dir <dir>`

| Batch ID | Stage | Arm Count | Exact Scope & Seeds | Pass Gate |
|---|---|---:|---|---|
| `B2_L2_L2a` | **L2 Primary Breadth** | `60` | `3` strata × `4` oxygen regimes × `5` primary knots `{0.25, 0.5, 1.0, 2.0, 4.0}`, seed `20262001`, 24 h | `60/60` per-cell passes; `40/40` `INV-A2` (`ExposedProximal >= Crypt` and `ExposedDistal >= Crypt` across all `4 × 5 = 20` contexts); report `K(s=4)/K(s=0.25)` |
| `B2_L2_L2a` | **L2 Midpoints** | `4` | `ExposedProximal / tissue_robin_healthy_dtn` at `{0.35, 0.71, 1.41, 2.83}`, seed `20262001`, 24 h | `4/4` per-cell passes; smooth monotone bracketing |
| `B2_L2_L2a` | **L2a OFAT Sensitivity Tails** | `64` | `8` noncentral parameter tails (`k_on ∈ {3, 12} h⁻¹`, `k_off ∈ {0.05, 0.20} h⁻¹`, `R_2D ∈ {5, 10} µm`, `slab_height_m ∈ {10, 30} µm`) × `8` extreme cells, seed `20262001`, 24 h | Report complete pass/fail matrix; cliff-like instability or single-point fragility triggers NO-GO |
| `B3_L3_L4` | **L3 Dual-Stratum Stochastic Canary** | `40` | `ExposedDistal` (`20` arms) + `Crypt` (`20` arms) at `anoxic / s = 0.25`, paired disjoint seeds `20262101..20262120`, 24 h | `40/40` `horizon_reached`, `final N >= 20`, terminal mean `>= 20`, `|d ln N / dt| <= 0.05 h⁻¹`, `K_micro < 65,000 cells/mm²`; report empirical `CV`, `CI95` half-width, min trough, and paired `ExposedDistal >= Crypt` rate |
| `B3_L3_L4` | **L4 F2b Cross-Layer Smoke** | `6` | All `6` production `F2b_spat_microscopy` conditions at seed `20262501`, 24 h | `6/6` `horizon_reached`, hourly lean snapshots complete, CPU-only, `live_physics_mode = "inherit"` with exact inherited `space_limited_growth` + `mucosal_adhesion` and stratum-resolved `effective_binding_zone_depth_m` (`30 µm` Crypt / `100 µm` Exposed) in live-patch provenance, zero live-patch extinction or packing collapse |
| `B3_L3_L4` | **L4 F2c Tabulated Smoke & Rejection** | `2` | `1` clean `cole2_producer` tabulated smoke (`rc = 0`) + `1` explicit-false dead-key rejection (`mucosal_adhesion`, `mucosal_retention`, `space_limited_growth` -> `rc = 2`) | Clean smoke passes; dead-key rejection exits `rc = 2` naming all 3 rejected key families |

**Batch Sizing Check:** `B1_L1_grid = 72`, `B2_L2_L2a = 128`, `B3_L3_L4 = 48` — total **`248` arms**, with every AWS Batch array job strictly `<= 150` arms (`MAX_ARMS_PER_SUB_WAVE = 150`).

---

## 4. AWS Batch Compute Profile & Resource Envelope

| Parameter | Verification Campaign (`B1`–`B3`) | Rationale |
|---|---|---|
| Compute queue | AWS Batch CPU-Spot (`c6i` / `c7i` family) | Layer-1 + F2b/F2c arms are CPU-only (`gpu.enabled = false`); CPU-Spot eliminates local 2-vCPU serialization while remaining routine low-cost |
| Per-arm allocation | `2 vCPUs`, `4 GB RAM`, `timeout = 3600 s`, `OMP_NUM_THREADS=1`, `MPI np=1` | Matches production `F2a` single-rank execution and avoids memory pressure on `t = 24 h` grid dumps |
| Array submission cap | `<= 150` arms per Batch array submission | Enforced directly by manifest partitioning (`72`, `128`, `48`) |
| Retry policy | Automatic Spot interruption retry (`attempts = 3`, exit on `rc = 2` non-retryable except `L4_f2c_dead_key_rejection` which explicitly expects `rc = 2`) | Prevents spurious Spot preemption failures without masking deterministic config errors |
| Expected wall clock | ~15–25 min for `B1` (`72` parallel arms); ~20–35 min for `B2 + B3` (`176` parallel arms) | Total verification turnaround < 1.5 h end-to-end vs > 40 h on a 2-vCPU VM |
| S3 artifact layout | `s3://<bucket>/cycle8/wave_f2_successor_verify/<run_id>/<batch_id>/<arm_id>/` | Stores `summary.h5`, `config.json`, `stdout.log`, `stderr.log`, and `arm_receipt.json` per arm; zero overlap with Wave F1/F4 or production Wave F2 S3 prefixes |

---

## 5. Verification Release Verdict & Post-Gate Production Wave F2 Sequence

Only after **all** of the following pass and are committed in a dedicated verification readout PR may the researcher authorize promoting the candidate image and updating production Wave F2 manifests:

1. **Gate L0** passes 100% (including CUDA build + `F4a` GPU exact-state fixture vs `5cef4d36`).
2. **Gate L1** passes the `>= 3` pair / `>= 1` edge-adjacent plateau gate and records the `s = 4.0 / anoxic` z-resolved carbon diagnostic.
3. **Gates L2, L2a, L3, and L4** pass with zero `INV-A2` violations (`40/40` L2), `40/40` L3 canary survival/stationarity, clean `F2b` live inheritance across all 3 strata, and `rc = 2` `F2c` dead-key enforcement.
4. **100% container receipt parity** is verified against the built candidate image.

### Post-Approval Production Wave F2 Sequence (Separate Explicit Approval Required)

Once approved, production Wave F2 executes in strict sequential order under unchanged RFC §7 statistical criteria:

1. **Production Manifest Update PR:** Pin the selected `(c_site*, theta_arrest*)` + central priors into `experiments/wave_f2/configs.py` and regenerate Wave F2 production manifests (`validate_successor_physics_config` enforced on `F2a`/`F2b`; `validate_f2c_pure_tabulated_config` enforced on `F2c`).
2. **Wave F2a (`PatchTableV2` Calibration — `730` base arms across 5 sub-waves `<= 150` arms each on AWS CPU-Spot):**
   - `F2a_knots_anoxic` (`150` arms), `F2a_knots_healthy_dtn` (`150` arms), `F2a_knots_antibiotic_dtn` (`150` arms), `F2a_knots_inflamed_dtn` (`150` arms) = `600` primary knot arms (`3 strata × 4 oxygen regimes × 5 knots × n = 10` seeds), plus `F2a_knots_val_colicin` (`130` arms covering held-out midpoints and colicin-kernel calibration).
   - Deterministic adaptive escalation from empirical knot `CV`: `CV <= 0.21` -> `+0` seeds; `0.21 < CV <= 0.24` -> `+4` seeds (`n = 14`); `CV > 0.24` -> `+5` seeds (`n = 15`).
   - Hard assembly gate (`patch_table_gate.py`): `CI95` relative half-width `<= 15%`, held-out midpoint interpolation error `<= 15%` (`K_micro` and `mu_gross`), `INV-A2` enforced, canonical oxygen hash `7bfe901346d98657`, `wave_f0_signed_pass = true`, `0%` negative O₂ excursions, `clip/flux <= 1e-4`, `0% population_stop`.
3. **Wave F2b (`F2b_spat_microscopy` — `60` CPU-only arms):** `6` conditions × `10` seeds using `live_physics_mode = "inherit"` matching the exact calibrated F2a coefficients and stratum-resolved `effective_binding_zone_depth_m` (`30 µm` Crypt / `100 µm` Exposed).
4. **Wave F2c (`F2c_b4_v2_paired` — `40` CPU-only arms):** `20` paired seeds × `2` treatments (`cole2_producer`, `kill_null`) consuming only the validated `PatchTableV2` artifact with zero Layer-1 keys (`rc = 2` fail-closed verified).
