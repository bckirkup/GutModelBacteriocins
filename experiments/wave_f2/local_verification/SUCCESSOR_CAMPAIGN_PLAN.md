# Campaign Plan: Wave F2 Successor Layer-1 Physics Verification (L0–L4) and Post-Gate Production Readiness

**Companion RFC:** `experiments/wave_f2/rfc/PATCHTABLE_V2_SUCCESSOR_PHYSICS_RFC.md`  
**Scope:** End-to-end verification campaign for the successor Layer-1 mechanism pair — 2D projected epithelial areal-occupancy / thin-slab crowding (`space_limited_growth.mode = "projected_2d"`) plus reversible inner-mucus / epithelial attachment-detachment with saturating binding sites (`mucosal_adhesion`) — replacing the rejected PR #636 mechanisms (`volume_3d` spherical probe and `mucosal_retention` unbounded inward drift).  
**Status:** Original 248-arm campaign executed in PR #648 and diagnosed in PR #649. The operative next stage is the researcher-approved **211-arm amended 96 h confirmation campaign** in Section 5. **Zero production Wave F2 manifest edits, ECR promotions, or production launches are authorized by this pre-registration.**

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

## 5. Researcher-Approved Amended 96 h Confirmation Campaign (Operative Pre-Registration)

This section pre-registers the fresh confirmation campaign approved on 2026-12-29 after the PR #649 diagnostic memo. It does not rewrite the historical record of the original 248-arm campaign above. It supersedes the original 24 h/fixed-seed/literal-negative-excursion gates only for this confirmation and future calibration.

### 5.1 Inputs carried forward without re-execution

- Execution SHA: `19568a0db9032d920e5901598af5d28ae7e4140f` (clean merged successor candidate).
- Selected plateau pair: `c_site = 1.0e13 sites/m³`, `theta_arrest = 0.030`.
- Candidate image: existing verified candidate image recorded in the PR #648 receipt; no rebuild, solver change, or C++ change.
- Provenance carried forward by reference: L0 exact-state regression, enabled restart/determinism, F4a GPU exact-state non-interference, and Phase-1 container receipt parity.
- Immutable archival image `release-v2.0.0-5cef4d36` remains untouched.

### 5.2 Amended gate semantics

1. **Horizon:** demographic arms simulate 96 h. Equilibrium stationarity uses the 86–92 h terminal window (the 92 h evaluation horizon). Completion through 96 h is mandatory; 90–96 h regression is non-gating robustness evidence.
2. **O₂ closure:** hard gates are final post-step oxygen-grid positivity, `delivery_infeasible == 0`, strict-zero `reaction_clip`, and unchanged all-species `max_clip_to_flux_ratio <= 1e-4`. Internal `negative_o2_excursions`, retry, reduction, and rationing metrics remain diagnostics, not independent hard gates. Oxygen is absent from the species table in the zero-oxygen anoxic controls, so the oxygen-specific positivity/delivery clauses are vacuous there; all-species clip/closure gates remain hard, a final nutrient-flux species table is required for every arm, and the oxygen-specific clauses apply whenever oxygen is present in the species table.
3. **Fixed-seed stationarity:** `|log-linear regression slope| <= 0.05 h⁻¹` over 86–92 h.
4. **Replicate-tier stationarity:** for a cell with `>= 10` matched seeds, the ensemble mean per-seed regression slope must have a Student-t 95% CI entirely inside `[-0.05, +0.05] h⁻¹`; all per-arm hard gates still apply.
5. **Paired stochastic INV-A2:** pass on the paired mean `K_micro` margin (`ExposedDistal - Crypt`) whose lower 95% CI bound is positive, while reporting per-seed pass rates and realization-level inversions.

### 5.3 Static replicate tier and arm inventory

The replicate tier is fixed **before** launch from PR #648 evidence and is not adaptively chosen from confirmation outcomes:

- eight Crypt primary cells whose PR #648 terminal-window mean population `N` was `< 100` cells (`anoxic`, `healthy`, `antibiotic`, and `inflamed` at supplies `0.25` and `0.5`); and
- the four marginal fixed-seed slope cells (`Crypt/healthy/s=0.5`, `ExposedDistal/healthy/s=1.0`, `ExposedDistal/inflamed/s=0.5`, `ExposedDistal/inflamed/s=1.0`).

The union is 11 primary cells. Each uses seeds `20262001` plus `20262201..20262209` (`10` matched seeds). All other breadth/midpoint cells use fixed seed `20262001`; L3 uses paired seeds `20262101..20262120`; F2b uses `20262501`; F2c smoke uses `20263001`.

| Batch ID | Contents | Arms |
|---|---|---:|
| `A96_B1_L2_REPLICATE` | 11 replicate-tier L2 primary cells × 10 seeds | 110 |
| `A96_B2_L2_REPLICATE_FIXED` | 49 non-replicate fixed-seed primary cells + 4 fixed-seed midpoints | 53 |
| `A96_B3_L3_L4` | 40 paired L3 canary arms + 6 F2b + 2 F2c | 48 |
| **Total** | Amended confirmation campaign | **211** |

All arrays are below the `150`-arm Batch submission cap. HDF5 summary cadence is hourly; the final oxygen grid is emitted at step `5760` (`t = 96 h`). F2b expects 96 hourly lean snapshots. No checkpoint prefix is needed for these short Spot arms.

### 5.4 Execution commands and output layout

Generate the pre-registered manifests only after this document, the RFC amendment, collector logic, and unit tests are committed:

```bash
python3 experiments/wave_f2/local_verification/amended_successor_verification.py \
  --mode generate-aws-manifest \
  --output-dir experiments/wave_f2/local_verification/amended96_confirmation_manifest
```

Submission uses `submit_successor_spot.py` against the unmodified verified candidate image on `gutibm-cpu-spot`, under a fresh run prefix disjoint from prior evidence, e.g. `s3://gutibm-outputs-994254241749/cycle8/wave_f2_successor_amended96/<run_id>/`. Collection uses `collect_successor_spot.py`, which emits schema `wave_f2_successor_amended_collection_v1` and evaluates exactly the gates above. GPU jobs are out of scope for this confirmation because F4a evidence is carried forward unchanged.

### 5.5 Stop conditions

- Stop before submission if the committed pre-registration, manifest hashes, or candidate-image receipt reference cannot be validated.
- Stop after collection and grade strictly against this section; do not relax gates post hoc.
- Open the amended verification readout PR unmerged. Production Wave F2a/F2b/F2c remains prohibited until separate researcher authorization after that PR is green and merge-approved.

---

## 6. Verification Release Verdict & Post-Gate Production Wave F2 Sequence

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
