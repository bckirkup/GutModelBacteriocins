# GutIBM Stage 0 Foundation Patch Blueprint (Reconciled for `origin/main @ 73657eec`)

- **Repository Anchor:** `bckirkup/GutModelBacteriocins`, `origin/main @ 73657eec` (code baseline audited at `0438578954f57635a9114c5a4aed2d29a38934a7`; `0438578..73657eec` is documentation-only PR #591).
- **Binding Contracts in Repo:**
  - `docs/contracts/INTERFACES_V2.md`
  - `data/patch_table_v2_schema_v2.json`
  - `python/verification/o2_radiation_bvp_verification.py`
  - `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md`
  - `docs/stage0/WAVE_F0_VERIFICATION_PROTOCOL.md`
- **Advisory Board Cycle 5 Gates Addressed:** `ADV-001`, `ADV-004`, `ADV-005`, `ADV-022`, `ADV-031`, `ADV-032`, `ADV-038`, `ADV-040`, `ADV-041`.
- **Execution Topology:** Ship as **four bounded sequential PRs** (`PR-S0-1` -> `PR-S0-2` -> `PR-S0-3` -> `PR-S0-4`) during **Phase 0A (zero AWS spend, local CPU + CI validation)**, followed by **Phase 0B (paired same-SHA image build & `Wave F0` verification)**.

---

## 1. Module & PR Merge Sequence

| PR ID | Scope | Cycle 5 Gates | Primary Files Touched |
| :--- | :--- | :--- | :--- |
| **`PR-S0-1`** | Fail-closed ECR archival-tag launch guard + pre-push tag-collision check + unit tests + repository mutability design | `ADV-022`, `ADV-032` | `python/gut_ibm_tools/ecr_guard.py` (new), `deploy/aws/01_push_image.sh`, `deploy/aws/09_ecr_retention.sh`, `experiments/prophage_biocontainment/{validate_core_v2_prelaunch.py,submit_canary.py,submit_core_factorial.py}`, `experiments/adv013_host_colicin_selection/submit_cpu_spot.py`, `experiments/layer2_48h_sweep/submit_cpu_spot.py`, `python/tests/test_prophage_submit.py` |
| **`PR-S0-2`** | Matched uniform-sink DtN oxygen outflow presets, `oxygen.luminal_dtn_auto`, 2nd-order face-extrapolated Robin option, `PatchTableV2` hash update, O₂ parity & invariance tests, explicit GPU fallback verification-bridge disclosure | `ADV-031`, `ADV-040`, `ADV-005` | `src/io/oxygen_presets.h`, `src/io/input_parser.cpp`, `src/core/simulation.cpp`, `src/fields/chemical_field.{h,cpp}`, `src/layer2/layer2_config.h`, `data/patch_table_v2_schema.json`, `tests/test_layer1_o2_positivity.cpp` |
| **`PR-S0-3`** | Shared `FixReceptor` competitive occupancy helper, dimensionally homogeneous `FixProphage` & `FixBacteriocin` nuclease hazards, post-gate `dt`-weighted SOS/prophage telemetry, CUDA `prophage_kernel.cu` parity, new unit + GPU tests + `.github/workflows/ci.yml` GPU target registration | `ADV-001`, `ADV-038`, `ADV-005` | `src/fixes/fix_receptor.{h,cpp}`, `src/fixes/fix_prophage.{h,cpp}`, `src/fixes/fix_bacteriocin.{h,cpp}`, `src/core/step_events.h`, `src/io/hdf5_writer.cpp`, `src/gpu/prophage_kernel.cu`, `experiments/prophage_biocontainment/analyze_core_v2_partial188.py`, `tests/test_fix_prophage_btub_shielding.cpp` (new), `tests/CMakeLists.txt`, `.github/workflows/ci.yml` |
| **`PR-S0-4`** | Exact coupled implicit second-order siderophore chelation + implicit diagonal linear uptake & virion decay (exactness/conservation hygiene) + fail-closed all-species closure gate with exact `scale_s` definition | `ADV-004`, `ADV-041` | `src/fixes/fix_metabolism.cpp`, `src/fixes/fix_prophage.cpp`, `src/fields/chemical_field.{h,cpp}`, `src/core/simulation.cpp`, `experiments/campaign_numerics.py`, `experiments/prophage_biocontainment/{collect_canary.py,collect_core_factorial.py}`, `tests/test_siderophore_depletion.cpp` |

---

## 2. `PR-S0-1`: Fail-Closed ECR Archival-Tag Launch Guard & Tag Immutability Design (`ADV-022`, `ADV-032`)

### 2.1 Background & Lifecycle Reality
Both historical Core v2 launch and human-vivo canary digests recorded in committed handoffs are already absent from ECR because `deploy/aws/policies/ecr-lifecycle-gutibm.json` expires untagged images after `1 day` (Rule 10) and `gputest-*` images beyond count `3` (Rule 20). Pushing a fresh `:cuda` tag untags the previous digest, triggering deletion mid-campaign (`Issue #589`).

**Important Distinction (Lifecycle-Exempt vs. Cryptographically Immutable):**
Naming a tag `campaign-*` or `release-*` makes it **lifecycle-exempt** under `ecr-lifecycle-gutibm.json`, but **does not make it immutable** unless repository-level ECR tag immutability is configured. Without mutability enforcement, pushing the same `campaign-*` tag twice overwrites and untags the first digest.

### 2.2 Mandatory Application-Layer Controls (`PR-S0-1`, No AWS Admin Required to Merge)
1. **Create `python/gut_ibm_tools/ecr_guard.py`** exposing `verify_archival_ecr_image(ecr, image: str) -> dict`:
   - Enforce canonical digest-only ECR image URI regex:
     `^[0-9]{12}\.dkr\.ecr\.[a-z0-9-]+\.amazonaws\.com/[a-z0-9._/-]+@sha256:[0-9a-f]{64}$`
   - Reject any tag-qualified or mutable reference (`:cuda`, `:cpu`, `:latest`, `:main`, `:dev`).
   - Query live ECR via `ecr.describe_images(repositoryName=repository, imageIds=[{"imageDigest": digest}])`.
   - Fail closed (`raise ValueError(...)`) if:
     - `imageDetails` length != `1`, OR
     - `imageTags` is empty (`untagged` — subject to Rule 10 1-day expiry), OR
     - none of `imageTags` matches the permanent archival regex:
       `^(?:campaign-[a-z0-9][a-z0-9._-]{1,48}-[0-9a-f]{8}-[0-9]{8}|release-v[0-9]+\.[0-9]+\.[0-9]+-[0-9a-f]{8})$`
   - Return `{"image": image, "repository": repository, "digest": digest, "all_tags": tags, "archival_tags": archival_tags}`.
2. **Wire `verify_archival_ecr_image` into all 5 actual repository launch/prelaunch scripts:**
   - `experiments/prophage_biocontainment/validate_core_v2_prelaunch.py`: add `--image` (mandatory unless `--skip-aws`), call `verify_archival_ecr_image`, serialize `archival_tags`, append exceptions to `errors` (`valid = False`).
   - `experiments/prophage_biocontainment/submit_canary.py` (`verify_image_revision()`): call `verify_archival_ecr_image` before `ensure_job_definition()` and record `archival_tags`.
   - `experiments/prophage_biocontainment/submit_core_factorial.py`: inherit via `submit_canary.verify_image_revision()` and re-validate on resume in `validate_existing_execution_settings()`.
   - `experiments/adv013_host_colicin_selection/submit_cpu_spot.py` (`verify_image()`): call `verify_archival_ecr_image` and remove any mutable-tag fallback.
   - `experiments/layer2_48h_sweep/submit_cpu_spot.py`: call `verify_archival_ecr_image` and remove any mutable-tag fallback.
3. **Add client-side overwrite guard to `deploy/aws/01_push_image.sh` (or an archival push helper mode `ARCHIVAL_TAG=...`):**
   - When pushing any `campaign-*` or `release-*` tag, first check `aws ecr describe-images --repository-name gutibm --image-ids imageTag="${TAG}"`; if the tag already exists in ECR, **abort non-zero** rather than overwriting and untagging a live archival digest.
4. **Unit tests (`python/tests/test_prophage_submit.py`):**
   - Mock `ecr.describe_images` and assert hard rejection of `:cuda`, `:latest`, `gputest-123`, `[]` (untagged), and `["cuda", "gputest-20261219"]`, and clean acceptance of `["campaign-wavef0-73657eec-20261219"]` and `["release-v2.0.0-73657eec"]`.

### 2.3 Explicit Repository-Wide ECR Tag Mutability Design (`deploy/aws/09_ecr_retention.sh`, Admin CloudShell)
Because AWS ECR exclusion filters operate as **inverse filters** relative to the base repository mutability mode, configure the `gutibm` repository with an explicit repository-wide policy in `deploy/aws/09_ecr_retention.sh` (admin CloudShell step, not required to pass `PR-S0-1` CI):

- **Preferred Mode (`MUTABLE_WITH_EXCLUSION`):**
  - Base mode: `MUTABLE_WITH_EXCLUSION` (all normal dev/test tags such as `:cuda`, `:cpu`, `:latest`, `gputest-*` remain mutable).
  - Exclusion filters (tags made **IMMUTABLE** at the ECR control plane):
    - `{"filterType": "WILDCARD", "filter": "campaign-*"}`
    - `{"filterType": "WILDCARD", "filter": "release-*"}`
  - Equivalent AWS CLI command:
    ```bash
    aws ecr put-image-tag-mutability \
      --repository-name "${REPO_NAME}" \
      --image-tag-mutability MUTABLE_WITH_EXCLUSION \
      --image-tag-mutability-exclusion-filters \
        filterType=WILDCARD,filter='campaign-*' \
        filterType=WILDCARD,filter='release-*'
    ```
- **Alternative Inverse Mode (only if flipping repository default to immutable):** `IMMUTABLE_WITH_EXCLUSION` with exclusions `cuda`, `cpu`, `latest`, `main`, `dev`, `gputest-*`. **Use `MUTABLE_WITH_EXCLUSION` above** so future ad-hoc developer tags do not break unexpectedly while every `campaign-*` and `release-*` tag is cryptographically protected against overwrite.
- **Fallback if older AWS CLI / IAM role lacks exclusion-filter support:** Document clearly in `09_ecr_retention.sh` output and rely on the client-side pre-push existence check in `01_push_image.sh` + unique `<git_sha8>-<YYYYMMDD>` archival tags until an admin updates the repository setting.

---

## 3. `PR-S0-2`: Matched DtN Radiation Outflow Oxygen Boundary (`ADV-031`, `ADV-040`, `ADV-005`)

### 3.1 Locked Uniform-Sink DtN Presets
Verified analytically and numerically via `python/verification/o2_radiation_bvp_verification.py` (`D = 2.1e-9 m^2/s`, `C_tissue = 0.055 mol/m^3 = 42.0 mmHg`, `Bi_lambda = k_transfer / sqrt(D * vbf_sink)`):

| Preset Name | k_transfer (m/s) | vbf_sink (s^-1) | luminal_robin_enabled | luminal_dtn_auto | k_out = sqrt(D * vbf_sink) (m/s) | Continuum pO2(0) / pO2(150 um) (mmHg) | Bi_lambda |
| :--- | ---: | ---: | :---: | :---: | ---: | :--- | ---: |
| `tissue_robin_healthy_dtn` | `6.0e-6` | `0.40` | `true` | `true` | `2.898275349237888e-5` | `7.204 / 0.909` (`pO2(200 um) = 0.456`) | `0.2070` |
| `tissue_robin_antibiotic_dtn` | `6.0e-6` | `0.04` | `true` | `true` | `9.165151389911680e-6` | `16.617 / 8.635` (`7.37x` outer) | `0.6547` |
| `tissue_robin_inflamed_dtn` | `3.6e-6` | `2.0e-4` | `true` | `true` | `6.480740698407860e-7` | `35.593 / 33.983` (`26.16x` outer) | `5.5549` |

- Retain `tissue_robin_healthy_legacy_neumann` (`k = 1.2e-6 m/s`, `vbf = 0.10 s^-1`, `luminal_robin_enabled = false`) strictly for historical regression tests; reject it in `experiments/campaign_numerics.py` for new campaigns.

### 3.2 Exact Specification of `oxygen.luminal_dtn_auto` & New Parser Keys
Extend `RobinPresetParams` (`src/io/oxygen_presets.h`) and `SimulationConfig::chem_env.oxygen` (`src/io/input_parser.cpp`, `src/core/simulation.cpp`) with five explicit fields:

| Config Key | C++ Type | Default | Exact Semantics & Fail-Closed Validation |
| :--- | :--- | :--- | :--- |
| `oxygen.luminal_robin_enabled` | `bool` | `false` | Enables top-face (`z = L`) Robin boundary condition on `species::OXYGEN` (`ChemicalSpec::luminal_robin_enabled`). |
| `oxygen.luminal_boundary_conc` | `Real` | `0.0` | External luminal O₂ concentration (`mol/m^3`, must be `>= 0.0`) on the top Robin face (`0.0` for anoxic lumen). |
| `oxygen.luminal_transfer_coeff` | `Real` | `0.0` | Explicit top-face mass-transfer coefficient `k_out` (`m/s`, must be `>= 0.0`). Tracks whether explicitly set by JSON (`luminal_transfer_coeff_explicit`). |
| `oxygen.luminal_dtn_auto` | `bool` | `false` | When `true` and `luminal_robin_enabled == true`: computes `k_out = std::sqrt(D_O2_eff * vbf_sink)` in `Simulation::init()`, where `D_O2_eff = spec.diff_coeff / spec.retardation` (`2.1e-9 m^2/s` at `retardation = 1.0`) and `vbf_sink = chem_env.oxygen.vbf_sink` (`s^-1`). **Fail closed (`ConfigError`):** (a) if `vbf_sink <= 0.0` when `luminal_dtn_auto == true`, OR (b) if the user explicitly supplied a positive `oxygen.luminal_transfer_coeff` whose relative difference from `sqrt(D_O2_eff * vbf_sink)` exceeds `1e-9` while `luminal_dtn_auto == true` (eliminating silent override ambiguity). |
| `oxygen.robin_face_extrapolated` | `bool` | `true` (on DtN presets; `false` on legacy Neumann) | When `true`, applies 2nd-order face-extrapolated transfer coefficient `k_eff = k / (1.0 + 0.5 * k * dx_z / D_eff)` on both bottom (epithelial) and top (luminal) Robin faces inside `ChemicalField`, preserving strict M-matrix diagonal dominance and reducing `L = 150 um, dz = 4 um` FV-vs-continuum error from `0.425%` to `0.0065%` and FV reflection error from `1.384%` to `0.056%`. |

- Include all 6 Robin fields `(transfer_coeff, vbf_sink, luminal_robin_enabled, luminal_transfer_coeff, luminal_boundary_conc, robin_face_extrapolated)` in `provenance.oxygen_preset_hash` (`src/layer2/layer2_config.h`, `data/patch_table_v2_schema.json`) and set default `Layer2Config::live_oxygen_preset = "tissue_robin_healthy_dtn"`.

### 3.3 Explicit GPU Performance-Bridge Policy (`src/fields/chemical_field.cpp:4143–4154`)
Auditing `src/fields/chemical_field.cpp:4143–4154` at `73657eec` shows two important facts:
1. `if (chemical.luminal_robin_enabled) return false;` (L4146) currently exits `apply_diffusion_gpu()` for **all** chemical species, not solely `species::OXYGEN`.
2. `use_stiff_oxygen_z_coupled(domain, s, dt)` (L4150, L4446) returns `true` whenever `max_vbf * dt / 3.0 >= 0.5`, which at `dt = 60 s` already triggered for `vbf_sink >= 0.025 s^-1` (`tissue_robin_healthy = 0.10`, `tissue_robin_healthy_dtn = 0.40`, `tissue_robin_antibiotic_dtn = 0.04`).

**Stage 0 Policy (Verification Bridge, Not Permanent End State):**
- **`PR-S0-2` scope:** Treat the CPU Z-tridiagonal fallback for luminal-Robin O₂ explicitly as a **parity-safe verification bridge** so Stage 0 establishes exact `0.0` CPU-vs-GPU O₂ parity without blocking on new CUDA tridiagonal kernels.
- **Mandatory `F0-1` Wall-Clock Measurement:** During `F0-1` on Tesla T4 (`g4dn.xlarge`), run a `50`-step `vivo_core` wall-clock benchmark comparing `tissue_robin_healthy_dtn` against `o2_off` and report the exact step-time ratio.
- **Mandatory Pre-`Wave-F1` Remediation Trigger:** If the whole-step fallback adds **`> 20%`** wall-clock time per step on T4, isolate the CPU Z-tridiagonal solve to `species::OXYGEN` **only** (leaving all non-O₂ species on GPU in `apply_diffusion_gpu()`), or port top-face Robin diagonal assembly into `ChemicalFieldGpu`, before launching `Wave F1` (`PatchTableV2`, `180` jobs).

### 3.4 Required Unit Tests (`tests/test_layer1_o2_positivity.cpp`)
1. Update `ContinuumApicalPO2Parity_150um` to `tissue_robin_healthy_dtn` (`pO2(z=0)` within `±0.25 mmHg` of `7.010 mmHg` face-extrapolated / `7.040 mmHg` cell-center; `pO2(z=150 um)` within `±0.10 mmHg` of `0.934` / `0.926 mmHg` and `<= 1.0 mmHg`; `0` negative excursions).
2. Add `DomainHeightInvariance_DtN_60_150_500um` (`L = 60, 150, 500 um`, `dz = 4 um`, `60` steps, `dt = 60 s`: max relative error on overlapping `z` planes `<= 2.0%` and `pO2(200 um) < 1.0 mmHg`).
3. Add `DysbiosisOuterMucusElevation_DtN` (`mean(pO2[100..150 um])` ratio `>= 3.0x` for both antibiotic `~7.37x` and inflamed `~26.16x`).
4. Add `LuminalDtnAuto_Validation`: verify `luminal_dtn_auto = true` computes `sqrt(D_O2_eff * vbf_sink)` exactly and throws `ConfigError` when `vbf_sink <= 0` or when a conflicting explicit `luminal_transfer_coeff` is supplied.

---

## 4. `PR-S0-3`: Competitive `FixReceptor` Occupancy, Unit-Homogeneous `FixProphage` / `FixBacteriocin`, Telemetry & GPU Parity (`ADV-001`, `ADV-038`, `ADV-005`)

1. **Promote Shared Competitive Occupancy Helper (`src/fixes/fix_receptor.{h,cpp}`):**
   - Extract `toxin_occupancy()` and competitor lookup (handling `btuB_competitor_conc >= 0`, `b12_free_fraction / corrinoid_analog_kd_ratio`, `FeEnt`, `cirA_linearized_fraction = 0.3` with `Kd_lin = 7.3e-3 mol/m^3` per Yang et al. 2024 PMC11005823, and `Ferrichrome`) into public free helper:
     `compute_competitive_receptor_occupancy(sim, rcfg, agent, target, toxin_conc, nuclease_only_immunity) -> ReceptorOccupancyResult`.
2. **Dimensionally Homogeneous `FixProphage` (`src/fixes/fix_prophage.{h,cpp}`):**
   - Replace mixed-unit scalar `compute_damage_signal()` (`mol/m^3 + s^-1`) with `ProphageHazardBreakdown` (all four channels strictly in `s^-1`):
     - `h_spontaneous = cfg.k_spont`
     - `h_nuclease = cfg.k_max_damage * pow(theta_nuc, hill_n) / (pow(K_occ_nuclease, hill_n) + pow(theta_nuc, hill_n))`, with `K_occ_nuclease = 0.50` (dimensionless) and `theta_nuc = sum_r compute_competitive_receptor_occupancy(..., nuclease_only_immunity=true).shielded_occupancy`
     - `h_ros = cfg.ros_hazard_scale * max(sim.ros_induction_rate(agent), 0.0)`
     - `h_exogenous = cfg.k_max_damage * pow(d_exo, hill_n) / (pow(K_damage, hill_n) + pow(d_exo, hill_n))` (dimensionless exogenous stress tests only)
3. **Close Parallel Bypass in `FixBacteriocin` (`src/fixes/fix_bacteriocin.{h,cpp}`):**
   - Refactor `nuclease_cross_induction_rate()` to sum `cfg_.sos_cross_induction_rate_per_occ * compute_competitive_receptor_occupancy(..., nuclease_only_immunity=false).shielded_occupancy` (`s^-1`), respecting both `agent.receptor_expr[target]` and competitive B₁₂/siderophore inhibition.
4. **Update CUDA Kernel (`src/gpu/prophage_kernel.cu`):**
   - Accept separate `(theta_nuc[i], h_ros[i], h_exo[i])` arrays and evaluate the exact `ProphageHazardBreakdown` formula so CPU and Tesla T4 GPU match to `<= 1e-12`.
5. **Repair SOS & Prophage Telemetry (`src/core/step_events.h`, `src/fixes/fix_bacteriocin.cpp`, `src/io/hdf5_writer.cpp`, `experiments/prophage_biocontainment/analyze_core_v2_partial188.py`):**
   - Add post-gate, `dt`-weighted expected-event accumulators (`sos_{basal,post_division,nuclease_cross,ros}_expected_events`, `prophage_{spontaneous,nuclease,ros,exogenous}_expected_events`) and explicit exposure denominators (`sos_eligible_bacterium_seconds`, `prophage_inducible_bacterium_seconds`).
   - Update SOS accumulators **after** `growth_gate = pow(growth_fraction, sos_growth_gate_exponent)` and multiply by `growth_gate * dt`. Compute mean hazard directly as `cumulative_expected_events / eligible_bacterium_seconds`.
6. **Add Unit + GPU Tests (`tests/test_fix_prophage_btub_shielding.cpp`, `tests/CMakeLists.txt`, `.github/workflows/ci.yml`):**
   - Implement `BtuB_B12_ShieldingAttenuation_Ge99Pct` (`99.9975%` at `1 nM ColE2`, `99.9491%` at `5 nM ColE2` for `1 uM` vs `1 pM` B₁₂; monotonic across `{0, 1 pM, 3 nM, 44.3 nM, 1 uM}`), `GroupB_FepA_SiderophoreCompetition` (`>= 99%`, `99.9963%`), `FixBacteriocin_CrossInduction_BtuBShielded` (`>= 99%`, `0.0` when `receptor_expr[BtuB] == 0`), `DimensionalSeparation_RosVsNuclease` (`abs_err <= 1e-15`), and `SosAndProphage_TelemetryReconciliation_Le5Pct` (`N = 2,000`, `T = 6 h`, `dt = 60 s`, `10` seeds, `<= 5%` pooled error, `0` silent `0.0` hazards).
   - Register CPU test in `tests/CMakeLists.txt`; if adding a `LABELS "gpu"` target (e.g., `test_fix_prophage_btub_shielding_gpu` or extending `test_gpu_prophage_parity`), also add that target to `.github/workflows/ci.yml`'s `cuda-compile --target` list so `tests/test_gpu_target_manifest.sh` passes cleanly.

---

## 5. `PR-S0-4`: Coupled Implicit Siderophore Chelation, Diagonal Linear Sinks & All-Species Closure (`ADV-004`, `ADV-041`)

### 5.1 Scientific & Numerical Scope Framing
Auditing `experiments/prophage_biocontainment/PROPHAGE_CORE_V2_PARTIAL_188_READOUT.md:97–98,105` establishes two distinct conservation phenomena:
1. **Siderophore stiff-explicit clipping (material conservation defect):** `188/188` arms had positive siderophore clips (`max 3.514e-13 mol`, median clip-to-abs-boundary-flux `0.8424`) caused by explicit subtraction `chelation = k_chel * S * Fe` in `src/fixes/fix_metabolism.cpp:1987–2015` where dimensionless stiffness `k_chel * Fe * dt = 6–60 >> 1`.
2. **Virion operator-split clipping (machine-precision conservation hygiene):** `159/188` arms had tiny virion clips (`max 1.702e-13` count-equivalent, `max relative to released virions 7.862e-18`). This is **not** evidence of a measured ecological distortion; moving linear virion adsorption/decay onto `ChemicalField`'s implicit diagonal is justified strictly as **exactness / conservation hygiene** so the all-species zero-clip closure gate runs cleanly without special-case exemptions.

### 5.2 Exact Implicit Operators
1. **Exact Coupled Backward-Euler Siderophore Chelation (`src/fixes/fix_metabolism.cpp:1987–2015`):**
   - Replace explicit subtraction with exact Citardauq quadratic root (`d = s0 - fe0`, `b = 1 - k_chel * dt * d`, `root = sqrt(b^2 + 4 * k_chel * dt * s0)`, `s_new = (b >= 0) ? (2*s0)/(b + root) : 0.5*(-b + root)/(k_chel * dt)`, `delta = clamp(s0 - s_new, 0, min(s0, fe0))`).
   - Execute coupled chelation (and existing `implicit_ferric_enterobactin_reimport`) as an exact positivity-preserving post-diffusion local chemistry substep updating `conc` directly (do **not** use one-sided linearization `S / (1 + k * Fe_0 * dt)`, which drives `Fe_new < 0` when `S_0 > Fe_0`).
2. **Implicit Diagonal Linear Sinks (`src/fixes/fix_prophage.cpp:288–319`, `src/fields/chemical_field.{h,cpp}`):**
   - Fold linear first-order local sink rates `k_local >= 0` (virion decay/washout/adsorption and linear cellular uptake sinks) directly into `ChemicalField`'s implicit diagonal (`1 + ... + k_local * dt`, giving `C_new = C / (1 + k_local * dt)` in 0D), eliminating operator-split negative overshoots.

### 5.3 Exact All-Species Closure Denominator `scale_s` & Fail-Closed Rules
Define the all-species closure gate identically in C++ (`src/core/simulation.cpp:1903–1944`) and Python (`experiments/campaign_numerics.py`) with zero undefined symbols:

1. **Strict Zero-Clip Core Species (`STRICT_ZERO_CLIP_SPECIES`):**
   - Species set: `{OXYGEN, CARBON, CARBON2, SIDEROPHORE, IRON, FERRIC_ENTEROBACTIN}`.
   - Rule (C++ per step & Python cumulative HDF5): `reaction_clip == 0.0` strictly (no denominator scaling needed; exact implicit / M-matrix / delivery operators guarantee `0.0`).
2. **Virion Field (`VIRION`):**
   - Rule after `PR-S0-4`: `reaction_clip == 0.0` (eliminated by implicit diagonal linear decay/adsorption).
   - Denominator when computing dimensionless relative diagnostic (or auditing legacy pre-`PR-S0-4` HDF5s): `scale_virion = max(virion_released_cumulative, 1.0)` from the Spec-14 virion event ledger (never nutrient boundary flux, which is identically `0` for virions).
3. **All Remaining Chemical Species `s` (e.g., `B12`, `ACETATE`, `ETHANOLAMINE`, `FERRICHROME`, colicins if grid-tracked):**
   - **C++ runtime (`Simulation::closure_violation()`):** Using existing `NutrientFluxAccounting` per-step channels:
     ```cpp
     const Real scale_s = std::max({
         std::abs(flux.boundary_for_step(s)),
         std::abs(flux.gradient_for_step(s)),
         flux.vbf_for_step(s),
         flux.uptake_demand_for_step(s),
         flux.maintenance_for_step(s),
         1.0e-18
     });
     ```
     (Omit any channel not present in `NutrientFluxAccounting` on `73657eec` and document the exact field list in the PR.)
     - Enforce: if `scale_s == 1.0e-18`, require `flux.reaction_clip_for_step(s) == 0.0`; otherwise require `flux.reaction_clip_for_step(s) <= cfg_.closure.all_species_clip_to_flux_max * scale_s` (default `1.0e-4`).
   - **Python HDF5 verifier (`validate_hdf5_species_conservation(h5_path, max_clip_ratio=1e-4)` in `experiments/campaign_numerics.py`):**
     - Inspect `nutrient_flux/reaction_clip_cumulative[s]` across all `s in 0..nspec-1`.
     - For `STRICT_ZERO_CLIP_SPECIES` and `VIRION`: assert `clip_cum[s] == 0.0`.
     - For all other species `s`: compute `scale_s = max(abs(boundary_cum[s]), abs(gradient_cum[s]), vbf_cum[s], uptake_cum[s], maintenance_cum[s], 1.0e-18)` from the cumulative `nutrient_flux/*_cumulative` datasets present in the HDF5; assert `clip_cum[s] == 0.0` if `scale_s == 1.0e-18`, else `clip_cum[s] / scale_s <= max_clip_ratio`.
     - Also assert `negative_o2_excursions == 0` when present, and wire into `collect_canary.py`, `collect_core_factorial.py`, and `analyze_core_v2_partial188.py`.
4. **Unit Tests (`tests/test_siderophore_depletion.cpp`):**
   - Assert `0.0` clip across `(S0, Fe0)` regimes `S0 > Fe0` (`1e-3, 1e-5`), `Fe0 > S0` (`1e-5, 1e-3`), and `S0 == Fe0` (`1e-4, 1e-4`) at `dt = 60 s` plus `0.0` virion clip under stiff decay/adsorption.
