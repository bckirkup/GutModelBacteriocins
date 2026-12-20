# GutIBM `Wave F0` Foundation Verification Protocol (Phased Execution & Stop Gate)

- **Repository Anchor:** `bckirkup/GutModelBacteriocins`, `origin/main @ 73657eec`
- **Authoritative Companion Specs (in Repo):**
  - `docs/stage0/STAGE0_PATCH_BLUEPRINT.md`
  - `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md`
  - `docs/contracts/INTERFACES_V2.md`
  - `data/patch_table_v2_schema_v2.json`
- **Strict Scope Boundary:** Stage 0 covers **only** `PR-S0-1..5`, mandatory ECR `MUTABLE_WITH_EXCLUSION` verification, approved paired same-SHA archival/test image build, and the 6-gate `Wave F0` verification battery. Do **not** launch `PatchTableV2` (`180` jobs), `PR-B1/B2`, `PR-C1/C2`, or any multi-arm production AWS Batch campaign (`Wave F1`/`F2`/`F3` or `prophage_biocontainment` full factorial) until the `Wave F0` readout bundle is signed off.

---

## 1. Two-Phase Bounded Execution Plan

To keep Devin sessions bounded, auditable, and zero-waste on AWS spend, Stage 0 runs in two explicit phases separated by a hard Phase 0B entry gate:

1. **Phase 0A — Verification-First Code, Harness & Local Validation (`0 USD` AWS spend):**
   - Merge sequentially on `main`:
     1. **`PR-S0-1`** (ECR archival-tag guard, pre-push overwrite guard, `09_ecr_retention.sh` `MUTABLE_WITH_EXCLUSION` script, and unit tests — closes the live missing-image hole first).
     2. **`PR-S0-2`** (DtN oxygen outflow presets, `oxygen.luminal_dtn_auto`, face-extrapolated Robin, `Domain::init`-exact O₂ unit tests).
     3. **`PR-S0-3`** (Shared `FixReceptor` occupancy, `FixProphage` / `FixBacteriocin` refactor with locked `sos_cross_induction_rate_per_occ = 5.0e-4 s^-1`, post-gate telemetry, `prophage_kernel.cu`, `test_fix_prophage_btub_shielding.cpp`, `.github/workflows/ci.yml` GPU target registration).
     4. **`PR-S0-4`** (Coupled implicit siderophore chelation, direct exact exponential virion decay/adsorption substep preserving event accounting & infection probabilities, all-species closure gate with exact `chemical_field.h:394–420` `scale_s`).
     5. **`PR-S0-5`** (Bounded `experiments/wave_f0/` orchestration harness: config generators for `F0-1`..`F0-6`, forced-`SIGTERM` Spot restart driver, parity comparators, SHA-256 manifest builder, and local dry-run unit tests — built and verified locally before any AWS spend).
   - Required Phase 0A Exit Checks: all CPU `ctest` suites green, `tests/test_gpu_target_manifest.sh` green, `pytest -v python/tests/test_prophage_submit.py python/tests/test_cycle6_contracts.py python/tests/test_wave_f0_harness.py` green, GitHub `cuda-compile` CI job green.
2. **Mandatory Phase 0B Entry Gate — Live ECR `MUTABLE_WITH_EXCLUSION` Verification:**
   - Before building or pushing any Phase 0B image, the repository admin executes `deploy/aws/09_ecr_retention.sh` (from CloudShell) to apply `MUTABLE_WITH_EXCLUSION` with wildcard exclusion filters `campaign-*` and `release-*`.
   - Devin verifies via `aws ecr describe-repositories --repository-names gutibm` that `imageTagMutability == "MUTABLE_WITH_EXCLUSION"` and both `campaign-*` and `release-*` wildcard filters are active; abort Phase 0B if the repository is still plain `MUTABLE`.
3. **Phase 0B — Paired Same-SHA Image Build & Bounded `Wave F0` Execution (AWS):**
   - Execute only after all five Phase 0A PRs (`PR-S0-1..5`) are merged to `origin/main` at a single clean commit `<FULL_SHA>` (`<GIT_SHA8>`) and the Phase 0B ECR mutability entry gate is verified.

---

## 2. Approved Paired Same-SHA Docker Image Protocol

**Explicit Owner Architectural Approval:** Replacing the earlier single-container wording with **paired same-SHA images** built from the existing Dockerfiles is explicitly approved by the project owner. Because `deploy/aws/Dockerfile` is the lean production runtime image (`BUILD_TESTING=OFF`, `entry.sh`, `awscli`, `hdf5-tools`) while `deploy/aws/Dockerfile.gputest` is the CUDA development test image (`tests/`, `ctest`, `GPU_TARGETS`), build two paired images from the exact same merged `<FULL_SHA>`:

| Image Role | Dockerfile | Tag Convention | Lifecycle Status | Used For |
| :--- | :--- | :--- | :--- | :--- |
| **Production Archival Image** | `deploy/aws/Dockerfile` | `campaign-wavef0-<GIT_SHA8>-<YYYYMMDD>` | Permanent (exempt from Rules 10 & 20; **immutable** via verified `MUTABLE_WITH_EXCLUSION` filter) | `F0-1` 50-step `vivo_core` timing pair plus `F0-2`, `F0-3`, `F0-4`, `F0-5`, `F0-6` (pinned strictly by canonical `@sha256:...` digest) |
| **CUDA Device-Gate Image** | `deploy/aws/Dockerfile.gputest` | `gputest-wavef0-<GIT_SHA8>` | Disposable (Rule 20 retains newest 3; remains mutable) | `F0-1` `ctest -L gpu` only on `g4dn.xlarge` (this diagnostic image intentionally does not build `gut_ibm`) |

- **Mandatory Provenance Parity Check:** Both images must carry `LABEL org.opencontainers.image.revision="<FULL_SHA>"` and identical `GUTIBM_GIT_SHA=<FULL_SHA>` build args. Verify the production archival `@sha256:...` digest passes `verify_archival_ecr_image()` and confirm dry-run rejection of `:cuda`, `gputest-wavef0-<GIT_SHA8>`, and untagged digests.

---

## 3. Six-Gate `Wave F0` Acceptance Checklist (Fail-Closed)

Every `F0-1..F0-6` script/orchestrator lives cleanly under `experiments/wave_f0/` (`PR-S0-5`; no modification of historical campaign bundles).

| Gate ID | Target Infrastructure & Protocol | Exact Fail-Closed Pass Criterion | Cycle 5 Gates Verified |
| :--- | :--- | :--- | :--- |
| **F0-1: Tesla T4 GPU Device Parity & O₂ Fallback Timing** | Run **all GPU-labelled tests** (`ctest -L gpu --output-on-failure`) inside `gputest-wavef0-<GIT_SHA8>` on live AWS Tesla T4 (`g4dn.xlarge`), plus `tests/test_gpu_target_manifest.sh`, plus a `50`-step `vivo_core` T4 wall-clock benchmark (§3.1) comparing `tissue_robin_healthy_dtn` vs `o2_off` in the paired production archival image (`Dockerfile.gputest` intentionally builds test targets only, not `gut_ibm`). | **100% of GPU-labelled tests PASS** (dynamic count from `tests/CMakeLists.txt` + `test_gpu_target_manifest.sh`, covering `gpu_fmm_parity`, `test_gpu_chemical_field`, `gpu_prophage_parity`, and all new Stage 0 GPU tests); `gpu_fmm_parity` rel `L2 <= 1e-10`; CPU vs T4 GPU O₂/prophage/siderophore parity `<= 1e-12`; `0` NaNs/negative excursions; **record exact T4 wall-clock step-time ratio (`dtn / o2_off`)** and flag pre-`Wave-F1` per-species GPU isolation if `> 1.20x`. | `ADV-005`, `ADV-038`, `ADV-040` |
| **F0-2: Forced-SIGTERM Spot Restart Parity** | Using production archival image `campaign-wavef0-<GIT_SHA8>-<YYYYMMDD>` (`@sha256:...`), run `n = 2` paired seeds (`20261201`, `20261202`) of the `6 h` (`21600 s`) `vivo_core` delta (§3.1, `checkpoint_interval = 3600 s`): Control runs uninterrupted `0 -> 6 h`; Test receives real `SIGTERM` at `T/2 = 3 h` (`step >= 180`), flushes checkpoint via `entry.sh`/`stop_signal`, and resumes `3 -> 6 h`. | `0` integer diffs across final agent counts, event counters (`divisions`, `sos_inductions`, `prophage_inductions`, `mortality_*`), and population ledgers; `<= 1e-12` rel `L2` diff across all final chemical grids & continuous telemetry; `0` restart-truncation rows (`first_step == 0`). | `ADV-022`, `ADV-032` |
| **F0-3: Track D `bio_dt` Convergence** | Execute the `27`-run CPU protocol defined in `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md` §3 (`D in {0.0333, 0.40, 0.60} h^-1`, `bio_dt in {60, 15, 5} s`, `72 h`, `n = 3` seeds, `bacteriocin.couple_dilution_washout = true`). | Steady-state `N*` and kill-rate drift across `60 / 15 / 5 s` `<= 5%`; `min_funding_scale >= 0.90` at locked `bio_dt`; `27/27` `horizon_reached`; `0` `DysbiosisGuard` halts; `0.0` strict-zero species clips. | `ADV-002` (prereq), `ADV-004` |
| **F0-4: Track D `S1–S4` Smokes** | Execute all `4` Track D smokes (`S1` `COL-04` batch, `S2` `TR-12` low-`D`, `S3` `COL-01 Part A` `+8 h` pulse, `S4` `TR-12` high-`D` + `couple_dilution_washout = true`) defined verbatim in `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md` §2. | `4/4` reach `horizon_reached` and satisfy every per-smoke density, depletion, pulse, and drift criterion; `0` `DysbiosisGuard` halts; `0.0` strict-zero species clips; finite mass-balance closure. | `ADV-004`, `ADV-041` |
| **F0-5: `10`-Run Siderophore & O₂ Conservation Canary** | Run `n = 10` seeds (`20261201..20261210`) of the `24 h` (`86400 s`), `150 um` (`grid_dx = 5 um`, `30` exact z-cells) `vivo_core` delta (§3.1) using the production archival image and audit every output with `validate_hdf5_species_conservation()`. | `10/10` arms pass `validate_hdf5_species_conservation()` (`0.0` clip for `OXYGEN`, `CARBON`, `CARBON2`, `SIDEROPHORE`, `IRON`, `FERRIC_ENTEROBACTIN`, `VIRION`; `<= 1e-4 * scale_s` for all remaining species); `0` negative O₂ excursions; steady-state (`t in [12 h, 24 h]`) spatial `(x, y)`-mean `pO2(iz=0) in [4.0, 10.0] mmHg` & `pO2(iz=nz-1) <= 1.0 mmHg`. | `ADV-004`, `ADV-031`, `ADV-040`, `ADV-041` |
| **F0-6: `n = 5` Paired `1 pM` vs `1 uM` B₁₂ Shielding Probe** | Run `n = 5` paired seeds (`20261201..20261205`) of the `24 h` (`86400 s`), `150 um` `human_commensal` `ColE2` `vivo_core` delta (§3.1) toggling `receptor.btuB_competitor_conc` between `1.0e-9 mol/m^3` (`1 pM`) and `1.0e-3 mol/m^3` (`1 uM`) on the production archival image. | Unit test `test_fix_prophage_btub_shielding` achieves `>= 99%` attenuation; full stochastic `n = 5` paired probe achieves `>= 95%` attenuation of cumulative `h_nuclease` (`prophage_nuclease_expected_events / prophage_inducible_bacterium_seconds` over `t in [0, 24 h]`) at `1 uM` vs `1 pM` B₁₂ (per-pair and pooled); pooled SOS & prophage telemetry reconciliation error `<= 5%` (`0` silent `0.0` hazards when exposure `> 0`). | `ADV-001`, `ADV-038` |

### 3.1 Exact `vivo_core` Config Deltas & Harness Mechanics (Relative to `experiments/prophage_biocontainment/design.py:240–267`)

Because `design.py:240–267` sets `VIVO` to `domain_z = 100 um` (`0.0001 m`) and `total_time = 864000.0 s` (`10 d`), `experiments/wave_f0/` constructs all Stage-0 `vivo` runs by starting from `design.py`'s Core v2 `vivo` baseline (`build_factorial_config` with the `8.55102e-7 m/s` Robin carbon coefficient) and applying the explicit deltas below:

1. **Common Stage-0 `vivo` Geometry, Physics & Numerics Delta (`F0-1` timing, `F0-2`, `F0-5`, `F0-6`):**
   - `domain_x = 0.0002`, `domain_y = 0.0002`, `domain_z = 0.00015` (`150 um`), `mucus_thickness = 0.00015`
   - `grid_dx = 5.0e-6` (`nz = 30`, exact `30 x 5.0 um = 150.0 um` in `Domain::init`, avoiding `38 x 4.0 = 152.0 um` overshoot)
   - `bio_dt = 60.0`, `output_interval = 3600.0`
   - `oxygen.preset = "tissue_robin_healthy_dtn"`, `oxygen.luminal_robin_enabled = true`, `oxygen.luminal_dtn_auto = true`, `oxygen.robin_face_extrapolated = true`
   - `closure.enforce_reaction_clip = true`, `qssa.drift_envelope_policy = "auto"`, `qssa.fmm_near_cutoff = 2.0e-5`
   - `siderophore.enabled = true`, `prophage.enabled = true`
2. **`F0-1` T4 Wall-Clock Timing Pair:**
   - Run `50` steps (`total_time = 3000.0 s`, `output_interval = 3000.0 s`, seed `20261201`) of the Common Stage-0 `vivo` delta once with `oxygen.preset = "tissue_robin_healthy_dtn"` and once with `oxygen.preset = "anoxic"` / `o2_off` (`oxygen.enabled = false`). These timing arms execute the `gut_ibm` binary in the paired production archival image (`deploy/aws/Dockerfile`); the CUDA device-gate image is reserved for `ctest -L gpu` because `deploy/aws/Dockerfile.gputest` intentionally builds test targets only. Record wall-clock seconds per step for each and compute `ratio = t_step_dtn / t_step_o2_off`.
3. **`F0-2` Forced-`SIGTERM` Spot Restart Mechanics:**
   - Config delta: `total_time = 21600.0 s` (`6 h`, `360` steps), `output_interval = 3600.0 s`, `checkpoint_interval = 3600.0 s` (`1 h`), seeds `20261201`, `20261202`.
   - Exact signal delivery mechanism: launch the containerized `gutibm` process via `experiments/wave_f0/run_f0_2_sigterm_parity.py` with a mounted `--checkpoint-dir`. A watcher thread polls checkpoint files/metadata every `2 s`; as soon as checkpoint `step >= 180` (`T/2 = 3 h`) is flushed (or `10 s` after `step >= 180` begins executing `step > 180` so signal handling runs mid-step), the watcher sends `os.kill(proc.pid, signal.SIGTERM)` (or `docker kill --signal=SIGTERM <cid>`), asserts graceful checkpoint flush and clean exit, then launches a fresh container with `--resume <latest_checkpoint>` to `total_time = 21600.0 s`. Compare final HDF5/JSON outputs against the uninterrupted `0 -> 21600 s` control.
4. **`F0-5` Siderophore & O₂ Conservation Canary Estimator:**
   - Config delta: `total_time = 86400.0 s` (`24 h`, `1,440` steps), `output_interval = 3600.0 s` (`24` hourly snapshots + `t = 0`), `n = 10` seeds (`20261201..20261210`).
   - Exact estimator: for each seed, take the `13` hourly snapshots in the steady-state window `t in [43200 s, 86400 s]` (`[12 h, 24 h]`), compute the spatial `(x, y)` mean of `oxygen[ix, iy, iz]` converted to `mmHg` (`* 42.0 / 0.055`) at `iz = 0` (`z = 2.5 um`, apical) and `iz = nz - 1` (`z = 147.5 um`, luminal), then average across those `13` snapshots. Require `10/10` seeds to have apical mean in `[4.0, 10.0] mmHg`, luminal mean `<= 1.0 mmHg`, `0` negative O₂ excursions over all steps, and `validate_hdf5_species_conservation()` pass.
5. **`F0-6` Paired `1 pM` vs `1 uM` B₁₂ Shielding Probe Estimator:**
   - Config delta: `total_time = 86400.0 s` (`24 h`, `1,440` steps), `output_interval = 3600.0 s`, `human_commensal` + `cole2` lysogen-susceptible cohort from `design.py`, `n = 5` paired seeds (`20261201..20261205`), toggling `receptor.btuB_competitor_conc` between `1.0e-9 mol/m^3` (`1 pM`) and `1.0e-3 mol/m^3` (`1 uM`).
   - Exact estimator: over the full `t in [0, 86400 s]` horizon, compute per-arm `h_nuclease = cumulative_prophage_nuclease_expected_events / cumulative_prophage_inducible_bacterium_seconds`. Require `1.0 - (h_nuclease_1uM / h_nuclease_1pM) >= 0.95` for each pair and for the pooled ratio across all `5` seeds; require pooled telemetry reconciliation `|sum(observed_events) - sum(expected_events)| / max(sum(expected_events), 1.0) <= 0.05` on the `1 pM` cohort (and `0` arms with `0.0` reported hazard when exposure `> 0`).

---

## 4. Required `Wave F0` Return Bundle (Stop Gate)

When Phase 0B finishes (or if any gate fails), commit under `experiments/wave_f0/` (deleting raw `.h5`/`.h5.gz` files before committing):
1. `WAVE_F0_VERIFICATION_REPORT.md` — Pass/Fail table for `F0-1..F0-6` with exact numeric readouts, T4 O₂ wall-clock ratio, verified ECR `MUTABLE_WITH_EXCLUSION` output, merged PR URLs (`PR-S0-1..5`), and final `<FULL_SHA>`.
2. `wave_f0_summary.csv` — machine-readable per-gate & per-arm metrics.
3. `wave_f0_sha256_manifest.txt` — SHA-256 checksums for all committed summary artifacts + canonical production `@sha256:...` digest, `campaign-wavef0-*` tag, `gputest-wavef0-*` digest, `describe-repositories` mutability readout, and `ecr_guard.py` pass/reject dry-run output.
4. **STOP:** Do not begin Stage 1 (`PR-B1/B2`, `PR-C1/C2`, `PatchTableV2` calibration) or `Wave F1` until the `Wave F0` bundle is reviewed.
