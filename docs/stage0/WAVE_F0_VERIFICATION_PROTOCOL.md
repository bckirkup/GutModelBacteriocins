# GutIBM `Wave F0` Foundation Verification Protocol (Phased Execution & Stop Gate)

- **Repository Anchor:** `bckirkup/GutModelBacteriocins`, `origin/main @ 73657eec`
- **Authoritative Companion Specs (in Repo):**
  - `docs/stage0/STAGE0_PATCH_BLUEPRINT.md`
  - `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md`
  - `docs/contracts/INTERFACES_V2.md`
  - `data/patch_table_v2_schema_v2.json`
- **Strict Scope Boundary:** Stage 0 covers **only** `PR-S0-1..4`, paired archival/test image build, and the 6-gate `Wave F0` verification battery. Do **not** launch `PatchTableV2` (`180` jobs), `PR-B1/B2`, `PR-C1/C2`, or any multi-arm production AWS Batch campaign (`Wave F1`/`F2`/`F3` or `prophage_biocontainment` full factorial) until the `Wave F0` readout bundle is signed off.

---

## 1. Two-Phase Bounded Execution Plan

To keep Devin sessions bounded, auditable, and zero-waste on AWS spend, Stage 0 runs in two explicit phases:

1. **Phase 0A — Verification-First Code & Local Validation (`0 USD` AWS spend):**
   - Merge sequentially on `main`:
     1. **`PR-S0-1`** (ECR archival-tag guard + unit tests — closes the live missing-image hole first).
     2. **`PR-S0-2`** (DtN oxygen outflow presets, `oxygen.luminal_dtn_auto`, face-extrapolated Robin, O₂ unit tests).
     3. **`PR-S0-3`** (Shared `FixReceptor` occupancy, `FixProphage` / `FixBacteriocin` refactor, post-gate telemetry, `prophage_kernel.cu`, `test_fix_prophage_btub_shielding.cpp`, `.github/workflows/ci.yml` GPU target registration).
     4. **`PR-S0-4`** (Coupled implicit siderophore chelation, implicit diagonal linear uptake/virion sinks, all-species closure gate with exact `scale_s`).
   - Required Phase 0A Exit Checks: all CPU `ctest` suites green, `tests/test_gpu_target_manifest.sh` green, `pytest -v python/tests/test_prophage_submit.py python/tests/test_cycle6_contracts.py` green, GitHub `cuda-compile` CI job green.
2. **Phase 0B — Paired Same-SHA Image Build & Bounded `Wave F0` Execution (AWS):**
   - Execute only after all four Phase 0A PRs are merged to `origin/main` at a single clean commit `<FULL_SHA>` (`<GIT_SHA8>`).

---

## 2. Paired Same-SHA Docker Image Protocol (Existing Dockerfiles, Zero Dockerfile Refactoring)

Because `deploy/aws/Dockerfile` is the lean production runtime image (`BUILD_TESTING=OFF`, `entry.sh`, `awscli`, `hdf5-tools`) while `deploy/aws/Dockerfile.gputest` is the CUDA development test image (`tests/`, `ctest`, `GPU_TARGETS`), **do not** force both roles into a single bloated container. Instead, build **two paired images from the exact same merged `<FULL_SHA>`**:

| Image Role | Dockerfile | Tag Convention | Lifecycle Status | Used For |
| :--- | :--- | :--- | :--- | :--- |
| **Production Archival Image** | `deploy/aws/Dockerfile` | `campaign-wavef0-<GIT_SHA8>-<YYYYMMDD>` | Permanent (exempt from Rules 10 & 20; immutable under `MUTABLE_WITH_EXCLUSION`) | `F0-2`, `F0-3`, `F0-4`, `F0-5`, `F0-6` (pinned strictly by canonical `@sha256:...` digest) |
| **CUDA Device-Gate Image** | `deploy/aws/Dockerfile.gputest` | `gputest-wavef0-<GIT_SHA8>` | Disposable (Rule 20 retains newest 3) | `F0-1` (`ctest -L gpu` on Tesla T4 `g4dn.xlarge`) |

- **Mandatory Provenance Parity Check:** Both images must carry `LABEL org.opencontainers.image.revision="<FULL_SHA>"` and identical `GUTIBM_GIT_SHA=<FULL_SHA>` build args. Verify the production archival `@sha256:...` digest passes `verify_archival_ecr_image()` and confirm dry-run rejection of `:cuda`, `gputest-wavef0-<GIT_SHA8>`, and untagged digests.

---

## 3. Six-Gate `Wave F0` Acceptance Checklist (Fail-Closed)

Every `F0-1..F0-6` script/orchestrator added for `Wave F0` should live cleanly under `experiments/wave_f0/` (no modification of historical campaign bundles).

| Gate ID | Target Infrastructure & Protocol | Exact Fail-Closed Pass Criterion | Cycle 5 Gates Verified |
| :--- | :--- | :--- | :--- |
| **F0-1: Tesla T4 GPU Device Parity & O₂ Fallback Timing** | Run **all GPU-labelled tests** (`ctest -L gpu --output-on-failure`) inside `gputest-wavef0-<GIT_SHA8>` on live AWS Tesla T4 (`g4dn.xlarge`), plus `tests/test_gpu_target_manifest.sh`, plus a `50`-step `vivo_core` T4 wall-clock check comparing `tissue_robin_healthy_dtn` vs `o2_off`. | **100% of GPU-labelled tests PASS** (dynamic count from `tests/CMakeLists.txt` + `test_gpu_target_manifest.sh`, covering `gpu_fmm_parity`, `test_gpu_chemical_field`, `gpu_prophage_parity`, and all new Stage 0 GPU tests); `gpu_fmm_parity` rel `L2 <= 1e-10`; CPU vs T4 GPU O₂/prophage/siderophore parity `<= 1e-12`; `0` NaNs/negative excursions; **record exact T4 wall-clock step-time ratio (`dtn / o2_off`)** and flag pre-`Wave-F1` per-species GPU isolation if `> 1.20x`. | `ADV-005`, `ADV-038`, `ADV-040` |
| **F0-2: Forced-SIGTERM `T/2` Spot Restart Parity** | Using production archival image `campaign-wavef0-<GIT_SHA8>-<YYYYMMDD>` (`@sha256:...`), run `n = 2` paired seeds (`20261201`, `20261202`) of `24 h` `vivo_core` (`tissue_robin_healthy_dtn`, `bio_dt = 60 s`): Control runs uninterrupted `0 -> 24 h`; Test receives real `SIGTERM` at `T/2 = 12 h`, flushes checkpoint via `entry.sh`/`stop_signal`, and resumes `12 -> 24 h`. | `0` integer diffs across final agent counts, event counters (`divisions`, `sos_inductions`, `prophage_inductions`, `mortality_*`), and population ledgers; `<= 1e-12` rel `L2` diff across all final chemical grids & continuous telemetry; `0` restart-truncation rows (`first_step == 0`). | `ADV-022`, `ADV-032` |
| **F0-3: Track D `bio_dt` Convergence** | Execute the `27`-run CPU protocol defined in `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md` §3 (`D in {0.0333, 0.40, 0.60} h^-1`, `bio_dt in {60, 15, 5} s`, `72 h`, `n = 3` seeds, `bacteriocin.couple_dilution_washout = true`). | Steady-state `N*` and kill-rate drift across `60 / 15 / 5 s` `<= 5%`; `min_funding_scale >= 0.90` at locked `bio_dt`; `27/27` `horizon_reached`; `0` `DysbiosisGuard` halts; `0.0` strict-zero species clips. | `ADV-002` (prereq), `ADV-004` |
| **F0-4: Track D `S1–S4` Smokes** | Execute all `4` Track D smokes (`S1` `COL-04` batch, `S2` `TR-12` low-`D`, `S3` `COL-01 Part A` `+8 h` pulse, `S4` `TR-12` high-`D` + `couple_dilution_washout = true`) defined verbatim in `docs/stage0/TRACK_D_SMOKE_AND_CONVERGENCE_SPEC.md` §2. | `4/4` reach `horizon_reached` and satisfy every per-smoke density, depletion, pulse, and drift criterion; `0` `DysbiosisGuard` halts; `0.0` strict-zero species clips; finite mass-balance closure. | `ADV-004`, `ADV-041` |
| **F0-5: `10`-Run Siderophore & O₂ Conservation Canary** | Run `n = 10` seeds (`20261201..20261210`) of `150 um` `vivo_core` (`tissue_robin_healthy_dtn`, `SiderophoreConfig::enabled = true`, `FixProphage` enabled) using the production archival image and audit every output with `validate_hdf5_species_conservation()`. | `10/10` arms pass `validate_hdf5_species_conservation()` (`0.0` clip for `OXYGEN`, `CARBON`, `CARBON2`, `SIDEROPHORE`, `IRON`, `FERRIC_ENTEROBACTIN`, `VIRION`; `<= 1e-4 * scale_s` for all remaining species); `0` negative O₂ excursions; apical `pO2(0) in [4.0, 10.0] mmHg` & `pO2(150 um) <= 1.0 mmHg`. | `ADV-004`, `ADV-031`, `ADV-040`, `ADV-041` |
| **F0-6: `n = 5` Paired `1 pM` vs `1 uM` B₁₂ Shielding Probe** | Run `n = 5` paired seeds (`20261201..20261205`) of `human_commensal` `ColE2` `vivo_core` (`tissue_robin_healthy_dtn`) at effective `[B12] = 1 pM` vs `1 uM` on the production archival image. | Unit test `test_fix_prophage_btub_shielding` achieves `>= 99%` attenuation; full stochastic `n = 5` paired probe achieves `>= 95%` attenuation of `ColE2`-attributable prophage damage hazard (`h_nuclease`) at `1 uM` vs `1 pM` B₁₂; SOS & prophage telemetry reconciliation error `<= 5%` (`0` silent `0.0` hazards). | `ADV-001`, `ADV-038` |

---

## 4. Required `Wave F0` Return Bundle (Stop Gate)

When Phase 0B finishes (or if any gate fails), commit under `experiments/wave_f0/` (deleting raw `.h5`/`.h5.gz` files before committing):
1. `WAVE_F0_VERIFICATION_REPORT.md` — Pass/Fail table for `F0-1..F0-6` with exact numeric readouts, T4 O₂ wall-clock ratio, merged PR URLs, and final `<FULL_SHA>`.
2. `wave_f0_summary.csv` — machine-readable per-gate & per-arm metrics.
3. `wave_f0_sha256_manifest.txt` — SHA-256 checksums for all committed summary artifacts + canonical production `@sha256:...` digest, `campaign-wavef0-*` tag, `gputest-wavef0-*` digest, and `ecr_guard.py` pass/reject dry-run output.
4. **STOP:** Do not begin Stage 1 (`PR-B1/B2`, `PR-C1/C2`, `PatchTableV2` calibration) or `Wave F1` until the `Wave F0` bundle is reviewed.
