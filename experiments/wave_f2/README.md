# Cycle 8 Wave F2 — Commensal-Aware `PatchTableV2`, C++ `SPAT-08/09/03` Lean-Snapshot Microscopy & `B4 v2` Harness

Bounded CPU-Spot harness for Cycle 8 **Wave F2**. Every sub-wave enforces the fractional ceiling of **`<= 150` CPU arms per AWS Batch submission**, Stage-0 matched-DtN oxygen regimes (canonical hash `7bfe901346d98657`; all 4 legacy Neumann presets rejected fail-closed), decoupled `C¹` mucus barrier weights (`inner_penetration`, `outer_retention`; zero deprecated `mucus_accessibility`), `sparse_microcolony_occupancy` coupling, post-`Wave F1` `t_unit_patch_mol_m3` JSON injection (`CALIBRATED_POST_WAVE_F1`), Cycle-3 reaction-clip conservation (`all_species_clip_to_flux_max <= 1e-4`), `biosafety_scope_boundaries`, and fail-closed `ecr_guard.verify_archival_ecr_image()`.

## Bounded Sub-Wave Partition (`<= 150` CPU Arms Each)

| Sub-Wave | Scope & Calibration Design | Statistical Tier | Arms | Ceiling | Est. CPU-h (`bio_dt = 60 s`) |
| --- | --- | --- | ---: | ---: | ---: |
| `F2a_knots_anoxic` | `PatchTableV2` demographic knots (`anoxic`, 3 strata × 5 supply knots × `n = 10` seeds) | Tier-2 calibration (`n = 10`/knot) | 150 | `<= 150` | 8.250 |
| `F2a_knots_healthy_dtn` | `PatchTableV2` demographic knots (`tissue_robin_healthy_dtn`, 3 × 5 × `10`) | Tier-2 calibration (`n = 10`/knot) | 150 | `<= 150` | 8.250 |
| `F2a_knots_antibiotic_dtn` | `PatchTableV2` demographic knots (`tissue_robin_antibiotic_dtn`, 3 × 5 × `10`) | Tier-2 calibration (`n = 10`/knot) | 150 | `<= 150` | 8.250 |
| `F2a_knots_inflamed_dtn` | `PatchTableV2` demographic knots (`tissue_robin_inflamed_dtn`, 3 × 5 × `10`) | Tier-2 calibration (`n = 10`/knot) | 150 | `<= 150` | 8.250 |
| `F2a_knots_val_colicin` | 4 held-out geometric-midpoint knots (`supply_mult ∈ {0.35, 0.71, 1.41, 2.83}`, `40` arms) + colicin-kernel arms (`90` arms, post-`Wave F1` `t_unit_patch`) | Tier-2 calibration (`n = 10`/knot) | 130 | `<= 150` | 7.150 |
| `F2b_spat_microscopy` | C++ Layer-2 lean-snapshot microscopy (`6` conditions × `n = 10` seeds; `30 B` `LeanAgentRecord` + `18 B` `LeanLatticePatchRecord` for `SPAT-08/09/03`) | Tier-1 microscopy (`n = 10`/cond) | 60 | `<= 150` | 3.300 |
| `F2c_b4_v2_paired` | Paired `ColE2` producer vs clean `kill_null` (`layer2.colicin_enabled = false`, unchanged BtuB/initial strains) under Stage-0 DtN O₂ + `C¹` mucus + `sparse_microcolony_occupancy` + post-`Wave F1` `t_unit_patch` (`48 h`) | Tier-2 paired (`n = 20` pairs) | 40 | `<= 150` | 4.400 |
| **Total (base)** | **7 bounded sub-waves** | Tier-1 / Tier-2 | **830** | **`<= 150`/wave** | **47.850** |

*Optional extended PR-C robustness sub-waves (invoked explicitly via `--sub-waves`, outside the 7-wave `830`-arm base default): `F2b_uniform_z_control` (`40` CPU-Spot arms: `n = 20` paired seeds × `2` conditions `healthy_distal_uniform_z` / `inflamed_distal_uniform_z`, depth-uniform `layer2.live_immigration_z_slab_fraction = 1.0` across the `150 um` mucus slab) and `F2a_colicin_robustness_90` (`90` CPU-Spot arms: `3` strata × `s ∈ {0.25, 4.0}` `healthy_dtn` [`60`] + `3` strata × `s = 1.0` `antibiotic_dtn` [`30`], `n = 10` seeds/knot, post-Wave-F1 `t_unit_patch`).*

*Adaptive escalation (`plan-adaptive-escalation`): any knot with empirical `CV > 0.21` receives `+4` (`0.21 < CV <= 0.24`) or `+5` (`CV > 0.24`) deterministic extra seeds, automatically chunked into `F2a_escalation_batch_01`, `F2a_escalation_batch_02`, … (`<= 150` arms each). CPU-hour estimates scale inversely with `bio_dt_s` (`x4` at `15 s`, `x12` at `5 s`). Until Wave F0 signs off on `bio_dt`, manifests carry `pending_wave_f0_lock: true` unless `--wave-f0-signed-bio-dt` is passed.*

## Hard Guardrails & Scope Boundaries

- **Zero quarantined Track C constants** anywhere in `experiments/wave_f2/`.
- **Post-Wave-F1 `t_unit_patch_mol_m3` injection only:** `F2a_knots_val_colicin`, `F2c_b4_v2_paired`, and `PatchTableV2` assembly strictly require a verified post-`Wave F1` JSON artifact carrying `t_unit_recalibration_status == "CALIBRATED_POST_WAVE_F1"` and `gate_passed == true`.
- **Serialized `biosafety_scope_boundaries` in every manifest JSON:**
  `{"conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}`.
- **Off-sandbox `.czi` PSF scope boundary (`F2b_spat_microscopy`):** The `54.81 GB` raw `.czi` confocal PSF archive is outside sandbox scope (`SPAT-DS-01` and `SPAT-DS-02` remain protocol-capped). `F2b` evaluates C++ Layer-2 packed `30 B` `LeanAgentRecord` and `18 B` `LeanLatticePatchRecord` snapshots through `gut_ibm_tools.forward_ops.lean_snapshot.score_lean_snapshot_spat08_spat09_spat03()` under the nominal `DUNCAN_2021_150UM_CONFIG` optical sectioning model.
- **C++ `F2b` lean-snapshot writer wiring:** `MucusSegment::init()` (`src/layer2/segment.cpp`) and `MucusSegment::run()` (`src/layer2/segment_io.cpp`) are wired directly to `gutibm::write_lean_microscopy_snapshot()` (`src/layer2/segment_microscopy_io.cpp`), driven by strictly parsed `layer2.lean_snapshot_file`, `layer2.lean_snapshot_interval_steps`, and optional `layer2.lean_snapshot_*` geometry/compression keys (`src/io/config_json.cpp`, `src/io/input_parser.cpp`). Each `F2b` arm configures four spatially distributed live audit patches (`layer2.audit.patch_indices`, `halt_on_exceed: false`) so `MucusSegment::init()` executes non-default QSSA dynamics and populates live-slot agent and radial z-profile records; checkpoint resume prunes superseded `/snapshots/step_NNNNNN` groups beyond the restored step (`prune_lean_microscopy_snapshots_after()`). Non-HDF5 builds fail closed on `MucusSegment::init()` when `lean_snapshot_file` is set, and `manifest_f2b_spat_microscopy.json` reports `cpp_lean_snapshot_writer_wiring_required: false`.

## Fail-Closed Acceptance Gates

1. **Prelaunch (`validate_f2_prelaunch`):** `1 <= total_arms <= 150`, strict C++ `ConfigJson` key allowlist (non-parser metadata isolated under `_`-prefixed keys), canonical `oxygen_preset_hash == "7bfe901346d98657"`, all 4 legacy Neumann presets rejected, `validate_campaign_numerics()` passing on 100% of arm JSONs, zero `mucus_accessibility`, exact `biosafety_scope_boundaries`, `bio_dt_s ∈ {60, 15, 5}`, post-`Wave F1` `t_unit_patch` provenance where required, and live `ecr_guard.verify_archival_ecr_image()` unless `--skip-aws`.
2. **`PatchTableV2` Lock Gate (`patch_table_gate.py`):** Validates `data/patch_table_v2_locked.json` against live `data/patch_table_v2_schema_v2.json` (`Draft202012Validator` + builtin fallback), verifying uniform `bio_dt_s` across seed outputs and Wave F0 signoff, `n >= 10` per knot, `ci95_rel_half_width_pct <= 15.0%`, adaptive escalation flag if `CV > 0.21` (with explicit `completed_seeds` or `--results-dir` required for follow-up escalations with `n > 10`), 4 held-out midpoint log-linear interpolation error `<= 15.0%` on both `K_micro` and `mu_gross`, `INV-A2` `K_micro(exposed) >= K_micro(crypt)`, RFC-amended end-of-step O₂ closure (`max_terminal_o2_negative_cells == 0`, `max_delivery_infeasible_steps == 0`, and `strict_zero_reaction_clip_violations == 0`; intermediate sub-step `negative_o2_excursions` under high-demand `inflamed_dtn` are logged diagnostically rather than hard-gated), `max_all_species_clip_to_flux_ratio <= 1e-4`, `wave_f0_signed_pass == true`, immutable `ecr_archival_tag`, `oxygen_preset_hash == "7bfe901346d98657"`, and `0` supercritical Layer-2 → Layer-3 takeovers (`<= 0.05` whole-colon `1e8` ceiling) plus `0` mucosal-collapse failures (`terminal_mucosa_frac_of_1e8 >= 1e-3`, `terminal_raw_focal_mucosa_cells >= 100`) with matching executed `patch_table_sha256` provenance across `>= 10` coupled seeds.
3. **`F2b` Microscopy (`evaluate_f2b_spat_microscopy`):** Calls `score_lean_snapshot_spat08_spat09_spat03()` directly across `n >= 10` seeds/condition with domain-bounded CIs (Wilson / logit-bootstrap on `[0, 1]` proportions; log / percentile bootstrap on positive ratios and depths; `0` out-of-bounds CIs), fail-closed pairwise trajectory-uniqueness guards (`min_{i<j} ||v_i - v_j||_inf > 1e-12`), and Holm-Bonferroni correction across contrasts, failing closed unless all three target gates (`SPAT-08`, `SPAT-09`, `SPAT-03`) are evaluated and pass (or paired-seed `SPAT-08`/`SPAT-09` gates for `--sub-wave F2b_uniform_z_control`).
4. **`F2c` `B4 v2` (`evaluate_f2c_b4_v2`):** Tier-2 `n = 20` paired `Δf_C = f_C(ColE2) - f_C(kill_null)` with two-sided 95% Student-t + seeded percentile bootstrap CIs, Wilcoxon signed-rank test, Holm-Bonferroni family-wise adjustment, TOST equivalence bounds, Wilson proportion CI, and fail-closed pairwise trajectory-uniqueness verification (`min_{i<j} |x_i - x_j| > 1e-12` across distinct seeds).

## CLI Usage

```bash
# 1. Offline dry-run validation (requires post-Wave-F1 t_unit_patch JSON for full 7 sub-waves)
python3 experiments/wave_f2/orchestrate.py dry-run \
  --bio-dt-s 60.0 \
  --t-unit-patch-json /path/to/t_unit_patch_post_wave_f1.json

# 2. Generate bounded sub-wave manifests (offline mode)
python3 experiments/wave_f2/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f2_out \
  --bio-dt-s 60.0 \
  --t-unit-patch-json /path/to/t_unit_patch_post_wave_f1.json \
  --skip-aws

# 3. Generate deterministic adaptive escalation batches for knots with CV > 0.21
python3 experiments/wave_f2/orchestrate.py plan-adaptive-escalation \
  --output-dir /tmp/wave_f2_escalation \
  --knot-cv-json /path/to/knot_cvs.json \
  --bio-dt-s 60.0 \
  --skip-aws

# 4. Fail-closed prelaunch validation (enforces live ecr_guard without --skip-aws)
python3 experiments/wave_f2/orchestrate.py validate-prelaunch \
  --manifest /tmp/wave_f2_out/manifest_f2c_b4_v2_paired.json \
  --config-root /tmp/wave_f2_out \
  --skip-aws

# 5. Validate locked PatchTableV2 against Schema v2 + 10-seed coupled takeover check
python3 experiments/wave_f2/orchestrate.py validate-patch-table \
  --patch-table data/patch_table_v2_locked.json \
  --coupled-takeover-json /path/to/coupled_takeover_10seeds.json \
  --require-coupled-takeover

# 6. Evaluate F2b (SPAT-08/09/03 or F2b_uniform_z_control) or F2c (B4 v2 paired) outputs
python3 experiments/wave_f2/orchestrate.py evaluate --wave F2b --arms-index /path/to/f2b_index.json
python3 experiments/wave_f2/orchestrate.py evaluate --wave F2b --sub-wave F2b_uniform_z_control --arms-index /path/to/f2b_uz_index.json
python3 experiments/wave_f2/orchestrate.py evaluate --wave F2c --arms-index /path/to/f2c_index.json
```
