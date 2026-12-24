# Cycle 7 Wave F1 — Track D *In Vitro* Harness & `T_unit_patch` Bootstrap Refit

Bounded CPU-Spot harness for Cycle 7 **Wave F1** (Track D *in vitro* validation and post-Wave-F1 `T_unit_patch` recalibration). Every sub-wave enforces **`<= 150` CPU arms and `<= 40.0` estimated CPU-hours**, locked Track D physics pins, Cycle-3 reaction-clip conservation checks, `ADV-035` biosafety scope boundaries, and fail-closed archival ECR digest checks.

## Signed regime-stratified `bio_dt` lock

The signed 27/27 Wave F0 readout in PR #613 locks `wave_f0_bio_dt_lock.v1`:

| Regime | Criterion | Locked `bio_dt` |
|---|---|---:|
| `low_D` | `D <= 0.1 h^-1` | `60.0 s` |
| `high_D` | `D > 0.1 h^-1` | `15.0 s` |

Wave F1 uses this policy by default and records `pending_wave_f0_lock: false`. `--bio-dt-s` remains an explicit scalar override for controlled sensitivity audits, but is not the default launch policy.

## Bounded sub-wave budgets under the signed lock

| Sub-wave | Contents | Arms | `bio_dt` values | Est. CPU-h |
|---|---|---:|---|---:|
| `F1a_core_part1` | First 40 `COL-01` Robin B₁₂ titration arms (`72 h`) | 40 | `15 s` | 38.400 |
| `F1a_core_part2` | Remaining 40 `COL-01` Robin B₁₂ titration arms (`72 h`) | 40 | `15 s` | 38.400 |
| `F1a_core_hetero` | `hetero60` spatial heterogeneity calibration (`2 x 10 = 20`, `24 h`) | 20 | `15 s` | 6.400 |
| `F1a_groupb_part1` | All 80 washout-coupled `TR-12` turnover-gradient arms (`D in {0.0333, 0.15, 0.40, 0.60} h^-1`) | 80 | `60 s` at `D=0.0333`; `15 s` otherwise | 20.800 |
| `F1a_groupb_part2` | 10 uncoupled `TR-12` `D=0.60 h^-1` controls + 60 low-Fe Group B sensitivity arms | 70 | `15 s` | 22.400 |
| `F1b` | `COL-04` closed batch (120), `COL-05` exogenous filtrate (10), `COL-06` lattice coexistence (20), all `D=0` | 150 | `60 s` | 11.217 |
| **Total** | **Unchanged 400 Wave F1 arm specifications** | **400** | **230 at `15 s`; 170 at `60 s`** | **137.617** |

The split changes only submission boundaries. Arm IDs, seeds, benchmark specifications, downstream `t_unit_patch_refit.py` inputs, and `evaluators.py` aggregation semantics are preserved across the full 400-arm Wave F1 population.

## Hard guardrails & permanent exclusions

- **Zero quarantined Track C literals** anywhere in `experiments/wave_f1/`.
- **Serialized `ADV-035` biosafety scope boundaries** embedded in every manifest JSON:
  `{"conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}`.
- **Permanent exclusions:** `WS2A-ColB-FepA` (`EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL`), `Mailhe 2018` (`EXCLUDED_RETRACTED`), `Pasqualini 2023` & `Shoemaker 2023` (`EXCLUDED_UNREVIEWED_PREPRINT`).
- **Wave F2, F3, and F4 are outside this harness** and remain at the low-dilution/mucosal `bio_dt = 60.0 s` lock.

## Go / No-Go exit criteria

1. **Prelaunch (`validate_f1_prelaunch`):** `total_arms <= 150`, `estimated_cpu_hours <= 40.0`, exact `biosafety_scope_boundaries`, per-arm `bio_dt` equal to the signed regime lock (or a deliberately recorded scalar override when `--require-signed-bio-dt` is not enforced), `validate_campaign_numerics()` and `validate_locked_physics_pins()` on 100% of arm JSONs, and `ecr_guard.verify_archival_ecr_image()` on non-`--skip-aws` launches.
2. **Conservation & completion (`evaluate_f1a` / `evaluate_f1b`):** 100% of arms pass `validate_hdf5_species_conservation()` (`clip/flux <= 1e-4`, `0` negative O₂ excursions) and terminate with `termination_reason_code == 0` (`horizon_reached`).
3. **`T_unit_patch` recalibration (`t_unit_patch_refit.py`):** emits `t_unit_recalibration_status = "CALIBRATED_POST_WAVE_F1"` only when `n_arms >= 6`, `B >= 2,000` seeded bootstrap resamples give `ci95_ratio <= 1.5`, `btub_log_rmse <= 0.15`, and 100% arm conservation/completion hold; otherwise fails closed with `"REJECTED_GATE_FAILED"`.

## Prelaunch CLI commands

```bash
# 1. Offline dry-run verification using the signed regime-stratified lock
python3 experiments/wave_f1/orchestrate.py dry-run

# 2. Generate bounded sub-wave manifests (offline check mode)
python3 experiments/wave_f1/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f1_out \
  --skip-aws

# 3. Generate launch manifests once the archival ECR image is ready
python3 experiments/wave_f1/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f1_signed \
  --image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:<64-hex>

# 4. Optional controlled scalar sensitivity override (not the default policy)
python3 experiments/wave_f1/orchestrate.py dry-run --bio-dt-s 60.0

# 5. Prelaunch validation gate (enforces live ecr_guard without --skip-aws)
python3 experiments/wave_f1/orchestrate.py validate-prelaunch \
  --manifest /tmp/wave_f1_signed/manifest_f1a_core_part1.json \
  --config-root /tmp/wave_f1_signed \
  --require-signed-bio-dt

# 6. Offline sub-wave budget audit
python3 experiments/wave_f0/audit_wave_f1_bio_dt.py --format markdown

# 7. Post-F1a T_unit_patch bootstrap calibration
python3 experiments/wave_f1/orchestrate.py refit-t-unit \
  --arms-index /path/to/f1a_calibration_index.json \
  --output /path/to/t_unit_patch_post_wave_f1.json

# 8. Evaluate F1a / F1b outputs across all relevant sub-waves
python3 experiments/wave_f1/orchestrate.py evaluate --wave F1a --arms-index /path/to/f1a_outputs.json
python3 experiments/wave_f1/orchestrate.py evaluate --wave F1b --arms-index /path/to/f1b_outputs.json
```
