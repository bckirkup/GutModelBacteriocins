# Cycle 7 Wave F1 — Track D *In Vitro* Harness & `T_unit_patch` Bootstrap Refit

Bounded CPU-Spot harness for Cycle 7 **Wave F1** (Track D *in vitro* validation and post-Wave-F1 `T_unit_patch` recalibration). All sub-waves enforce the fractional ceiling of **`<= 150` CPU arms per sub-wave**, locked Track D physics pins, Cycle-3 reaction-clip conservation checks, `ADV-035` biosafety scope boundaries, and fail-closed archival ECR digest checks.

## Sub-Wave Arm Counts & Conservative CPU-Hour Budgets (`bio_dt = 60 s`)

| Sub-Wave | Benchmarks Included | Statistical Tier | Arms | Ceiling | Est. CPU-h (`c6i.large`) |
| --- | --- | --- | ---: | ---: | ---: |
| `F1a_core` | `COL-01` Robin B₁₂ titration (`{1 pM, 3 nM, 44.3 nM, 1 uM}`, `+8 h` `0.5%` pulse, `72 h`, `4 x 2 x 10 = 80`) + `hetero60` spatial heterogeneity (`2 x 10 = 20`) | Tier-1 (`n = 10`) | 100 | `<= 150` | 20.8 |
| `F1a_groupb` | `TR-12` washout-coupled Robin turnover gradient (`D in {0.0333, 0.15, 0.40, 0.60} h^-1`, `4 x 2 x 10 + 10` uncoupled `D = 0.60 h^-1` control = `90`) + Low-Fe Group B sensitivity bounds (`ColIa` on `CirA` = `20`; `ColB` on `FepA` using Payne 1997 `Kd = 185 +/- 45 nM` / `FeEnt Kd = 24 +/- 8 nM` = `40`; non-prophage only) | Tier-1 (`n = 10`) | 150 | `<= 150` | 12.0 |
| `F1b` | `COL-04` closed-batch M9 (`C0 = 10 mM`, `N0 = 1,000`, `D = 0`, `24 h`: `0.5%` & `1.0%` at Tier-2 `n = 20`/arm = `80`; `2.0%` & `50%` at Tier-1 `n = 10`/arm = `40`) + `COL-05` 30-min exogenous `ColE2` filtrate (`10`) + `COL-06` 2D lattice static vs mixed (`20`) | Tier-2 (`n = 20`) & Tier-1 (`n = 10`) | 150 | `<= 150` | 11.2 |
| **Total** | **All Wave F1 Track D *in vitro* arms** | Tier-1 / Tier-2 | **400** | **`<= 150`/wave** | **44.0** |

*CPU-hour estimates scale inversely with `bio_dt_s` (`x4` at `15 s`, `x12` at `5 s`). Until Wave F0 signs off on `bio_dt`, manifests carry `pending_wave_f0_lock: true` unless `--wave-f0-signed-bio-dt` is supplied.*

## Hard Guardrails & Permanent Exclusions

- **Zero quarantined Track C literals** anywhere in `experiments/wave_f1/`.
- **Serialized `ADV-035` biosafety scope boundaries** embedded in every manifest JSON:
  `{"conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}`.
- **Permanent exclusions:** `WS2A-ColB-FepA` (`EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL`), `Mailhe 2018` (`EXCLUDED_RETRACTED`), `Pasqualini 2023` & `Shoemaker 2023` (`EXCLUDED_UNREVIEWED_PREPRINT`).

## Go / No-Go Exit Criteria

1. **Prelaunch (`validate_f1_prelaunch`):** `total_arms <= 150`, `biosafety_scope_boundaries` exact match, `bio_dt in {60, 15, 5}`, `validate_campaign_numerics()` & `validate_locked_physics_pins()` pass on 100% of arm JSONs, and `ecr_guard.verify_archival_ecr_image()` passes on non-`--skip-aws` launches.
2. **Conservation & Completion (`evaluate_f1a` / `evaluate_f1b`):** 100% of arms pass `validate_hdf5_species_conservation()` (`clip/flux <= 1e-4`, `0` negative O₂ excursions) and terminate with `termination_reason_code == 0` (`horizon_reached`).
3. **`T_unit_patch` Recalibration (`t_unit_patch_refit.py`):** Emits `t_unit_recalibration_status = "CALIBRATED_POST_WAVE_F1"` **only** when `n_arms >= 6`, `B >= 2,000` seeded bootstrap resamples give `ci95_ratio <= 1.5`, `btub_log_rmse <= 0.15`, and 100% arm conservation/completion hold; otherwise fails closed with `"REJECTED_GATE_FAILED"`.

## Prelaunch CLI Commands

```bash
# 1. Offline dry-run verification (tentative bio_dt = 60 s, pending Wave F0 lock)
python3 experiments/wave_f1/orchestrate.py dry-run --bio-dt-s 60.0

# 2. Generate bounded sub-wave manifests (offline check mode)
python3 experiments/wave_f1/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f1_out \
  --bio-dt-s 60.0 \
  --skip-aws

# 3. Generate signed-off manifests once Wave F0 locks bio_dt and archival ECR image is ready
python3 experiments/wave_f1/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f1_signed \
  --wave-f0-signed-bio-dt 60.0 \
  --image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:<64-hex>

# 4. Prelaunch validation gate (enforces live ecr_guard without --skip-aws)
python3 experiments/wave_f1/orchestrate.py validate-prelaunch \
  --manifest /tmp/wave_f1_signed/manifest_f1a_core.json \
  --config-root /tmp/wave_f1_signed \
  --require-signed-bio-dt

# 5. Post-F1a T_unit_patch bootstrap calibration
python3 experiments/wave_f1/orchestrate.py refit-t-unit \
  --arms-index /path/to/f1a_calibration_index.json \
  --output /path/to/t_unit_patch_post_wave_f1.json

# 6. Evaluate F1a / F1b outputs
python3 experiments/wave_f1/orchestrate.py evaluate --wave F1a --arms-index /path/to/f1a_outputs.json
python3 experiments/wave_f1/orchestrate.py evaluate --wave F1b --arms-index /path/to/f1b_outputs.json
```
