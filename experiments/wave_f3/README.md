# Cycle 8 Wave F3: Integrated Layer-3 Held-Out Validation Suite, Demographic Null, Global Sensitivity & Wave F3d Lysogen Campaign

This package implements the **Cycle 8 `Wave F3`** Layer-3 campaign harness (`F3a`–`F3c` plus the host-matched `220`-arm **`Wave F3d` Lysogen Campaign**) for `bckirkup/GutModelBacteriocins`:

- **`configs.py`**: Pre-declared **Train vs. Held-Out partition** (`benchmark_partition_manifest.json`) across Pillar 2 (`MUC-QPCR-02/03`, `MUC-16S-01/05`), Pillar 3 (`TR-12`, `HOST-ECO-01`), Pillar 4 (`LONG-01/02/08`, `KIN-COL-09/10/11`), Train diagnostics (`LONG-04/06/07`), coupled multi-host `COL-07` (`cohousing_n_hosts = 3`, `coprophagy_transfer_rate_per_day = 0.2`, `coprophagy_bolus_cells = 6.0e6`, `coprophagy_pellet_halflife_h = 12.0`, Mouse 0 = `C`, Mouse 1 = `R`, Mouse 2 = `S`, `cohousing_coupling_implemented = true`, promoted into `ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS` while transparently documenting `source_depth = "Abstract-Only (Paywalled)"`), `PurgeProtocol` (`lumen_only`, `coordinated_mucosal_flush` with `f_ecoli_post_purge = 0.02`, plus a paired **`n = 20` mechanical-only purge negative control** with `f_ecoli_post_purge = -1.0` holding `f_ecoli` at baseline), the matched **3-parameter demographic-null baseline**, and the **`220`-arm host-matched `Wave F3d` Lysogen Campaign** (`is_lysogen = true` on the target/competitor strain `type == 1` across `11` cells × `n = 20` paired seeds). Emits strict C++ `InputParser::parse`-compatible flat-key JSON (`bio_dt`, `total_time`, `closure.enforce_reaction_clip`) and enforces `per_benchmark_cost_override_prohibited = true`.
- **`manifests.py`**: Strict provenance-gated manifest generator requiring explicit `--patch-table-v2` (Schema v2 `format_version=4` path/SHA-256), `--t-unit-artifact` (`CALIBRATED_POST_WAVE_F1` JSON), and `--prophage-artifact` (`wave_f4b_prophage_hazard_handoff.v1`, `CALIBRATED_POST_WAVE_F4` JSON) plus optional `--f4a-artifact` (defaulting to the locked `Wave F4a` murine readout) and explicit SHA-256 pins before setting `ready_for_launch = true` (`--dry-run-fixture` is tagged `NOT_FOR_PRODUCTION`). Partitions all `608` arms into `6` bounded CPU-Spot sub-waves strictly `<= 150` arms each, enforces `ecr_guard`, `validate_campaign_numerics`, `bio_dt <= 60.0 s`, and serializes all 4 `biosafety_scope_boundaries` keys and locked `F4b`/`F4a` provenance into every config, sub-wave manifest, and `wave_f3_index.json`.
- **`sensitivity.py`**: Deterministic seeded **Latin-Hypercube Sampling (`>= 50` draws, default `64`)** propagating `PatchTableV2` `KnotStat` SEs onto active C++ Layer-3 simulator parameters (`patch_supply_scale` -> regional `layer3.{cecum,transverse,descending}_patch_supply_scale` and `eco_patch_shed_base_per_h`), `T_unit_patch` 95% bootstrap CI bounds, and frozen mechanistic uncertainty bounds (**12 active Layer-3 simulator parameters** on non-lysogenic `F3c` arms—the vacuous `prophage_inducible_hazard_per_s` dead knob is stripped per `ADV-050` so `F3c` has zero `PRCC = 0` dead axes), together with rank-based **`PRCC`** (Holm-adjusted p-values & bootstrap CIs), variance-based **`Sobol` first/total-order indices**, and collinearity **`VIF`** auditing (`ADV-036`).
- **`evaluators.py`**: Direct integration with `PR-C2` `gut_ibm_tools.forward_ops` and `gut_ibm_tools.pellet_observation`, bounded Wilson / Clopper-Pearson / logit-bootstrap `[0, 1]` proportion CIs, fail-closed **pairwise trajectory-uniqueness guard** (`min_{i<j} |x_i - x_j| > 1e-12` across distinct seeds), **finite-pick binomial `1%`-LOD** operators (`COL-07`, `LONG-01`) + **`1-cell/sliver` left-censoring**, mechanical-only purge control scoring, strict prelaunch dead-knob & `F3d` verification, and the full **`evaluate_wave_f3d_lysogen`** evaluator (asserting `ChainLedger` conservation `<= 1e-12`, `0` prophage deaths routed into colicin bursts, non-zero `prophage_lytic_deaths_cum` for `h > 0` and `0` for `h = 0`, pairwise trajectory uniqueness, and paired Holm-Bonferroni + TOST `±0.398 log10` contrasts across D1–D4).
- **`orchestrate.py`**: Non-destructive CLI with `generate-manifests`, `validate-prelaunch`, `evaluate`, `evaluate-f3d`, and `analyze-sensitivity` subcommands.

## Bounded Sub-Waves (`<= 150` CPU-Spot Arms Each) & Arm-Count Reconciliation

| Sub-Wave | Arms | Contents |
|---|---:|---|
| `F3a_primary_heldout` | 91 | Held-out Pillar 2/3/4 (`LONG-01/02/08`, `MUC-*`, `HOST-ECO-01`, `TR-12`, `KIN-COL-09/10/11`) + 6 coupled 3-mouse co-housed `COL-07` cages (`source_depth = "Abstract-Only (Paywalled)"`) + 10 Train diagnostic (`LONG-04/06/07`, excluded from held-out tally) |
| `F3b_null_and_purge` | 131 | 91 matched 3-parameter demographic-null arms (identical host presets, seeds, and `COL-07` co-housing/coprophagy coupling with `colicin_enabled = false`) + 40 `PurgeProtocol` arms (`20` `lumen_only` with `f_ecoli_post_purge = -1.0`, `20` `coordinated_mucosal_flush` with `f_ecoli_post_purge = 0.02`) |
| `F3b_purge_controls` | 20 | `20` paired **mechanical-only purge negative control** arms (`MUC-16S-05` / `PurgeProtocol`, `protocol = "coordinated_mucosal_flush"`, `f_ecoli_post_purge = -1.0` holding baseline `f_ecoli`, paired on seeds `830800..830819` with `F3b_null_and_purge`; split into its own sub-wave to respect the `<= 150`-arm AWS Batch array ceiling) |
| `F3c_global_sensitivity` | 146 | `64` deterministic LHS draws (`>= 50`, **12 active Layer-3 parameters**—dead prophage knob stripped on non-lysogenic strains) × 2 single-host regimes (`human_mri_v2` & `murine_conventional_spf`) + `18` coupled 3-mouse `COL-07` coprophagy coupling sensitivity draws |
| `F3d_human_lysogen` | 140 | Host-matched human `90 d` (`human_mri_v2`, `is_lysogen = true` on target strain `type == 1`, paired seeds `834100..834119`, `n = 20`/cell): **D1** (`60` arms: `0.0`, `1.20000e-7 s^-1` `F4b` `1 uM` shielded, `1.83305e-7 s^-1` `F4b` `1 pM` unshielded) + **D3** (`40` arms: `PRO-04` `5x` `9.16524e-7 s^-1`, `11x` `2.01635e-6 s^-1`) + **D4** (`40` arms: `F4b` `CI95` low `1.72319e-7 s^-1`, high `1.93950e-7 s^-1`) |
| `F3d_murine_lysogen` | 80 | Host-matched murine `30 d` (`murine_strep_spf`, `is_lysogen = true` on target strain `type == 1`, paired seeds `834200..834219`, `n = 20`/cell): **D2** (`80` arms: `0.0` control, `2.000e-6 s^-1` `F4a` murine `1 uM` shielded, `2.166e-6 s^-1` `F4a` murine `1 pM` unshielded, `1.83305e-7 s^-1` human `1 pM` comparator quantifying the `11.8x` cross-host scale gap) |
| **Total (`F3a`–`F3c` / `F3d` / All)** | **608** | **`388`** `F3a`–`F3c` (`91 + 131 + 20 + 146`) + **`220`** `F3d` (`140 + 80`) = **`608` arms** across `6` sub-waves (max sub-wave = `146 <= 150`) |

### `368` vs `374` Historical Arm-Count Reconciliation

- Pre-PR-D `F3a`–`F3c` generated exactly **`368` arms** (`91` `F3a_primary_heldout` + `131` `F3b_null_and_purge` + `146` `F3c_global_sensitivity`).
- An earlier stale **`374`** figure in pre-graduation documentation reflected single-host `COL-07` replicate counts (`+3` mechanistic in `F3a` and `+3` demographic-null in `F3b`) before `COL-07` graduated to `6` coupled 3-mouse co-housed cages (`91` and `131` arms respectively).
- Adding the `20`-arm `F3b_purge_controls` negative control brings `F3a`–`F3c` from `368` to **`388` arms**, and adding the `220`-arm `Wave F3d` lysogen campaign (`140 + 80`) brings the full Wave F3 campaign to **`608` arms**, reconciled explicitly in `wave_f3_index.json` (`arm_count_breakdown`).

## Hard Quarantines & Biosafety Scope Boundaries

- Retracted (`Mailhe 2018`) and unreviewed preprint (`Pasqualini 2023`, `Shoemaker 2023`) citations are excluded.
- `WS2A-ColB-FepA` is quarantined as `EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL` and cannot be scored as a positive control.
- `t_unit_patch_mol_m3` and `prophage_inducible_hazard_per_s` are injected strictly from upstream locked calibration JSON artifacts (never hardcoded legacy constants).
- Every arm config, sub-wave manifest, and `wave_f3_index.json` serializes the canonical 4-key `biosafety_scope_boundaries`:
  `{"secondary_amplification_modeled_layer3": false, "conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}`.

## CLI Quick Reference

```bash
# Offline dry-run manifest generation across all 6 sub-waves (608 arms, tagged NOT_FOR_PRODUCTION)
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f3_out --dry-run-fixture --skip-aws

# Prelaunch fail-closed verification
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py validate-prelaunch \
  --manifest /tmp/wave_f3_out/manifest_f3d_human_lysogen.json \
  --config-root /tmp/wave_f3_out --allow-dry-run-fixture --skip-aws

# Evaluate Wave F3 outputs against PR-C2 forward_ops & demographic-null baseline
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py evaluate \
  --suite-inputs /path/to/suite_inputs.json --output /path/to/wave_f3_eval.json

# Evaluate Wave F3d lysogen campaign (ChainLedger, burst routing, uniqueness, Holm-Bonferroni & TOST)
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py evaluate-f3d \
  --f3d-inputs /path/to/f3d_inputs.json --output /path/to/wave_f3d_eval.json --require-complete-design

# Run PRCC / Sobol / VIF global sensitivity audit
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py analyze-sensitivity \
  --sensitivity-inputs /path/to/sensitivity_inputs.json --output /path/to/wave_f3_sensitivity.json
```
