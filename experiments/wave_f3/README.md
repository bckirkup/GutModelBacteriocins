# Cycle 8 Wave F3: Integrated Layer-3 Held-Out Validation Suite, Demographic Null & Global Sensitivity Pipeline

This package implements the **Cycle 8 `Wave F3`** Layer-3 campaign harness for `bckirkup/GutModelBacteriocins`:

- **`configs.py`**: Pre-declared **Train vs. Held-Out partition** (`benchmark_partition_manifest.json`) across Pillar 2 (`MUC-QPCR-02/03`, `MUC-16S-01/05`), Pillar 3 (`TR-12`, `HOST-ECO-01`), Pillar 4 (`LONG-01/02/08`, `KIN-COL-09/10/11`), Train diagnostics (`LONG-04/06/07`), coupled multi-host `COL-07` (`cohousing_n_hosts = 3`, `coprophagy_transfer_rate_per_day = 0.2`, `coprophagy_bolus_cells = 6.0e6`, `coprophagy_pellet_halflife_h = 12.0`, Mouse 0 = `C`, Mouse 1 = `R`, Mouse 2 = `S`, `cohousing_coupling_implemented = true`, promoted into `ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS` while transparently documenting `source_depth = "Abstract-Only (Paywalled)"`), and `PurgeProtocol`, plus the matched **3-parameter demographic-null baseline** (neutral OU demography, `guild_partition_alpha = 0.0`, colicin killing disabled) on identical host presets and random seeds. Emits strict C++ `InputParser::parse`-compatible flat-key JSON (`bio_dt`, `total_time`, `closure.enforce_reaction_clip`) and enforces `per_benchmark_cost_override_prohibited = true` (one frozen global vector across all Train and Held-Out benchmarks).
- **`manifests.py`**: Strict provenance-gated manifest generator requiring explicit `--patch-table-v2` (Schema v2 `format_version=4` path/SHA-256), `--t-unit-artifact` (`CALIBRATED_POST_WAVE_F1` JSON), and `--prophage-artifact` plus explicit SHA-256 pins (`wave_f4b_prophage_hazard_handoff.v1`, `CALIBRATED_POST_WAVE_F4` JSON) before setting `ready_for_launch = true` (an offline `--dry-run-fixture` mode is tagged `NOT_FOR_PRODUCTION`). Partitions all runs into bounded CPU sub-waves strictly `<= 150` arms each (`F3a_primary_heldout`: 91 arms, `F3b_null_and_purge`: 131 arms, `F3c_global_sensitivity`: 146 arms = 64 single-host LHS draws x 2 regimes + 18 coupled 3-mouse `COL-07` coprophagy coupling sensitivity draws), enforces `ecr_guard`, `validate_campaign_numerics`, `bio_dt <= 60.0 s`, and serializes `biosafety_scope_boundaries`.
- **`sensitivity.py`**: Deterministic seeded **Latin-Hypercube Sampling (`>= 50` draws)** propagating `PatchTableV2` `KnotStat` SEs onto active C++ Layer-3 simulator parameters (`patch_supply_scale` -> regional `layer3.{cecum,transverse,descending}_patch_supply_scale` and `eco_patch_shed_base_per_h`), `T_unit_patch` 95% bootstrap CI bounds, and frozen mechanistic uncertainty bounds (13 active simulator parameters when the positive F4b hazard bootstrap CI is present, zero metadata-only keys), together with rank-based **`PRCC`** (Holm-adjusted p-values & bootstrap CIs), variance-based **`Sobol` first/total-order indices** (Saltelli/Jansen estimator with degenerate-resample tracking on sparse binary endpoints), and collinearity **`VIF`** auditing (`ADV-036`).
- **`evaluators.py`**: Direct integration with `PR-C2` `gut_ibm_tools.forward_ops` (`export_layer3_stool_lineages`, `score_long07_dual_taylor_law`, `convert_depth_resolved_mucus_16s`, `score_tr12_turnover_gradient`, `score_host_eco01_porcine_amova`, `score_kin_col09_sos_induction_fraction`, `score_kin_col10_csr_dynamics`, `score_kin_col11_luminal_toxin_persistence`), bounded Wilson / Clopper-Pearson / logit-bootstrap `[0, 1]` proportion CIs (zero Wald CIs outside `[0, 1]`), prespecified single-test paired mechanistic-vs-null comparison (`primary_test="wilcoxon"` default, with `"paired_t"` and `"bonferroni_min"` options; win on `gate_p_value < 0.05` or `delta_BIC <= -10`), strict `ELIGIBLE_HELDOUT_EXIT_GATE_BENCHMARKS` whitelist enforcement, and Cycle 8 exit-gate evaluation (`>= 16/32` valid held-out targets on one frozen tag, `>= 4` strictly out-of-sample demographic-null wins, transparent dual `LONG-07` and coupled `COL-07` day-84 `C`, cyclic dominant-strain rank transitions, and mean pairwise inter-host JSD reporting).
- **`orchestrate.py`**: Non-destructive CLI with `generate-manifests`, `validate-prelaunch`, `evaluate`, and `analyze-sensitivity` subcommands, constructing a live region-matched boto3 ECR client whenever `--skip-aws` is omitted.

## Bounded Sub-Waves (`<= 150` CPU Arms Each)

| Sub-Wave | Arms | Contents |
|---|---:|---|
| `F3a_primary_heldout` | 91 | Held-out Pillar 2/3/4 (`LONG-01/02/08`, `MUC-*`, `HOST-ECO-01`, `TR-12`, `KIN-COL-09/10/11`) + 6 coupled 3-mouse co-housed `COL-07` cages (`cohousing_n_hosts = 3`, `coprophagy_transfer_rate_per_day = 0.2`, active held-out target, `source_depth = "Abstract-Only (Paywalled)"`) + 10 Train diagnostic (`LONG-04/06/07`, excluded from held-out tally) |
| `F3b_null_and_purge` | 131 | 91 matched 3-parameter demographic-null arms (identical host presets, seeds, and `COL-07` co-housing/coprophagy coupling with `colicin_enabled = false`) + 40 `PurgeProtocol` arms (20 lumen-only, 20 coordinated mucosal flush) |
| `F3c_global_sensitivity` | 146 | 64 deterministic LHS draws (`>= 50`, 13 active Layer-3 simulator parameters for the locked positive-hazard design) x 2 single-host regimes (`human_mri_v2` multi-guild & `murine_conventional_spf` isogenic C-S-R) + 18 coupled 3-mouse `COL-07` coprophagy sensitivity draws (`coprophagy_transfer_rate_per_day`, `coprophagy_bolus_cells`, `coprophagy_pellet_halflife_h`) |

## Hard Quarantines & Exclusions

- Retracted (`Mailhe 2018`) and unreviewed preprint (`Pasqualini 2023`, `Shoemaker 2023`) citations are excluded.
- `WS2A-ColB-FepA` is quarantined as `EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL` and cannot be scored as a positive control.
- `t_unit_patch_mol_m3` and `prophage_inducible_hazard_per_s` are injected strictly from upstream calibration JSON artifacts (never hardcoded legacy constants).
- Every manifest serializes `biosafety_scope_boundaries = {"conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}`.

## CLI Quick Reference

```bash
# Offline dry-run manifest generation (tagged NOT_FOR_PRODUCTION)
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py generate-manifests \
  --output-dir /tmp/wave_f3_out --dry-run-fixture --skip-aws

# Prelaunch fail-closed verification
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py validate-prelaunch \
  --manifest /tmp/wave_f3_out/manifest_f3a_primary_heldout.json \
  --config-root /tmp/wave_f3_out --allow-dry-run-fixture --skip-aws

# Evaluate Wave F3 outputs against PR-C2 forward_ops & demographic-null baseline
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py evaluate \
  --suite-inputs /path/to/suite_inputs.json --output /path/to/wave_f3_eval.json

# Run PRCC / Sobol / VIF global sensitivity audit
PYTHONPATH=experiments:python python3 experiments/wave_f3/orchestrate.py analyze-sensitivity \
  --sensitivity-inputs /path/to/sensitivity_inputs.json --output /path/to/wave_f3_sensitivity.json
```
