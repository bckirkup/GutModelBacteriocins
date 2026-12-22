# Cycle 8 Wave F4 — Post-Fix Prophage & Non-DNase Comparator GPU Harness

Strictly gated two-stage GPU harness (`F4a` Tier-1 Screen + `F4b` Tier-2 Confirmatory) replacing the permanently cancelled 4,012-arm Prophage Core v2 backfill (`90175f35`). Every GPU wave is hard-capped at **`<= 160` GPU arms** and **`<= 50.0` GPU-h** on `gutibm-gpu-campaign` (`2 x g5.2xlarge` Spot), enforces Stage-0 DtN O2 + all-species conservation (`clip/flux <= 1e-4`), `nuclease_only_immunity` symmetry, exact two-sided Poisson telemetry reconciliation (`p >= 0.01`, `|z| <= 3.0`), `ADV-035` serialized `biosafety_scope_boundaries`, and `ecr_guard.verify_archival_ecr_image()`.

## Two-Stage Gated GPU Wave Design (`bio_dt = 60 s`)

| Stage / Sub-Wave | Statistical Tier | Design Composition | Replicates | GPU Arms | Arm Cap | Est. GPU-h (`g5.2xlarge`) | Est. Spot Cost (USD) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `F4a` | `EXPLORATORY_TIER1` (barred from manuscript null / 2x2 claims) | `ColE1` 2x2 charge/burst decomposition (`pI in {9.0, 6.5}` x `burst in {1.0e5, 5.0e4}` in `vivo_core`, `4 x 10 = 40`) + B12 shielding & phase-boundary screen (`human_commensal` `cole2` at `{1pM, 3nM, 44.3nM, 1uM}` = `40`, `cole2_kill_null` at `1pM` = `10`, `murine_monoxenic` `cole2` at `1pM` = `10`) | `n = 10` | **100** | `<= 160` | **29.43** (`<= 50`) | $12.36 |
| `F4b_primary` | `CONFIRMATORY_TIER2` (unlocked only by passing `F4a` comparator) | `susceptible` producer x (`{1pM, 1uM}` x `{cole2, cole2_kill_null, matched_non_dnase_comparator}` = `120` + `1pM` `null` = `20`) | `n = 20` paired | **140** | `<= 160` | **45.25** (`<= 50`) | $19.01 |
| `F4b_interaction` | `CONFIRMATORY_TIER2` (unlocked only by passing `F4a` comparator) | `inducible_lysogen` producer x (`{1pM, 1uM}` x `{cole2, cole2_kill_null, matched_non_dnase_comparator}` = `120`) + `susceptible` `1pM` `cole2_sublethal_dnase` = `20` | `n = 20` paired | **140** | `<= 160` | **45.25** (`<= 50`) | $19.01 |

*ColE1 charge (`pI in {9.0, 6.5}`) maps onto the C++ `plasmid_overrides.ColE1.retardation` parser key via the exact `MucinChargeConfig` equation in `src/genome/plasmid.cpp:30-35` (`pI = 9.0 -> 50.2247`, `pI = 6.5 -> 2.0357`), paired with `plasmid_overrides.ColE1.burst_size in {1.0e5, 5.0e4}`.*

## Hard Guardrails & Go/No-Go Exit Gates

1. **Zero Legacy Keys & Zero Quarantined Literals:** Rejects `prophage.ros_damage_weight`, `bacteriocin.sos_cross_induction_rate`, legacy Neumann O2 presets, mutable/expiring ECR tags, and quarantined Track C constants.
2. **Fail-Closed `F4a -> F4b` Comparator Gate:** `generate-f4b` refuses production generation unless given a signed `f4a_comparator_selection.json` passing **`>= 80%` competitor survival (`> 0` competitors)** AND **`>= 10%` day-5 lysogen reservoir retention** (`--dry-run-comparator` is strictly tagged `NOT_FOR_PRODUCTION` and rejected by production `validate-prelaunch`).
3. **Mechanistic Stratification (`ADV-038`/`ADV-045`):** Both `evaluate_f4a()` and `evaluate_f4b()` co-report **(1) primary prophage induction**, **(2) lysogen-normalized induction hazard (`h_nuclease`, `h_spont`, `h_ros`)**, **(3) secondary lytic kills**, and **(4) lysogenic conversions** separately, failing closed if any summary attempts an unstratified "ColE2 suppresses phage" claim without reservoir-depletion stratification.
4. **Exact Poisson Telemetry Reconciliation (`F0-6`):** Replaces deterministic `5%` point-error checks on small Poisson counts with exact two-sided Poisson goodness-of-fit (`p >= 0.01` and `|z| <= 3.0`) on both prophage and SOS channels.
5. **Tier-2 Confirmatory Statistics & Layer-3 Handoff:** `evaluate_f4b()` computes paired `d_z`, analytical and bootstrap two-sided 95% CIs, Holm-Bonferroni adjusted p-values, exact non-central `t` MDE (`d_z`), and TOST equivalence verdicts, and writes a calibrated `prophage_inducible_hazard_per_s` JSON artifact (`status = "CALIBRATED_POST_WAVE_F4"` only when all gates pass) for Layer-3 Track C sensitivity checks.
6. **Permanent Exclusions & Biosafety Scope:** Excludes `WS2A-ColB-FepA` (`EXCLUDED_CONFOUNDED_NEGATIVE_CONTROL`), `Mailhe 2018` (`EXCLUDED_RETRACTED`), and `Pasqualini 2023` / `Shoemaker 2023` (`EXCLUDED_UNREVIEWED_PREPRINT`), and serializes `{"conjugation_modeled": 0, "transduction_modeled": false, "orthogonal_kill_switch_required": true}` into every manifest JSON.

## Non-Destructive CLI Usage

```bash
# 1. Generate Stage F4a Tier-1 GPU configs and manifest (offline dry-run)
python3 experiments/wave_f4/orchestrate.py generate-f4a   --output-dir /tmp/wave_f4a_out   --bio-dt-s 60.0   --skip-aws

# 2. Fail-closed prelaunch validation (live ECR check without --skip-aws)
python3 experiments/wave_f4/orchestrate.py validate-prelaunch   --manifest /tmp/wave_f4a_out/manifest_f4a.json   --config-root /tmp/wave_f4a_out   --skip-aws

# 3. Evaluate F4a HDF5 arm outputs & sign f4a_comparator_selection.json
python3 experiments/wave_f4/orchestrate.py evaluate-f4a   --arms-index /path/to/f4a_outputs_index.json   --selection-output /path/to/f4a_comparator_selection.json   --output /path/to/f4a_evaluation_report.json

# 4. Generate Stage F4b Tier-2 confirmatory manifests (requires passing F4a selection)
python3 experiments/wave_f4/orchestrate.py generate-f4b   --output-dir /tmp/wave_f4b_out   --comparator-selection /path/to/f4a_comparator_selection.json   --wave-f0-signed-bio-dt 60.0   --image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:<64-hex>

# 5. Evaluate F4b Tier-2 confirmatory outputs & emit Layer-3 Track C hazard handoff
python3 experiments/wave_f4/orchestrate.py evaluate-f4b   --arms-index /path/to/f4b_outputs_index.json   --manifest /tmp/wave_f4b_out/manifest_f4b_primary.json   --hazard-handoff-output /path/to/wave_f4b_prophage_hazard_handoff.json   --output /path/to/f4b_evaluation_report.json
```

*Live lysogen retention is read from simulator `/agents/<step>` datasets (`has_inducible_prophage` / `has_prophage_immunity`, excluding `PhenoState::DEAD == 3`) or explicit `/summary/<step>/n_lysogens`, failing closed if absent; `evaluate-f4b` requires authoritative `--manifest` arm IDs for Tier-2 completeness.*
