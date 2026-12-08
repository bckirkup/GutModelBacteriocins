# Spec 14 prophage one-cell canary ledger

Scope: operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.

Execution SHA: `1c7c7823f24df445cbd3689eaf0c5b97866b615a`
Cell: `{"b12_label": "1pM", "community_context": "murine_monoxenic", "physical_regime": "vitro", "producer_state": "inducible_lysogen", "toxin_arms": ["null", "cole2", "cole2_kill_null"]}`

## AWS identity

- Array job: `f15a9274-a102-4fbb-8238-4069e2e10756`
- Job definition: `arn:aws:batch:us-east-1:994254241749:job-definition/gutibm-cuda-campaign:15`
- Digest-pinned image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:0741f68d40ab9a9971ef4c96e46f3766f63709c246be403e72eb42b4d9c2e1db`
- Input prefix: `s3://gutibm-inputs-994254241749/prophage_biocontainment_canary/1c7c7823/inputs`
- Output prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_canary/1c7c7823/outputs`

## Measured completion and guardrails

- Array size: 60 arms across 20 paired seeds.
- Downloads succeeded: 60; failed: 0.
- Analyzer-ok rows: 60/60.
- Incomplete analyses: 0.
- Execution-SHA mismatches: 0; missing SHA rows: 0.
- False-zero violations: 0.
- Scope-metadata violations: 0.

## Measured toxin-arm distributions

| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | causes |
|---|---:|---:|---:|---:|---|
| cole2 | 20 | 1338 [1184,1642] | 1.34736 | 20400 | {"dysbiosis_guard": 20} |
| cole2_kill_null | 20 | 2214 [1552,4910] | 3.6365 | 17700 | {"dysbiosis_guard": 20} |
| null | 20 | 133.5 [115,161] | 0.172392 | 17700 | {"dysbiosis_guard": 20} |

## Literature-bound classifications

| arm | inducible hazard median /s | Lopez context | De Paepe mouse | MitC ex vivo | max rate-integration error |
|---|---:|---|---|---|---:|
| cole2 | 1.55944e-05 | {"above_contextual_band_not_veto": 20} | {"above": 20} | {"below": 20} | 0 |
| cole2_kill_null | 4.20891e-05 | {"above_contextual_band_not_veto": 20} | {"above": 20} | {"below": 20} | 0 |
| null | 1.99528e-06 | {"above_contextual_band_not_veto": 20} | {"within": 20} | {"below": 20} | 0 |

## Paired-seed common-window contrasts

These inferential contrasts truncate each pair at `min(t_end_treatment, t_end_control)` because dysbiosis-guard termination times differ across arms. Final-window values in the machine-readable summary are descriptive only and are not count-comparable across unequal durations.

```json
{
 "cole2_minus_kill_null": {
  "common_window_time_s": {
   "maximum": 19500.0,
   "mean": 17640.0,
   "median": 17700.0,
   "minimum": 17100.0,
   "n": 20
  },
  "community_rate_delta_per_bacterium_day": {
   "maximum": -0.8061238132002895,
   "mean": -1.6231579597033332,
   "median": -1.6141348910744102,
   "minimum": -3.086293828688781,
   "n": 20
  },
  "inducible_rate_delta_per_bacterium_day": {
   "maximum": -1.1432687335323282,
   "mean": -2.0566167925721754,
   "median": -2.077741808580967,
   "minimum": -3.742015340662551,
   "n": 20
  },
  "induction_delta": {
   "maximum": -864.0,
   "mean": -1573.35,
   "median": -1437.5,
   "minimum": -3609.0,
   "n": 20
  },
  "paired_seed_count": 20
 },
 "cole2_minus_null": {
  "common_window_time_s": {
   "maximum": 17700.0,
   "mean": 17700.0,
   "median": 17700.0,
   "minimum": 17700.0,
   "n": 20
  },
  "community_rate_delta_per_bacterium_day": {
   "maximum": 1.3909792470338904,
   "mean": 1.1745582984859553,
   "median": 1.1668350836162436,
   "minimum": 0.8148645645795625,
   "n": 20
  },
  "inducible_rate_delta_per_bacterium_day": {
   "maximum": 1.7260198708188845,
   "mean": 1.4215144160313287,
   "median": 1.4029143210200719,
   "minimum": 0.9747705492774578,
   "n": 20
  },
  "induction_delta": {
   "maximum": 805.0,
   "mean": 643.55,
   "median": 634.5,
   "minimum": 420.0,
   "n": 20
  },
  "paired_seed_count": 20
 }
}
```

## Interpretation boundaries

- Measured: completion counts, guardrail violations, paired distributions, and contrasts at the execution SHA above.
- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.
- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.
- Kill-null zeroes receptor mortality and bacteriocin SOS cross-induction while retaining nuclease exposure in the prophage DNA-damage Hill term; it is a sublethal-damage probe, not a prophage-damage-negative control.
- Every arm in this canary terminated through the dysbiosis-density guard before the nominal 21600 s horizon; common-window truncation is therefore required for paired interpretation.
- The full factorial remains unauthorized pending user review of this canary.
