# Spec 14 prophage two-cell canary ledger

Scope: bounded operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.

Execution SHA: `7b63b7d0bc56a3e9aff009e62c6fb4027e844259`
Cells: `[{"b12_label": "1pM", "community_context": "murine_monoxenic", "physical_regime": "vitro", "producer_state": "inducible_lysogen", "toxin_arms": ["null", "cole2", "cole2_kill_null", "cole2_sublethal_dnase"]}, {"b12_label": "1pM", "community_context": "murine_monoxenic", "physical_regime": "vivo", "producer_state": "inducible_lysogen", "toxin_arms": ["null", "cole2", "cole2_kill_null"]}]`

## AWS identity

- Array job: `42ddecc8-0ab0-4e69-980b-82a603f02abb`
- Job definition: `arn:aws:batch:us-east-1:994254241749:job-definition/gutibm-prophage-canary:1`
- Digest-pinned image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:a4f878d0b8dcabd7e9b2b97544aa37b461da8ef79622b5ca8dd45d1f6633a4b2`
- Input prefix: `s3://gutibm-inputs-994254241749/prophage_biocontainment_two_cell_canary/7b63b7d0/023066087ebc/inputs`
- Output prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_two_cell_canary/7b63b7d0/023066087ebc/outputs`

## Measured completion and guardrails

- Array size: 140 arms across 20 paired seeds per cell.
- Downloads succeeded: 83; failed: 57.
- Analyzer-ok rows: 83/140.
- Incomplete analyses: 57.
- Execution-SHA mismatches: 0; missing SHA rows: 0.
- False-zero violations: 0.
- Scope-metadata violations: 0.
- Batch runtime rows measured: 140.
- Censored row classes: `{"analyzed": 83, "batch_timeout_no_output": 2, "user_cancelled_before_start_no_output": 54, "user_terminated_after_start_no_output": 1}`.
- Lightweight snapshot: 140 arms, 312 files, 30327/49063 summary rows retained.
- Checkpoint inventory: 1345 objects, 9.818 GiB, 0 inventory errors.

- `vitro` checkpoints: 640 objects, 2.218 GiB total, max arm 0.031 GiB.
- `vivo` checkpoints: 705 objects, 7.600 GiB total, max arm 1.453 GiB.

### `vitro` measured arm distributions

| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | GPU h median | causes |
|---|---:|---:|---:|---:|---:|---|
| cole2 | 20 | 18 [7,23] | 0.231638 | 21600 | 0.0154181 | {"horizon_reached": 20} |
| cole2_kill_null | 20 | 15 [5,24] | 0.166901 | 21600 | 0.0158587 | {"horizon_reached": 20} |
| cole2_sublethal_dnase | 20 | 19 [9,27] | 0.222113 | 21600 | 0.0156793 | {"horizon_reached": 20} |
| null | 20 | 15.5 [7,25] | 0.171426 | 21600 | 0.0155489 | {"horizon_reached": 20} |

### `vivo` measured arm distributions

| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | GPU h median | causes |
|---|---:|---:|---:|---:|---:|---|
| cole2 | 0 | nan [nan,nan] | nan | nan | nan | {} |
| cole2_kill_null | 1 | 12224 [12224,12224] | 0.171918 | 384600 | 3.97143 | {"dysbiosis_guard": 1} |
| null | 2 | 12004.5 [11460,12549] | 0.172734 | 413100 | 0.774669 | {"dysbiosis_guard": 2} |

## Literature-bound classifications

| regime | arm | inducible hazard median /s | Lopez context | De Paepe mouse | MitC ex vivo | max rate-integration error |
|---|---|---:|---|---|---|---:|
| vitro | cole2 | 2.68099e-06 | {"above_contextual_band_not_veto": 20} | {"below": 4, "within": 16} | {"below": 20} | 0 |
| vitro | cole2_kill_null | 1.93172e-06 | {"above_contextual_band_not_veto": 20} | {"below": 7, "within": 13} | {"below": 20} | 0 |
| vitro | cole2_sublethal_dnase | 2.57075e-06 | {"above_contextual_band_not_veto": 20} | {"below": 3, "within": 17} | {"below": 20} | 0 |
| vitro | null | 1.98409e-06 | {"above_contextual_band_not_veto": 20} | {"below": 3, "within": 17} | {"below": 20} | 0 |
| vivo | cole2 | nan | {} | {} | {} | nan |
| vivo | cole2_kill_null | 1.98979e-06 | {"above_contextual_band_not_veto": 1} | {"within": 1} | {"below": 1} | 0 |
| vivo | null | 1.99924e-06 | {"above_contextual_band_not_veto": 2} | {"within": 2} | {"below": 2} | 0 |

## Paired-seed common-window contrasts

Contrasts are paired within physical regime and seed, then truncated at `min(t_end_treatment, t_end_control)`. Final-window values in the machine-readable summary are descriptive only and are not count-comparable across unequal durations.

```json
{
 "vitro": {
  "cole2_minus_kill_null": {
   "common_window_time_s": {
    "maximum": 21600.0,
    "mean": 21600.0,
    "median": 21600.0,
    "minimum": 21600.0,
    "n": 20
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.12499344780738686,
    "mean": 0.03788693171404796,
    "median": 0.03655475273097491,
    "minimum": -0.03543646545611586,
    "n": 20
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.19329890838761543,
    "mean": 0.051631149405822675,
    "median": 0.05704954620648796,
    "minimum": -0.058641786041425115,
    "n": 20
   },
   "induction_delta": {
    "maximum": 13.0,
    "mean": 3.55,
    "median": 4.0,
    "minimum": -5.0,
    "n": 20
   },
   "paired_seed_count": 20
  },
  "cole2_minus_null": {
   "common_window_time_s": {
    "maximum": 21600.0,
    "mean": 21600.0,
    "median": 21600.0,
    "minimum": 21600.0,
    "n": 20
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.09525787135106906,
    "mean": 0.024841606619835543,
    "median": 0.0315761584530033,
    "minimum": -0.06040466066226833,
    "n": 20
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.1583281931276624,
    "mean": 0.031996525368546226,
    "median": 0.04203851782476986,
    "minimum": -0.09974937860448632,
    "n": 20
   },
   "induction_delta": {
    "maximum": 11.0,
    "mean": 1.2,
    "median": 2.0,
    "minimum": -9.0,
    "n": 20
   },
   "paired_seed_count": 20
  },
  "cole2_minus_sublethal_dnase": {
   "common_window_time_s": {
    "maximum": 21600.0,
    "mean": 21600.0,
    "median": 21600.0,
    "minimum": 21600.0,
    "n": 20
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.0782468537858579,
    "mean": 0.0020663005087007804,
    "median": 0.012861737363025476,
    "minimum": -0.09086381896732129,
    "n": 20
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.0999356983859884,
    "mean": -0.0033985243324142593,
    "median": 0.008927341214208032,
    "minimum": -0.14495517993214632,
    "n": 20
   },
   "induction_delta": {
    "maximum": 9.0,
    "mean": -1.05,
    "median": 0.0,
    "minimum": -12.0,
    "n": 20
   },
   "paired_seed_count": 20
  },
  "sublethal_dnase_minus_kill_null": {
   "common_window_time_s": {
    "maximum": 21600.0,
    "mean": 21600.0,
    "median": 21600.0,
    "minimum": 21600.0,
    "n": 20
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.11220495555889,
    "mean": 0.035820631205347175,
    "median": 0.03787473065654143,
    "minimum": -0.014992219174653099,
    "n": 20
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.15420995814103106,
    "mean": 0.05502967373823693,
    "median": 0.055015262782302024,
    "minimum": -0.0198155386203554,
    "n": 20
   },
   "induction_delta": {
    "maximum": 15.0,
    "mean": 4.6,
    "median": 5.0,
    "minimum": -2.0,
    "n": 20
   },
   "paired_seed_count": 20
  }
 },
 "vivo": {
  "cole2_minus_kill_null": {
   "common_window_time_s": {
    "n": 0
   },
   "community_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "inducible_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "induction_delta": {
    "n": 0
   },
   "paired_seed_count": 0
  },
  "cole2_minus_null": {
   "common_window_time_s": {
    "n": 0
   },
   "community_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "inducible_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "induction_delta": {
    "n": 0
   },
   "paired_seed_count": 0
  },
  "cole2_minus_sublethal_dnase": {
   "common_window_time_s": {
    "n": 0
   },
   "community_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "inducible_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "induction_delta": {
    "n": 0
   },
   "paired_seed_count": 0
  },
  "sublethal_dnase_minus_kill_null": {
   "common_window_time_s": {
    "n": 0
   },
   "community_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "inducible_rate_delta_per_bacterium_day": {
    "n": 0
   },
   "induction_delta": {
    "n": 0
   },
   "paired_seed_count": 0
  }
 }
}
```

## Runtime and campaign sizing

- Measured canary GPU time: 22.143 GPU-hours ($9.30 at the declared g5.2xlarge Spot table price).
- Median measured runtime per started arm: vitro 0.0155717 h; vivo 3.67027 h.
- 288-cell x 10-seed projection: 5307.61 GPU-hours ($2229.20), assuming linear scaling and 144 vitro + 144 vivo cells.
- Prioritized 20-seed core factorial preferable to 288x10: `True`. The stated statistical gate is >=20 paired seeds, while 288x10 spends most GPU time on breadth without meeting that gate. A reviewed smaller core at 20 seeds is therefore preferable unless the 10-seed breadth is explicitly re-justified.
- Cost is a scaling estimate, not a measured bill: Batch placements may mix single-GPU instance types and Spot price varies.
- Runtime projections are censored by early termination in `{"vivo": {"dysbiosis_guard": 3, "unknown": 57}}`; they describe this harness's halted arms, not proven full-horizon cost.

## Interpretation boundaries

- Measured: completion counts, termination causes, paired distributions/contrasts, Batch GPU wall-clock runtime, and cost scaling at the execution SHA above.
- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.
- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.
- `cole2_kill_null` is now the carriage-matched damage-negative control: receptor mortality, bacteriocin SOS cross-induction, and prophage nuclease damage are all zeroed.
- `cole2_sublethal_dnase` is the distinctly named sublethal-DNase probe: receptor mortality and cross-induction are zeroed while prophage nuclease damage is retained.
- Termination causes are heterogeneous or incomplete; inspect per-arm termination provenance and use common-window truncation rather than final-count comparisons.
- The full factorial remains unauthorized pending user review of this canary.
