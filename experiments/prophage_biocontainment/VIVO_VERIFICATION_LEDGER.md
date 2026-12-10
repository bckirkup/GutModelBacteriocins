# Spec 14 prophage vivo verification ledger

Scope: bounded operational canary only. This is not a full factorial result and does not authorize the full AWS Batch array.

Execution SHA: `381b97d74a71bdfa904816e63c584c4e20e99c8e`
Cells: `[{"b12_label": "1pM", "community_context": "murine_monoxenic", "physical_regime": "vivo", "producer_state": "inducible_lysogen", "toxin_arms": ["null", "cole2", "cole2_kill_null"]}]`

## AWS identity

- Array job: `5573dbc6-8c78-4f82-aa7e-e323b567e4a8`
- Job definition: `arn:aws:batch:us-east-1:994254241749:job-definition/gutibm-prophage-canary:3`
- Digest-pinned image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:6e43745982b49d455ffb1a3b7c1e61bf93eba360006eb2452cea1c65bb4d225a`
- Input prefix: `s3://gutibm-inputs-994254241749/prophage_biocontainment_vivo_verification/381b97d7/12e22a56519d/inputs`
- Output prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_vivo_verification/381b97d7/12e22a56519d/outputs`

## Measured completion and guardrails

- Array size: 15 arms across 5 paired seeds per cell.
- Downloads succeeded: 15; failed: 0.
- Compressed output HDF5 bytes per downloaded arm: median 7.94944e+06, max 8.62209e+06.
- Analyzer-ok rows: 15/15.
- Incomplete analyses: 0.
- Execution-SHA mismatches: 0; missing SHA rows: 0.
- False-zero violations: 0.
- Scope-metadata violations: 0.
- Batch runtime rows measured: 15.
- Batch child statuses: `{"SUCCEEDED": 15}`.
- Batch attempts per arm: median 1, max 1.
- GPU runtime per measured arm: median 0.647459 h, max 0.81153 h.
- Censored row classes: `{"analyzed": 15}`.
- Lightweight snapshot: 15 arms, 51 files, 3615/3615 summary rows retained.
- Checkpoint inventory: 200 objects, 1.089 GiB, 0 inventory errors.

- Binary payload provenance: embedded HDF5 git SHA `0f272082fbf5629a97b2b793165c82ab70039e4a` is explicitly accepted by the AWS-record audit. git diff --name-only 0f272082fbf5629a97b2b793165c82ab70039e4a 381b97d74a71bdfa904816e63c584c4e20e99c8e touched only prophage experiment scripts/docs/tests and no C++/CUDA/CMake/deploy build inputs.

- `vivo` checkpoints: 200 objects, 1.089 GiB total, max arm 0.087 GiB.

### `vivo` measured arm distributions

| arm | n | inductions median [min,max] | inducible-rate median /bact/day | termination median s | GPU h median | causes |
|---|---:|---:|---:|---:|---:|---|
| cole2 | 5 | 5965 [4202,7765] | 0.176754 | 864000 | 0.647459 | {"horizon_reached": 5} |
| cole2_kill_null | 5 | 9619 [8215,10600] | 0.171236 | 864000 | 0.587642 | {"horizon_reached": 5} |
| null | 5 | 10647 [9999,11451] | 0.172303 | 864000 | 0.672119 | {"horizon_reached": 5} |

## Literature-bound classifications

| regime | arm | inducible hazard median /s | Lopez context | De Paepe mouse | MitC ex vivo | max rate-integration error |
|---|---|---:|---|---|---|---:|
| vivo | cole2 | 2.04577e-06 | {"above_contextual_band_not_veto": 5} | {"within": 5} | {"below": 5} | 0 |
| vivo | cole2_kill_null | 1.98189e-06 | {"above_contextual_band_not_veto": 5} | {"within": 5} | {"below": 5} | 0 |
| vivo | null | 1.99425e-06 | {"above_contextual_band_not_veto": 5} | {"within": 5} | {"below": 5} | 0 |

## Paired-seed common-window contrasts

Contrasts are paired within physical regime and seed, then truncated at `min(t_end_treatment, t_end_control)`. Final-window values in the machine-readable summary are descriptive only and are not count-comparable across unequal durations.

```json
{
 "vivo": {
  "cole2_minus_kill_null": {
   "common_window_time_s": {
    "maximum": 864000.0,
    "mean": 864000.0,
    "median": 864000.0,
    "minimum": 864000.0,
    "n": 5
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.018913055435829662,
    "mean": 0.008421359448262078,
    "median": 0.0023998312456747217,
    "minimum": 0.0009118261592145904,
    "n": 5
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.017684412491874857,
    "mean": 0.00695071497616293,
    "median": 0.002886638421083665,
    "minimum": 0.0002921247621155698,
    "n": 5
   },
   "induction_delta": {
    "maximum": -2835.0,
    "mean": -3687.0,
    "median": -3654.0,
    "minimum": -4463.0,
    "n": 5
   },
   "paired_seed_count": 5
  },
  "cole2_minus_null": {
   "common_window_time_s": {
    "maximum": 864000.0,
    "mean": 864000.0,
    "median": 864000.0,
    "minimum": 864000.0,
    "n": 5
   },
   "community_rate_delta_per_bacterium_day": {
    "maximum": 0.01738240188001261,
    "mean": 0.00795658658831443,
    "median": 0.006146650550646809,
    "minimum": 0.0008740580523246833,
    "n": 5
   },
   "inducible_rate_delta_per_bacterium_day": {
    "maximum": 0.017327355664424948,
    "mean": 0.007554419191227446,
    "median": 0.004451388725858707,
    "minimum": 0.0015050185084677647,
    "n": 5
   },
   "induction_delta": {
    "maximum": -2234.0,
    "mean": -4824.6,
    "median": -5486.0,
    "minimum": -6445.0,
    "n": 5
   },
   "paired_seed_count": 5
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

- Measured canary GPU time: 9.29679 GPU-hours ($3.90 at the declared g5.2xlarge Spot table price).
- Median measured runtime per started arm: vitro unmeasured h; vivo 0.647459 h.
- 288-cell x 10-seed projection: 954.764 GPU-hours ($401.00), assuming linear scaling and 144 vitro + 144 vivo cells.
- Prioritized 20-seed core factorial projection: 1909.53 GPU-hours ($802.00) for 5760 arms; preferable to 288x10: `True`. The stated statistical gate is >=20 paired seeds, while 288x10 spends most GPU time on breadth without meeting that gate. This projection is the full 288-cell core at 20 seeds, not a reduced-cell subset; it is preferable statistically unless the 10-seed breadth is explicitly re-justified.
- Cost is a scaling estimate, not a measured bill: Batch placements may mix single-GPU instance types and Spot price varies.

## Interpretation boundaries

- Measured: completion counts, termination causes, paired distributions/contrasts, Batch GPU wall-clock runtime, and cost scaling at the execution SHA above.
- Inferred: only mechanisms directly exposed by the arm metadata; no ecological effect-size claim is made from this operational canary.
- Hypothesis: any mechanism suggested by one seed or one trace remains a hypothesis until reviewed across the full factorial.
- `cole2_kill_null` is now the carriage-matched damage-negative control: receptor mortality, bacteriocin SOS cross-induction, and prophage nuclease damage are all zeroed.
- `cole2_sublethal_dnase` is the distinctly named sublethal-DNase probe: receptor mortality and cross-induction are zeroed while prophage nuclease damage is retained.
- No analyzed arm terminated through the dysbiosis-density guard.
- The full factorial remains unauthorized pending user review of this canary.
