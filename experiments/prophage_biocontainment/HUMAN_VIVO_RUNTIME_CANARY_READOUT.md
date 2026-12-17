# Human-vivo runtime canary readout

Scope: bounded 12-arm locked-physics runtime canary only. This artifact does not authorize or launch the 4,200-arm Prophage Core v2.

## Identity and completion

- Execution SHA: `50905c067a4189915baacf687bf1c0784098045b`
- Array job: `f8bf3da2-c729-4a2d-9257-ba0f5e3de9db`; run ID `d4c3f9b4b76d`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:8935d011eb12e8cbc2c3ee449ddef469d4f083167fda45aac9284cd2109bbcaf`
- Output prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_human_vivo_runtime_canary/50905c06/d4c3f9b4b76d/outputs`
- Arms: 12 = 2 B12 levels x 3 treatments x 2 seeds; community `human_commensal`, regime `vivo`, producer state `inducible_lysogen`.
- Completion gates: `{"all_analyses_ok": true, "all_batches_succeeded": true, "all_downloads_succeeded": true, "all_explicit_prophage_inductions_nonzero": true, "all_full_10_day_horizon": true, "all_gates_passed": true, "all_horizon_reached": true, "all_human_commensal_vivo": true, "all_locked_transfer_coeff": true, "all_v2_locked_operating_point": true, "analysis_rows": 12, "single_clean_execution_sha": true}`
- Raw HDF5 is not committed; the committed snapshot retains lightweight per-arm metadata, provenance, and time-series CSVs.

## Measured runtime

- Batch occupancy: median 1163.7 s/arm (0.323245 GPU-h/arm), mean 0.316169, range [0.285901, 0.329697] GPU-h/arm.
- Canary total: 3.794027 GPU-h ($1.59 at the declared $0.42/g5.2xlarge-h Spot table price).
- In-container simulation wall: median 830.6 s/arm; Batch overhead outside the solver median 319.8 s/arm.
- Every arm reached the full 864000 s (10 day) horizon; no arm terminated through the dysbiosis-density guard.

| B12 | treatment | n | median Batch GPU-h/arm | median solver s/arm | median prophage inductions | median lysis deaths | median colicin kills |
|---|---|---:|---:|---:|---:|---:|---:|
| 1pM | null | 2 | 0.323088 | 853.2 | 48.5 | 48.5 | 0 |
| 1pM | cole2 | 2 | 0.301200 | 758.0 | 54.5 | 387 | 1529.5 |
| 1pM | cole1 | 2 | 0.290986 | 724.9 | 45.5 | 525 | 447 |
| 1uM | null | 2 | 0.329023 | 888.2 | 51 | 51 | 0 |
| 1uM | cole2 | 2 | 0.325013 | 850.0 | 60.5 | 230.5 | 2.5 |
| 1uM | cole1 | 2 | 0.327704 | 860.9 | 51.5 | 308 | 27.5 |

## Prophage Core v2 planning comparison

- Prelaunch human-vivo central input: 1289.1 s/arm; measured median is 0.903x that value.
- Prelaunch human-vivo maximum input: 2186.5 s/arm; measured median is 0.532x that value.
- For context, the blended human+murine shard scenarios are 705.0 s/arm central and 1157.6 s/arm high; they are not the human-only inputs used for substitution.

| planning case | total GPU-h | cost at table price | wall at 2 concurrent GPUs |
|---|---:|---:|---:|
| prelaunch central | 296.438 | $124.50 | 148.2 h (6.18 d) |
| measured human-vivo substitution | 274.836 | $115.43 | 137.4 h (5.73 d) |
| prelaunch high scenario | 613.142 | $257.52 | 306.6 h (12.77 d) |

The substitution case assumes the measured median applies to the human half of `vivo_core` (600 arms) and `vivo_targeted_sublethal` (20 arms), while murine vivo, vitro, and acute-SOS shards stay at their prelaunch central scenario values. It is an inferred planning update, not a measurement of unsampled cells and not a bound.

## Interpretation boundaries

- Measured: completion, clean execution provenance, locked operating-point metadata, prophage event activity, Batch occupancy runtime, in-container wall time, output/checkpoint inventory, and canary cost at the declared table price.
- Inferred: the human-vivo substitution projection above, because the canary sampled inducible lysogens for null/cole2/cole1 only.
- Hypothesis: any ecological or containment interpretation of the event counts; this canary was a runtime measurement, not a powered effect-size readout.
- The full 4,200-arm Prophage Core v2 remains unauthorized and unsubmitted pending user review.
