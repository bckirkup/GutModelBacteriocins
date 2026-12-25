# Wave F1c launch-approval plan

Status: **prepared only; no Wave F1c Batch job has been submitted.**

## Immutable execution contract

| Item | Value |
|---|---|
| Execution SHA | `5cef4d3617f26aee4b050fcdf96b39324a9a55b6` |
| Image | `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` |
| Archival tag verified live | `release-v2.0.0-5cef4d36` |
| Job definition | `gutibm-stage0-cpu-5cef4d36:2` |
| Queue / instance | `gutibm-cpu-spot` / exactly `c6i.large` Spot |
| On-Demand queue | `gutibm-cpu-f03-ondemand` remains `DISABLED` and is not referenced |
| Checkpoints | disabled (`CHECKPOINT_S3_PREFIX` omitted; retries restart from step 0) |
| Batch retry strategy | 3 attempts |

The submit-tool dry run revalidated the live ECR digest/tag, exact queue shape, exact job definition image/vCPU/memory, signed bio_dt policy, config checksums, prelaunch gates, and disabled checkpointing. Evidence: `WAVE_F1C_SUBMIT_DRY_RUN_RECORD.json`.

## Bounded scope

| Sub-wave | Arms | Contents | Estimated instance-hours | Ceiling |
|---|---:|---|---:|---:|
| `F1c_cal_btub` | 40 | well-mixed 60 producer + 60 sensitive BtuB calibration; B12 = 1 pM, 3 nM, 20 nM, 100 nM; n=10 each | 41.204 | 45.0 |
| `F1c_clean_kill_null` | 100 | 40 COL-01 clean `kill_null` + 60 COL-04 clean `kill_null` | 58.512 | 60.0 |
| Total | 140 |  | 99.716 | 105.0 |

Cost estimate: **99.716 instance-hours x USD 0.034 = USD 3.390** at the fallback `c6i.large` Spot rate. This is a measured-analog estimate, not invoice-measured spend. The analog means are from the completed Wave F1 run on the same image/queue: HETERO60 for the calibration arms, COL-01 `kill_null`, and COL-04 `kill_null`. Machine-readable detail: `WAVE_F1C_COST_ESTIMATE.json`.

## Calibration extraction contract

`F1c_cal_btub` arms carry explicit `producer_type_id=1`, `sensitive_type_id=2`, `t_start_s=0`, and `t_end_s=86400` metadata in the signed manifest. The refit loader now fails closed if any calibration index row lacks explicit producer type, sensitive type, or start time.

`prepare_f1c_calibration_index.py` merges the 40 new well-mixed calibration rows with the existing 10 HETERO60 `spatial_hetero_overlap` rows. For the legacy HETERO60 rows it re-derives the type contract from the generated initial-strain configuration rather than silently defaulting to type 1/2.

## Clean kill-null contract

COL-01 and COL-04 `kill_null` configs now preserve `receptor_expression={"BtuB": 1.0}` on all strains and set the already-parsed top-level `kill_rate_colicin` assay control to `0.0`. This avoids the automatic `metE` penalty triggered by BtuB knockout while disabling colicin killing.

Local prelaunch smoke evidence: `CLEAN_KILL_NULL_LOCAL_VERIFICATION.json`. The smoke uses the generated COL-01 1 uM seed 20270101 pair with a transparent 10x population downscale, the pulse moved to 30 min, and a 1 h horizon (30 min post-pulse); it is a mechanism/parser check, not a full-density/full-horizon surrogate and not a substitute for the 100-arm Batch closure. In that smoke the producer and clean-null type-resolved population trajectories were identical at all 13 summary points (final resident type-1 count 469 in both), while the clean null resolved `kill_rate_colicin=0.0` and recorded zero colicin kills.

## Campaign-gate mapping

The required 20-seed/one-cell Batch canary for this exact immutable image, job definition, queue, no-checkpoint retry contract, and submission tooling was already read out as the 20/20 `F1a_core_hetero` canary in the approved Wave F1 launch. No fresh Batch canary is included in this small follow-up; the F1c-specific `kill_rate_colicin` mechanism is instead covered by the local paired smoke above. Approval of this plan is therefore approval for the direct bounded 140-arm launch.

## Proposed launch command

Run only after explicit approval. Choose a fresh launch ID; the submitter fails closed if the S3 prefixes are nonempty.

The command below is Devin's in-session form (`AWS_PROFILE=gutibm`). If Benjamin runs it locally instead, substitute `AWS_PROFILE=PowerUserAccess-994254241749` and set `AWS_REGION=us-east-1`; do not use the `gutibm` profile on Benjamin's machine.

```bash
cd /home/ubuntu/repos/GutModelBacteriocins
LAUNCH_ID="$(date -u +%Y%m%dT%H%M%SZ)"
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/wave_f1/submit_cpu_spot.py \
  --manifest experiments/wave_f1/launch_f1c_proposed/manifest_f1c_cal_btub.json \
  --manifest experiments/wave_f1/launch_f1c_proposed/manifest_f1c_clean_kill_null.json \
  --config-root experiments/wave_f1/launch_f1c_proposed \
  --job-definition gutibm-stage0-cpu-5cef4d36:2 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id "${LAUNCH_ID}" \
  --record "experiments/wave_f1/launch_f1c_${LAUNCH_ID}/WAVE_F1C_CPU_SPOT_AWS_RECORD.json" \
  --disable-checkpoints \
  --retry-attempts 3
```

No COL-06 cost overrides are modified, and no Group B rerun is included.
