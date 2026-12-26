# Cycle 8 Wave F2/F4 launch harness and canary plan

Status: **historical staging plan; canaries have since executed**. The commands below are operational templates, not authorization. Do not remove `--dry-run` or execute a real submission until Benjamin explicitly authorizes that exact launch immediately before execution.

2026-12-26 update: the staged canaries were launched and read out in PR #625. Wave F2a failed its horizon/population-stop gate and remains blocked. Wave F4a failed the original `device_delivery` backend gate but passed all scientific trajectory checks; Benjamin subsequently accepted `host_forced_delivery` for oxygen-Robin F4a. The current F4a amended-gate launch package is `f4a_amended_gate_launch_package/F4A_AMENDED_GATE_LAUNCH_PACKAGE.md`; the estimates below are the original pre-canary model estimates.

## Immutable execution identity

- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- CPU queue/job definition: `gutibm-cpu-spot` / `gutibm-stage0-cpu-5cef4d36:2`
- GPU queue/job definition: `gutibm-gpu-campaign` / `gutibm-cuda-campaign:17`
- Wave F2 checkpoints: always omitted (`CHECKPOINT_S3_PREFIX` is never set); retries restart from step 0, and the harness rejects `--enable-checkpoints` for F2.
- Wave F4 checkpoints: default omitted because the measured-estimate arm runtime is short and the correct checkpoint cadence is not yet calibrated; `--enable-checkpoints` is implemented as an explicit F4-only option, but must be chosen deliberately after canary runtime/interruption evidence; the harness refuses checkpointed submission unless `--restart-interval-steps` and `--checkpoint-archive-interval-steps` are explicitly supplied so no uncalibrated entrypoint default cadence is used.
- Wave F2 CPU retry override: `--retry-attempts 3`.
- Wave F4 GPU retry policy: no submission override; use `gutibm-cuda-campaign:17`'s registered 5-attempt host-reclaim policy.

## Hard artifact-contract blocker

`F2b_spat_microscopy` and `F2c_b4_v2_paired` are intentionally fail-closed in this harness. Exact-image smoke evidence shows pure Layer-2 runs exit 0 but do not create the immutable entrypoint's required `output.h5`; their lean/provenance/timeseries/checkpoint artifacts remain container-local and are not uploaded. F2c is additionally blocked because the production calibrated `data/patch_table_v2_locked.json` artifact does not exist. See `LAYER2_ARTIFACT_CONTRACT_BLOCKER.json`.

Independent launch candidates are therefore:

- Wave F2a: 730 arms across five bounded manifests, estimated 40.150 c6i.large instance-hours / `$1.3651` fallback Spot.
- Wave F4a: 100 arms, estimated 29.428 GPU-hours / `$12.36` fallback Spot.

## Staged canaries

Both canaries satisfy the campaign gate shape of 20 independent seeds at one cell. They are generated packages, not submitted jobs.

| Canary | Cell | Seeds | Manifest SHA-256 | Estimate |
|---|---|---:|---|---:|
| F2 CPU | Crypt / anoxic / supply 0.25 | 20262001-20262020 | `727e5fd2a99571c4296353c80c67b5f908bcc0062d011bedaedbb75c6cdc9e2d` | 1.100 instance-h / `$0.0374` |
| F4 GPU | human_commensal / ColE1 pI9.0 burst1e5 / 1pM | 20280401-20280420 | `e87aa905eaba7be517fa9e9551e3fa547f03ac61b1e0f64aa410dd090a26a09a` | 5.8856 GPU-h / `$2.472` |

## Validated dry-run commands

These exact commands were run with `--dry-run`; live AWS validation was read-only (ECR, queue, and job-definition describe calls only). No S3 objects were uploaded and no Batch jobs were submitted.

### F2 CPU canary dry-run

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py submit \
  --wave f2 \
  --manifest experiments/cycle8_ops/canaries/f2/manifest_f2_canary.json \
  --config-root experiments/cycle8_ops/canaries/f2 \
  --job-definition gutibm-stage0-cpu-5cef4d36:2 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id CANARY-LIVE-DRYRUN \
  --record experiments/cycle8_ops/offline_validation/f2_canary_live_dryrun_record.json \
  --retry-attempts 3 \
  --dry-run
```

### F4 GPU canary dry-run

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py submit \
  --wave f4 \
  --manifest experiments/cycle8_ops/canaries/f4/manifest_f4_canary.json \
  --config-root experiments/cycle8_ops/canaries/f4 \
  --job-definition gutibm-cuda-campaign:17 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id CANARY-LIVE-DRYRUN \
  --record experiments/cycle8_ops/offline_validation/f4_canary_live_dryrun_record.json \
  --dry-run
```

### Full independent Wave F2a dry-run

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py submit \
  --wave f2 \
  --manifest experiments/wave_f2/prelaunch_cycle8/manifests/manifest_f2a_knots_anoxic.json \
  --manifest experiments/wave_f2/prelaunch_cycle8/manifests/manifest_f2a_knots_healthy_dtn.json \
  --manifest experiments/wave_f2/prelaunch_cycle8/manifests/manifest_f2a_knots_antibiotic_dtn.json \
  --manifest experiments/wave_f2/prelaunch_cycle8/manifests/manifest_f2a_knots_inflamed_dtn.json \
  --manifest experiments/wave_f2/prelaunch_cycle8/manifests/manifest_f2a_knots_val_colicin.json \
  --config-root experiments/wave_f2/prelaunch_cycle8/manifests \
  --job-definition gutibm-stage0-cpu-5cef4d36:2 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id FULL-F2A-LIVE-DRYRUN \
  --record experiments/cycle8_ops/offline_validation/f2a_full_live_dryrun_record.json \
  --retry-attempts 3 \
  --dry-run
```

### Full Wave F4a dry-run

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py submit \
  --wave f4 \
  --manifest experiments/wave_f4/prelaunch_cycle8/f4a/manifest_f4a.json \
  --config-root experiments/wave_f4/prelaunch_cycle8/f4a \
  --job-definition gutibm-cuda-campaign:17 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id FULL-F4A-LIVE-DRYRUN \
  --record experiments/cycle8_ops/offline_validation/f4a_full_live_dryrun_record.json \
  --dry-run
```

## Post-authorization operating sequence

For a real canary launch, use a fresh timestamped `--launch-id`, remove `--dry-run`, and keep every other argument unchanged. The submitter verifies the archival ECR digest, exact queue shape, exact job-definition image/resources, contiguous array indexes, per-arm config SHA-256, and empty fresh S3 prefixes before submission. It also refuses to overwrite an existing launch record that contains submitted Batch jobs, preventing a later dry-run from erasing live parent-job tracking. With the default no-checkpoint canary commands above, it never sets `CHECKPOINT_S3_PREFIX`.

After submission, use scan-only remediation status:

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py scan \
  --record <launch-record.json> \
  --report <scan-report.json>
```

Collection is fail-closed and can require completeness:

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py collect \
  --record <launch-record.json> \
  --output-dir <collection-dir> \
  --require-complete
```

Canary readout:

```bash
PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py readout-canary \
  --collection <collection-dir>/CYCLE8_COLLECTION.json \
  --expected-arms 20 \
  --report <canary-readout.json>
```

Targeted repair submissions are implemented but intentionally explicit per index. They are dry-run-capable and write immutable repair output paths. Repairs always restart cleanly from step 0 without `CHECKPOINT_S3_PREFIX`: the immutable entrypoint can reconstruct pre-restart trajectory rows only from earlier attempts of the same Batch job, so a standalone checkpoint-resume repair cannot publish a valid step-0 merged trajectory. Do not run a non-dry-run repair without separate explicit repair authorization:

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/repair_jobs.py \
  --wave f2 \
  --launch-record <launch-record.json> \
  --repair-record <repair-record.json> \
  --sub-wave F2a_knots_anoxic \
  --index <failed-index> \
  --job-definition gutibm-stage0-cpu-5cef4d36:2 \
  --retry-attempts 3 \
  --dry-run
```

## Offline validation evidence

`CYCLE8_HARNESS_OFFLINE_VALIDATION.json` records exact dry-run output SHA-256 values, the offline contract tests, Ruff status, exact-image F4a startup smoke, and zero-submission evidence. Full-wave dry-run totals were 730 Wave F2a arms and 100 Wave F4a arms. `F4A_EXACT_IMAGE_STARTUP_SMOKE.json` passes startup/config/HDF5 validation on the exact image but is explicitly CPU-fallback-only because this VM cannot activate CUDA; the F4 Batch canary remains the required CUDA validation.
