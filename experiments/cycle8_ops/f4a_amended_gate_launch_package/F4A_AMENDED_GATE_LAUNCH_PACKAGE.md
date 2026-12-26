# Cycle 8 Wave F4a amended-gate launch package

Status: **staged only; zero full-campaign AWS Batch jobs submitted**. Benjamin accepted `host_forced_delivery` for oxygen-Robin F4a on 2026-12-26 after the PR #625 canary readout. This file is an operational package, not launch authorization.

## Decision and scope

The amended backend gate applies only to F4a-style delivery configs with:

- `oxygen.luminal_robin_enabled = true`
- `metabolism.uptake_limit = delivery`

The immutable `5cef4d36` runtime intentionally bypasses GPU delivery for luminal-Robin species as the Stage 0 exact CPU-vs-GPU O2 parity bridge, so `host_forced_delivery` is the expected execution backend for these configs. The Batch harness now fail-closes non-oxygen-Robin or non-delivery F4 inputs before submission and records `expected_execution_backend = host_forced_delivery` in launch records.

## Canary amended-gate result

Canary launch `20261226T130923Z`, parent array `a0ce500e-9862-434e-b0e2-b1b4aab0c4a1`:

- 20/20 Batch children succeeded
- 20/20 readout-valid under the amended backend gate
- 20/20 reached the 240 h horizon with `termination_reason_code = 0`
- final population min/max: 14/131; zero-population arms: 0
- measured runtime: 2.881368 GPU-instance-hours
- measured canary fallback Spot cost: `$1.2102` at `$0.42/GPU-h`

The original failed-backend evidence is preserved in `experiments/cycle8_ops/canary_launch_20261226T130923Z/WAVE_F4_CANARY_FAILURE_ANALYSIS.json`; the passing amended-gate collection/readout is in this directory.

## Full F4a package

- Manifest: `experiments/wave_f4/prelaunch_cycle8/f4a/manifest_f4a.json`
- Manifest SHA-256: `a3e7549cd52d0a185ecbf00d680a0b8c90c6ba2cad4ff35918565d453f18a744`
- Arms: 100
- Oxygen-Robin delivery configs verified: 100/100
- Original model estimate: 29.428 GPU-h / `$12.36`
- Canary-measured scaled estimate: **14.406842 GPU-h** / **7.203421 wall-h at 2x GPU packing** / **$6.0509** at `$0.42/GPU-h`
- Queue/job definition: `gutibm-gpu-campaign` / `gutibm-cuda-campaign:17`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- `bio_dt`: 60.0 s
- Checkpoints: omit `CHECKPOINT_S3_PREFIX`
- Retry policy: use the registered job definition policy; no submission override

The full-package dry-run validated the live queue, job definition, exact digest, contiguous indexes, per-arm hashes, oxygen-Robin gate, and fresh S3 path shape without uploading inputs or submitting jobs. Dry-run record SHA-256: `7a99a60934189fdd648954f79a1d005e5a91c7147d8250b0a35d822a2c952edb`.

## Exact eventual submission command template

Do not execute this without explicit authorization immediately before execution. Use a fresh timestamped launch ID and a launch-record path that does not already exist:

```bash
AWS_PROFILE=gutibm PYTHONPATH=experiments:python python/.venv311/bin/python \
  experiments/cycle8_ops/batch_ops.py submit \
  --wave f4 \
  --manifest experiments/wave_f4/prelaunch_cycle8/f4a/manifest_f4a.json \
  --config-root experiments/wave_f4/prelaunch_cycle8/f4a \
  --job-definition gutibm-cuda-campaign:17 \
  --execution-sha 5cef4d3617f26aee4b050fcdf96b39324a9a55b6 \
  --launch-id <FRESH-UTC-LAUNCH-ID> \
  --record <NEW-LAUNCH-RECORD-PATH>.json
```

## Remaining independent blockers

- Full F4a submission still requires explicit authorization immediately before execution.
- Wave F2a failed its canary horizon/population-stop gate and remains blocked independently.
- F2b/F2c remain blocked by the immutable Layer-2 artifact contract; F2c also lacks production `data/patch_table_v2_locked.json`.
