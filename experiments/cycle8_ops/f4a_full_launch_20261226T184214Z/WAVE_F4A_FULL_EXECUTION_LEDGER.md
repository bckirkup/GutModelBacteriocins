# Wave F4a full campaign execution ledger

Status: **submitted and passively monitored**. This is execution evidence, not authorization for repairs, F4b, or any other campaign.

## Authorization scope

Benjamin explicitly authorized the full 100-arm Wave F4a GPU-Spot campaign in session chat at 2026-12-26 13:38 EST. This launch used exactly the amended-gate package merged in PR #626.

## Immutable execution identity

- Launch ID: `20261226T184214Z`
- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- Queue: `gutibm-gpu-campaign`
- Job definition: `gutibm-cuda-campaign:17`
- Manifest SHA-256: `a3e7549cd52d0a185ecbf00d680a0b8c90c6ba2cad4ff35918565d453f18a744`
- Backend gate: `oxygen_robin_host_forced_delivery_accepted_post_canary`
- Expected execution backend: `host_forced_delivery`
- Checkpoints: disabled; no `CHECKPOINT_S3_PREFIX`

## Submission evidence

- Parent array job: `7820ba19-7712-457b-b7fe-607205cefc5d`
- Array size: 100
- Submitted: yes
- Uploaded input objects: 101 (100 arm inputs + manifest)
- Input prefix: `s3://gutibm-inputs-994254241749/wavef4/5cef4d36/20261226T184214Z/f4a/inputs`
- Output prefix: `s3://gutibm-outputs-994254241749/wavef4/5cef4d36/20261226T184214Z/f4a/outputs`
- Launch record: `WAVE_F4A_FULL_LAUNCH_RECORD.json`

## Initial scan

Initial scan `WAVE_F4A_SCAN_20261226T184458Z.json`: 100/100 children `RUNNABLE`, zero terminal failures.

## Operational boundaries

No repair jobs, replacement jobs, cancellations, terminations, F4b submissions, On-Demand fallback, or F2/F3 Batch submissions are authorized. If any child reaches terminal FAILED, stop and ask Benjamin before repair. Collection/readout may proceed only after all effective children succeed without terminal failure.
