# Wave F4a Cycle 8 Prelaunch Package

No AWS Batch jobs were submitted. The 100-arm F4a manifest was generated at `bio_dt = 60.0 s` with live archival ECR verification and passed `validate-prelaunch --require-signed-bio-dt`.

- Arms: **100**
- Estimated GPU time: **29.428 GPU-h**
- Estimated wall time at 2x GPU packing: **14.714 h**
- Estimated Spot cost: **$12.36** at the harness fallback `$0.42/GPU-h`
- Queue: `gutibm-gpu-campaign`

## GPU job-definition blocker

The exact CUDA-capable archival image digest built from `5cef4d36` exists and is live-verified with archival tag `release-v2.0.0-5cef4d36`, but the read-only Batch scan found **no ACTIVE job definition** combining that digest with a GPU resource requirement. A GPU job definition revision must be registered before F4a submission; do not substitute the older active `gutibm-cuda-campaign` revisions because they pin pre-5cef4d36 digests.
