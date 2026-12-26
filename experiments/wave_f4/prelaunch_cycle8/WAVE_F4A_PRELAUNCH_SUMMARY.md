# Wave F4a Cycle 8 Prelaunch Package

No AWS Batch jobs were submitted. The 100-arm F4a manifest was generated at `bio_dt = 60.0 s` with live archival ECR verification and passed `validate-prelaunch --require-signed-bio-dt`.

- Arms: **100**
- Estimated GPU time: **29.428 GPU-h**
- Estimated wall time at 2x GPU packing: **14.714 h**
- Estimated Spot cost: **$12.36** at the harness fallback `$0.42/GPU-h`
- Queue: `gutibm-gpu-campaign`
- GPU job definition: `gutibm-cuda-campaign:17`

## GPU job definition

Registered and verified ACTIVE revision `gutibm-cuda-campaign:17` (`arn:aws:batch:us-east-1:994254241749:job-definition/gutibm-cuda-campaign:17`), pinning exact digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` with one GPU resource requirement. The revision inherits the prior GPU campaign shape: 8 vCPUs, 28000 MiB, `REQUIRE_GPU=1`, privileged container, retry attempts 5, and 21600 s attempt timeout. No Batch jobs were submitted.
