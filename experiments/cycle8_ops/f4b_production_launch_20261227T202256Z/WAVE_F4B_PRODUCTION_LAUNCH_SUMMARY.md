# Wave F4b Production Launch Summary

Launch ID: `20261227T202256Z`

## Scope and authorization

Benjamin explicitly authorized both full Wave F4b production sub-waves after the 40/40-passing canary readout: `F4b_primary` (140 arms) and `F4b_interaction` (140 arms). No repair jobs, replacement jobs, F2/F3 jobs, On-Demand jobs, checkpoint-enabled jobs, or additional arrays beyond these two production arrays were submitted.

| Sub-wave | Parent array | Arms | Checkpointing |
|---|---|---:|---|
| `F4b_primary` | `a2c3a1fe-3d7f-4038-bd66-a482d98c269d` | 140 | disabled |
| `F4b_interaction` | `19175f5e-3edb-46e5-80a4-206216737e2c` | 140 | disabled |

## Identity and pre-submission validation

Immediately before submission, the live fail-closed dry run passed for both production manifests:

- production manifest SHA-256 `8c3b4ba79f64dfa76f0fe811158e788d90325e574f0c4c4c704bc9ef55149831` for `F4b_primary`;
- production manifest SHA-256 `9ef46a16d9ecdeab15b9751a7e8c5a05129d15f783aa68adda8babef65f2d669` for `F4b_interaction`;
- execution SHA `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`;
- immutable image `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` with live archival tag verification;
- queue `gutibm-gpu-campaign` and job definition `gutibm-cuda-campaign:17`, resolving to the exact immutable digest with 8 vCPU, 28000 MiB, 1 GPU, and 21600 s attempt timeout;
- amended oxygen-Robin `host_forced_delivery` backend gate under `oxygen_robin_host_forced_delivery_accepted_post_canary`;
- 141 input objects uploaded per sub-wave (140 arm inputs plus `manifest.json`);
- zero output objects at initial scan.

## Initial scan

At initial scan, all 280 children were `RUNNABLE` with zero terminal failures:

- `F4b_primary`: 140 `RUNNABLE`, 0 `RUNNING`, 0 `SUCCEEDED`, 0 `FAILED`
- `F4b_interaction`: 140 `RUNNABLE`, 0 `RUNNING`, 0 `SUCCEEDED`, 0 `FAILED`

## Cost projection

Prelaunch measured-anchor projection from F4a remains 19.916752722222224 GPU-instance-hours / `$8.365036143333334` per 140-arm sub-wave and 39.83350544444445 GPU-instance-hours / `$16.73007228666667` for both, using the fallback `$0.42`/GPU-hour planning rate. The README ceiling is 45.254 GPU-hours / `$19.01` per sub-wave. These are planning bounds, not billed-cost measurements.

## Stop condition

Passive monitoring only. Collection/readout may proceed after each sub-wave reaches 140/140 successful children. Any terminal failure requires explicit repair authorization before any repair, cancellation, termination, replacement, or additional submission.
