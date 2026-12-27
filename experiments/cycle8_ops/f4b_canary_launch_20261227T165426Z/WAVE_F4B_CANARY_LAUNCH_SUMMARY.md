# Wave F4b Canary Launch Summary

Launch ID: `20261227T165426Z`

## Scope

Two authorized 20-arm one-cell canaries were submitted from the merged Wave F4b staging artifacts in PR #635. No production F4b arrays, repair jobs, replacement jobs, F2/F3 jobs, On-Demand jobs, or checkpoint-enabled jobs were submitted.

| Sub-wave | Cell | Parent array | Arms | Checkpointing |
|---|---|---:|---:|---|
| `F4b_primary` | `susceptible / cole2 / 1pM` | `ef624193-3f92-4737-b2e5-96ffe304b357` | 20 | disabled |
| `F4b_interaction` | `inducible_lysogen / cole2 / 1pM` | `57f3e69f-d047-4f61-b90b-03618ca80513` | 20 | disabled |

## Identity and validation

- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Immutable image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- Verified live archival tag: `release-v2.0.0-5cef4d36`
- Queue: `gutibm-gpu-campaign` (`ENABLED`/`VALID`, Spot `g5.2xlarge` compute environment)
- Job definition: `gutibm-cuda-campaign:17`, resolving to the exact immutable digest, 8 vCPU, 28000 MiB, 1 GPU, 21600 s attempt timeout
- Expected backend gate: oxygen-Robin `host_forced_delivery` under `oxygen_robin_host_forced_delivery_accepted_post_canary`
- Fail-closed prelaunch validation passed for both 20-arm manifests immediately before submission
- Input upload verification: 21 objects per sub-wave (20 arm inputs plus `manifest.json`); zero output objects at initial scan

## Initial scan

At initial scan, both parent arrays were `RUNNABLE` for all 20 children with zero terminal failures:

- `F4b_primary`: 20 `RUNNABLE`, 0 `RUNNING`, 0 `SUCCEEDED`, 0 `FAILED`
- `F4b_interaction`: 20 `RUNNABLE`, 0 `RUNNING`, 0 `SUCCEEDED`, 0 `FAILED`

## Cost bound

Measured-anchor projection from F4a (`0.14226251944444446` GPU-instance-hours/arm): 2.845250388888889 GPU-hours per 20-arm canary, 5.690500777777778 GPU-hours for both. At the fallback `$0.42`/GPU-hour planning rate these are `$1.1950` per canary and `$2.3900` for both. These are planning bounds, not billed-cost measurements.

## Stop condition

Passive monitoring only. Collection/readout may proceed after each canary reaches 20/20 successful children. Any terminal failure requires explicit repair authorization before any repair, cancellation, termination, replacement, or full production submission.
