# F0-2 live same-hardware restart-parity operations, round 5

This directory preserves the operational inputs, controller, and outcome logs for the valid live F0-2 gate. The scientific closure result is `../F0_2_LIVE_CLOSURE_ROUND5_20261224.json`. These scripts are archival evidence, not a one-click launcher.

## Round identity

- Exact execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Immutable image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- Archival tag: `release-v2.0.0-5cef4d36`
- Queue/job definition: `gutibm-cpu-spot` / `gutibm-stage0-cpu-5cef4d36:2`
- S3 root: `s3://gutibm-outputs-994254241749/wavef0/5cef4d36/f02r5/`
- Control parent: `0ad0d24d-35b4-48ab-8516-19c5a8340ab0`
- SIGTERM parent: `727c0492-d72d-4e30-b40f-c1fab4e20143`

## Protocol correction

Round 4 is invalid because seed `20261202` resumed from step `389`, already beyond the canonical 21,600-second horizon, and therefore ran zero post-restart simulation steps. Round 5 uses an ECS Exec watcher already running inside each container before step 180. The watcher waits for the atomically published local closed restart `step_*.h5 >= 180`, then sends SIGTERM to the process whose `/proc/<pid>/comm` is exactly `mpirun` and whose command line contains `gut_ibm`.

Phase-1 inputs were submitted with `total_time=43200.0` only to create an ECS Exec control window on approximately 30-second `c6i.large` jobs. `total_time` is a truncation horizon and does not alter dynamics before SIGTERM. Immediately after successful signal delivery and before Batch retry, each S3 `input.json` object was restored to canonical `total_time=21600.0`; attempt 2 ran with the exact continuous-control horizon.

Both watchers fired at closed checkpoint step `180`. Attempt 1 exited `1`; attempt 2 resumed at steps `185` and `204`, executed `175` and `156` post-restart steps respectively, and exited `0` at step `360`.
