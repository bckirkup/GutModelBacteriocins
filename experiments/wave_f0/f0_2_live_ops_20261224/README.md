# F0-2 live same-hardware restart-parity operations, round 4

This directory preserves selected inputs, controller events, and outcome logs for the invalid round-4 live F0-2 attempt. The corrected scientific gate result is `../F0_2_LIVE_CLOSURE_ROUND5_20261224.json`; the round-4 closure artifact `../F0_2_LIVE_CLOSURE_20261224.json` is retained only as a corrected invalid/superseded record.

## Invalidation

Round 4 is not valid restart-parity evidence. Seed `20261202` resumed from checkpoint step `389` at 23,340 s, already beyond the canonical 21,600 s horizon, so attempt 2 executed zero post-restart simulation steps. Seed `20261201` remained inside the horizon, but the gate requires both seeds. Round 5 corrected the signal path by starting an in-container watcher before step 180 and firing on the atomically published closed restart file.

The executable round-4 Python controllers are intentionally not carried in the final tree because they encode the invalidated external-checkpoint polling protocol. They remain in this branch's Git history for audit; the valid operational bundle is `../f0_2_live_ops_20261224_r5/`.

## Round-4 protocol disclosure

- Queue/job definition/image: `gutibm-cpu-spot`, `gutibm-stage0-cpu-5cef4d36:2`, digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`.
- Seeds: `20261201`, `20261202`.
- The phase-1 inputs were initially submitted with `total_time=43200.0` only to create a reliable ECS Exec control window on approximately 30-second `c6i.large` jobs. `total_time` truncates the horizon and does not alter pre-SIGTERM dynamics.
- After the controller observed durable S3 checkpoint evidence at step 180 or later, it used ECS Exec to send SIGTERM to the process whose `/proc/<pid>/comm` was exactly `mpirun` and whose command line contained `gut_ibm`.
- Immediately after successful signal delivery and before Batch retry scheduling, the per-index S3 `input.json` object was restored to canonical `total_time=21600.0`. The exact restored objects are preserved as `configs/submitted_canonical_input_0.json` and `configs/submitted_canonical_input_1.json`.
- Batch attempt 1 exited nonzero (`1`) through OpenMPI after the graceful simulation stop; Batch automatically launched attempt 2 and exited `0`. For seed `20261202`, however, the final closed checkpoint was already beyond the canonical horizon, so the retry did not execute restart-parity continuation.

## Files

- `f02_drive2_events.jsonl`: exact controller event evidence, including signal delivery and canonical-input restoration.
- `evaluate_r4.log`: comparator output that was later found insufficient because it did not verify nonzero post-restart continuation.
- `batch_f0_2_control.json`: continuous-control array expansion manifest.
- `batch_f0_2_sigterm_extended_horizon.json`: phase-1 array expansion manifest with the temporary doubled horizon.
- `configs/`: exact control, canonical, extended-horizon, and restored submitted input JSONs.
