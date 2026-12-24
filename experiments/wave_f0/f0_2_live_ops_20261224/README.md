# F0-2 live same-hardware restart-parity operations, 2026-12-24

This directory preserves the operational inputs, controller, and outcome logs for the valid round-4 live F0-2 gate. The scientific gate result is in `../F0_2_LIVE_CLOSURE_20261224.json`. The two Python controllers are security-hardened archival copies: their scratch root is now a user-private home-cache directory and canonical-input restoration is constrained to the generated canonical path; the scientific inputs, AWS evidence, controller event log, and comparator evidence are unchanged.

## Important replay boundary

These files are an archival operational bundle, not a one-click campaign launcher. `f02_ops.py` is intentionally pinned to evidence root `wavef0/5cef4d36/f02r4`; do not rerun it against that root because checkpoint objects are immutable and the round is already closed. Any future reproduction must copy these scripts and choose a fresh evidence root.

## Round-4 protocol disclosure

- Queue/job definition/image: `gutibm-cpu-spot`, `gutibm-stage0-cpu-5cef4d36:2`, digest `sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`.
- Seeds: `20261201`, `20261202`.
- The phase-1 inputs were initially submitted with `total_time=43200.0` only to create a reliable ECS Exec control window on approximately 30-second `c6i.large` jobs. `total_time` truncates the horizon and does not alter pre-SIGTERM dynamics.
- After the controller observed durable S3 checkpoint `step_000180`, it used ECS Exec to send SIGTERM to the process whose `/proc/<pid>/comm` was exactly `mpirun` and whose command line contained `gut_ibm`.
- Immediately after successful signal delivery and before Batch retry scheduling, the per-index S3 `input.json` object was restored to canonical `total_time=21600.0`. The exact restored objects are preserved as `configs/submitted_canonical_input_0.json` and `configs/submitted_canonical_input_1.json`.
- Batch attempt 1 exited nonzero (`1`) through OpenMPI after the graceful simulation stop; Batch automatically launched attempt 2, which resumed from the final closed checkpoint, recovered `output.attempt_1.h5.gz`, merged the trajectory, and exited `0`.

## Files

- `f02_ops.py`: submission, status, artifact collection, and fail-closed comparator helper.
- `f02_drive2.py`: independent per-child ECS Exec SIGTERM controller used for the valid round.
- `f02_drive2_events.jsonl`: exact controller event evidence, including signal delivery and canonical-input restoration.
- `evaluate_r4.log`: final 2/2 comparator pass output.
- `batch_f0_2_control.json`: continuous-control array expansion manifest.
- `batch_f0_2_sigterm_extended_horizon.json`: phase-1 array expansion manifest with the temporary doubled horizon.
- `configs/`: exact control, canonical, extended-horizon, and restored submitted input JSONs.
