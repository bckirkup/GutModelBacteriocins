# Two-cell prophage canary partial handoff

Status: partial operational handoff superseded by `CANARY_LEDGER.md` for the censored two-cell readout. The full factorial remains unauthorized.

Execution SHA: `7b63b7d0bc56a3e9aff009e62c6fb4027e844259`
Run id: `023066087ebc`
Array job: `42ddecc8-0ab0-4e69-980b-82a603f02abb`
Image digest: `sha256:a4f878d0b8dcabd7e9b2b97544aa37b461da8ef79622b5ca8dd45d1f6633a4b2`
Output prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_two_cell_canary/7b63b7d0/023066087ebc/outputs`
Checkpoint prefix: `s3://gutibm-outputs-994254241749/prophage_biocontainment_two_cell_canary/7b63b7d0/023066087ebc/checkpoints`

## Final array state at 2026-12-09 21:37 UTC

Array status: 83 succeeded, 57 failed, 0 running, 0 runnable. After the user selected termination of the remaining `vivo` children, indices 86–139 were cancelled before start and running index 85 was terminated. No `vitro` child was touched. No queue mutation or checkpoint deletion was performed.

## Measured `vitro` cell

- 80/80 `vitro` outputs were present and analyzed as `horizon_reached` at step 360 / 21,600 s.
- Zero halt steps and zero failed Batch children were observed in the `vitro` cell.
- In-run wall-clock times were 35.206–41.292 s per arm, mean 38.596 s.
- True `cole2_kill_null` had zero cumulative colicin mortality and zero cross-induction across all 20 seeds.
- Median paired induction deltas across 20 seeds: `cole2-null` +2.0; `cole2-kill_null` +4.0; `cole2_sublethal_dnase-kill_null` +5.0. These complete-`vitro` contrasts are operational canary evidence, not a full-factorial effect-size claim.

## Measured `vivo` rows

| index | arm | seed | measured outcome | Batch wall time | compressed output | checkpoint inventory |
|---:|---|---:|---|---:|---:|---:|
| 80 | null | 20261211 | `dysbiosis_guard` at step 6,545 / 392,700 s (45.45% of horizon); final agents about 40k | 2,645.5 s | 793,051,820 bytes | 112 objects / 1,398,745,122 bytes |
| 81 | cole2 | 20261211 | Batch timeout at 6 h; reached step 7,500 / 14,400 (52.08%), density 6.07e9 cells/mL; no output | 21,600 s | none | 127 objects / 1,273,636,708 bytes |
| 82 | cole2_kill_null | 20261211 | `dysbiosis_guard` at step 6,410 / 384,600 s (44.3%); final agents 40,414 | 14,297 s | 927,370,816 bytes | 109 objects / 1,560,658,529 bytes |
| 83 | null | 20261212 | `dysbiosis_guard` at step 7,225 / 433,500 s (50.2%); final agents 40,323 | 2,932 s | 862,078,202 bytes | 123 objects / 1,519,141,328 bytes |
| 84 | cole2 | 20261212 | Batch timeout at 6 h; reached step 6,840 / 14,400 (47.5%), density 5.91e9 cells/mL; no output | 21,600 s | none | 116 objects / 1,158,194,237 bytes |

Both active `cole2` arms attempted so far timed out before either horizon or density guard. This is a two-seed measured failure mode, not yet a full distributional claim.

## Operational findings

- `checkpoint_retention.sh` cannot prune in the executing image because `jq` is absent; logs repeatedly show `jq: command not found`, so all immutable checkpoints are retained.
- Unpruned `vivo` checkpoint inventories are already about 1.2–1.6 GB per arm.
- Compressed raw `vivo` outputs are about 0.8–0.9 GB even when guard-censored near 44–45% of the horizon.
- The collector has been updated on this branch to download and analyze one arm at a time, stream gzip decompression, delete local raw HDF5 immediately after lightweight extraction, bound committed time series to 500 rows per arm, and inventory checkpoint storage without downloading checkpoints.
- Batch is not draining array indices strictly in order: index 84 started while index 83 remained runnable.
- Runtime is strongly population-dependent and highly variable across arms/seeds. The 44-minute index-80 runtime must not be used as a representative `vivo` arm cost.
- Index 85 suffered a Spot host termination at 20:44 UTC after a 2 h 32 min first attempt; Batch automatically retried on a replacement instance at 20:47 UTC. The retry appears to have resumed from durable checkpoints and was already at step 6,900 / 14,400 by 21:30 UTC, but its log ETA was about 14 h at the observed population-dependent rate.

## Resolved user decision

The user selected termination of the remaining `vivo` children and a censored readout. The final machine-readable and human-readable readout is in `CANARY_SUMMARY.json` and `CANARY_LEDGER.md`; timeout, terminated, and cancelled rows are explicitly classified in `censor_class_counts` rather than silently omitted. Raw HDF5 remains in S3, and `full_factorial_authorized=false`.
