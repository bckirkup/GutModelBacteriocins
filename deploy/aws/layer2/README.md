# Layer-2/3 artifact-contract wrapper image

Wave F2b, F2c, and F3 runs write no `output.h5`, so the `entry.sh` in the immutable
`5cef4d36` image cannot collect them. This directory adds one file, `layer2_entry.py`, on
top of that image by digest. No C++ is compiled in the wrapper. The build fails unless
`/opt/gutibm/gut_ibm` and `/opt/gutibm/entry.sh` have their pinned SHA-256 values.
For a newer solver base (including the v2.1.0 native-`CALIBRATED_POST_WAVE_F4` binary),
pass both `--build-arg BASE_IMAGE=<digest>` and `--build-arg GUTIBM_BINARY_SHA256=<64-hex>`;
`batch_ops.py submit` then needs the matching `--expected-binary-sha256` so collection
verifies the same pin recorded in the launch record.

```bash
docker build -f deploy/aws/layer2/Dockerfile -t gutibm:layer2-wrapper-local deploy/aws/layer2
```

## Which path runs

| Config | Path |
|---|---|
| neither `layer2.enabled` nor `layer3.enabled` | `exec` of the unmodified `entry.sh` (`output.h5.gz` contract) |
| `layer2.enabled` (F2b, F2c) or `layer3.enabled` (F3) | the contract below |

## Uploads

`INPUT_S3_*`, `OUTPUT_S3_*`, and `STATUS_S3_URI` resolve as in `entry.sh`. For
`OUTPUT_S3_URI=<stem>.h5.gz`:

| Object | Written |
|---|---|
| `<stem>.layer2/attempt_<N>/<file>` | every declared output, plus any undeclared file the run wrote |
| `<stem>.layer2/attempt_<N>/{execution_metadata.json,input.effective.json,run.log}` | every run that starts the solver |
| `<stem>.layer2/attempt_<N>/attempt_manifest.json` | every run that starts the solver |
| `<stem>.layer2_manifest.json` | last, only on success; collectors should key on this |
| `status.json` | start, periodically, and end |

Declared outputs are `layer2.{timeseries,provenance,checkpoint,lean_snapshot}_file` and
`layer2.audit.lineage_file`, or `layer3.{timeseries,strain_timeseries,provenance,checkpoint}_file`
with the per-host and cage files a co-housed run derives from them. A declared file is
required unless the config means the engine may not write it (`checkpoint_final=false`, or
the audit lineage file); the manifest records the reason. A missing, empty, or unreadable
required file fails the job with exit 5. A failed upload exits 6.

## PatchTableV2 injection

A config with `use_patch_table_v2=true` must be submitted with both variables:

| Variable | Meaning |
|---|---|
| `PATCH_TABLE_V2_S3_URI` | the locked table |
| `PATCH_TABLE_V2_SHA256` | its SHA-256, as recorded in the launch manifest |

The table is downloaded, hash-checked, header-checked, and stored in the job work
directory. `patch_table_v2_path` is rewritten to that copy, and the URI, hash, and original
path go into `execution_metadata.json`. Any problem exits 2 before the solver starts.
Synthetic self-test tables are refused unless `PATCH_TABLE_V2_ALLOW_SELFTEST=1`, which is
for local smokes only.

## Limits

- No checkpoint resume. `CHECKPOINT_S3_*` is rejected and a Batch retry restarts from step 0.
- The Layer-2/3 loops in this binary ignore SIGTERM, so a stop becomes SIGKILL after
  `LAYER2_STOP_GRACE_SECONDS`. Whatever is on disk is then uploaded as a failed attempt.
- `entry.sh`'s free-memory guard does not run on this path.

## Local smoke

`experiments/cycle8_ops/verify_layer2_wrapper_smoke.py` runs F2b, F2c, F3a (single-host and
co-housed), F3b, F3c, Layer-1 parity, SIGTERM, and rejection cases against a local S3 mock.
Results: `experiments/cycle8_ops/LAYER2_WRAPPER_SMOKE.json`.
