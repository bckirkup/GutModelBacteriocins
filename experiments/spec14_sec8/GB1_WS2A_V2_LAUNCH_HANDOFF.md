# GB-1 / WS2A v2 launch handoff

Generated: `2026-12-17T12:20:30Z`
Execution source: `50905c067a4189915baacf687bf1c0784098045b` (clean at submission; base `4f4afafd0963d4535b1120a95eb54418a24b5517`)

## Gates

| gate | result |
|---|---|
| Serial CTest | `167/167` passed; GPU-labelled tests skipped locally because the VM has no CUDA device |
| Group B local smoke, 5 seeds x 5 treatments | PASS: `25/25` rows complete, `0` dysbiosis halts, `0` legacy plasmid hazards, `73` explicit prophage lyses, ColIa kills `16`, ColB kills `1` |
| Low-iron smoke operating point | `5.0e-3 mol/m^3` carbon, `0.4 h^-1` dilution; no `1.0e-2` fallback needed |
| WS2A v2 prelaunch validation | PASS, `0` errors across `280` arms plus AWS queue/CE shape |
| Human-vivo canary locked pins | PASS, `12/12` inputs explicit (`100%`) |
| Tesla T4 GPU device gate | PASS in run [50038774181](https://github.com/bckirkup/GutModelBacteriocins/actions/runs/50038774181): `100% tests passed, 0 tests failed out of 25`; `gpu_fmm_parity` passed in `13.79 s` |

Smoke table: `experiments/spec14_sec8/GROUPB_WS2A_V2_SMOKE.md`; machine-readable smoke JSON SHA-256 `ea0fc1b15be445a1f33cd493d9522bd31178da999b62bc67d802d74d93e789cf`; CSV SHA-256 `5cba07405e5010820552df18395fe55224bf67fb29b3402274e3b7a10765f4a3`; Markdown SHA-256 `e5c46f2d9d06fab4a09219e238a7e9a48a15efa8029def57fec2b62050255581`. Local smoke binary SHA-256 `7398b45eb670c0bc11aa025771a91f02ac833a6acbe4928ac38615f4a18fd3ed`.

## Runtime image and queue identity

Campaign image used by both Batch job definitions:

`994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:8935d011eb12e8cbc2c3ee449ddef469d4f083167fda45aac9284cd2109bbcaf`

The mutable `cuda` tag currently points at manifest-list digest `sha256:8935d011eb12e8cbc2c3ee449ddef469d4f083167fda45aac9284cd2109bbcaf`; its linux/amd64 image manifest is `sha256:ffc7f45b174f06b291c3860d50e3e287bcf8769c4dd7220e328a047c53b33072`. The ECR revision label and the extracted binary both contain `50905c067a4189915baacf687bf1c0784098045b`, with no `-dirty` suffix. The separate T4 gate image digest was `sha256:2b0403f9994597ffc15bc6bb39f2c6663579107a6e0ee7aa30c58cd40133a67e`.

Queue shape verified before submission: `gutibm-gpu-campaign` -> `gutibm-gpu-campaign-spot-g52`, `SPOT_CAPACITY_OPTIMIZED`, only `g5.2xlarge`, maxvCpus `16`; each child uses `8` vCPUs and `1` GPU, so the packed concurrency bound is `2`.

## AWS Batch submissions

| campaign | array job ID | size | job definition | submitted UTC |
|---|---|---:|---|---|
| WS2A Confirmation v2 | `f6946cfc-a863-41a6-9b9e-c12bb502d1e0` | 280 | `gutibm-ws2a-confirmation-v2:1` | `2026-12-17T11:28:13Z` |
| human-vivo runtime canary | `f8bf3da2-c729-4a2d-9257-ba0f5e3de9db` | 12 | `gutibm-prophage-canary:4` | `2026-12-17T11:28:40Z` |

Initial verification at `2026-12-17T11:39:16Z`: WS2A had `2` SUCCEEDED, `2` RUNNING, `276` RUNNABLE, and `0` FAILED; indices `0` and `3` exited `0` and wrote `outputs/0/output.h5.gz` and `outputs/3/output.h5.gz` (individual runtimes `268.461 s` and `244.103 s`; early corrinoid rows only, not a campaign runtime estimate). The canary had all `12` children RUNNABLE behind the earlier WS2A array and `0` FAILED. This verifies packed two-child startup on the Spot `g5.2xlarge` environment.

### WS2A v2 identity

- Full manifest SHA-256: `6fb50c283ace25a2527464afc7f0621503cf287d63ac2224546f1093fcd0fedb`
- Input inventory SHA-256: `6ae6f2a76bcb193ed795ffd272d0ccba0b2c8f6214ea0cd40bd35cfde5ebfe55`
- Compact manifest file SHA-256: `2b101ac3ab3eba424d43b8a74bdd6f63e7535218c09912d7e2418f68d13013d2`
- Inputs: `s3://gutibm-inputs-994254241749/spec14_workstream2a_confirmation_v2/50905c06/061f0831c529/inputs`
- Outputs: `s3://gutibm-outputs-994254241749/spec14_workstream2a_confirmation_v2/50905c06/061f0831c529/outputs`
- Checkpoints: `s3://gutibm-outputs-994254241749/spec14_workstream2a_confirmation_v2/50905c06/061f0831c529/checkpoints`

Monitor locally:

```bash
aws --profile PowerUserAccess-994254241749 batch describe-jobs --region us-east-1 --jobs f6946cfc-a863-41a6-9b9e-c12bb502d1e0 --query 'jobs[0].arrayProperties.statusSummary'
aws --profile PowerUserAccess-994254241749 batch list-jobs --region us-east-1 --array-job-id f6946cfc-a863-41a6-9b9e-c12bb502d1e0 --job-status FAILED
aws --profile PowerUserAccess-994254241749 s3 ls s3://gutibm-outputs-994254241749/spec14_workstream2a_confirmation_v2/50905c06/061f0831c529/outputs/ --recursive
```

### Human-vivo runtime canary identity

- Full manifest SHA-256: `d068ab3e78d724cf1a481bbce94d7f604b19828e5d1648713f32e5b802c50202`
- Input inventory SHA-256: `6394e600fd2a31f765b05b53646f8d256c1331e184e29f7ccb3070afa9940b79`
- Compact manifest file SHA-256: `95d13d0a24ca368511c504285378be2ab6bb8732396835820f74aeec1feb18ef`
- Inputs: `s3://gutibm-inputs-994254241749/prophage_biocontainment_human_vivo_runtime_canary/50905c06/d4c3f9b4b76d/inputs`
- Outputs: `s3://gutibm-outputs-994254241749/prophage_biocontainment_human_vivo_runtime_canary/50905c06/d4c3f9b4b76d/outputs`
- Checkpoints: `s3://gutibm-outputs-994254241749/prophage_biocontainment_human_vivo_runtime_canary/50905c06/d4c3f9b4b76d/checkpoints`

Monitor locally:

```bash
aws --profile PowerUserAccess-994254241749 batch describe-jobs --region us-east-1 --jobs f8bf3da2-c729-4a2d-9257-ba0f5e3de9db --query 'jobs[0].arrayProperties.statusSummary'
aws --profile PowerUserAccess-994254241749 batch list-jobs --region us-east-1 --array-job-id f8bf3da2-c729-4a2d-9257-ba0f5e3de9db --job-status FAILED
aws --profile PowerUserAccess-994254241749 s3 ls s3://gutibm-outputs-994254241749/prophage_biocontainment_human_vivo_runtime_canary/50905c06/d4c3f9b4b76d/outputs/ --recursive
```

The full `4,200`-arm Prophage Core v2 was **not** submitted and remains unauthorized. The runtime canary record carries `stop_after_canary=true`. No raw HDF5 is committed.
