# Wave F4b staging and prelaunch readout

Status: **STAGED FOR EXPLICIT AWS CANARY AUTHORIZATION**. No AWS Batch jobs were submitted, no AWS GPU spend occurred, no C++ files or the immutable `5cef4d36` binary/image were changed, and no raw `.h5`/`.h5.gz` files are committed.

## Immutable inputs

- Execution SHA: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f`
- Archival tag verified live in ECR: `release-v2.0.0-5cef4d36`
- Comparator artifact: `experiments/cycle8_ops/f4a_full_launch_20261226T184214Z/F4A_COMPARATOR_SELECTION.json`
  - artifact file SHA-256: `660e9aa9e0587983f400eac86777ec798e36a20301eb24f5639d2c85cb60864a`
  - signed selection SHA-256 embedded in manifests: `f65cc928c3a5b401e8a5a4994c6d37071d51317aa0442ccadeeb6f8a7342b7f1`
  - selected comparator: `cole1_pI6p5_burst1e5` (`PRODUCTION_SIGNED_F4A`, `PASSED_F4A_COMPARATOR_GATE`)

## Production staging

| Sub-wave | Arms | Cells x replicates | Manifest SHA-256 | Live prelaunch |
|---|---:|---:|---|---|
| `F4b_primary` | 140 | 7 x 20 | `8c3b4ba79f64dfa76f0fe811158e788d90325e574f0c4c4c704bc9ef55149831` | passed |
| `F4b_interaction` | 140 | 7 x 20 | `9ef46a16d9ecdeab15b9751a7e8c5a05129d15f783aa68adda8babef65f2d669` | passed |

Both manifests are Tier-2 confirmatory, use `bio_dt = 60.0 s`, preserve the ADV-035 biosafety boundaries, and carry the signed comparator selection. The 280 production config files are under `f4b_primary/` and `f4b_interaction/`.

## Backend and launch-harness verdict

The amended PR #626 oxygen-Robin input gate covers all 280 production arms cleanly: every config has `oxygen.luminal_robin_enabled=true` and `metabolism.uptake_limit=delivery` (140/140 in each sub-wave). No config or readout-gate change is needed.

A targeted launch-harness update was still required: `batch_ops.py` previously fail-closed every non-`F4a` Wave F4 sub-wave. It now accepts exactly the known Wave F4 sub-waves in `WAVE_F4_ALL_WAVES` and still rejects unknown sub-waves fail-closed. Regression coverage is in `python/tests/test_cycle8_ops.py`.

## Local exact-image smoke

`verify_f4b_startup_smoke.py` ran ten representative 600 s startup/short-step containers in the exact immutable image, covering `null`, `cole2` at `1pM`/`1uM`, `cole2_kill_null`, `matched_non_dnase_comparator` (`cole1_pI6p5_burst1e5`), `inducible_lysogen`, and `cole2_sublethal_dnase`.

Result: **10/10 passed**. Every run had return code zero, exact provenance SHA, GPU-compiled binary, `termination_reason_code=0`, complete telemetry keys, clean species conservation, and summary output from step 0 through termination. The local VM has no usable CUDA driver, so chemistry transparently ran on the CPU fallback; this validates startup/schema/conservation but is not CUDA execution evidence. The AWS CUDA path itself was already exercised end-to-end by the 100/100 successful F4a campaign on the same image/jobdef/queue.

The exact Poisson production telemetry gate is intentionally not used as a pass/fail gate for a ten-step smoke: at 600 s the expected induction counts are far below one, so single rare events are mathematically high-z noise rather than production evidence. The smoke records those values diagnostically but gates only startup, schema, conservation, and non-statistical evaluator failures. No production Tier-2 or Poisson gate was weakened.

## Cost projection

Measured F4a unit cost: `0.14226251944444446` GPU-instance-hours/arm; fallback Spot rate `$0.42`/GPU-h.

| Scope | Measured-anchor GPU-h | Measured-anchor Spot | README ceiling GPU-h | README ceiling Spot |
|---|---:|---:|---:|---:|
| one 140-arm production sub-wave | 19.9168 | $8.3650 | 45.254 | $19.01 |
| both production sub-waves (280 arms) | 39.8335 | $16.7301 | 90.508 | $38.02 |
| one 20-arm canary | 2.8453 | $1.1950 | 6.4649 | $2.7157 |
| both canaries (40 arms) | 5.6905 | $2.3900 | 12.9297 | $5.4314 |

## Canary decision

A canary is **still required** before full `F4b_primary` authorization under the standing campaign gate: at least 20 seeds at one cell must be launched, collected, and read out before the full array. The same gate applies before full `F4b_interaction`. F4a proves the shared immutable image/queue/jobdef and S3 artifact path, but it does not replace first AWS validation of the new F4b biological configurations.

Staged zero-AWS canary manifests:

| Canary | Cell | Arms | Manifest SHA-256 |
|---|---|---:|---|
| `F4b_primary` | `susceptible / cole2 / 1pM` | 20 | `4d0127ac9f022a8caa78714a7bb24bd23400a0c1ea893c730875725dffddbb33` |
| `F4b_interaction` | `inducible_lysogen / cole2 / 1pM` | 20 | `9b143b4476ce8c5ce7dc283ef59a85b24faf462353b269a4ab85f5792af9856a` |

Both canary manifests passed live prelaunch validation. Separate production and canary dry-runs validated 280 and 40 arms respectively against the live queue/jobdef/ECR digest with `parent_job_id=None` and `submitted=False` for every entry.

## Authorization sequence

1. Explicitly authorize only the 20-arm `F4b_primary` canary if desired.
2. Collect and read out that canary, then stop for a full-array decision.
3. Only after explicit full-array authorization, launch the 140-arm `F4b_primary` production manifest.
4. Repeat the same canary-then-full authorization sequence for `F4b_interaction`.

## Evidence files

- `WAVE_F4B_STAGING_SUMMARY.json`: machine-readable summary and cost/canary decision
- `WAVE_F4B_PRIMARY_PRELAUNCH_VALIDATION.json`, `WAVE_F4B_INTERACTION_PRELAUNCH_VALIDATION.json`: live production validation
- `WAVE_F4B_PRIMARY_CANARY_PRELAUNCH_VALIDATION.json`, `WAVE_F4B_INTERACTION_CANARY_PRELAUNCH_VALIDATION.json`: live canary validation
- `WAVE_F4B_BACKEND_GATE_COVERAGE.json`: 280/280 oxygen-Robin/delivery coverage
- `WAVE_F4B_EXACT_IMAGE_STARTUP_SMOKE.json`: 10-cell local exact-image smoke
- `WAVE_F4B_PRODUCTION_DRYRUN_RECORD.json`, `WAVE_F4B_CANARY_DRYRUN_RECORD.json`: zero-submission Batch dry-runs
