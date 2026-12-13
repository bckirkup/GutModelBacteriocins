# AWS Batch practice path (novice / paste-safe)

Planning detail: [`docs/AWS_BATCH.md`](../../docs/AWS_BATCH.md).

**Region:** `us-east-1` only.  
**First goal:** one tiny GPU smoke job → `SUCCEEDED` + file in S3.

## Why your multi-line pastes break

Long commands with `\` line continuations fail easily when:

- a trailing space sneaks in after `\`
- CloudShell / Word / Slack wraps or “smart-quotes” the text
- nested `"..."` JSON inside a shell command gets mangled

**Fix:** do not paste giant multi-line CLI blobs. Run the numbered scripts below (one short command each). JSON lives in files under `deploy/aws/policies/` or temp files the scripts write.

## Split of work

| Step | Where | Command |
|------|--------|---------|
| Build + push CUDA image | **Laptop** (needs Docker) | `bash deploy/aws/01_push_image.sh` |
| Create S3 / IAM / Batch | Laptop **or CloudShell** | `bash deploy/aws/02_setup_practice_stack.sh` |
| Submit smoke job | Laptop **or CloudShell** | `bash deploy/aws/03_submit_smoke.sh` |
| Watch job | Laptop **or CloudShell** | `bash deploy/aws/04_watch_job.sh <jobId>` |

CloudShell is great for AWS CLI, but **cannot build** the CUDA Docker image. Do step 01 on a machine with Docker.

### Windows / PowerShell

If you run on Windows without bash, use the PowerShell ports instead of the `.sh` scripts
(same behavior, region pinned to `us-east-1`, `$env:BUCKET` respected):

```powershell
$env:BUCKET = "your-existing-bucket"   # optional
.\deploy\aws\02_setup_practice_stack.ps1
.\deploy\aws\05_setup_campaign_stack.ps1
```

`env.ps1` is the equivalent of `env.sh` (dot-source it to inspect resolved names:
`. .\deploy\aws\env.ps1`). The image build is just `docker build`/`docker push`
(see step 01), which is identical on any OS.

## One-time laptop prep

1. Install Docker Desktop and start it.
2. Install [AWS CLI v2](https://docs.aws.amazon.com/cli/latest/userguide/getting-started-install.html).
3. Run this **one line**, then answer the prompts (region = `us-east-1`):

```bash
aws configure
```

4. Check identity with this **one line**:

```bash
aws sts get-caller-identity
```

5. Clone this repo and `cd` into it.

## Step-by-step (copy one line at a time)

From the **repo root**:

```bash
bash deploy/aws/01_push_image.sh
```

```bash
bash deploy/aws/02_setup_practice_stack.sh
```

```bash
bash deploy/aws/03_submit_smoke.sh
```

Copy the printed `jobId`, then:

```bash
bash deploy/aws/04_watch_job.sh PASTE_JOB_ID_HERE
```

When it says `SUCCEEDED`, download with this **one line** (ACCOUNT is your 12-digit account id):

```bash
aws s3 cp s3://gutibm-outputs-ACCOUNT/practice/smoke_gpu/output.h5.gz ./output.h5.gz
```

Or, after sourcing env:

```bash
source deploy/aws/env.sh
```

```bash
aws s3 cp "s3://${OUTPUT_BUCKET}/practice/smoke_gpu/output.h5.gz" ./output.h5.gz
```

## CloudShell-only for steps 02–04

If the image is already in ECR from your laptop:

1. Open CloudShell (console terminal icon), region `us-east-1`.
2. Clone the repo **or** upload the `deploy/aws/` folder plus `experiments/smoke_gpu.json`.
3. Run the same `02` / `03` / `04` one-liners above.

## Pass checklist

- Batch job status = `SUCCEEDED`
- CloudWatch / run log shows `GPU: ON (device …)` (not a silent CPU fallback).
  Smoke jobs set `REQUIRE_GPU=1` so the entrypoint fails the job (exit 42) if
  that banner is missing; with that guard, Batch `SUCCEEDED` is enough to trust CUDA.
- `output.h5.gz` exists under `s3://gutibm-outputs-<account>/practice/...`

## Scripts in this folder

| File | Role |
|------|------|
| `env.sh` | Shared account/region/bucket names (sourced by others) |
| `01_push_image.sh` | Local Docker build → ECR |
| `02_setup_practice_stack.sh` | S3 + IAM + Batch CE/queue/job def (On-Demand `g4dn.xlarge`) |
| `03_submit_smoke.sh` | Upload `smoke_gpu.json` + submit one job (`REQUIRE_GPU=1`) |
| `04_watch_job.sh` | Poll until SUCCEEDED/FAILED; prints `gut-ibm-aws-status` when available |
| `05_setup_campaign_stack.sh` | Spot GPU CE + queue + job def for Stage 3 (`g5.2xlarge`, one GPU/run) |
| `09_ecr_retention.sh` | Admin-run ECR lifecycle policy and preview for disposable `gutibm` images |
| `10_pin_campaign_g52.sh` | Admin-run repair that pins the campaign queue to exactly `g5.2xlarge` / 16 max vCPU for two-job quota packing |
| `entry.sh` | Container entrypoint (S3 → `gut_ibm` → S3; immutable `restart/step_*.h5` + `latest.json`; Spot IMDS; memory guard; optional `REQUIRE_GPU`) |
| `Dockerfile` | CUDA + MPI + HDF5 image |
| `submit_array_example.sh` | Later: array jobs (after smoke works) |
| `policies/*.json` | IAM trust documents (no paste required) |

## Progress and cost (local clone + AWS profile)

After `pip install -e ./python` (or `.[dev]`):

```bash
# Live job report (Batch + S3 status.json)
gut-ibm-aws-status <jobId> --checkpoint-prefix "s3://${OUTPUT_BUCKET}/…/ckpt" --array-index 0

# Rough campaign cost before submit
gut-ibm-aws-estimate --instance-type g5.2xlarge --wall-hours 24 --array-size 12
```

`04_watch_job.sh` also accepts `CHECKPOINT_S3_PREFIX` / `STATUS_S3_URI` /
`OUTPUT_S3_PREFIX` so each poll shows sim `%` and Spot hints, not only Batch
state. Full triage table: [`docs/AWS_BATCH.md`](../../docs/AWS_BATCH.md)
“Phase Observability”.

### Array output QA (after SUCCEEDED)

Prove the artifacts are useful, not just green:

```bash
python -m gut_ibm_tools.aws_batch_qa \
  --output-prefix "s3://${OUTPUT_BUCKET}/practice/smoke_gpu_batch/out" \
  --input-prefix  "s3://${INPUT_BUCKET}/practice/smoke_gpu_batch/jobs" \
  --work-dir batch_qa_work
```

This downloads each `output.h5.gz`, joins seed from the matching `input.json`,
prints final agents / death events / a summary fingerprint, and **fails** if
fingerprints collide (seed-sensitivity gate for Stage 3 arrays).

## Use your own S3 bucket (optional)

`env.sh` derives `gutibm-inputs-<account>` / `gutibm-outputs-<account>` by
default, but you can point at an **existing bucket you own** — it is never
recreated (the `head-bucket` guard in `02` skips `aws s3 mb`), and the job role
policy is scoped to whatever these resolve to. Export **before** running the
scripts:

| Env var | Effect |
|---------|--------|
| `BUCKET` | One shared bucket for both inputs and outputs (use key prefixes, e.g. `s3://my-bucket/gutibm/jobs`) |
| `INPUT_BUCKET` / `OUTPUT_BUCKET` | Set input/output buckets individually |

```bash
export BUCKET=my-existing-bucket
bash deploy/aws/02_setup_practice_stack.sh
```

## Campaign (Stage 3) commands

After the smoke path works, run the campaign stack (details + full export
commands in [`docs/AWS_BATCH.md`](../../docs/AWS_BATCH.md) “Phase 5”). Region
`us-east-1`, one GPU instance per run, Spot + checkpoint resilience.

| Step | Command |
|------|---------|
| Roles + bucket (idempotent) | `bash deploy/aws/02_setup_practice_stack.sh` |
| Campaign Spot GPU stack | `bash deploy/aws/05_setup_campaign_stack.sh` |
| Export dry-run (parity check) | `python -m gut_ibm_tools.aws_batch_export experiments/diversity_campaign/stage3_campaign/batch_kd_sweep.json --input-prefix … --output-prefix … --job-queue "$JOB_QUEUE_CAMPAIGN" --job-definition "$JOB_DEFINITION_CAMPAIGN" --dry-run` |
| Export + submit array | same command without `--dry-run` (add `--checkpoint-prefix …` for Spot resume) |
| Watch | `bash deploy/aws/04_watch_job.sh <jobId>` |

Overridable campaign env vars: `CAMPAIGN_MAX_VCPUS` (default 16, two packed `g5.2xlarge` jobs),
`CAMPAIGN_ONDEMAND_FALLBACK=1` (add On-Demand fallback CE),
`COMPUTE_ENV_CAMPAIGN` / `JOB_QUEUE_CAMPAIGN` / `JOB_DEFINITION_CAMPAIGN`.

## After smoke works

See `docs/AWS_BATCH.md` for Spot flip, array jobs, and Stage 3 on `g5.2xlarge`. Do not start there.
