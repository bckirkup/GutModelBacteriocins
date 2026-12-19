# AWS Batch Deployment Plan (CUDA, Spot / low priority)

Plan for running production GutIBM jobs on AWS when desktop/WSL cannot finish
full campaigns (especially Stage 3: 7-day biology, 2 mm domain, GPU chemistry).

**Status:** Phase 1 CUDA smoke green on Batch (Jul 2026); campaign path next.
**Region (pinned):** `us-east-1` (co-locate ECR, S3, Batch).
**Primary workload (later):** `experiments/diversity_campaign/stage3_campaign/`.
**Practice workload (now):** `experiments/smoke_gpu.json` (+ optional
`smoke_gpu_batch.json`).

For the pre-campaign throughput and resume calibration, see
[AWS_CALIBRATION_6H.md](AWS_CALIBRATION_6H.md).

The Devin monitoring role includes read-only `ecs:DescribeContainerInstances`
and `ec2:DescribeInstances` access so calibration throughput can be attributed
to the EC2 instance type rather than inferred from rates. The widened campaign
pool intentionally trades predictability for Spot availability, so this
attribution is needed before deciding whether to constrain the pool.
`ec2:DescribeInstances` does not support resource-level scoping and therefore
uses `"Resource": "*"`. These permissions are read-only and describe-only.

## Goals

| Goal | Detail |
|------|--------|
| Finish full runs | Stage 3 / diversity paradox scale that OOMs or crawls on a desktop |
| Low priority / cost | Prefer Spot interruptible capacity over On-Demand |
| CUDA | Production chemistry path with `gpu_enabled: true` |
| Batch semantics | Many independent sims (seeds × Kd × mechanisms), not one forever-job |
| Resume | Survive Spot reclaim via HDF5 checkpoint + S3 |
| Fit existing tools | Same local **Docker + AWS CLI → ECR** habit as other projects; reuse `batch_runner` JSON |

Non-goals for v1: multi-node MPI rings, NCCL multi-GPU, interactive login nodes,
Terraform/CDK, or replacing local Stage 1–2 validation.

## Decisions (locked / recommended)

| Topic | Choice | Notes |
|-------|--------|-------|
| Region | **`us-east-1`** | Locked |
| Infra style | **AWS CLI + Docker + checked-in JSON** (no Terraform for v1) | Matches local Crusher→ECR workflow; Batch resources created once via CLI |
| Scheduler | **AWS Batch** (EC2 GPU), not Fargate | Fargate has **no NVIDIA GPUs**; keep the Docker/ECR muscle memory, change only the compute backend |
| Practice instance | **`g4dn.xlarge`** (T4, 16 GB VRAM) | Cheapest common GPU Spot class for tiny smokes |
| Campaign instance | **`g5.2xlarge` only** | One 8-vCPU/1-GPU job per instance; the campaign CE is pinned so one job cannot land on `g5.4xlarge` and consume the entire 16-vCPU L-3819A6DF Spot quota |
| Scale-to-zero | `minvCpus: 0`, `desiredvCpus: 0` on every GPU CE | An idle queue holds no instances; the first submit provisions, the last completion terminates |
| Attempt timeout | `PRACTICE_JOB_TIMEOUT_SECONDS` (3 h), `CAMPAIGN_JOB_TIMEOUT_SECONDS` (24 h) | Registered on the job definition, so no unmonitored GPU container bills indefinitely. A timed-out campaign attempt resumes from its S3 checkpoint; it is **not** a Spot reclaim (see skill `gutibm-campaign-ops`) |
| Shared memory | `linuxParameters.sharedMemorySize: 2048` | `/dev/shm` for CUDA/MPI host staging |
| First jobs | **`experiments/smoke_gpu.json`** then `smoke_gpu_batch.json` | Prove CUDA path before Stage 3 |
| Image build | **Laptop `docker build` + `aws ecr get-login-password` push** | Same as existing Fargate deploys; GHA→ECR later if desired |
| First campaign (after smoke) | **`batch_baseline.json`** (3 seeds) | Smaller than the 12-run Kd sweep; validate cost/wall time once |

## Why not Fargate (even though you already use it)

Crusher_to_the_Bridge on Fargate is the right pattern for **CPU** containers:
build locally → push ECR → run managed tasks.

GutIBM CUDA needs host NVIDIA drivers + GPU device mapping. That is **Batch
managed EC2** with `ECS_AL2023_NVIDIA` (or equivalent GPU AMI), job definition
`resourceRequirements: [{type: GPU, value: 1}]`. Workflow stays familiar:

```
docker build → docker tag → aws ecr … push → aws batch submit-job
```

The image build passes its source revision to CMake through the
`GUTIBM_GIT_SHA` Docker build argument. HDF5 artifacts record that identity in
`/run_provenance/` alongside the parser-compatible resolved configuration and
runtime rank count. Batch supplies `AWS_BATCH_JOB_ID`; an image digest may be
provided as `GUTIBM_IMAGE_DIGEST`. These optional runtime fields are omitted
when unset. `/provenance/` remains per-kill provenance and is distinct from
`/run_provenance/`.

instead of `aws ecs run-task` / Fargate.

## Constraints from the code today

1. **Chemistry grid is per-rank full domain.** Stage 3 at `dx = 2 µm` on
   2 mm × 2 mm × 100 µm ≈ **50 M cells** → ~**8 GB host + 8 GB VRAM** chem
   alone (`experiments/diversity_campaign/README.md`).
2. **Stage 3 batches default to `mpi_ranks: 1`.** Prefer **1 GPU process per
   job** for v1.
3. **GPU FMM far-field still walks on CPU** for large trees — need host RAM,
   not a GPU-only tiny box.
4. **Checkpoint restart exists** (`checkpoint_file` / `checkpoint_step`).
5. Build CUDA arches for target GPUs: T4=`75`, A10G=`86` (image defaults to
   `75;86;89`).

## Recommended architecture (v1)

```
Laptop (AWS CLI + Docker)              AWS us-east-1
─────────────────────────              ────────────────────────────────
docker build deploy/aws/Dockerfile ──► ECR  …/gutibm:cuda
aws s3 cp smoke_gpu.json           ──► S3   gutibm-inputs-…
aws batch submit-job               ──► Batch Spot/OnDemand GPU queue
                                         │
                                    g4dn.xlarge (practice) /
                                    g5.2xlarge (campaign)
                                         │
                                    entry.sh → gut_ibm
                                         │
                                    S3 gutibm-outputs-… / CloudWatch Logs
```

| Piece | Choice | Why |
|-------|--------|-----|
| Scheduler | AWS Batch managed CE | GPU + Spot + array jobs; scales to 0 |
| Compute | EC2 Spot GPU (`SPOT_PRICE_CAPACITY_OPTIMIZED`) | Low priority / cost |
| Practice CE | Prefer `g4dn.xlarge` (optionally On-Demand for first green run) | Fast feedback, cheap fails |
| Campaign CE | Multi-AZ Spot with single-GPU campaign sizes | Stage 3 VRAM/RAM; the CE should search every available subnet in its VPC |
| Container | ECR + `deploy/aws/Dockerfile` | Same push path as Fargate apps |
| Storage | S3 prefixes in `us-east-1` | Spot-safe artifacts |
| IAM | Job role scoped to those prefixes | No keys in the image |
| IaC | None for v1 — CLI once, commit the JSON blobs under `deploy/aws/` | Avoid infra yak-shave before CUDA works |

## Instance sizing

### Practice / smoke (do this first)

| Instance | GPU | When |
|----------|-----|------|
| **`g4dn.xlarge`** | T4 16 GB | **Default for Phase 1–1b** (`smoke_gpu`, Stage 1-sized grids) |

`experiments/smoke_gpu.json` is ~20 agents, 100 µm domain, `dx = 5 µm` — chemistry
memory is negligible. Goal is “CUDA path ran on Batch,” not science.

### Full Stage 3 (later)

| Instance | GPU | Fit |
|----------|-----|-----|
| `g4dn.2xlarge` | T4 16 GB / 32 GB RAM | Usable Stage 3 candidate |
| **`g5.2xlarge`** | A10G 24 GB / 32 GB RAM | **Campaign default** |
| `g6.2xlarge` | L4 24 GB | If Spot is cheaper in `us-east-1` |

Compute environment tip: list **families or several sizes** and let Spot
allocation pick (`SPOT_PRICE_CAPACITY_OPTIMIZED`). Job definition still asks for
`GPU=1` + enough memory. Keep the CE in multiple AZs: a single-AZ GPU Spot
search is the narrowest possible search for the scarcest capacity class and
can present as a job queued forever with a healthy CE and no error anywhere.

## Practice path (Phase 1) — concrete

Do **not** start with Stage 3. Order:

1. **Local CUDA binary smoke** (optional if you have a GPU laptop/WSL):

   ```bash
   ./rebuild_and_run.sh --cuda on --reuse-build --mode single \
     --config experiments/smoke_gpu.json --mpi-ranks 1
   ```

2. **Build & push image** (same muscle memory as Crusher→ECR).

   Prefer the paste-safe script (avoids fragile multi-line CLI / JSON):

   ```bash
   bash deploy/aws/01_push_image.sh
   ```

   Manual equivalent (quote `CUDA_ARCHS`; trailing spaces after `\` break pastes):

   ```bash
   export AWS_REGION=us-east-1
   ACCOUNT=$(aws sts get-caller-identity --query Account --output text)
   REPO="${ACCOUNT}.dkr.ecr.${AWS_REGION}.amazonaws.com/gutibm"
   aws ecr create-repository --repository-name gutibm --region "$AWS_REGION" || true
   aws ecr get-login-password --region "$AWS_REGION" | docker login --username AWS --password-stdin "${ACCOUNT}.dkr.ecr.${AWS_REGION}.amazonaws.com"
   docker build -f deploy/aws/Dockerfile -t gutibm:cuda --build-arg 'CUDA_ARCHS=75;86;89' .
   docker tag gutibm:cuda "${REPO}:cuda"
   docker push "${REPO}:cuda"
   ```

3. **One-time Batch GPU stack** — prefer:

   ```bash
   bash deploy/aws/02_setup_practice_stack.sh
   ```

   That creates S3 buckets, IAM roles, On-Demand `g4dn.xlarge` CE
   (`ECS_AL2023_NVIDIA`), queue `gutibm-gpu-practice`, and job definition
   `gutibm-cuda`. Flip the CE to Spot after the first green run if desired.

4. **Upload smoke config & submit one job**:

   ```bash
   bash deploy/aws/03_submit_smoke.sh
   bash deploy/aws/04_watch_job.sh <jobId>
   ```

5. **Pass criteria for Phase 1:**
   - Job `SUCCEEDED`
   - CloudWatch / run log shows GPU init (not silent CPU fallback); smoke
     submits with `REQUIRE_GPU=1` so missing `GPU: ON` fails the job
   - `output.h5.gz` lands in S3 and gunzips / opens with `gut_ibm_tools`

6. **Phase 1b — tiny array:** expand `smoke_gpu_batch.json` (2 seeds) to two
   S3 inputs; submit array size 2. Still on `g4dn.xlarge`.

Only after 1b is boring: move CE to include `g5.2xlarge` / Spot-heavy and try
one Stage 3 baseline seed.

## GitHub Actions physical GPU verification

The `gpu-device-tests` workflow is the verification of record for GPU
behavior. For pull requests touching CUDA sources, GPU tests, or the GPU test
image, it builds the same `deploy/aws/Dockerfile.gputest` image used by the
manual T4 gate, pushes a commit-specific tag to ECR, registers a
digest-pinned `gutibm-gputest` Batch job definition, and submits
`REQUIRE_GPU=1 ctest -L gpu --output-on-failure` to the
`gutibm-gpu-practice` queue. The runner requires both a successful Batch job
and `GPUTEST_STATUS=0` in its CloudWatch log; a missing device, log stream, or
status is a failure, never a skip.

### One-time GitHub OIDC setup

An AWS administrator must create the GitHub OIDC provider and least-privilege
role once:

```bash
bash deploy/aws/08_setup_github_oidc.sh
```

The script creates or updates the role using
`deploy/aws/policies/github-oidc-trust.json` and
`deploy/aws/policies/github-oidc-permissions.json`. It prints a role ARN.
Store that ARN as the repository **variable**
`GUTIBM_AWS_GPU_DEVICE_ROLE_ARN` (not as a workflow secret). The trust policy
allows this repository's pull-request and branch workflow subjects only.

The permissions policy can push only to the `gutibm` ECR repository, register
only `gutibm-gputest` definitions, submit/inspect device jobs on the
practice queue, read the Batch CloudWatch log group, and pass the two existing
Batch runtime roles. Campaign queues, campaign job definitions, campaign
images, and campaign tags are explicitly outside the device-gate procedure.

The workflow uses GitHub OIDC through
`aws-actions/configure-aws-credentials`. If
`GUTIBM_AWS_GPU_DEVICE_ROLE_ARN` is absent, it fails explicitly rather than
skipping the physical-device gate. Its concurrency group is per Git ref so
the four-vCPU practice compute environment is not oversubscribed.

The complete procedure is also available for an authorized local run:

```bash
bash scripts/run_gpu_device_tests.sh
```

The script accepts `AWS_REGION`, `ECR_REPOSITORY`, `GUTIBM_IMAGE_TAG`,
`BATCH_QUEUE`, and `BATCH_JOB_DEFINITION` overrides, but rejects campaign
resource names and refuses to overwrite an existing image tag. It prints
`IMAGE_BUILD_PUSH_SECONDS`, `BATCH_QUEUE_WAIT_SECONDS`,
`BATCH_CONTAINER_SECONDS`, `BATCH_JOB_SECONDS`, and `END_TO_END_SECONDS` for
cost and latency tracking. `BATCH_QUEUE_WAIT_SECONDS` covers Batch creation
until container start, `BATCH_CONTAINER_SECONDS` covers the container attempt,
and `BATCH_JOB_SECONDS` covers creation until the terminal state. If a
workflow is cancelled while its job is non-terminal, the script terminates
that submitted job before exiting.

Fork pull requests are skipped because the workflow executes the pull
request's Dockerfile inside the AWS account; same-repository pull requests and
manual `workflow_dispatch` runs are eligible.

## Job model (campaigns)

Prefer **Batch array index = one simulation** from a `batch_runner` manifest.
Do **not** run a multi-hour local `batch_runner` loop as one Spot task until
checkpoint→S3 resume is solid.

## Spot interruption strategy

Closed **restart artifacts** (not the live analysis `output.h5`) are the Spot/fork
primitive:

1. C++ writes `restart/step_NNNNNN.h5` on `restart.interval_steps` (Tier 2: agents +
   lineage + genome + **grid** + clock), flush+close, atomic rename.
2. `entry.sh` scans that directory every `CHECKPOINT_INTERVAL_SECONDS` (default 300),
   uploads each file **immutably** to `CHECKPOINT_S3_PREFIX/step_*.h5`, and updates
   `latest.json` (uri, size, sha256, fidelity). Never overwrites an existing step object.
3. Resume reads `latest.json` (or `CHECKPOINT_S3_URI`) → validates with `h5ls`
   (`/agents/` + `/grid/`) → injects `checkpoint_file`. Corrupt objects are quarantined
   (`.corrupt.<ts>`) and the job exits 3 — it does **not** clobber S3 with an empty stub.
4. IMDSv2 Spot notice → SIGTERM → final closed restart upload → non-zero exit so Batch retries.
5. Enable **S3 versioning** on the outputs bucket as a seatbelt.
6. Campaign job def `retryStrategy` retries `Host EC2*` reclaim reasons.

**Science contract:** Tier 2 restores population, chemistry, and serialized
per-rank simulation/immigration RNG state (PR #490/#472), so a same-seed,
same-rank-count Spot resume is a bitwise continuation (`hdf5_rng_replay`).
Forking with a new `seed` (or different rank count) reseeds the RNG (PR #492);
document seed forks as population-state branches.

**Cadence (Stage 3):** `restart.interval_steps: 60` (~1 h sim at `bio_dt=60`) is a
good default; entry sync every 300 s uploads whatever closed files appeared.

## Midstream burn-in and forks

Shared colonization is expensive (~$70/seed for a full week). Prefer:

1. Run [`3a_burnin.json`](../experiments/diversity_campaign/stage3_campaign/3a_burnin.json)
   (2 simulated days) with checkpoints → `s3://…/campaign/burnin_seed1001/ckpt/`.
2. Fork Kd / motility / ensemble seeds from `latest.json`:

```bash
gut-ibm-aws-branch \
  --from "s3://${OUTPUT_BUCKET}/campaign/burnin_seed1001/ckpt/latest.json" \
  --overlay experiments/diversity_campaign/stage3_campaign/3_kd_sweep_1e-7.json \
  --seed 2001 --total-time 604800 \
  --out-prefix "s3://${OUTPUT_BUCKET}/campaign/fork_kd1e-7_seed2001" \
  --job-queue gutibm-gpu-campaign \
  --job-definition gutibm-cuda-campaign
```

Keep a few full-from-scratch seeds as statistical controls so shared-burn-in bias
stays visible.

## Phase Observability — progress, usefulness, cost

**Run AWS commands from a local clone with an AWS profile.** This cloud agent
environment does not manage live Batch jobs.

For AWS CloudShell, clone the repository rather than uploading only one script.
The capacity-widening script also requires `jq`:

```bash
git clone https://github.com/bckirkup/GutModelBacteriocins.git
cd GutModelBacteriocins
jq --version
bash deploy/aws/07_widen_campaign_capacity.sh --dry-run
bash deploy/aws/07_widen_campaign_capacity.sh
```

If `env.sh` is not beside a numbered deployment script, it will stop and ask
you to clone the repository instead of attempting to source a misleading path.

### What you get while a job is RUNNING

| Signal | Where |
|--------|--------|
| `pct=` / `rate=` / `eta_s=` | gut_ibm stdout → CloudWatch (each `output_interval`) |
| `status.json` heartbeat | S3 beside `latest.json` / restart prefix (or next to output) |
| Batch state + reclaim reason | `describe-jobs` / `gut-ibm-aws-status` |
| Usefulness triage hints | Warnings from `gut-ibm-aws-status` (not auto-cancel) |

Progress line shape (parsed by `entry.sh`):

```text
Step 10  t=600s  dt=60s  global_agents=50  local_agents=50  mu_avg=5e-4  pct=10  rate=1.2  eta_s=4500
```

For long campaigns, consider `output_interval` 600 s so CloudWatch and heartbeats
update more often than the default 3600 s.

### Operator commands

```bash
# One-screen report (Batch + status.json + Spot / usefulness hints)
gut-ibm-aws-status <jobId> \
  --checkpoint-prefix "s3://${OUTPUT_BUCKET}/campaign/kd_sweep/ckpt" \
  --array-index 0

# Post-hoc array QA: download outputs, join seeds, assert fingerprints differ
gut-ibm-aws-qa \
  --output-prefix "s3://${OUTPUT_BUCKET}/practice/smoke_gpu_batch/out" \
  --input-prefix  "s3://${INPUT_BUCKET}/practice/smoke_gpu_batch/jobs"

# Watch loop (uses gut-ibm-aws-status when installed)
CHECKPOINT_S3_PREFIX="s3://${OUTPUT_BUCKET}/campaign/kd_sweep/ckpt/0/" \
  bash deploy/aws/04_watch_job.sh <jobId>

# Rough $/run before submit (checked-in us-east-1 table)
gut-ibm-aws-estimate --instance-type g5.2xlarge --wall-hours 24 --array-size 12
gut-ibm-aws-estimate --list-prices
# Optional interrupt sensitivity:
gut-ibm-aws-estimate --instance-type g5.2xlarge --wall-hours 24 \
  --interrupt-every-hours 6 --checkpoint-overhead-hours 0.25

# Fork from an immutable burn-in restart
gut-ibm-aws-branch \
  --from "s3://${OUTPUT_BUCKET}/campaign/burnin_seed1001/ckpt/latest.json" \
  --overlay experiments/diversity_campaign/stage3_campaign/3_kd_sweep_1e-7.json \
  --seed 2001 --total-time 604800 \
  --out-prefix "s3://${OUTPUT_BUCKET}/campaign/fork_kd1e-7_seed2001" \
  --job-queue gutibm-gpu-campaign \
  --job-definition gutibm-cuda-campaign \
  --dry-run
```

### Spot reclaim vs crash vs biology failure

| Symptom | Likely cause |
|---------|----------------|
| Batch `statusReason` starts with `Host EC2*`; `status.json` has `spot_interruption=true` | Spot reclaim (retry should resume from `latest.json`) |
| Resume attempt exits 134 / HDF5 "bad object header"; S3 object suddenly tiny | Old live-copy path — fixed by closed immutable restarts; quarantine and re-burn-in if needed |
| `status.json` has `memory_pressure=true` / state `memory_pressure` | Graceful stop before OOM; **do not** auto-retry same size — use larger instance / job-def memory, then resume from `latest.json` |
| Job FAILED, stale `status.json` (age ≫ sync interval), no Spot/memory flags | Hang / hard OOM kill without flush |
| `global_agents≤1` or population-stop in logs; job SUCCEEDED early | Biology collapse (usefulness warning) |
| `mu_avg` very low for many heartbeats | Washout-risk triage hint |
| CUDA init missing / silent CPU fallback in logs | Config/image GPU path problem |

### Memory guard (avoid hard OOM kills)

Job definitions already cap container memory (`14000` practice / `28000` campaign MiB)
and Stage 3 needs ~8 GB host + ~8 GB VRAM (`experiments/diversity_campaign/README.md`).
That sizing alone does **not** prevent mid-run growth from being OOM-killed.

`entry.sh` also:

1. Samples `MemAvailable`, cgroup free (Batch limit), and `nvidia-smi` free VRAM into `status.json`.
2. Before start and each sync interval, if effective free RAM &lt; `MEMORY_MIN_AVAILABLE_MB` (default **2048**) or GPU free &lt; `GPU_MIN_FREE_MB` (default **512**), SIGTERM → checkpoint + `memory_pressure` status → exit **without** Batch Spot-style auto-retry (same box would fail again).
3. Disable with `MEMORY_GUARD=0`; tune floors via env on the job definition / submit overrides.

`gut-ibm-aws-status` warns on `memory_pressure`, or soft `low_memory` / `low_gpu_memory` when free drops below 4 GiB / 1 GiB.

Usefulness warnings from `gut-ibm-aws-status` are **triage hints only** (v1 does
not auto-cancel jobs for biology signals).

### Filling the Measured results table

After practice / baseline smokes on a machine with credentials:

1. Note instance type, Spot vs On-Demand, wall time from Batch `startedAt`→`stoppedAt`.
2. Estimate `$` with `gut-ibm-aws-estimate --wall-hours …` (or multiply wall hours × table rate).
3. Paste into the Measured table below.
4. Use those wall hours for campaign cost planning before large arrays.

## Container

See `deploy/aws/Dockerfile` and `entry.sh`. Multi-arch default
`CMAKE_CUDA_ARCHITECTURES=75;86;89` covers practice T4 and campaign A10G/L4.

## IAM and networking (minimal)

- Job role: S3 R/W on `gutibm-inputs-*` / `gutibm-outputs-*` prefixes only.
- Logs → CloudWatch (no SSH).
- S3 gateway endpoint in the VPC when HDF5 gets large (Stage 3).
- Everything in **`us-east-1`**.

## Cost control knobs

| Knob | Effect |
|------|--------|
| Practice on `g4dn.xlarge` first | Failures stay cheap |
| Spot after first green run | Primary savings |
| `minvCpus=0` | Scale to zero when idle |
| Array granularity | One bad seed ≠ whole sweep |
| HDF5 schedule | Agents/grid dumps dominate S3 |
| Gzip HDF5 | Storage + transfer |

## Phased delivery

### Phase 0 — Decide

- [x] Architecture: Batch + GPU EC2 + ECR + S3 (not Fargate)
- [x] Region: `us-east-1`
- [x] Infra style: CLI + Docker (no Terraform v1)
- [x] Practice instance: `g4dn.xlarge`
- [x] Campaign instances: multi-AZ CE with single-GPU sizes that fit 8 vCPU / 28 GB / GPU=1
- [x] Practice configs: `experiments/smoke_gpu.json`, `smoke_gpu_batch.json`

### ECR image retention

An administrator should install the `gutibm` ECR lifecycle policy from
CloudShell after the repository accumulates disposable CUDA device-test
images:

```bash
bash deploy/aws/09_ecr_retention.sh
```

The policy expires untagged images after one day and retains the newest three
`gputest-*` images. **A Batch job definition pinning an immutable digest is not
sufficient retention protection by itself**: if the only tag pointing at that
digest is mutable/shared (for example `cuda`) and the tag is overwritten or
removed, the digest becomes untagged and expiration-eligible even though Batch
continues to reference it. Every campaign image must therefore carry a
campaign-specific permanent tag attached to the exact digest, and preflight
must validate both the digest and that permanent tag before submission. Rerun
`deploy/aws/06_setup_devin_role.sh` afterward so the Devin role can prune
future leftovers.

Runtime-image dependency checks must run inside the executing image, not just
on the operator host. Campaign images can omit shell utilities such as `jq`;
checkpoint retention or manifest parsing that depends on them should use Python
stdlib code or explicitly install/test the utility in the image before launch.

### Phase 1 — CUDA smoke on Batch (done Jul 2026)

- [x] Draft `deploy/aws/Dockerfile`, `entry.sh`
- [x] Paste-safe practice scripts (`deploy/aws/01`–`04` + README)
- [x] Create ECR repo + push `gutibm:cuda` from laptop (`01_push_image.sh`)
- [x] Create Batch GPU CE/queue/job definition in `us-east-1` (`02_setup_practice_stack.sh`
      previously created CE/JD/roles; PowerUser completed missing ECR/S3/queue)
- [x] One On-Demand job with `smoke_gpu.json` (`03` + watch; job
      `1fa5bae6-8860-441b-b1bb-9eeb3c8f31af`)
- [x] Confirm GPU path in logs + S3 output (`GPU: ON (device 0)`,
      `REQUIRE_GPU=1`, `output.h5.gz` opens in `gut_ibm_tools`)
- [x] Parser-fix re-smoke after `\uXXXX` support (`04cc2257-33f3-4bac-930c-205a053d9991`;
      no legacy-fallback warning; nested `initial_strains` applied)
- [x] Phase 1b: array of 2 from `smoke_gpu_batch.json`
      (`f12ed608-efea-4e69-954d-5d6a18988ce3`, both children SUCCEEDED)

### Phase 2 — Single Stage 3 seed on `g5.2xlarge`

- [x] Campaign CE/queue/job-def sized for `g5.2xlarge` (one GPU per run) via `05_setup_campaign_stack.sh`
- [ ] One `3a_baseline` / `batch_baseline` seed (submit a single index of `batch_baseline.json`)
- [ ] Record wall time / $ in Measured section below

### Phase 3 — Array export from batch manifests

- [x] Helper: `batch_*.json` → S3 job tree + `submit-job` (`gut_ibm_tools.aws_batch_export` / `gut-ibm-aws-export`)
- [x] Parity with `batch_runner --dry-run` (shared `parse_batch_config` / `build_job_config`; unit-tested for `batch_kd_sweep.json` + `batch_baseline.json`)

### Phase 4 — Spot resilience

- [x] Checkpoint → S3 + auto-resume (C++ closed `restart/step_*.h5`; `entry.sh` immutable upload + `latest.json`)
- [x] Midstream branch CLI (`gut-ibm-aws-branch`)
- [x] Retry policy; Spot-only (or Spot-with-fallback) CE (`05` Spot CE `SPOT_CAPACITY_OPTIMIZED` + `retryStrategy` retrying `Host EC2*`; set `CAMPAIGN_ONDEMAND_FALLBACK=1` for an On-Demand fallback CE)
- [x] IMDSv2 Spot notice → SIGTERM + checkpoint/status flush (`entry.sh`)

### Phase Observability

- [x] Progress lines: `pct` / `rate` / `eta_s` in `simulation.cpp`
- [x] Authoritative run termination: audit `/run_provenance/termination_cause_code`
  (and `termination_cause`/`termination_detail`) rather than inferring
  completion from a log line; code `5` means the run is incomplete/unknown.
- [x] S3 `status.json` heartbeat from `entry.sh`
- [x] `gut-ibm-aws-status` + richer `04_watch_job.sh`
- [x] `gut-ibm-aws-estimate` checked-in us-east-1 price table
- [x] Usefulness triage warnings (population / low μ / stale heartbeat / Spot)

### Phase 5 — campaign deploy (concrete)

Region `us-east-1`. Assumes the image is already in ECR (`01_push_image.sh`).
Run from the repo root, one line at a time (paste-safe scripts). To use an
**existing bucket you own** instead of the derived `gutibm-inputs/outputs-<account>`
buckets, export `BUCKET` (shared) or `INPUT_BUCKET` / `OUTPUT_BUCKET` before
sourcing/running — differentiate with key prefixes, e.g.
`s3://my-bucket/gutibm/jobs`. Existing buckets are never recreated.

1. **Roles + bucket** (re-run `02`; idempotent, creates nothing you already own):

   ```bash
   bash deploy/aws/02_setup_practice_stack.sh
   ```

2. **Campaign Spot GPU stack** (CE + queue + job def, one GPU per run):

   ```bash
   bash deploy/aws/05_setup_campaign_stack.sh
   ```

   Creates `gutibm-gpu-campaign-spot` (Spot single-GPU sizes across every
   available subnet in the selected VPC, `SPOT_CAPACITY_OPTIMIZED`,
   `maxvCpus=${CAMPAIGN_MAX_VCPUS:-16}`), queue
   `gutibm-gpu-campaign`, and job def `gutibm-cuda-campaign` (8 vCPU / 28 GB /
   `GPU=1`, `retryStrategy` for Spot reclaims).

3. **Widen an existing campaign CE (admin credentials only):**

   ```bash
   bash deploy/aws/07_widen_campaign_capacity.sh --dry-run
   bash deploy/aws/07_widen_campaign_capacity.sh
   ```

   The dry run performs the describe calls and prints the exact replacement CE
   and queue-update payloads without creating a CE, changing the queue, or
   changing the legacy CE state.

   The script derives the VPC from the CE's existing subnet, discovers every
   available subnet in that VPC, and creates or reuses a service-linked-role
   replacement CE with the single-GPU instance-type list. It waits for the new
   CE to become `VALID`/`ENABLED`, repoints the queue to it, and prints the
   resulting configuration. It never changes job definitions. The scoped
   GutIBM role intentionally lacks the EC2 discovery and Batch update
   permissions required by this admin-only operation.

   A legacy campaign CE created with `AWSBatchServiceRole` cannot update its
   subnets or instance types at all. The script therefore creates a distinct
   `gutibm-gpu-campaign-spot-v2` CE without `--service-role`, so Batch uses
   `AWSServiceRoleForBatch`, then repoints the queue to the new CE and drops
   the legacy CE from the queue order. The old CE is left enabled; it is not
   retained as a lower-order fallback because its single-AZ capacity cannot be
   repaired. The existing queued job is associated with the job queue, not a
   CE; [AWS Batch schedules jobs using the queue's current
   compute-environment order](https://docs.aws.amazon.com/batch/latest/userguide/compute_environments.html),
   so repointing the queue does not require resubmitting it.

   The practice stack's `02_setup_practice_stack.{sh,ps1}` still creates its
   separate practice CE with the legacy role. That CE is intentionally outside
   this campaign-capacity replacement; do not use it for Stage 3 campaign jobs.

4. **Dry-run the array export** (no uploads, no submit — verify count + inputs):

   ```bash
   source deploy/aws/env.sh
   python -m gut_ibm_tools.aws_batch_export \
     experiments/diversity_campaign/stage3_campaign/batch_kd_sweep.json \
     --input-prefix "s3://${INPUT_BUCKET}/campaign/kd_sweep/jobs" \
     --output-prefix "s3://${OUTPUT_BUCKET}/campaign/kd_sweep/out" \
     --checkpoint-prefix "s3://${OUTPUT_BUCKET}/campaign/kd_sweep/ckpt" \
     --job-queue "${JOB_QUEUE_CAMPAIGN}" \
     --job-definition "${JOB_DEFINITION_CAMPAIGN}" \
     --dry-run
   ```

4. **Submit** (drop `--dry-run`): uploads per-index `input.json` and submits one
   array job of size 12 (`gpu_enabled:true`, `MPI_RANKS=1`, prefixes wired to
   `entry.sh`):

   ```bash
   python -m gut_ibm_tools.aws_batch_export \
     experiments/diversity_campaign/stage3_campaign/batch_kd_sweep.json \
     --input-prefix "s3://${INPUT_BUCKET}/campaign/kd_sweep/jobs" \
     --output-prefix "s3://${OUTPUT_BUCKET}/campaign/kd_sweep/out" \
     --checkpoint-prefix "s3://${OUTPUT_BUCKET}/campaign/kd_sweep/ckpt" \
     --job-queue "${JOB_QUEUE_CAMPAIGN}" \
     --job-definition "${JOB_DEFINITION_CAMPAIGN}"
   ```

5. **Watch** the printed array `jobId`:

   ```bash
   bash deploy/aws/04_watch_job.sh <jobId>
   ```

Outputs land at `s3://${OUTPUT_BUCKET}/campaign/kd_sweep/out/<index>/output.h5.gz`.
Start smaller with `batch_baseline.json` (3 runs) to measure cost/wall time first.

### Phase 6 — Optional later

- [ ] GitHub Actions → ECR
- [ ] Terraform/CDK if the CLI stack becomes painful to recreate
- [ ] Multi-rank MPI when chemistry is domain-decomposed

## Still open (low urgency)

1. Whether campaign CE is Spot-only or 80/20 Spot/On-Demand after smoke.
2. Bucket naming (`gutibm-inputs-<account>` vs a shared research bucket).
3. CloudWatch custom metrics / dashboards (heartbeat JSON is enough for v1).
4. Auto-cancel on usefulness warnings (triage-only today).
5. **PowerUser IAM gap:** SSO `PowerUserAccess` cannot `iam:PutRolePolicy`. For the
   Phase 1 smoke, S3 access was granted with **bucket policies** on
   `gutibm-inputs/outputs-<account>` allowing `gutibm-batch-job-role`. An admin
   should eventually run `02_setup_practice_stack.sh` (or put the matching
   inline role policy) so identity-based access matches the scripts.
6. ~~**JSON parse warning on Batch**~~ — fixed in `ConfigJson` (`\uXXXX` /
   surrogate pairs). Re-smoke + Phase 1b array after image push showed no
   legacy-fallback warning and nested keys applied.

## Relation to existing docs

| Doc | Role |
|-----|------|
| `experiments/smoke_gpu.json` | Phase 1 CUDA practice config |
| `experiments/diversity_campaign/README.md` | Memory floors, Stage 3 batches |
| `docs/BATCH_RUNNER.md` | Local sweep semantics to mirror as array jobs |
| `docs/SCALING.md` | Agent/grid scaling |
| `src/gpu/README.md` | Device kernels |
| `deploy/aws/` | Dockerfile, entrypoint, **paste-safe** `01`–`04` practice scripts |

## Measured results

| Config | Instance | Spot? | Wall time | $/run | Notes |
|--------|----------|-------|-----------|-------|-------|
| `smoke_gpu` (first) | `g4dn.xlarge` | No (OD) | ~3.1 s container; ~4 min queue→done | ~$0.05 (0.1 h OD table) | `1fa5bae6-…`; GPU ON; had JSON legacy fallback before parser fix |
| `smoke_gpu` (parser fix) | `g4dn.xlarge` | No (OD) | ~3.3 s container | ~$0.05 | `04cc2257-…`; no JSON warning; 20 agents from nested strains; `REQUIRE_GPU=1` |
| `smoke_gpu_batch` ×2 | `g4dn.xlarge` | No (OD) | ~4–5 s / child | ~$0.05 | Array `f12ed608-…`; both SUCCEEDED; seeds 4092/4093 → final agents 13 vs 12; `gut-ibm-aws-qa` fingerprints differ |
| `3a_baseline` seed | `g5.2xlarge` | | | | Phase 2 |
| `single_source_transport_assay_v1` ×18 | `g4dn/g5` pool | Spot | ~6 min array; 5.4–7.0 s / child | n/a | Array `dd6c6a43-…` on SHA `3078c5a5`, job def `gutibm-cuda-campaign:10` (3600 s); 18/18 SUCCEEDED; instance not pinned per child |
| `adaptive_ecology_refinement_v1` ×12 | `g4dn/g5` pool | Spot | ~50 min array; 140–258 s / child | n/a | Array `f97f8c67-…` on SHA `3078c5a5`, job def `gutibm-cuda-campaign:11` (7200 s); 12/12 SUCCEEDED; producers 226–258 s, nulls 140–144 s; all dysbiosis-guard halted at 20000 s; instance not pinned per child |
| `receptor_selection_campaign_v1` Stage D ×15 | `g4dn/g5` pool | Spot | ~52 min array; 140–271 s / child | n/a | Array `06e22770-…` on SHA `3078c5a5`, job def `gutibm-cuda-campaign:11` (7200 s); 15/15 SUCCEEDED; all dysbiosis-guard halted at 20000 s; instance not pinned per child |

These `device_delivery` ecological and Stage D runs completed 285–340
biological steps in 140–271 s of wall time, roughly 0.5–0.8 wall-seconds per
biological step at 17,000–30,000 agents, i.e. one to two orders of magnitude
faster per step than the 16.8–25.3 s/step recorded for the earlier
large-population campaign configuration. These are different configurations;
per-step cost must be measured for the configuration actually being planned,
not carried over. Cost was not itemized for these arrays.
