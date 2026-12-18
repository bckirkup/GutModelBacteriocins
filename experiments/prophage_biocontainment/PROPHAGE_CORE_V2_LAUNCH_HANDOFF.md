# Prophage Core v2 launch handoff

Generated: `2026-12-18T03:36:00Z`
Execution source: `90175f35d88b1d6f98ffbaa6ac47c2804273cab6` (clean at submission; branch base `6e070bdcbab312be8aba1cbcc6db18002f8c0964`)
Run ID: `671d195d6deb`

## Authorization and launch gates

Investigator authorization was explicit on `2026-12-17` by `bckirkup` for the full `spec14_prophage_biocontainment_prioritized_core_20seed` launch: `4,200` arms across `vivo_core`, `vivo_targeted_sublethal`, `vitro_core`, and `acute_sos_probes`. The authorization followed the completed `12/12` human-vivo runtime canary in PR [#547](https://github.com/bckirkup/GutModelBacteriocins/pull/547) and the completed `280/280` WS2A Confirmation v2 readout in PR [#548](https://github.com/bckirkup/GutModelBacteriocins/pull/548).

Prelaunch validation at the execution SHA passed with live AWS Batch checks enabled (no `--skip-aws`):

| gate | result |
|---|---|
| C++/CUDA drift since `50905c06` | `git diff 50905c06..HEAD -- src/ include/ tests/ CMakeLists.txt` produced zero lines at submission |
| Arms | `4,200` total: `vivo_core=1,200`, `vivo_targeted_sublethal=40`, `vitro_core=2,880`, `acute_sos_probes=80` |
| Locked physics pin coverage | `100%` explicit |
| Input-hash coverage | `100%` |
| Operating-point coverage | `100%` |
| AWS queue/CE validation | PASS: `gutibm-gpu-campaign` -> `gutibm-gpu-campaign-spot-g52`, `SPOT_CAPACITY_OPTIMIZED`, only `g5.2xlarge`, `maxvCpus=16` |
| Conflicting active Batch jobs before submission | `0` |
| Package raw-HDF5 commit guard | PASS; no raw HDF5 or generated bulk package tree committed |

Runtime planning evidence is recorded in `PROPHAGE_CORE_V2_PRELAUNCH_MANIFEST.json` and `PROPHAGE_CORE_V2_PRELAUNCH_VALIDATION.json`. The investigator-reviewed PR #547 measured substitution case is `274.836054` GPU-h, `$115.431143` at the canonical g5.2xlarge Spot table price, and `5.725751` days at two concurrent GPUs. This is an inferred planning substitution for unsampled cells, not a measurement of those cells and not a bound.

## Runtime image identity

Immutable image used for all four Batch job definitions:

`994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:920efead40830a5a72bff27dc21e587e470d76fc6c9a944a0962bda5357a6490`

The mutable `cuda` tag pointed at the pushed manifest list during launch; its linux/amd64 image manifest digest was `sha256:9ef2924dff60d44d34f8829b5522e1972ddc2148388fa84751a8216e5a7e21f7`. The ECR `org.opencontainers.image.revision` label and extracted runtime binary both contain `90175f35d88b1d6f98ffbaa6ac47c2804273cab6`, with no `-dirty` suffix.

Batch job definition: `arn:aws:batch:us-east-1:994254241749:job-definition/gutibm-prophage-core:2` (`8` vCPUs, `28,000` MiB, `1` GPU, attempt timeout `21,600 s`, up to `5` attempts). At `job_vcpus=8` and `maxvCpus=16`, packed concurrency is two children.

## AWS Batch submissions

Submitted at `2026-12-18T03:26:36Z` under run ID `671d195d6deb`:

| shard | array job ID | size |
|---|---|---:|
| `vivo_core` | `4f1ae1c0-796c-49c6-a004-d59dcc49181e` | 1,200 |
| `vivo_targeted_sublethal` | `75bbfd57-0009-4227-a7bc-2aa8eab129b6` | 40 |
| `vitro_core` | `2a50cd76-ce01-4db3-9549-2445f39144e7` | 2,880 |
| `acute_sos_probes` | `8e1c8a13-25ab-41e6-96d7-0fa688533768` | 80 |

Exact S3 input object counts were verified after upload: `vivo_core=1,200`, `vivo_targeted_sublethal=40`, `vitro_core=2,880`, `acute_sos_probes=80`, total `4,200`.

## Identity hashes and S3 roots

- Full package manifest SHA-256: `c6fffa2ad59efa7d617452636555963a62a60d7e6de9d1d1b2aab6ce839fdd65`
- Input inventory SHA-256: `0774a00680e37807e1b3e09c92953a17ec2bb37ef1d52b86d766dac105512d1e`
- Compact prelaunch manifest file SHA-256: `9dd392279a41d20bb08bc1034874ee48e68c18c74e932e634b53e64ca34c85ac`
- AWS record file SHA-256 at launch-handoff generation: `deb1b44dea2344abc2d04aa91add21db1dc82ab6c444797ddf3cc9c7a88ab819`
- Inputs: `s3://gutibm-inputs-994254241749/spec14_prophage_biocontainment_core_v2/90175f35/671d195d6deb/inputs`
- Outputs: `s3://gutibm-outputs-994254241749/spec14_prophage_biocontainment_core_v2/90175f35/671d195d6deb/outputs`
- Checkpoints: `s3://gutibm-outputs-994254241749/spec14_prophage_biocontainment_core_v2/90175f35/671d195d6deb/checkpoints`

The generated input package is intentionally ignored bulk. Regenerate it only when needed at the execution SHA:

```bash
git checkout 90175f35d88b1d6f98ffbaa6ac47c2804273cab6
python/.venv311/bin/python experiments/prophage_biocontainment/prepare_core_factorial.py \
  --output-dir experiments/prophage_biocontainment/core_factorial_v2_package
```

## Post-submission health check

Machine-readable snapshot: `PROPHAGE_CORE_V2_HEALTHCHECK.json`.

At `2026-12-18T03:33:58Z`, approximately seven minutes after submission:

| shard | parent status | RUNNING | RUNNABLE | FAILED |
|---|---|---:|---:|---:|
| `vivo_core` | PENDING | 2 | 1,198 | 0 |
| `vivo_targeted_sublethal` | PENDING | 0 | 40 | 0 |
| `vitro_core` | PENDING | 0 | 2,880 | 0 |
| `acute_sos_probes` | PENDING | 0 | 80 | 0 |

`vivo_core` children `4f1ae1c0-796c-49c6-a004-d59dcc49181e:1` and `:3` entered RUNNING at `2026-12-18T03:32:46Z` and `2026-12-18T03:33:12Z`. CloudWatch startup logs for both show successful S3 input download, `Running /opt/gutibm/gut_ibm (mpi_ranks=1)`, `GutIBM initialized`, and `GPU: ON (device 0)`. Child `:1` was already advancing simulation steps and writing closed restart files during the check. No child in any shard had an immediate container, image, or S3-fetch failure. Remaining children were RUNNABLE behind the two packed g5.2xlarge child slots; the compute environment was ENABLED/VALID with desired `16` vCPUs.

Monitor locally with Benjamin's profile:

```bash
aws --profile PowerUserAccess-994254241749 batch describe-jobs --region us-east-1 \
  --jobs 4f1ae1c0-796c-49c6-a004-d59dcc49181e 75bbfd57-0009-4227-a7bc-2aa8eab129b6 2a50cd76-ce01-4db3-9549-2445f39144e7 8e1c8a13-25ab-41e6-96d7-0fa688533768 \
  --query 'jobs[].{name:jobName,status:status,summary:arrayProperties.statusSummary}'
aws --profile PowerUserAccess-994254241749 batch list-jobs --region us-east-1 \
  --array-job-id 4f1ae1c0-796c-49c6-a004-d59dcc49181e --job-status FAILED
aws --profile PowerUserAccess-994254241749 s3 ls s3://gutibm-outputs-994254241749/spec14_prophage_biocontainment_core_v2/90175f35/671d195d6deb/outputs/ --recursive --region us-east-1
```

## Collection command and checklist

Do not collect into the historical PR #528 artifact names. After the campaign is complete, regenerate the ignored package at the execution SHA and collect into v2-specific artifacts:

```bash
AWS_PROFILE=PowerUserAccess-994254241749 AWS_REGION=us-east-1 \
python/.venv311/bin/python experiments/prophage_biocontainment/collect_core_factorial.py \
  --package-dir experiments/prophage_biocontainment/core_factorial_v2_package \
  --aws-record experiments/prophage_biocontainment/PROPHAGE_CORE_V2_AWS_RECORD.json \
  --run-root experiments/prophage_biocontainment/core_factorial_v2_run \
  --snapshot-dir experiments/prophage_biocontainment/core_factorial_v2_snapshot \
  --ledger experiments/prophage_biocontainment/PROPHAGE_CORE_V2_LEDGER.md \
  --summary-json experiments/prophage_biocontainment/PROPHAGE_CORE_V2_SUMMARY.json \
  --runtime-cost-json experiments/prophage_biocontainment/PROPHAGE_CORE_V2_RUNTIME_COST.json
```

Collection checklist:

1. Confirm every submitted array index has exactly one terminal Batch child state accounting, including Spot retried attempts, before interpreting missing S3 outputs as simulation failures.
2. Require the collector's identity checks to pass: package, execution SHA, manifest SHA-256, submitted shard set, input inventory, and output/checkpoint prefixes.
3. Audit the PR #531 restart-truncation mode explicitly: inspect `truncated_restart_output_count` and `truncated_restart_output_arms` in `PROPHAGE_CORE_V2_SUMMARY.json`. Batch can mark a Spot-retried child `SUCCEEDED` even when restart reconstruction leaves a nonzero-first-step suffix; those rows are not clean complete time series.
4. Use paired common-window contrasts only for rows that actually cover the common horizon. Do not treat checkpoint-restored cumulative final metrics from truncated rows as equivalent to complete output time series.
5. Treat a nonzero collector exit as a compromised campaign readout even when partial ledgers are written; investigate integrity errors, missing arms, download mismatches, or truncation before biological interpretation.
6. Keep raw HDF5 in S3. The collector analyzes one downloaded arm at a time and deletes local raw payloads; commit only lightweight CSV/JSON/Markdown snapshot artifacts.

No raw HDF5 or bulk generated package tree is committed in this launch handoff.
