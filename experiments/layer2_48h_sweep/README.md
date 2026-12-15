# B4 48 h 20-Seed Layer-2 Ensemble Sweep (ADV-007 / ADV-019)

Paired `producer` (ColE2 + sensitive) vs `null` (isogenic control + sensitive)
48 h (`172800 s`) Layer-2 `MucusSegment` ensemble sweep on locked PR #529/main
physics.

## Locked physics keys pinned in every JSON input

- `metabolism.yield_carbon = 3.18`
- `metabolism.acid_inhibition_enabled = false`
- `metabolism.acid_inhibition_Ki = 2.0`
- `layer3.reattach_p0 = 5.0e-4`
- `layer2.bloom_factor = 100.0`
- `layer2.live_physics_mode = "ladder_delivery"`
- `qssa.drift_envelope_policy = "auto"`
- `closure.enforce_reaction_clip = true`
- `qssa.fmm_near_cutoff = 20.0e-6`

The committed compact `manifest.json` summarizes the regenerable 40-cell input
manifest. The full numbered input JSONs are generated bulk under `out/` and are
not committed.

## Compute policy and image provenance

- Strictly CPU Spot (`c6i.large`) via `gutibm-cpu-spot`.
- GPU Batch submission is hard-blocked in `submit_cpu_spot.py` to keep the
  16-vCPU GPU Spot quota free.
- Each Batch job requests 2 vCPU and 3500 MiB; the compute environment is
  validated fail-closed as SPOT with exactly `c6i.large` before submission.
- The execution image is the derived CPU entrypoint image recorded in
  `B4_CPU_IMAGE_RECORD.json`:
  `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:a24ab831cc70010fc99546e7e53298174b808850464e1e09ad7cfb9ea14a56a0`.
  It uses immutable post-merge runtime base
  `sha256:30c94a2254ebd5795b6d63a7ce1240f9cbe3f5181c52601adcd6e34b7c3ed3c9`
  (compiled at `09014e9084a66119700f62502595a7d01c4291d0`) and changes only the
  entrypoint; submit-time provenance checks require exact or runtime-equivalent
  source identity.

## Artifact and truncation model

Layer-2 live-audit runs do **not** produce a normal Simulation `output.h5` and
cannot checkpoint/restart embedded live patches. The authoritative per-cell
artifacts are therefore:

- `layer2_timeseries.csv`
- `layer2_provenance.json`
- `layer2_lineage.csv`
- `status.json`
- `run.log`

`analyze_batch.py` verifies all artifact hashes, requires all 40 Batch jobs to
be `SUCCEEDED`, requires exit code zero plus `horizon_reached` at `172800 s`,
and applies the PR #531 first-step/horizon truncation checks to the
authoritative Layer-2 timeseries. It does not create or require fake HDF5.
Only lightweight CSV/JSON/Markdown summaries are committed; raw artifact
bundles remain in S3.

## Local packaging smoke performed

On 2026-12-15 the post-merge derived image and `layer2_batch_entry.sh`
completed a shortened local end-to-end smoke (300 simulated seconds / 5 steps)
with exit code 0, `horizon_reached`, closed ledger, correct artifact hashes,
and zero `Delivery infeasible`, closure-violation, or dysbiosis lines. This
validates input download, CPU-forced config rewriting, sidecar generation,
hash accounting, gzip upload, and status writing. Smoke artifacts are retained
at `s3://gutibm-outputs-994254241749/layer2_48h_sweep/smoke-9f8fbbe-1797297843/artifacts/smoke/`.
It is **not** scientific validation of the 48 h sweep.

The nested Devin VM required `HWLOC_SYNTHETIC='core:2 pu:1'` because OpenMPI's
hwloc topology probe otherwise raised a SIGFPE inside Docker on this nested
two-core VM. That is treated as a local virtualization artifact, not evidence
of an AWS `c6i.large` failure.

A pre-merge smoke of the older derived image contained repeated step-0 carbon
`Delivery infeasible` warnings inside embedded live patches. Although the
post-merge smoke had zero such lines, packaging smoke still is not proof that
the 48 h delivery/closure numerics are clean. The full sweep readout should
inspect `run.log` and closure/artifact provenance before drawing scientific
conclusions.

## Execution

`gutibm-cpu-spot` is provisioned as an enabled/valid SPOT queue backed by
exactly `c6i.large`; do not fall back to GPU. The execution commands are:

```bash
python/.venv311/bin/python experiments/layer2_48h_sweep/submit_cpu_spot.py \
  --image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:a24ab831cc70010fc99546e7e53298174b808850464e1e09ad7cfb9ea14a56a0
python/.venv311/bin/python experiments/layer2_48h_sweep/analyze_batch.py
```

`submit_cpu_spot.py` writes `B4_CPU_SPOT_AWS_RECORD.json` incrementally while
submitting the 40 independent CPU jobs. `analyze_batch.py` writes
`B4_LAYER2_CELL_SUMMARY.csv`, `B4_LAYER2_ANALYSIS.json`, and
`B4_LAYER2_RESULTS.md`, checking `<5%` `BloomHalted`, the paired false-exclusion
gate, and `|treatment-null drift| > 2 * SD(null_drift)` using segment-wide
paired drift only (never single-crypt demographic ratios).
