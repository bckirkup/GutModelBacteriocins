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
  `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:0c4c948ba6f2fe61243699cb5ceeef8bd416b5778b4c83884c19e38c557d0895`.
  It uses the immutable existing runtime base and changes only the entrypoint;
  submit-time provenance checks require exact or runtime-equivalent source
  identity.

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

On 2026-12-14 the derived image and `layer2_batch_entry.sh` completed a
shortened local end-to-end smoke (300 simulated seconds / 5 steps) with exit
code 0 and uploaded all expected sidecar artifacts. This validates input
download, CPU-forced config rewriting, sidecar generation, hash accounting,
gzip upload, and status writing. It is **not** scientific validation of the
48 h sweep.

The nested Devin VM required `HWLOC_SYNTHETIC='core:2 pu:1'` because OpenMPI's
hwloc topology probe otherwise raised a SIGFPE inside Docker on this nested
two-core VM. That is treated as a local virtualization artifact, not evidence
of an AWS `c6i.large` failure.

The smoke log also contained repeated step-0 carbon `Delivery infeasible`
warnings inside embedded live patches. Those warnings were transient in the
smoke but mean the packaging smoke must not be interpreted as proof that the
48 h delivery/closure numerics are clean. The full sweep readout should inspect
`run.log` and closure/artifact provenance before drawing scientific conclusions.

## Execution once the queue exists

`gutibm-cpu-spot` is currently absent in account `994254241749`; do not fall
back to GPU. After the user provisions the queue, the intended execution is:

```bash
python/.venv311/bin/python experiments/layer2_48h_sweep/submit_cpu_spot.py \
  --image 994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:0c4c948ba6f2fe61243699cb5ceeef8bd416b5778b4c83884c19e38c557d0895
python/.venv311/bin/python experiments/layer2_48h_sweep/analyze_batch.py
```

`submit_cpu_spot.py` writes `B4_CPU_SPOT_AWS_RECORD.json` incrementally while
submitting the 40 independent CPU jobs. `analyze_batch.py` writes
`B4_LAYER2_CELL_SUMMARY.csv`, `B4_LAYER2_ANALYSIS.json`, and
`B4_LAYER2_RESULTS.md`, checking `<5%` `BloomHalted`, the paired false-exclusion
gate, and `|treatment-null drift| > 2 * SD(null_drift)` using segment-wide
paired drift only (never single-crypt demographic ratios).
