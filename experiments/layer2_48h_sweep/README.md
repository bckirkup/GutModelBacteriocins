# B4 48 h 20-Seed Layer-2 Ensemble Sweep (ADV-007 / ADV-019)

Paired `producer` (ColE2 + sensitive) vs `null` (isogenic control + sensitive)
48 h (`172800 s`) Layer-2 `MucusSegment` ensemble sweep on locked PR #529/main
physics.

## Locked Physics Keys Pinned in Every JSON Input

- `metabolism.yield_carbon = 3.18`
- `metabolism.acid_inhibition_enabled = false`
- `metabolism.acid_inhibition_Ki = 2.0`
- `layer3.reattach_p0 = 5.0e-4`
- `layer2.bloom_factor = 100.0`
- `layer2.live_physics_mode = "ladder_delivery"`
- `qssa.drift_envelope_policy = "auto"`
- `closure.enforce_reaction_clip = true`
- `qssa.fmm_near_cutoff = 20.0e-6`

## Compute Policy & Current Execution Status

- Strictly CPU Spot (`c6i.large`, ~$0.28/cell) via `gutibm-cpu-spot`.
- GPU Batch submission is hard-blocked in `submit_cpu_spot.py` to keep the
  16-vCPU GPU Spot quota free.
- **Current blocker:** AWS account `994254241749` does not yet have a
  `gutibm-cpu-spot` compute environment or queue, and `gutibm-devin-role` lacks
  `batch:CreateComputeEnvironment` / `batch:CreateJobQueue`. Once provisioned
  via CloudShell, run `prepare.py` and `submit_cpu_spot.py`, then `analyze.py`
  to enforce PR #531 Spot truncation checks and compute paired drift 95% CIs
  (checking `<5%` `BloomHalted`, `0/20` false exclusion, and
  `|delta| > 2 * SD(null_drift)` without single-crypt demographic ratios).
- Zero raw HDF5 files are committed to git; only lightweight CSV/JSON/Markdown
  summaries live under `experiments/layer2_48h_sweep/`.
