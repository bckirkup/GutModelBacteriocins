# Workstream 2A Confirmation v2 pre-launch manifest

Status: **PASS** dry-run validation; **not submitted** and not launch-authorized.

| item | value |
|---|---:|
| package | `spec14_workstream2a_confirmation_v2_locked_physics` |
| array size | 280 arms |
| paired seeds | 20 |
| explicit locked-physics pin coverage | 100.0% |
| input hash coverage | 100.0% |
| raw HDF5 committed in scoped paths | False |
| AWS Batch queue/CE dry-run | PASS |

Block geometry: 140 corrinoid/B12 bridge arms (including one shared 20-seed plasmid-free null), 40 SOS timing attenuation arms, and 100 low-iron receptor-specificity arms.  All arms use the unadjusted `5.0e-3 mol/m^3` carbon feed, `0.4 h^-1` dilution, and matched `86400 s` horizon.  The AWS dry-run check verifies the enabled campaign queue is backed by exactly SPOT `g5.2xlarge` at `maxvCpus=16`, giving two packed 8-vCPU/1-GPU jobs; it does not upload inputs, register a job definition, or submit an array.

Cost/runtime estimate at two concurrent packed `g5.2xlarge` Spot jobs:

| basis | GPU-hours | wall hours | table cost |
|---|---:|---:|---:|
| median locked WS2A child runtime | 53.74 | 26.87 | $22.57 |
| mean locked WS2A child runtime (conservative) | 104.43 | 52.22 | $43.86 |

Cost basis: checked-in approximate us-east-1 g5.2xlarge Spot table price; live Spot-price lookup is not available to the repo role.

Full-manifest SHA-256: `44c64cd2bcb40d50c7772ce0689a7ee52172afb389d6fa837237193e1327f00f`
Input-inventory SHA-256: `fa4f0b2619f88bf5558f2d5b7229aeda9b5e7d89f38cffcb4a55f9f67f60cef5`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_workstream2a_v2.py`; the compact manifest and this validation report are the committed handoff artifacts.
