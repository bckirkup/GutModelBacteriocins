# Prophage Core v2 pre-launch manifest

Status: **PASS** dry-run validation; **not submitted** and not launch-authorized.

| item | value |
|---|---:|
| package | `spec14_prophage_biocontainment_prioritized_core_20seed` |
| array size | 4200 arms |
| explicit locked-physics pin coverage | 100.0% |
| input hash coverage | 100.0% |
| operating-point coverage | 100.0% |
| raw HDF5 committed in scoped paths | False |
| AWS Batch queue/CE dry-run | PASS |

Geometry validation: vitro_core=2880 arms, acute_sos_probes=80 arms, vivo_core=1200 arms, vivo_targeted_sublethal=40 arms.  The vitro core keeps its `21600 s` mechanistic endpoint but uses the ADV-023 calibrated feed/dilution operating point (`1.0e-2 mol/m^3`, `0.6 h^-1`) that was stress-tested through `86400 s`; vivo uses the explicit re-anchored Robin transfer coefficient `8.55102e-7 m/s`.  All rows target packed `g5.2xlarge` jobs.  The AWS dry-run check verifies queue/CE shape only; it does not upload inputs, register a job definition, or submit arrays.

Cost/runtime scenarios at two concurrent packed `g5.2xlarge` Spot jobs:

| scenario | GPU-hours | wall time | table cost |
|---|---:|---:|---:|
| central | 296.44 | 6.18 d | $124.50 |
| high-runtime scenario | 613.14 | 12.77 d | $257.52 |

These are scenario estimates, not bounds.  Human-community vivo cost under the re-anchored locked operating point is unmeasured; the estimate combines measured stale-core human vivo runtime with measured locked reanchored murine vivo runtime.  A bounded post-v2 canary remains required before any 4200-child launch.

Full-manifest SHA-256: `94eeca32ef970a8e81ccac60a1b2a18a010be5eeade05bf73ecd657593992b52`
Input-inventory SHA-256: `0774a00680e37807e1b3e09c92953a17ec2bb37ef1d52b86d766dac105512d1e`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_core_factorial.py --output-dir core_factorial_v2_package`; the compact manifest and this validation report are the committed handoff artifacts.
