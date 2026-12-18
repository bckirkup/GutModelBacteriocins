# Prophage Core v2 pre-launch manifest

Status: **PASS** dry-run validation; investigator-authorized on `2026-12-17` and ready for submission.

| item | value |
|---|---:|
| package | `spec14_prophage_biocontainment_prioritized_core_20seed` |
| execution source SHA | `15c63e91ff991b6431bacb390d74b16b2f18e389` |
| array size | 4200 arms |
| explicit locked-physics pin coverage | 100.0% |
| input hash coverage | 100.0% |
| operating-point coverage | 100.0% |
| raw HDF5 committed in scoped paths | False |
| AWS Batch queue/CE dry-run | PASS |
| conflicting active Batch jobs | 0 |

Investigator authorization: bckirkup authorized the full 4,200-arm Prophage Core v2 launch on 2026-12-17 after reviewing the completed 12/12 human-vivo runtime canary (PR #547) and completed 280/280 WS2A Confirmation v2 readout (PR #548).  The PR #547 measured substitution planning case is 274.836 GPU-h, $115.43 at the declared Spot table price, and 5.73 d at two concurrent `g5.2xlarge` jobs.

Geometry validation: vitro_core=2880 arms, acute_sos_probes=80 arms, vivo_core=1200 arms, vivo_targeted_sublethal=40 arms.  The vitro core keeps its `21600 s` mechanistic endpoint but uses the ADV-023 calibrated feed/dilution operating point (`1.0e-2 mol/m^3`, `0.6 h^-1`) that was stress-tested through `86400 s`; vivo uses the explicit re-anchored Robin transfer coefficient `8.55102e-7 m/s`.  All rows target packed `g5.2xlarge` jobs.  The AWS dry-run check verifies queue/CE shape and confirms zero non-terminal Batch jobs already occupy the campaign queue; it does not upload inputs, register a job definition, or submit arrays.

Cost/runtime scenarios at two concurrent packed `g5.2xlarge` Spot jobs:

| scenario | GPU-hours | wall time | table cost |
|---|---:|---:|---:|
| prelaunch central scenario | 296.44 | 6.18 d | $124.50 |
| PR #547 measured human-vivo substitution | 274.84 | 5.73 d | $115.43 |
| high-runtime scenario | 613.14 | 12.77 d | $257.52 |

These are scenario estimates, not bounds.  The substitution case replaces stale-core human-vivo runtime with the PR #547 measured median for the human half of `vivo_core` and `vivo_targeted_sublethal`, while murine vivo, vitro, and acute-SOS shards retain their prelaunch central scenario values; it is not a measurement of unsampled cells.

Full-manifest SHA-256: `5c2c301789d248b95e2f6eb1d093d01150a6b8e482ad9cd0d847b2b17982b17d`
Input-inventory SHA-256: `0774a00680e37807e1b3e09c92953a17ec2bb37ef1d52b86d766dac105512d1e`

The full numbered input package is intentionally ignored as generated bulk. It is deterministically regenerable at the manifest `execution_source_sha` with `prepare_core_factorial.py --output-dir core_factorial_v2_package`; the compact manifest and this validation report are the committed handoff artifacts.
