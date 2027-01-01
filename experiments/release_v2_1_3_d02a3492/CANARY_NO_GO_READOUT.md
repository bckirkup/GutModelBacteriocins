# release-v2.1.3-d02a3492 Canary Gate Readout — NO-GO

**Decision:** NO-GO. The remaining 738 campaign arms were **not** submitted.

## Measured outcome

| Gate | Result |
|---|---:|
| F2c Batch completion | 40/40 `SUCCEEDED` |
| Completion-receipt parity | **40/40 valid `gutibm_completion_receipt.v1`** |
| Collection recovery candidates | 0 |
| Pairwise trajectory uniqueness (`> 1e-12`) | **FAILED** |
| Upscaled mucosal floor | Not evaluated after the conjunctive uniqueness failure |
| Remaining 738 arms submitted | **No** |

The colliding pre-registered seeds are `20263009` and `20263016`:

| Metric | Minimum pairwise difference | Required |
|---|---:|---:|
| `f_c_producer` | `8.326672684688674e-17` | `> 1e-12` |
| `f_c_kill_null` | `5.551115123125783e-17` | `> 1e-12` |
| `delta_f_c` | `2.7755575615628914e-17` | `> 1e-12` |

The raw Layer-2 timeseries for the colliding seeds are bit-identical within each treatment (`sha256` equality recorded in `CAMPAIGN_GATE_LEDGER.json`). This is a measured repeat of the ADV-047 structural degeneracy: the seeds draw the same discrete multinomial stratum/initialization count tuple (`crypt_seeded=4`, `crypt_empty=5`, proximal `46`, distal `45`), and pure tabulated stepping is deterministic after `t = 0`. Re-running or repairing the same configs cannot produce independent trajectories.

F2c effect-size calculation otherwise completed: mean paired producer-minus-kill-null difference `delta_f_c = 0.00129224` across 20 pairs; TOST equivalence within ±0.05 was true. Those statistics are **not** a campaign pass because the pre-registered uniqueness guard failed.

## Release/provenance chain actually verified

- Canonical wrapper image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:c39d5a3df6d822441da053541fbad4f2dda4ea7d69bae211fad17f90fc29b82f`
- Job definition: `gutibm-release-cpu-d02a3492:1`, timeout `21600 s`
- Binary SHA-256: `1ad3007188e8fb64e74ddb24ac617cf594d1543f290d651c69c0deee3a3868ef`
- PatchTableV2 SHA-256: `efc610cfe61a3a3e7cfc778c67b29eb2c091d7ea8a276eec34cc0cf38902386d`
- PatchTableV2 URI: `s3://gutibm-inputs-994254241749/release-v2.1.3-d02a3492/patch_table_v2_locked.json`

## Next decision required

Do not cherry-pick replacement seeds post hoc. Either accept the NO-GO for the current pre-registered F2c design, or approve a new explicitly versioned design/code amendment and regenerate the canary from scratch.
