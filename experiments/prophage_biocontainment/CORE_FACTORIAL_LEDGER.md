# Spec 14 prioritized 20-seed prophage core factorial ledger

> **TERMINATED EARLY — PARTIAL COLLECTION.** The investigator terminated this
> campaign on 2026-12-12 because its design was based on outdated assumptions.
> 161/4200 arms completed (all in `vivo_core`); every `FAILED` status below is a
> termination, not an application failure. See `CORE_FACTORIAL_PARTIAL_READOUT.md`
> for the salvage analysis and coverage boundaries.

Scope: investigator-authorized prioritized core only; this is not the full 288-cell x 20-seed factorial.

Execution SHA: `00463426de9d2affbee39e3c7f3a4fd0c535118a`
Digest-pinned image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:abb24db5e8104aee2b395ac63c33dd2d11bd8f3f604c0aa4a9d3f1f8dccf626d`

## Authorized scope and completion

- Total arms: 4200 across shards {"acute_sos_probes": 80, "vitro_core": 2880, "vivo_core": 1200, "vivo_targeted_sublethal": 40}.
- Paired seeds per matched cell: 20.
- Downloads succeeded: 161; failed: 4039.
- Analyzer-ok rows: 160/4200; incomplete analyses: 4040.
- Truncated checkpoint-restart outputs: 2; Batch-retried arms: 7.
- Batch child statuses: `{"FAILED": 4039, "SUCCEEDED": 161}`.

## Runtime, cost, and capacity

- Measured GPU time: 57.782 GPU-hours ($24.27 at the declared g5.2xlarge Spot table price).
- Capacity observation at submission: maxvCpus `96`, G/VT Spot quota `16.0` vCPUs, single-GPU concurrency bound `2`.

| shard | arms | GPU h | cost | median arm h | statuses |
|---|---:|---:|---:|---:|---|
| acute_sos_probes | 80 | 0.000 | $0.00 | n/a | `{"FAILED": 80}` |
| vitro_core | 2880 | 0.000 | $0.00 | n/a | `{"FAILED": 2880}` |
| vivo_core | 1200 | 57.782 | $24.27 | 0.3268 | `{"FAILED": 1039, "SUCCEEDED": 161}` |
| vivo_targeted_sublethal | 40 | 0.000 | $0.00 | n/a | `{"FAILED": 40}` |

## Integrity, termination, and scope checks

- Embedded HDF5 execution SHA exact match: `True`; mismatches: 0; missing: 0; `-dirty` rows: 0.
- False-zero violations: 0.
- Scope-metadata violations: 0.
- Termination causes: `{"horizon_reached": 161, "missing": 4039}`.
- Checkpoint inventory: 2215 objects, 7.491 GiB, 0 inventory errors.

## Literature-bound classifications

| classification | counts |
|---|---|
| Lopez 2025 contextual community band | `{"above_contextual_band_not_veto": 16, "below_contextual_band": 35, "missing": 4040, "within_contextual_band": 109}` |
| De Paepe 2016 monoxenic mouse hazard band | `{"below": 160, "missing": 4040}` |
| MitC ex vivo hazard band | `{"below": 160, "missing": 4040}` |

## Paired-seed common-window contrasts

Contrasts are paired within the full matched cell (`community x regime x B12 x producer state`) and seed, then truncated at `min(t_end_treatment, t_end_control)`. The table below is the distribution of per-cell median deltas; `CORE_FACTORIAL_SUMMARY.json` retains every cell-level distribution and `paired_common_window_contrasts.csv` retains every seed-level pair.

| regime/contrast | cells | induction delta median [min,max] | community rate delta median /bact/day | inducible rate delta median /bact/day |
|---|---:|---:|---:|---:|
| vivo|cole1_kill_null_minus_null | 1 | 1 [1,1] | 2.972e-05 | 1.949e-04 |
| vivo|cole1_minus_kill_null | 1 | -144 [-144,-144] | -0.006871 | -0.01004 |
| vivo|cole1_minus_null | 2 | -188 [-221,-155] | -0.003236 | -0.006103 |
| vivo|cole2_kill_null_minus_null | 2 | -33.5 [-68,1] | -6.370e-04 | 2.006e-04 |
| vivo|cole2_minus_kill_null | 2 | -51 [-60.5,-41.5] | 0.002793 | 0.002341 |
| vivo|cole2_minus_null | 2 | -68.5 [-96,-41] | 0.002698 | 0.001812 |

## Interpretation boundaries

- Measured: completion counts, termination causes, paired common-window contrasts, Batch GPU wall-clock runtime, checkpoint inventory, and cost scaling at the execution SHA above.
- Inferred: only mechanisms directly exposed by arm metadata; no ecological effect-size claim is made from any single seed or trace.
- Hypothesis: mechanistic interpretations of novel toxin/community interactions remain hypotheses until independently reviewed.
- `cole2_kill_null` is the carriage-matched damage-negative control; `cole2_sublethal_dnase` is the distinct probe retaining prophage nuclease damage.
- Lopez is a human-community contextual baseline only; De Paepe and MitC bands are classifications, never hard vetoes.
- `prophage_scope_conjugation=0` and `prophage_scope_transduction=unmodeled` are integrity requirements, not model claims outside that scope.
- Raw HDF5 objects remain in S3; committed files are lightweight readouts only.
