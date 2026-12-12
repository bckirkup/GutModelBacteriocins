# Partial readout — terminated prioritized 20-seed prophage core factorial

**Campaign status: TERMINATED by investigator decision on 2026-12-12** because the
underlying campaign design was based on outdated assumptions. All four AWS Batch
array parents were terminated with reason
`Campaign terminated by investigator: outdated assumptions, partial collection`.
This document is the salvage analysis of what completed before termination.
It is not the campaign readout the factorial was designed to produce; every
conclusion below is bounded by the coverage that actually finished.

## Termination and completion provenance

- Execution SHA: `00463426de9d2affbee39e3c7f3a4fd0c535118a` (exact-match verified, no `-dirty`).
- Array child end states: 161 `SUCCEEDED`, 4039 `FAILED` (terminated before or during execution).
- Analyzable arms: 160/4200 (one succeeded arm is provenance-only after a Spot retry).
- Measured GPU consumption before termination: 57.78 GPU-hours ($24.27 at the declared
  g5.2xlarge Spot table price), all in `vivo_core`.
- Checkpoint objects remaining in S3: 2215 objects, 7.491 GiB (plus raw outputs).
  **Open operator decision:** whether to delete these objects; they are the campaign's
  only durable large-artifact storage cost now that the campaign is dead.

## What actually completed

The completed arms are an index-ordered prefix of `vivo_core`, which gives
**complete 20-seed paired coverage for exactly one community/regime plane** —
`human_commensal`, `vivo`, B12 `1pM` — plus nothing else:

| producer state | toxin arms with full 20-seed coverage |
|---|---|
| susceptible | null, cole2, cole2_kill_null, cole1, cole1_kill_null (null n=19) |
| inducible_lysogen | null, cole2, cole2_kill_null (cole1 n=1 only) |

Not measured at all: murine_monoxenic, B12 1uM, all vitro cells, all acute-SOS
stress probes, the targeted sublethal-DNase probe, cryptic_only. Every
cross-community, cross-B12, and in-vitro comparison the factorial was designed
for is absent — this is the dominant limitation of any conclusion below.

## Measured results (medians across 20 paired seeds, human_commensal vivo 1pM)

All rates over the full 864000 s horizon; every completed arm terminated
`horizon_reached`. `mortality_colicin` is cumulative receptor-mediated kills.

1. **The toxin exposure pathway is active in vivo.** Active-DNase arms show large
   cumulative colicin mortality (cole2 susceptible ≈ 2613, cole2 inducible ≈ 2858,
   cole1 susceptible ≈ 855) against exactly 0 in every carriage-matched
   `kill_null` control. The kills are DNase-specific, not carriage artifacts.

2. **Null-arm induction is substantial.** Even with no toxin, target lysogens
   accumulate ≈118–243 induction events over the horizon — the background SOS
   pressure in this community is nonzero, so the experiment is sensitive enough
   to detect amplification or suppression above baseline.

3. **Active killing suppresses population-level induction counts rather than
   amplifying them.** Paired common-window induction deltas are consistently
   negative: inducible_lysogen cole2 minus null median −96 [range −228…+125];
   cole2 minus kill_null median −60.5; susceptible cole2 minus null median −25,
   cole2 minus kill_null median −41.5; cole1 minus kill_null median −141.5.
   Meanwhile the carriage-only contrast (kill_null minus null) is centered at
   zero (susceptible cole1 median 0.0), so the suppression is attributable to
   active DNase killing, not to carriage cost. (Single-cell distribution
   summaries are in `CORE_FACTORIAL_LEDGER.md`, seed-level pairs in
   `core_factorial_snapshot/analysis/paired_common_window_contrasts.csv`.)
   Sign consistency across two toxins, two producer states, and both control
   directions is a *measured* pattern in this plane. The mechanistic reading —
   DNase killing removes lysogens before they can SOS-induce, so cross-induction
   amplification does not dominate at population scale — is a **hypothesis**,
   and because the design assumptions are now considered outdated it should not
   be generalized beyond this plane.

   Statistics note: these distributions are zero-preserving. An earlier revision
   of this readout used collector statistics that silently dropped measured
   zeros (e.g. susceptible cole1 induction median was reported as 66 from one
   arm when the zero-preserving median across all 20 arms is 0.0); the fix is in
   `collect_canary.py:float_value` and every distribution in this committed
   revision is recomputed with zeros included.

4. **Hazard classifications are uniformly non-alarming in what completed.**
   All 160 arms classify `below` both the De Paepe 2016 monoxenic-mouse and
   MitC ex-vivo hazard bands; Lopez 2025 contextual community-band classes are
   109 within, 35 below, 16 above (above-band is contextual, never a veto).

5. **Per-bacterium-day rate contrasts are small positive** even where event-count
   deltas are negative (e.g. inducible cole2 minus null community-rate delta
   median +0.0022/bacterium-day): killing lowers absolute induction counts while
   modestly raising the per-capita rate among survivors. Both directions are
   consistent with the removal hypothesis above; neither is independently proof.

## Integrity of the partial data

- Embedded HDF5 execution SHA exact match: true; 0 mismatches, 0 `-dirty`.
- False-zero violations: 0. Scope-metadata violations: 0
  (`prophage_scope_conjugation=0`, `prophage_scope_transduction=unmodeled` throughout).
- 7 Spot-retried arms; 2 of them are checkpoint-restart-truncated
  (`human_commensal_vivo_1pM_susceptible_null_s20261230`,
  `human_commensal_vivo_1pM_susceptible_cole2_kill_null_s20261222`) — their
  cumulative endpoint metrics are retained but their time series are suffix-only,
  and common-window pairing already excludes non-overlapping prefixes.
- 1 arm (`...susceptible_null_s20261212`) is provenance-only after retry and
  counts as incomplete, not as a measurement.

## What cannot be learned from this campaign

- Any B12-dependence contrast (1uM never ran) — the corrinoid-competition axis
  that dominates colicin-E potency is untested here at vivo scale.
- Any community-context contrast (murine_monoxenic never ran).
- All in-vitro exclusion geometry, all acute-SOS stress-probe classifications
  (the classifications above come from hazard-rate rescaling of in-vivo arms,
  not from the stress-probe arms themselves).
- The `cole2_sublethal_dnase` induction-without-lysis probe, which was the
  design's cleanest cross-induction instrument — 0/40 arms ran.

## Recommendation boundary

This readout measures what the terminated campaign produced. It does not rule
the underlying science in or out: the coverage is one community, one B12 level,
one regime. If the replacement design reuses any of these arms as reference
data, the exact execution SHA, image digest, and seed set above are the
provenance chain to cite; raw HDF5 for all 161 completed arms remains in S3
under the run `99177f8fc3f8` output prefix.
