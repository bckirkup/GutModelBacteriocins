# Release v2.1.3 campaign gate decision

Date: 2027-01-01
Decision owner: Benjamin Kirkup
Status: explicit gate decision; no merge authorization implied

## Decision

The legacy `wave_f2_coupled_takeover_v1` 20-patch `human_mri` auxiliary takeover/mucosal-floor check is retired as non-blocking for the Wave F3/F3d campaign. The campaign is authorized to proceed directly from the validated 40/40 `F2c_b4_v2_paired` canary to the remaining 738 CPU-Spot arms.

## Basis

Measured evidence established that the auxiliary gate was unrepresentative of the production configuration rather than evidence of production mucosal collapse:

- auxiliary gate: legacy `human_mri`, `interfaces_v2_mode=false`, `ecology_v2_enabled=false`, 20 patches/region, 60 um patch lateral, zero luminal seed, 96 h horizon, producer+sensitive-only initialization;
- production Wave F3/F3d: v2 host presets, `interfaces_v2_mode=true`, `ecology_v2_enabled=true`, 400 patches/region, `lumen_seed_cells=1e8`, multiguild or isogenic production ensembles, multi-week horizons;
- the low terminal mucosa in the auxiliary gate was explained by realized crypt count in the legacy small-patch initialization path (seed-level Pearson `r=0.9967`); production `ecology_v2` does not draw crypt/proximal/distal patch classes at all, so that mechanism cannot occur in the production engine path;
- the corrected F2c evaluator re-evaluated the already collected canary without rerun: 40/40 execution provenance valid, all 20 i.i.d. pairs intact, mean `delta_f_c=0.0012922360319988057`, TOST-equivalent true.

## Scope boundary recorded at decision time

Current production `ecology_v2` uses hard-coded homogeneous capacity/growth ladders interpolated by `patch_supply_scale`; it does not use PatchTableV2 crypt/proximal/distal `K_micro`/`mu_gross` knot values directly for mucosal patch capacity/growth. PatchTableV2 ingestion, pinning, schema validation, provenance, and sensitivity propagation remain active campaign requirements. Any decision to rewire the engine so table knot values directly drive ecology is outside this launch-gate decision and would require separate review.

## Launch constraints reaffirmed

- use the existing digest-pinned v2.1.3 CPU image and job definition;
- CPU Spot only; no GPU or disabled on-demand queues;
- no more than 150 arms per Batch array;
- strict `COMPLETION_RECEIPT.json` parity and fail-closed collection;
- keep all valid F2c seeds and replicates intact;
- never merge the results PR without explicit user action.
