# Coupled-takeover low-mucosa mechanism report

Date: 2027-01-01
Scope: existing v2.1.3 takeover outputs only; no new campaign arms were launched and no gate/design amendment was made.

## Bottom line

The 3/10 mucosal-floor failures in the auxiliary coupled-takeover array are explained by a small-ensemble patch-type initialization effect in a gate configuration that is structurally different from the production Wave F3/F3d campaign. The failed measurement is therefore not valid evidence of mucosal collapse under the intended v2.1.3 production configuration.

Three independent structural mismatches were measured:

1. The takeover builder used legacy `host_preset="human_mri"`; executed provenance records show `interfaces_v2_mode=false`, `f_ecoli=1.0`, `exit_scale=1.0`, and 20/20 active patches per region.
2. The takeover used `ecology_v2_enabled=false` legacy segment/tabulated mode, while the generated Wave F3/F3d arms use `ecology_v2_enabled=true`.
3. The takeover used 20 patches/region, 60 µm patch lateral size, zero initial luminal cells, and a 4 day horizon; the production Wave F3/F3d arms use 400 patches/region, v2 sparse microcolony coupling, `lumen_seed_cells=1e8`, and multi-week horizons.

## Receipt-valid gate result

The corrected rerun (`release-v2.1.3-d02a3492-takeover-receiptfix2`) has strict 10/10 completion-receipt validity: exact arm ID, seed, Batch job ID, output SHA-256/size, schema, and termination code. It has zero supercritical takeovers and matched PatchTableV2 SHA-256 `efc610cfe61a3a3e7cfc778c67b29eb2c091d7ea8a276eec34cc0cf38902386d`.

The same three seeds fail the raw focal terminal floor of 100 cells:

| seed | terminal raw focal mucosal cells | reconstructed total crypt patches |
|---:|---:|---:|
| 20264010 | 55.219 | 1 |
| 20264005 | 74.745 | 2 |
| 20264007 | 81.027 | 2 |
| 20264009 | 168.797 | 6 |
| 20264002 | 179.355 | 7 |
| 20264001 | 182.901 | 7 |
| 20264008 | 189.391 | 7 |
| 20264003 | 194.077 | 7 |
| 20264006 | 244.591 | 10 |
| 20264004 | 259.668 | 11 |

## Mechanism measured

A deterministic reconstruction of the exact seed/region/patch RNG initialization (`repro_takeover_init.cpp`, output in `reconstructed_initialization.csv`) shows that crypt-patch count is the dominant controlling variable:

- Seed-level Pearson correlation between total terminal mucosa and total crypt patches across the three regions: `r = 0.9967` (n=10 seeds).
- Region-level Pearson correlation: `r = 0.928` (n=30 region outcomes).
- Mean terminal patch cells by regional crypt count:
  - 0 crypts: 16.7 cells (range 12.6–20.8; n=5)
  - 1 crypt: 34.8 cells (n=6)
  - 2 crypts: 56.0 cells (n=8)
  - 3 crypts: 73.4 cells (n=9)
  - 5 crypts: 92.6 cells (n=1)
  - 6 crypts: 135.8 cells (n=1)
- A simple region-level linear fit using crypt count, proximal count, and region indicators has `R^2 = 0.981`, RMSE `3.85` cells. Its crypt coefficient is approximately `+20.4` terminal cells per crypt patch.

This is randomized-assignment evidence inside the executed model, not a one-seed visual coincidence. The low seeds are lower-tail draws of crypt-rich patch anatomy.

## What is not the mechanism

Measured evidence does not support these alternative explanations:

- **Not receipt/runtime corruption:** strict receipt parity is 10/10 after the `_arm_id` repair.
- **Not wholesale extinction:** all terminal values are positive stable plateaus; occupancy remains 1.0 and ledger closure is clean.
- **Not insufficient initial exposed-patch occupancy:** the failing seeds often had 58–60/60 initially colonized patches. Total founder count anticorrelates with terminal mucosa because crypts sometimes fail the additional protected-access Bernoulli draw.
- **Not producer extinction:** all seeds retain a producer minority. Terminal producer+sensitive frequency is similar across seeds (~5% producer in the continuous patch+pool census); absolute producer abundance tracks total niche mass downstream, rather than explaining the failure independently.
- **Not luminal absence or carbon collapse:** terminal luminal populations are approximately 3.40e8 cells in all seeds and terminal luminal carbon is near zero in all seeds.

## Mechanistic interpretation

Measured fact: the realized patch-type mixture varies by seed because each region independently types only 20 patches, with a nominal crypt probability of 0.10. In this small ensemble, zero-crypt regions are common (`0.9^20 = 12.2%` per region; at least one zero-crypt region in 32.2% of three-region draws under ideal independence).

Inference from the implementation and the dose-response above: crypt patches act as the protected/high-supply mucosal reservoir. Exposed distal/proximal patches have higher washout/contraction-driven shedding. Because outer-emigration rates are density gated, populations do not hit exact zero; instead they approach low positive quasi-steady plateaus. Regions with zero or few crypts settle much lower. Thus the floor failure is small-ensemble anatomical multinomial luck amplified by niche-specific retention/growth differences, not a collapse of the whole production mucosal ecosystem.

## Production-campaign relevance

The crypt-count mechanism is real for the auxiliary gate that was executed, but that gate does not certify the production campaign:

- legacy `human_mri` vs production `human_mri_v2`/murine v2 presets;
- legacy segment/tabulated mode vs production `ecology_v2_enabled=true`;
- 20 patches/region vs production 400 patches/region;
- 60 µm patch lateral size vs production default v2 geometry;
- zero luminal seed vs production `lumen_seed_cells=1e8`;
- 4 day horizon vs production multi-week horizons.

Consequently, the valid receipt-parity NO-GO is best interpreted as evidence that the auxiliary mucosal-floor gate design is invalid/unrepresentative. It is not evidence that the remaining 738 production arms would fail the mucosal floor.

## Evidence files

- `takeover_collection_ledger.json` — corrected collection verdict.
- `takeover_gate_records.json` — per-seed gate records.
- `reconstructed_initialization.csv` — deterministic patch-type/founder reconstruction.
- `takeover_mechanism_seed_summary.json` — compact per-seed mechanism summary.
- `repro_takeover_init.cpp` — exact C++ RNG reconstruction helper; it performs no simulation.
