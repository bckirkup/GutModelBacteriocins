# Workstream 2 adjusted canary ledger

Status: COMPLETE local adjusted single-cell canary. No AWS Batch job was submitted.

Adjusted corner relative to the first canary: `[B12]_eff` lowered from 10 nM to 3 nM (derived analog Kd ratio 1.4767) and chemostat carbon feed doubled from `5e-3` to `1e-2 mol/m^3`. SOS remains `nutrient_hetero60`; carriage cost `0.003`; normal iron; seeds `20261201..20261220`; treatments producer/kill_null/null.

Provenance caveat: HDF5 records `1ba653139746233ca6a9de9f591bd416120c4705-dirty` because the experiment Python/shell files were uncommitted when the executable was rebuilt. No C++ mechanism files differed from origin/main `1ba6531`; the adjusted generator corner is commit `808fc02`.

## Measured completion and exercise

- 60/60 arms reached `horizon_reached`; no jamming terminations.
- Median final density was ~1.33–1.35e9 cells/mL, ~7.4x below the 1e10 guard.
- Totals across 20 producer arms: 248 receptor-mediated kills, 105 lysis deaths, 129 SOS inductions.
- kill_null: 0 kills, 83 lyses, 110 SOS inductions. null: zero kills/lysis/SOS.
- Thus the adjusted cell exercised the toxin pathway strongly (2.36 kills per producer lysis), unlike the first canary.

## Measured paired contrasts (20 complete triplets)

| contrast | median | mean | range | signs |
|---|---:|---:|---:|---|
| producer−kill_null tail ratio | +0.0141 dec | +0.0164 dec | −0.092..+0.143 | 11 pos / 2 zero / 7 neg |
| producer−null tail ratio | −0.0216 dec | −0.0287 dec | −0.133..+0.128 | 7 pos / 13 neg |
| kill_null−null tail ratio | −0.0409 dec | −0.0451 dec | −0.249..+0.109 | 7 pos / 13 neg |
| producer−kill_null late slope | +0.0024 dec/h | +0.0055 dec/h | −0.042..+0.048 | 11 pos / 2 zero / 7 neg |

## Interpretation

Measured: even with strong receptor-kill exercise (248 kills), the toxin-benefit contrast remains two orders below the +2-decade/6h gate (~+0.333 dec/h). Carriage cost remains visible in kill_null−null but is noisy.

Inferred: at this lower-shielding, higher-density corner, ColE2 killing is real but mostly replaces rather than excludes sensitive cells over six hours; lysis lineage sacrifice and chemostat turnover offset much of the toxin benefit.

Not established: this still does not rule out exclusion under synchronous high-stress induction, lower effective corrinoid, longer serial-passage windows, or non-BtuB low-iron ColIa/ColB controls. Those remain campaign axes.

Artifacts: `WORKSTREAM2_ADJUSTED_CANARY_SUMMARY.csv` and `WORKSTREAM2_ADJUSTED_CANARY_PROVENANCE.json`. Raw HDF5 remains local-only.
