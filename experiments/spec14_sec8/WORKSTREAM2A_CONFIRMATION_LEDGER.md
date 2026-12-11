# Workstream 2A specificity and low-iron confirmation ledger

Status: COMPLETE Batch/local confirmation. No shipped C++ default was changed. The execution binary was CPU-serial/MPI-off/OpenMP-off, built from clean `13041bba58cb6a38efba79c1b4e9148b194c5918`. The first 28 array children remained on GPU-Spot capacity; after the one-hour Spot drought boundary, the 252 unstarted children were moved to two bounded On-Demand fallback arrays after the Spot fallback showed sustained capacity drought; after dense-producer attempts hit the initial 2 h timeout, unstarted arms were requeued with a 6 h attempt budget; the five initially running producer arms that later timed out were again clean-requeued with 6 h, plus local VM execution of the low-iron and nutrient-hetero60 SOS blocks in the same digest-pinned image. The four never-started eff44.3nM tail producers (seeds 20261217-20261220) were moved from the Batch queue to local execution; seeds 20261213-20261214 were additionally raced locally against slow Batch children, the local outputs won, and redundant Batch/backup children were terminated only after the corresponding authoritative output was summarized. Raw HDF5 is not committed; per-arm rows were summarized and the decompressed HDF5 was deleted immediately.

## Locked anchor validation

- `280/280` arms summarized; `280` reached the locked 24 h horizon with `termination_time=86400 s`.
- Dysbiosis guard halts: `0`; dirty provenance SHAs: `0`; unexpected provenance SHAs: `0`.
- Locked settings in every generated input: `vitro_chemostat`, dilution `0.4/3600 s^-1`, carbon feed `5e-3 mol/m^3`, 24 h, `60 founders/type`, carriage cost `0.003`, `b12_growth_essential=false`; no `sync60`, no iron `1e-8`.
- Block sizes: corrinoid/B12 bridge 140 arms (the plasmid-free null is generated once because growth is B12-nonessential), SOS attenuation 40 arms, low-iron receptor specificity 100 arms.

## Median paired contrasts

| cell | contrast | valid/n | tail dec | final raw dec | slope dec/h | whole kill/net Δ | late kill/net Δ |
|---|---|---:|---:|---:|---:|---:|---:|
| eff1pM | kill_null_minus_null | 20/20 | -0.158 | -0.155 | -0.006 | +0.000 | +0.000 |
| eff1pM | producer_minus_kill_null | 20/20 | +1.369 | +1.401 | +0.196 | +0.936 | +3.118 |
| eff1pM | producer_minus_null | 20/20 | +1.415 | +1.410 | +0.176 | +0.936 | +3.118 |
| eff1pM_nutrient_hetero60 | producer_minus_kill_null | 20/20 | +0.347 | +0.356 | +0.046 | +0.416 | +0.962 |
| eff3nM | kill_null_minus_null | 20/20 | -0.158 | -0.155 | -0.006 | +0.000 | +0.000 |
| eff3nM | producer_minus_kill_null | 20/20 | +0.340 | +0.341 | +0.058 | +0.444 | +0.983 |
| eff3nM | producer_minus_null | 20/20 | +0.222 | +0.201 | +0.046 | +0.444 | +0.983 |
| eff44p3nM | kill_null_minus_null | 20/20 | -0.158 | -0.155 | -0.006 | +0.000 | +0.000 |
| eff44p3nM | producer_minus_kill_null | 20/20 | +0.042 | +0.047 | +0.016 | +0.051 | +0.098 |
| eff44p3nM | producer_minus_null | 20/20 | -0.164 | -0.175 | +0.008 | +0.051 | +0.098 |
| lowfe5e-05_legacy | colB_kill_null_minus_null | 20/20 | -0.088 | -0.088 | -0.005 | +0.000 | +0.000 |
| lowfe5e-05_legacy | colB_producer_minus_kill_null | 20/20 | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 |
| lowfe5e-05_legacy | colB_producer_minus_null | 20/20 | -0.119 | -0.120 | -0.005 | +0.000 | +0.000 |
| lowfe5e-05_legacy | colIa_kill_null_minus_null | 20/20 | -0.088 | -0.088 | -0.005 | +0.000 | +0.000 |
| lowfe5e-05_legacy | colIa_producer_minus_kill_null | 20/20 | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 |
| lowfe5e-05_legacy | colIa_producer_minus_null | 20/20 | -0.119 | -0.120 | -0.005 | +0.000 | +0.000 |

## Pathway exercise checks

| cell | treatment | n | median SOS | max SOS | median lyses | max lyses | median receptor kills | max receptor kills |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| eff1pM | producer | 20 | 152 | 225 | 145.5 | 223 | 870 | 1294 |
| eff1pM | kill_null | 20 | 149.5 | 190 | 145.5 | 190 | 0 | 0 |
| eff3nM | producer | 20 | 146 | 234 | 141.5 | 234 | 821 | 1181 |
| eff3nM | kill_null | 20 | 149.5 | 190 | 145.5 | 190 | 0 | 0 |
| eff44p3nM | producer | 20 | 139 | 229 | 135 | 224 | 128 | 264 |
| eff44p3nM | kill_null | 20 | 149.5 | 190 | 145.5 | 190 | 0 | 0 |
| eff1pM_nutrient_hetero60 | producer | 20 | 45 | 62 | 39 | 53 | 901.5 | 1279 |
| eff1pM_nutrient_hetero60 | kill_null | 20 | 44.5 | 59 | 35.5 | 49 | 0 | 0 |
| lowfe5e-05_legacy | colIa_producer | 20 | 0 | 0 | 0 | 1 | 0 | 2 |
| lowfe5e-05_legacy | colIa_kill_null | 20 | 0 | 0 | 0 | 1 | 0 | 0 |
| lowfe5e-05_legacy | colB_producer | 20 | 0 | 0 | 0 | 2 | 0 | 1 |
| lowfe5e-05_legacy | colB_kill_null | 20 | 0 | 0 | 0 | 1 | 0 | 0 |
| lowfe5e-05_legacy | null | 20 | 0 | 0 | 0 | 0 | 0 | 0 |

## Interpretation key

- `tail dec`, `final raw dec`, and `slope dec/h` are treatment minus paired control differences in the type-1/type-2 log10 ratio estimators.
- `whole kill/net Δ` and `late kill/net Δ` are treatment minus paired control differences in colicin killing over sensitive net replacement; producer-side raw values are in the per-arm CSV.
- A positive contrast means more producer/type-1 advantage in the treatment than in its paired control. Small-number final endpoints are not smoothed; tail and slope estimators use the canonical valid-ratio windows.

## Provenance

See `WORKSTREAM2A_CONFIRMATION_PROVENANCE.json` for immutable image digest, job definitions, array job ids, S3 prefixes, Spot/On-Demand fallback record, manifest hash, termination counts, Batch child rows, and download rows.
