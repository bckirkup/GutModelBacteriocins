# Workstream 2A Confirmation v2 collection readout

Scope: collection and bounded readout of the completed 280-arm WS2A v2 array. Raw HDF5 remains in S3 and is not committed.

## Key measured outcomes

- Completion/provenance gates pass for all 280 arms: full 24 h horizons, one clean execution SHA, exact input-inventory hash match, zero dysbiosis halts, and zero failed Batch/download/analysis rows.
- Corrinoid shielding attenuates the producer advantage monotonically in the median paired tail estimator: eff1pM +0.828 decades (20/20 positive), eff3nM +0.270 (16/20 positive), eff44p3nM +0.137 (17/20 positive).
- Nutrient-heterogeneous SOS timing attenuates the eff1pM producer-vs-kill-null contrast from +0.828 to +0.163 tail decades (14/20 positive).
- Explicit prophage coupling rescues low-iron pathway exercise: median explicit prophage inductions are 15 (ColIa producer) and 15.5 (ColB producer), with zero legacy plasmid hazards.
- Low-iron population outcome differs sharply by Group B treatment: ColIa producer-vs-kill-null tail Δ +0.162 decades (16/20 positive) with median 25 receptor kills; ColB is +0.006 decades (10/20 positive, sign-balanced) with median 2.5 receptor kills.
- Virion-infection mortality is exercised in the low-iron controls: median susceptible-cell lytic kills are 16/23 in ColIa/ColB producers versus 29 in kill-null controls and 20.5 in plasmid-free nulls, so the paired-control subtraction is essential.

## Identity and completion

- Execution SHA: `50905c067a4189915baacf687bf1c0784098045b`
- Array job: `f6946cfc-a863-41a6-9b9e-c12bb502d1e0`; run ID `061f0831c529`
- Image: `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:8935d011eb12e8cbc2c3ee449ddef469d4f083167fda45aac9284cd2109bbcaf`
- Output prefix: `s3://gutibm-outputs-994254241749/spec14_workstream2a_confirmation_v2/50905c06/061f0831c529/outputs`
- Full-manifest SHA-256: `6fb50c283ace25a2527464afc7f0621503cf287d63ac2224546f1093fcd0fedb`
- Input inventory SHA-256: `6ae6f2a76bcb193ed795ffd272d0ccba0b2c8f6214ea0cd40bd35cfde5ebfe55`; observed `6ae6f2a76bcb193ed795ffd272d0ccba0b2c8f6214ea0cd40bd35cfde5ebfe55`
- Completion gates: `{"all_analyses_complete": true, "all_batches_succeeded": true, "all_downloads_succeeded": true, "all_full_24h_horizon": true, "all_gates_passed": true, "all_horizon_reached": true, "analysis_rows": 280, "complete_rows": 280, "input_inventory_hash_matches": true, "lowiron_colb_receptor_kills_nonzero": true, "lowiron_colia_receptor_kills_nonzero": true, "lowiron_explicit_prophage_nonzero": true, "lowiron_legacy_plasmid_hazards_zero": true, "lowiron_receptor_kills_nonzero": true, "single_clean_execution_sha": true, "zero_dysbiosis_halts": true}`

## Measured runtime

- Batch total: 16.369432 GPU-h; median 0.059793 GPU-h/arm; mean 0.058462 GPU-h/arm.
- Median in-container solver wall: 150.3 s/arm.

## Median paired contrasts

| cell | contrast | valid/n | tail dec Δ [q1,q3] | tail sign | final raw dec Δ | slope dec/h Δ | kills/sensitive-h Δ |
|---|---|---:|---:|---:|---:|---:|---:|
| eff1pM | kill_null_minus_null | 20/20 | -0.045 [-0.176,+0.026] | 7 pos/13 neg | -0.082 | +0.004 | +0 |
| eff1pM | producer_minus_kill_null | 20/20 | +0.828 [+0.612,+1.162] | 20 pos/0 neg | +0.844 | +0.073 | +0.101 |
| eff1pM | producer_minus_null | 20/20 | +0.783 [+0.271,+1.133] | 20 pos/0 neg | +0.789 | +0.080 | +0.101 |
| eff3nM | kill_null_minus_null | 20/20 | -0.045 [-0.176,+0.026] | 7 pos/13 neg | -0.082 | +0.007 | +0 |
| eff3nM | producer_minus_kill_null | 20/20 | +0.270 [+0.099,+0.344] | 16 pos/4 neg | +0.272 | +0.029 | +0.0252 |
| eff3nM | producer_minus_null | 20/20 | +0.248 [-0.107,+0.414] | 14 pos/6 neg | +0.237 | +0.026 | +0.0252 |
| eff44p3nM | kill_null_minus_null | 20/20 | -0.045 [-0.176,+0.026] | 7 pos/13 neg | -0.082 | +0.007 | +0 |
| eff44p3nM | producer_minus_kill_null | 20/20 | +0.137 [+0.027,+0.266] | 17 pos/3 neg | +0.155 | +0.009 | +0.00299 |
| eff44p3nM | producer_minus_null | 20/20 | +0.056 [-0.092,+0.277] | 11 pos/9 neg | +0.014 | +0.013 | +0.00299 |
| eff1pM_nutrient_hetero60 | producer_minus_kill_null | 20/20 | +0.163 [-0.013,+0.352] | 14 pos/6 neg | +0.183 | +0.024 | +0.033 |
| lowfe5e-05_explicit_prophage | colIa_kill_null_minus_null | 20/20 | +0.006 [-0.182,+0.076] | 11 pos/9 neg | +0.085 | +0.001 | +0 |
| lowfe5e-05_explicit_prophage | colIa_producer_minus_kill_null | 20/20 | +0.162 [+0.049,+0.280] | 16 pos/4 neg | +0.189 | +0.015 | +0.0159 |
| lowfe5e-05_explicit_prophage | colIa_producer_minus_null | 20/20 | +0.089 [-0.060,+0.238] | 14 pos/6 neg | +0.097 | +0.019 | +0.0159 |
| lowfe5e-05_explicit_prophage | colB_kill_null_minus_null | 20/20 | +0.006 [-0.182,+0.076] | 11 pos/9 neg | +0.085 | +0.001 | +0 |
| lowfe5e-05_explicit_prophage | colB_producer_minus_kill_null | 20/20 | +0.006 [-0.164,+0.203] | 10 pos/10 neg | -0.001 | +0.022 | +0.00114 |
| lowfe5e-05_explicit_prophage | colB_producer_minus_null | 20/20 | -0.014 [-0.373,+0.109] | 9 pos/11 neg | +0.020 | +0.017 | +0.00114 |

## Pathway exercise checks

| cell | treatment | n | median SOS | max SOS | median lyses | max lyses | median receptor kills | max receptor kills | median explicit prophage | median virion lytic kills |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| eff1pM | kill_null | 20 | 62 | 103 | 60.5 | 101 | 0 | 0 | 0 | 0 |
| eff1pM | producer | 20 | 73 | 131 | 72 | 129 | 389 | 667 | 0 | 0 |
| eff1pM_nutrient_hetero60 | kill_null | 20 | 17.5 | 32 | 16 | 27 | 0 | 0 | 0 | 0 |
| eff1pM_nutrient_hetero60 | producer | 20 | 22.5 | 38 | 20 | 35 | 208 | 558 | 0 | 0 |
| eff3nM | kill_null | 20 | 62 | 103 | 60.5 | 101 | 0 | 0 | 0 | 0 |
| eff3nM | producer | 20 | 63.5 | 91 | 61.5 | 90 | 173.5 | 307 | 0 | 0 |
| eff44p3nM | kill_null | 20 | 62 | 103 | 60.5 | 101 | 0 | 0 | 0 | 0 |
| eff44p3nM | producer | 20 | 77 | 106 | 75.5 | 105 | 21.5 | 61 | 0 | 0 |
| lowfe5e-05_explicit_prophage | colB_kill_null | 20 | 0 | 0 | 17 | 28 | 0 | 0 | 17 | 29 |
| lowfe5e-05_explicit_prophage | colB_producer | 20 | 0 | 0 | 15.5 | 29 | 2.5 | 9 | 15.5 | 23 |
| lowfe5e-05_explicit_prophage | colIa_kill_null | 20 | 0 | 0 | 17 | 28 | 0 | 0 | 17 | 29 |
| lowfe5e-05_explicit_prophage | colIa_producer | 20 | 0 | 0 | 15 | 29 | 25 | 52 | 15 | 16 |
| lowfe5e-05_explicit_prophage | null | 20 | 0 | 0 | 16 | 25 | 0 | 0 | 16 | 20.5 |
| shared_null | null | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Interpretation key

- Contrasts are treatment minus paired control medians over seeds. Positive tail/final/slope deltas mean more producer/type-1 advantage in the treatment than in its control.
- Receptor kills are cumulative `mortality_colicin`; explicit prophage induction is cumulative `prophage_inductions`; virion-infection mortality is cumulative `prophage_lytic_kills` in susceptible non-lysogens; legacy independent plasmid hazard is cumulative `phage_inductions`.
- The committed snapshot stores bounded 5-minute summary time series as gzip-compressed CSV plus one plain per-arm summary row. Raw HDF5 objects remain only in S3.
