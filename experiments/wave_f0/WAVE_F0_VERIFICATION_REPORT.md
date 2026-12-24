# Wave F0 Verification Report

- **Overall Status:** `FAIL / INCOMPLETE`
- **Git SHA:** `2abbf8d3a73c1c5f3a8a891b2c940b94de2f15d4`
- **Production Archival Image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:48f8ac974d841a93c30d14812d2e4679f54ed066300f169567ffed4f3a208f45` (`campaign-wavef0-2abbf8d3-20261220`)
- **GPU-Test Image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:f683e44051d908033520085c56dd05575a7d3197cc39e9a22d371b745a347f48` (`gputest-wavef0-2abbf8d3`)
- **T4 O2 Fallback Wall-Clock Ratio (`dtn / o2_off`):** `0.9010x`
- **ECR Mutability Mode:** `MUTABLE_WITH_EXCLUSION`

## Gate Summary

| Gate | Status | Key Readout | Failures |
| :--- | :---: | :--- | :--- |
| `F0-1` | `PASS` | gpu_tests=26/26, dtn_o2_off_ratio=0.9010x, isolation_flag=False | none |
| `F0-2` | `FAIL` | pairs=2, failures=2 | seed 20261201: restart-truncation detected: control first_step=0, phase1 first_step=203 (expected 0); restart-truncation detected: 4 control summary step(s) missing across phase1+resumed trajectory (e.g. step_000000); summary/step_000360/chem/mean_carbon: rel_l2=3.677e-05 > 1.000e-12; summary/step_000360/chem/mean_iron: rel_l2=1.859e-09 > 1.000e-12; summary/step_000360/chem/mean_oxygen: rel_l2=6.107e-07 > 1.000e-12; summary/step_000360/events/cumulative_sos_nuclease_cross_expected_events: rel_l2=2.469e-12 > 1.000e-12; summary/step_000360/events/cumulative_sos_nuclease_cross_induction_rate: rel_l2=2.469e-12 > 1.000e-12; summary/step_000360/events/sos_nuclease_cross_expected_events: rel_l2=1.576e-11 > 1.000e-12; summary/step_000360/events/sos_nuclease_cross_induction_rate: rel_l2=1.576e-11 > 1.000e-12; summary/step_000360/nutrient_flux/agent_uptake_cumulative: rel_l2=4.569e-07 > 1.000e-12; summary/step_000360/nutrient_flux/agent_uptake_interval: rel_l2=2.463e-06 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_area_flux_interval: rel_l2=9.850e-09 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_cumulative: rel_l2=1.647e-09 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_interval: rel_l2=9.850e-09 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_rationing_factor_cumulative: rel_l2=1.821e-06 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_rationing_factor_interval: rel_l2=1.821e-06 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_reduction_cumulative: rel_l2=1.236e-06 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_reduction_interval: rel_l2=4.491e-06 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_cumulative: rel_l2=4.933e-09 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_interval: rel_l2=2.093e-08 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_shortfall_cumulative: rel_l2=2.085e-06 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_shortfall_interval: rel_l2=1.963e-05 > 1.000e-12; summary/step_000360/nutrient_flux/nutrient_blocking_fraction: rel_l2=9.941e-07 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_demand_cumulative: rel_l2=3.211e-07 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_demand_interval: rel_l2=1.681e-06 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_limited_agents_cumulative: rel_l2=4.505e-02 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_limited_agents_interval: rel_l2=3.962e-02 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_shortfall_cumulative: rel_l2=7.243e-07 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_shortfall_interval: rel_l2=2.714e-06 > 1.000e-12; summary/step_000360/nutrient_flux/vbf_sink_cumulative: rel_l2=5.858e-09 > 1.000e-12; summary/step_000360/nutrient_flux/vbf_sink_interval: rel_l2=3.552e-08 > 1.000e-12; grid/step_000360/carbon: rel_l2=9.090e-05 > 1.000e-12; grid/step_000360/ferric_enterobactin: rel_l2=1.060e-07 > 1.000e-12; grid/step_000360/iron: rel_l2=1.987e-09 > 1.000e-12; grid/step_000360/oxygen: rel_l2=3.700e-06 > 1.000e-12; grid/step_000360/siderophore: rel_l2=2.251e-07 > 1.000e-12; seed 20261202: restart-truncation detected: control first_step=0, phase1 first_step=300 (expected 0); restart-truncation detected: 5 control summary step(s) missing across phase1+resumed trajectory (e.g. step_000000); summary/step_000360/chem/mean_carbon: rel_l2=1.808e-05 > 1.000e-12; summary/step_000360/chem/mean_iron: rel_l2=3.705e-07 > 1.000e-12; summary/step_000360/chem/mean_oxygen: rel_l2=5.314e-07 > 1.000e-12; summary/step_000360/nutrient_flux/agent_uptake_cumulative: rel_l2=8.407e-07 > 1.000e-12; summary/step_000360/nutrient_flux/agent_uptake_interval: rel_l2=6.530e-06 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_area_flux_interval: rel_l2=3.240e-08 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_cumulative: rel_l2=3.864e-09 > 1.000e-12; summary/step_000360/nutrient_flux/boundary_interval: rel_l2=3.240e-08 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_rationing_factor_cumulative: rel_l2=2.130e-08 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_rationing_factor_interval: rel_l2=2.130e-08 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_reduction_cumulative: rel_l2=4.924e-06 > 1.000e-12; summary/step_000360/nutrient_flux/delivery_reduction_interval: rel_l2=1.258e-05 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_cumulative: rel_l2=3.862e-08 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_interval: rel_l2=1.532e-07 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_limited_agents_cumulative: rel_l2=1.170e-03 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_limited_agents_interval: rel_l2=2.469e-03 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_shortfall_cumulative: rel_l2=1.656e-05 > 1.000e-12; summary/step_000360/nutrient_flux/maintenance_shortfall_interval: rel_l2=1.284e-04 > 1.000e-12; summary/step_000360/nutrient_flux/nutrient_blocking_fraction: rel_l2=5.806e-07 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_demand_cumulative: rel_l2=4.862e-07 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_demand_interval: rel_l2=4.745e-06 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_limited_agents_cumulative: rel_l2=4.351e-02 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_limited_agents_interval: rel_l2=4.039e-02 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_shortfall_cumulative: rel_l2=3.225e-06 > 1.000e-12; summary/step_000360/nutrient_flux/uptake_shortfall_interval: rel_l2=7.838e-06 > 1.000e-12; summary/step_000360/nutrient_flux/vbf_sink_cumulative: rel_l2=1.070e-08 > 1.000e-12; summary/step_000360/nutrient_flux/vbf_sink_interval: rel_l2=9.475e-08 > 1.000e-12; grid/step_000360/carbon: rel_l2=2.215e-04 > 1.000e-12; grid/step_000360/ferric_enterobactin: rel_l2=4.736e-05 > 1.000e-12; grid/step_000360/iron: rel_l2=4.245e-07 > 1.000e-12; grid/step_000360/oxygen: rel_l2=9.151e-05 > 1.000e-12; grid/step_000360/siderophore: rel_l2=1.608e-05 > 1.000e-12 |
| `F0-3` | `FAIL` | arms=27, locked_bio_dt=5.0s | kill-rate drift exceeds 5% at both 60 s (0.6931) and 15 s (0.9715); D=0.0333 at locked bio_dt=5.0s: min_funding_scale=0.2500 < 0.9; D=0.4 at locked bio_dt=5.0s: min_funding_scale=0.5000 < 0.9; D=0.6 at locked bio_dt=5.0s: min_funding_scale=0.5000 < 0.9 |
| `F0-4` | `PASS` | smokes_passed=4/4 | none |
| `F0-5` | `PASS` | seeds_passed=10/10 | none |
| `F0-6` | `FAIL` | pooled_attenuation=1.0000, prophage_recon_err=0.3264, sos_recon_err=0.0162 | pooled prophage telemetry reconciliation error=0.3264 > 0.05 |

## Merged Stage-0 PRs

- `PR-599`: https://github.com/bckirkup/GutModelBacteriocins/pull/599

## F0-2 Placement-Confound Provenance (for PR-S0-7b)

Continuous control (2dc64de8:0, wavef0-f02-control) was submitted operationally on GPU On-Demand (jobQueue=gutibm-gpu-practice, jobDefinition=gutibm-wavef0-gpu-t4:1, REQUIRE_GPU=1, chemistry_placement=host_forced_delivery), whereas valid checkpoint-triggered phase-1 (63aa6699:0, wavef0-f02-sigterm-attempt7-t4) and resume (afead5e1:0, wavef0-f02-resumed-attempt7-t4) were submitted operationally on CPU Spot (jobQueue=gutibm-cpu-spot, jobDefinition=gutibm-wavef0-cpu:1, REQUIRE_GPU=0, chemistry_placement=host). No repository script hardcodes Batch queues or job definitions (experiments/wave_f0/orchestrate.py is offline-only); the queue/job-definition mismatch occurred in the parent session's ad-hoc AWS Batch submission, compounded by experiments/wave_f0/configs.py lines 182-195 setting restart.enabled=False on control vs restart.enabled=True on sigterm_test.

| Role | Batch Job ID | Job Name | Job Definition | Compute Queue | `REQUIRE_GPU` | HDF5 `chemistry_placement` |
|---|---|---|---|---|---:|---|
| Continuous control | `2dc64de8-da02-437b-96ff-716ca362e4c0:0` | `wavef0-f02-control` | `gutibm-wavef0-gpu-t4:1` | `gutibm-gpu-practice` | `1` | `host_forced_delivery` |
| Valid phase-1 (SIGTERM) | `63aa6699-a36d-4a02-b2d5-978e2df8c1c1:0` | `wavef0-f02-sigterm-attempt7-t4` | `gutibm-wavef0-cpu:1` | `gutibm-cpu-spot` | `0` | `host` (no phase-1 output.h5.gz on SIGTERM) |
| Valid resume | `afead5e1-12c7-49b4-800b-dac0388a50f6:0` | `wavef0-f02-resumed-attempt7-t4` | `gutibm-wavef0-cpu:1` | `gutibm-cpu-spot` | `0` | `host` |

Config source (`experiments/wave_f0/configs.py` lines `182-195`):
```python
182:         ctrl_cfg["restart"] = {
183:             "enabled": False,
184:             "directory": seed_ckpt_dir,
185:             "interval_steps": 60,
186:         }
187:         validate_campaign_numerics(ctrl_cfg, f"F0-2 control s{seed}")
188: 
189:         test_cfg = deepcopy(ctrl_cfg)
190:         test_cfg["hdf5"]["file"] = f"f0_2_sigterm_phase1_s{seed}.h5"
191:         test_cfg["restart"] = {
192:             "enabled": True,
193:             "directory": seed_ckpt_dir,
194:             "interval_steps": 60,
195:         }
196:         validate_campaign_numerics(test_cfg, f"F0-2 sigterm s{seed}")
```

## F0-3 Enriched Read-Only HDF5 Diagnostics (27/27 canonical arms)

### (c) Per-Cell Paired-Seed Comparison (5 s vs 15 s vs 60 s)

#### Dilution `D = 0.0333 1/h`

| Seed | `N*` (5s / 15s / 60s) | `r_kill_0_12` (/h, 5s / 15s / 60s) | `r_kill_0_24` (/h, 5s / 15s / 60s) | Carbon rationed `[0-24h]` (5s / 15s / 60s) | Carbon rationed `[0-72h]` (5s / 15s / 60s) |
|---:|---|---|---|---|---|
| 20261201 | 1563.7 / 1586.7 / 1569.8 | 0.1241 / 0.1394 / 0.1149 | 0.1246 / 0.1325 / 0.1210 | 0.0191 / 0.4737 / 0.7538 | 0.0598 / 0.6072 / 0.8352 |
| 20261202 | 1598.4 / 1525.7 / 1543.9 | 0.1350 / 0.1099 / 0.1106 | 0.1396 / 0.1108 / 0.1113 | 0.0310 / 0.5303 / 0.7676 | 0.0787 / 0.6497 / 0.8459 |
| 20261203 | 1526.4 / 1613.2 / 1540.2 | 0.1125 / 0.1341 / 0.1358 | 0.1075 / 0.1320 / 0.1321 | 0.0207 / 0.4747 / 0.7583 | 0.0561 / 0.6156 / 0.8396 |
| **Mean** | **1562.8 / 1575.2 / 1551.3** | **0.1239 / 0.1278 / 0.1204** | **0.1239 / 0.1251 / 0.1215** | **0.0236 / 0.4929 / 0.7599** | **0.0649 / 0.6242 / 0.8402** |

#### Dilution `D = 0.4 1/h`

| Seed | `N*` (5s / 15s / 60s) | `r_kill_0_12` (/h, 5s / 15s / 60s) | `r_kill_0_24` (/h, 5s / 15s / 60s) | Carbon rationed `[0-24h]` (5s / 15s / 60s) | Carbon rationed `[0-72h]` (5s / 15s / 60s) |
|---:|---|---|---|---|---|
| 20261201 | 1932.1 / 1935.2 / 1906.7 | 0.2335 / 0.2006 / 0.1979 | 0.2521 / 0.2240 / 0.2239 | 0.0282 / 0.3992 / 0.5221 | 0.0365 / 0.3854 / 0.5443 |
| 20261202 | 1933.9 / 1695.6 / 1903.7 | 0.2619 / 0.1829 / 0.1635 | 0.2688 / 0.1997 / 0.1939 | 0.0458 / 0.3620 / 0.4979 | 0.0830 / 0.4002 / 0.5376 |
| 20261203 | 1933.7 / 1903.5 / 1930.6 | 0.2186 / 0.2490 / 0.2122 | 0.2429 / 0.2506 / 0.2349 | 0.0169 / 0.3890 / 0.5180 | 0.0338 / 0.3769 / 0.5381 |
| **Mean** | **1933.2 / 1844.8 / 1913.6** | **0.2380 / 0.2108 / 0.1912** | **0.2546 / 0.2248 / 0.2175** | **0.0303 / 0.3834 / 0.5127** | **0.0511 / 0.3875 / 0.5400** |

#### Dilution `D = 0.6 1/h`

| Seed | `N*` (5s / 15s / 60s) | `r_kill_0_12` (/h, 5s / 15s / 60s) | `r_kill_0_24` (/h, 5s / 15s / 60s) | Carbon rationed `[0-24h]` (5s / 15s / 60s) | Carbon rationed `[0-72h]` (5s / 15s / 60s) |
|---:|---|---|---|---|---|
| 20261201 | 1923.6 / 1943.5 / 1881.7 | 0.2768 / 0.2844 / 0.2453 | 0.2924 / 0.3143 / 0.2697 | 0.0000 / 0.1648 / 0.4050 | 0.0011 / 0.1686 / 0.4008 |
| 20261202 | 1961.6 / 1912.4 / 1788.1 | 0.2391 / 0.2859 / 0.1908 | 0.2762 / 0.3164 / 0.2311 | 0.0055 / 0.1732 / 0.3968 | 0.0069 / 0.2226 / 0.4169 |
| 20261203 | 1946.6 / 1895.0 / 1915.9 | 0.2273 / 0.2556 / 0.2301 | 0.2598 / 0.2668 / 0.2515 | 0.0004 / 0.1427 / 0.4044 | 0.0004 / 0.2007 / 0.4064 |
| **Mean** | **1943.9 / 1917.0 / 1861.9** | **0.2477 / 0.2753 / 0.2221** | **0.2761 / 0.2992 / 0.2507** | **0.0020 / 0.1602 / 0.4021** | **0.0028 / 0.1973 / 0.4080** |

### (a) Per-Arm Domain-Wide Rationing & Uptake-Limited Fraction (`[0-24h]` and `[0-72h]`)

| Arm | D | `dt` (s) | Seed | Carbon red/dem `[0-24h]` | Carbon frac `[0-24h]` | Carbon red/dem `[0-72h]` | Carbon frac `[0-72h]` | Max non-C frac `[0-72h]` | Uptake-limited frac `[0-72h]` |
|---:|---:|---:|---:|---|---:|---|---:|---:|---:|
| 0 | 0.0333 | 15 | 20261201 | 7.819e-12/1.651e-11 | 0.4737 | 2.579e-11/4.246e-11 | 0.6072 | 0.0000e+00 (iron) | 0.9789 |
| 1 | 0.0333 | 15 | 20261202 | 9.806e-12/1.849e-11 | 0.5303 | 3.093e-11/4.760e-11 | 0.6497 | 0.0000e+00 (iron) | 0.9731 |
| 2 | 0.0333 | 15 | 20261203 | 7.857e-12/1.655e-11 | 0.4747 | 2.672e-11/4.340e-11 | 0.6156 | 0.0000e+00 (iron) | 0.9688 |
| 3 | 0.0333 | 5 | 20261201 | 1.688e-13/8.854e-12 | 0.0191 | 1.060e-12/1.774e-11 | 0.0598 | 0.0000e+00 (iron) | 0.2490 |
| 4 | 0.0333 | 5 | 20261202 | 2.776e-13/8.964e-12 | 0.0310 | 1.425e-12/1.810e-11 | 0.0787 | 0.0000e+00 (iron) | 0.3084 |
| 5 | 0.0333 | 5 | 20261203 | 1.836e-13/8.875e-12 | 0.0207 | 9.918e-13/1.767e-11 | 0.0561 | 0.0000e+00 (iron) | 0.2548 |
| 6 | 0.0333 | 60 | 20261201 | 2.659e-11/3.527e-11 | 0.7538 | 8.447e-11/1.011e-10 | 0.8352 | 0.0000e+00 (iron) | 0.9842 |
| 7 | 0.0333 | 60 | 20261202 | 2.866e-11/3.734e-11 | 0.7676 | 9.148e-11/1.081e-10 | 0.8459 | 0.0000e+00 (iron) | 0.9848 |
| 8 | 0.0333 | 60 | 20261203 | 2.726e-11/3.594e-11 | 0.7583 | 8.724e-11/1.039e-10 | 0.8396 | 0.0000e+00 (iron) | 0.9839 |
| 9 | 0.4 | 15 | 20261201 | 3.180e-11/7.964e-11 | 0.3992 | 9.008e-11/2.337e-10 | 0.3854 | 0.0000e+00 (iron) | 0.9652 |
| 10 | 0.4 | 15 | 20261202 | 2.709e-11/7.484e-11 | 0.3620 | 9.578e-11/2.393e-10 | 0.4002 | 0.0000e+00 (iron) | 0.9505 |
| 11 | 0.4 | 15 | 20261203 | 3.048e-11/7.836e-11 | 0.3890 | 8.691e-11/2.306e-10 | 0.3769 | 0.0000e+00 (iron) | 0.9658 |
| 12 | 0.4 | 5 | 20261201 | 1.385e-12/4.903e-11 | 0.0282 | 5.437e-12/1.490e-10 | 0.0365 | 0.0000e+00 (iron) | 0.2544 |
| 13 | 0.4 | 5 | 20261202 | 2.286e-12/4.986e-11 | 0.0458 | 1.298e-11/1.564e-10 | 0.0830 | 0.0000e+00 (iron) | 0.3655 |
| 14 | 0.4 | 5 | 20261203 | 8.284e-13/4.890e-11 | 0.0169 | 5.041e-12/1.490e-10 | 0.0338 | 0.0000e+00 (iron) | 0.2482 |
| 15 | 0.4 | 60 | 20261201 | 5.226e-11/1.001e-10 | 0.5221 | 1.713e-10/3.148e-10 | 0.5443 | 0.0000e+00 (iron) | 0.9922 |
| 16 | 0.4 | 60 | 20261202 | 4.738e-11/9.516e-11 | 0.4979 | 1.666e-10/3.100e-10 | 0.5376 | 0.0000e+00 (iron) | 0.9920 |
| 17 | 0.4 | 60 | 20261203 | 5.102e-11/9.849e-11 | 0.5180 | 1.667e-10/3.098e-10 | 0.5381 | 0.0000e+00 (iron) | 0.9924 |
| 18 | 0.6 | 15 | 20261201 | 1.321e-11/8.020e-11 | 0.1648 | 4.273e-11/2.534e-10 | 0.1686 | 0.0000e+00 (iron) | 0.6750 |
| 19 | 0.6 | 15 | 20261202 | 1.404e-11/8.103e-11 | 0.1732 | 6.030e-11/2.709e-10 | 0.2226 | 0.0000e+00 (iron) | 0.7605 |
| 20 | 0.6 | 15 | 20261203 | 1.123e-11/7.871e-11 | 0.1427 | 5.298e-11/2.640e-10 | 0.2007 | 0.0000e+00 (iron) | 0.7224 |
| 21 | 0.6 | 5 | 20261201 | 3.313e-15/6.683e-11 | 0.0000 | 2.309e-13/2.108e-10 | 0.0011 | 0.0000e+00 (iron) | 0.1925 |
| 22 | 0.6 | 5 | 20261202 | 3.624e-13/6.630e-11 | 0.0055 | 1.465e-12/2.112e-10 | 0.0069 | 0.0000e+00 (iron) | 0.2261 |
| 23 | 0.6 | 5 | 20261203 | 2.985e-14/6.774e-11 | 0.0004 | 9.300e-14/2.116e-10 | 0.0004 | 0.0000e+00 (iron) | 0.1957 |
| 24 | 0.6 | 60 | 20261201 | 4.552e-11/1.124e-10 | 0.4050 | 1.403e-10/3.502e-10 | 0.4008 | 0.0000e+00 (iron) | 0.9905 |
| 25 | 0.6 | 60 | 20261202 | 4.317e-11/1.088e-10 | 0.3968 | 1.487e-10/3.568e-10 | 0.4169 | 0.0000e+00 (iron) | 0.9841 |
| 26 | 0.6 | 60 | 20261203 | 4.493e-11/1.111e-10 | 0.4044 | 1.431e-10/3.523e-10 | 0.4064 | 0.0000e+00 (iron) | 0.9895 |

### (b) Per-Arm Early Active-Coexistence & Burst Diagnostics (`[0-12h]` and `[0-24h]`)

| Arm | D | `dt` | Seed | `r_kill_0_12` | `kills_0_12` | `mean_t2_12` | `sos_12` | `mean/max colicin_12` | `r_kill_0_24` | `kills_0_24` | `mean_t2_24` | `sos_24` | `mean/max colicin_24` |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| 0 | 0.0333 | 15 | 20261201 | 0.1394 | 821 | 491.0 | 59 | 3.84e-07/1.99e-06 | 0.1325 | 1059 | 333.0 | 117 | 4.03e-07/2.45e-06 |
| 1 | 0.0333 | 15 | 20261202 | 0.1099 | 728 | 551.8 | 49 | 4.33e-07/5.26e-06 | 0.1108 | 1020 | 383.7 | 102 | 4.19e-07/5.26e-06 |
| 2 | 0.0333 | 15 | 20261203 | 0.1341 | 845 | 524.9 | 62 | 4.51e-07/4.95e-06 | 0.1320 | 1106 | 349.0 | 122 | 4.60e-07/4.95e-06 |
| 3 | 0.0333 | 5 | 20261201 | 0.1241 | 846 | 568.2 | 52 | 3.85e-07/2.77e-06 | 0.1246 | 1133 | 378.8 | 108 | 4.13e-07/3.29e-06 |
| 4 | 0.0333 | 5 | 20261202 | 0.1350 | 784 | 484.0 | 54 | 4.16e-07/1.98e-06 | 0.1396 | 1044 | 311.6 | 122 | 4.38e-07/2.36e-06 |
| 5 | 0.0333 | 5 | 20261203 | 0.1125 | 738 | 546.5 | 50 | 3.64e-07/3.20e-06 | 0.1075 | 1028 | 398.5 | 90 | 3.55e-07/3.43e-06 |
| 6 | 0.0333 | 60 | 20261201 | 0.1149 | 738 | 535.3 | 52 | 3.26e-07/3.52e-06 | 0.1210 | 1043 | 359.1 | 118 | 4.14e-07/3.87e-06 |
| 7 | 0.0333 | 60 | 20261202 | 0.1106 | 788 | 593.7 | 50 | 4.04e-07/2.99e-06 | 0.1113 | 1073 | 401.5 | 102 | 3.85e-07/2.99e-06 |
| 8 | 0.0333 | 60 | 20261203 | 0.1358 | 782 | 480.0 | 59 | 4.27e-07/3.35e-06 | 0.1321 | 1015 | 320.1 | 115 | 4.24e-07/5.19e-06 |
| 9 | 0.4 | 15 | 20261201 | 0.2006 | 1197 | 497.2 | 90 | 5.57e-07/6.89e-06 | 0.2240 | 1945 | 361.8 | 239 | 7.12e-07/6.89e-06 |
| 10 | 0.4 | 15 | 20261202 | 0.1829 | 1313 | 598.3 | 77 | 5.46e-07/7.13e-06 | 0.1997 | 2754 | 574.5 | 188 | 6.22e-07/7.13e-06 |
| 11 | 0.4 | 15 | 20261203 | 0.2490 | 1071 | 358.5 | 116 | 6.20e-07/2.65e-06 | 0.2506 | 1604 | 266.7 | 260 | 7.23e-07/2.67e-06 |
| 12 | 0.4 | 5 | 20261201 | 0.2335 | 1148 | 409.7 | 100 | 5.60e-07/2.85e-06 | 0.2521 | 1561 | 258.0 | 262 | 8.71e-07/6.77e-06 |
| 13 | 0.4 | 5 | 20261202 | 0.2619 | 1181 | 375.8 | 112 | 5.68e-07/2.54e-06 | 0.2688 | 1818 | 281.8 | 254 | 6.75e-07/3.12e-06 |
| 14 | 0.4 | 5 | 20261203 | 0.2186 | 1274 | 485.6 | 112 | 5.99e-07/6.16e-06 | 0.2429 | 1768 | 303.3 | 273 | 8.27e-07/7.34e-06 |
| 15 | 0.4 | 60 | 20261201 | 0.1979 | 924 | 389.0 | 96 | 4.88e-07/2.51e-06 | 0.2239 | 1365 | 254.1 | 271 | 7.00e-07/4.89e-06 |
| 16 | 0.4 | 60 | 20261202 | 0.1635 | 1022 | 520.8 | 77 | 5.52e-07/4.46e-06 | 0.1939 | 1659 | 356.5 | 243 | 6.92e-07/4.55e-06 |
| 17 | 0.4 | 60 | 20261203 | 0.2122 | 945 | 371.2 | 103 | 4.95e-07/3.01e-06 | 0.2349 | 1278 | 226.7 | 301 | 6.79e-07/3.01e-06 |
| 18 | 0.6 | 15 | 20261201 | 0.2844 | 1146 | 335.8 | 138 | 6.98e-07/5.54e-06 | 0.3143 | 1616 | 214.2 | 380 | 9.18e-07/5.54e-06 |
| 19 | 0.6 | 15 | 20261202 | 0.2859 | 1170 | 341.0 | 127 | 6.57e-07/2.93e-06 | 0.3164 | 1998 | 263.1 | 337 | 8.45e-07/6.84e-06 |
| 20 | 0.6 | 15 | 20261203 | 0.2556 | 1399 | 456.1 | 127 | 6.17e-07/2.51e-06 | 0.2668 | 2721 | 425.0 | 291 | 8.54e-07/1.49e-05 |
| 21 | 0.6 | 5 | 20261201 | 0.2768 | 1029 | 309.7 | 132 | 5.95e-07/2.52e-06 | 0.2924 | 1204 | 171.6 | 371 | 8.99e-07/7.38e-06 |
| 22 | 0.6 | 5 | 20261202 | 0.2391 | 1377 | 480.0 | 109 | 6.33e-07/4.14e-06 | 0.2762 | 2157 | 325.4 | 334 | 8.87e-07/4.14e-06 |
| 23 | 0.6 | 5 | 20261203 | 0.2273 | 1052 | 385.7 | 107 | 7.22e-07/4.90e-06 | 0.2598 | 1582 | 253.7 | 305 | 9.25e-07/5.54e-06 |
| 24 | 0.6 | 60 | 20261201 | 0.2453 | 1261 | 428.4 | 118 | 5.12e-07/2.37e-06 | 0.2697 | 2108 | 325.7 | 300 | 6.97e-07/2.94e-06 |
| 25 | 0.6 | 60 | 20261202 | 0.1908 | 1132 | 494.5 | 93 | 4.63e-07/3.63e-06 | 0.2311 | 2655 | 478.8 | 260 | 6.07e-07/3.63e-06 |
| 26 | 0.6 | 60 | 20261203 | 0.2301 | 1126 | 407.7 | 109 | 6.05e-07/6.05e-06 | 0.2515 | 2240 | 371.2 | 289 | 7.71e-07/6.05e-06 |

## F0-3 On-Demand Fallback Spend & Teardown Confirmation

- Queue: `gutibm-cpu-f03-ondemand` | Compute Environment: `gutibm-cpu-f03-ondemand-ce` | Instance type: `['c6i.large']`
- Jobs run: `6` | Total instance-hours: `206.7815` | Measured spend (at `$0.085/h`): `$17.5763`
- CE state before teardown: `{"state": "ENABLED", "status": "VALID", "maxvCpus": 8, "desiredvCpus": 0}`
- CE state after teardown: `{"state": "ENABLED", "status": "VALID", "maxvCpus": 8, "desiredvCpus": 0}`
- Queue state before/after teardown: `{"state": "ENABLED", "status": "VALID"}` -> `{"state": "ENABLED", "status": "VALID"}`
- Teardown actions: `{"update_job_queue": {"ok": false, "error": "An error occurred (AccessDeniedException) when calling the UpdateJobQueue operation: User: arn:aws:sts::994254241749:assumed-role/gutibm-devin-role/botocore-session-1798114453 is not authorized to perform: batch:UpdateJobQueue on resource: arn:aws:batch:us-east-1:994254241749:job-queue/gutibm-cpu-f03-ondemand because no identity-based policy allows the batch:UpdateJobQueue action"}, "update_compute_environment": {"ok": false, "error": "An error occurred (AccessDeniedException) when calling the UpdateComputeEnvironment operation: User: arn:aws:sts::994254241749:assumed-role/gutibm-devin-role/botocore-session-1798114453 is not authorized to perform: batch:UpdateComputeEnvironment on resource: arn:aws:batch:us-east-1:994254241749:compute-environment/gutibm-cpu-f03-ondemand-ce because no identity-based policy allows the batch:UpdateComputeEnvironment action"}}`
