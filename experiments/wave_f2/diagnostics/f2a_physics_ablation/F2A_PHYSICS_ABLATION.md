# Wave F2a Zero-AWS Exact-Image Physics Ablation & Remediation Protocol

- **Generated (UTC):** `2026-12-27T01:26:41Z`
- **Archival image:** `994254241749.dkr.ecr.us-east-1.amazonaws.com/gutibm@sha256:31b7ab3516685e4230551dcc36fca3d7d3749b79f0e0a98b5cb12a6e24612b2f` (binary `git_sha`: `5cef4d3617f26aee4b050fcdf96b39324a9a55b6`, zero C++ rebuilds)
- **AWS spend:** `$0.00` (local Docker exact-image diagnostic only; zero AWS Batch jobs; zero production F2a edits)
- **Seed / Horizon / Terminal window:** `20262001` / `86400 s (24 h)` / `[64800, 86400] s (final 6 h)`

## 1. Startup Verification (`carbon_z_gradient=false` on `lumen_top_carbon_robin=true` Strata)

- **Unmodified `ExposedProximal` + `ExposedDistal` (40 configs):** `40/40` failed at C++ startup (`rc=1`, `mucus_dualzone.lumen_top_carbon_robin cannot be combined with carbon_z_gradient=true`).
- **With `carbon_z_gradient=false` (40 configs):** `40/40` started cleanly (`rc=0`, 0 startup errors across all 4 Stage-0 DtN/anoxic oxygen regimes x 5 supply knots).

## 2. Ablation Arm Scorecard (27-Cell Composite Matrix per Arm)

| Arm | Pop-Stop | Positive (`final_n>=20`) | Stationary (`|dlnN/dt|<=0.05/h`) | `INV-A2` (`Exp>=Crypt`) | `anoxic > healthy_dtn` `mu` Inversions |
| --- | ---: | ---: | ---: | --- | ---: |
| `A0_baseline_zgrad_fix` | 11/27 (40.7%) | 14/27 | 3/27 | PASS (9/9) | 4/4 |
| `A3a_crypt_zgrad_false` | 8/27 (29.6%) | 16/27 | 3/27 | FAIL (4/11 viol) | 6/6 |
| `A3b_carbon_scale_4x` | 0/9 (0.0%) | 9/9 | 0/9 | FAIL (6/6 viol) | 3/3 |
| `A4_switch_off_parity` | 8/27 (29.6%) | 17/27 | 6/27 | FAIL (1/11 viol) | 2/5 |
| `A5_anoxic_switch_parity` | 13/27 (48.1%) | 13/27 | 3/27 | PASS (7/7) | 0/3 |
| `A6_combined_motility_off_a5` | 1/9 (11.1%) | 4/9 | 2/9 | PASS (6/6) | 0/3 |

## 3. Per-Arm 24 h Cell Readouts

### `A0_baseline_zgrad_fix` — Baseline + carbon_z_gradient=false on Exposed only

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 40 |
| `Crypt` | `anoxic` | 1.00 | `40->32->16` | `horizon_reached` | 154.5 | 8.85e-05 | 6.33e-05 | +0.096 | 91 |
| `Crypt` | `anoxic` | 4.00 | `40->32->1600` | `horizon_reached` | 11230.9 | 1.60e-04 | 1.17e-04 | +0.156 | 4516 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 41 |
| `Crypt` | `tissue_robin_healthy_dtn` | 1.00 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 67 |
| `Crypt` | `tissue_robin_healthy_dtn` | 4.00 | `40->32->907` | `horizon_reached` | 7571.2 | 1.52e-04 | 1.27e-04 | +0.101 | 3182 |
| `Crypt` | `tissue_robin_inflamed_dtn` | 0.25 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 40 |
| `Crypt` | `tissue_robin_inflamed_dtn` | 1.00 | `40->32->19` | `horizon_reached` | 194.1 | 8.05e-05 | 9.01e-05 | -0.032 | 135 |
| `Crypt` | `tissue_robin_inflamed_dtn` | 4.00 | `40->32->1365` | `horizon_reached` | 9013.4 | 1.59e-04 | 1.09e-04 | +0.180 | 3012 |
| `ExposedProximal` | `anoxic` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 50 |
| `ExposedProximal` | `anoxic` | 1.00 | `40->39->150` | `horizon_reached` | 1199.2 | 1.51e-04 | 1.19e-04 | +0.145 | 481 |
| `ExposedProximal` | `anoxic` | 4.00 | `40->39->10579` | `horizon_reached` | 76149.8 | 2.42e-04 | 1.94e-04 | +0.138 | 40551 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 46 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 1.00 | `40->39->164` | `horizon_reached` | 985.3 | 1.46e-04 | 9.45e-05 | +0.185 | 334 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 4.00 | `40->39->3533` | `horizon_reached` | 36192.6 | 2.36e-04 | 2.23e-04 | +0.036 | 24724 |
| `ExposedProximal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->39->1` | `population_stop` | 29.4 | 5.13e-05 | 3.78e-04 | -1.664 | 62 |
| `ExposedProximal` | `tissue_robin_inflamed_dtn` | 1.00 | `40->39->411` | `horizon_reached` | 3073.1 | 1.48e-04 | 1.12e-04 | +0.159 | 1035 |
| `ExposedProximal` | `tissue_robin_inflamed_dtn` | 4.00 | `40->39->7941` | `horizon_reached` | 71532.1 | 2.04e-04 | 1.86e-04 | +0.114 | 43827 |
| `ExposedDistal` | `anoxic` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 52 |
| `ExposedDistal` | `anoxic` | 1.00 | `40->39->205` | `horizon_reached` | 1457.6 | 1.51e-04 | 9.18e-05 | +0.242 | 406 |
| `ExposedDistal` | `anoxic` | 4.00 | `40->39->3437` | `horizon_reached` | 30307.7 | 2.52e-04 | 2.52e-04 | +0.022 | 25765 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 53 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 1.00 | `40->39->625` | `horizon_reached` | 4123.1 | 1.45e-04 | 9.42e-05 | +0.149 | 1141 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 4.00 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 73 |
| `ExposedDistal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 45 |
| `ExposedDistal` | `tissue_robin_inflamed_dtn` | 1.00 | `40->39->52` | `horizon_reached` | 371.9 | 1.51e-04 | 1.16e-04 | +0.159 | 190 |
| `ExposedDistal` | `tissue_robin_inflamed_dtn` | 4.00 | `40->39->3715` | `horizon_reached` | 31461.9 | 2.50e-04 | 2.47e-04 | +0.022 | 21822 |

### `A3a_crypt_zgrad_false` — OFAT: carbon_z_gradient=false parity on Crypt (s in {0.25, 1.0})

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | `40->32->12` | `horizon_reached` | 127.9 | 5.70e-05 | 8.04e-05 | -0.058 | 86 |
| `Crypt` | `anoxic` | 1.00 | `40->32->1840` | `horizon_reached` | 13244.6 | 1.54e-04 | 1.06e-04 | +0.198 | 4026 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | `40->32->5` | `horizon_reached` | 90.3 | 5.50e-05 | 8.54e-05 | -0.172 | 80 |
| `Crypt` | `tissue_robin_healthy_dtn` | 1.00 | `40->32->1386` | `horizon_reached` | 13396.0 | 1.48e-04 | 1.12e-04 | +0.077 | 4212 |

### `A3b_carbon_scale_4x` — OFAT: elevated base carbon 4x Km_carbon (20 mM) at s=0.25

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | `40->32->1840` | `horizon_reached` | 13244.6 | 1.54e-04 | 1.06e-04 | +0.198 | 4026 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | `40->32->1386` | `horizon_reached` | 13396.0 | 1.48e-04 | 1.12e-04 | +0.077 | 4212 |
| `Crypt` | `tissue_robin_inflamed_dtn` | 0.25 | `40->32->1481` | `horizon_reached` | 11073.4 | 1.54e-04 | 1.16e-04 | +0.174 | 3446 |
| `ExposedProximal` | `anoxic` | 0.25 | `40->39->150` | `horizon_reached` | 1199.2 | 1.51e-04 | 1.19e-04 | +0.145 | 481 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->164` | `horizon_reached` | 985.3 | 1.46e-04 | 9.45e-05 | +0.185 | 334 |
| `ExposedProximal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->39->411` | `horizon_reached` | 3073.1 | 1.48e-04 | 1.12e-04 | +0.159 | 1035 |
| `ExposedDistal` | `anoxic` | 0.25 | `40->39->205` | `horizon_reached` | 1457.6 | 1.51e-04 | 9.18e-05 | +0.242 | 406 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->625` | `horizon_reached` | 4123.1 | 1.45e-04 | 9.42e-05 | +0.149 | 1141 |
| `ExposedDistal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->39->52` | `horizon_reached` | 371.9 | 1.51e-04 | 1.16e-04 | +0.159 | 190 |

### `A4_switch_off_parity` — OFAT: oxygen.metabolic_switch_enabled=false on healthy_dtn (s in {0.25, 1.0})

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 50 |
| `Crypt` | `tissue_robin_healthy_dtn` | 1.00 | `40->32->4297` | `horizon_reached` | 43506.8 | 1.12e-04 | 1.03e-04 | +0.036 | 15337 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->1481` | `horizon_reached` | 12546.5 | 1.46e-04 | 1.15e-04 | +0.117 | 4036 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 1.00 | `40->39->5433` | `horizon_reached` | 58029.1 | 2.80e-04 | 2.82e-04 | +0.010 | 81701 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 0.25 | `40->39->958` | `horizon_reached` | 6006.4 | 1.60e-04 | 1.05e-04 | +0.207 | 1727 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 1.00 | `40->39->3401` | `horizon_reached` | 36267.6 | 3.43e-04 | 3.46e-04 | +0.017 | 65717 |

### `A5_anoxic_switch_parity` — OFAT: anoxic metabolic-switch parity (O2 enabled at C_ep=0 + switch=true)

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 40 |
| `Crypt` | `anoxic` | 1.00 | `40->32->1` | `population_stop` | n/a | n/a | n/a | n/a | 58 |
| `Crypt` | `anoxic` | 4.00 | `40->32->23` | `horizon_reached` | 256.0 | 9.50e-05 | 1.00e-04 | -0.020 | 202 |
| `ExposedProximal` | `anoxic` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 43 |
| `ExposedProximal` | `anoxic` | 1.00 | `40->39->21` | `horizon_reached` | 327.9 | 7.89e-05 | 9.73e-05 | -0.134 | 169 |
| `ExposedProximal` | `anoxic` | 4.00 | `40->39->256` | `horizon_reached` | 2804.5 | 1.38e-04 | 1.08e-04 | +0.073 | 1303 |
| `ExposedDistal` | `anoxic` | 0.25 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 44 |
| `ExposedDistal` | `anoxic` | 1.00 | `40->39->1` | `population_stop` | n/a | n/a | n/a | n/a | 59 |
| `ExposedDistal` | `anoxic` | 4.00 | `40->39->127` | `horizon_reached` | 1371.1 | 1.38e-04 | 1.04e-04 | +0.090 | 596 |

### `A6_combined_motility_off_a5` — Pure advective shedding (motility.enabled=false) + A5 anoxic parity at s=0.25

| Stratum | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) | Washout |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `Crypt` | `anoxic` | 0.25 | `40->40->1` | `population_stop` | 27.5 | 1.66e-05 | 5.69e-05 | -0.234 | 47 |
| `Crypt` | `tissue_robin_healthy_dtn` | 0.25 | `40->40->17` | `horizon_reached` | 225.9 | 2.87e-05 | 5.01e-05 | -0.077 | 93 |
| `Crypt` | `tissue_robin_inflamed_dtn` | 0.25 | `40->40->13` | `horizon_reached` | 157.5 | 3.63e-05 | 3.59e-05 | -0.024 | 80 |
| `ExposedProximal` | `anoxic` | 0.25 | `40->40->16` | `horizon_reached` | 227.2 | 2.56e-05 | 4.98e-05 | -0.074 | 68 |
| `ExposedProximal` | `tissue_robin_healthy_dtn` | 0.25 | `40->40->75` | `horizon_reached` | 849.2 | 2.80e-05 | 3.82e-05 | -0.025 | 153 |
| `ExposedProximal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->40->266` | `horizon_reached` | 1972.9 | 5.26e-05 | 4.02e-05 | +0.058 | 248 |
| `ExposedDistal` | `anoxic` | 0.25 | `40->40->16` | `horizon_reached` | 227.2 | 2.56e-05 | 4.98e-05 | -0.074 | 68 |
| `ExposedDistal` | `tissue_robin_healthy_dtn` | 0.25 | `40->40->75` | `horizon_reached` | 849.2 | 2.80e-05 | 3.82e-05 | -0.025 | 153 |
| `ExposedDistal` | `tissue_robin_inflamed_dtn` | 0.25 | `40->40->266` | `horizon_reached` | 1972.9 | 5.26e-05 | 4.02e-05 | +0.058 | 248 |

## 4. Motility-Confinement Probes (`Crypt` Corner Sensitivity)

| Probe | O2 Regime | `s` | `N0->N1->Nf` | Cause | `K_micro` (`/mm^2`) | `mu_gross` (`/s`) | `shed` (`/s`) | `dlnN/dt` (`/h`) |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| Uniform swim_speed=3.5 um/s | `tissue_robin_healthy_dtn` | 0.25 | `40->39->7` | `horizon_reached` | 65.9 | 3.16e-05 | 7.81e-06 | +0.056 |
| Uniform swim_speed=3.5 um/s | `anoxic` | 4.00 | `40->39->1628` | `horizon_reached` | 16462.5 | 1.72e-04 | 1.63e-04 | +0.032 |
| Uniform swim_speed=2.5 um/s | `tissue_robin_healthy_dtn` | 0.25 | `40->40->4` | `horizon_reached` | 50.1 | 3.34e-05 | 5.14e-05 | -0.093 |
| Uniform swim_speed=2.5 um/s | `anoxic` | 4.00 | `40->40->4195` | `horizon_reached` | 35518.5 | 1.71e-04 | 1.45e-04 | +0.101 |
| Default swim_speed=7.76 um/s + surface sensing (30 um, floor=0.1) | `tissue_robin_healthy_dtn` | 0.25 | `40->34->85` | `horizon_reached` | 770.2 | 4.25e-05 | 2.47e-05 | +0.064 |
| swim_speed=1.0 um/s + surface sensing (30 um, floor=0.1) | `anoxic` | 0.25 | `40->40->73` | `horizon_reached` | 675.4 | 4.14e-05 | 1.83e-05 | +0.066 |
| swim_speed=1.0 um/s + surface sensing (30 um, floor=0.1) | `anoxic` | 1.00 | `40->40->15100` | `horizon_reached` | 131154.9 | 3.68e-05 | 1.03e-05 | +0.093 |

## 5. F2b Independence Audit Under PR #628 Wrapper

- **F2b independent of locked `PatchTableV2`:** `True` (not gated on F2a; F2c remains gated on F2a).
- experiments/wave_f2/configs.py (build_f2b_spat_microscopy_configs): sets layer2.enabled=true, live_physics_mode='inherit', live_oxygen_preset to a Stage-0 DtN regime, and lean snapshot outputs; does NOT set layer2.use_patch_table_v2=true (only F2c sets use_patch_table_v2=True).
- deploy/aws/layer2/layer2_entry.py (PR #628 wrapper): requires PATCH_TABLE_V2_S3_URI and PATCH_TABLE_V2_SHA256 iff use_patch_table_v2=true, and raises ContractError if PATCH_TABLE_V2_* is passed for a config without use_patch_table_v2=true.
- experiments/cycle8_ops/LAYER2_WRAPPER_SMOKE.json (cases.f2b): exit_code=0, termination_cause='horizon_reached', patch_table_v2=null, lean_snapshot_groups=['step_000000', 'step_000060', 'step_000120'], all 3 declared F2b artifacts uploaded and SHA-verified.
- src/layer2/segment.cpp (MucusSegment::live_config_for): live audit patches inherit top-level motility.* and carbon_z_gradient from *cfg_, apply live_oxygen_preset (Stage-0 DtN with metabolic_switch_enabled=true), and hardcode live.carbon_boundary_conc = 5.0e-3 * tc.supply_mult.

## 6. Recommended Zero-C++-Rebuild Remediation Protocol

- **Did any zero-rebuild ablation achieve `0% population_stop` + stationary positive populations + `INV-A2` + F2b cross-layer parity across all 27 cells?** `False`.

### Mandatory Fixes (Measured)
- 1. Startup fix (verified 40/40): set carbon_z_gradient=false ONLY on lumen_top_carbon_robin=true strata (ExposedProximal, ExposedDistal); keep carbon_z_gradient=true on Crypt (turning it off on Crypt causes 11x-13.6x INV-A2 violations).
- 2. Oxygen-parity fix (9/9 anoxic cells run; 0/3 comparable anoxic-vs-healthy_dtn mu_gross inversions, 6 pairs uncomparable due to population_stop; F2b-consistent): apply A5_anoxic_switch_parity (oxygen.enabled=true, epithelial_conc=0, luminal_boundary_conc=0, z_gradient=false, metabolic_switch_enabled=true, q_consumption=0, q_maintenance=0, vbf_sink=0) to the anoxic F2a sub-wave while keeping Stage-0 DtN presets untouched on healthy/antibiotic/inflamed.

### Rejected Interventions (Measured)
- motility.enabled=false: collapses ExposedProximal and ExposedDistal into bit-for-bit identical strata (destroying inner_penetration), still hits population_stop on Crypt/anoxic(A5)/s0p25, and causes runaway packing (>15k agents) at s=4.0.
- carbon_z_gradient=false on Crypt (A3a): inflates Crypt by ~85x at s=1.0 and violates INV-A2 by 11x-13.6x.
- 4x base carbon 20 mM (A3b): breaks F2b live-audit parity (5.0e-3 hardcoded in segment.cpp:1173) and violates INV-A2 when paired with flat Crypt carbon.
- oxygen.metabolic_switch_enabled=false on DtN (A4): breaks Stage-0 DtN / F2b parity, still hits population_stop on Crypt/healthy_dtn/s0p25, and violates INV-A2 on ExposedDistal/healthy_dtn/s1p0.
- Deep surface sensing (depth=30 um, floor=0.1): rescues s=0.25 via aerotaxis + retention, but over-confines 60 um Crypt at s=1.0-4.0 (>15k-31k cells, non-stationary).

### Recommended Next Decision
- Approve Option 1 before editing production F2a configs or spending AWS budget: (a) adopt carbon_z_gradient=false on Exposed strata only + A5 anoxic switch parity, (b) run a bounded local canary of shallow epithelial surface sensing (depth=10-15 um, floor=0.25-0.35, default swim_speed=7.76 um/s, shared with F2b) combined with raising the PatchTableV2 primary supply-knot floor above the sub-critical s=0.25 Crypt washout regime (e.g. s in {0.5, 1.0, 2.0, 4.0}), and (c) in parallel, F2b may proceed independently under the PR #628 wrapper without waiting on locked PatchTableV2 (while F2c stays gated on F2a).

