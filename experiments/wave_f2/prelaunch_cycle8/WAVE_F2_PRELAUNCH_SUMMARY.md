# Wave F2 Cycle 8 Prelaunch Package

No AWS Batch jobs were submitted. All seven bounded sub-wave manifests were generated at `bio_dt = 60.0 s` with live archival ECR verification and passed `validate-prelaunch --require-signed-bio-dt`.

| Sub-wave | Arms | Est. c6i.large instance-h | Est. Spot cost (USD, $0.034/h fallback) |
| --- | ---: | ---: | ---: |
| `F2a_knots_anoxic` | 150 | 8.250 | 0.280500 |
| `F2a_knots_antibiotic_dtn` | 150 | 8.250 | 0.280500 |
| `F2a_knots_healthy_dtn` | 150 | 8.250 | 0.280500 |
| `F2a_knots_inflamed_dtn` | 150 | 8.250 | 0.280500 |
| `F2a_knots_val_colicin` | 130 | 7.150 | 0.243100 |
| `F2b_spat_microscopy` | 60 | 3.300 | 0.112200 |
| `F2c_b4_v2_paired` | 40 | 4.400 | 0.149600 |
| **Total** | **830** | **47.850** | **1.626900** |

Execution contract staged in every manifest: queue `gutibm-cpu-spot`, job definition `gutibm-stage0-cpu-5cef4d36:2`, Batch retry attempts `3`, and `checkpoint_s3_prefix_policy=omit_no_checkpoint_resume`.

F2c is pure tabulated: no live audit patches or dead Layer-1 mechanism keys; clean `kill_null` uses unchanged `initial_strains` plus `layer2.colicin_enabled=false`. The exact-image local smoke report is `WAVE_F2_LOCAL_STARTUP_SMOKE.json`.
