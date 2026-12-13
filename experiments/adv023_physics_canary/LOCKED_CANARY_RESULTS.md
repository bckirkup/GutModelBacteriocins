# ADV-023 locked-physics canary aggregate results

## Analysis status

- `ok`: 150

Runs terminating before the manifest's matched 24 h horizon are censored from operating-point medians.

## Median unadjusted → reanchored movement

| family | arm | quantity | unadjusted | reanchored | ratio |
|---|---|---:|---:|---:|---:|
| prophage_vivo | cole2_kill_null | divisions | 673 | 3198 | 4.75x |
| prophage_vivo | cole2_kill_null | prophage inductions | 21 | 75 | 3.57x |
| prophage_vivo | cole2_kill_null | prophage bacterium-seconds | 1.8055e+07 | 4.953e+07 | 2.74x |
| prophage_vivo | cole2_kill_null | inducible hazard / bacterium-day | 0.13719 | 0.15888 | 1.16x |
| prophage_vivo | cole2 | divisions | 684 | 3078 | 4.5x |
| prophage_vivo | cole2 | prophage inductions | 25 | 80 | 3.2x |
| prophage_vivo | cole2 | prophage bacterium-seconds | 1.8176e+07 | 4.5029e+07 | 2.48x |
| prophage_vivo | cole2 | inducible hazard / bacterium-day | 0.16748 | 0.17636 | 1.05x |
| prophage_vivo | null | divisions | 677 | 3165 | 4.68x |
| prophage_vivo | null | prophage inductions | 24 | 74 | 3.08x |
| prophage_vivo | null | prophage bacterium-seconds | 1.8145e+07 | 4.8944e+07 | 2.7x |
| prophage_vivo | null | inducible hazard / bacterium-day | 0.16311 | 0.15801 | 0.969x |
