# Cycle 3 local wall-normal-drift canary

Measured on post-#526 main, engine SHA
`13041bba58cb6a38efba79c1b4e9148b194c5918` (HDF5 provenance), CPU serial,
seeds 1001–1020 paired between `auto` and `warn`. Each arm used a
40 × 40 × 25 µm domain, 5 µm grid, and six 60 s steps. The only within-pair
input change was `qssa.drift_envelope_policy`. The short, high-drift fixture
is for numerical path coverage, not an ecological comparison.

| Policy | Horizon reached | High-Péclet evaluations | Auto-dispatched source instances | Drift-corrected evaluations | Lyses | Receptor kills |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `auto` | 20/20 | 193,600 | 605 (15–40 per seed) | 193,600 | 160 | 4 |
| `warn` | 20/20 | 193,600 | 0 | 0 | 160 | 4 |

Every arm had HDF5 termination code 0 and termination time 360 s.
[`pairs.csv`](pairs.csv) preserves the per-run measurements. Equal kill
totals do not establish equivalence beyond this fixture.

Reproduce with a serial HDF5 build of the recorded engine SHA:

```sh
python/.venv311/bin/python experiments/cycle3_drift_canary.py \
  build-serial/gut_ibm "$HOME/cycle3-drift-canary"
```

This is CPU evidence only. The separate
[ADV-005 T4 device gate for PR #527](../da99550_gpu_device_gate/README.md)
records `gpu_fmm_parity` on the tested branch commit, not on main itself.
