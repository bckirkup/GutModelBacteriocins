# ADV-023 dynamic oxygen preset audit

## Live `tissue_robin_healthy` boundary

- Engine constants: `D=2.1e-09 m^2/s`, `vbf_sink=0.1 /s`, `k=1.2e-06 m/s`, `C_tissue=0.055 mol/m^3`.
- First-order attenuation length: `144.9 um`.
- At 200 um in the planar 500-um mucus profile: `0.822 mmHg`.
- At 500 um: `0.204 mmHg`.
- Canonical 100-um patch mean: `4.427 mmHg`.
- Verdict: **PASS** against `<1 mmHg` at 200/500 um plus a 1-15 mmHg crypt-adjacent patch mean.
- Scope caveat: The shipped Layer-1 patch depth is 100 um; 200-500 um is a boundary-consistent mucus-scale extrapolation using the same planar first-order sink model.
