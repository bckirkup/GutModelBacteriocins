# ADV-023 coupling audit

## Locked `tissue_robin_healthy` oxygen boundary

- First-order attenuation length: `1449 um` from `sqrt(D/k)` with `D=2.1e-9 m^2/s`, `k=1e-3/s`.
- At 200 um in the conservative planar 500-um mucus profile: `28.89 mmHg`.
- At 500 um: `28.28 mmHg`.
- Verdict: **FAIL**; locked constants do not establish `<1 mmHg` beyond 200-500 um before any additional cellular respiration.
- Independent ADV-012 patch-scale measurements under the same preset reported mean oxygen `0.05463-0.05470 mol/m^3` (`41.7 mmHg`).
- Scope caveat: shipped Layer-1 patch depth is 100 um; depths beyond that are a boundary-consistent mucus-scale extrapolation, not a native patch output.

## PRO-04 propionate/SCFA to RecA coupling

- Layer-3 regional background SCFA is already `125/100/80 mM` (cecum/transverse/descending) and enters luminal weak-acid growth inhibition.
- No implemented path couples those SCFA values to `FixProphage` induction hazard.
- PRO-04 is a total recovered phage-DNA fold-change endpoint (`2.13x` in vitro, `11x` in vivo), not a direct propionate-to-RecA microscopic hazard multiplier.
- Decision: do not lock direct coupling; treat it as an exploratory sensitivity requiring a new explicit mechanism parameter and paired null validation.
