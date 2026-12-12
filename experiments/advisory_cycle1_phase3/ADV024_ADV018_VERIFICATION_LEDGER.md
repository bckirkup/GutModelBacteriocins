# ADV-024 / ADV-018 Layer-3 Verification Ledger

> Reconciliation note: this file preserves the pre-reconciliation PR #532 implementation record. Its adjacent-twofold sensitivity criterion is transparently labeled below, but it is not the canonical post-merge acceptance ledger. Use `PHASE3_LOCKED_VERIFICATION_LEDGER.md` for the reconciled implementation and the full paired-seed `0.25x-4x` mucosal-occupancy sweep.

Scope: 72 h C++ `gut_ibm` runs, five seeds per arm (`20261211`–`20261215`), lightweight aggregate ledger only (raw CSV/provenance remain ignored under `out/`). Measurements were run on the branch diff applied to base `6808235` with the serial non-MPI build. Host sweeps apply explicit named presets, so restoring the unpresetted mucosal-area default does not alter these records; rat arms were rerun after the final rat accessibility correction. After the exact-host-tuple SCFA-cohort refactor, deterministic one-seed rat and murine spot checks reproduced the recorded occupancies and stool CFU/g exactly.

## Murine proximal persistence (ADV-024)

| criterion | result |
|---|---|
| 5/5 ledgers closed | `True` |
| `occ_cecum > 0.1%` all seeds | `True` |
| `occ_cecum >= occ_descending` all seeds | `True` |
| any host-scale warning | `False` |

| seed | cecum occ % | descending occ % |
|---:|---:|---:|
| 20261211 | 19.3600 | 0.1700 |
| 20261212 | 17.6300 | 0.1000 |
| 20261213 | 13.1300 | 0.1400 |
| 20261214 | 16.7900 | 0.1100 |
| 20261215 | 14.7000 | 0.1100 |

## `scalar_mix_h` decoupling sweep

Criterion interpretation: the `<=2x sensitivity shift` check is the maximum response to an adjacent twofold mixing perturbation (`1x -> 2x` or `2x -> 4x`). This local sensitivity criterion is distinct from the total nutrient-supply dynamic range: scalar mixing is a real carbon/acetate transport perturbation, and the existing Layer-3 unit test intentionally requires a graded carbon/stool response. The full `0.25x-4x` max/min fold range is retained as context, not hidden or treated as the pass criterion.

### `human_mri`

fold-range across positive mixing arms: occupancy `5.4481`, stool CFU/g `5.6229`; adjacent-2x sensitivity: occupancy `1.7346` (<=2x `True`), stool CFU/g `1.4816` (<=2x `True`); ledgers `True`

| mix scale | median cecum % | median transverse % | median descending % | median stool CFU/g | ledgers |
|---:|---:|---:|---:|---:|---|
| 0.0 | 0.3400 | 0.6100 | 0.8100 | 1.496e+06 | `True` |
| 0.25 | 0.5600 | 1.6600 | 1.5600 | 4.131e+06 | `True` |
| 1.0 | 0.3400 | 0.6100 | 0.8100 | 1.496e+06 | `True` |
| 2.0 | 0.1800 | 0.5000 | 0.4600 | 1.010e+06 | `True` |
| 4.0 | 0.0800 | 0.3800 | 0.3500 | 7.346e+05 | `True` |

### `murine_consistent`

fold-range across positive mixing arms: occupancy `1.1855`, stool CFU/g `5.7009`; adjacent-2x sensitivity: occupancy `1.0358` (<=2x `True`), stool CFU/g `1.5325` (<=2x `True`); ledgers `True`

| mix scale | median cecum % | median transverse % | median descending % | median stool CFU/g | ledgers |
|---:|---:|---:|---:|---:|---|
| 0.0 | 16.7900 | 1.6500 | 0.1100 | 2.175e+06 | `True` |
| 0.25 | 16.8600 | 3.6000 | 0.3000 | 5.746e+06 | `True` |
| 1.0 | 16.7900 | 1.6500 | 0.1100 | 2.175e+06 | `True` |
| 2.0 | 16.6500 | 1.1700 | 0.0900 | 1.419e+06 | `True` |
| 4.0 | 16.4900 | 0.9700 | 0.0500 | 1.008e+06 | `True` |

## Human geometry and mucin diffusivity (ADV-018)

- `human_mri` gross mucosal areas: `0.087 / 0.098 / 0.115 m^2` (`29.1 / 32.7 / 38.3%`), total `0.300 m^2`.
- Layer-2/3 molecular-weight free diffusivity (`D_free = 4e-11 * (50 kDa / MW)^(1/3) m^2/s`): ColE1 `3.829e-11` (57 kDa), ColM `4.769e-11` (29.5 kDa), MccV `7.111e-11` (8.9 kDa).
- Capped pI-charge retardation: asymptotic cationic/anionic ratio `2.997x` (~3x target); explicit per-plasmid overrides remain authoritative. These graded bounds are enforced in `test_mucin_mw_charge_diffusivity`.

## Rat host preset scale comparison (P3-5 / ADV-013)

| scale pool exit | 5/5 ledgers | mean occupancy in 0.1%-15% | all regional occupancy in 0.1%-15% | warning | hydraulic/stool | median mean occ % | median C/T/D occ % | median stool CFU/g |
|---|---|---|---|---|---:|---:|---|---:|
| `true` | `True` | `True` | `True` | `False` | 0.5600 | 0.353 | 0.180/0.310/0.470 | 2.700e+05 |
| `false` | `True` | `True` | `False` | `False` | 0.5600 | 0.297 | 0.070/0.380/0.460 | 2.591e+05 |

Rat scale-exit stool readout: true/false median CFU/g ratio `1.042` (`2.700e+05` vs `2.591e+05`), so the area-fraction scaling arm does not produce a stool CFU/g overshoot in this comparison.
