# Multiscale post-merge empirical diagnostic ledger

Date: 2026-12-04.

This ledger is the validation handoff for the committed lightweight Layer-2/Layer-3 diagnostic harness. The harness executes the shipped dynamics at `bio_dt=60 s`; only observability is compressed into hourly samples. Horizon labels are simulated physical seconds, not rescaled time.

## Measured

### Run provenance

| seed | commit SHA recorded by binary | dt s | physical horizons s | raw JSON |
|---|---|---|---|---|
| 20261201 | 48046bd2005b870ca861042416e9d2e554201d46 | 60 | 86400/172800/259200 | experiments/multiscale_diagnostics/out/multiscale_diagnostics_seed20261201.json |
| 20261202 | 48046bd2005b870ca861042416e9d2e554201d46 | 60 | 86400/172800/259200 | experiments/multiscale_diagnostics/out/multiscale_diagnostics_seed20261202.json |

Raw JSON files are reproducible local artifacts under `experiments/multiscale_diagnostics/out/`; this markdown is the committed measured readout.

### Mechanism exercise and closure gates

| seed | arm | ledger reseeds in tracked window | tag-observed reseeded cells | BloomHalted events | biological deaths | audit records | closure failures | final ledger closed |
|---|---|---|---|---|---|---|---|---|
| 20261201 | layer2_bloom_factor_2_reference | 0 | 0 | 0 | 0 | 0 | 0 | true |
| 20261201 | layer2_bloom_factor_10_reference | 0 | 0 | 0 | 0 | 0 | 0 | true |
| 20261201 | layer2_bloom_factor_2_forced | 21 | 21 | 31 | 0 | 0 | 0 | true |
| 20261201 | layer2_bloom_factor_10_forced | 21 | 21 | 19 | 0 | 0 | 0 | true |
| 20261201 | layer2_live_crypt_probe | 136 | 110 | 0 | 13 | 3 | 0 | true |
| 20261201 | layer3_chain | 2 | 2 | n/a | 0 | n/a | 0 | true |
| 20261202 | layer2_bloom_factor_2_reference | 0 | 0 | 0 | 0 | 0 | 0 | true |
| 20261202 | layer2_bloom_factor_10_reference | 0 | 0 | 0 | 0 | 0 | 0 | true |
| 20261202 | layer2_bloom_factor_2_forced | 18 | 18 | 40 | 0 | 0 | 0 | true |
| 20261202 | layer2_bloom_factor_10_forced | 18 | 18 | 29 | 0 | 0 | 0 | true |
| 20261202 | layer2_live_crypt_probe | 82 | 77 | 0 | 28 | 3 | 0 | true |
| 20261202 | layer3_chain | 2 | 2 | n/a | 0 | n/a | 0 | true |

`tag-observed` is a direct pool-to-patch tag intersection. It can undercount cells that depart and reseed within the same 60 s step; the ledger count is the authoritative event count. The `reference` standalone arms intentionally retain the sparse initial-occupancy/weak-reattachment diagnostic parameterization; zero events there mean the mechanism was not exposed in that arm, not that the implementation is broken. The `forced` standalone arms increase initial occupancy, reattachment, and retention specifically to exercise BloomHalted and reseeding.

### Reseeding destinations

| seed | arm | type/destination class/status after step -> cells |
|---|---|---|
| 20261201 | layer2_bloom_factor_10_forced | exposed_distal/tabulated/active: 8; exposed_proximal/tabulated/active: 13 |
| 20261201 | layer2_live_crypt_probe | crypt/live/active: 17; crypt/tabulated/active: 47; exposed_distal/tabulated/active: 14; exposed_proximal/tabulated/active: 32 |
| 20261201 | layer3_chain | exposed_distal/tabulated/active: 2 |
| 20261202 | layer2_bloom_factor_10_forced | crypt/tabulated/active: 2; exposed_distal/tabulated/active: 9; exposed_proximal/tabulated/active: 7 |
| 20261202 | layer2_live_crypt_probe | crypt/live/active: 6; crypt/tabulated/active: 23; exposed_distal/tabulated/active: 37; exposed_proximal/tabulated/active: 11 |
| 20261202 | layer3_chain | exposed_distal/tabulated/active: 1; exposed_proximal/tabulated/active: 1 |

### BloomHalted versus Active guard behavior

| seed | arm | bloom_factor | BloomHalted events | first halt h | first measured count/baseline | rounded required ratio | max Active count/baseline | final Active/Bloom/Spatial patches | completed h | termination |
|---|---|---|---|---|---|---|---|---|---|---|
| 20261201 | 2_reference | 2 | 0 | n/a | n/a | n/a | 2 | 200/0/0 | 33.02 | population_stop |
| 20261201 | 10_reference | 10 | 0 | n/a | n/a | n/a | 2 | 200/0/0 | 33.02 | population_stop |
| 20261201 | 2_forced | 2 | 31 | 1.933 | 3.5 | 2 | 3.5 | 169/31/0 | 72 | horizon_reached |
| 20261201 | 10_forced | 10 | 19 | 6.467 | 13.7 | 10 | 14.9 | 181/19/0 | 72 | horizon_reached |
| 20261202 | 2_reference | 2 | 0 | n/a | n/a | n/a | 1.25 | 200/0/0 | 42.23 | population_stop |
| 20261202 | 10_reference | 10 | 0 | n/a | n/a | n/a | 1.25 | 200/0/0 | 42.23 | population_stop |
| 20261202 | 2_forced | 2 | 40 | 2.417 | 2.9 | 2 | 3.8 | 160/40/0 | 72 | horizon_reached |
| 20261202 | 10_forced | 10 | 29 | 6.4 | 13.7 | 10 | 18.6 | 171/29/0 | 72 | horizon_reached |

### Count-thresholded and patch-type occupancy at physical horizons

Columns `occ>=N` are exact direct patch-count fractions, not Poisson reconstructions. Type occupancy uses the `N>=1` occupied definition.

#### Seed 20261201: standalone Layer 2 forced-exposure arm, bloom_factor=10
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 0.3550 | 0.1800 | 0.0600 | 0.3333 | 0.4177 | 0.3113 | 197 | 3 | 0 |
| 48 | 0.5800 | 0.2900 | 0.1400 | 0.7333 | 0.6329 | 0.5189 | 186 | 14 | 0 |
| 72 | 0.8200 | 0.5100 | 0.2650 | 1.0000 | 0.8734 | 0.7547 | 181 | 19 | 0 |

#### Seed 20261201: Layer 3 cecum
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.4800 | 0.0650 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 0.9950 | 0.0950 | 0.0600 | 1.0000 | 0.9892 | 1.0000 | 200 | 0 | 0 |
| 72 | 0.9800 | 0.1300 | 0.0550 | 1.0000 | 0.9892 | 0.9677 | 200 | 0 | 0 |

#### Seed 20261201: Layer 3 transverse
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.6100 | 0.0900 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 1.0000 | 0.5700 | 0.0900 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 72 | 1.0000 | 0.5850 | 0.0850 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |

#### Seed 20261201: Layer 3 descending
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.3950 | 0.1300 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 1.0000 | 0.6100 | 0.1300 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 72 | 1.0000 | 0.7250 | 0.1300 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |

#### Seed 20261202: standalone Layer 2 forced-exposure arm, bloom_factor=10
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 0.4500 | 0.2400 | 0.0550 | 0.5833 | 0.4839 | 0.3735 | 195 | 5 | 0 |
| 48 | 0.8150 | 0.4500 | 0.2450 | 0.9167 | 0.8387 | 0.7590 | 187 | 13 | 0 |
| 72 | 0.9700 | 0.7900 | 0.4050 | 1.0000 | 1.0000 | 0.9277 | 171 | 29 | 0 |

#### Seed 20261202: Layer 3 cecum
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.2050 | 0.0600 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 0.9900 | 0.1350 | 0.0550 | 1.0000 | 0.9770 | 1.0000 | 200 | 0 | 0 |
| 72 | 0.9850 | 0.1000 | 0.0600 | 1.0000 | 0.9885 | 0.9798 | 200 | 0 | 0 |

#### Seed 20261202: Layer 3 transverse
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.1900 | 0.1050 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 1.0000 | 0.6600 | 0.1050 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 72 | 1.0000 | 0.9950 | 0.1050 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |

#### Seed 20261202: Layer 3 descending
| h | occ>=1 | occ>=10 | occ>=50 | crypt occ | proximal occ | distal occ | Active patches | BloomHalted | SpatialHalted |
|---|---|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 0.5000 | 0.0850 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 48 | 1.0000 | 0.4800 | 0.0850 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |
| 72 | 1.0000 | 0.4650 | 0.0850 | 1.0000 | 1.0000 | 1.0000 | 200 | 0 | 0 |

### Crypt/live-patch drift and 24–72 h occupancy saturation

The saturation metric compares mean exact occupancy in the physically labelled 24–48 h window against the 48–72 h window. The Layer-3 arm disables the one-time luminal purge so this is an unperturbed baseline saturation measurement. `within 5%` is a diagnostic stability criterion, not a biological correctness criterion.

| seed | scope | measure | 24 h | 48 h | 72 h | drift/saturation |
|---|---|---|---|---|---|---|
| 20261201 | layer2 | crypt | 0.3333 | 0.7333 | 1.0000 | +0.2667 |
| 20261201 | layer2 | exposed_proximal | 0.4177 | 0.6329 | 0.8734 | +0.2405 |
| 20261201 | layer2 | exposed_distal | 0.3113 | 0.5189 | 0.7547 | +0.2358 |
| 20261201 | live crypt audit | live-vs-shadow rel diff | n/a | n/a | n/a | final 1; max 3 over 2 h |
| 20261201 | layer2 saturation | occ>=1 | 0.355 | 0.58 | 0.82 | rel48-72vs24-48 +0.519 |
| 20261201 | layer2 saturation | occ>=10 | 0.18 | 0.29 | 0.51 | rel48-72vs24-48 +0.758 |
| 20261201 | layer2 saturation | occ>=50 | 0.06 | 0.14 | 0.265 | rel48-72vs24-48 +0.987 |
| 20261201 | layer3 cecum saturation | occ>=1 | 1 | 0.995 | 0.98 | rel48-72vs24-48 -0.003 |
| 20261201 | layer3 cecum saturation | occ>=10 | 0.48 | 0.095 | 0.13 | rel48-72vs24-48 -0.261 |
| 20261201 | layer3 cecum saturation | occ>=50 | 0.065 | 0.06 | 0.055 | rel48-72vs24-48 -0.140 |
| 20261201 | layer3 transverse saturation | occ>=1 | 1 | 1 | 1 | rel48-72vs24-48 +0.000 |
| 20261201 | layer3 transverse saturation | occ>=10 | 0.61 | 0.57 | 0.585 | rel48-72vs24-48 -0.065 |
| 20261201 | layer3 transverse saturation | occ>=50 | 0.09 | 0.09 | 0.085 | rel48-72vs24-48 +0.002 |
| 20261201 | layer3 descending saturation | occ>=1 | 1 | 1 | 1 | rel48-72vs24-48 +0.000 |
| 20261201 | layer3 descending saturation | occ>=10 | 0.395 | 0.61 | 0.725 | rel48-72vs24-48 +0.119 |
| 20261201 | layer3 descending saturation | occ>=50 | 0.13 | 0.13 | 0.13 | rel48-72vs24-48 +0.003 |
| 20261202 | layer2 | crypt | 0.5833 | 0.9167 | 1.0000 | +0.0833 |
| 20261202 | layer2 | exposed_proximal | 0.4839 | 0.8387 | 1.0000 | +0.1613 |
| 20261202 | layer2 | exposed_distal | 0.3735 | 0.7590 | 0.9277 | +0.1687 |
| 20261202 | live crypt audit | live-vs-shadow rel diff | n/a | n/a | n/a | final 0; max 1 over 2 h |
| 20261202 | layer2 saturation | occ>=1 | 0.45 | 0.815 | 0.97 | rel48-72vs24-48 +0.452 |
| 20261202 | layer2 saturation | occ>=10 | 0.24 | 0.45 | 0.79 | rel48-72vs24-48 +0.922 |
| 20261202 | layer2 saturation | occ>=50 | 0.055 | 0.245 | 0.405 | rel48-72vs24-48 +0.957 |
| 20261202 | layer3 cecum saturation | occ>=1 | 1 | 0.99 | 0.985 | rel48-72vs24-48 -0.005 |
| 20261202 | layer3 cecum saturation | occ>=10 | 0.205 | 0.135 | 0.1 | rel48-72vs24-48 -0.239 |
| 20261202 | layer3 cecum saturation | occ>=50 | 0.06 | 0.055 | 0.06 | rel48-72vs24-48 -0.063 |
| 20261202 | layer3 transverse saturation | occ>=1 | 1 | 1 | 1 | rel48-72vs24-48 +0.000 |
| 20261202 | layer3 transverse saturation | occ>=10 | 0.19 | 0.66 | 0.995 | rel48-72vs24-48 -0.083 |
| 20261202 | layer3 transverse saturation | occ>=50 | 0.105 | 0.105 | 0.105 | rel48-72vs24-48 -0.004 |
| 20261202 | layer3 descending saturation | occ>=1 | 1 | 1 | 1 | rel48-72vs24-48 +0.000 |
| 20261202 | layer3 descending saturation | occ>=10 | 0.5 | 0.48 | 0.465 | rel48-72vs24-48 -0.015 |
| 20261202 | layer3 descending saturation | occ>=50 | 0.085 | 0.085 | 0.085 | rel48-72vs24-48 +0.005 |

Measured saturation readout: forced standalone Layer-2 occupancy is still rising rather than saturated (relative window changes +0.452 to +0.987). In Layer 3, occ>=1 is approximately stable (relative window changes -0.005 to +0.000); occ>=10 is mixed or unsettled (relative window changes -0.261 to +0.119); occ>=50 is mixed or unsettled (relative window changes -0.140 to +0.005).

### Layer-3 luminal chemistry, growth, and stock partitioning

`stool cells/g` is the continuous viable-export rate divided by configured stool mass; it is not yet a CFU-plating observation operator. Carbon and acetate are the luminal scalars in the shipped chain implementation, with their existing units and molar-basis caveats.

| seed | h | region | luminal cells | lineages | mean mu /s | carbon mol/m3 | acetate mol/m3 |
|---|---|---|---|---|---|---|---|
| 20261201 | 24 | cecum | 7.731e+08 | 198 | 1.469e-04 | 0.005715 | 0.002285 |
| 20261201 | 24 | transverse | 8.635e+08 | 315 | 1.349e-04 | 0.004795 | 0.003056 |
| 20261201 | 24 | descending | 8.835e+08 | 512 | 1.167e-04 | 0.003664 | 0.003345 |
| 20261201 | 48 | cecum | 2.551e+09 | 201 | 2.315e-05 | 4.596e-04 | 0.00754 |
| 20261201 | 48 | transverse | 1.726e+09 | 321 | 2.462e-06 | 4.517e-05 | 0.007947 |
| 20261201 | 48 | descending | 2.029e+09 | 521 | 1.471e-07 | 2.676e-06 | 0.007883 |
| 20261201 | 72 | cecum | 2.551e+09 | 201 | 2.315e-05 | 4.596e-04 | 0.00754 |
| 20261201 | 72 | transverse | 1.691e+09 | 321 | 2.513e-06 | 4.611e-05 | 0.007954 |
| 20261201 | 72 | descending | 1.929e+09 | 521 | 1.579e-07 | 2.873e-06 | 0.007986 |
| 20261202 | 24 | cecum | 7.723e+08 | 160 | 1.469e-04 | 0.005717 | 0.002283 |
| 20261202 | 24 | transverse | 8.632e+08 | 335 | 1.349e-04 | 0.004796 | 0.003055 |
| 20261202 | 24 | descending | 8.834e+08 | 470 | 1.167e-04 | 0.003665 | 0.003345 |
| 20261202 | 48 | cecum | 2.551e+09 | 161 | 2.315e-05 | 4.596e-04 | 0.00754 |
| 20261202 | 48 | transverse | 1.726e+09 | 341 | 2.462e-06 | 4.517e-05 | 0.007947 |
| 20261202 | 48 | descending | 2.029e+09 | 481 | 1.471e-07 | 2.676e-06 | 0.007883 |
| 20261202 | 72 | cecum | 2.551e+09 | 161 | 2.315e-05 | 4.596e-04 | 0.00754 |
| 20261202 | 72 | transverse | 1.691e+09 | 341 | 2.513e-06 | 4.611e-05 | 0.007954 |
| 20261202 | 72 | descending | 1.929e+09 | 481 | 1.579e-07 | 2.873e-06 | 0.007986 |

Final stock partition and continuous stool export:

| seed | mucosal patch cells | mucosal pool cells | luminal cells | total stocks | stool cells/g |
|---|---|---|---|---|---|
| 20261201 | 1.873e+04 | 1.038e+05 | 6.172e+09 | 6.172e+09 | 2.214e+07 |
| 20261202 | 1.919e+04 | 9.424e+04 | 6.172e+09 | 6.172e+09 | 2.214e+07 |

### Ledger closure and death accounting

| seed | arm | stock residual | death split residual | biological/mucosal deaths | SOS lysis | toxin kills | prophage lytic |
|---|---|---|---|---|---|---|---|
| 20261201 | layer2_bloom_factor_2_reference | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261201 | layer2_bloom_factor_10_reference | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261201 | layer2_bloom_factor_2_forced | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261201 | layer2_bloom_factor_10_forced | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261201 | layer2_live_crypt_probe | 0 | 0 | 13 | 13 | 0 | 0 |
| 20261201 | layer3_chain | 2.670e-05 | n/a | 0 | n/a | n/a | n/a |
| 20261202 | layer2_bloom_factor_2_reference | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261202 | layer2_bloom_factor_10_reference | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261202 | layer2_bloom_factor_2_forced | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261202 | layer2_bloom_factor_10_forced | 0 | 0 | 0 | 0 | 0 | 0 |
| 20261202 | layer2_live_crypt_probe | 0 | 0 | 28 | 28 | 0 | 0 |
| 20261202 | layer3_chain | -5.341e-05 | n/a | 0 | n/a | n/a | n/a |

## Inferred, not independently measured

- The paired forced bloom_factor=2 and bloom_factor=10 arms share the same seed and therefore measure guard sensitivity before their first halt; after the first halt their RNG trajectories are legitimately divergent.
- A positive tag-observed reseed count and ledger closure in these arms support the narrow post-#487/#489/#491 mechanism-operation conclusion, but they do not validate host transit, stool mass, or mixed luminal washout as biology.
- Occupancy stability over 24–72 h is measured only for the declared lightweight diagnostic parameterization and 200-patch-per-region resolution; it is not a campaign-scale claim.

## Hypotheses / unresolved

- Whether the Layer-3 occ>=1 near-saturation and low occ>=50 plateau are physically desirable, or artifacts of the current reseeding/loss balance, remains open; standalone Layer-2 did not reach a plateau in this 72 h diagnostic.
- Whether host-transit, stool-mass, or mixed luminal washout changes are justified depends on the measured occupancy, stock-partition, luminal-chemistry, and closure evidence above, not on the prior short diagnostics alone. The carbon/acetate rows are measurements of the shipped scalar implementation and do not by themselves resolve the C6-vs-C1 molar-basis question.
- No AWS Batch campaign is authorized by this ledger.

## Zero-exposure and invalidating measurements

Zero-exposure measurements are diagnostic exposure limitations, not proof that the implementation is broken:

- seed 20261201 layer2_bloom_factor_2_reference: reseeds=0, BloomHalted events=0, termination=population_stop after 33.02 h
- seed 20261201 layer2_bloom_factor_10_reference: reseeds=0, BloomHalted events=0, termination=population_stop after 33.02 h
- seed 20261202 layer2_bloom_factor_2_reference: reseeds=0, BloomHalted events=0, termination=population_stop after 42.23 h
- seed 20261202 layer2_bloom_factor_10_reference: reseeds=0, BloomHalted events=0, termination=population_stop after 42.23 h

Invalidating measurements:

- None in these runs: every forced/live/chain mechanism gate had nonzero events where exercised, and every final population/death ledger closed.
