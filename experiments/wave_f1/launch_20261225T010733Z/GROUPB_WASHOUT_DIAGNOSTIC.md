# Group B washout diagnostic — `WASHED_OUT_LOW_FE_HIGH_D`

All 60 low-Fe Group B sensitivity arms in `F1a_groupb_part2` terminated before the 24 h horizon with `termination_cause=population_stop` (7.4875–14.125 h). These were normal Batch exits with valid provenance and conservation, not Spot or missing-output failures. In every producer/null pair sharing a seed, both treatments reached the same termination step; that measured pairing is consistent with environmental washout rather than a colicin-specific effect.

## Exact resolved regime values

Resolved config example: `f1a_groupb_colia_colia_producer_s20270401` (the same regime values apply across the 60 low-Fe arms):

| Quantity | Exact value | Converted |
|---|---:|---:|
| `iron.initial_conc` / `iron.boundary_conc` | `1e-07 mol/m^3` | `100 pM Fe` |
| `culture.dilution_rate` | `1.1111111111111112e-04 s^-1` | `D = 0.4 h^-1` |
| `km_iron_primary` (`K_Fe`, effective resolved default) | `1e-05 mol/m^3` | `10 nM Fe` |
| `km_iron_iroN` / `km_iron_iutA` / `km_iron_fiu` | `5e-05` / `1e-04` / `2e-04 mol/m^3` | `50` / `100` / `200 nM Fe` |
| `initial_strains[].mu_max` | `5.5e-04 s^-1` | `1.98 h^-1` |

The resolved configuration enables multi-receptor iron uptake. With default unit receptor expression and ligand affinities, its normalized iron factor at `100 pM` is

```text
monod_iron = (1/4) * [
  1e-7/(1e-5+1e-7) + 1e-7/(5e-5+1e-7)
  + 1e-7/(1e-4+1e-7) + 1e-7/(2e-4+1e-7)
]
           = 0.0033489373017450913
mu(Fe) = mu_max * monod_iron
       = 0.006630895857455281 h^-1
       < D = 0.4 h^-1
```

Thus dilution exceeds iron-limited growth by about `60.3x` before any additional carbon/B12 limitation (`monod_b12 <= 1`). Even using the most favorable FepA-only primary Monod approximation,

```text
mu_primary_upper_bound = mu_max * Fe/(K_Fe + Fe)
                       = 0.0196039603960396 h^-1
                       < D = 0.4 h^-1
```

so the high-dilution/low-Fe regime is non-viable by a factor of about `20.4x` even under that generous approximation. The population-stop outcomes are therefore classified as `WASHED_OUT_LOW_FE_HIGH_D` and excluded from the validated 340-arm inferential readout, with full per-arm evidence in `GROUPB_POPULATION_STOP_REPORT_20261225.json`.
