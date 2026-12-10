# Receptor Ligand Parameterization

This document grounds the competitive-binding parameters used by
`FixReceptor` in gut biochemistry. It summarizes the literature review that
motivated the Spec 6 nutrient-cycle rework and records the values adopted in
the model, along with the key unknowns left for future work.

## Competitive-binding model

All concentration fields and all Kd values in this document are expressed as
genuine `mol/m³`. The conversion is `1 µM = 1e-3 mol/m³` and
`1 nM = 1e-6 mol/m³`; numerical molar values must not be copied directly into
the chemical-field or receptor configuration.

Colicin kill probability at each receptor follows competitive Michaelis–Menten
binding between the toxin and the receptor's native ligand:

```
apparent_Kd = kd_tox × (1 + [ligand] / kd_ligand)
occupancy   = receptor_expr × [tox] / (apparent_Kd + [tox])
P(kill)     = 1 − exp(−kill_rate × occupancy × immunity_eff × dt)
```

Implemented in `FixReceptor::toxin_occupancy` (`src/fixes/fix_receptor.cpp`).

## 1. BtuB — corrinoids vs the colicin E family

The gut contains ~1309 ng/g total corrinoids (Allen & Stabler 2008), but true
cobalamin is only ~1.4% of the pool. The dominant species are non-cobalamin
analogs ([2-methyladenine]cobamide 60.6%, [p-cresol]cobamide 16.3%,
pseudo-B12 12.5%). Converting to molarity (mean cobamide MW ~1350 Da):

- Total corrinoids: ≈ **1 µM** (`1e-3 mol/m³`)
- True cobalamin only: ≈ 14 nM
- Dominant analog: ≈ 590 nM

Because BtuB is both the corrinoid importer and the colicin-E receptor, ambient
corrinoid competitively protects cells from colicin E. Functional competition
is confirmed: 5 µM B12 preincubation blocks ColE1 killing (Masi et al. 2007).

| Parameter | Model value | Basis |
|-----------|-------------|-------|
| `[B12]` field | **`1e-3 mol/m³` (1 µM)** | Model proxy for total corrinoids, not true Cbl alone; the free, receptor-accessible fraction is unknown |
| `kd_b12_btuB` / `kd_corrinoid_btuB` | `1e-6 mol/m³` (1 nM) | Sub-nM transport affinity supported; **key unknown** for the dominant analog |
| `kd_colicinE_btuB` | `5e-7 mol/m³` (0.5 nM) | Kurisu et al. (2003), Results: ColE3 receptor-binding domain (R135) binds BtuB with Kd 0.9 ± 0.2 nM; a proxy, not a full-length ColE1 or family-wide measurement |

**Consequence.** At `[corrinoid]` = 1 µM and `kd_ligand` = 1 nM the competitive
factor is `1 + 1e-3/1e-6 = 1001`, so `apparent_Kd = 5.005e-4 mol/m³ ≈ 0.50 µM`.
Relative to zero competing ligand, Colicin E apparent Kd shifts
`1001×` (`500.5×` relative to a `1 nM` corrinoid field where competitive factor = 2).
This is the single most consequential downstream effect of the nutrient rework.

**Key unknown / future sweep.** BtuB affinity for the dominant analog
([2-MeAde]cobamide) is unmeasured; if it binds 10×/100× weaker, the competitive
factor falls to ~101×/~11×. A sweep over
`kd_corrinoid_btuB ∈ {1e-6, 1e-5, 1e-4, 1e-3}` mol/m³ at `[corrinoid]` = 1 µM is
recommended future work (out of scope for the Spec 6 PR).

## 2. FepA — siderophores vs colicin B/D

The model now represents ferric enterobactin explicitly rather than using bulk
free iron as a proxy. FepA competition therefore reads the
`ferric_enterobactin` field. Free iron remains a metabolic substrate but is not
the FepA ligand.

Live-cell FepA–ferric-enterobactin adsorption Kd is ~0.2 nM (Klebba 2003);
colicins B/D share FeEnt binding determinants at extracellular loop 5 (true
competitive inhibition). Under iron limitation the Fur regulon is induced 35–56×
(cirA 56×, fepA 35×, fiu 39×), though those figures come from antimicrobial-
peptide stress rather than pure iron chelation.

The explicit FeEnt field does not imply meaningful competition around an
isolated cell. In a maintained-background single-cell assay with diffusion,
local source-cell FeEnt immediately after the reaction update was
`1e-11 mol/m³` at `1e-4 mol/m³` iron and `6e-15 mol/m³` at `1e-8 mol/m³` iron.
The earlier `8e-16 mol/m³` result was the post-diffusion field average.

The corrected chemistry was measured with 1, 4, 16, and 64 agents co-located
in one grid cell while maintaining the local apo background:

| Iron condition | N=1 | N=4 | N=16 | N=64 |
|---|---:|---:|---:|---:|
| `1e-4 mol/m³`, apo `4e-9 mol/m³` | `5e-12` | `1e-12` | `3e-13` | `7e-14` |
| `1e-8 mol/m³`, apo `3e-8 mol/m³` | `1e-15` | `3e-16` | `8e-17` | `2e-17` |

Values are reaction-stage FeEnt in `mol/m³`. Chelation is solution-phase and
is applied in every cell containing apo-enterobactin and iron, while
secretion and FepA reimport remain biomass-weighted and restricted to
occupied cells. Consequently, co-location increases the aggregate FepA sink
without increasing the chelation term, and local FeEnt decreases with
occupancy. Diffusive escape further suppresses it. In the EARI/VADI run, the
final saved domain-wide FeEnt field had mean `6.37e-8 mol/m³` and maximum
`1.07e-7 mol/m³`, giving mean and maximum FepA competition factors of
approximately `1.064` and `1.107` relative to `kd_enterobactin =
1e-6 mol/m³`. Thus the model has a modest, spatially flat background
competition effect, but local co-location-driven competition remains
unreachable: increasing occupancy reduces rather than increases source-cell
FeEnt.

This contrasts with colicin dose: lysing producers release bacteriocin without
also removing it, so toxin dose does increase with co-located producers and
the microcolony threshold from #213 is a genuine density effect. FeEnt
competition instead acts as a global parameter shift rather than a spatial
mechanism.

| Parameter | Model value | Basis |
|-----------|-------------|-------|
| `kd_enterobactin` | **`1e-6 mol/m³` (1 nM)** | Live-cell Kd ~0.2 nM; 1 nM is conservative (was 10 nM) |
| `kd_colicinB_fepA` | `2e-6 mol/m³` (2 nM) | No data; same order as colicin E at BtuB |
| `fur.upregulation_max` | **10.0** | Conservative vs measured 35–56×; was 4.0 |

## 3. CirA — linearized enterobactin vs colicin Ia / microcin V

No quantitative Kd data for CirA were found; current estimates are retained.
`cirA_linearized_fraction` (default 0.3) remains a tunable approximation of the
esterase-linearized enterobactin fraction. Note the natural "Trojan horse"
salmochelin–microcin H47 conjugate (Cherrak 2024) that the per-receptor toxin
field system could capture if IroN-targeted microcins are added to the plasmid
library. CirA's linearized-enterobactin ligand is derived from ferric
enterobactin, not the apo pool.

## 4. FhuA — ambient ferrichrome

FhuA competition reads the optional `ferrichrome` ambient field. Since
*E. coli* does not synthesize ferrichrome and no defensible gut concentration is
available, this field is disabled and zero by default. Users may provide
`ferrichrome.initial_conc` and `ferrichrome.boundary_conc` when modeling an
exogenous ferrichrome source.

## 5. Key unknowns and future experimental targets

| Unknown | Impact | How to resolve |
|---------|--------|----------------|
| BtuB Kd for [2-MeAde]cobamide | Determines colicin E effectiveness (1000× range) | ITC/SPR: purified BtuB + gut corrinoid analogs |
| FepA Kd for colicin B | Colicin B effectiveness | SPR: FepA + ColB |
| CirA Kd for colicin Ia | Colicin Ia effectiveness | SPR: CirA + ColIa |
| Gut free-iron concentration | Competitive binding baseline | ICP-MS on mucosal samples |
| Corrinoid spatial gradient | Position-dependent protection | LC-MS on fractionated gut samples |

## References

- Allen & Stabler 2008. Am J Clin Nutr 87:1324–1335.
- Kurisu et al. 2003. Nat Struct Biol 10:948–954. [doi:10.1038/nsb997](https://doi.org/10.1038/nsb997).
- Masi et al. 2007. J Bacteriol 189:2667–2676. [doi:10.1128/JB.01448-06](https://doi.org/10.1128/JB.01448-06), [PMID:17277071](https://pubmed.ncbi.nlm.nih.gov/17277071/) (Results and Table 2: B12 competition with ColE1 at BtuB).
- Mok et al. 2025. Laboratory evolution of E. coli with pseudocobalamin.
- Klebba 2003. Front Biosci 8:s1422–36.
- Thulasiraman et al. 1998. J Bacteriol 180:6689–96.
- Cherrak et al. 2024. Nat Microbiol. doi:10.1038/s41564-024-01684-1.
- Xiao et al. 2017. Annu Rev Nutr 37:103–130.
- Degnan et al. 2014. Cell Metab 20:769–778.
