# Prophage/biocontainment bounded local diagnostic ledger

Scope: tiny-domain serial diagnostics at one seed: 30-minute factorial smoke rows plus 6-hour stress-hazard probes. These are integration and provenance checks, not ecological outcome evidence, not a canary, and not AWS Batch authorization.

Campaign gate remains: geometry/seed validation, local smoke, then >=20 seeds at one factorial cell; stop after that canary for user review.

## Structural gate status

- `phage_immune_control` is a producer-side phenocopy of cryptic superinfection immunity because no independent non-prophage phage-immunity agent bit exists; the focal sensitive strain always starts susceptible.
- Majeed ColE2/ColE7 reciprocal induction is blocked structurally: ColE7 is absent from the plasmid library. ColE2 nuclease cross-induction is measurable, but no ColE7 reciprocity claim is made.
- Orthogonal containment is metadata-only (`orthogonal_kill_switch_required` on phage-immune ColE2 arms); the engine has no dynamic kill switch.
- Henrot 2026 remains unreviewed observational context and is not used as a hard falsification gate.

## Local diagnostic rows

Summary scope-metadata violations: none

| arm | rc | termination | inductions | community /bact/d | inducible /bact/d | stress meas/target | false-zero | scope conj/trans |
|---|---:|---|---:|---:|---:|---:|---|---|
| human_commensal_vivo_1pM_inducible_lysogen_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| human_commensal_vivo_1pM_inducible_lysogen_cole2_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| human_commensal_vivo_1pM_inducible_lysogen_cole2_kill_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_cole2_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_cole2_kill_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_cole1_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_cole1_kill_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_colia_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_colia_kill_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_colb_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_inducible_lysogen_colb_kill_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_cryptic_only_cole2_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_phage_immune_control_cole2_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| murine_monoxenic_vivo_1uM_susceptible_cole2_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| xind_murine_vitro_1uM_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| xind_murine_vitro_1uM_cole2_s20261211 | 0 | horizon_reached | 6.0 | 7.17607973421927 | 14.794520547945206 |  | False | 0.0/unmodeled |
| xind_murine_vitro_1uM_cole2_kill_null_s20261211 | 0 | horizon_reached | 8.0 | 9.536423841059603 | 23.27272727272727 |  | False | 0.0/unmodeled |
| xind_murine_vivo_1uM_null_s20261211 | 0 | horizon_reached | 0.0 | 0.0 | 0.0 |  | False | 0.0/unmodeled |
| xind_murine_vivo_1uM_cole2_s20261211 | 0 | horizon_reached | 6.0 | 6.723735408560311 | 15.346358792184724 |  | False | 0.0/unmodeled |
| xind_murine_vivo_1uM_cole2_kill_null_s20261211 | 0 | horizon_reached | 7.0 | 8.05111821086262 | 18.227848101265824 |  | False | 0.0/unmodeled |
| stress_depaepe_mouse_low_s20261211 | 0 | horizon_reached | 36.0 | 0.14638898693963998 | 0.14638898693963998 | 0.9966570461576795 | False | 0.0/unmodeled |
| stress_depaepe_mouse_high_s20261211 | 0 | horizon_reached | 81.0 | 0.3372189841798501 | 0.3372189841798501 | 0.8790534914598194 | False | 0.0/unmodeled |
| stress_mitc_exvivo_low_s20261211 | 0 | horizon_reached | 891.0 | 8.66228277454462 | 8.66228277454462 | 0.9733776940112167 | False | 0.0/unmodeled |
| stress_mitc_exvivo_high_s20261211 | 0 | horizon_reached | 983.0 | 16.304452993618835 | 16.304452993618835 | 0.9828590973198083 | False | 0.0/unmodeled |

## DNase cross-induction mechanism probes

Kill-null here zeroes receptor mortality and bacteriocin SOS cross-induction but deliberately retains nuclease exposure in the Spec 14 prophage DNA-damage Hill term; it is a sublethal-damage probe, not a prophage-damage-negative control.

- vitro: ColE2-null Δinductions=6, Δinducible rate=14.8/bact/day; ColE2-kill-null Δinductions=-2, Δinducible rate=-8.48/bact/day (single-seed forced-release mechanism probe).
- vivo: ColE2-null Δinductions=6, Δinducible rate=15.3/bact/day; ColE2-kill-null Δinductions=-1, Δinducible rate=-2.88/bact/day (single-seed forced-release mechanism probe).

## Interpretation boundaries

- Zero factorial induction rows are expected at the 30-minute smoke horizon for low spontaneous hazards; they are not active-outbreak evidence. The positive stress rows are the active-outbreak false-zero regression readout.
- Lopez 2025 is a human community contextual baseline only, not a ceiling on acute SOS or monoxenic mouse arms.
- De Paepe 2016 and Frazao 2022 are regime-specific hazard sensitivity bounds; the stress probes are effective acute-SOS hazards, not ecological parameter claims.
- Hu 2023 is reported only as a recovered-phage-DNA abundance multiplier (2.13x vitro / 11x vivo), not as a direct hazard multiplier.
- Conventional-SPF and streptomycin-SPF niche-expansion templates are separate `host_regime_class`/`mouse_niche_regime` values and are never merged with germ-free/dixenic mechanistic rows.
