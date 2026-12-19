# Advisory assay forward operators — audit and modular design

Date: 2026-12-05. Scope: ADV-009, ADV-010, and ADV-014 observation operators only. This is a Python post-processing architecture, not a C++ physics-loop change and not an empirical calibration campaign.

**Update 2026-12-19:** Track A PR-A4a extended this layer with dual-zone/crypt-lattice microscopy presets (`DUNCAN_2021_150UM_CONFIG`, `MONDRAGON_2022_75UM_CONFIG`), finite outer/inner intensity ratios, 2D Moran's I, and `forward_ops.lean_snapshot`, whose packed record schema matches the C++ Layer-2 microscopy HDF5 writer. Those additions are operator/schema infrastructure, not calibrated microscope or probe noise models; current validation boundaries are in [`MULTISCALE_REDESIGN_TRACKS.md`](MULTISCALE_REDESIGN_TRACKS.md).

## 1. Audit of existing utilities

| Existing utility | What it already does | Remaining measurement-reality gap |
|---|---|---|
| `python/gut_ibm_tools/fish_observation.py` | Models plasmid/rRNA/immunity-mRNA copy number, hybridization efficiency, HCR amplification, probe brightness, per-cell SNR, binary detection, 2-D rasterization, Gaussian lateral PSF, optional hard focal slabs, and detection-restricted patch metrics. | The legacy renderer has an adaptive field of view and either full-depth projection or a binary slab. It did not provide a fixed physical FOV, continuous axial PSF, independent z-stack sections, or image-analysis segmentation/watershed merging. Probe SNR remains a simple surrogate, not a calibrated HiPR-FISH/HCR-FISH optical noise budget. |
| `python/gut_ibm_tools/pellet_observation.py` | Implements multinomial colony/read draws, 1%-style fraction LOD censoring, false-extinction masks, and pooled cage homogenates. | One multinomial operator was being asked to represent both composition-only sequencing censoring and absolute-burden selective-CFU plating. It preserves cage pooling but not a typed cage → mouse → pellet/biopsy replicate export schema. |
| `python/gut_ibm_tools/validation.py` | Supports depth-window filtering for spatial metrics and reports founder-lineage persistence separately from abundance-weighted retention with an explicit final relative-abundance LOD. | Retention LOD is a single fraction knob; it does not know whether the endpoint was 16S sequencing, selective plating, qPCR, or microscopy. |
| `analysis/spec13_gradient/run_readout.py` and `docs/gutibm_density_reconciliation.md` | Document the 1e8 cells/mL FISH-scale total-community denominator and keep stool CFU/g, mucosal CFU/mL, and community fractions conceptually separate. | The separation is documented but not enforced by the type system in analysis scripts. A future script can still pool CFU/g feces, CFU/biopsy, qPCR copies/mg, cells/mL, and percent relative abundance unless each call site remembers the rule. |
| `docs/SPEC13_MULTISCALE.md` stool observation model | Correctly specifies animal, cage, pellet, subdivision, multinomial plating, 1% censoring, and cage-mate refugium requirements. | The architecture is stronger than the current export machinery: animal identity, pellet formation as discrete boli, coprophagic exchange, and lineage-indexed Layer-3 luminal state are physics/campaign requirements outside this Python-only operator layer. |

## 2. Design principle

Every comparison with empirical data should be a chain of small, composable operators:

```text
GutIBM HDF5 / Layer-3 state
  -> biological target selection (focal E. coli, strain, or whole microbiome)
  -> molecular/probe operator (copies, hybridization, amplification, SNR)
  -> physical sample operator (optical section, pellet, biopsy, extraction)
  -> assay detection/censoring operator (sequencing, selective CFU, qPCR)
  -> typed exported observation (unit + matrix + target + hierarchy ids)
  -> analysis estimator
```

No stage belongs in the C++ physics loop. The C++ engine should continue to write physically meaningful state; these operators live in `python/gut_ibm_tools/forward_ops/` and consume HDF5 snapshots, Layer-3 CSV/provenance output, or synthetic arrays.

## 3. Implemented operator modules

| Module | Contract | Important behavior |
|---|---|---|
| `forward_ops.units` | `AssayQuantity(value, unit, matrix, target_scope)` | Fails closed when pooling unlike units, sample matrices, or target scopes. Separates focal E. coli abundance, whole-microbiome quantities, and strain fractions within E. coli. It deliberately does not implicitly convert CFU/g, CFU/biopsy, qPCR copies/mg, cells/mL, or 16S percent abundance. |
| `forward_ops.microscopy` | exact `(x,y,z)` emitters -> fixed-FOV z-stack -> threshold/watershed objects | Uses continuous Gaussian axial attenuation, lateral Gaussian PSF blur, optional shot/read noise, independent z-slices, and marker-watershed segmentation. `fish_observation.render_fish_result_optical_stack` composes probe/SNR detection with this acquisition stage. |
| `forward_ops.lean_snapshot` | C++/Python packed lean live-patch snapshot <-> typed arrays/scoring inputs | Reads and writes the exact uint8/float32 packed `/snapshots/step_*/agents`, `z_profiles`, `z_bins_um`, and `lattice_summary` schema emitted by `segment_microscopy_io`; bridges Layer-2 snapshots to SPAT-style microscopy scores without inventing missing physical provenance. |
| `forward_ops.detection` | true abundance/composition -> `DetectionOutcome` | Separates sequencing relative-abundance censoring, Poisson selective-CFU plate counting, and qPCR copy-number censoring. Detection/censoring masks remain explicit; a censored low-abundance taxon is not extinction. |
| `forward_ops.hierarchy` | `(cage, mouse, replicate, strain)` counts -> typed observations | Exports cage/mouse/replicate identifiers and assay metadata per row, then rolls detection up separately at replicate, mouse, and cage levels. It does not flatten replicates into independent samples or pool animals implicitly. |

The legacy `fish_observation.py` and `pellet_observation.py` remain compatibility APIs. New comparison work should treat `forward_ops` as the canonical typed boundary and migrate older wrappers only where a campaign already depends on their exact historical semantics.

## 4. Synthetic validation checks

`python/tests/test_forward_operators.py` contains the initial ground-truth transformation checks. These are operator validation checks, not biological validation against empirical data.

| Check | Ground truth | Operator transformation | Result asserted |
|---|---|---|---|
| `test_psf_separation_sweep_merges_subresolution_pairs` | Two point emitters separated by 0.05–1.0 µm | 100 nm lateral PSF sigma, fixed FOV, watershed segmentation | Object count is ordered with separation: sub-resolution pairs merge into one object; wider pairs split into two. |
| `test_super_resolution_recovers_pair_merged_by_widefield` | Same 0.10 µm pair | 100 nm versus 25 nm PSF sigma | Widefield merges the pair while the super-resolution acquisition splits it. |
| `test_axial_psf_attenuates_out_of_focus_emitters` | Two same-xy emitters at z=0 and z=5 µm | z-slices at 0, 2.5, 5 µm with 500 nm axial sigma | Mid-slice signal is <1% of either in-focus slice; continuous axial attenuation avoids hard-slab artifacts. |
| `test_crypt_scale_clusters_survive_optics_at_150um_spacing` | Two dense lattice microcolonies centered 150 µm apart | Fixed 200 µm FOV, optical blur, watershed segmentation | Two objects are recovered and their centroid separation remains ~150 µm. Crypt-scale occupancy structure is observable even when individual-cell detail is blurred. |
| `test_fish_snr_output_composes_with_optical_sectioning` | Two plasmid-carrying agents in different z planes | Existing plasmid DNA-FISH copy/SNR model followed by z-stack acquisition | Probe/SNR detection and optical acquisition compose without merging their assumptions; out-of-window detection does not create signal. |
| `test_sample_hdf5_snapshot_transform_remains_bounded` | Known synthetic Spec-4 HDF5 snapshot | Exact positions -> three optical sections -> segmentation counts | Transform remains finite, bounded by agent count × slices, and preserves snapshot dimensions. |
| denominator tests | CFU/g feces, CFU/biopsy-matrix mismatch, qPCR copies/mg, whole-microbiome versus focal target | `pool_quantities` | Identical estimands pool; unlike denominators/scopes raise `IncompatibleDenominatorError`. |
| `test_relative_abundance_lod_censors_low_fraction_regardless_of_burden` | A taxon at 0.5% community fraction | 1% sequencing relative-abundance LOD | The taxon is censored even though absolute burden is unspecified; compositional missing mass is explicit. |
| `test_selective_plating_detection_probability_increases_with_absolute_cfu` | 10^1, 10^2, 10^4 CFU/g | Poisson plate count with 0.1 g sample and 0.1 plated fraction | Detection frequency increases with absolute CFU/g; sequencing and selective-plating LODs therefore mean different things. |
| hierarchy tests | `(2 cages, 2 mice, 2 replicates, 2 strains)` counts | leaf export, multinomial reads, 1% LOD | Cage/mouse/replicate identities survive export; replicate ≤ mouse ≤ cage detection fractions by construction. |

Local result at implementation time: `24 passed` for `python/tests/test_forward_operators.py`, and the fast non-integration Python suite passed `340 passed, 4 deselected`.

## 5. Observability interpretation

The synthetic microscopy checks support two practical conclusions:

1. **Cell-pair and microcolony-interior claims are resolution-limited.** At a 100 nm lateral Gaussian sigma (~235 nm FWHM), pairs separated by ~50–150 nm collapse into one segmented object. A merged object is an optical observable, not evidence that the underlying agents physically fused.
2. **Crypt-cluster-scale occupancy is much more robust.** A ~150 µm cluster separation survives idealized widefield acquisition and watershed segmentation. Thus crypt-scale patch occupancy/void structure is a defensible optical comparison target; sub-micron neighbor ordering is not, unless super-resolution or a calibrated deconvolution operator is explicitly modeled.

These are synthetic bounds. They do not yet include tissue scattering, refractive-index mismatch, spectral bleed-through, probe-specific background, or a measured microscope point-spread function.

## 6. Rules for Cycle 2 comparisons

1. **Never pool unlike denominators.** CFU/g feces, CFU/biopsy, qPCR copies/mg, cells/mL, and 16S percent relative abundance are distinct estimands. Any conversion must be an explicit operator carrying its mass/volume/copy-number assumptions.
2. **Never mix numerator scopes.** Focal E. coli abundance, strain composition within E. coli, Enterobacteriaceae-family abundance, and whole-microbiome occupancy must carry different `target_scope` labels.
3. **Use the right LOD mechanism.** A 1% 16S relative-abundance LOD is composition-only. Selective CFU plating detection is absolute-burden and plated-mass dependent. qPCR copy detection additionally depends on extraction mass, aliquot fraction, recovery, and gene-copy multiplicity.
4. **Preserve hierarchy.** Report replicate-level detection separately from mouse-level and cage-level detection. Co-caged mice are biologically non-independent; replicates are measurement samples, not independent animals.
5. **Censoring is not extinction.** Every observation row must retain `detected_mask` and `censored_mask`; downstream persistence statistics should use censored calls, while biological state remains uncensored.
6. **Optical comparisons need an acquisition contract.** State fixed FOV, slice spacing, lateral/axial PSF, noise model, segmentation threshold, and watershed parameters beside every spatial comparison.

## 7. Explicit non-goals / open implementation gaps

These are not solved by the initial operator package:

- Calibrated HiPR-FISH/HCR-FISH probe SNR: probe copy number, hybridization, amplification, autofluorescence, optical sectioning, and camera noise are represented but not fit to a particular microscope or probe panel.
- Tissue-realistic optics: scattering, refractive-index mismatch, depth-dependent attenuation, chromatic aberration, spectral mixing/unmixing, and measured PSFs are absent.
- Segmentation parity with a wet-lab pipeline: current watershed segmentation is a reference operator, not a reimplementation of a particular HiPR-FISH analysis package.
- Crypt geometry: the 150 µm validation is a scale/observability check; it is not a crypt-shaped tissue mask or a crypt-density forward model.
- Unit conversion operators: mass/volume/biopsy geometry, rRNA operon multiplicity, culturability recovery, and alive/dead DNA corrections still need explicit provenance-bearing conversion functions before cross-assay quantitative comparisons.
- Animal/cage physics: discrete pellet formation, coprophagic exchange, persistent animal identity, and lineage-indexed Layer-3 luminal abundance remain model/export requirements described in `docs/SPEC13_MULTISCALE.md`; `forward_ops.hierarchy` only prevents incorrect flattening once such counts exist.
- Migration of existing campaign scripts: `analysis/spec13_gradient/run_readout.py` and related scripts still use local scalar conventions. They should adopt `AssayQuantity` at their output boundary in a follow-up compatibility pass.

## 8. Recommended next engineering slices

1. Add explicit conversion operators with provenance records for biopsy mass/area/mucus thickness, extraction volume, rRNA operon count, plating dilution, and culturability recovery.
2. Emit typed observation rows (CSV/JSON) from Layer-3 readouts, including unit, matrix, target scope, detection kind, detection limit, cage/mouse/replicate identifiers, and censoring masks.
3. Build a small optical validation notebook/script that sweeps PSF sigma, z-slice spacing, segmentation threshold, and cluster spacing over synthetic crypt-scale scenes, exporting observable-versus-artifact curves.
4. Only after those boundaries exist, connect animal/cage hierarchy generation to the Layer-3 lineage luminal state; do not encode cage exchange or pellet formation in the assay operator package.
