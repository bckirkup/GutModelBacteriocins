/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3: Layer-3 colonic gradient configuration

   Three regions (cecum/ascending, transverse, descending/sigmoid), each
   one Layer-2 MucusSegment, coupled by unidirectional luminal transit
   and a per-lineage luminal population compartment. Regional values
   are axial PROFILES (S7): every per-region field is a sourced value
   from the SPEC13_MULTISCALE Layer-3 table — never a free fit —
   collapsed to the transverse row when `uniform_profile` is set (the
   gradient sanity arm). Everything is off by default
   (layer3.enabled = false) and leaves default-mode behaviour untouched.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER3_CONFIG_H
#define GUTIBM_LAYER3_CONFIG_H

#include "types.h"
#include <string>
#include <string_view>
#include <vector>

namespace gutibm {

// The three evidence-classed regions of the Layer-3 table, in transit
// order. Parser heads: cecum, transverse, descending.
enum class RegionKind : Int {
  CecumAscending = 0,
  Transverse = 1,
  DescendingSigmoid = 2,
};
constexpr Int kRegionCount = 3;
const char* region_name(RegionKind r);

// One row of the Layer-3 axial profile. Each field is a value read
// off the SPEC13_MULTISCALE table (piecewise-constant interpolation —
// the resolution the underlying measurements support); see the table
// for per-row citations.
struct Layer3RegionConfig {
  Real transit_h = 10.0;               // segment transit time (sourced range 5-15 h)
  Real ph = 6.6;                       // luminal pH (6.0-7.0 axial rise)
  Real lumen_carbon_mol_m3 = 5.0e-3;   // available carbon for luminal growth
  Real lumen_volume_L = 0.35;          // luminal content volume of the region
  Real contraction_k0_per_min = 0.4;   // baseline contraction frequency (<=0.6 admissible)
  Real outflow_survival = 0.9;         // fraction of outflow cells reaching downstream
  // Total mucosal community density: the denominator that turns
  // segment_mean_cfu_ml into an Enterobacteriaceae fraction. This is a
  // FISH-scale cells/mL figure (viable + non-viable community), NOT a
  // viable-CFU measure — Swidsinski 2005 reports ~2e8 cells/mL in healthy
  // mucosa and the VBF ships at 1e8 cells/mL
  // (docs/gutibm_density_reconciliation.md). Declared interval 1e8-2e8.
  Real flora_density_cfu_ml = 1.0e8;
  Real patch_supply_scale = 1.0;       // scalar on per-type supply_mults
  // Gross (non-microvillar) mucosal surface area of the region. The
  // simulated patch grid covers only a sliver of a real colonic region,
  // so luminal reattachment attempts are scaled by
  // simulated_area / mucosal_area_m2 (see ColonicChain::step).
  //
  // Helander & Fandriks 2014, Scand J Gastroenterol (DOI:
  // 10.3109/00365521.2014.898326), Results/Abstract: the large-intestine
  // mucosa measures ~2 m^2 WITH ~6.5x microvillar amplification, i.e.
  // ~0.31 m^2 of gross surface; their reported mean inner diameter
  // 4.8 cm over a ~1.7 m large intestine gives pi*d*L = 0.26 m^2 by the
  // same route. The human_mri preset carries the Mark 2017 MRI/3D-Transit
  // regional-length-derived split 0.087/0.098/0.115 m^2 (29.1/32.7/38.3%
  // of the same 0.30 m^2 gross area; DOI: 10.1111/codi.13810). Grade B
  // for the colonic total (direct human morphometry, read from the Results
  // text); the regional split is Grade B/C because it combines direct
  // regional measurement with model-region lumping.
  Real mucosal_area_m2 = 0.10;
  // Optional scalar-transport mixing e-folding time (hours) for luminal
  // carbon/acetate replenishment. 0.0 (default) couples scalar mixing to
  // cell washout (mix = washout, tau_mix = transit_h). Positive values
  // decouple fluid/solute replenishment from cellular washout.
  Real scalar_mix_h = 0.0;
  // Regional VBF background SCFA concentration (mol/m^3 == mM; Cummings 1987
  // proximal-to-distal gradient: 125 / 100 / 80 mM across C / T / D).
  // Added to endogenous luminal acetate inside LumenCompartment::compute.
  Real background_scfa_mol_m3 = 100.0;
  // Relative luminal access to protected inner mucus/crypt refugia.
  // Kamphuis 2017 (Scientific Reports, DOI: 10.1038/s41598-017-08938-3)
  // reports no separating mucus layer between bacteria and epithelium in
  // rodent proximal colon, but a sterile ~35 um rat / ~20 um mouse distal
  // mucus barrier confining bacteria to faeces (Results/Figs. 1, 7, 8).
  // The literature contrast is qualitative/structural, not a measured
  // probability ratio. The streptomycin-SPF murine preset therefore carries
  // declared order-of-magnitude accessibility multipliers (Grade C), used
  // for luminal/pool reattachment frequency, establishment, crypt target
  // weighting, and Crypt contraction susceptibility. The rat geometry preset
  // deliberately remains neutral because its sourced tuple does not include
  // an accessibility perturbation.
  Real mucus_accessibility = 1.0;
};

struct Layer3Config;

// Named single-host physiological preset for Layer-3 colonic scaling.
// Entries carry the host geometry/consistency tuple; microbial-cohort
// perturbations that are not part of that tuple are applied separately.
struct Layer3HostPreset {
  std::string name;
  Real cecum_transit_h = 12.0;
  Real transverse_transit_h = 8.0;
  Real descending_transit_h = 10.0;
  Real cecum_lumen_volume_L = 0.203;
  Real transverse_lumen_volume_L = 0.198;
  Real descending_lumen_volume_L = 0.160;
  Real cecum_mucosal_area_m2 = 0.087;
  Real transverse_mucosal_area_m2 = 0.098;
  Real descending_mucosal_area_m2 = 0.115;
  Real stool_g_per_day = 128.0;
  bool scale_pool_exit_by_area_fraction = false;
  Real cecum_mucus_accessibility = 1.0;
  Real transverse_mucus_accessibility = 1.0;
  Real descending_mucus_accessibility = 1.0;
};

struct HostScaleConsistency {
  Real total_transit_h = 0.0;
  Real total_lumen_volume_L = 0.0;
  Real total_mucosal_area_m2 = 0.0;
  Real stool_g_per_day = 0.0;
  Real implied_descending_outflow_g_per_day = 0.0;
  Real hydraulic_to_stool_ratio = 0.0;
  bool host_scale_warning = false;
};

[[nodiscard]] const std::vector<Layer3HostPreset>& layer3_host_presets();
[[nodiscard]] const Layer3HostPreset* find_layer3_host_preset(
    std::string_view name);
void apply_layer3_host_preset(Layer3Config& cfg, std::string_view name);
[[nodiscard]] HostScaleConsistency compute_host_scale_consistency(
    const std::vector<Layer3RegionConfig>& regions, Real stool_g_per_day);

struct Layer3Config {
  bool enabled = false;
  // Sanity arm: collapse every region to the transverse profile so the
  // run reports the same physics with no axial gradient (S7).
  bool uniform_profile = false;
  // Active named host preset (human_mri default, murine_consistent,
  // rat_consistent, porcine_consistent). Applying a preset sets regional
  // transit, volume, mucosal area, stool mass, SCFA cohort, mucus
  // accessibility, and pool-exit area-fraction scaling.
  std::string host_preset = "human_mri";
  // When true, scale pool_exit_sink -> lumen.add_cells by 1 / area_fraction
  // so departures from the simulated mucosal sliver conserve regional mass
  // (enabled by default on murine_consistent and rat_consistent).
  bool scale_pool_exit_by_area_fraction = false;

  // Sourced defaults = human_mri (Pritchard 2014 MRI volumes 0.203/0.198/0.160 L,
  // 30 h transit, 0.30 m^2 area, 128 g/d stool, Cummings 1987 VBF SCFA
  // 125/100/80 mM).
  Layer3RegionConfig cecum{12.0, 6.25, 8.0e-3, 0.203, 0.50, 0.92,
                           1.0e8, 1.0, 0.10, 0.0, 125.0};
  Layer3RegionConfig transverse{8.0, 6.60, 5.0e-3, 0.198, 0.40, 0.90,
                                1.0e8, 1.0, 0.10, 0.0, 100.0};
  Layer3RegionConfig descending{10.0, 6.80, 2.5e-3, 0.160, 0.30, 0.88,
                                1.0e8, 1.0, 0.10, 0.0, 80.0};

  Int n_patches_per_region = 400;

  // Mucosa->lumen transfer coefficients (spec's three named channels).
  // Channel 1 (mucus turnover) rides the per-type single_cell_loss
  // rates on the Layer-2 config; channel 2 (contractions) is k0 above
  // plus the HAPC boost below; channel 3 is growth-edge shedding.
  Real f_edge = 0.2;               // fraction of mucosal births shed per step
  Real reattach_p0 = 5.0e-4;       // p0 in p_attach = p0*(1 - occupancy_fraction)

  // Anaerobic luminal carbon maintenance in LumenCompartment (Varma &
  // Palsson 1993 aerobic anchor 2.1e-5 mol glc/(s*kg) x empirical 5.5x
  // anaerobic multiplier; set rate to 0.0 for maintenance-off null).
  Real lumen_carbon_maintenance_rate = 2.1e-5;
  Real lumen_anaerobic_maintenance_factor = 5.5;

  // HAPC schedule: ~6/day, 95% antegrade, 80% in the 12 h day window.
  Real hapc_rate_per_day = 6.0;
  Real hapc_antegrade_fraction = 0.95;
  Real hapc_day_fraction = 0.8;
  Real hapc_day_start_h = 8.0;
  Real alpha_hapc_per_min = 0.2;   // contraction-rate increment during an event

  // Stool observation model (continuous first-order R3 export).
  Real stool_g_per_day = 128.0;    // median daily stool mass for CFU/g

  // Declared flatness bound for the Enterobacteriaceae fraction readout:
  // max/min regional mucosal fraction <= bound. Ahmed 2007 reports
  // 1.3/2.5/0.8 % (P = 0.09, NS) -> observed span ~3.1x; a real axial
  // gradient like crypt occupancy would be >16x.
  Real flatness_bound = 4.0;

  // Luminal seeding + perturbation probe.
  Real lumen_seed_cells = 1.0e3;   // initial cells per region, strain[0] exemplar
  Real purge_at_s = -1.0;          // >=0: one-time luminal flush (recovery probe)
  Real purge_fraction = 0.9;

  std::string timeseries_file;        // CSV path; empty disables
  Int summary_interval_steps = 60;    // observables cadence
  std::string provenance_file;        // JSON run record; empty disables
  std::string checkpoint_file;        // HDF5 checkpoint path; empty disables
  Int checkpoint_interval_steps = 0;  // 0 = no periodic checkpoint
  bool checkpoint_final = false;      // write checkpoint at run end
};

}  // namespace gutibm

#endif  // GUTIBM_LAYER3_CONFIG_H
