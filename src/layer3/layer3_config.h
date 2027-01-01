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

#include "interfaces_v2.h"
#include "types.h"
#include <array>
#include <cstdint>
#include <limits>
#include <optional>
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

// Harmonized Option B / Track B / Track C Layer-2 -> Layer-3 interface types
// (PR-A5).
enum class DepositStratum : uint8_t {
  Outer = 0,        // Default physical luminal deposition (barrier applied via alpha_in)
  InnerDirect = 1,  // Barrier-bypassing / invasive test mode only
};
[[nodiscard]] const char* deposit_stratum_name(DepositStratum s);

// Branch C (v2.2.0): Stratum supply multiplier policy when coupling
// PatchTableV2 into Track C ColicinEcologyEngine.
enum class PatchTableV2StratumSupplyMode : uint8_t {
  Layer2StratumDefaults = 0,  // Layer-2 stratum supply_mult {2.0, 1.0, 0.5}
  UniformRegional = 1,        // Uniform regional patch_supply_scale (1.0x)
};
[[nodiscard]] const char* patch_table_v2_stratum_supply_mode_name(
    PatchTableV2StratumSupplyMode mode);
[[nodiscard]] std::optional<PatchTableV2StratumSupplyMode>
patch_table_v2_stratum_supply_mode_from_string(std::string_view s);

struct StratumObservables {
  Real inner_cells = 0.0;
  Real outer_cells = 0.0;
  Real pool_cells = 0.0;
  Real inner_density_per_mm2 = 0.0;
  Real outer_density_per_mm2 = 0.0;
  Real outer_to_inner_vol_ratio = 0.0;
  Real inner_occupancy_frac = 0.0;
  Real outer_occupancy_frac = 0.0;
};

struct RegionMicroEcologyExport {
  std::string region_name;
  Real segment_area_mm2 = 0.0;
  Real inner_thickness_um = 100.0;
  Real outer_thickness_um = 50.0;
  StratumObservables strata;
  std::vector<Real> cells_by_strain;
  std::vector<Real> cells_by_lineage;
  std::vector<uint8_t> guild_id_by_strain;
  Real shed_to_lumen_rate_per_s = 0.0;
  Real pool_reseed_rate_per_s = 0.0;
  Real colicin_kill_rate_per_s = 0.0;
  Real sos_lysis_rate_per_s = 0.0;
  std::string patch_table_version;
  uint64_t max_negative_o2_excursions = 0;
};

struct LumenBoundaryState {
  Real carbon_conc_mol_m3 = 0.0;
  Real ligand_b12_mol_m3 = 1.0e-9;
  Real ligand_iron_mol_m3 = 5.0e-5;
  Real transit_dilution_per_s = 0.0;
  Real external_arrival_rate_per_s = 0.0;
  std::vector<Real> arrival_strain_weights;
  DepositStratum deposit_stratum = DepositStratum::Outer;
};

// INTERFACES_V2 (PR-B2): per-region micro-colony coupling and focal-habitat
// scaling observables, distinguishing undiluted local occupied micro-colony
// density (cells/mm^2) from macroscopic whole-mucosa density (CFU/mL).
struct RegionMucosalCouplingObservables {
  std::string region_name;
  Real f_ecoli = 1.0;
  Real exit_scale = 1.0;
  Real attach_area_fraction = 1.0;
  Real macro_density_scale = 1.0;
  Int n_active_patches = 0;
  bool small_host_regime = false;
  Int n_occupied_active_patches = 0;
  Real active_occupancy_frac = 0.0;
  Real local_occupied_density_per_mm2 = 0.0;
  Real macro_mucosal_cfu_ml = 0.0;
  Real mucosal_acid_inhibition = 0.0;
};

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
  // same route. ADV-018 locks the regional split at 29.1% / 32.7% /
  // 38.3% of a 0.30 m^2 gross total (0.087 / 0.098 / 0.115 m^2).
  // MRI and electromagnetic-capsule studies validate segment-resolved
  // length measurement (Mark et al. 2017, Colorectal Disease,
  // DOI:10.1111/codi.13810, Abstract/Results; Alqarni et al. 2025,
  // Neurogastroenterology & Motility, DOI:10.1111/nmo.70215, Table 1),
  // but the retrieved primary text does not report these exact gross
  // regional areas. Grade B for the colonic total; Grade C / locked
  // advisory specification for the split.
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
  // Axial inner-mucus accessibility for the Layer-2 reattachment/retention
  // kernel. 0.5 is the legacy neutral point; higher values represent
  // penetrable proximal/cecal inner mucus (SPAT-10) and lower values the
  // distal bacteria-impenetrable inner-mucus barrier (SPAT-09). Direction
  // measured in murine/human/rodent mucus (Ermund 2013,
  // DOI:10.1152/ajpgi.00046.2013; Jakobsson 2014,
  // DOI:10.15252/embr.201439263; Johansson 2013,
  // DOI:10.1136/gutjnl-2012-303207; Kamphuis 2017,
  // DOI:10.1038/s41598-017-08938-3); the numeric profile is a declared
  // Grade C structural prior because no paper reports a dimensionless
  // transfer coefficient for this kernel. Low accessibility restricts
  // protected Crypt/inner-mucus refuge access, not the exposed outer-mucus
  // niche represented by SPEC13.
  Real mucus_accessibility = 0.5;
  // Option B (PR-A5) decoupled smooth mucus barrier and luminal boundary
  // defaults. Negative sentinels (-1.0) inherit legacy mucus_accessibility.
  Real inner_penetration = -1.0;
  Real outer_retention = -1.0;
  DepositStratum deposit_stratum = DepositStratum::Outer;
  Real ligand_b12_mol_m3 = 1.0e-9;
  Real ligand_iron_mol_m3 = 5.0e-5;
  // INTERFACES_V2 (PR-B2) per-region overrides (negative sentinels inherit
  // global Layer3Config values).
  Real f_ecoli = -1.0;
  Real lumen_k_scale = -1.0;
  Real mucosal_ph_buffered = -1.0;
  std::array<Real, 3> k_micro_per_mm2{-1.0, -1.0, -1.0};
  // Explicit-override tracking so global defaults never erase regional
  // overrides regardless of JSON key ordering (including overrides back to
  // built-in default numeric values).
  bool has_mucus_accessibility = false;
  bool has_inner_penetration = false;
  bool has_outer_retention = false;
  bool has_deposit_stratum = false;
  bool has_ligand_b12 = false;
  bool has_ligand_iron = false;
  bool has_f_ecoli = false;
  bool has_lumen_k_scale = false;
  bool has_mucosal_ph_buffered = false;
  bool has_k_micro_per_mm2 = false;
};

using RegionConfig = Layer3RegionConfig;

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
  // Axial inner-mucus accessibility profile copied into the regional
  // Layer-2 segments by apply_layer3_host_preset. Defaults are neutral;
  // named host presets override them explicitly.
  Real cecum_mucus_accessibility = 0.5;
  Real transverse_mucus_accessibility = 0.5;
  Real descending_mucus_accessibility = 0.5;

  // INTERFACES_V2 (PR-B2) stratified host preset extensions (inactive on the
  // 4 legacy presets so legacy configs remain bit-exact).
  bool is_v2_preset = false;
  Real cecum_ph = 6.25;
  Real transverse_ph = 6.60;
  Real descending_ph = 6.80;
  Real cecum_lumen_carbon_mol_m3 = 8.0e-3;
  Real transverse_lumen_carbon_mol_m3 = 5.0e-3;
  Real descending_lumen_carbon_mol_m3 = 2.5e-3;
  Real cecum_outflow_survival = 0.92;
  Real transverse_outflow_survival = 0.90;
  Real descending_outflow_survival = 0.88;
  Real cecum_contraction_k0_per_min = 0.50;
  Real transverse_contraction_k0_per_min = 0.40;
  Real descending_contraction_k0_per_min = 0.30;
  Real cecum_scfa_mol_m3 = 125.0;
  Real transverse_scfa_mol_m3 = 100.0;
  Real descending_scfa_mol_m3 = 80.0;
  Real cecum_inner_penetration = -1.0;
  Real transverse_inner_penetration = -1.0;
  Real descending_inner_penetration = -1.0;
  Real cecum_outer_retention = -1.0;
  Real transverse_outer_retention = -1.0;
  Real descending_outer_retention = -1.0;
  Real f_ecoli = 1.0;
  Real lumen_k_scale = 1.0;
  interfaces_v2::MicroColonyCouplingMode default_coupling_mode =
      interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  interfaces_v2::MucosalPhMode default_mucosal_ph_mode =
      interfaces_v2::MucosalPhMode::JuxtamucosalHco3Buffered;
  Real mucosal_ph_buffered = 7.05;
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


// Stage 1 Track C (PR-C1 / C1-05): Windowed physiological purge protocol
// alongside legacy one-time flush (purge_at_s / purge_fraction).
struct Layer3PurgeConfig {
  bool enabled = false;
  interfaces_v2::PurgeProtocol protocol =
      interfaces_v2::PurgeProtocol::LumenOnly;
  Real trigger_time_h = 0.0;
  Real duration_h = 6.0;
  Real lumen_wash_mult = 10.0;
  Real mucosa_shear_mult = 1.0;
  Real f_ecoli_post_purge = -1.0;  // <= 0 retains baseline f_ecoli
};

struct Layer3Config {
  bool enabled = false;
  // Sanity arm: collapse every region to the transverse profile so the
  // run reports the same physics with no axial gradient (S7).
  bool uniform_profile = false;
  // Active named host preset (human_mri default, murine_consistent,
  // rat_consistent, porcine_consistent). Applying a preset sets regional
  // transit, volume, mucosal area, stool mass, axial mucus accessibility,
  // cohort SCFA, and pool-exit area-fraction scaling.
  std::string host_preset = "human_mri";
  // When true, scale pool_exit_sink -> lumen.add_cells by 1 / area_fraction
  // so departures from the simulated mucosal sliver conserve regional mass
  // (enabled by default on the small-animal murine/rat presets).
  bool scale_pool_exit_by_area_fraction = false;

  // Runtime host geometry is normalized through apply_layer3_host_preset().
  // The raw struct retains the legacy flat-key construction defaults:
  // human-shaped transit/volume/SCFA values, generic equal 0.10 m^2 regional
  // areas, and neutral mucus accessibility. InputParser's flat-key contract
  // intentionally exposes those generic construction defaults before a host
  // preset is explicitly applied.
  Layer3RegionConfig cecum{12.0, 6.25, 8.0e-3, 0.203, 0.50, 0.92,
                           1.0e8, 1.0, 0.10, 0.0, 125.0, 0.50};
  Layer3RegionConfig transverse{8.0, 6.60, 5.0e-3, 0.198, 0.40, 0.90,
                                1.0e8, 1.0, 0.10, 0.0, 100.0, 0.50};
  Layer3RegionConfig descending{10.0, 6.80, 2.5e-3, 0.160, 0.30, 0.88,
                                1.0e8, 1.0, 0.10, 0.0, 80.0, 0.50};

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

  std::string timeseries_file;         // CSV path; empty disables
  std::string strain_timeseries_file;  // optional per-strain census CSV (PR-C2)
  Real stool_window_s = 86400.0;       // stool flux window duration (s); 0=no rollover
  Int summary_interval_steps = 60;     // observables cadence
  std::string provenance_file;         // JSON run record; empty disables
  std::string checkpoint_file;         // HDF5 checkpoint path; empty disables
  Int checkpoint_interval_steps = 0;   // 0 = no periodic checkpoint
  bool checkpoint_final = false;       // write checkpoint at run end

  // Option B (PR-A5) harmonized Layer-2 -> Layer-3 contract knobs (opt-in).
  bool use_patch_table_v2 = false;
  std::string patch_table_v2_path;
  bool allow_reference_patch_table_v2 = false;
  // Branch C (v2.2.0): PatchTableV2 -> ColicinEcologyEngine coupling knobs.
  PatchTableV2StratumSupplyMode patch_table_v2_stratum_supply_mode =
      PatchTableV2StratumSupplyMode::Layer2StratumDefaults;
  bool has_patch_table_v2_stratum_supply_mode = false;
  uint64_t patch_table_v2_mc_replicate_seed = 0;
  bool has_patch_table_v2_mc_replicate_seed = false;
  Real patch_table_v2_t_unit_scale = 1.0;
  bool has_patch_table_v2_t_unit_scale = false;
  bool use_dualzone_150um_stratum = false;
  std::vector<uint8_t> guild_id_by_strain;
  DepositStratum deposit_stratum = DepositStratum::Outer;
  Real ligand_b12_mol_m3 = 1.0e-9;
  Real ligand_iron_mol_m3 = 5.0e-5;
  Real inner_penetration = -1.0;
  Real outer_retention = -1.0;
  bool has_inner_penetration = false;
  bool has_outer_retention = false;
  bool has_deposit_stratum = false;
  bool has_ligand_b12 = false;
  bool has_ligand_iron = false;

  // INTERFACES_V2 (PR-B2): sparse micro-colony occupancy coupling, symmetric
  // mucosal pH/acid-inhibition policy, stratified host presets, and macro step.
  bool interfaces_v2_mode = false;
  interfaces_v2::MicroColonyCouplingMode coupling_mode =
      interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  bool has_coupling_mode = false;
  Real f_ecoli = 1.0;
  bool has_f_ecoli = false;
  std::array<Real, 3> k_micro_per_mm2{4.8e4, 6.5e4, 5.9e4};
  bool has_k_micro_per_mm2 = false;
  Real lumen_k_scale = 1.0;
  bool has_lumen_k_scale = false;
  interfaces_v2::MucosalPhMode mucosal_ph_mode =
      interfaces_v2::MucosalPhMode::JuxtamucosalHco3Buffered;
  bool has_mucosal_ph_mode = false;
  Real mucosal_ph_buffered = 7.05;
  bool has_mucosal_ph_buffered = false;
  Real ecological_macro_dt_s = 60.0;
  bool colicin_enabled = false;
  bool allow_deprecated_mucus_accessibility = false;

  // Stage 1 Track C (PR-C1): Frozen mechanistic ecology engine hooks
  // (C1-01 through C1-07). Disabled by default for zero regression on
  // legacy and PR-B1/PR-B2 Layer-3 runs.
  bool ecology_v2_enabled = false;
  bool per_benchmark_cost_override_prohibited = true;

  // C1-01: Stochastic OU demography, niche partitioning, and host load scaling.
  bool eco_env_stoch_enabled = true;
  Real eco_env_tau_days = 2.5;
  Real eco_env_sigma_shared = 0.14;
  Real eco_env_sigma_guild = 0.40;
  Real guild_partition_alpha = 0.80;
  Real eco_host_load_log_sigma = 0.90;
  Real eco_discrete_threshold = 5.0e3;
  Real eco_patch_reattach_p0 = 1.2e-7;
  Real eco_patch_shed_base_per_h = 0.04;
  Real eco_patch_priority_strength = 0.90;
  Real eco_lumen_bloom_density_scale = 1.0;
  bool eco_neutral_immigrant_regions = false;

  // C1-02: Open genotype axis (opt-in oral immigration & mass-conserving mutation).
  bool eco_immigration_enabled = false;
  Real eco_immigration_rate_per_day = 0.026;
  Real eco_immigration_bolus_cells = 1.0e5;
  Real eco_immigrant_fitness_mean = -0.105;
  Real eco_immigrant_fitness_sd = 0.060;
  bool eco_mutation_enabled = false;
  Real eco_mutation_rate_per_day = 0.011;
  Real eco_mutant_fitness_mean = -0.045;
  Real eco_mutant_fitness_sd = 0.042;

  // C1-03: Reconciled colicin & protease kernel (T_unit_patch strictly JSON-injected).
  Real t_unit_patch_mol_m3 = std::numeric_limits<Real>::quiet_NaN();
  std::string t_unit_recalibration_status;
  Real spatial_hetero_overlap = 0.33;
  Real sos_basal_vivo_scale = 0.15;
  Real sos_lysis_prob_div = 0.01;
  Real plasmid_carriage_cost = 0.006;
  Real resistance_cost = 0.003;
  Real toxin_protease_decay_s = 2.5e-4;
  Real coprophagy_transfer_rate_per_day = 0.0;
  Real coprophagy_bolus_cells = 1.0e5;
  Real coprophagy_pellet_halflife_h = 12.0;

  // Multi-host co-housing cage coupling (COL-07: Kirkup & Riley 2004).
  // Default cohousing_n_hosts = 1 preserves exact single-host behavior.
  Int cohousing_n_hosts = 1;
  std::vector<std::vector<Int>> cohousing_initial_host_strains;

  // C1-04: Strictly decoupled prophage induction hook (ADV-044).
  // Defaults to 0.0 /s; non-zero values must be explicitly JSON-injected
  // together with a valid prophage_recalibration_status tag.
  Real prophage_inducible_hazard_per_s = 0.0;
  std::string prophage_recalibration_status;
  bool has_prophage_inducible_hazard = false;

  // C1-05: Windowed physiological purge protocol.
  Layer3PurgeConfig purge;

  [[nodiscard]] bool is_interfaces_v2_active() const noexcept {
    return interfaces_v2_mode || has_coupling_mode || has_f_ecoli ||
           has_k_micro_per_mm2 || has_lumen_k_scale || has_mucosal_ph_mode ||
           has_mucosal_ph_buffered || cecum.has_f_ecoli ||
           transverse.has_f_ecoli || descending.has_f_ecoli ||
           cecum.has_lumen_k_scale || transverse.has_lumen_k_scale ||
           descending.has_lumen_k_scale || cecum.has_mucosal_ph_buffered ||
           transverse.has_mucosal_ph_buffered ||
           descending.has_mucosal_ph_buffered || cecum.has_k_micro_per_mm2 ||
           transverse.has_k_micro_per_mm2 || descending.has_k_micro_per_mm2;
  }
};

}  // namespace gutibm

#endif  // GUTIBM_LAYER3_CONFIG_H
