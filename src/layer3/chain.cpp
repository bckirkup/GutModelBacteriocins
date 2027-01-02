/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3: three-region colonic chain driver.
   ----------------------------------------------------------------------- */

#include "chain.h"

#include "error.h"
#include "founder_genotype.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "mucin_diffusivity.h"
#include "plasmid.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

namespace gutibm {

namespace {

uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

uint64_t hash_combine(uint64_t h, uint64_t v) {
  return splitmix64(h ^ v);
}

uint64_t tag_hash(const char* tag) {
  uint64_t h = 0xcbf29ce484222325ULL;  // FNV-1a
  for (const char* c = tag; *c != '\0'; ++c) {
    h = (h ^ static_cast<unsigned char>(*c)) * 0x100000001b3ULL;
  }
  return h;
}

// Deposit tags mint by the chain for reattached cells: region prefix
// bits 56-63 plus the 0xFF marker in bits 48-55 — disjoint from every
// patch tag space ((patch_id + 1) << 32 < 2^48).
constexpr TagID kDepositMarker = static_cast<TagID>(0xFF) << 48;
// Seed exemplar tags are region-independent (same inoculum genotype in
// every region's lumen): 0xFD marker in bits 48-55, strain index + 1 in
// the low word.
constexpr TagID kSeedMarker = static_cast<TagID>(0xFD) << 48;

void set_accessibility_profile(std::vector<Layer3HostPreset>& presets,
                               std::string_view name,
                               Real cecum_access,
                               Real transverse_access,
                               Real descending_access) {
  const auto it = std::ranges::find_if(
      presets, [name](const Layer3HostPreset& preset) {
        return preset.name == name;
      });
  if (it == presets.end()) {
    return;
  }
  it->cecum_mucus_accessibility = cecum_access;
  it->transverse_mucus_accessibility = transverse_access;
  it->descending_mucus_accessibility = descending_access;
}

std::vector<Layer3HostPreset> make_layer3_host_presets() {
  std::vector<Layer3HostPreset> presets = {
      // Adult human MRI baseline (Pritchard 2014 volumes, locked regional gross-area split informed by
      // MRI+EM-capsule segment morphometry, Rose 2015 median stool mass).
      {"human_mri", 12.0, 8.0, 10.0, 0.203, 0.198, 0.160,
       0.087, 0.098, 0.115, 128.0, false},
      // Preclinical adult mouse (~25 g; Casteleyn 2010 morphometry, 5.5 h
      // colonic transit, 1.0 mL volume, 12.5 cm^2 area, 1.0 g/d stool, plus
      // 1/area_fraction pool-exit scaling for mass-conserving luminal seeding).
      {"murine_consistent", 1.5, 2.0, 2.0, 0.5e-3, 0.25e-3, 0.25e-3,
       5.4e-4, 3.5e-4, 3.6e-4, 1.0, true},
      // Adult 400 g male Sprague-Dawley/Wistar rat: 15.5 h colonic transit
      // (Enck et al. 1989, Gut, DOI:10.1136/gut.30.4.455), 4.2 mL lumen
      // supported by fresh-digesta mass scaling (Tan et al. 2017, Table 4,
      // DOI:10.1080/16546628.2017.1308118), 81.0 cm^2 area specification,
      // and chow-scale 12.0 g/d stool (Chen et al. 2019, Results/Table 3,
      // DOI:10.1016/j.jfda.2019.06.005). The exact regional area split
      // and equal transverse/descending volume subdivision remain the
      // locked P3-5 specification.
      {"rat_consistent", 9.5, 3.5, 2.5, 2.8e-3, 0.7e-3, 0.7e-3,
       3.45e-3, 2.25e-3, 2.40e-3, 12.0, true},
      // Growing pig (40-60 kg; Kararli 1995, Tan 2016/2018).
      {"porcine_consistent", 10.0, 8.0, 10.0, 1.2, 1.0, 0.8,
       0.20, 0.20, 0.20, 1200.0, false},
  };
  // Grade-C structural accessibility profiles. The measured direction is
  // proximal partly-penetrable versus distal impenetrable inner mucus in
  // mouse/rat, with direct distal human evidence (Ermund 2013; Jakobsson
  // 2014; Johansson 2013; Kamphuis 2017). No study reports a dimensionless
  // coefficient for this kernel. Apply the same normalized axial shape to
  // human and the two rodents as a weak mammalian structural prior, but keep
  // porcine neutral because no direct porcine proximal/distal penetrability
  // measurement was retrieved.
  set_accessibility_profile(presets, "human_mri", 0.90, 0.70, 0.05);
  set_accessibility_profile(presets, "murine_consistent", 0.90, 0.70, 0.05);
  set_accessibility_profile(presets, "rat_consistent", 0.90, 0.70, 0.05);

  // INTERFACES_V2 (PR-B2, ADV-036) stratified host presets.
  const auto make_v2_preset = [](
      std::string name, std::array<Real, 3> transit_h,
      std::array<Real, 3> vol_l, std::array<Real, 3> area_m2,
      Real stool_g_per_day, std::array<Real, 3> ph,
      std::array<Real, 3> scfa_mM, std::array<Real, 3> carbon,
      std::array<Real, 3> surv, std::array<Real, 3> k0,
      std::array<Real, 3> inner_pen, std::array<Real, 3> outer_ret,
      Real f_ecoli, Real lumen_k_scale) {
    Layer3HostPreset p;
    p.name = std::move(name);
    p.cecum_transit_h = transit_h[0];
    p.transverse_transit_h = transit_h[1];
    p.descending_transit_h = transit_h[2];
    p.cecum_lumen_volume_L = vol_l[0];
    p.transverse_lumen_volume_L = vol_l[1];
    p.descending_lumen_volume_L = vol_l[2];
    p.cecum_mucosal_area_m2 = area_m2[0];
    p.transverse_mucosal_area_m2 = area_m2[1];
    p.descending_mucosal_area_m2 = area_m2[2];
    p.stool_g_per_day = stool_g_per_day;
    p.scale_pool_exit_by_area_fraction = true;
    p.cecum_mucus_accessibility = inner_pen[0];
    p.transverse_mucus_accessibility = inner_pen[1];
    p.descending_mucus_accessibility = inner_pen[2];
    p.is_v2_preset = true;
    p.cecum_ph = ph[0];
    p.transverse_ph = ph[1];
    p.descending_ph = ph[2];
    p.cecum_scfa_mol_m3 = scfa_mM[0];
    p.transverse_scfa_mol_m3 = scfa_mM[1];
    p.descending_scfa_mol_m3 = scfa_mM[2];
    p.cecum_lumen_carbon_mol_m3 = carbon[0];
    p.transverse_lumen_carbon_mol_m3 = carbon[1];
    p.descending_lumen_carbon_mol_m3 = carbon[2];
    p.cecum_outflow_survival = surv[0];
    p.transverse_outflow_survival = surv[1];
    p.descending_outflow_survival = surv[2];
    p.cecum_contraction_k0_per_min = k0[0];
    p.transverse_contraction_k0_per_min = k0[1];
    p.descending_contraction_k0_per_min = k0[2];
    p.cecum_inner_penetration = inner_pen[0];
    p.transverse_inner_penetration = inner_pen[1];
    p.descending_inner_penetration = inner_pen[2];
    p.cecum_outer_retention = outer_ret[0];
    p.transverse_outer_retention = outer_ret[1];
    p.descending_outer_retention = outer_ret[2];
    p.f_ecoli = f_ecoli;
    p.lumen_k_scale = lumen_k_scale;
    p.default_coupling_mode =
        interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
    p.default_mucosal_ph_mode =
        interfaces_v2::MucosalPhMode::JuxtamucosalHco3Buffered;
    p.mucosal_ph_buffered = 7.05;
    return p;
  };

  presets.push_back(make_v2_preset(
      "human_mri_v2", {12.0, 8.0, 10.0}, {0.203, 0.198, 0.160},
      {0.087, 0.098, 0.115}, 128.0, {6.25, 6.60, 6.80},
      {125.0, 100.0, 80.0}, {8.0e-3, 5.0e-3, 2.5e-3}, {0.92, 0.90, 0.88},
      {0.50, 0.40, 0.30}, {0.90, 0.40, 0.05}, {0.50, 0.50, 0.50}, 0.003,
      1.0));
  presets.push_back(make_v2_preset(
      "murine_gf_dixenic", {2.5, 1.5, 1.5}, {1.0e-3, 0.5e-3, 0.5e-3},
      {9.0e-4, 6.0e-4, 5.0e-4}, 0.8, {6.90, 6.95, 7.00}, {0.0, 0.0, 0.0},
      {2.4e-2, 1.6e-2, 1.2e-2}, {0.94, 0.92, 0.90}, {0.35, 0.30, 0.25},
      {0.90, 0.70, 0.50}, {0.60, 0.60, 0.60}, 1.0, 1.0));
  presets.push_back(make_v2_preset(
      "murine_strep_spf", {2.5, 1.5, 1.5}, {1.0e-3, 0.5e-3, 0.5e-3},
      {9.0e-4, 6.0e-4, 5.0e-4}, 0.8, {6.65, 6.75, 6.85},
      {15.8, 12.0, 10.0}, {1.2e-2, 8.0e-3, 6.0e-3}, {0.92, 0.90, 0.88},
      {0.40, 0.35, 0.30}, {0.85, 0.50, 0.20}, {0.55, 0.55, 0.55}, 0.10,
      1.0));
  presets.push_back(make_v2_preset(
      "murine_conventional_spf", {2.5, 1.5, 1.5}, {1.0e-3, 0.5e-3, 0.5e-3},
      {9.0e-4, 6.0e-4, 5.0e-4}, 0.8, {6.20, 6.45, 6.65},
      {80.0, 70.0, 60.0}, {5.0e-3, 3.5e-3, 2.0e-3}, {0.88, 0.86, 0.84},
      {0.45, 0.40, 0.35}, {0.85, 0.35, 0.05}, {0.58, 0.58, 0.58}, 0.005,
      0.15));
  presets.push_back(make_v2_preset(
      "carnivore_fast", {1.0, 1.0, 1.0}, {0.040, 0.030, 0.030},
      {0.025, 0.025, 0.025}, 90.0, {6.50, 6.70, 6.90},
      {35.0, 25.0, 20.0}, {8.0e-3, 5.0e-3, 3.0e-3}, {0.92, 0.90, 0.88},
      {0.50, 0.40, 0.30}, {0.40, 0.30, 0.05}, {0.40, 0.35, 0.30}, 0.003,
      1.0));
  return presets;
}

}  // namespace

const char* region_name(RegionKind r) {
  using enum RegionKind;
  switch (r) {
    case CecumAscending: return "cecum";
    case Transverse: return "transverse";
    case DescendingSigmoid: return "descending";
  }
  return "unknown";
}

const char* deposit_stratum_name(DepositStratum s) {
  using enum DepositStratum;
  switch (s) {
    case Outer: return "outer";
    case InnerDirect: return "inner_direct";
  }
  return "unknown";
}

const char* patch_table_v2_stratum_supply_mode_name(
    PatchTableV2StratumSupplyMode mode) {
  using enum PatchTableV2StratumSupplyMode;
  switch (mode) {
    case Layer2StratumDefaults: return "layer2_stratum_defaults";
    case UniformRegional: return "uniform_regional";
  }
  return "unknown";
}

std::optional<PatchTableV2StratumSupplyMode>
patch_table_v2_stratum_supply_mode_from_string(std::string_view s) {
  using enum PatchTableV2StratumSupplyMode;
  if (s == "layer2_stratum_defaults") return Layer2StratumDefaults;
  if (s == "uniform_regional") return UniformRegional;
  return std::nullopt;
}

namespace {

constexpr Real kDefaultB12MolM3 = 1.0e-9;
constexpr Real kDefaultIronMolM3 = 5.0e-5;

bool is_valid_sentinel_or_unit(Real v) {
  if (!std::isfinite(v)) return false;
  return v == -1.0 || (v >= 0.0 && v <= 1.0);
}

bool is_iron_receptor(std::string_view receptor) {
  return receptor == "FepA" || receptor == "CirA" || receptor == "FhuA";
}

bool is_nonneg_finite(Real v) {
  return std::isfinite(v) && v >= 0.0;
}

void validate_option_b_region_config(const Layer3RegionConfig& rc) {
  if (!is_valid_sentinel_or_unit(rc.inner_penetration) ||
      !is_valid_sentinel_or_unit(rc.outer_retention)) {
    throw ConfigError(
        "layer3 region inner_penetration and outer_retention must be -1 "
        "(inherit) or in [0, 1]");
  }
  if (!is_nonneg_finite(rc.ligand_b12_mol_m3) ||
      !is_nonneg_finite(rc.ligand_iron_mol_m3)) {
    throw ConfigError(
        "layer3 region ligand concentrations must be finite and >= 0");
  }
  if (rc.deposit_stratum == DepositStratum::InnerDirect) {
    throw ConfigError(
        "layer3 deposit_stratum='inner_direct' is not yet supported in "
        "Layer-3 ColonicChain; use 'outer'");
  }
}

bool has_active_colicin(const SimulationConfig& cfg) {
  if (cfg.layer3.colicin_enabled || cfg.layer2.colicin_enabled) {
    return true;
  }
  return std::ranges::any_of(
      cfg.initial_strains,
      [](const SimulationConfig::InitialStrain& s) {
        return !s.plasmids.empty();
      });
}

void validate_k_micro_array(const std::array<Real, 3>& k,
                            std::string_view label) {
  for (const Real v : k) {
    if (!std::isfinite(v) || v <= 0.0) {
      throw ConfigError(std::string(label) +
                        " entries must be finite and > 0");
    }
  }
  if (k[1] < k[0] || k[2] < k[0]) {
    throw ConfigError(
        std::string(label) +
        " violates INV-A2 (outer exposed capacities must be >= inner crypt capacity)");
  }
}

void validate_interfaces_v2_config(
    const SimulationConfig& cfg,
    const std::vector<Layer3RegionConfig>& regions_cfg) {
  const Layer3Config& c = cfg.layer3;
  if (!std::isfinite(c.f_ecoli) || c.f_ecoli <= 0.0 || c.f_ecoli > 1.0) {
    throw ConfigError("layer3.f_ecoli must be finite and in (0, 1]");
  }
  if (!std::isfinite(c.lumen_k_scale) || c.lumen_k_scale <= 0.0) {
    throw ConfigError("layer3.lumen_k_scale must be finite and > 0");
  }
  if (!std::isfinite(c.mucosal_ph_buffered) || c.mucosal_ph_buffered <= 0.0) {
    throw ConfigError("layer3.mucosal_ph_buffered must be finite and > 0");
  }
  validate_k_micro_array(c.k_micro_per_mm2, "layer3.k_micro_per_mm2");
  if (!std::isfinite(c.ecological_macro_dt_s) ||
      c.ecological_macro_dt_s <= 0.0) {
    throw ConfigError(
        "layer3.ecological_macro_dt_s must be finite and > 0");
  }
  if (cfg.time.bio_dt <= 0.0 || !std::isfinite(cfg.time.bio_dt)) {
    throw ConfigError("time.bio_dt must be finite and > 0");
  }
  if (c.ecological_macro_dt_s > cfg.time.bio_dt) {
    const auto n_sub = static_cast<Int>(
        std::llround(c.ecological_macro_dt_s / cfg.time.bio_dt));
    if (n_sub < 1 ||
        std::abs(c.ecological_macro_dt_s -
                 static_cast<Real>(n_sub) * cfg.time.bio_dt) > 1.0e-9) {
      throw ConfigError(
          "layer3.ecological_macro_dt_s must be an exact integer multiple "
          "of time.bio_dt");
    }
  }
  const bool v2_active = c.is_interfaces_v2_active() || c.use_patch_table_v2;
  if (v2_active && !c.ecology_v2_enabled && cfg.time.bio_dt > 60.0) {
    throw ConfigError(
        "INTERFACES_V2 violation (G-C1): time.bio_dt must be <= 60.0 s "
        "when INTERFACES_V2 or PatchTableV2 mode is active");
  }
  const Layer3HostPreset* preset =
      c.host_preset.empty() ? nullptr : find_layer3_host_preset(c.host_preset);
  const bool reject_deprecated_access =
      (c.interfaces_v2_mode || (preset != nullptr && preset->is_v2_preset)) &&
      !c.allow_deprecated_mucus_accessibility;
  for (const Layer3RegionConfig& rc : regions_cfg) {
    if (rc.f_ecoli != -1.0 &&
        (!std::isfinite(rc.f_ecoli) || rc.f_ecoli <= 0.0 ||
         rc.f_ecoli > 1.0)) {
      throw ConfigError(
          "layer3 region f_ecoli must be -1 (inherit) or in (0, 1]");
    }
    if (rc.lumen_k_scale != -1.0 &&
        (!std::isfinite(rc.lumen_k_scale) || rc.lumen_k_scale <= 0.0)) {
      throw ConfigError(
          "layer3 region lumen_k_scale must be -1 (inherit) or > 0");
    }
    if (rc.mucosal_ph_buffered != -1.0 &&
        (!std::isfinite(rc.mucosal_ph_buffered) ||
         rc.mucosal_ph_buffered <= 0.0)) {
      throw ConfigError(
          "layer3 region mucosal_ph_buffered must be -1 (inherit) or > 0");
    }
    if (rc.has_k_micro_per_mm2 || rc.k_micro_per_mm2[0] >= 0.0) {
      validate_k_micro_array(rc.k_micro_per_mm2,
                             "layer3 region k_micro_per_mm2");
    }
    if (reject_deprecated_access && rc.has_mucus_accessibility) {
      throw ConfigError(
          "INTERFACES_V2: legacy layer3.<region>_mucus_accessibility is "
          "deprecated on v2 presets (set decoupled inner_penetration / "
          "outer_retention or layer3.allow_deprecated_mucus_accessibility=true)");
    }
  }
  if (c.coupling_mode ==
          interfaces_v2::MicroColonyCouplingMode::UniformDilutionDiagnostic &&
      has_active_colicin(cfg)) {
    throw ConfigError(
        "INTERFACES_V2 violation (ADV-034): layer3.coupling_mode='uniform_dilution' "
        "is prohibited when colicin_enabled==true; use 'sparse_microcolony_occupancy'.");
  }
}

void validate_ecology_v2_config(const SimulationConfig& cfg) {
  const Layer3Config& c = cfg.layer3;
  if (!std::isfinite(c.prophage_inducible_hazard_per_s) ||
      c.prophage_inducible_hazard_per_s < 0.0) {
    throw ConfigError(
        "layer3.prophage_inducible_hazard_per_s must be finite and >= 0");
  }
  if (c.prophage_inducible_hazard_per_s > 0.0 &&
      !is_valid_prophage_recalibration_status(
          c.prophage_recalibration_status)) {
    throw ConfigError(
        "layer3.prophage_inducible_hazard_per_s > 0 requires valid "
        "layer3.prophage_recalibration_status "
        "(PENDING_POST_FIXPROPHAGE_RECALIBRATION, CALIBRATED_POST_WAVE_F0, "
        "CALIBRATED_POST_PR_S0_3, or CALIBRATED_POST_WAVE_F4)");
  }
  if (c.purge.enabled) {
    if (!std::isfinite(c.purge.trigger_time_h) || c.purge.trigger_time_h < 0.0 ||
        !std::isfinite(c.purge.duration_h) || c.purge.duration_h <= 0.0 ||
        !std::isfinite(c.purge.lumen_wash_mult) || c.purge.lumen_wash_mult < 1.0 ||
        !std::isfinite(c.purge.mucosa_shear_mult) ||
        c.purge.mucosa_shear_mult < 1.0) {
      throw ConfigError("layer3.purge parameters out of range");
    }
    if (c.purge.f_ecoli_post_purge != -1.0 &&
        (!std::isfinite(c.purge.f_ecoli_post_purge) ||
         c.purge.f_ecoli_post_purge <= 0.0 ||
         c.purge.f_ecoli_post_purge > 1.0)) {
      throw ConfigError(
          "layer3.purge.f_ecoli_post_purge must be -1 (retain) or in (0, 1]");
    }
  }
  if (!c.ecology_v2_enabled) {
    return;
  }
  if (!std::isfinite(c.eco_env_tau_days) || c.eco_env_tau_days <= 0.0 ||
      !std::isfinite(c.eco_env_sigma_shared) || c.eco_env_sigma_shared < 0.0 ||
      !std::isfinite(c.eco_env_sigma_guild) || c.eco_env_sigma_guild < 0.0 ||
      !std::isfinite(c.guild_partition_alpha) ||
      c.guild_partition_alpha < 0.0 || c.guild_partition_alpha > 1.0 ||
      !std::isfinite(c.eco_host_load_log_sigma) ||
      c.eco_host_load_log_sigma < 0.0 ||
      !std::isfinite(c.spatial_hetero_overlap) ||
      c.spatial_hetero_overlap < 0.0 || c.spatial_hetero_overlap > 1.0 ||
      !std::isfinite(c.sos_basal_vivo_scale) || c.sos_basal_vivo_scale < 0.0 ||
      !std::isfinite(c.sos_lysis_prob_div) || c.sos_lysis_prob_div < 0.0 ||
      c.sos_lysis_prob_div > 1.0 ||
      !std::isfinite(c.plasmid_carriage_cost) || c.plasmid_carriage_cost < 0.0 ||
      c.plasmid_carriage_cost >= 1.0 ||
      !std::isfinite(c.resistance_cost) || c.resistance_cost < 0.0 ||
      c.resistance_cost >= 1.0 ||
      !std::isfinite(c.toxin_protease_decay_s) ||
      c.toxin_protease_decay_s < 0.0 ||
      !std::isfinite(c.eco_immigration_rate_per_day) ||
      c.eco_immigration_rate_per_day < 0.0 ||
      !std::isfinite(c.eco_mutation_rate_per_day) ||
      c.eco_mutation_rate_per_day < 0.0 ||
      !std::isfinite(c.coprophagy_transfer_rate_per_day) ||
      c.coprophagy_transfer_rate_per_day < 0.0) {
    throw ConfigError("layer3 Track C ecology parameters out of range");
  }
  if (c.colicin_enabled &&
      (!std::isfinite(c.t_unit_patch_mol_m3) || c.t_unit_patch_mol_m3 < 0.0)) {
    throw ConfigError(
        "QUARANTINE VIOLATION: layer3.t_unit_patch_mol_m3 must be explicitly "
        "JSON-injected (>= 0) when colicin is enabled in Track C ecology mode");
  }
  if (!std::isfinite(c.patch_table_v2_t_unit_scale) ||
      c.patch_table_v2_t_unit_scale < 0.0) {
    throw ConfigError(
        "layer3.patch_table_v2_t_unit_scale must be finite and >= 0");
  }
  if (c.use_patch_table_v2 &&
      (c.has_k_micro_per_mm2 || c.cecum.has_k_micro_per_mm2 ||
       c.transverse.has_k_micro_per_mm2 || c.descending.has_k_micro_per_mm2)) {
    throw ConfigError(
        "conflicting manual layer3.k_micro_per_mm2 override is forbidden when "
        "layer3.ecology_v2_enabled and layer3.use_patch_table_v2 are both true");
  }
  if (cfg.layer2.audit.has_live_patches()) {
    throw ConfigError(
        "layer3.ecology_v2_enabled cannot be combined with layer2.audit "
        "live patches");
  }
}

void validate_option_b_layer3_config(
    const SimulationConfig& cfg,
    const std::vector<Layer3RegionConfig>& regions_cfg) {
  const Layer3Config& c = cfg.layer3;
  if (!is_valid_sentinel_or_unit(c.inner_penetration) ||
      !is_valid_sentinel_or_unit(c.outer_retention)) {
    throw ConfigError(
        "layer3 inner_penetration and outer_retention must be -1 "
        "(inherit) or in [0, 1]");
  }
  if (!is_nonneg_finite(c.ligand_b12_mol_m3) ||
      !is_nonneg_finite(c.ligand_iron_mol_m3)) {
    throw ConfigError("layer3 ligand concentrations must be finite and >= 0");
  }
  if (c.use_patch_table_v2 && c.patch_table_v2_path.empty() &&
      !c.allow_reference_patch_table_v2) {
    throw ConfigError(
        "layer3.use_patch_table_v2 requires layer3.patch_table_v2_path "
        "(fail-closed unless layer3.allow_reference_patch_table_v2 = true)");
  }
  if (!c.guild_id_by_strain.empty() &&
      c.guild_id_by_strain.size() != cfg.initial_strains.size()) {
    throw ConfigError(std::format(
        "layer3.guild_id_by_strain size ({}) must match initial_strains size ({})",
        c.guild_id_by_strain.size(), cfg.initial_strains.size()));
  }
  for (const Layer3RegionConfig& rc : regions_cfg) {
    validate_option_b_region_config(rc);
  }
}

void apply_option_b_region_overrides(const Layer3Config& c,
                                     const Layer3RegionConfig& rc,
                                     Layer2Config& l2) {
  if (rc.inner_penetration >= 0.0) {
    l2.inner_penetration = rc.inner_penetration;
  }
  if (rc.outer_retention >= 0.0) {
    l2.outer_retention = rc.outer_retention;
  }
  if (c.ecology_v2_enabled) {
    // Branch C (v2.2.0): ColicinEcologyEngine owns PatchTableV2 loading and
    // execution directly; skip redundant 3x per-region MucusSegment disk parses.
    l2.use_patch_table_v2 = false;
    l2.genotype_aware_tabulated = false;
  } else if (c.use_patch_table_v2) {
    l2.use_patch_table_v2 = true;
    l2.genotype_aware_tabulated = true;
    if (!c.patch_table_v2_path.empty()) {
      l2.patch_table_v2_path = c.patch_table_v2_path;
    }
    if (c.allow_reference_patch_table_v2) {
      l2.allow_reference_patch_table_v2 = true;
    }
  }
  if (c.use_dualzone_150um_stratum) {
    l2.use_dualzone_150um_stratum = true;
  }
  if (!l2.resolved_genotype_aware_tabulated()) {
    return;
  }
  const bool receptor_uses_default =
      (l2.colicin_ligand_conc_mol_m3 == kDefaultB12MolM3);
  if (l2.colicin_receptor == "BtuB" &&
      (rc.has_ligand_b12 || rc.ligand_b12_mol_m3 != kDefaultB12MolM3 ||
       receptor_uses_default)) {
    l2.colicin_ligand_conc_mol_m3 = rc.ligand_b12_mol_m3;
  } else if (is_iron_receptor(l2.colicin_receptor) &&
             (rc.has_ligand_iron ||
              rc.ligand_iron_mol_m3 != kDefaultIronMolM3 ||
              receptor_uses_default)) {
    l2.colicin_ligand_conc_mol_m3 = rc.ligand_iron_mol_m3;
  }
}

Real segment_mucosal_cells(const MucusSegment& seg) {
  return seg.total_exact_mucosal_cells();
}

bool bi_loci_match(const std::vector<BICluster>& a,
                   const std::vector<BICluster>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].toxin_id != b[i].toxin_id ||
        a[i].immunity_id != b[i].immunity_id ||
        a[i].target != b[i].target ||
        a[i].release_mode != b[i].release_mode ||
        std::abs(a[i].pI - b[i].pI) > 1.0e-12) {
      return false;
    }
  }
  return true;
}

bool receptor_arrays_match(const std::array<Real, NUM_RECEPTORS>& a,
                           const std::array<Real, NUM_RECEPTORS>& b) {
  for (size_t i = 0; i < a.size(); ++i) {
    if (std::abs(a[i] - b[i]) > 1.0e-12) return false;
  }
  return true;
}

bool founder_genotype_identical(const Agent& a, const Agent& b) {
  const Real mu_tol =
      1.0e-12 * std::max<Real>(1.0, std::abs(b.mu_max));
  return a.identity.type == b.identity.type &&
         bi_loci_match(a.genome.bi_loci, b.genome.bi_loci) &&
         receptor_arrays_match(a.receptor_expr_base, b.receptor_expr_base) &&
         (a.state == PhenoState::RESISTANT) ==
             (b.state == PhenoState::RESISTANT) &&
         a.genome.cdi_type == b.genome.cdi_type &&
         a.genome.cdi_immunity == b.genome.cdi_immunity &&
         a.genome.has_conjugative_plasmid ==
             b.genome.has_conjugative_plasmid &&
         std::abs(a.mu_max - b.mu_max) <= mu_tol;
}

int founder_genotype_score(const Agent& a, const Agent& ex) {
  int score = 0;
  if (bi_loci_match(a.genome.bi_loci, ex.genome.bi_loci)) {
    score += 1000;
  } else if (a.genome.bi_loci.empty() == ex.genome.bi_loci.empty()) {
    score += 400;
  }
  if (receptor_arrays_match(a.receptor_expr_base, ex.receptor_expr_base)) {
    score += 200;
  }
  if ((a.state == PhenoState::RESISTANT) ==
      (ex.state == PhenoState::RESISTANT)) {
    score += 100;
  }
  if (a.genome.cdi_type == ex.genome.cdi_type &&
      a.genome.cdi_immunity == ex.genome.cdi_immunity) {
    score += 50;
  }
  if (a.genome.has_conjugative_plasmid == ex.genome.has_conjugative_plasmid) {
    score += 25;
  }
  if (a.flags.has_prophage_immunity == ex.flags.has_prophage_immunity &&
      a.flags.has_inducible_prophage == ex.flags.has_inducible_prophage) {
    score += 25;
  }
  const Real mu_tol = 1.0e-12 * std::max<Real>(1.0, std::abs(ex.mu_max));
  if (std::abs(a.mu_max - ex.mu_max) <= mu_tol) {
    score += 20;
  }
  return score;
}

}  // namespace

const std::vector<Layer3HostPreset>& layer3_host_presets() {
  static const std::vector<Layer3HostPreset> kPresets =
      make_layer3_host_presets();
  return kPresets;
}

const Layer3HostPreset* find_layer3_host_preset(std::string_view name) {
  for (const auto& preset : layer3_host_presets()) {
    if (preset.name == name) {
      return &preset;
    }
  }
  return nullptr;
}

namespace {

struct Layer3ScfaCohort {
  std::string_view host_preset;
  Real cecum_mol_m3;
  Real transverse_mol_m3;
  Real descending_mol_m3;
};

// SCFA cohorts are separate from the primary-literature host geometry tuple:
// they declare the microbial-cohort assumption used by the model rather than
// a measured host dimension. Garner 2009 (Infect Immun, DOI:
// 10.1128/iai.01570-08, Results/Fig. 4) reports streptomycin-SPF mouse cecal
// medians acetate 9.4 + propionate 5.4 + butyrate 1.0 = 15.8 mM and untreated
// conventional mouse medians 42.0 + 8.5 + 12.8 = 63.3 mM. The rat conventional
// value is independently consistent with Jakobsdottir 2013 (PLoS ONE, DOI:
// 10.1371/journal.pone.0080476, Tables 2 and 5): the fibre-free low-fat rat
// caecal pool was 90 umol in 1.4 g content, about 64 umol/g. The transverse
// and descending entries keep a declared human-like axial attenuation; no
// regional rodent coefficient was retrieved.
const std::vector<Layer3ScfaCohort>& layer3_scfa_cohorts() {
  static const std::vector<Layer3ScfaCohort> kCohorts = {
      {"murine_consistent", 15.8, 12.0, 10.0},
      {"rat_consistent", 63.3, 50.0, 40.0},
  };
  return kCohorts;
}

const Layer3ScfaCohort* find_layer3_scfa_cohort(std::string_view name) {
  for (const auto& cohort : layer3_scfa_cohorts()) {
    if (cohort.host_preset == name) return &cohort;
  }
  return nullptr;
}

}  // namespace

void apply_layer3_host_preset(Layer3Config& cfg, std::string_view name) {
  const Layer3HostPreset* preset = find_layer3_host_preset(name);
  if (preset == nullptr) {
    throw ConfigError(
        "unknown layer3.host_preset: '" + std::string(name) +
        "' (expected human_mri, murine_consistent, rat_consistent, "
        "porcine_consistent, human_mri_v2, murine_gf_dixenic, "
        "murine_strep_spf, murine_conventional_spf, or carnivore_fast)");
  }
  cfg.host_preset = preset->name;
  cfg.cecum.transit_h = preset->cecum_transit_h;
  cfg.transverse.transit_h = preset->transverse_transit_h;
  cfg.descending.transit_h = preset->descending_transit_h;
  cfg.cecum.lumen_volume_L = preset->cecum_lumen_volume_L;
  cfg.transverse.lumen_volume_L = preset->transverse_lumen_volume_L;
  cfg.descending.lumen_volume_L = preset->descending_lumen_volume_L;
  cfg.cecum.mucosal_area_m2 = preset->cecum_mucosal_area_m2;
  cfg.transverse.mucosal_area_m2 = preset->transverse_mucosal_area_m2;
  cfg.descending.mucosal_area_m2 = preset->descending_mucosal_area_m2;
  cfg.stool_g_per_day = preset->stool_g_per_day;
  cfg.scale_pool_exit_by_area_fraction =
      preset->scale_pool_exit_by_area_fraction;
  cfg.cecum.mucus_accessibility = preset->cecum_mucus_accessibility;
  cfg.transverse.mucus_accessibility = preset->transverse_mucus_accessibility;
  cfg.descending.mucus_accessibility = preset->descending_mucus_accessibility;
  cfg.cecum.has_mucus_accessibility = false;
  cfg.transverse.has_mucus_accessibility = false;
  cfg.descending.has_mucus_accessibility = false;
  cfg.interfaces_v2_mode = preset->is_v2_preset;
  if (preset->is_v2_preset) {
    cfg.cecum.ph = preset->cecum_ph;
    cfg.transverse.ph = preset->transverse_ph;
    cfg.descending.ph = preset->descending_ph;
    cfg.cecum.lumen_carbon_mol_m3 = preset->cecum_lumen_carbon_mol_m3;
    cfg.transverse.lumen_carbon_mol_m3 = preset->transverse_lumen_carbon_mol_m3;
    cfg.descending.lumen_carbon_mol_m3 = preset->descending_lumen_carbon_mol_m3;
    cfg.cecum.outflow_survival = preset->cecum_outflow_survival;
    cfg.transverse.outflow_survival = preset->transverse_outflow_survival;
    cfg.descending.outflow_survival = preset->descending_outflow_survival;
    cfg.cecum.contraction_k0_per_min = preset->cecum_contraction_k0_per_min;
    cfg.transverse.contraction_k0_per_min =
        preset->transverse_contraction_k0_per_min;
    cfg.descending.contraction_k0_per_min =
        preset->descending_contraction_k0_per_min;
    cfg.cecum.background_scfa_mol_m3 = preset->cecum_scfa_mol_m3;
    cfg.transverse.background_scfa_mol_m3 = preset->transverse_scfa_mol_m3;
    cfg.descending.background_scfa_mol_m3 = preset->descending_scfa_mol_m3;
    cfg.cecum.inner_penetration = preset->cecum_inner_penetration;
    cfg.transverse.inner_penetration = preset->transverse_inner_penetration;
    cfg.descending.inner_penetration = preset->descending_inner_penetration;
    cfg.cecum.outer_retention = preset->cecum_outer_retention;
    cfg.transverse.outer_retention = preset->transverse_outer_retention;
    cfg.descending.outer_retention = preset->descending_outer_retention;
    cfg.coupling_mode = preset->default_coupling_mode;
    cfg.mucosal_ph_mode = preset->default_mucosal_ph_mode;
    cfg.mucosal_ph_buffered = preset->mucosal_ph_buffered;
    cfg.f_ecoli = preset->f_ecoli;
    cfg.lumen_k_scale = preset->lumen_k_scale;
    cfg.allow_deprecated_mucus_accessibility = false;
    return;
  }
  cfg.f_ecoli = 1.0;
  cfg.lumen_k_scale = 1.0;
  // Cummings 1987 human fallback before applying a named cohort override.
  cfg.cecum.background_scfa_mol_m3 = 125.0;
  cfg.transverse.background_scfa_mol_m3 = 100.0;
  cfg.descending.background_scfa_mol_m3 = 80.0;
  if (const Layer3ScfaCohort* scfa = find_layer3_scfa_cohort(preset->name);
      scfa != nullptr) {
    cfg.cecum.background_scfa_mol_m3 = scfa->cecum_mol_m3;
    cfg.transverse.background_scfa_mol_m3 = scfa->transverse_mol_m3;
    cfg.descending.background_scfa_mol_m3 = scfa->descending_mol_m3;
  }
}

HostScaleConsistency compute_host_scale_consistency(
    const std::vector<Layer3RegionConfig>& regions, Real stool_g_per_day) {
  HostScaleConsistency out;
  out.stool_g_per_day = stool_g_per_day;
  if (regions.empty()) {
    return out;
  }
  for (const Layer3RegionConfig& rc : regions) {
    out.total_transit_h += rc.transit_h;
    out.total_lumen_volume_L += rc.lumen_volume_L;
    out.total_mucosal_area_m2 += rc.mucosal_area_m2;
  }
  const Layer3RegionConfig& desc_rc = regions.back();
  out.implied_descending_outflow_g_per_day =
      desc_rc.lumen_volume_L * 1000.0 *
      (24.0 / std::max(desc_rc.transit_h, 1e-6));
  out.hydraulic_to_stool_ratio =
      out.implied_descending_outflow_g_per_day /
      std::max(stool_g_per_day, 1e-12);
  out.host_scale_warning =
      out.hydraulic_to_stool_ratio > 20.0 ||
      out.hydraulic_to_stool_ratio < 0.2;
  return out;
}

ColonicChain::ColonicChain() = default;
ColonicChain::~ColonicChain() = default;

uint64_t ColonicChain::mix_seed(uint64_t seed, uint64_t a, uint64_t b) {
  return splitmix64(splitmix64(seed ^ splitmix64(a)) ^ splitmix64(b));
}
uint64_t ColonicChain::mix_seed(uint64_t seed, uint64_t a) {
  return splitmix64(seed ^ splitmix64(a));
}
uint64_t ColonicChain::mix_seed(uint64_t seed, const char* tag) {
  return splitmix64(seed ^ tag_hash(tag));
}

const Layer3RegionConfig& ColonicChain::region_cfg(RegionKind r) const {
  return regions_cfg_[static_cast<size_t>(to_underlying(r))];
}

void ColonicChain::validate_config() const {
  const Layer3Config& c = cfg_->layer3;
  const Layer2Config& l2 = cfg_->layer2;
  if (const auto invalid_probability = [](Real p) {
        return !std::isfinite(p) || p < 0.0 || p > 1.0;
      };
      invalid_probability(l2.reattach_prob_per_transit) ||
      invalid_probability(l2.establish_prob_single) ||
      invalid_probability(l2.crypt.disruption_prob)) {
    throw ConfigError(
        "layer2 reattachment/establishment/crypt-disruption probabilities "
        "out of range");
  }
  if (c.n_patches_per_region <= 0 || c.n_patches_per_region > 0x10000) {
    throw ConfigError("layer3.n_patches_per_region out of range");
  }
  for (const Layer3RegionConfig& rc : regions_cfg_) {
    if (rc.transit_h <= 0.0 || rc.ph <= 0.0 || rc.lumen_volume_L <= 0.0 ||
        rc.contraction_k0_per_min < 0.0 || rc.outflow_survival < 0.0 ||
        rc.outflow_survival > 1.0 || rc.flora_density_cfu_ml <= 0.0 ||
        rc.mucosal_area_m2 <= 0.0 || rc.scalar_mix_h < 0.0 ||
        rc.background_scfa_mol_m3 < 0.0 ||
        !std::isfinite(rc.mucus_accessibility) ||
        rc.mucus_accessibility < 0.0 || rc.mucus_accessibility > 1.0) {
      throw ConfigError("layer3 region profile values out of range");
    }
  }
  if (c.f_edge < 0.0 || c.f_edge > 1.0 || c.reattach_p0 < 0.0 ||
      c.reattach_p0 > 1.0 || c.alpha_hapc_per_min < 0.0 ||
      c.hapc_rate_per_day < 0.0 || c.hapc_antegrade_fraction < 0.0 ||
      c.hapc_antegrade_fraction > 1.0 || c.hapc_day_fraction < 0.0 ||
      c.hapc_day_fraction > 1.0 || c.stool_g_per_day <= 0.0 ||
      c.purge_fraction < 0.0 || c.purge_fraction > 1.0 ||
      c.lumen_seed_cells < 0.0 || c.flatness_bound <= 0.0 ||
      c.lumen_carbon_maintenance_rate < 0.0 ||
      c.lumen_anaerobic_maintenance_factor < 0.0 ||
      !std::isfinite(c.stool_window_s) || c.stool_window_s < 0.0) {
    throw ConfigError("layer3 global parameters out of range");
  }
  if (c.stool_window_s > 0.0 && cfg_->time.bio_dt > 0.0) {
    const Real steps_per_window = c.stool_window_s / cfg_->time.bio_dt;
    const Real nearest_steps = std::round(steps_per_window);
    if (nearest_steps < 1.0 ||
        std::abs(steps_per_window - nearest_steps) >
            1.0e-9 * std::max<Real>(1.0, nearest_steps)) {
      throw ConfigError(
          "layer3.stool_window_s must be an exact positive integer multiple of "
          "time.bio_dt (got stool_window_s=" +
          std::to_string(c.stool_window_s) +
          ", bio_dt=" + std::to_string(cfg_->time.bio_dt) + ")");
    }
  }
  if (!c.host_preset.empty() && find_layer3_host_preset(c.host_preset) == nullptr) {
    throw ConfigError("unknown layer3.host_preset: '" + c.host_preset + "'");
  }
  const auto& audit = cfg_->layer2.audit;
  if (audit.patch_index != -1 && !audit.patch_indices.empty()) {
    throw ConfigError(
        "layer3 cannot specify both layer2.audit.patch_index and "
        "layer2.audit.patch_indices");
  }
  if (audit.patch_index < -1 ||
      audit.patch_index >= c.n_patches_per_region) {
    throw ConfigError("layer2.audit_patch_index out of range for layer3");
  }
  for (size_t i = 0; i < audit.patch_indices.size(); ++i) {
    const Int idx = audit.patch_indices[i];
    if (idx < 0 || idx >= c.n_patches_per_region) {
      throw ConfigError(
          "layer2.audit.patch_indices entry out of range for layer3");
    }
    for (size_t j = 0; j < i; ++j) {
      if (audit.patch_indices[j] == idx) {
        throw ConfigError(
            "layer2.audit.patch_indices contains duplicate patch index");
      }
    }
  }
  if (cfg_->initial_strains.empty()) {
    throw ConfigError("layer3 requires at least one initial_strains entry");
  }
  if (c.cohousing_n_hosts < 1) {
    throw ConfigError("layer3.cohousing_n_hosts must be >= 1");
  }
  if (!std::isfinite(c.coprophagy_transfer_rate_per_day) ||
      c.coprophagy_transfer_rate_per_day < 0.0) {
    throw ConfigError(
        "layer3.coprophagy_transfer_rate_per_day must be finite and >= 0");
  }
  if (!std::isfinite(c.coprophagy_bolus_cells) ||
      c.coprophagy_bolus_cells <= 0.0) {
    throw ConfigError(
        "layer3.coprophagy_bolus_cells must be finite and > 0");
  }
  if (!std::isfinite(c.coprophagy_pellet_halflife_h) ||
      c.coprophagy_pellet_halflife_h <= 0.0) {
    throw ConfigError(
        "layer3.coprophagy_pellet_halflife_h must be finite and > 0");
  }
  if (!c.cohousing_initial_host_strains.empty()) {
    if (c.cohousing_initial_host_strains.size() !=
        static_cast<size_t>(c.cohousing_n_hosts)) {
      throw ConfigError(
          "layer3.cohousing_initial_host_strains length must equal "
          "layer3.cohousing_n_hosts");
    }
    const auto n_strains = static_cast<Int>(cfg_->initial_strains.size());
    for (size_t h = 0; h < c.cohousing_initial_host_strains.size(); ++h) {
      const auto& host_strains = c.cohousing_initial_host_strains[h];
      if (host_strains.empty()) {
        throw ConfigError(
            "layer3.cohousing_initial_host_strains entries must be non-empty");
      }
      for (size_t j = 0; j < host_strains.size(); ++j) {
        const Int sid = host_strains[j];
        if (sid < 0 || sid >= n_strains) {
          throw ConfigError(
              "layer3.cohousing_initial_host_strains index out of range");
        }
        for (size_t k = 0; k < j; ++k) {
          if (host_strains[k] == sid) {
            throw ConfigError(
                "layer3.cohousing_initial_host_strains contains duplicate "
                "strain index for host");
          }
        }
      }
    }
  }
  validate_option_b_layer3_config(*cfg_, regions_cfg_);
  validate_interfaces_v2_config(*cfg_, regions_cfg_);
  validate_ecology_v2_config(*cfg_);
  // Capability limit (ADV-013): with no live patch, legacy tabulated Layer-3
  // executes no mechanism-dynamics parameters; Track C ecology / PatchTableV2
  // whitelists only parameters actively executed by ColicinEcologyEngine.
  if (!audit.has_live_patches()) {
    const CapabilityContext cap_ctx =
        (c.ecology_v2_enabled || c.use_patch_table_v2)
            ? CapabilityContext::TrackCEcologyLayer3
            : CapabilityContext::LegacyTabulatedLayer3;
    if (const auto dead = unexecuted_mechanism_params(*cfg_, cap_ctx);
        !dead.empty()) {
      std::string keys;
      for (const auto& k : dead) {
        keys += " " + k;
      }
      throw ConfigError(
          "layer3 executes no mechanism-dynamics parameters:" + keys +
          ". Founder genotype state still propagates; to execute a "
          "mechanism use a live Simulation.");
    }
  }
}

std::vector<Agent> ColonicChain::seed_lumen_exemplars() const {
  // Luminal seed lineages carry the configured founders' genotypes with
  // region-independent seed tags: the same inoculum genotype is one
  // lineage everywhere it appears. Position is placed at the luminal
  // surface (z = patch_depth_m) so try_deposit onto an Active live patch
  // lands at the receiving domain's outermost grid cell center.
  const Vec3 surface_pos{0.5 * cfg_->layer2.patch_lateral_m,
                         0.5 * cfg_->layer2.patch_lateral_m,
                         cfg_->layer2.patch_depth_m};
  std::vector<Agent> out;
  Int si = 0;
  for (const auto& strain : cfg_->initial_strains) {
    ++si;
    Agent a = Agent::create_default(kSeedMarker | si, strain.type,
                                    surface_pos, strain.mu_max);
    a.genome.lineage_id = a.identity.tag;
    a.genome.parent_id = 0;
    apply_founder_genotype(a, strain, *cfg_);
    mucin_diffusivity::apply_to_founder(a, strain.plasmids, *cfg_);
    out.push_back(std::move(a));
  }
  return out;
}

size_t ColonicChain::resolve_strain_index(const Agent& exemplar) const {
  const size_t n_strains = strain_exemplars_.size();
  if (n_strains == 0) return 0;
  if (constexpr TagID kMarkerMask = static_cast<TagID>(0xFF) << 48;
      (exemplar.identity.tag & kMarkerMask) == kSeedMarker) {
    if (const uint64_t raw =
            static_cast<uint64_t>(exemplar.identity.tag) & 0xFFFFFFFFULL;
        raw >= 1 && raw <= n_strains) {
      return static_cast<size_t>(raw - 1);
    }
  }
  size_t best_idx = 0;
  int best_score = -1;
  for (size_t s = 0; s < n_strains; ++s) {
    if (strain_exemplars_[s].identity.type != exemplar.identity.type) {
      continue;
    }
    const int score = founder_genotype_score(exemplar, strain_exemplars_[s]);
    if (score > best_score) {
      best_score = score;
      best_idx = s;
    }
  }
  return best_score >= 0 ? best_idx : 0;
}

std::vector<Real> ColonicChain::normalize_lumen_strain_weights(
    const LumenCompartment& lumen) const {
  const size_t n_strains = strain_exemplars_.size();
  std::vector weights(n_strains, Real{0.0});
  if (n_strains == 0) return weights;
  Real total = 0.0;
  for (const auto& [id, lin] : lumen.lineages()) {
    (void)id;
    if (lin.count <= 0.0) continue;
    const size_t idx = resolve_strain_index(lin.exemplar);
    weights[idx] += lin.count;
    total += lin.count;
  }
  if (total > 0.0) {
    for (Real& w : weights) {
      w /= total;
    }
  } else {
    const Real uniform = 1.0 / static_cast<Real>(n_strains);
    std::ranges::fill(weights, uniform);
  }
  return weights;
}

void ColonicChain::resolve_common_config(const SimulationConfig& cfg) {
  cfg_ = &cfg;
  const Layer3Config& c = cfg.layer3;

  // S7: per-region values come from the sourced config rows; the
  // sanity arm collapses every row to transverse.
  regions_cfg_.assign({c.cecum, c.transverse, c.descending});
  if (c.uniform_profile) {
    regions_cfg_.assign(kRegionCount, c.transverse);
  }
  for (Layer3RegionConfig& rc : regions_cfg_) {
    if (!rc.has_inner_penetration && rc.inner_penetration == -1.0 &&
        (c.has_inner_penetration || c.inner_penetration >= 0.0)) {
      rc.inner_penetration = c.inner_penetration;
    }
    if (!rc.has_outer_retention && rc.outer_retention == -1.0 &&
        (c.has_outer_retention || c.outer_retention >= 0.0)) {
      rc.outer_retention = c.outer_retention;
    }
    if (!rc.has_deposit_stratum && rc.deposit_stratum == DepositStratum::Outer &&
        (c.has_deposit_stratum || c.deposit_stratum != DepositStratum::Outer)) {
      rc.deposit_stratum = c.deposit_stratum;
    }
    if (!rc.has_ligand_b12 && rc.ligand_b12_mol_m3 == kDefaultB12MolM3 &&
        (c.has_ligand_b12 || c.ligand_b12_mol_m3 != kDefaultB12MolM3)) {
      rc.ligand_b12_mol_m3 = c.ligand_b12_mol_m3;
      rc.has_ligand_b12 = c.has_ligand_b12;
    }
    if (!rc.has_ligand_iron && rc.ligand_iron_mol_m3 == kDefaultIronMolM3 &&
        (c.has_ligand_iron || c.ligand_iron_mol_m3 != kDefaultIronMolM3)) {
      rc.ligand_iron_mol_m3 = c.ligand_iron_mol_m3;
      rc.has_ligand_iron = c.has_ligand_iron;
    }
    if (!rc.has_f_ecoli && rc.f_ecoli == -1.0) {
      rc.f_ecoli = c.f_ecoli;
    }
    if (!rc.has_lumen_k_scale && rc.lumen_k_scale == -1.0) {
      rc.lumen_k_scale = c.lumen_k_scale;
    }
    if (!rc.has_mucosal_ph_buffered && rc.mucosal_ph_buffered == -1.0) {
      rc.mucosal_ph_buffered = c.mucosal_ph_buffered;
    }
    if (!rc.has_k_micro_per_mm2 && rc.k_micro_per_mm2[0] < 0.0) {
      rc.k_micro_per_mm2 = c.k_micro_per_mm2;
    }
  }
  validate_config();

  const Real patch_area_m2 =
      cfg.layer2.patch_lateral_m * cfg.layer2.patch_lateral_m;
  const bool sparse_v2 =
      c.is_interfaces_v2_active() &&
      c.coupling_mode ==
          interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    if (sparse_v2) {
      region_scaling_[idx] = interfaces_v2::compute_focal_exit_scaling(
          effective_region_f_ecoli(r), regions_cfg_[idx].mucosal_area_m2,
          patch_area_m2, c.n_patches_per_region);
    } else {
      const Real area_frac = region_area_fraction(r);
      interfaces_v2::FocalExitScaling legacy_s;
      legacy_s.exit_scale = (area_frac > 0.0) ? (1.0 / area_frac) : 1.0;
      legacy_s.n_active_patches = c.n_patches_per_region;
      legacy_s.small_host_regime = false;
      legacy_s.attach_area_fraction = area_frac;
      legacy_s.macro_density_scale = 1.0;
      region_scaling_[idx] = legacy_s;
    }
  }

  physio_.yield_carbon = cfg.fixes.metabolism.yield_carbon;
  physio_.carbon_cost_factor =
      cfg.chem_env.oxygen.anaerobic_carbon_cost_factor;
  physio_.anaerobic_mu_factor = cfg.chem_env.oxygen.anaerobic_mu_factor;
  physio_.ferm_acid_yield = cfg.chem_env.oxygen.ferm_acid_yield;
  physio_.acid_inhibition_enabled =
      cfg.fixes.metabolism.acid_inhibition_enabled;
  physio_.acid_inhibition_max = cfg.fixes.metabolism.acid_inhibition_max;
  physio_.acid_inhibition_ki = cfg.fixes.metabolism.acid_inhibition_Ki;
  physio_.acetate_pka = cfg.fixes.metabolism.acetate_pKa;
  physio_.carbon_maintenance_rate = c.lumen_carbon_maintenance_rate;
  physio_.anaerobic_maintenance_factor = c.lumen_anaerobic_maintenance_factor;
  // Region 0's luminal inflow boundary reuses its own profile carbon —
  // the ileocecal endpoint of the sourced axial profile.
  physio_.diet_carbon_mol_m3 = regions_cfg_.front().lumen_carbon_mol_m3;

  regions_.clear();
  regions_.resize(kRegionCount);
  strain_exemplars_ = seed_lumen_exemplars();
  if (!c.ecology_v2_enabled && !c.use_patch_table_v2 &&
      strain_exemplars_.size() > 1) {
    for (size_t i = 0; i < strain_exemplars_.size(); ++i) {
      for (size_t j = i + 1; j < strain_exemplars_.size(); ++j) {
        if (founder_genotype_identical(strain_exemplars_[i],
                                       strain_exemplars_[j]) &&
            cfg.initial_strains[i].lysogen_prevalence ==
                cfg.initial_strains[j].lysogen_prevalence &&
            cfg.initial_strains[i].active_inducible_fraction ==
                cfg.initial_strains[j].active_inducible_fraction) {
          throw ConfigError(
              "legacy layer3 cannot distinguish multiple initial_strains with "
              "identical type and founder genotype; assign distinct "
              "strain.type IDs or enable Track C / PatchTableV2");
        }
      }
    }
  }
  region_cfgs_.clear();
  order_.resize(kRegionCount);
  std::iota(order_.begin(), order_.end(), 0);
}

SimulationConfig& ColonicChain::emplace_region_cfg(
    const SimulationConfig& cfg, Int r) {
  const auto i = static_cast<size_t>(r);
  const Layer3Config& c = cfg.layer3;
  SimulationConfig& rcfg = region_cfgs_.emplace_back(cfg);
  // Per-region seed so contraction/init/pool streams are distinct;
  // tag prefix so cell tags cannot collide across regions.
  rcfg.seed = mix_seed(cfg.seed, static_cast<uint64_t>(0x5EED),
                       static_cast<uint64_t>(r));
  rcfg.layer2.tag_prefix = static_cast<TagID>(r + 1) << 56;
  rcfg.layer2.n_patches = c.n_patches_per_region;
  rcfg.layer2.edge_shed_fraction = c.f_edge;
  const Layer3RegionConfig& rc = regions_cfg_[i];
  rcfg.layer2.mucus_accessibility = rc.mucus_accessibility;
  apply_option_b_region_overrides(c, rc, rcfg.layer2);
  if (c.colicin_enabled && !c.ecology_v2_enabled) {
    rcfg.layer2.colicin_enabled = true;
  }
  // Symmetric Layer-2/Layer-3 acid inhibition & PRO-04 pH policy (ADV-006).
  rcfg.layer2.mucosal_acid_inhibition_active =
      cfg.fixes.metabolism.acid_inhibition_enabled;
  rcfg.layer2.mucosal_background_scfa_mol_m3 = rc.background_scfa_mol_m3;
  rcfg.layer2.mucosal_ph_effective =
      (c.mucosal_ph_mode ==
       interfaces_v2::MucosalPhMode::JuxtamucosalHco3Buffered)
          ? rc.mucosal_ph_buffered
          : rc.ph;
  if (c.is_interfaces_v2_active()) {
    rcfg.layer2.use_microcolony_kinetics = true;
    rcfg.layer2.microcolony_lumen_carbon_mol_m3 = rc.lumen_carbon_mol_m3;
    rcfg.layer2.microcolony_k_per_mm2 = rc.k_micro_per_mm2;
    rcfg.layer2.microcolony_k_scale =
        (c.coupling_mode ==
         interfaces_v2::MicroColonyCouplingMode::UniformDilutionDiagnostic)
            ? effective_region_f_ecoli(r)
            : 1.0;
    rcfg.layer2.active_patch_limit =
        (c.coupling_mode ==
             interfaces_v2::MicroColonyCouplingMode::
                 SparseMicroColonyOccupancy &&
         region_scaling_[i].small_host_regime)
            ? region_scaling_[i].n_active_patches
            : -1;
  }
  rcfg.layer2.crypt.supply_mult *= rc.patch_supply_scale;
  rcfg.layer2.exposed_proximal.supply_mult *=
      regions_cfg_[i].patch_supply_scale;
  rcfg.layer2.exposed_distal.supply_mult *=
      regions_cfg_[i].patch_supply_scale;
  rcfg.layer2.timeseries_file.clear();
  rcfg.layer2.provenance_file.clear();
  rcfg.layer2.checkpoint_file.clear();
  rcfg.layer2.checkpoint_final = false;
  return rcfg;
}

Real ColonicChain::region_area_fraction(Int r) const {
  const Real patch_area_m2 =
      cfg_->layer2.patch_lateral_m * cfg_->layer2.patch_lateral_m;
  return std::clamp(
      static_cast<Real>(cfg_->layer3.n_patches_per_region) * patch_area_m2 /
          std::max(1e-12,
                   regions_cfg_[static_cast<size_t>(r)].mucosal_area_m2),
      0.0, 1.0);
}

Real ColonicChain::effective_region_f_ecoli(Int r) const {
  const Layer3RegionConfig& rc = regions_cfg_[static_cast<size_t>(r)];
  return (rc.f_ecoli > 0.0) ? rc.f_ecoli : cfg_->layer3.f_ecoli;
}

bool ColonicChain::is_sparse_v2_active() const {
  return cfg_->layer3.is_interfaces_v2_active() &&
         cfg_->layer3.coupling_mode ==
             interfaces_v2::MicroColonyCouplingMode::SparseMicroColonyOccupancy;
}

Real ColonicChain::applied_exit_scale(Int r) const {
  const auto i = static_cast<size_t>(r);
  if (is_sparse_v2_active()) {
    return region_scaling_[i].exit_scale;
  }
  return cfg_->layer3.scale_pool_exit_by_area_fraction
             ? region_scaling_[i].exit_scale
             : 1.0;
}

void ColonicChain::wire_region(Int r) {
  const auto i = static_cast<size_t>(r);
  RegionState& rs = regions_[i];
  rs.segment->set_allow_empty_survival(true);
  const Real exit_scale = applied_exit_scale(r);
  rs.segment->set_pool_exit_sink(
      [this, i, exit_scale](std::vector<Agent>&& cells) {
        const auto moved = std::move(cells);
        const auto n_cells = static_cast<Real>(moved.size());
        if (n_cells <= 0.0) return;
        regions_[i].lumen.add_cells(moved, exit_scale);
        regions_[i].last_step_mucosal_exits += n_cells;
        if (exit_scale != 1.0) {
          regions_[i].exit_upscale += n_cells * (exit_scale - 1.0);
        }
      });
  rs.segment->set_continuous_pool_exit_sink(
      [this, i, exit_scale](const std::vector<Real>& exited_by_strain) {
        Real total_exited = 0.0;
        const size_t n =
            std::min(exited_by_strain.size(), strain_exemplars_.size());
        for (size_t s = 0; s < n; ++s) {
          const Real count = exited_by_strain[s];
          if (count <= 0.0) continue;
          regions_[i].lumen.add_strain_cells(strain_exemplars_[s],
                                             count * exit_scale);
          total_exited += count;
        }
        if (total_exited <= 0.0) return;
        regions_[i].last_step_mucosal_exits += total_exited;
        if (exit_scale != 1.0) {
          regions_[i].exit_upscale += total_exited * (exit_scale - 1.0);
        }
      });
  rs.segment->set_contraction_rate_per_min(
      regions_cfg_[i].contraction_k0_per_min);
}

void ColonicChain::init(const SimulationConfig& cfg) {
  resolve_common_config(cfg);
  const Layer3Config& c = cfg.layer3;

  std::vector<Agent> active_lumen_exemplars;
  bool has_zero_count_strain = false;
  bool has_pos_count_strain = false;
  for (const auto& src : cfg.initial_strains) {
    if (src.count > 0) has_pos_count_strain = true;
    else has_zero_count_strain = true;
  }
  if (has_pos_count_strain && has_zero_count_strain) {
    for (size_t s = 0; s < cfg.initial_strains.size(); ++s) {
      if (cfg.initial_strains[s].count > 0 && s < strain_exemplars_.size()) {
        active_lumen_exemplars.push_back(strain_exemplars_[s]);
      }
    }
  }
  const std::vector<Agent>& lumen_seed_set =
      active_lumen_exemplars.empty() ? strain_exemplars_
                                     : active_lumen_exemplars;

  for (Int r = 0; r < kRegionCount; ++r) {
    const auto i = static_cast<size_t>(r);
    RegionState& rs = regions_[i];
    rs.next_deposit_tag = (static_cast<TagID>(r + 1) << 56) |
                          kDepositMarker;

    const SimulationConfig& rcfg = emplace_region_cfg(cfg, r);
    rs.segment = std::make_unique<MucusSegment>();
    rs.segment->init(rcfg);
    wire_region(r);
    rs.lumen.init(regions_cfg_[i], lumen_seed_set, c.lumen_seed_cells);
  }

  stool_.clear();
  last_step_stool_by_strain_.clear();
  ecology_v2_.reset();
  if (c.ecology_v2_enabled) {
    auto shared_pt_v2 = load_shared_patch_table_v2(cfg);
    ecology_v2_ = std::make_unique<ColicinEcologyEngine>();
    ecology_v2_->init(cfg, regions_cfg_, std::move(shared_pt_v2));
    sync_from_ecology_v2();
    purged_ = false;
    restored_from_checkpoint_ = false;
    last_hapc_ = {};
    time_ = 0.0;
    step_count_ = 0;
    termination_cause_ = TerminationCause::IncompleteUnknown;
    termination_detail_.clear();
    return;
  }

  ledger_ = {};
  for (Int r = 0; r < kRegionCount; ++r) {
    RegionState& rs = regions_[static_cast<size_t>(r)];
    const Real mucosal_init =
        rs.segment->genotype_aware_tabulated_active()
            ? segment_mucosal_cells(*rs.segment)
            : static_cast<Real>(rs.segment->ledger().initial_cells);
    ledger_.initial_cells += mucosal_init + rs.lumen.total_cells();
    rs.cont_mucosal_births = 0.0;
    rs.cont_mucosal_deaths = 0.0;
    rs.last_shed_to_lumen_rate_per_s = 0.0;
    rs.last_pool_reseed_rate_per_s = 0.0;
    rs.last_colicin_kill_rate_per_s = 0.0;
    rs.last_sos_lysis_rate_per_s = 0.0;
    rs.last_external_arrival_rate_per_s = 0.0;
    rs.last_arrival_strain_weights =
        normalize_lumen_strain_weights(rs.lumen);
  }
  purged_ = false;
  restored_from_checkpoint_ = false;
  last_hapc_ = {};
  time_ = 0.0;
  step_count_ = 0;
  termination_cause_ = TerminationCause::IncompleteUnknown;
  termination_detail_.clear();
}

// ── Step driver ─────────────────────────────────────────────────────────

Real ColonicChain::hapc_rate_per_s(Real time_s) const {
  const Layer3Config& c = cfg_->layer3;
  const Real tod = std::fmod(time_s, 86400.0);
  const Real day_start = c.hapc_day_start_h * 3600.0;
  const bool day = tod >= day_start && tod < day_start + 43200.0;
  const Real per_day =
      day ? c.hapc_rate_per_day * c.hapc_day_fraction
          : c.hapc_rate_per_day * (1.0 - c.hapc_day_fraction);
  return per_day / 43200.0;
}

HapcEvent ColonicChain::draw_hapc(Real dt, Int step_index) const {
  HapcEvent ev;
  const Layer3Config& c = cfg_->layer3;
  RNG draw;
  draw.seed(mix_seed(cfg_->seed, static_cast<uint64_t>(step_index),
                     tag_hash("hapc")));
  if (!draw.bernoulli(hapc_rate_per_s(time_) * dt)) {
    return ev;
  }
  ev.fired = true;
  ev.origin = draw.randint(0, kRegionCount - 1);
  ev.antegrade = draw.bernoulli(c.hapc_antegrade_fraction);
  if (ev.antegrade) {
    for (Int r = ev.origin; r < kRegionCount; ++r) {
      ev.regions[static_cast<size_t>(r)] = true;
    }
  } else {
    for (Int r = 0; r <= ev.origin; ++r) {
      ev.regions[static_cast<size_t>(r)] = true;
    }
  }
  return ev;
}

void ColonicChain::process_reattach(Int r, Real dt,
                                    const LumenStepPlan& plan,
                                    std::map<TagID, Int>& deposited) {
  const auto idx = static_cast<size_t>(r);
  RegionState& rs = regions_[idx];
  const size_t n_strains = cfg_->initial_strains.size();
  std::vector strain_deposited(n_strains, Real{0.0});
  Real total_deposited = 0.0;

  auto finalize_arrival_metrics = [this, &rs, dt, &total_deposited, &strain_deposited]() {
    rs.last_external_arrival_rate_per_s =
        (dt > 0.0) ? (total_deposited / dt) : 0.0;
    if (total_deposited > 0.0) {
      for (Real& w : strain_deposited) {
        w /= total_deposited;
      }
      rs.last_arrival_strain_weights = std::move(strain_deposited);
      return;
    }
    rs.last_arrival_strain_weights =
        normalize_lumen_strain_weights(rs.lumen);
  };

  if (rs.segment->genotype_aware_tabulated_active() &&
      regions_cfg_[idx].deposit_stratum == DepositStratum::Outer) {
    for (const auto& [id, attempts] : plan.reattach_events) {
      if (attempts <= 0) continue;
      const LuminalLineage& lin = rs.lumen.lineages().at(id);
      const size_t s_idx = resolve_strain_index(lin.exemplar);
      const auto count_real = static_cast<Real>(attempts);
      strain_deposited[s_idx] += count_real;
      total_deposited += count_real;
      deposited[id] = attempts;
    }
    if (total_deposited > 0.0) {
      rs.segment->deposit_to_outer_stratum(strain_deposited);
    }
    finalize_arrival_metrics();
    return;
  }

  for (const auto& [id, attempts] : plan.reattach_events) {
    const LuminalLineage& lin = rs.lumen.lineages().at(id);
    Int placed = 0;
    for (Int k = 0; k < attempts; ++k) {
      Agent a = lin.exemplar;
      a.identity.tag = rs.next_deposit_tag++;
      a.genome.parent_id = lin.exemplar.identity.tag;
      // lineage_id unchanged: the reattached cell stays in its lineage.
      const uint64_t key = mix_seed(
          cfg_->seed, static_cast<uint64_t>(step_count_),
          static_cast<uint64_t>(r) * 0x1000003ULL +
              static_cast<uint64_t>(id) +
              static_cast<uint64_t>(k));
      if (rs.segment->try_deposit(std::move(a), key)) {
        ++placed;
      }
    }
    if (placed > 0) {
      deposited[id] = placed;
      const size_t s_idx = resolve_strain_index(lin.exemplar);
      const auto placed_real = static_cast<Real>(placed);
      strain_deposited[s_idx] += placed_real;
      total_deposited += placed_real;
    }
  }
  finalize_arrival_metrics();
}

void ColonicChain::update_region_step_metrics(
    Int r, Real dt, Real pre_mucosal_cells,
    const SegmentEcologySummary& pre_eco, const SegmentLedger& pre_ledger) {
  const auto idx = static_cast<size_t>(r);
  RegionState& rs = regions_[idx];
  const Real inv_dt = (dt > 0.0) ? (1.0 / dt) : 0.0;
  const SegmentLedger& post_ledger = rs.segment->ledger();

  if (rs.segment->genotype_aware_tabulated_active()) {
    const SegmentEcologySummary post_eco = rs.segment->ecology_summary();
    const Real post_mucosal_cells = segment_mucosal_cells(*rs.segment);
    const Real d_sos =
        std::max<Real>(0.0, post_eco.cum_sos_lyses - pre_eco.cum_sos_lyses);
    const Real d_kills = std::max<Real>(
        0.0, post_eco.cum_colicin_kills - pre_eco.cum_colicin_kills);
    const Real d_live_deaths =
        (post_ledger.biological_deaths - pre_ledger.biological_deaths) +
        (post_ledger.pulse_washout - pre_ledger.pulse_washout) +
        (post_ledger.pulse_deaths - pre_ledger.pulse_deaths);
    const Real d_deaths = d_sos + d_kills + std::max<Real>(0.0, d_live_deaths);
    const Real d_exits = rs.last_step_mucosal_exits;
    if (const Real net_births =
            (post_mucosal_cells - pre_mucosal_cells) + d_deaths + d_exits;
        net_births >= 0.0) {
      rs.cont_mucosal_births += net_births;
      rs.cont_mucosal_deaths += d_deaths;
    } else {
      rs.cont_mucosal_deaths += d_deaths - net_births;
    }

    const Layer2Config& l2 = region_cfgs_[idx].layer2;
    const Real k_decay =
        std::numbers::ln2 / std::max<Real>(l2.transit_half_life_s, 1e-12);
    const Real p_est_eff = std::min<Real>(
        1.0, rs.segment->effective_establish_prob_single() *
                 std::max<Real>(1.0, l2.establish_ratio));
    const Real r_pool_reseed =
        k_decay * rs.segment->effective_reattach_prob_per_transit() * p_est_eff;
    const Real pool_mid = 0.5 * (pre_eco.pool_cells + post_eco.pool_cells);
    rs.last_shed_to_lumen_rate_per_s = d_exits * inv_dt;
    rs.last_pool_reseed_rate_per_s = pool_mid * r_pool_reseed;
    rs.last_colicin_kill_rate_per_s = d_kills * inv_dt;
    rs.last_sos_lysis_rate_per_s = d_sos * inv_dt;
    return;
  }

  rs.last_shed_to_lumen_rate_per_s =
      static_cast<Real>(post_ledger.distal_losses - pre_ledger.distal_losses) *
      inv_dt;
  rs.last_pool_reseed_rate_per_s =
      static_cast<Real>(post_ledger.reseeds - pre_ledger.reseeds) * inv_dt;
  rs.last_colicin_kill_rate_per_s =
      static_cast<Real>(post_ledger.toxin_kill_deaths -
                        pre_ledger.toxin_kill_deaths) *
      inv_dt;
  rs.last_sos_lysis_rate_per_s =
      static_cast<Real>(post_ledger.sos_lysis_deaths -
                        pre_ledger.sos_lysis_deaths) *
      inv_dt;
}

bool ColonicChain::step_mucosal_phase(Real dt) {
  const Layer3Config& c = cfg_->layer3;
  // Mucosal phase: every region's segment steps with the HAPC-boosted
  // contraction rate; pool exits are routed into the same region's
  // lumen by the per-region sinks.
  for (const Int idx : order_) {
    const auto u_idx = static_cast<size_t>(idx);
    RegionState& rs = regions_[u_idx];
    const bool genotype_active = rs.segment->genotype_aware_tabulated_active();
    const Real pre_mucosal = segment_mucosal_cells(*rs.segment);
    const SegmentEcologySummary pre_eco =
        genotype_active ? rs.segment->ecology_summary()
                        : SegmentEcologySummary{};
    const SegmentLedger pre_ledger = rs.segment->ledger();
    rs.last_step_mucosal_exits = 0.0;
    rs.segment->set_contraction_rate_per_min(
        regions_cfg_[u_idx].contraction_k0_per_min +
        (last_hapc_.regions[u_idx] ? c.alpha_hapc_per_min : 0.0));
    rs.segment->step(dt);
    if (rs.segment->termination_cause() !=
        TerminationCause::IncompleteUnknown) {
      terminate(rs.segment->termination_cause(),
                std::format("region {} ({}): {}", idx,
                            region_name(static_cast<RegionKind>(idx)),
                            rs.segment->termination_detail()));
      return false;
    }
    update_region_step_metrics(idx, dt, pre_mucosal, pre_eco, pre_ledger);
  }
  return true;
}

void ColonicChain::step_luminal_phase(Real dt) {
  const Layer3Config& c = cfg_->layer3;
  // Luminal phase — two-phase update (G3): all plans are computed
  // against the pre-step snapshot before any state is committed, so
  // region processing order cannot affect the result.
  std::vector<LumenStepPlan> plans(kRegionCount);
  std::vector<LuminalScalars> inflow(kRegionCount);
  inflow[0] = {physio_.diet_carbon_mol_m3, 0.0};
  for (Int r = 1; r < kRegionCount; ++r) {
    inflow[static_cast<size_t>(r)] =
        regions_[static_cast<size_t>(r - 1)].lumen.scalars();
  }
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto u_r = static_cast<size_t>(r);
    const RegionState& rs = regions_[u_r];
    const SegmentObservables obs = rs.segment->observables();
    const Int active_patches =
        std::max<Int>(1, rs.segment->active_focal_patch_count());
    const Real occ = static_cast<Real>(obs.n_occupied_total) /
                     static_cast<Real>(active_patches);
    // Reattachment attempts scale by the focal simulated area fraction
    // paired symmetrically with exit_scale (INTERFACES_V2 §2.3).
    const Real attach_area_fraction = region_scaling_[u_r].attach_area_fraction;
    plans[u_r] = rs.lumen.compute(
        dt, regions_cfg_[u_r], c, physio_, inflow[u_r], occ,
        attach_area_fraction, step_count_, static_cast<int>(r), cfg_->seed);
  }

  // Apply phase: reattach attempts instantiate genotype-exemplar cells
  // into the region's mucosa; upstream outflow arrives at survival.
  for (const Int idx : order_) {
    const auto u_idx = static_cast<size_t>(idx);
    RegionState& rs = regions_[u_idx];
    std::map<TagID, Int> deposited;
    process_reattach(idx, dt, plans[u_idx], deposited);
    const LumenStepPlan* upstream =
        idx > 0 ? &plans[static_cast<size_t>(idx - 1)] : nullptr;
    const Real upstream_survival =
        idx > 0 ? regions_cfg_[static_cast<size_t>(idx - 1)].outflow_survival
                : 0.0;
    rs.lumen.apply(plans[u_idx], upstream, upstream_survival, deposited);
    last_mean_mu_[u_idx] = plans[u_idx].mean_mu_per_s;
    ledger_.luminal_births += plans[u_idx].births;
  }

  // Inter-region transfer bookkeeping: outflow cells that do not
  // survive the trip are luminal deaths; region 2's survivors are
  // stool. Arrivals themselves are added inside apply().
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto u_r = static_cast<size_t>(r);
    const Real out = plans[u_r].outflow_cells;
    const Real surv = regions_cfg_[u_r].outflow_survival;
    ledger_.luminal_deaths += out * (1.0 - surv);
    if (r == kRegionCount - 1) {
      ledger_.stool_exports += out * surv;
      stool_.window_end_s = time_ + dt;
      std::map<Int, Real> step_stool_map;
      for (const auto& [lin_id, pair] : plans[u_r].outflow) {
        const Real exported = pair.first * surv;
        if (exported <= 0.0) continue;
        const auto strain_id =
            static_cast<Int>(resolve_strain_index(pair.second));
        stool_.add_export(lin_id, strain_id, exported, time_ + dt);
        step_stool_map[strain_id] += exported;
      }
      last_step_stool_by_strain_.assign(step_stool_map.begin(),
                                        step_stool_map.end());
    }
  }

  // One-time luminal purge (recovery-kinematics probe).
  if (!purged_ && c.purge_at_s >= 0.0 && time_ + dt > c.purge_at_s) {
    purged_ = true;
    for (RegionState& rs : regions_) {
      ledger_.purged += rs.lumen.purge(c.purge_fraction);
    }
  }
}

void ColonicChain::refresh_mucosal_ledger() {
  ledger_.mucosal_births = 0.0;
  ledger_.mucosal_deaths = 0.0;
  ledger_.mucosal_exit_upscale = 0.0;
  for (const RegionState& rs : regions_) {
    if (rs.segment->genotype_aware_tabulated_active()) {
      ledger_.mucosal_births += rs.cont_mucosal_births;
      ledger_.mucosal_deaths += rs.cont_mucosal_deaths;
    } else {
      ledger_.mucosal_births +=
          static_cast<Real>(rs.segment->ledger().births);
      ledger_.mucosal_deaths +=
          rs.segment->ledger().biological_deaths +
          rs.segment->ledger().pulse_washout +
          rs.segment->ledger().pulse_deaths;
    }
    ledger_.mucosal_exit_upscale += rs.exit_upscale;
  }
}

std::shared_ptr<const layer2::PatchTableV2>
ColonicChain::load_shared_patch_table_v2(const SimulationConfig& cfg) const {
  const Layer3Config& c = cfg.layer3;
  if (!c.use_patch_table_v2) {
    return nullptr;
  }
  if (!c.patch_table_v2_path.empty()) {
    return std::make_shared<const layer2::PatchTableV2>(
        layer2::PatchTableV2::load_and_verify(
            c.patch_table_v2_path, cfg.fixes.metabolism.yield_carbon,
            cfg.fixes.metabolism.acid_inhibition_enabled,
            layer2::PatchTableV2::kReferenceOxygenPresetHash, false,
            cfg.layer2.allow_legacy_v1_schema));
  }
  if (c.allow_reference_patch_table_v2) {
    return std::make_shared<const layer2::PatchTableV2>(
        layer2::PatchTableV2::make_reference_default_for_tests());
  }
  throw ConfigError(
      "layer3.use_patch_table_v2 requires layer3.patch_table_v2_path");
}

void ColonicChain::sync_from_ecology_v2() {
  if (ecology_v2_ == nullptr) return;
  const EcologyLedgerV2& el = ecology_v2_->ledger();
  ledger_ = {};
  ledger_.initial_cells = el.initial_cells;
  ledger_.mucosal_births = el.mucosal_births;
  ledger_.luminal_births = el.luminal_births;
  ledger_.mucosal_exit_upscale = el.mucosal_exit_upscale;
  ledger_.luminal_immigrations = el.luminal_immigrations;
  ledger_.stool_exports = el.stool_exports;
  ledger_.luminal_deaths = el.total_luminal_deaths();
  ledger_.mucosal_deaths = el.total_mucosal_deaths();
  ledger_.purged = el.purged;
  ledger_.mucosal_prophage_deaths = el.mucosal_prophage_deaths;
  ledger_.luminal_prophage_deaths = el.luminal_prophage_deaths;
  ledger_.mucosal_toxin_deaths = el.mucosal_toxin_deaths;
  ledger_.luminal_toxin_deaths = el.luminal_toxin_deaths;
  ledger_.mucosal_sos_deaths = el.mucosal_sos_deaths;
  ledger_.luminal_sos_deaths = el.luminal_sos_deaths;
  ledger_.mutation_conversions = el.mutation_conversions;
  ledger_.colicin_release_lyses_mucosal = el.colicin_release_lyses_mucosal;
  ledger_.colicin_release_lyses_luminal = el.colicin_release_lyses_luminal;
  ledger_.coprophagy_ingested_cells = el.coprophagy_ingested_cells;
  ledger_.coprophagy_exported_cells = el.coprophagy_exported_cells;
  ledger_.compensated_expected_stocks = el.expected_stocks();
  ledger_.has_compensated_expected = el.net_expected_tracked;

  const Agent base_ex =
      strain_exemplars_.empty() ? Agent{} : strain_exemplars_.front();
  const auto& strains = ecology_v2_->registry().strains();
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto idx = static_cast<size_t>(r);
    RegionState& rs = regions_[idx];
    rs.lumen.sync_from_ecology(strains, ecology_v2_->region_luminal_by_strain(r),
                               ecology_v2_->region_lumen_toxin(r), base_ex);
    last_mean_mu_[idx] = ecology_v2_->region_last_mean_mu(r);
    rs.last_shed_to_lumen_rate_per_s = ecology_v2_->region_last_shed_rate(r);
    rs.last_colicin_kill_rate_per_s =
        ecology_v2_->region_last_colicin_kill_rate(r);
    rs.last_sos_lysis_rate_per_s = ecology_v2_->region_last_sos_lysis_rate(r);
  }
}

void ColonicChain::step(Real dt) {
  if (termination_cause_ != TerminationCause::IncompleteUnknown) return;
  last_step_stool_by_strain_.clear();

  if (cfg_->layer3.stool_window_s > 0.0 &&
      time_ - stool_.window_start_s >= cfg_->layer3.stool_window_s - 1.0e-9) {
    stool_.reset_window(time_);
  }

  if (ecology_v2_ != nullptr) {
    const Layer3Config& c = cfg_->layer3;
    ecology_v2_->step(dt, order_);
    last_step_stool_by_strain_ = ecology_v2_->last_step_stool_by_strain();
    stool_.window_end_s = time_ + dt;
    for (const auto& [sid, exported] : last_step_stool_by_strain_) {
      if (exported <= 0.0) continue;
      const TagID lid = kSeedMarker | static_cast<TagID>(sid + 1);
      stool_.add_export(lid, sid, exported, time_ + dt);
    }
    if (!purged_ && c.purge_at_s >= 0.0 && time_ + dt > c.purge_at_s) {
      purged_ = true;
      (void)ecology_v2_->apply_legacy_purge(c.purge_fraction);
    }
    sync_from_ecology_v2();
    if (!ledger_closed()) {
      terminate(TerminationCause::ClosureViolation,
                std::format("track-c chain ledger diverged: stocks {:.6e} vs "
                            "expected {:.6e}",
                            stocks(), ledger_.expected_stocks()));
      return;
    }
    if (stocks() <= 0.0) {
      terminate(TerminationCause::PopulationStop,
                "all cells lost from mucosa and lumen across all regions");
      return;
    }
    time_ += dt;
    ++step_count_;
    return;
  }

  last_hapc_ = draw_hapc(dt, step_count_);
  if (!step_mucosal_phase(dt)) {
    return;
  }
  step_luminal_phase(dt);
  refresh_mucosal_ledger();

  if (!ledger_closed()) {
    terminate(TerminationCause::ClosureViolation,
              std::format("chain ledger diverged: stocks {:.6e} vs "
                          "expected {:.6e}",
                          stocks(), ledger_.expected_stocks()));
    return;
  }

  if (stocks() <= 0.0) {
    terminate(TerminationCause::PopulationStop,
              "all cells lost from mucosa and lumen across all regions");
    return;
  }

  time_ += dt;
  ++step_count_;
}

void ColonicChain::step_macro() {
  const Real bio_dt = cfg_->time.bio_dt;
  const Real macro_dt = cfg_->layer3.ecological_macro_dt_s;
  const Int n_sub =
      (macro_dt > bio_dt)
          ? std::max<Int>(1, static_cast<Int>(std::llround(macro_dt / bio_dt)))
          : 1;
  for (Int s = 0; s < n_sub; ++s) {
    step(bio_dt);
    if (termination_cause_ != TerminationCause::IncompleteUnknown) {
      break;
    }
  }
}

void ColonicChain::inject_coprophagy_cells(Int strain_id,
                                           const StrainSpecV2* donor_spec,
                                           Real count) {
  if (count <= 0.0 || !std::isfinite(count)) return;
  if (ecology_v2_ != nullptr) {
    const StrainSpecV2* spec = donor_spec;
    if (spec == nullptr) {
      spec = ecology_v2_->find_strain(strain_id);
    }
    if (spec == nullptr) {
      throw ConfigError(
          "inject_coprophagy_cells requires valid donor StrainSpecV2");
    }
    ecology_v2_->inject_coprophagy_cells(*spec, count);
    sync_from_ecology_v2();
    return;
  }
  if (strain_id < 0 ||
      static_cast<size_t>(strain_id) >= strain_exemplars_.size()) {
    throw ConfigError("inject_coprophagy_cells strain_id out of range");
  }
  regions_[0].lumen.add_strain_cells(
      strain_exemplars_[static_cast<size_t>(strain_id)], count);
  ledger_.coprophagy_ingested_cells += count;
}

void ColonicChain::record_coprophagy_export(Real count) {
  if (count <= 0.0 || !std::isfinite(count)) return;
  if (ecology_v2_ != nullptr) {
    ecology_v2_->record_coprophagy_export(count);
    ledger_.coprophagy_exported_cells =
        ecology_v2_->ledger().coprophagy_exported_cells;
    return;
  }
  ledger_.coprophagy_exported_cells += count;
}

Real ColonicChain::purge_strain(Int strain_id) {
  if (ecology_v2_ == nullptr) {
    throw ConfigError("purge_strain requires ecology_v2_enabled = true");
  }
  const Real removed = ecology_v2_->purge_strain(strain_id);
  sync_from_ecology_v2();
  return removed;
}

void ColonicChain::immigrate_strain(const StrainSpecV2& spec, Real count) {
  if (ecology_v2_ == nullptr) {
    throw ConfigError("immigrate_strain requires ecology_v2_enabled = true");
  }
  ecology_v2_->immigrate_strain(spec, count);
  sync_from_ecology_v2();
}

void ColonicChain::permute_region_order_for_testing(
    const std::vector<Int>& order) {
  if (order.size() != order_.size()) {
    throw ConfigError("region iteration order has wrong size");
  }
  order_ = order;
}

// ── Observables ──────────────────────────────────────────────────────────

Real ColonicChain::stocks() const {
  if (ecology_v2_ != nullptr) {
    return ecology_v2_->stocks();
  }
  Real s = 0.0;
  for (const RegionState& rs : regions_) {
    s += segment_mucosal_cells(*rs.segment) + rs.lumen.total_cells();
  }
  return s;
}

Real ColonicChain::ledger_rel_err() const {
  const Real expected = ledger_.expected_stocks();
  return std::abs(stocks() - expected) / std::max<Real>(1.0, std::abs(expected));
}

bool ColonicChain::ledger_closed() const {
  if (ecology_v2_ != nullptr) {
    const Real max_rel = restored_from_checkpoint_ ? 1.0e-10 : 1.0e-12;
    return ledger_rel_err() <= max_rel;
  }
  const bool strict_v2 =
      cfg_ != nullptr &&
      (cfg_->layer3.is_interfaces_v2_active() ||
       cfg_->layer3.use_patch_table_v2 ||
       (!regions_.empty() && regions_[0].segment != nullptr &&
        regions_[0].segment->genotype_aware_tabulated_active()));
  if (strict_v2) {
    const Real max_rel = restored_from_checkpoint_ ? 1.0e-10 : 1.0e-12;
    return ledger_rel_err() <= max_rel;
  }
  const Real expected = ledger_.expected_stocks();
  const Real tol = std::max(0.5, std::abs(expected) * 1e-6);
  return std::abs(stocks() - expected) <= tol;
}

LumenObservables ColonicChain::lumen_observables(Int i) const {
  const RegionState& rs = regions_[static_cast<size_t>(i)];
  LumenObservables o;
  o.total_cells = rs.lumen.total_cells();
  o.n_lineages = static_cast<Int>(rs.lumen.lineages().size());
  o.mean_mu_per_s = last_mean_mu_[static_cast<size_t>(i)];
  o.scalars = rs.lumen.scalars();
  return o;
}

Real ColonicChain::stool_cfu_per_g() const {
  const Layer3Config& c = cfg_->layer3;
  if (time_ <= 0.0) return 0.0;
  const Real days = time_ / 86400.0;
  const Real cells_per_day = ledger_.stool_exports / days;
  return cells_per_day / c.stool_g_per_day;
}

interfaces_v2::FocalExitScaling ColonicChain::region_focal_scaling(
    Int i) const {
  return region_scaling_.at(static_cast<size_t>(i));
}

RegionMucosalCouplingObservables ColonicChain::region_coupling_observables(
    Int i) const {
  const auto idx = static_cast<size_t>(i);
  const RegionState& rs = regions_.at(idx);
  const interfaces_v2::FocalExitScaling& sc = region_scaling_.at(idx);
  const Real patch_lat_m = cfg_->layer2.patch_lateral_m;
  const Real patch_area_mm2 = (patch_lat_m * 1.0e3) * (patch_lat_m * 1.0e3);
  const Real patch_vol_ml =
      patch_lat_m * patch_lat_m * cfg_->layer2.patch_depth_m * 1.0e6;
  const Real n_patches_real =
      static_cast<Real>(std::max<Int>(1, cfg_->layer3.n_patches_per_region));

  Int active_patches = 1;
  Int occupied_patches = 0;
  Real patch_cells = 0.0;
  Real f_ecoli = effective_region_f_ecoli(i);
  Real exit_scale = applied_exit_scale(i);

  if (ecology_v2_ != nullptr) {
    active_patches = std::max<Int>(1, ecology_v2_->region_active_patches(i));
    occupied_patches = ecology_v2_->region_occupied_patches(i);
    patch_cells = ecology_v2_->region_mucosal_total(i);
    f_ecoli = ecology_v2_->effective_region_f_ecoli(i);
    exit_scale = ecology_v2_->region_exit_scale(i);
  } else {
    const SegmentObservables obs = rs.segment->observables();
    active_patches = std::max<Int>(1, rs.segment->active_focal_patch_count());
    occupied_patches = obs.n_occupied_total;
    patch_cells = static_cast<Real>(obs.patch_cells);
    if (rs.segment->genotype_aware_tabulated_active()) {
      const SegmentEcologySummary eco = rs.segment->ecology_summary();
      patch_cells = eco.inner_cells + eco.outer_cells;
    }
  }
  const Real focal_cfu_ml =
      (patch_vol_ml > 0.0) ? (patch_cells / (n_patches_real * patch_vol_ml)) : 0.0;

  RegionMucosalCouplingObservables out;
  out.region_name = region_name(static_cast<RegionKind>(i));
  out.f_ecoli = f_ecoli;
  out.exit_scale = exit_scale;
  out.attach_area_fraction = sc.attach_area_fraction;
  out.macro_density_scale = sc.macro_density_scale;
  out.n_active_patches = active_patches;
  out.small_host_regime = sc.small_host_regime;
  out.n_occupied_active_patches = occupied_patches;
  out.active_occupancy_frac = static_cast<Real>(occupied_patches) /
                              static_cast<Real>(active_patches);
  out.local_occupied_density_per_mm2 =
      (occupied_patches > 0 && patch_area_mm2 > 0.0)
          ? ((patch_cells / static_cast<Real>(occupied_patches)) /
             patch_area_mm2)
          : 0.0;
  out.macro_mucosal_cfu_ml = focal_cfu_ml * sc.macro_density_scale;
  out.mucosal_acid_inhibition =
      (ecology_v2_ != nullptr)
          ? (1.0 - ecology_v2_->region_mucosal_acid_factor(i))
          : rs.segment->effective_mucosal_acid_inhibition();
  return out;
}

Real ColonicChain::whole_mucosa_cfu_ml() const {
  Real num = 0.0;
  Real den = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const Real area = regions_cfg_[static_cast<size_t>(r)].mucosal_area_m2;
    const RegionMucosalCouplingObservables cobs = region_coupling_observables(r);
    num += area * cobs.macro_mucosal_cfu_ml;
    den += area;
  }
  return (den > 0.0) ? (num / den) : 0.0;
}

RegionMicroEcologyExport ColonicChain::region_micro_ecology(
    size_t region_idx) const {
  if (region_idx >= regions_.size()) {
    throw ConfigError(std::format(
        "layer3 region_idx {} out of range (size {})",
        region_idx, regions_.size()));
  }
  if (ecology_v2_ != nullptr) {
    const auto r = static_cast<Int>(region_idx);
    RegionMicroEcologyExport out;
    out.region_name = region_name(static_cast<RegionKind>(region_idx));
    const Real patch_lat_mm = cfg_->layer2.patch_lateral_m * 1.0e3;
    out.segment_area_mm2 =
        static_cast<Real>(cfg_->layer3.n_patches_per_region) *
        patch_lat_mm * patch_lat_mm;
    out.cells_by_strain = ecology_v2_->region_mucosal_by_strain(r);
    out.cells_by_lineage = ecology_v2_->region_luminal_by_strain(r);
    const auto& strains = ecology_v2_->registry().strains();
    out.guild_id_by_strain.reserve(strains.size());
    for (const StrainSpecV2& s : strains) {
      out.guild_id_by_strain.push_back(static_cast<uint8_t>(s.guild_id));
    }
    if (ecology_v2_->patch_table_v2_coupled()) {
      out.inner_thickness_um = ecology_v2_->region_inner_thickness_um(r);
      out.outer_thickness_um = ecology_v2_->region_outer_thickness_um(r);
    } else {
      const SegmentEcologySummary seg_eco =
          regions_[region_idx].segment->ecology_summary();
      out.inner_thickness_um = seg_eco.inner_thickness_um;
      out.outer_thickness_um = seg_eco.outer_thickness_um;
    }
    const Real m_tot = ecology_v2_->region_mucosal_total(r);
    const Real inner_frac = ecology_v2_->region_inner_mucus_fraction(r);
    out.strata.inner_cells = m_tot * inner_frac;
    out.strata.outer_cells = m_tot - out.strata.inner_cells;
    if (out.segment_area_mm2 > 0.0) {
      out.strata.inner_density_per_mm2 =
          out.strata.inner_cells / out.segment_area_mm2;
      out.strata.outer_density_per_mm2 =
          out.strata.outer_cells / out.segment_area_mm2;
    }
    if (out.strata.inner_cells > 0.0 && out.inner_thickness_um > 0.0 &&
        out.outer_thickness_um > 0.0) {
      out.strata.outer_to_inner_vol_ratio =
          (out.strata.outer_cells / out.outer_thickness_um) /
          (out.strata.inner_cells / out.inner_thickness_um);
    }
    const Int active_p = std::max<Int>(1, ecology_v2_->region_active_patches(r));
    const Real occ_f =
        static_cast<Real>(ecology_v2_->region_occupied_patches(r)) /
        static_cast<Real>(active_p);
    out.strata.outer_occupancy_frac = occ_f;
    out.strata.inner_occupancy_frac = occ_f * inner_frac;
    out.shed_to_lumen_rate_per_s = ecology_v2_->region_last_shed_rate(r);
    out.colicin_kill_rate_per_s =
        ecology_v2_->region_last_colicin_kill_rate(r);
    out.sos_lysis_rate_per_s = ecology_v2_->region_last_sos_lysis_rate(r);
    out.patch_table_version = ecology_v2_->patch_table_version();
    return out;
  }
  const RegionState& rs = regions_[region_idx];
  const SegmentEcologySummary eco = rs.segment->ecology_summary();

  RegionMicroEcologyExport out;
  out.region_name = region_name(static_cast<RegionKind>(region_idx));
  out.segment_area_mm2 = eco.segment_area_mm2;
  out.inner_thickness_um = eco.inner_thickness_um;
  out.outer_thickness_um = eco.outer_thickness_um;
  out.strata.inner_cells = eco.inner_cells;
  out.strata.outer_cells = eco.outer_cells;
  out.strata.pool_cells = eco.pool_cells;
  out.strata.inner_density_per_mm2 = eco.inner_density_per_mm2;
  out.strata.outer_density_per_mm2 = eco.outer_density_per_mm2;
  if (eco.inner_cells > 0.0 && eco.inner_thickness_um > 0.0 &&
      eco.outer_thickness_um > 0.0) {
    out.strata.outer_to_inner_vol_ratio =
        (eco.outer_cells / eco.outer_thickness_um) /
        (eco.inner_cells / eco.inner_thickness_um);
  }
  out.strata.inner_occupancy_frac = eco.inner_occupancy_frac;
  out.strata.outer_occupancy_frac = eco.outer_occupancy_frac;

  out.cells_by_strain = eco.cells_by_strain;
  out.cells_by_lineage.reserve(rs.lumen.lineages().size());
  for (const auto& [id, lin] : rs.lumen.lineages()) {
    (void)id;
    out.cells_by_lineage.push_back(lin.count);
  }
  if (!cfg_->layer3.guild_id_by_strain.empty()) {
    out.guild_id_by_strain = cfg_->layer3.guild_id_by_strain;
  } else {
    out.guild_id_by_strain.assign(out.cells_by_strain.size(), 0);
  }

  out.shed_to_lumen_rate_per_s = rs.last_shed_to_lumen_rate_per_s;
  out.pool_reseed_rate_per_s = rs.last_pool_reseed_rate_per_s;
  out.colicin_kill_rate_per_s = rs.last_colicin_kill_rate_per_s;
  out.sos_lysis_rate_per_s = rs.last_sos_lysis_rate_per_s;
  out.patch_table_version = eco.patch_table_version;
  out.max_negative_o2_excursions = eco.max_negative_o2_excursions;
  return out;
}

std::vector<RegionMicroEcologyExport>
ColonicChain::export_region_micro_ecology() const {
  std::vector<RegionMicroEcologyExport> exports;
  exports.reserve(regions_.size());
  for (size_t i = 0; i < regions_.size(); ++i) {
    exports.push_back(region_micro_ecology(i));
  }
  return exports;
}

LumenBoundaryState ColonicChain::lumen_boundary_state(
    size_t region_idx) const {
  if (region_idx >= regions_.size()) {
    throw ConfigError(std::format(
        "layer3 region_idx {} out of range (size {})",
        region_idx, regions_.size()));
  }
  const RegionState& rs = regions_[region_idx];
  const Layer3RegionConfig& rc = regions_cfg_[region_idx];
  LumenBoundaryState state;
  state.carbon_conc_mol_m3 = rs.lumen.scalars().carbon_mol_m3;
  state.ligand_b12_mol_m3 = rc.ligand_b12_mol_m3;
  state.ligand_iron_mol_m3 = rc.ligand_iron_mol_m3;
  state.transit_dilution_per_s = 1.0 / (std::max(rc.transit_h, 1e-6) * 3600.0);
  state.external_arrival_rate_per_s = rs.last_external_arrival_rate_per_s;
  if (!rs.last_arrival_strain_weights.empty()) {
    state.arrival_strain_weights = rs.last_arrival_strain_weights;
  } else {
    state.arrival_strain_weights =
        normalize_lumen_strain_weights(rs.lumen);
  }
  state.deposit_stratum = rc.deposit_stratum;
  return state;
}

namespace {

ColicinPhenotype classify_initial_strain_phenotype(
    const SimulationConfig::InitialStrain& src) {
  if (const auto ph = colicin_phenotype_from_string(src.phenotype);
      ph.has_value()) {
    return *ph;
  }
  if (!src.plasmids.empty()) {
    return ColicinPhenotype::Producer;
  }
  return ColicinPhenotype::Neutral;
}

void tally_csr(ColicinPhenotype pheno, Real count, Real& c_out, Real& s_out,
               Real& r_out) {
  if (count <= 0.0) return;
  switch (pheno) {
    case ColicinPhenotype::Producer:
    case ColicinPhenotype::Killer:
      c_out += count;
      break;
    case ColicinPhenotype::Resistant:
      r_out += count;
      break;
    case ColicinPhenotype::Sensitive:
    case ColicinPhenotype::Neutral:
      s_out += count;
      break;
  }
}

uint64_t hash_stool_compartment(uint64_t h, const StoolFluxCompartment& stool) {
  h = hash_combine(h, static_cast<uint64_t>(stool.window_start_s * 1e3));
  h = hash_combine(h, static_cast<uint64_t>(stool.window_end_s * 1e3));
  h = hash_combine(h, static_cast<uint64_t>(stool.total_stool_exports * 1e6));
  for (const auto& [id, cnt] : stool.window_lineage_counts) {
    h = hash_combine(h, static_cast<uint64_t>(id));
    h = hash_combine(h, static_cast<uint64_t>(cnt * 1e6));
  }
  for (const auto& [id, cnt] : stool.cum_lineage_counts) {
    h = hash_combine(h, static_cast<uint64_t>(id) ^ 0x5A5A5A5A5A5A5A5AULL);
    h = hash_combine(h, static_cast<uint64_t>(cnt * 1e6));
  }
  return h;
}

}  // namespace

bool ColonicChain::stool_ledger_consistent() const {
  const Real ref = std::max<Real>(1.0, std::abs(ledger_.stool_exports));
  const Real tol = 1.0e-12 * ref;
  const Real accounted = stool_.cum_total() + stool_.pre_v4_unallocated_exports;
  return std::abs(accounted - ledger_.stool_exports) <= tol &&
         std::abs(stool_.total_stool_exports - ledger_.stool_exports) <= tol;
}

RegionPhenotypeCensus ColonicChain::region_phenotype_census(Int i) const {
  const auto idx = static_cast<size_t>(i);
  RegionPhenotypeCensus out;

  if (ecology_v2_ != nullptr) {
    const auto& strains = ecology_v2_->registry().strains();
    const std::vector<Real> m_by_s = ecology_v2_->region_mucosal_by_strain(i);
    const std::vector<Real> l_by_s = ecology_v2_->region_luminal_by_strain(i);
    const size_t n = strains.size();
    for (size_t s = 0; s < n; ++s) {
      const ColicinPhenotype ph = strains[s].phenotype;
      if (s < m_by_s.size()) {
        tally_csr(ph, m_by_s[s], out.mucosa_c_cells, out.mucosa_s_cells,
                  out.mucosa_r_cells);
      }
      if (s < l_by_s.size()) {
        tally_csr(ph, l_by_s[s], out.lumen_c_cells, out.lumen_s_cells,
                  out.lumen_r_cells);
      }
    }
    const Real m_tot = ecology_v2_->region_mucosal_total(i);
    const Real inner_f = ecology_v2_->region_inner_mucus_fraction(i);
    out.mucosa_inner_cells = m_tot * inner_f;
    out.mucosa_outer_cells = m_tot - out.mucosa_inner_cells;

    for (const auto& [sid, d] : ecology_v2_->region_strain_toxin_deaths(i)) {
      (void)sid;
      out.toxin_kill_deaths_cum += d;
    }
    for (const auto& [sid, d] : ecology_v2_->region_strain_sos_deaths(i)) {
      (void)sid;
      out.sos_lysis_deaths_cum += d;
    }
    for (const auto& [sid, d] : ecology_v2_->region_strain_prophage_deaths(i)) {
      (void)sid;
      out.prophage_lytic_deaths_cum += d;
    }

    if (i == kRegionCount - 1) {
      for (const auto& [sid, cnt] : stool_.window_strain_counts) {
        const ColicinPhenotype ph = ecology_v2_->registry()
                                        .phenotype_of(sid)
                                        .value_or(ColicinPhenotype::Neutral);
        tally_csr(ph, cnt, out.stool_window_c_cells, out.stool_window_s_cells,
                  out.stool_window_r_cells);
      }
    }
    return out;
  }

  const RegionState& rs = regions_.at(idx);
  const size_t n_init = cfg_->initial_strains.size();
  std::vector<ColicinPhenotype> init_phenos;
  init_phenos.reserve(n_init);
  for (const auto& src : cfg_->initial_strains) {
    init_phenos.push_back(classify_initial_strain_phenotype(src));
  }

  if (rs.segment->genotype_aware_tabulated_active()) {
    const SegmentEcologySummary eco = rs.segment->ecology_summary();
    out.mucosa_inner_cells = eco.inner_cells;
    out.mucosa_outer_cells = eco.outer_cells;
    for (size_t s = 0; s < std::min(eco.cells_by_strain.size(), n_init); ++s) {
      tally_csr(init_phenos[s], eco.cells_by_strain[s], out.mucosa_c_cells,
                out.mucosa_s_cells, out.mucosa_r_cells);
    }
    out.toxin_kill_deaths_cum =
        eco.cum_colicin_kills +
        static_cast<Real>(rs.segment->ledger().toxin_kill_deaths);
    out.sos_lysis_deaths_cum =
        eco.cum_sos_lyses +
        static_cast<Real>(rs.segment->ledger().sos_lysis_deaths);
    out.prophage_lytic_deaths_cum =
        static_cast<Real>(rs.segment->ledger().prophage_lytic_deaths);
  } else {
    const Real inner_pen = std::max<Real>(
        0.0, regions_cfg_[idx].inner_penetration >= 0.0
                 ? regions_cfg_[idx].inner_penetration
                 : regions_cfg_[idx].mucus_accessibility);
    const Real outer_ret = std::max<Real>(
        0.0, regions_cfg_[idx].outer_retention >= 0.0
                 ? regions_cfg_[idx].outer_retention
                 : 0.5);
    const Real inner_frac =
        std::clamp(inner_pen / (inner_pen + 1.0 + outer_ret), 0.0, 1.0);
    Real m_tot = 0.0;
    rs.segment->for_each_colonist([&](const Agent& a) {
      const size_t s_idx = resolve_strain_index(a);
      const ColicinPhenotype ph =
          (s_idx < n_init) ? init_phenos[s_idx] : ColicinPhenotype::Neutral;
      tally_csr(ph, 1.0, out.mucosa_c_cells, out.mucosa_s_cells,
                out.mucosa_r_cells);
      m_tot += 1.0;
    });
    out.mucosa_inner_cells = m_tot * inner_frac;
    out.mucosa_outer_cells = m_tot - out.mucosa_inner_cells;
    out.toxin_kill_deaths_cum =
        static_cast<Real>(rs.segment->ledger().toxin_kill_deaths);
    out.sos_lysis_deaths_cum =
        static_cast<Real>(rs.segment->ledger().sos_lysis_deaths);
    out.prophage_lytic_deaths_cum =
        static_cast<Real>(rs.segment->ledger().prophage_lytic_deaths);
  }

  for (const auto& [id, lin] : rs.lumen.lineages()) {
    (void)id;
    const size_t s_idx = resolve_strain_index(lin.exemplar);
    const ColicinPhenotype ph =
        (s_idx < n_init) ? init_phenos[s_idx] : ColicinPhenotype::Neutral;
    tally_csr(ph, lin.count, out.lumen_c_cells, out.lumen_s_cells,
              out.lumen_r_cells);
  }

  if (i == kRegionCount - 1) {
    for (const auto& [sid, cnt] : stool_.window_strain_counts) {
      const ColicinPhenotype ph =
          (sid >= 0 && static_cast<size_t>(sid) < n_init)
              ? init_phenos[static_cast<size_t>(sid)]
              : ColicinPhenotype::Neutral;
      tally_csr(ph, cnt, out.stool_window_c_cells, out.stool_window_s_cells,
                out.stool_window_r_cells);
    }
  }
  return out;
}

uint64_t ColonicChain::fingerprint() const {
  if (ecology_v2_ != nullptr) {
    uint64_t h = ecology_v2_->fingerprint();
    h = hash_stool_compartment(h, stool_);
    h = hash_combine(h, purged_ ? 1ULL : 0ULL);
    return h;
  }
  uint64_t h = 0x9e3779b97f4a7c15ULL;
  for (const RegionState& rs : regions_) {
    h = hash_combine(h, rs.segment->fingerprint());
    h = hash_combine(h, rs.lumen.fingerprint());
    h = hash_combine(h, static_cast<uint64_t>(rs.next_deposit_tag));
  }
  h = hash_combine(h, static_cast<uint64_t>(ledger_.initial_cells * 1e3));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.luminal_births * 1e6));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.mucosal_exit_upscale * 1e6));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.stool_exports * 1e6));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.luminal_deaths * 1e6));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.purged * 1e6));
  h = hash_stool_compartment(h, stool_);
  h = hash_combine(h, purged_ ? 1ULL : 0ULL);
  return h;
}

void ColonicChain::terminate(TerminationCause cause, std::string detail) {
  termination_cause_ = cause;
  termination_detail_ = std::move(detail);
}

}  // namespace gutibm
