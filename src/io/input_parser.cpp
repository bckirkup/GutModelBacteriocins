/* -----------------------------------------------------------------------
   GutIBM – Input parser implementation
   ----------------------------------------------------------------------- */

#include "input_parser.h"
#include "oxygen_presets.h"
#include "species_names.h"
#include "config_json.h"
#include "path_utils.h"
#include "plasmid.h"
#include <iostream>
#include <algorithm>
#include <ranges>
#include "error.h"
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <cstdlib>
#include <array>
#include <cctype>
#include <cmath>
#include <format>
#include <limits>

namespace gutibm {

namespace {

bool strict_config_enabled() {
  const char* env = std::getenv("GUTIBM_STRICT_CONFIG");
  if (!env || env[0] == '\0') return true;
  return env[0] != '0';
}

bool strict_config_requested() {
  const char* env = std::getenv("GUTIBM_STRICT_CONFIG");
  return env != nullptr && env[0] != '\0' && env[0] != '0';
}

void warn_parse_failure(const char* kind,
                        std::string_view key,
                        const std::string& val) {
  if (strict_config_enabled()) {
    throw ConfigError(std::string("invalid config value for key '")
                      + std::string(key) + "'");
  }
  std::cerr << "Warning: config key '" << key << "' has invalid " << kind
            << " value '" << val << "' — using 0\n";
}

void warn_unknown_config_key(std::string_view key) {
  InputParser::handle_unknown_config_key(key);
}

std::string trim_config(std::string_view s) {
  auto start = s.find_first_not_of(" \t\r\n");
  if (start == std::string_view::npos) return "";
  auto end = s.find_last_not_of(" \t\r\n");
  return std::string(s.substr(start, end - start + 1));
}

ReleaseMode parse_release_mode_override(std::string_view key, const std::string& val) {
  std::string mode = trim_config(val);
  std::ranges::transform(mode, mode.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  if (mode == "sos_lysis") return ReleaseMode::SOS_LYSIS;
  if (mode == "phage_lysis") return ReleaseMode::PHAGE_LYSIS;
  if (mode == "continuous") return ReleaseMode::CONTINUOUS;
  throw ConfigError("plasmid override '" + std::string(key)
                    + "' must be sos_lysis, phage_lysis, or continuous");
}

Real parse_config_real(std::string_view key, const std::string& val) {
  const std::string trimmed = trim_config(val);
  if (trimmed.empty()) {
    warn_parse_failure("numeric", key, val);
    return 0.0;
  }
  if (trimmed == "inf" || trimmed == "+inf"
      || trimmed == "infinity" || trimmed == "+infinity") {
    return std::numeric_limits<Real>::infinity();
  }
  if (trimmed == "-inf" || trimmed == "-infinity") {
    return -std::numeric_limits<Real>::infinity();
  }

  try {
    size_t consumed = 0;
    const Real result = std::stod(trimmed, &consumed);
    if (consumed != trimmed.size()) {
      warn_parse_failure("numeric", key, val);
      return 0.0;
    }
    return result;
  } catch (const std::invalid_argument&) {
    warn_parse_failure("numeric", key, val);
    return 0.0;
  } catch (const std::out_of_range&) {
    warn_parse_failure("numeric", key, val);
    return 0.0;
  }
}

Real parse_positive_config_real(std::string_view key, const std::string& val) {
  const Real result = parse_config_real(key, val);
  if (!std::isfinite(result) || result <= 0.0) {
    throw ConfigError("config key '" + std::string(key)
                      + "' must be a finite positive real");
  }
  return result;
}

Int parse_config_int(std::string_view key, const std::string& val) {
  const std::string trimmed = trim_config(val);
  if (trimmed.empty()) {
    warn_parse_failure("integer", key, val);
    return 0;
  }

  try {
    size_t consumed = 0;
    const Int result = std::stoi(trimmed, &consumed);
    if (consumed != trimmed.size()) {
      warn_parse_failure("integer", key, val);
      return 0;
    }
    return result;
  } catch (const std::invalid_argument&) {
    warn_parse_failure("integer", key, val);
    return 0;
  } catch (const std::out_of_range&) {
    warn_parse_failure("integer", key, val);
    return 0;
  }
}

uint64_t parse_config_uint64(std::string_view key, const std::string& val) {
  const std::string trimmed = trim_config(val);
  if (trimmed.empty() || trimmed.front() == '-') {
    warn_parse_failure("unsigned integer", key, val);
    return 0;
  }

  try {
    size_t consumed = 0;
    const uint64_t result = std::stoull(trimmed, &consumed);
    if (consumed != trimmed.size()) {
      warn_parse_failure("unsigned integer", key, val);
      return 0;
    }
    return result;
  } catch (const std::invalid_argument&) {
    warn_parse_failure("unsigned integer", key, val);
    return 0;
  } catch (const std::out_of_range&) {
    warn_parse_failure("unsigned integer", key, val);
    return 0;
  }
}

uint64_t parse_strict_config_uint64(std::string_view key,
                                    const std::string& val) {
  const std::string trimmed = trim_config(val);
  if (trimmed.empty() || trimmed.front() == '-' || trimmed.front() == '+') {
    throw ConfigError("config key '" + std::string(key) +
                      "' must be a non-negative 64-bit integer, got '" + val +
                      "'");
  }
  try {
    size_t consumed = 0;
    const uint64_t result = std::stoull(trimmed, &consumed);
    if (consumed != trimmed.size()) {
      throw ConfigError("config key '" + std::string(key) +
                        "' must be a non-negative 64-bit integer, got '" + val +
                        "'");
    }
    return result;
  } catch (const std::invalid_argument&) {
    throw ConfigError("config key '" + std::string(key) +
                      "' must be a non-negative 64-bit integer, got '" + val +
                      "'");
  } catch (const std::out_of_range&) {
    throw ConfigError("config key '" + std::string(key) +
                      "' out of uint64_t range, got '" + val + "'");
  }
}

Int parse_positive_config_int(std::string_view key, const std::string& val) {
  const Int result = parse_config_int(key, val);
  if (result < 1) {
    throw ConfigError("config key '" + std::string(key)
                      + "' must be an integer at least 1");
  }
  return result;
}

EpithelialBoundaryMode parse_epithelial_boundary_mode(
    std::string_view key, const std::string& value) {
  using enum EpithelialBoundaryMode;
  if (value == "dirichlet") return Dirichlet;
  if (value == "robin") return Robin;
  if (value == "flux") return Flux;
  throw ConfigError(
      "invalid " + std::string(key)
      + ": expected 'dirichlet', 'robin', or 'flux', got '" + value + "'");
}

void configure_epithelial_boundary(
    ChemicalSpec& spec, std::string_view species_name,
    std::string_view boundary_key, const std::string& boundary,
    Real transfer_coeff, Real flux) {
  spec.epithelial_transfer_coeff = transfer_coeff;
  spec.epithelial_flux = flux;
  spec.epithelial_boundary_mode =
      parse_epithelial_boundary_mode(boundary_key, boundary);
  if (spec.epithelial_boundary_mode == EpithelialBoundaryMode::Robin
      && transfer_coeff <= 0.0) {
    throw ConfigError(
        std::string(species_name) + ".epithelial_transfer_coeff must be "
        "positive for Robin epithelial boundary mode");
  }
  if (spec.epithelial_boundary_mode != EpithelialBoundaryMode::Dirichlet
      && spec.z_gradient_enabled) {
    throw ConfigError(
        std::string(species_name)
        + " z-gradient cannot be combined with Robin or flux "
          "epithelial boundary modes");
  }
}

}  // namespace

SimulationConfig InputParser::default_config() {
  SimulationConfig cfg;

  // Default chemical species. Nutrients and small molecules use stable
  // implicit diffusion; bacteriocins remain on the QSSA Green's-function path.
  cfg.chemicals = {
    {species::CARBON,      5.0e-10, 1.0, 5.0e-3, cfg.carbon_boundary_conc, 0.0, true,  25.0e-6, true},
    {species::IRON,        7.0e-10, 1.0, cfg.iron_initial_conc, cfg.iron_boundary_conc, 0.0, false, 25.0e-6, true},
    {species::B12,         5.0e-10, 1.0, cfg.b12_initial_conc, cfg.b12_initial_conc, 0.0, false, 25.0e-6, true},
    {species::BACTERIOCIN_BTUB, 4.0e-11, 10.0, 0.0, 0.0, 1.0e-4, false, 25.0e-6, false},
    {species::BACTERIOCIN_FEPA, 4.0e-11, 10.0, 0.0, 0.0, 1.0e-4, false, 25.0e-6, false},
    {species::BACTERIOCIN_CIRA, 4.0e-11, 10.0, 0.0, 0.0, 1.0e-4, false, 25.0e-6, false},
    {species::BACTERIOCIN_FHUA, 4.0e-11, 10.0, 0.0, 0.0, 1.0e-4, false, 25.0e-6, false},
    {species::ACETATE,     1.2e-9, 1.0, 80.0,   80.0,   0.0, false, 25.0e-6, true},
    {species::ETHANOLAMINE, 1.0e-9, 1.0, 0.5e-3, 0.5e-3, 0.0, false, 25.0e-6, true},
  };

  // VBF mucin z-gradient enabled by default (consistent with carbon gradient)
  cfg.vbf.mucin_z_gradient_enabled = true;
  cfg.vbf.mucin_z_gradient_lambda  = 25.0e-6;

  // Default initial population: resident (B2 phylogroup) + immigrant
  SimulationConfig::InitialStrain resident;
  resident.type       = 1;
  resident.count      = 500;
  resident.mu_max     = 5.5e-4;  // ~30 min doubling in rich media
  resident.plasmids   = {"ColE1", "ColB"};
  resident.conjugative = true;

  SimulationConfig::InitialStrain immigrant;
  immigrant.type       = 2;
  immigrant.count      = 100;
  immigrant.mu_max     = 5.0e-4;
  immigrant.plasmids   = {};
  immigrant.conjugative = false;

  cfg.initial_strains = {resident, immigrant};

  cfg.hdf5.schedule.summary = 1;
  cfg.hdf5.schedule.agents = 5;
  cfg.hdf5.schedule.grid = 0;
  cfg.hdf5.schedule.lineage = 100;
  cfg.hdf5.schedule.genome = 100;
  cfg.hdf5.schedule.provenance = 0;

  // Materialize the default named host before user keys are applied. Without
  // this, a configuration that omits layer3.host_preset is labelled human_mri
  // but silently retains the generic flat-key construction geometry and
  // neutral mucus accessibility. Explicit regional keys still override the
  // preset because they are applied after default_config().
  apply_layer3_host_preset(cfg.layer3, cfg.layer3.host_preset);

  finalize_config(cfg);
  return cfg;
}

namespace {

Int find_chemical_spec(std::vector<ChemicalSpec>& chemicals, std::string_view name) {
  for (Int i = 0; i < static_cast<Int>(chemicals.size()); ++i) {
    if (chemicals[static_cast<size_t>(i)].name == name) return i;
  }
  return -1;
}

bool matching_toxin_transport(const ChemicalSpec& lhs,
                              const ChemicalSpec& rhs) {
  // Exact equality is intentional: lumping one field requires identical
  // transport and decay coefficients, not merely numerically close values.
  return lhs.diff_coeff == rhs.diff_coeff
      && lhs.retardation == rhs.retardation
      && lhs.decay_rate == rhs.decay_rate;
}

void configure_toxin_species(SimulationConfig& cfg) {
  constexpr std::array<const char*, 4> receptor_names = {
      species::BACTERIOCIN_BTUB, species::BACTERIOCIN_FEPA,
      species::BACTERIOCIN_CIRA, species::BACTERIOCIN_FHUA};
  if (cfg.qssa.toxin_lumping != "lumped") return;

  std::array<Int, receptor_names.size()> receptor_indices{};
  Int receptor_count = 0;
  for (size_t i = 0; i < receptor_names.size(); ++i) {
    receptor_indices[i] =
        find_chemical_spec(cfg.chemicals, receptor_names[i]);
    if (receptor_indices[i] >= 0) ++receptor_count;
  }
  if (const Int lumped_idx =
          find_chemical_spec(cfg.chemicals, species::BACTERIOCIN_LUMPED);
      lumped_idx >= 0) {
    if (receptor_count != 0) {
      throw ConfigError(
          "toxin_lumping=lumped cannot combine lumped and receptor fields");
    }
    return;
  }
  if (receptor_count != static_cast<Int>(receptor_names.size())) {
    throw ConfigError(
        "toxin_lumping=lumped requires the four bacteriocin specifications");
  }

  const ChemicalSpec& reference_spec =
      cfg.chemicals[static_cast<size_t>(receptor_indices[0])];
  for (size_t i = 1; i < receptor_indices.size(); ++i) {
    const auto& spec =
        cfg.chemicals[static_cast<size_t>(receptor_indices[i])];
    if (!matching_toxin_transport(spec, reference_spec)) {
      throw ConfigError(
          "toxin_lumping=lumped requires matching diff_coeff, retardation, "
          "and decay_rate for all bacteriocin specifications");
    }
  }

  ChemicalSpec lumped = reference_spec;
  lumped.name = species::BACTERIOCIN_LUMPED;
  std::vector<ChemicalSpec> configured;
  configured.reserve(cfg.chemicals.size() - receptor_names.size() + 1);
  bool inserted = false;
  for (const auto& spec : cfg.chemicals) {
    if (const bool is_receptor =
            std::ranges::find(receptor_names, spec.name)
            != std::end(receptor_names);
        is_receptor) {
      if (!inserted) {
        configured.push_back(lumped);
        inserted = true;
      }
      continue;
    }
    configured.push_back(spec);
  }
  cfg.chemicals = std::move(configured);
}

bool parse_bool_config(std::string_view val) {
  if (val == "1") return true;
  if (val == "0") return false;
  std::string lower;
  lower.reserve(val.size());
  for (char c : val) {
    lower.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
  }
  return lower == "true" || lower == "yes" || lower == "on";
}

void disable_subset_mechanism(SimulationConfig& cfg,
                              std::string_view fix_name,
                              std::string_view audit_name) {
  if (!fix_name.empty()) {
    cfg.disabled_fixes.emplace_back(fix_name);
  }
  cfg.disabled_mechanisms.emplace_back(audit_name);
}

void apply_species_subset(SimulationConfig& cfg) {
  if (cfg.species_subset == "full") {
    cfg.disabled_fixes.clear();
    cfg.disabled_mechanisms.clear();
    return;
  }
  if (cfg.qssa.toxin_lumping == "lumped") {
    throw ConfigError(
        "chemistry.species_subset cannot drop toxin fields while "
        "toxin_lumping=lumped");
  }

  cfg.disabled_fixes.clear();
  cfg.disabled_mechanisms.clear();
  disable_subset_mechanism(cfg, "receptor", "receptor_killing");
  disable_subset_mechanism(cfg, "bacteriocin", "bacteriocin_path");
  disable_subset_mechanism(cfg, "", "qssa_toxin_path");
  if (cfg.species_subset == "carbon_only") {
    disable_subset_mechanism(cfg, "", "oxygen");
    disable_subset_mechanism(cfg, "", "acetate");
    disable_subset_mechanism(cfg, "", "ethanolamine");
    disable_subset_mechanism(cfg, "", "mucin");
    disable_subset_mechanism(cfg, "", "siderophore");
    disable_subset_mechanism(cfg, "", "ferrichrome");
    disable_subset_mechanism(cfg, "", "quorum_sensing");
    disable_subset_mechanism(cfg, "", "motility_aerotaxis");
    disable_subset_mechanism(cfg, "", "motility_mucin_drag");
    disable_subset_mechanism(cfg, "", "motility_ai2_chemotaxis");
    disable_subset_mechanism(cfg, "", "fur_regulation");
    disable_subset_mechanism(cfg, "", "iron_uptake");
    disable_subset_mechanism(cfg, "", "b12_uptake");
    disable_subset_mechanism(cfg, "", "eut_ethanolamine_uptake");
    disable_subset_mechanism(cfg, "", "vbf_iron_sink");
    disable_subset_mechanism(cfg, "", "vbf_dynamic_mucin");
    cfg.chem_env.oxygen.enabled = false;
    cfg.chem_env.acetate.enabled = false;
    cfg.chem_env.mucin.enabled = false;
    cfg.chem_env.siderophore.enabled = false;
    cfg.chem_env.ferrichrome.enabled = false;
    cfg.quorum_sensing.enabled = false;
    cfg.quorum_sensing.ai2_chemotaxis_enabled = false;
    cfg.cell_bio.fur.enabled = false;
    cfg.cell_bio.motility.aerotaxis_enabled = false;
    cfg.cell_bio.motility.mucin_drag_enabled = false;
    cfg.fixes.metabolism.iron_uptake_enabled = false;
    cfg.fixes.metabolism.b12_uptake_enabled = false;
    cfg.fixes.metabolism.eut_enabled = false;
    cfg.vbf.nutrient_sink = 0.0;
    cfg.vbf.use_dynamic_mucin = false;
  }

  std::vector<ChemicalSpec> retained;
  retained.reserve(cfg.chemicals.size());
  for (const auto& spec : cfg.chemicals) {
    const bool keep = cfg.species_subset == "nutrient_only"
        ? (!species::is_toxin_species(spec.name) && spec.name != species::VIRION)
        : spec.name == species::CARBON;
    if (keep) retained.push_back(spec);
  }
  cfg.chemicals = std::move(retained);
}

}  // namespace

namespace {

void validate_mucosal_adhesion_config(SimulationConfig& cfg) {
  auto& adhesion = cfg.mucosal_adhesion;
  if (!std::isfinite(adhesion.site_density_per_m3)
      || adhesion.site_density_per_m3 < 0.0) {
    throw ConfigError(
        "mucosal_adhesion.site_density_per_m3 must be finite and non-negative");
  }
  if (!std::isfinite(adhesion.k_on_per_s) || adhesion.k_on_per_s < 0.0) {
    throw ConfigError(
        "mucosal_adhesion.k_on_per_s must be finite and non-negative");
  }
  if (!std::isfinite(adhesion.k_off_per_s) || adhesion.k_off_per_s < 0.0) {
    throw ConfigError(
        "mucosal_adhesion.k_off_per_s must be finite and non-negative");
  }
  if (!std::isfinite(adhesion.binding_zone_depth_m)
      || adhesion.binding_zone_depth_m < 0.0) {
    throw ConfigError(
        "mucosal_adhesion.binding_zone_depth_m must be finite and non-negative");
  }
  if (adhesion.binding_zone_mode != "inner_mucus"
      && adhesion.binding_zone_mode != "explicit_depth") {
    throw ConfigError(
        "mucosal_adhesion.binding_zone_mode must be 'inner_mucus' or 'explicit_depth'");
  }
  const Real prior_resolved_depth = adhesion.resolved_binding_zone_depth_m;
  adhesion.resolved_binding_zone_depth_m = 0.0;
  if (!adhesion.enabled) return;

  if (adhesion.site_density_per_m3 <= 0.0) {
    throw ConfigError(
        "mucosal_adhesion.site_density_per_m3 must be positive when enabled");
  }
  if (adhesion.k_on_per_s <= 0.0) {
    throw ConfigError(
        "mucosal_adhesion.k_on_per_s must be positive when enabled");
  }
  if (adhesion.k_off_per_s <= 0.0) {
    throw ConfigError(
        "mucosal_adhesion.k_off_per_s must be positive when enabled");
  }
  const Real z_extent = cfg.layer2.enabled
      ? cfg.layer2.patch_depth_m
      : (cfg.domain.hi[2] - cfg.domain.lo[2]);
  if (adhesion.binding_zone_mode == "explicit_depth") {
    if (adhesion.binding_zone_depth_m <= 0.0
        || adhesion.binding_zone_depth_m > z_extent) {
      throw ConfigError(
          "mucosal_adhesion.binding_zone_depth_m must be in (0, z_extent] "
          "when binding_zone_mode is 'explicit_depth'");
    }
    adhesion.resolved_binding_zone_depth_m = adhesion.binding_zone_depth_m;
  } else if (cfg.mucus_dualzone.enabled) {
    if (cfg.mucus_dualzone.inner_thickness_m <= 0.0
        || cfg.mucus_dualzone.inner_thickness_m > z_extent) {
      throw ConfigError(
          "mucosal_adhesion.binding_zone_mode='inner_mucus' requires "
          "mucus_dualzone.inner_thickness_m in (0, z_extent]");
    }
    adhesion.resolved_binding_zone_depth_m =
        cfg.mucus_dualzone.inner_thickness_m;
  } else if (cfg.layer2.enabled) {
    // MucusSegment::live_config_for() pre-resolves stratum-specific inner-mucus
    // depth (30 um Crypt, 100 um Exposed) before Simulation::init(live) calls
    // finalize_config(); preserve valid pre-resolved depths instead of zeroing.
    if (std::isfinite(prior_resolved_depth) && prior_resolved_depth > 0.0) {
      if (prior_resolved_depth > z_extent) {
        throw ConfigError(
            "mucosal_adhesion resolved_binding_zone_depth_m exceeds z_extent");
      }
      adhesion.resolved_binding_zone_depth_m = prior_resolved_depth;
    }
  } else {
    throw ConfigError(
        "mucosal_adhesion.binding_zone_mode='inner_mucus' requires "
        "mucus_dualzone.enabled=true (or set binding_zone_mode='explicit_depth')");
  }
}

void resolve_space_limited_growth_mode(
    SimulationConfig::SpaceLimitedGrowthConfig& space) {
  if (!space.mode.empty()) return;
  if (space.arrest_volume_fraction > 0.0
      && space.arrest_areal_fraction > 0.0) {
    throw ConfigError(
        "space_limited_growth cannot set both arrest_volume_fraction and "
        "arrest_areal_fraction");
  }
  if (space.arrest_areal_fraction > 0.0) {
    space.mode = "projected_2d";
  } else if (space.arrest_volume_fraction > 0.0) {
    space.mode = "volume_3d";
  } else {
    throw ConfigError(
        "space_limited_growth.arrest_volume_fraction must be in (0, 0.64] "
        "when enabled (or set mode='projected_2d' with "
        "arrest_areal_fraction in (0, 0.9069])");
  }
}

void validate_space_limited_growth_config(SimulationConfig& cfg) {
  auto& space = cfg.space_limited_growth;
  constexpr Real kMaxHexArealPacking = 0.9069;
  if (!std::isfinite(space.probe_radius_m) || space.probe_radius_m < 0.0) {
    throw ConfigError(
        "space_limited_growth.probe_radius_m must be finite and non-negative");
  }
  if (!std::isfinite(space.arrest_volume_fraction)
      || space.arrest_volume_fraction < 0.0
      || space.arrest_volume_fraction > 0.64) {
    throw ConfigError(
        "space_limited_growth.arrest_volume_fraction must be finite and in [0, 0.64]");
  }
  if (!std::isfinite(space.arrest_areal_fraction)
      || space.arrest_areal_fraction < 0.0
      || space.arrest_areal_fraction > kMaxHexArealPacking) {
    throw ConfigError(
        "space_limited_growth.arrest_areal_fraction must be finite and in [0, 0.9069]");
  }
  if (!std::isfinite(space.slab_height_m) || space.slab_height_m < 0.0) {
    throw ConfigError(
        "space_limited_growth.slab_height_m must be finite and non-negative");
  }
  if (!space.mode.empty() && space.mode != "volume_3d"
      && space.mode != "projected_2d") {
    throw ConfigError(
        "space_limited_growth.mode must be 'volume_3d' or 'projected_2d'");
  }
  if (!space.enabled) return;

  if (space.probe_radius_m <= 0.0) {
    throw ConfigError(
        "space_limited_growth.probe_radius_m must be positive when enabled");
  }
  resolve_space_limited_growth_mode(space);
  const Real z_extent = cfg.domain.hi[2] - cfg.domain.lo[2];
  const Real x_extent = cfg.domain.hi[0] - cfg.domain.lo[0];
  const Real y_extent = cfg.domain.hi[1] - cfg.domain.lo[1];
  if (space.mode == "projected_2d") {
    if (space.arrest_areal_fraction <= 0.0) {
      throw ConfigError(
          "space_limited_growth.arrest_areal_fraction must be in (0, 0.9069] "
          "when mode='projected_2d'");
    }
    if (space.arrest_volume_fraction > 0.0) {
      throw ConfigError(
          "space_limited_growth.arrest_volume_fraction cannot be set when "
          "mode='projected_2d'");
    }
    if (space.probe_radius_m > 0.5 * x_extent
        || space.probe_radius_m > 0.5 * y_extent) {
      throw ConfigError(
          "space_limited_growth.probe_radius_m must fit inside the configured "
          "lateral domain");
    }
    if (space.slab_height_m > z_extent) {
      throw ConfigError(
          "space_limited_growth.slab_height_m must fit inside the configured z extent");
    }
  } else {
    if (space.arrest_volume_fraction <= 0.0) {
      throw ConfigError(
          "space_limited_growth.arrest_volume_fraction must be in (0, 0.64] when enabled");
    }
    if (space.arrest_areal_fraction > 0.0 || space.slab_height_m > 0.0) {
      throw ConfigError(
          "space_limited_growth.arrest_areal_fraction and slab_height_m "
          "require mode='projected_2d'");
    }
    if (2.0 * space.probe_radius_m > z_extent
        || space.probe_radius_m > 0.5 * x_extent
        || space.probe_radius_m > 0.5 * y_extent) {
      throw ConfigError(
          "space_limited_growth.probe_radius_m must fit inside the configured domain");
    }
  }
  if (space.probe_radius_m > cfg.domain.ghost_width) {
    throw ConfigError(
        "space_limited_growth.probe_radius_m must not exceed "
        "domain.ghost_width: MPI ghost exchange only covers agents within "
        "ghost_width of a slab boundary, so a larger probe radius would "
        "undercount crowding across rank boundaries");
  }
}

}  // namespace

void InputParser::finalize_config(SimulationConfig& cfg) {
  constexpr Real k_z_lambda = 25.0e-6;

  if (cfg.qssa.low_screening_policy != "warn"
      && cfg.qssa.low_screening_policy != "error"
      && cfg.qssa.low_screening_policy != "allow") {
    throw ConfigError(
        "invalid qssa.low_screening_policy: expected 'warn', 'error', "
        "or 'allow'");
  }
  if (cfg.qssa.drift_envelope_policy != "warn"
      && cfg.qssa.drift_envelope_policy != "error"
      && cfg.qssa.drift_envelope_policy != "allow"
      && cfg.qssa.drift_envelope_policy != "auto") {
    throw ConfigError(
        "invalid qssa.drift_envelope_policy: expected 'warn', 'error', "
        "'allow', or 'auto'");
  }
  if (!std::isfinite(cfg.qssa.peclet_z_threshold)
      || cfg.qssa.peclet_z_threshold < 0.0) {
    throw ConfigError(
        "invalid qssa.peclet_z_threshold: must be finite and nonnegative");
  }

  if (cfg.closure.zero_realization_grace_steps < 0) {
    throw ConfigError(
        "closure.zero_realization_grace_steps must be nonnegative");
  }
  if (cfg.closure.reaction_clip_tolerance_fraction < 0.0) {
    throw ConfigError(
        "closure.reaction_clip_tolerance_fraction must be nonnegative");
  }
  if (!std::isfinite(cfg.closure.all_species_clip_to_flux_max)
      || cfg.closure.all_species_clip_to_flux_max < 0.0) {
    throw ConfigError(
        "closure.all_species_clip_to_flux_max must be finite and nonnegative");
  }

  if (cfg.initial_population.anatomic_exclusion_floor < 0.0) {
    throw ConfigError(
        "initial_population.anatomic_exclusion_floor must be nonnegative");
  }
  if (cfg.initial_population.anatomic_exponential_scale <= 0.0) {
    throw ConfigError(
        "initial_population.anatomic_exponential_scale must be positive");
  }
  if (cfg.initial_population.anatomic_outer_extent
      <= cfg.initial_population.anatomic_exclusion_floor) {
    throw ConfigError(
        "initial_population.anatomic_outer_extent must be greater than "
        "anatomic_exclusion_floor");
  }

  if (cfg.initial_population.placement == "anatomic") {
    if (cfg.initial_population.anatomic_exclusion_floor < cfg.domain.lo[2]
        || cfg.initial_population.anatomic_exclusion_floor >= cfg.domain.hi[2]) {
      throw ConfigError(
          "initial_population.anatomic_exclusion_floor must be inside the "
          "domain");
    }
    if (cfg.initial_population.anatomic_outer_extent <= cfg.domain.lo[2]
        || cfg.initial_population.anatomic_outer_extent > cfg.domain.hi[2]) {
      throw ConfigError(
          "initial_population.anatomic_outer_extent must be inside the "
          "domain");
    }
  }

  if (cfg.initial_population.placement == "z_slab") {
    if (cfg.initial_population.z_min < cfg.domain.lo[2]
        || cfg.initial_population.z_min >= cfg.domain.hi[2]) {
      throw ConfigError(
          "initial_population.z_min must be inside the domain");
    }
    if (cfg.initial_population.z_max <= cfg.domain.lo[2]
        || cfg.initial_population.z_max > cfg.domain.hi[2]) {
      throw ConfigError(
          "initial_population.z_max must be inside the domain");
    }
    if (cfg.initial_population.z_min >= cfg.initial_population.z_max) {
      throw ConfigError(
          "initial_population.z_min must be less than z_max");
    }
  }

  apply_species_subset(cfg);

  // Validate secondary private carbon configuration (PR-D3).
  {
    const auto& c2 = cfg.carbon2;
    if (!std::isfinite(c2.boundary_conc) || c2.boundary_conc < 0.0) {
      throw ConfigError(
          "config key 'carbon2.boundary_conc' must be finite and non-negative");
    }
    if (c2.initial_conc.has_value()
        && (!std::isfinite(*c2.initial_conc) || *c2.initial_conc < 0.0)) {
      throw ConfigError(
          "config key 'carbon2.initial_conc' must be finite and non-negative");
    }
    if (!std::isfinite(c2.Km) || c2.Km <= 0.0) {
      throw ConfigError(
          "config key 'carbon2.Km' must be positive and finite");
    }
    if (!std::isfinite(c2.diffusivity) || c2.diffusivity < 0.0) {
      throw ConfigError(
          "config key 'carbon2.diffusivity' must be finite and non-negative");
    }
    (void)parse_epithelial_boundary_mode(
        "carbon2.epithelial_boundary", c2.epithelial_boundary);
    if (!std::isfinite(c2.epithelial_transfer_coeff)
        || c2.epithelial_transfer_coeff < 0.0) {
      throw ConfigError(
          "config key 'carbon2.epithelial_transfer_coeff' must be finite "
          "and non-negative");
    }
    if (!std::isfinite(c2.epithelial_flux)) {
      throw ConfigError(
          "config key 'carbon2.epithelial_flux' must be finite");
    }
  }
  for (const auto& strain : cfg.initial_strains) {
    if (!std::isfinite(strain.can_utilize_carbon2)
        || strain.can_utilize_carbon2 < 0.0
        || strain.can_utilize_carbon2 > 1.0) {
      throw ConfigError(
          "initial_strains[].can_utilize_carbon2 must be finite and in [0, 1]");
    }
  }
  if (cfg.carbon2.enabled) {
    const Real c2_init =
        cfg.carbon2.initial_conc.value_or(cfg.carbon2.boundary_conc);
    const bool c2_diffuses = cfg.carbon2.diffusivity > 0.0;
    const Int idx = find_chemical_spec(cfg.chemicals, species::CARBON2);
    if (idx < 0) {
      cfg.chemicals.emplace_back(
          species::CARBON2, cfg.carbon2.diffusivity, 1.0,
          c2_init, cfg.carbon2.boundary_conc,
          0.0, false, k_z_lambda, c2_diffuses);
    } else {
      auto& spec = cfg.chemicals[static_cast<size_t>(idx)];
      spec.diff_coeff = cfg.carbon2.diffusivity;
      spec.initial_conc = c2_init;
      spec.boundary_conc = cfg.carbon2.boundary_conc;
      spec.z_gradient_enabled = false;
      spec.diffusion_enabled = c2_diffuses;
    }
  } else {
    std::erase_if(cfg.chemicals, [](const ChemicalSpec& spec) {
      return spec.name == species::CARBON2;
    });
  }

  if (cfg.chem_env.oxygen.enabled) {
    const Int idx = find_chemical_spec(cfg.chemicals, species::OXYGEN);
    if (idx < 0) {
      cfg.chemicals.emplace_back(
          species::OXYGEN, cfg.chem_env.oxygen.D_free, 1.0,
          cfg.chem_env.oxygen.epithelial_conc, cfg.chem_env.oxygen.epithelial_conc,
          0.0, true, k_z_lambda, true);
      cfg.chemicals.back().z_gradient_enabled =
          cfg.oxygen_z_gradient_enabled;
    } else {
      auto& spec = cfg.chemicals[static_cast<size_t>(idx)];
      spec.diff_coeff = cfg.chem_env.oxygen.D_free;
      spec.diffusion_enabled = true;
      spec.z_gradient_enabled = cfg.oxygen_z_gradient_enabled;
    }
  }

  if (cfg.chem_env.acetate.enabled) {
    Int idx = find_chemical_spec(cfg.chemicals, species::ACETATE);
    if (idx < 0) {
      cfg.chemicals.emplace_back(
          species::ACETATE, cfg.chem_env.acetate.D_free, 1.0,
          cfg.chem_env.acetate.initial_conc,
          cfg.chem_env.acetate.boundary_conc,
          0.0, false, k_z_lambda, true);
    } else {
      auto& spec = cfg.chemicals[static_cast<size_t>(idx)];
      spec.diff_coeff = cfg.chem_env.acetate.D_free;
      spec.initial_conc = cfg.chem_env.acetate.initial_conc;
      spec.boundary_conc = cfg.chem_env.acetate.boundary_conc;
      spec.diffusion_enabled = true;
    }
  }

  if (cfg.chem_env.mucin.enabled) {
    if (find_chemical_spec(cfg.chemicals, species::MUCIN) < 0) {
      cfg.chemicals.emplace_back(
          species::MUCIN, cfg.chem_env.mucin.D_free, cfg.chem_env.mucin.retardation,
          cfg.chem_env.mucin.initial_conc, cfg.chem_env.mucin.initial_conc,
          0.0, false, k_z_lambda, false);
    }
    cfg.vbf.use_dynamic_mucin = true;
  }

  if (cfg.chem_env.siderophore.enabled) {
    if (find_chemical_spec(cfg.chemicals, species::SIDEROPHORE) < 0) {
      cfg.chemicals.emplace_back(
          species::SIDEROPHORE, cfg.chem_env.siderophore.D_free, 1.0,
          0.0, 0.0, 0.0, false, k_z_lambda, true);
    } else {
      auto& spec = cfg.chemicals[static_cast<size_t>(
          find_chemical_spec(cfg.chemicals, species::SIDEROPHORE))];
      spec.diff_coeff = cfg.chem_env.siderophore.D_free;
      spec.diffusion_enabled = true;
    }
  }

  if (cfg.chem_env.siderophore.enabled
      && find_chemical_spec(cfg.chemicals, species::FERRIC_ENTEROBACTIN) < 0) {
    cfg.chemicals.emplace_back(
        species::FERRIC_ENTEROBACTIN, cfg.chem_env.siderophore.D_free, 1.0,
        0.0, 0.0, 0.0, false, k_z_lambda, true);
  }

  if (cfg.chem_env.ferrichrome.enabled
      && find_chemical_spec(cfg.chemicals, species::FERRICHROME) < 0) {
    cfg.chemicals.emplace_back(
        species::FERRICHROME, 1.0e-10, 1.0,
        cfg.chem_env.ferrichrome.initial_conc,
        cfg.chem_env.ferrichrome.boundary_conc,
        0.0, false, k_z_lambda, true);
  }

  if (!std::isfinite(cfg.culture_dilution_rate)
      || cfg.culture_dilution_rate < 0.0) {
    throw ConfigError(
        "config key 'culture.dilution_rate' must be finite and non-negative");
  }
  if (!std::isfinite(cfg.iron_initial_conc) || cfg.iron_initial_conc < 0.0
      || !std::isfinite(cfg.iron_boundary_conc)
      || cfg.iron_boundary_conc < 0.0) {
    throw ConfigError(
        "iron initial/boundary concentrations must be finite and non-negative");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.sos_lysis_prob)
      || cfg.fixes.bacteriocin.sos_lysis_prob < 0.0
      || cfg.fixes.bacteriocin.sos_lysis_prob > 1.0) {
    throw ConfigError(
        "config key 'sos_lysis_prob' must be finite and in [0, 1]");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.D_free_colicin)
      || cfg.fixes.bacteriocin.D_free_colicin <= 0.0) {
    throw ConfigError(
        "config key 'D_free_colicin' must be positive and finite");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.sos_lysis_delay_mean_s)
      || cfg.fixes.bacteriocin.sos_lysis_delay_mean_s <= 0.0) {
    throw ConfigError(
        "config key 'bacteriocin.sos_lysis_delay_mean_s' must be positive and finite");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.sos_lysis_delay_cv)
      || cfg.fixes.bacteriocin.sos_lysis_delay_cv < 0.0) {
    throw ConfigError(
        "config key 'bacteriocin.sos_lysis_delay_cv' must be finite and non-negative");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.sos_growth_gate_exponent)
      || cfg.fixes.bacteriocin.sos_growth_gate_exponent < 0.0) {
    throw ConfigError(
        "config key 'bacteriocin.sos_growth_gate_exponent' must be finite and non-negative");
  }
  if (!std::isfinite(cfg.fixes.bacteriocin.exogenous_decay_rate)
      || cfg.fixes.bacteriocin.exogenous_decay_rate < 0.0) {
    throw ConfigError(
        "config key 'bacteriocin.exogenous_decay_rate' must be finite and non-negative");
  }
  for (const auto& [toxin_name, conc] : cfg.fixes.bacteriocin.exogenous_conc) {
    if (PlasmidLibrary::find(toxin_name) == nullptr) {
      throw ConfigError(
          "unknown toxin name in bacteriocin.exogenous_conc: " + toxin_name);
    }
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError(
          "config key 'bacteriocin.exogenous_conc." + toxin_name
          + "' must be finite and non-negative");
    }
  }
  if (cfg.fixes.bacteriocin.D_free_colicin_explicit
      || cfg.fixes.bacteriocin.D_free_colicin
             != kDefaultColicinFreeDiffCoeff) {
    cfg.qssa.fallback_diff_coeff = cfg.fixes.bacteriocin.D_free_colicin;
    for (auto& spec : cfg.chemicals) {
      if (species::is_toxin_species(spec.name)) {
        spec.diff_coeff = cfg.fixes.bacteriocin.D_free_colicin;
      }
    }
  }
  if (!std::isfinite(cfg.fixes.metabolism.plasmid_cost_per_locus)
      || cfg.fixes.metabolism.plasmid_cost_per_locus < 0.0
      || !std::isfinite(cfg.fixes.metabolism.plasmid_cost_cap)
      || cfg.fixes.metabolism.plasmid_cost_cap < 0.0
      || cfg.fixes.metabolism.plasmid_cost_cap > 1.0) {
    throw ConfigError(
        "metabolism plasmid cost parameters must be finite, non-negative, and cap <= 1");
  }
  if (!std::isfinite(cfg.fixes.receptor.btuB_competitor_conc)
      || (cfg.fixes.receptor.btuB_competitor_conc < 0.0
          && cfg.fixes.receptor.btuB_competitor_conc != -1.0)) {
    throw ConfigError(
        "config key 'receptor.btub_competitor_conc' must be finite and "
        "non-negative (or -1 to use the B12 field)");
  }
  if (!std::isfinite(cfg.fixes.receptor.b12_free_fraction)
      || cfg.fixes.receptor.b12_free_fraction < 0.0
      || cfg.fixes.receptor.b12_free_fraction > 1.0) {
    throw ConfigError(
        "config key 'receptor.b12_free_fraction' must be finite and in "
        "[0, 1]");
  }
  if (!std::isfinite(cfg.fixes.receptor.corrinoid_analog_kd_ratio)
      || cfg.fixes.receptor.corrinoid_analog_kd_ratio <= 0.0) {
    throw ConfigError(
        "config key 'receptor.corrinoid_analog_kd_ratio' must be positive and finite");
  }

  configure_toxin_species(cfg);

  const Real slab_height = cfg.domain.hi[2] - cfg.domain.lo[2];
  // This is the worst-case screening because both flow components vanish at
  // z_lo, so a source at the epithelial wall is unscreened by lumen flow.
  // Keep the parser guard on sqrt(decay_rate / D_eff) * H rather than using
  // distal or radial lumen velocities.
  for (const auto& spec : cfg.chemicals) {
    if (!species::is_toxin_species(spec.name) || spec.diffusion_enabled) continue;
    const Real d_eff = spec.diff_coeff / spec.retardation;
    const Real k_h = d_eff > 0.0 && spec.decay_rate > 0.0
        ? std::sqrt(spec.decay_rate / d_eff) * slab_height : 0.0;
    if (k_h >= 0.05) continue;
    std::cerr << "Warning: QSSA Green's-function species '" << spec.name
              << "' has negligible slab screening (kH=" << k_h
              << ", require kH >= 0.05); the bounded steady-state image "
                 "series may not converge\n";
    if (strict_config_requested()) {
      throw ConfigError(
          "QSSA Green's-function species '" + spec.name
          + "' has negligible slab screening (kH < 0.05)");
    }
  }

  // Spec 11 — AI-2 autoinducer (no z-gradient; agent-produced only)
  if (cfg.quorum_sensing.enabled) {
    const Int idx = find_chemical_spec(cfg.chemicals, species::AI2);
    if (idx < 0) {
      cfg.chemicals.emplace_back(
          species::AI2, cfg.quorum_sensing.ai2_D_free, 1.0,
          0.0, 0.0, cfg.quorum_sensing.ai2_decay_rate,
          false, k_z_lambda, true);
    } else {
      auto& spec = cfg.chemicals[static_cast<size_t>(idx)];
      spec.diff_coeff = cfg.quorum_sensing.ai2_D_free;
      spec.decay_rate = cfg.quorum_sensing.ai2_decay_rate;
      spec.diffusion_enabled = true;
      spec.z_gradient_enabled = false;
      spec.initial_conc = 0.0;
      spec.boundary_conc = 0.0;
    }
  }

  // Spec 14 (GAP-10) — Temperate prophage config validation & virion field
  {
    const auto& pp = cfg.prophage;
    const auto check_unit = [](std::string_view key, Real value) {
      if (!std::isfinite(value) || value < 0.0 || value > 1.0) {
        throw ConfigError("config key '" + std::string(key)
                          + "' must be finite and in [0, 1]");
      }
    };
    const auto check_nonneg = [](std::string_view key, Real value) {
      if (!std::isfinite(value) || value < 0.0) {
        throw ConfigError("config key '" + std::string(key)
                          + "' must be finite and non-negative");
      }
    };
    const auto check_pos = [](std::string_view key, Real value) {
      if (!std::isfinite(value) || value <= 0.0) {
        throw ConfigError("config key '" + std::string(key)
                          + "' must be a finite positive real");
      }
    };
    check_unit("prophage.lysogen_prevalence_init", pp.lysogen_prevalence_init);
    check_unit("prophage.active_inducible_fraction",
               pp.active_inducible_fraction);
    check_nonneg("prophage.k_spont", pp.k_spont);
    check_nonneg("prophage.k_max_damage", pp.k_max_damage);
    check_pos("prophage.K_damage", pp.K_damage);
    check_pos("prophage.K_occ_nuclease", pp.K_occ_nuclease);
    check_pos("prophage.hill_n", pp.hill_n);
    check_nonneg("prophage.damage_stimulus", pp.damage_stimulus);
    check_nonneg("prophage.nuclease_damage_weight", pp.nuclease_damage_weight);
    check_nonneg("prophage.ros_hazard_scale", pp.ros_hazard_scale);
    check_nonneg("prophage.lysis_delay_s", pp.lysis_delay_s);
    check_nonneg("prophage.virion_burst_size", pp.virion_burst_size);
    check_nonneg("prophage.D_virion", pp.D_virion);
    if (!std::isfinite(pp.virion_retardation) || pp.virion_retardation < 1.0) {
      throw ConfigError(
          "config key 'prophage.virion_retardation' must be finite and >= 1");
    }
    check_nonneg("prophage.k_virion_decay", pp.k_virion_decay);
    check_nonneg("prophage.virion_washout_scale", pp.virion_washout_scale);
    check_nonneg("prophage.k_adsorb", pp.k_adsorb);
    check_unit("prophage.p_lysogeny", pp.p_lysogeny);
    if (!pp.adsorption_receptor.empty() && pp.adsorption_receptor != "none"
        && !receptor_type_from_name(pp.adsorption_receptor).has_value()) {
      throw ConfigError("unknown prophage.adsorption_receptor: '"
                        + pp.adsorption_receptor + "'");
    }
    for (const auto& strain : cfg.initial_strains) {
      if (!std::isfinite(strain.growth_rate_multiplier)
          || strain.growth_rate_multiplier <= 0.0) {
        throw ConfigError(
            "initial_strains[].growth_rate_multiplier must be positive and finite");
      }
      if (strain.lysogen_prevalence.has_value()) {
        check_unit("initial_strains[].lysogen_prevalence",
                   *strain.lysogen_prevalence);
      }
      if (strain.active_inducible_fraction.has_value()) {
        check_unit("initial_strains[].active_inducible_fraction",
                   *strain.active_inducible_fraction);
      }
    }
    if (pp.enabled && cfg.species_subset == "full") {
      const Int idx = find_chemical_spec(cfg.chemicals, species::VIRION);
      if (idx < 0) {
        ChemicalSpec spec;
        spec.name = species::VIRION;
        spec.diff_coeff = pp.D_virion;
        spec.retardation = pp.virion_retardation;
        spec.initial_conc = 0.0;
        spec.boundary_conc = 0.0;
        spec.decay_rate = pp.k_virion_decay;
        spec.z_gradient_enabled = false;
        spec.z_gradient_lambda = k_z_lambda;
        spec.diffusion_enabled = true;
        spec.epithelial_boundary_mode = EpithelialBoundaryMode::Flux;
        spec.epithelial_flux = 0.0;
        cfg.chemicals.push_back(std::move(spec));
      } else {
        auto& spec = cfg.chemicals[static_cast<size_t>(idx)];
        spec.diff_coeff = pp.D_virion;
        spec.retardation = pp.virion_retardation;
        spec.initial_conc = 0.0;
        spec.boundary_conc = 0.0;
        spec.decay_rate = pp.k_virion_decay;
        spec.z_gradient_enabled = false;
        spec.diffusion_enabled = true;
        spec.epithelial_boundary_mode = EpithelialBoundaryMode::Flux;
        spec.epithelial_flux = 0.0;
      }
    }
  }

  auto& metabolism = cfg.fixes.metabolism;
  if (metabolism.uptake_limit == "none") {
    metabolism.uptake_limit_mode = UptakeLimitMode::None;
  } else if (metabolism.uptake_limit == "sherwood") {
    metabolism.uptake_limit_mode = UptakeLimitMode::Sherwood;
  } else if (metabolism.uptake_limit == "voxel") {
    metabolism.uptake_limit_mode = UptakeLimitMode::Voxel;
  } else if (metabolism.uptake_limit == "delivery") {
    metabolism.uptake_limit_mode = UptakeLimitMode::Delivery;
  } else {
    throw ConfigError(
        "invalid uptake_limit: expected 'none', 'sherwood', 'voxel', or "
        "'delivery', got '"
        + metabolism.uptake_limit + "'");
  }
  if (cfg.carbon_bulk_chemostat_mode
      && (metabolism.uptake_limit_mode == UptakeLimitMode::Voxel
          || metabolism.uptake_limit_mode == UptakeLimitMode::Sherwood)) {
    throw ConfigError(
        "carbon.bulk_chemostat_mode=true does not support spatial "
        "metabolism.uptake_limit modes 'voxel' or 'sherwood'; use 'none' "
        "or 'delivery'");
  }
  if (metabolism.delivery_far_field_radius < 0.0) {
    throw ConfigError(
        "metabolism.delivery_far_field_radius must be non-negative");
  }

  {
    const auto& retention = cfg.mucosal_retention;
    if (!std::isfinite(retention.inward_velocity_m_per_s)
        || retention.inward_velocity_m_per_s < 0.0) {
      throw ConfigError(
          "mucosal_retention.inward_velocity_m_per_s must be finite and non-negative");
    }
    if (!std::isfinite(retention.depth_m) || retention.depth_m < 0.0) {
      throw ConfigError(
          "mucosal_retention.depth_m must be finite and non-negative");
    }
    const Real z_extent = cfg.domain.hi[2] - cfg.domain.lo[2];
    if (retention.enabled) {
      if (retention.inward_velocity_m_per_s <= 0.0) {
        throw ConfigError(
            "mucosal_retention.inward_velocity_m_per_s must be positive when enabled");
      }
      if (retention.depth_m <= 0.0) {
        throw ConfigError(
            "mucosal_retention.depth_m must be positive when enabled");
      }
      if (retention.depth_m > z_extent) {
        throw ConfigError(
            "mucosal_retention.depth_m must fit inside the configured z extent");
      }
    }
  }
  if (cfg.mucosal_retention.enabled && cfg.mucosal_adhesion.enabled) {
    throw ConfigError(
        "mucosal_retention and mucosal_adhesion are mutually exclusive; "
        "enable at most one");
  }
  validate_mucosal_adhesion_config(cfg);
  validate_space_limited_growth_config(cfg);
  if (cfg.gpu.enabled
      && (cfg.mucosal_retention.enabled || cfg.mucosal_adhesion.enabled
          || cfg.space_limited_growth.enabled)) {
    throw ConfigError(
        "mucosal_retention, mucosal_adhesion, and space_limited_growth are "
        "CPU-only mechanisms; disable gpu.enabled or omit these mechanisms");
  }

  if (cfg.chemistry_decomposition == "slab"
      && metabolism.delivery_far_field_radius > 0.0) {
    throw ConfigError(std::format(
        "metabolism.delivery_far_field_radius={:f}"
        " is unsupported for regularized delivery deposition in slab "
        "chemistry; slab configurations must set "
        "metabolism.delivery_far_field_radius = 0.0 to opt into the "
        "grid-dependent single-voxel delivery model",
        metabolism.delivery_far_field_radius));
  }
  if (!std::isfinite(cfg.memory.max_host_chemical_gb)
      || cfg.memory.max_host_chemical_gb < 0.0) {
    throw ConfigError(
        "memory.max_host_chemical_gb must be finite and non-negative");
  }
  if (cfg.memory.replicated_oom_policy != "error"
      && cfg.memory.replicated_oom_policy != "auto_slab"
      && cfg.memory.replicated_oom_policy != "warn") {
    throw ConfigError(
        "invalid memory.replicated_oom_policy: expected 'error', "
        "'auto_slab', or 'warn', got '"
        + cfg.memory.replicated_oom_policy + "'");
  }
  if (cfg.chem_env.oxygen.respiration_driver != "ambient"
      && cfg.chem_env.oxygen.respiration_driver != "funded") {
    throw ConfigError(
        "invalid oxygen.respiration_driver: expected 'ambient' or "
        "'funded', got '"
        + cfg.chem_env.oxygen.respiration_driver + "'");
  }
  cfg.chem_env.oxygen.respiration_driver_mode =
      cfg.chem_env.oxygen.respiration_driver == "funded"
          ? RespirationDriver::Funded : RespirationDriver::Ambient;
  if (cfg.chem_env.oxygen.respiration_driver_mode == RespirationDriver::Funded
      && (!cfg.chem_env.oxygen.delivery_uptake_enabled
          || metabolism.uptake_limit_mode != UptakeLimitMode::Delivery)) {
    throw ConfigError(
        R"(oxygen.respiration_driver="funded" requires )"
        "oxygen.delivery_uptake_enabled=true and "
        "metabolism.uptake_limit=\"delivery\"");
  }
  if (cfg.chem_env.oxygen.ros_driver != "ambient"
      && cfg.chem_env.oxygen.ros_driver != "funded") {
    throw ConfigError(
        "invalid oxygen.ros_driver: expected 'ambient' or 'funded', got '"
        + cfg.chem_env.oxygen.ros_driver + "'");
  }
  cfg.chem_env.oxygen.ros_driver_mode =
      cfg.chem_env.oxygen.ros_driver == "funded"
          ? RosDriver::Funded : RosDriver::Ambient;
  if (cfg.chem_env.oxygen.ros_driver_mode == RosDriver::Funded
      && (!cfg.chem_env.oxygen.delivery_uptake_enabled
          || metabolism.uptake_limit_mode != UptakeLimitMode::Delivery)) {
    throw ConfigError(
        R"(oxygen.ros_driver="funded" requires )"
        "oxygen.delivery_uptake_enabled=true and "
        "metabolism.uptake_limit=\"delivery\"");
  }
  if (cfg.chem_env.oxygen.ros_driver_mode == RosDriver::Funded
      && (cfg.chem_env.oxygen.k_ROS_respiratory > 0.0)
          == (cfg.chem_env.oxygen.k_ROS_funded > 0.0)) {
    if (cfg.chem_env.oxygen.k_ROS_respiratory > 0.0) {
      throw ConfigError(
          "oxygen.ros_driver=\"funded\" requires exactly one of "
          "oxygen.k_ROS_respiratory or oxygen.k_ROS_funded to be positive; "
          "both are set and the normalization is ambiguous");
    }
    throw ConfigError(
        "oxygen.ros_driver=\"funded\" requires exactly one of "
        "oxygen.k_ROS_respiratory or oxygen.k_ROS_funded to be positive; "
        "neither key is positive");
  }
  if (cfg.chem_env.oxygen.delivery_uptake_enabled
      && metabolism.uptake_limit_mode != UptakeLimitMode::Delivery) {
    throw ConfigError(
        "oxygen.delivery_uptake_enabled=true requires "
        "metabolism.uptake_limit=\"delivery\"");
  }
  for (auto& spec : cfg.chemicals) {
    spec.delivery_enabled = false;
  }
  if (metabolism.uptake_limit_mode == UptakeLimitMode::Delivery) {
    if (const Int carbon =
            find_chemical_spec(cfg.chemicals, species::CARBON);
        carbon >= 0) {
      cfg.chemicals[static_cast<size_t>(carbon)].delivery_enabled =
          !cfg.carbon_bulk_chemostat_mode;
    }
    if (cfg.carbon2.enabled) {
      if (const Int carbon2 =
              find_chemical_spec(cfg.chemicals, species::CARBON2);
          carbon2 >= 0) {
        cfg.chemicals[static_cast<size_t>(carbon2)].delivery_enabled =
            !cfg.carbon_bulk_chemostat_mode;
      }
    }
    if (cfg.chem_env.oxygen.delivery_uptake_enabled) {
      const Int oxygen = find_chemical_spec(cfg.chemicals, species::OXYGEN);
      if (oxygen >= 0) {
        cfg.chemicals[static_cast<size_t>(oxygen)].delivery_enabled = true;
      }
    }
  }
  {
    const auto& mdz = cfg.mucus_dualzone;
    if (!std::isfinite(mdz.inner_thickness_m) || mdz.inner_thickness_m < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.inner_thickness_m' must be finite and "
          "non-negative");
    }
    if (!std::isfinite(mdz.inner_penetration) || mdz.inner_penetration < 0.0
        || mdz.inner_penetration > 1.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.inner_penetration' must be finite and "
          "in [0, 1]");
    }
    if (!std::isfinite(mdz.outer_radial_turnover_per_s)
        || mdz.outer_radial_turnover_per_s < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.outer_radial_turnover_per_s' must be "
          "finite and non-negative");
    }
    if (!std::isfinite(mdz.lumen_top_carbon_conc_mol_m3)
        || mdz.lumen_top_carbon_conc_mol_m3 < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.lumen_top_carbon_conc_mol_m3' must be "
          "finite and non-negative");
    }
    if (!std::isfinite(mdz.lumen_top_carbon_transfer_m_per_s)
        || mdz.lumen_top_carbon_transfer_m_per_s < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.lumen_top_carbon_transfer_m_per_s' must "
          "be finite and non-negative");
    }
    const Real mucus_depth = cfg.layer2.enabled || cfg.layer3.enabled
        ? cfg.layer2.patch_depth_m
        : cfg.domain.hi[2] - cfg.domain.lo[2];
    if (mdz.enabled && mdz.inner_thickness_m >= mucus_depth) {
      throw ConfigError(
          "mucus_dualzone.enabled requires mucus domain z-depth greater than "
          "mucus_dualzone.inner_thickness_m");
    }
  }
  if (const Int carbon_idx =
          find_chemical_spec(cfg.chemicals, species::CARBON);
      carbon_idx >= 0) {
    auto& carbon = cfg.chemicals[static_cast<size_t>(carbon_idx)];
    carbon.bulk_chemostat_mode = cfg.carbon_bulk_chemostat_mode;
    if (cfg.carbon_initial_conc.has_value()) {
      if (!std::isfinite(*cfg.carbon_initial_conc)
          || *cfg.carbon_initial_conc < 0.0) {
        throw ConfigError(
            "config key 'carbon.initial_conc' must be finite and non-negative");
      }
      carbon.initial_conc = *cfg.carbon_initial_conc;
    }
    if (cfg.carbon_bulk_chemostat_mode) {
      if (!std::isfinite(cfg.carbon_boundary_conc)
          || cfg.carbon_boundary_conc < 0.0) {
        throw ConfigError(
            "carbon.boundary_conc must be finite and non-negative in "
            "carbon.bulk_chemostat_mode");
      }
      if (carbon.z_gradient_enabled) {
        throw ConfigError(
            "carbon.bulk_chemostat_mode cannot be combined with "
            "carbon_z_gradient=true");
      }
    }
    configure_epithelial_boundary(
        carbon, "carbon", "carbon.epithelial_boundary",
        cfg.carbon_epithelial_boundary,
        cfg.carbon_epithelial_transfer_coeff, cfg.carbon_epithelial_flux);
    if (cfg.mucus_dualzone.lumen_top_carbon_robin) {
      if (carbon.z_gradient_enabled) {
        throw ConfigError(
            "mucus_dualzone.lumen_top_carbon_robin cannot be combined with "
            "carbon_z_gradient=true");
      }
      carbon.luminal_robin_enabled = true;
      carbon.luminal_boundary_conc =
          cfg.mucus_dualzone.lumen_top_carbon_conc_mol_m3;
      carbon.luminal_transfer_coeff =
          cfg.mucus_dualzone.lumen_top_carbon_transfer_m_per_s;
    } else {
      carbon.luminal_robin_enabled = false;
      carbon.luminal_boundary_conc = 0.0;
      carbon.luminal_transfer_coeff = 0.0;
    }
  }
  if (cfg.carbon2.enabled) {
    if (!cfg.carbon_bulk_chemostat_mode && cfg.carbon2.diffusivity <= 0.0) {
      throw ConfigError(
          "carbon2.diffusivity must be positive when carbon2.enabled=true "
          "outside carbon.bulk_chemostat_mode");
    }
    if (const Int carbon2_idx =
            find_chemical_spec(cfg.chemicals, species::CARBON2);
        carbon2_idx >= 0) {
      auto& c2 = cfg.chemicals[static_cast<size_t>(carbon2_idx)];
      c2.bulk_chemostat_mode = cfg.carbon_bulk_chemostat_mode;
      c2.initial_conc =
          cfg.carbon2.initial_conc.value_or(cfg.carbon2.boundary_conc);
      c2.boundary_conc = cfg.carbon2.boundary_conc;
      c2.diff_coeff = cfg.carbon2.diffusivity;
      c2.diffusion_enabled = cfg.carbon2.diffusivity > 0.0;
      configure_epithelial_boundary(
          c2, "carbon2", "carbon2.epithelial_boundary",
          cfg.carbon2.epithelial_boundary,
          cfg.carbon2.epithelial_transfer_coeff,
          cfg.carbon2.epithelial_flux);
    }
  }
  auto validate_and_resolve_oxygen_luminal_robin = [](SimulationConfig& c,
                                                      ChemicalSpec* oxygen) {
    auto& o2 = c.chem_env.oxygen;
    if (!std::isfinite(o2.luminal_boundary_conc)
        || o2.luminal_boundary_conc < 0.0) {
      throw ConfigError(
          "oxygen.luminal_boundary_conc must be finite and >= 0");
    }
    if (!std::isfinite(o2.luminal_transfer_coeff)
        || o2.luminal_transfer_coeff < 0.0) {
      throw ConfigError(
          "oxygen.luminal_transfer_coeff must be finite and >= 0");
    }
    Real resolved_luminal_k = o2.luminal_transfer_coeff;
    if (o2.luminal_dtn_auto) {
      if (!std::isfinite(o2.vbf_sink) || o2.vbf_sink <= 0.0) {
        throw ConfigError(
            "oxygen.luminal_dtn_auto=true requires finite oxygen.vbf_sink > 0");
      }
      const Real d_o2_eff = oxygen != nullptr
          ? (oxygen->diff_coeff / oxygen->retardation) : o2.D_free;
      if (!std::isfinite(d_o2_eff) || d_o2_eff <= 0.0) {
        throw ConfigError(
            "oxygen.luminal_dtn_auto=true requires positive effective O2 diffusivity");
      }
      const Real k_auto = std::sqrt(d_o2_eff * o2.vbf_sink);
      if (o2.luminal_transfer_coeff_explicit
          && o2.luminal_transfer_coeff > 0.0) {
        const Real rel_diff =
            std::abs(o2.luminal_transfer_coeff - k_auto) / k_auto;
        if (rel_diff > 1.0e-9) {
          throw ConfigError(
              "oxygen.luminal_dtn_auto=true conflicts with explicit "
              "oxygen.luminal_transfer_coeff (relative difference exceeds 1e-9)");
        }
      }
      if (o2.luminal_robin_enabled) {
        resolved_luminal_k = k_auto;
        o2.luminal_transfer_coeff = k_auto;
      }
    }
    if (o2.luminal_robin_enabled) {
      // Top-face Robin outflow is incompatible with the z-gradient preservation
      // pass, which enforces a zero-flux Neumann copy at z = L_z after diffusion.
      c.oxygen_z_gradient_enabled = false;
    }
    if (oxygen != nullptr) {
      oxygen->luminal_robin_enabled = o2.luminal_robin_enabled;
      oxygen->luminal_boundary_conc =
          o2.luminal_robin_enabled ? o2.luminal_boundary_conc : 0.0;
      oxygen->luminal_transfer_coeff =
          o2.luminal_robin_enabled ? resolved_luminal_k : 0.0;
      oxygen->robin_face_extrapolated = o2.robin_face_extrapolated;
      if (o2.luminal_robin_enabled) {
        oxygen->z_gradient_enabled = false;
      }
    }
  };
  if (const Int oxygen_idx = find_chemical_spec(cfg.chemicals, species::OXYGEN);
      oxygen_idx >= 0) {
    auto& oxygen = cfg.chemicals[static_cast<size_t>(oxygen_idx)];
    const auto oxygen_boundary_mode = parse_epithelial_boundary_mode(
        "oxygen.epithelial_boundary", cfg.oxygen_epithelial_boundary);
    oxygen.initial_conc =
        oxygen_boundary_mode == EpithelialBoundaryMode::Dirichlet
        ? cfg.chem_env.oxygen.epithelial_conc : 0.0;
    oxygen.boundary_conc = cfg.chem_env.oxygen.epithelial_conc;
    configure_epithelial_boundary(
        oxygen, "oxygen", "oxygen.epithelial_boundary",
        cfg.oxygen_epithelial_boundary,
        cfg.oxygen_epithelial_transfer_coeff, cfg.oxygen_epithelial_flux);
    validate_and_resolve_oxygen_luminal_robin(cfg, &oxygen);
  } else {
    validate_and_resolve_oxygen_luminal_robin(cfg, nullptr);
  }
  const auto& audit = cfg.layer2.audit;
  const Int max_patches = cfg.layer3.enabled
                              ? cfg.layer3.n_patches_per_region
                              : cfg.layer2.n_patches;
  if (audit.patch_index != -1 && !audit.patch_indices.empty()) {
    throw ConfigError(
        "layer2 cannot specify both audit.patch_index and "
        "audit.patch_indices");
  }
  if (audit.patch_index < -1 ||
      (max_patches > 0 && audit.patch_index >= max_patches)) {
    throw ConfigError("layer2.audit_patch_index out of range");
  }
  for (size_t i = 0; i < audit.patch_indices.size(); ++i) {
    const Int idx = audit.patch_indices[i];
    if (idx < 0 || (max_patches > 0 && idx >= max_patches)) {
      throw ConfigError("layer2.audit.patch_indices entry out of range");
    }
    for (size_t j = 0; j < i; ++j) {
      if (audit.patch_indices[j] == idx) {
        throw ConfigError(
            "layer2.audit.patch_indices contains duplicate patch index");
      }
    }
  }
  validate_layer2_live_physics_and_pulses(cfg.layer2);
  validate_layer2_option_b_config(cfg.layer2);
}

namespace {

using FlatKeyHandler = bool (*)(SimulationConfig&, std::string_view, const std::string&);

bool apply_time_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "total_time")           { cfg.time.total_time = parse_config_real(key, val); return true; }
  if (key == "bio_dt")               { cfg.time.bio_dt = parse_config_real(key, val); return true; }
  if (key == "output_interval")      { cfg.time.output_interval = parse_config_real(key, val); return true; }
  if (key == "seed")                 { cfg.seed = parse_config_uint64(key, val); return true; }
  if (key == "culture.dilution_rate" || key == "culture_dilution_rate"
      || key == "chemostat.dilution_rate" || key == "chemostat_dilution_rate") {
    cfg.culture_dilution_rate = parse_config_real(key, val);
    return true;
  }
  if (key == "culture.mix_positions_each_step"
      || key == "culture_mix_positions_each_step") {
    cfg.culture_mix_positions_each_step = parse_bool_config(val);
    return true;
  }
  return false;
}

bool apply_domain_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "grid_dx")              { cfg.domain.grid_dx = parse_config_real(key, val); return true; }
  if (key == "chemistry_stride_x" || key == "domain.chemistry_stride_x"
      || key == "domain.chemistry_stride.x") {
    cfg.domain.chemistry_stride[0] = parse_positive_config_int(key, val);
    return true;
  }
  if (key == "chemistry_stride_y" || key == "domain.chemistry_stride_y"
      || key == "domain.chemistry_stride.y") {
    cfg.domain.chemistry_stride[1] = parse_positive_config_int(key, val);
    return true;
  }
  if (key == "chemistry_stride_z" || key == "domain.chemistry_stride_z"
      || key == "domain.chemistry_stride.z") {
    cfg.domain.chemistry_stride[2] = parse_positive_config_int(key, val);
    return true;
  }
  if (key == "grid_halo_width" || key == "domain.grid_halo_width") {
    cfg.domain.grid_halo_width = parse_positive_config_int(key, val);
    return true;
  }
  if (key == "domain_x")             { cfg.domain.hi[0] = parse_config_real(key, val); return true; }
  if (key == "domain_y")             { cfg.domain.hi[1] = parse_config_real(key, val); return true; }
  if (key == "domain_z")             { cfg.domain.hi[2] = parse_config_real(key, val); return true; }
  if (key == "hash_cell_size")       { cfg.domain.hash_cell_size = parse_config_real(key, val); return true; }
  if (key == "ghost_width")          { cfg.domain.ghost_width = parse_config_real(key, val); return true; }
  return false;
}

bool apply_chemistry_key(SimulationConfig& cfg, std::string_view key,
                         const std::string& val) {
  if (key == "chemistry.species_subset" || key == "species_subset") {
    if (val == "full" || val == "nutrient_only" || val == "carbon_only") {
      cfg.species_subset = val;
      return true;
    }
    throw ConfigError(
        "invalid species_subset: expected 'full', 'nutrient_only', or "
        "'carbon_only', got '" + val + "'");
  }
  if (key == "chemistry.toxin_evaluation" || key == "toxin_evaluation") {
    if (val == "grid" || val == "agents") {
      cfg.qssa.toxin_evaluation = val;
      return true;
    }
    throw ConfigError(
        "invalid toxin_evaluation: expected 'grid' or 'agents', got '" + val
        + "'");
  }
  if (key == "chemistry_decomposition" || key == "chemistry.decomposition") {
    if (val == "replicated" || val == "slab") {
      cfg.chemistry_decomposition = val;
      return true;
    }
    if (val == "interface") {
      throw ConfigError(
          "invalid chemistry_decomposition: interface is not yet implemented");
    }
    throw ConfigError(
        "invalid chemistry_decomposition: unknown mode '" + val + "'");
  }
  if (key == "chemistry.toxin_lumping" || key == "toxin_lumping") {
    if (val == "per_receptor" || val == "lumped") {
      cfg.qssa.toxin_lumping = val;
      return true;
    }
    throw ConfigError(
        "invalid toxin_lumping: expected 'per_receptor' or 'lumped', got '"
        + val + "'");
  }
  if (key == "image_series_relative_tolerance") {
    cfg.qssa.image_series_relative_tolerance =
        parse_config_real(key, val);
    return true;
  }
  if (key == "image_series_max_shells") {
    cfg.qssa.image_series_max_shells = parse_config_int(key, val);
    cfg.qssa.image_series_max_shells_explicit = true;
    return true;
  }
  if (key == "image_series_mode") {
    if (val == "corrected"
        || val == "pre_fix_duplicated_reflection") {
      cfg.qssa.image_series_mode = val;
      return true;
    }
    throw ConfigError(
        "invalid image_series_mode: expected 'corrected' or "
        "'pre_fix_duplicated_reflection'");
  }
  return false;
}

bool apply_advection_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "mucus_thickness")      { cfg.advection.mucus_thickness = parse_config_real(key, val); return true; }
  if (key == "radial_turnover")      { cfg.advection.radial_turnover = parse_config_real(key, val); return true; }
  if (key == "washout.trap") {
    if (val == "emergent") {
      cfg.advection.washout_trap = WashoutTrapMode::EMERGENT;
      return true;
    }
    if (val == "imposed") {
      cfg.advection.washout_trap = WashoutTrapMode::IMPOSED;
      return true;
    }
    throw ConfigError(
        "invalid washout.trap: expected 'emergent' or 'imposed', got '"
        + val + "'");
  }
  if (key == "distal_transit")       { cfg.advection.distal_transit_time = parse_config_real(key, val); return true; }
  if (key == "distal_length")        { cfg.advection.distal_length = parse_config_real(key, val); return true; }
  if (key == "profile_alpha")        { cfg.advection.profile_alpha = parse_config_real(key, val); return true; }
  if (key == "peristaltic_enabled")  { cfg.advection.peristaltic_enabled = (val == "true" || val == "1"); return true; }
  if (key == "peristaltic_period")   { cfg.advection.peristaltic_period = parse_config_real(key, val); return true; }
  if (key == "peristaltic_amplitude") { cfg.advection.peristaltic_amplitude = parse_config_real(key, val); return true; }
  if (key == "peristaltic_wavelength") { cfg.advection.peristaltic_wavelength = parse_config_real(key, val); return true; }
  if (key == "crypts_enabled")       { cfg.advection.crypts_enabled = (val == "true" || val == "1"); return true; }
  if (key == "crypt_depth")          { cfg.advection.crypt_depth = parse_config_real(key, val); return true; }
  if (key == "crypt_exit_rate")      { cfg.advection.crypt_exit_rate = parse_config_real(key, val); return true; }
  if (key == "crypt_entry_rate")     { cfg.advection.crypt_entry_rate = parse_config_real(key, val); return true; }
  if (key == "crypt_carrying_capacity") { cfg.advection.crypt_carrying_capacity = parse_config_int(key, val); return true; }
  return false;
}

bool apply_drift_envelope_policy_key(
    SimulationConfig& cfg, std::string_view key, std::string_view val) {
  if (key == "drift_envelope_policy"
      || key == "qssa.drift_envelope_policy") {
    if (val != "warn" && val != "error" && val != "allow" && val != "auto") {
      throw ConfigError(
          "invalid qssa.drift_envelope_policy: expected 'warn', 'error', "
          "'allow', or 'auto'");
    }
    cfg.qssa.drift_envelope_policy = val;
    return true;
  }
  return false;
}

bool apply_qssa_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "toxin_cutoff" || key == "qssa.toxin_cutoff") {
    cfg.qssa.toxin_cutoff = parse_positive_config_real(key, val);
    return true;
  }
  if (key == "toxin.lumen_transfer_length"
      || key == "lumen_transfer_length") {
    const Real transfer_length = parse_config_real(key, val);
    if (!(transfer_length > 0.0)) {
      throw ConfigError(
          "config key '" + std::string(key)
          + "' must be positive and finite, or +inf to disable Robin transfer");
    }
    cfg.qssa.lumen_transfer_length = transfer_length;
    return true;
  }
  if (key == "toxin.lumen_transfer_basis") {
    if (val != "effective" && val != "free") {
      throw ConfigError(
          "invalid toxin.lumen_transfer_basis: expected 'effective' or 'free'");
    }
    cfg.qssa.lumen_transfer_basis = val;
    return true;
  }
  if (key == "low_screening_policy" || key == "qssa.low_screening_policy") {
    if (val != "warn" && val != "error" && val != "allow") {
      throw ConfigError(
          "invalid qssa.low_screening_policy: expected 'warn', 'error', "
          "or 'allow'");
    }
    cfg.qssa.low_screening_policy = val;
    return true;
  }
  if (apply_drift_envelope_policy_key(cfg, key, val)) return true;
  if (key == "qssa.drift_correction") {
    cfg.qssa.drift_correction = parse_bool_config(val);
    return true;
  }
  if (key == "qssa.peclet_z_threshold") {
    const Real threshold = parse_config_real(key, val);
    if (!std::isfinite(threshold) || threshold < 0.0) {
      throw ConfigError(
          "invalid qssa.peclet_z_threshold: must be finite and nonnegative");
    }
    cfg.qssa.peclet_z_threshold = threshold;
    return true;
  }
  if (key == "nutrient_cutoff" || key == "qssa.nutrient_cutoff") {
    cfg.qssa.nutrient_cutoff = parse_config_real(key, val); return true;
  }
  if (key == "colicin_release_rate" || key == "qssa.colicin_release_rate") {
    cfg.qssa.colicin_release_rate = parse_config_real(key, val); return true;
  }
  if (key == "microcin_secretion" || key == "qssa.microcin_secretion") {
    cfg.qssa.microcin_secretion = parse_config_real(key, val); return true;
  }
  if (key == "use_fmm" || key == "qssa.use_fmm") {
    cfg.qssa.use_fmm = (val == "true" || val == "1"); return true;
  }
  if (key == "fmm_theta" || key == "qssa.fmm_theta") {
    cfg.qssa.fmm_theta = parse_config_real(key, val); return true;
  }
  if (key == "fmm_expansion_order" || key == "qssa.fmm_expansion_order") {
    cfg.qssa.fmm_expansion_order = parse_config_int(key, val); return true;
  }
  if (key == "fmm_near_cutoff" || key == "qssa.fmm_near_cutoff") {
    cfg.qssa.fmm_near_cutoff = parse_positive_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_vbf_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "vbf_density")          { cfg.vbf.density = parse_config_real(key, val); return true; }
  if (key == "vbf_viscosity")        { cfg.vbf.viscosity = parse_config_real(key, val); return true; }
  if (key == "vbf_nutrient_sink")    { cfg.vbf.nutrient_sink = parse_config_real(key, val); return true; }
  if (key == "vbf_mucin_liberation") { cfg.vbf.mucin_liberation = parse_config_real(key, val); return true; }
  if (key == "vbf_mucin_z_gradient") { cfg.vbf.mucin_z_gradient_enabled = (val == "true" || val == "1"); return true; }
  if (key == "vbf_mucin_z_lambda")   { cfg.vbf.mucin_z_gradient_lambda = parse_config_real(key, val); return true; }
  if (key == "vbf_carbon_sink_vmax") { cfg.vbf.carbon_sink_vmax = parse_config_real(key, val); return true; }
  if (key == "vbf_carbon_sink_km")   { cfg.vbf.carbon_sink_km = parse_config_real(key, val); return true; }
  if (key == "vbf_agent_carbon_coupling"
      || key == "vbf.agent_carbon_coupling"
      || key == "agent_carbon_coupling") {
    cfg.vbf.agent_carbon_coupling = parse_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_chemical_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "carbon.boundary_conc" || key == "carbon_boundary_conc") {
    cfg.carbon_boundary_conc = parse_config_real(key, val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) {
        c.boundary_conc = cfg.carbon_boundary_conc;
        if (!cfg.carbon_initial_conc.has_value()
            && cfg.carbon_z_amplitude <= 0.0) {
          c.initial_conc = cfg.carbon_boundary_conc;
        }
        return true;
      }
    }
    return true;
  }
  if (key == "carbon.initial_conc" || key == "carbon_initial_conc") {
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and non-negative");
    }
    cfg.carbon_initial_conc = conc;
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) {
        c.initial_conc = conc;
        return true;
      }
    }
    return true;
  }
  if (key == "carbon.bulk_chemostat_mode"
      || key == "carbon_bulk_chemostat_mode") {
    cfg.carbon_bulk_chemostat_mode = parse_bool_config(val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) {
        c.bulk_chemostat_mode = cfg.carbon_bulk_chemostat_mode;
        return true;
      }
    }
    return true;
  }
  if (key == "carbon.z_amplitude" || key == "carbon_z_amplitude") {
    cfg.carbon_z_amplitude = parse_config_real(key, val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) {
        c.initial_conc = cfg.carbon_z_amplitude;
        return true;
      }
    }
    return true;
  }
  if (key == "carbon_z_gradient") {
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) { c.z_gradient_enabled = (val == "true" || val == "1"); return true; }
    }
    return true;
  }
  if (key == "carbon_z_lambda") {
    for (auto& c : cfg.chemicals) {
      if (c.name == species::CARBON) { c.z_gradient_lambda = parse_config_real(key, val); return true; }
    }
    return true;
  }
  if (key == "iron.initial_conc" || key == "iron_initial_conc") {
    cfg.iron_initial_conc = parse_config_real(key, val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::IRON) {
        c.initial_conc = cfg.iron_initial_conc;
        return true;
      }
    }
    return true;
  }
  if (key == "iron.boundary_conc" || key == "iron_boundary_conc") {
    cfg.iron_boundary_conc = parse_config_real(key, val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::IRON) {
        c.boundary_conc = cfg.iron_boundary_conc;
        return true;
      }
    }
    return true;
  }
  if (key == "iron.conc" || key == "iron_conc") {
    cfg.iron_initial_conc = parse_config_real(key, val);
    cfg.iron_boundary_conc = cfg.iron_initial_conc;
    for (auto& c : cfg.chemicals) {
      if (c.name == species::IRON) {
        c.initial_conc = cfg.iron_initial_conc;
        c.boundary_conc = cfg.iron_boundary_conc;
        return true;
      }
    }
    return true;
  }
  if (key == "b12.initial_conc" || key == "b12_initial_conc"
      || key == "corrinoid.initial_conc"
      || key == "corrinoid_initial_conc") {
    cfg.b12_initial_conc = parse_config_real(key, val);
    for (auto& c : cfg.chemicals) {
      if (c.name == species::B12) {
        c.initial_conc = cfg.b12_initial_conc;
        c.boundary_conc = cfg.b12_initial_conc;
        return true;
      }
    }
    return true;
  }
  if (key == "carbon.epithelial_boundary"
      || key == "carbon_epithelial_boundary") {
    (void)parse_epithelial_boundary_mode(key, val);
    cfg.carbon_epithelial_boundary = val;
    return true;
  }
  if (key == "carbon.epithelial_transfer_coeff"
      || key == "carbon_epithelial_transfer_coeff") {
    cfg.carbon_epithelial_transfer_coeff = parse_config_real(key, val);
    return true;
  }
  if (key == "carbon.epithelial_flux"
      || key == "carbon_epithelial_flux") {
    cfg.carbon_epithelial_flux = parse_config_real(key, val);
    return true;
  }
  if (key == "carbon2.enabled" || key == "carbon2_enabled") {
    cfg.carbon2.enabled = parse_bool_config(val);
    return true;
  }
  if (key == "carbon2.boundary_conc" || key == "carbon2_boundary_conc") {
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and non-negative");
    }
    cfg.carbon2.boundary_conc = conc;
    return true;
  }
  if (key == "carbon2.initial_conc" || key == "carbon2_initial_conc") {
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and non-negative");
    }
    cfg.carbon2.initial_conc = conc;
    return true;
  }
  if (key == "carbon2.Km" || key == "carbon2_Km") {
    cfg.carbon2.Km = parse_positive_config_real(key, val);
    return true;
  }
  if (key == "carbon2.diffusivity" || key == "carbon2_diffusivity") {
    const Real d = parse_config_real(key, val);
    if (!std::isfinite(d) || d < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and non-negative");
    }
    cfg.carbon2.diffusivity = d;
    return true;
  }
  if (key == "carbon2.epithelial_boundary"
      || key == "carbon2_epithelial_boundary") {
    (void)parse_epithelial_boundary_mode(key, val);
    cfg.carbon2.epithelial_boundary = val;
    return true;
  }
  if (key == "carbon2.epithelial_transfer_coeff"
      || key == "carbon2_epithelial_transfer_coeff") {
    const Real coeff = parse_config_real(key, val);
    if (!std::isfinite(coeff) || coeff < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and non-negative");
    }
    cfg.carbon2.epithelial_transfer_coeff = coeff;
    return true;
  }
  if (key == "carbon2.epithelial_flux"
      || key == "carbon2_epithelial_flux") {
    const Real flux = parse_config_real(key, val);
    if (!std::isfinite(flux)) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite");
    }
    cfg.carbon2.epithelial_flux = flux;
    return true;
  }
  if (key == "oxygen.z_gradient" || key == "oxygen_z_gradient") {
    cfg.oxygen_z_gradient_enabled = parse_bool_config(val);
    return true;
  }
  if (key == "sos_lysis_prob") {
    const Real prob = parse_config_real(key, val);
    if (!std::isfinite(prob) || prob < 0.0 || prob > 1.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and in [0, 1]");
    }
    cfg.fixes.bacteriocin.sos_lysis_prob = prob;
    return true;
  }
  if (key == "sos_basal_rate")       { cfg.fixes.bacteriocin.sos_basal_rate = parse_config_real(key, val); return true; }
  if (key == "sos_cross_induction_rate") {
    throw ConfigError(
        "legacy config key 'bacteriocin.sos_cross_induction_rate' (1/s per "
        "mol/m^3) is no longer supported; migrate to occupancy-coupled "
        "'bacteriocin.sos_cross_induction_rate_per_occ' (1/s, default 5.0e-4)");
  }
  if (key == "sos_cross_induction_rate_per_occ") {
    const Real rate = parse_config_real(key, val);
    if (!std::isfinite(rate) || rate < 0.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be a finite non-negative real");
    }
    cfg.fixes.bacteriocin.sos_cross_induction_rate_per_occ = rate;
    return true;
  }
  if (key == "D_free_colicin") {
    const Real d_free = parse_positive_config_real(key, val);
    cfg.fixes.bacteriocin.D_free_colicin = d_free;
    cfg.fixes.bacteriocin.D_free_colicin_explicit = true;
    cfg.qssa.fallback_diff_coeff = d_free;
    for (auto& c : cfg.chemicals) {
      if (species::is_toxin_species(c.name)) {
        c.diff_coeff = d_free;
      }
    }
    return true;
  }
  if (key == "burst_release_tau")    { cfg.fixes.bacteriocin.burst_release_tau = parse_positive_config_real(key, val); return true; }
  if (key == "microcin_mu_penalty")  { cfg.fixes.bacteriocin.microcin_mu_penalty = parse_config_real(key, val); return true; }
  if (key == "sos_lysis_delay_mean_s") {
    cfg.fixes.bacteriocin.sos_lysis_delay_mean_s = parse_positive_config_real(key, val);
    return true;
  }
  if (key == "sos_lysis_delay_cv") {
    cfg.fixes.bacteriocin.sos_lysis_delay_cv = parse_config_real(key, val);
    return true;
  }
  if (key == "sos_growth_gate_exponent") {
    cfg.fixes.bacteriocin.sos_growth_gate_exponent = parse_config_real(key, val);
    return true;
  }
  if (key == "couple_dilution_washout") {
    cfg.fixes.bacteriocin.couple_dilution_washout = parse_bool_config(val);
    return true;
  }
  if (key == "exogenous_decay_rate") {
    const Real rate = parse_config_real(key, val);
    if (!std::isfinite(rate) || rate < 0.0) {
      throw ConfigError(
          "config key 'bacteriocin.exogenous_decay_rate' must be finite and non-negative");
    }
    cfg.fixes.bacteriocin.exogenous_decay_rate = rate;
    return true;
  }
  return false;
}

constexpr std::string_view kBacteriocinPrefix = "bacteriocin.";
constexpr std::array<std::string_view, 12> kBacteriocinChemicalKeys = {
    "sos_lysis_prob",
    "D_free_colicin",
    "sos_basal_rate",
    "sos_cross_induction_rate",
    "sos_cross_induction_rate_per_occ",
    "burst_release_tau",
    "microcin_mu_penalty",
    "sos_lysis_delay_mean_s",
    "sos_lysis_delay_cv",
    "sos_growth_gate_exponent",
    "couple_dilution_washout",
    "exogenous_decay_rate",
};

bool apply_bacteriocin_key(SimulationConfig& cfg, std::string_view key,
                           const std::string& val) {
  if (constexpr std::string_view exo_prefix = "bacteriocin.exogenous_conc.";
      key.starts_with(exo_prefix)) {
    const std::string toxin_name(key.substr(exo_prefix.size()));
    const PlasmidEntry* entry = PlasmidLibrary::find(toxin_name);
    if (entry == nullptr) {
      throw ConfigError(
          "unknown toxin name in bacteriocin.exogenous_conc: " + toxin_name);
    }
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError(
          "config key '" + std::string(key) + "' must be finite and non-negative");
    }
    if (conc > 0.0) {
      cfg.fixes.bacteriocin.exogenous_conc[entry->name] = conc;
    } else {
      cfg.fixes.bacteriocin.exogenous_conc.erase(entry->name);
    }
    return true;
  }
  if (key.starts_with(kBacteriocinPrefix)) {
    const std::string_view chemical_key = key.substr(kBacteriocinPrefix.size());
    if (std::ranges::find(kBacteriocinChemicalKeys, chemical_key)
        != kBacteriocinChemicalKeys.end()) {
      return apply_chemical_key(cfg, chemical_key, val);
    }
  }
  if (key == "bacteriocin.mucin_charge.r_min") {
    cfg.fixes.bacteriocin.mucin_charge.r_min =
        parse_config_real(key, val);
    return true;
  }
  if (key == "bacteriocin.mucin_charge.amplitude") {
    cfg.fixes.bacteriocin.mucin_charge.amplitude =
        parse_config_real(key, val);
    return true;
  }
  if (key == "bacteriocin.mucin_charge.dz_half") {
    cfg.fixes.bacteriocin.mucin_charge.dz_half =
        parse_config_real(key, val);
    return true;
  }
  if (key == "bacteriocin.mucin_charge.width") {
    cfg.fixes.bacteriocin.mucin_charge.width =
        parse_positive_config_real(key, val);
    return true;
  }
  if (key == "bacteriocin.mucin_charge.ph") {
    cfg.fixes.bacteriocin.mucin_charge.ph =
        parse_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_plasmid_override_key(SimulationConfig& cfg,
                                std::string_view key,
                                const std::string& val) {
  constexpr std::string_view prefix = "plasmid_overrides.";
  if (!key.starts_with(prefix)) return false;

  const std::string_view remainder = key.substr(prefix.size());
  const size_t separator = remainder.find('.');
  if (separator == std::string_view::npos) {
    throw ConfigError("plasmid override key must name a field");
  }
  const std::string plasmid_name(remainder.substr(0, separator));
  const std::string field(remainder.substr(separator + 1));
  const PlasmidEntry* entry = PlasmidLibrary::find(plasmid_name);
  if (entry == nullptr) {
    throw ConfigError("unknown plasmid name in override: " + plasmid_name);
  }

  auto& override_values = cfg.plasmid_overrides[entry->name];
  if (field == "release_mode") {
    override_values.release_mode = parse_release_mode_override(key, val);
    return true;
  }

  const Real value = parse_config_real(key, val);
  if (!std::isfinite(value) || value < 0.0
      || (field == "retardation" && value == 0.0)
      || (field == "diff_coeff" && value == 0.0)) {
    throw ConfigError("plasmid override '" + std::string(key)
                      + "' must be finite and nonnegative"
                      + (field == "retardation" || field == "diff_coeff"
                             ? " and positive"
                             : ""));
  }

  if (field == "retardation") {
    override_values.retardation = value;
    return true;
  }
  if (field == "diff_coeff") {
    override_values.diff_coeff = value;
    return true;
  }
  if (field == "burst_size") {
    override_values.burst_size = value;
    return true;
  }
  if (field == "protease_half_life") {
    override_values.protease_half_life = value;
    return true;
  }
  throw ConfigError("unknown plasmid override field: " + field);
}

bool apply_receptor_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "kd_b12_btuB")          { cfg.fixes.receptor.kd_b12_btuB = parse_config_real(key, val); return true; }
  // Alias — Spec 6 / Receptor Ligand Parameterization: the BtuB ligand is the
  // dominant corrinoid analog, not true cobalamin. Same underlying Kd field.
  if (key == "kd_corrinoid_btuB")    { cfg.fixes.receptor.kd_b12_btuB = parse_config_real(key, val); return true; }
  if (key == "kd_colicinE_btuB")     { cfg.fixes.receptor.kd_colicinE_btuB = parse_config_real(key, val); return true; }
  if (key == "kd_enterobactin")       { cfg.fixes.receptor.kd_enterobactin = parse_config_real(key, val); return true; }
  if (key == "kd_colicinB_fepA")      { cfg.fixes.receptor.kd_colicinB_fepA = parse_config_real(key, val); return true; }
  if (key == "kd_lin_enterobactin")   { cfg.fixes.receptor.kd_lin_enterobactin = parse_config_real(key, val); return true; }
  if (key == "kd_colicinIa_cirA")    { cfg.fixes.receptor.kd_colicinIa_cirA = parse_config_real(key, val); return true; }
  if (key == "kill_rate_colicin")     { cfg.fixes.receptor.kill_rate_colicin = parse_config_real(key, val); return true; }
  if (key == "kill_rate_microcin")    { cfg.fixes.receptor.kill_rate_microcin = parse_config_real(key, val); return true; }
  if (key == "immunity_factor")       { cfg.fixes.receptor.immunity_factor = parse_config_real(key, val); return true; }
  if (key == "receptor.btub_competitor_conc"
      || key == "btub_competitor_conc"
      || key == "receptor.btuB_competitor_conc"
      || key == "btuB_competitor_conc"
      || key == "receptor.btuB_free_corrinoid_conc"
      || key == "btuB_free_corrinoid_conc") {
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || (conc < 0.0 && conc != -1.0)) {
      throw ConfigError(
          "config key '" + std::string(key)
          + "' must be finite and non-negative (or -1 to use the B12 field)");
    }
    cfg.fixes.receptor.btuB_competitor_conc = conc;
    return true;
  }
  if (key == "receptor.b12_free_fraction"
      || key == "b12_free_fraction") {
    const Real frac = parse_config_real(key, val);
    if (!std::isfinite(frac) || frac < 0.0 || frac > 1.0) {
      throw ConfigError("config key '" + std::string(key)
                        + "' must be finite and in [0, 1]");
    }
    cfg.fixes.receptor.b12_free_fraction = frac;
    return true;
  }
  if (key == "receptor.corrinoid_analog_kd_ratio"
      || key == "corrinoid_analog_kd_ratio") {
    cfg.fixes.receptor.corrinoid_analog_kd_ratio =
        parse_positive_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_conjugation_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "pili_length")           { cfg.fixes.conjugation.pili_length = parse_config_real(key, val); return true; }
  if (key == "base_transfer_rate")    { cfg.fixes.conjugation.base_transfer_rate = parse_config_real(key, val); return true; }
  if (key == "shear_critical")          { cfg.fixes.conjugation.shear_critical = parse_config_real(key, val); return true; }
  if (key == "plasmid_copy_cost")     { cfg.fixes.conjugation.plasmid_copy_cost = parse_config_real(key, val); return true; }
  if (key == "pili_heterogeneity")    { cfg.fixes.conjugation.pili_heterogeneity = (val == "true" || val == "1"); return true; }
  if (key == "pili_length_min")       { cfg.fixes.conjugation.pili_length_min = parse_config_real(key, val); return true; }
  if (key == "pili_length_max")       { cfg.fixes.conjugation.pili_length_max = parse_config_real(key, val); return true; }
  return false;
}

bool apply_mutation_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "bi_duplication_rate")     { cfg.fixes.mutation.bi_duplication_rate = parse_config_real(key, val); return true; }
  if (key == "bi_recombination_rate")   { cfg.fixes.mutation.bi_recombination_rate = parse_config_real(key, val); return true; }
  if (key == "receptor_mutation_rate")  { cfg.fixes.mutation.receptor_mutation_rate = parse_config_real(key, val); return true; }
  if (key == "super_killer_rate")       { cfg.fixes.mutation.super_killer_rate = parse_config_real(key, val); return true; }
  if (key == "partial_resistance_rate") { cfg.fixes.mutation.partial_resistance_rate = parse_config_real(key, val); return true; }
  if (key == "receptor_reduction")      { cfg.fixes.mutation.receptor_reduction = parse_config_real(key, val); return true; }
  if (key == "max_bi_loci")             { cfg.fixes.mutation.max_bi_loci = parse_config_int(key, val); return true; }
  if (key == "immunity_escape_prob")    { cfg.fixes.mutation.immunity_escape_prob = parse_config_real(key, val); return true; }
  if (key == "escape_affinity_lo")      { cfg.fixes.mutation.escape_affinity_lo = parse_config_real(key, val); return true; }
  if (key == "escape_affinity_hi")      { cfg.fixes.mutation.escape_affinity_hi = parse_config_real(key, val); return true; }
  if (key == "compensatory_rate")       { cfg.fixes.mutation.compensatory_rate = parse_config_real(key, val); return true; }
  if (key == "compensatory_reduction")  { cfg.fixes.mutation.compensatory_reduction = parse_config_real(key, val); return true; }
  return false;
}

bool apply_io_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "hdf5_file" || key == "hdf5.file") {
    validate_path_syntax(val);
    cfg.hdf5.filename = val;
    return true;
  }
  if (key == "checkpoint_file") {
    validate_path_syntax(val);
    cfg.checkpoint.file = val;
    return true;
  }
  if (key == "checkpoint_step")        { cfg.checkpoint.step = val; return true; }
  if (key == "restart.enabled" || key == "restart_enabled") {
    cfg.restart.enabled = parse_bool_config(val); return true;
  }
  if (key == "restart.directory" || key == "restart_directory") {
    validate_path_syntax(val);
    cfg.restart.directory = val;
    return true;
  }
  if (key == "restart.interval_steps" || key == "restart_interval_steps") {
    cfg.restart.interval_steps = parse_config_int(key, val); return true;
  }
  return false;
}

bool apply_hdf5_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "hdf5.enabled" || key == "hdf5_enabled") {
    cfg.hdf5.enabled = parse_bool_config(val); return true;
  }
  if (key == "hdf5.compression") {
    cfg.hdf5.compression = val; return true;
  }
  if (key == "hdf5.compression_level" || key == "hdf5_compression_level") {
    cfg.hdf5.compression_level = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.summary" || key == "hdf5_schedule_summary") {
    cfg.hdf5.schedule.summary = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.agents" || key == "hdf5_schedule_agents") {
    cfg.hdf5.schedule.agents = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.grid" || key == "hdf5_schedule_grid") {
    cfg.hdf5.schedule.grid = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.lineage" || key == "hdf5_schedule_lineage") {
    cfg.hdf5.schedule.lineage = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.genome" || key == "hdf5_schedule_genome") {
    cfg.hdf5.schedule.genome = parse_config_int(key, val); return true;
  }
  if (key == "hdf5.schedule.provenance" || key == "hdf5_schedule_provenance") {
    cfg.hdf5.schedule.provenance = parse_config_int(key, val); return true;
  }
  return false;
}

bool apply_siderophore_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "siderophore.enabled" || key == "siderophore_enabled") {
    cfg.chem_env.siderophore.enabled = parse_bool_config(val); return true;
  }
  if (key == "siderophore.secretion_rate" || key == "siderophore_secretion_rate") {
    cfg.chem_env.siderophore.secretion_rate = parse_config_real(key, val); return true;
  }
  if (key == "siderophore.D_free" || key == "siderophore_D_free") {
    cfg.chem_env.siderophore.D_free = parse_config_real(key, val); return true;
  }
  if (key == "siderophore.chelation_rate" || key == "siderophore_chelation_rate") {
    cfg.chem_env.siderophore.chelation_rate = parse_config_real(key, val); return true;
  }
  if (key == "siderophore.Km_reimport" || key == "siderophore_Km_reimport") {
    cfg.chem_env.siderophore.Km_reimport = parse_config_real(key, val); return true;
  }
  if (key == "siderophore.Vmax_reimport" || key == "siderophore_Vmax_reimport") {
    cfg.chem_env.siderophore.Vmax_reimport = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_ferrichrome_key(SimulationConfig& cfg, std::string_view key,
                           const std::string& val) {
  if (key == "ferrichrome.enabled" || key == "ferrichrome_enabled") {
    cfg.chem_env.ferrichrome.enabled = parse_bool_config(val);
    return true;
  }
  if (key == "ferrichrome.initial_conc" || key == "ferrichrome_initial_conc") {
    cfg.chem_env.ferrichrome.initial_conc = parse_config_real(key, val);
    return true;
  }
  if (key == "ferrichrome.boundary_conc"
      || key == "ferrichrome_boundary_conc") {
    cfg.chem_env.ferrichrome.boundary_conc = parse_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_dt_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "adaptive_dt_enabled")  { cfg.adaptive_dt.enabled = (val == "true" || val == "1"); return true; }
  if (key == "dt_min")               { cfg.adaptive_dt.min = parse_config_real(key, val); return true; }
  if (key == "dt_max")               { cfg.adaptive_dt.max = parse_config_real(key, val); return true; }
  if (key == "dt_safety")            { cfg.adaptive_dt.safety = parse_config_real(key, val); return true; }
  if (key == "dt_growth_limit")      { cfg.adaptive_dt.growth_limit = parse_config_real(key, val); return true; }
  return false;
}

bool apply_immigration_key(SimulationConfig& cfg, std::string_view key,
                           const std::string& val) {
  if (key == "immigration.enabled") {
    cfg.immigration.enabled = parse_bool_config(val);
    return true;
  }
  if (key == "immigration.count") {
    cfg.immigration.count = parse_config_int(key, val);
    return true;
  }
  if (key == "immigration.strain_index") {
    cfg.immigration.strain_index = parse_config_int(key, val);
    return true;
  }
  if (key == "immigration.placement") {
    if (val != "uniform" && val != "at_distance" && val != "z_slab") {
      throw ConfigError("invalid immigration.placement: " + val);
    }
    cfg.immigration.placement = val;
    return true;
  }
  if (key == "immigration.distance") {
    cfg.immigration.distance = parse_config_real(key, val);
    return true;
  }
  if (key == "immigration.distance_tolerance") {
    cfg.immigration.distance_tolerance = parse_config_real(key, val);
    return true;
  }
  if (key == "immigration.distance_reference") {
    if (val != "nearest_agent" && val != "centroid") {
      throw ConfigError("invalid immigration.distance_reference: " + val);
    }
    cfg.immigration.distance_reference = val;
    return true;
  }
  if (key == "immigration.z_min") {
    cfg.immigration.z_min = parse_config_real(key, val);
    return true;
  }
  if (key == "immigration.z_max") {
    cfg.immigration.z_max = parse_config_real(key, val);
    return true;
  }
  if (key == "immigration.schedule") {
    if (val != "pulse" && val != "continuous") {
      throw ConfigError("invalid immigration.schedule: " + val);
    }
    cfg.immigration.schedule = val;
    return true;
  }
  if (key == "immigration.step") {
    cfg.immigration.step = parse_config_int(key, val);
    return true;
  }
  if (key == "immigration.rate") {
    cfg.immigration.rate = parse_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_initial_population_key(SimulationConfig& cfg,
                                  std::string_view key,
                                  const std::string& val) {
  if (key == "initial_population.placement") {
    if (val != "legacy" && val != "z_slab" && val != "anatomic") {
      throw ConfigError("invalid initial_population.placement: " + val);
    }
    cfg.initial_population.placement = val;
    return true;
  }
  if (key == "initial_population.z_min") {
    cfg.initial_population.z_min = parse_config_real(key, val);
    return true;
  }
  if (key == "initial_population.z_max") {
    cfg.initial_population.z_max = parse_config_real(key, val);
    return true;
  }
  if (key == "initial_population.anatomic_exclusion_floor"
      || key == "initial_population_anatomic_exclusion_floor") {
    cfg.initial_population.anatomic_exclusion_floor =
        parse_config_real(key, val);
    return true;
  }
  if (key == "initial_population.anatomic_exponential_scale"
      || key == "initial_population_anatomic_exponential_scale") {
    cfg.initial_population.anatomic_exponential_scale =
        parse_config_real(key, val);
    return true;
  }
  if (key == "initial_population.anatomic_outer_extent"
      || key == "initial_population_anatomic_outer_extent") {
    cfg.initial_population.anatomic_outer_extent =
        parse_config_real(key, val);
    return true;
  }
  if (key == "initial_population.async_cell_cycle"
      || key == "initial_population_async_cell_cycle") {
    cfg.initial_population.async_cell_cycle = parse_bool_config(val);
    return true;
  }
  return false;
}

bool apply_closure_key(SimulationConfig& cfg, std::string_view key,
                       const std::string& val) {
  if (key == "closure.enforce_delivery_realization"
      || key == "closure_enforce_delivery_realization") {
    cfg.closure.enforce_delivery_realization = parse_bool_config(val);
    return true;
  }
  if (key == "closure.zero_realization_grace_steps"
      || key == "closure_zero_realization_grace_steps") {
    cfg.closure.zero_realization_grace_steps = parse_config_int(key, val);
    return true;
  }
  if (key == "closure.enforce_reaction_clip"
      || key == "closure_enforce_reaction_clip") {
    cfg.closure.enforce_reaction_clip = parse_bool_config(val);
    return true;
  }
  if (key == "closure.reaction_clip_tolerance_fraction"
      || key == "closure_reaction_clip_tolerance_fraction") {
    cfg.closure.reaction_clip_tolerance_fraction =
        parse_config_real(key, val);
    return true;
  }
  if (key == "closure.all_species_clip_to_flux_max"
      || key == "closure_all_species_clip_to_flux_max") {
    cfg.closure.all_species_clip_to_flux_max =
        parse_config_real(key, val);
    return true;
  }
  return false;
}

bool apply_metabolism_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "division_threshold")      { cfg.fixes.metabolism.division_threshold = parse_config_real(key, val); return true; }
  if (key == "bacteriostasis_threshold") { cfg.fixes.metabolism.bacteriostasis_threshold = parse_config_real(key, val); return true; }
  if (key == "maintenance_rate")        { cfg.fixes.metabolism.maintenance_rate = parse_config_real(key, val); return true; }
  if (key == "carbon_maintenance_rate"
      || key == "metabolism.carbon_maintenance_rate") {
    cfg.fixes.metabolism.carbon_maintenance_rate =
        parse_config_real(key, val);
    return true;
  }
  if (key == "yield_carbon"
      || key == "metabolism.yield_carbon") {
    cfg.fixes.metabolism.yield_carbon = parse_positive_config_real(key, val);
    return true;
  }
  if (key == "plasmid_cost_per_locus"
      || key == "metabolism.plasmid_cost_per_locus") {
    cfg.fixes.metabolism.plasmid_cost_per_locus =
        parse_config_real(key, val);
    return true;
  }
  if (key == "plasmid_cost_cap"
      || key == "metabolism.plasmid_cost_cap") {
    cfg.fixes.metabolism.plasmid_cost_cap = parse_config_real(key, val);
    return true;
  }
  if (key == "delivery_far_field_radius"
      || key == "metabolism.delivery_far_field_radius"
      || key == "metabolism_delivery_far_field_radius") {
    cfg.fixes.metabolism.delivery_far_field_radius =
        parse_config_real(key, val);
    return true;
  }
  if (key == "acid_inhibition_enabled"
      || key == "metabolism.acid_inhibition_enabled"
      || key == "metabolism_acid_inhibition_enabled") {
    cfg.fixes.metabolism.acid_inhibition_enabled = parse_bool_config(val); return true;
  }
  if (key == "acid_inhibition_max"
      || key == "metabolism.acid_inhibition_max"
      || key == "metabolism_acid_inhibition_max") {
    cfg.fixes.metabolism.acid_inhibition_max = parse_config_real(key, val); return true;
  }
  if (key == "acid_inhibition_Ki"
      || key == "metabolism.acid_inhibition_Ki"
      || key == "metabolism_acid_inhibition_Ki") {
    cfg.fixes.metabolism.acid_inhibition_Ki = parse_config_real(key, val); return true;
  }
  if (key == "acetate_pKa"
      || key == "metabolism.acetate_pKa"
      || key == "metabolism_acetate_pKa") {
    cfg.fixes.metabolism.acetate_pKa = parse_config_real(key, val); return true;
  }
  if (key == "b12_growth_essential"
      || key == "metabolism.b12_growth_essential"
      || key == "metabolism_b12_growth_essential") {
    cfg.fixes.metabolism.b12_growth_essential = parse_bool_config(val);
    return true;
  }
  if (key == "iron_uptake_enabled"
      || key == "metabolism.iron_uptake_enabled"
      || key == "metabolism_iron_uptake_enabled") {
    cfg.fixes.metabolism.iron_uptake_enabled = parse_bool_config(val);
    return true;
  }
  if (key == "metE_penalty")            { cfg.fixes.metabolism.metE_penalty = parse_config_real(key, val); return true; }
  if (key == "metE_acetate_km")         { cfg.fixes.metabolism.metE_acetate_km = parse_config_real(key, val); return true; }
  if (key == "metE_acetate_max_factor") { cfg.fixes.metabolism.metE_acetate_max_factor = parse_config_real(key, val); return true; }
  if (key == "eut_km")                  { cfg.fixes.metabolism.eut_km = parse_config_real(key, val); return true; }
  if (key == "eut_max_penalty")         { cfg.fixes.metabolism.eut_max_penalty = parse_config_real(key, val); return true; }
  if (key == "km_iron_primary")         { cfg.fixes.metabolism.km_iron_primary = parse_config_real(key, val); return true; }
  if (key == "km_iron_iroN")            { cfg.fixes.metabolism.km_iron_iroN = parse_config_real(key, val); return true; }
  if (key == "km_iron_iutA")            { cfg.fixes.metabolism.km_iron_iutA = parse_config_real(key, val); return true; }
  if (key == "km_iron_fiu")             { cfg.fixes.metabolism.km_iron_fiu = parse_config_real(key, val); return true; }
  if (key == "uptake_limit" || key == "metabolism.uptake_limit") {
    if (val == "none" || val == "sherwood" || val == "voxel"
        || val == "delivery") {
      cfg.fixes.metabolism.uptake_limit = val;
      return true;
    }
    throw ConfigError(
        "invalid uptake_limit: expected 'none', 'sherwood', 'voxel', or "
        "'delivery', got '"
        + val + "'");
  }
  return false;
}

bool apply_mechanics_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "hertz_k")            { cfg.fixes.mechanics.hertz_k = parse_config_real(key, val); return true; }
  if (key == "hertzian_enabled")   { cfg.fixes.mechanics.hertzian_enabled = parse_bool_config(val); return true; }
  if (key == "adhesion_enabled")   { cfg.fixes.mechanics.adhesion_enabled = parse_bool_config(val); return true; }
  if (key == "adhesion_strength")  { cfg.fixes.mechanics.adhesion_strength = parse_config_real(key, val); return true; }
  if (key == "adhesion_range")     { cfg.fixes.mechanics.adhesion_range = parse_config_real(key, val); return true; }
  return false;
}

bool apply_misc_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "gpu_enabled")          { cfg.gpu.enabled = parse_bool_config(val); return true; }
  if (key == "gpu_device_id")        { cfg.gpu.device_id = parse_config_int(key, val); return true; }
  if (key == "profile_steps")        { cfg.profile_steps = (val == "true" || val == "1"); return true; }
  if (key == "dysbiosis_threshold")  { cfg.dysbiosis_threshold = parse_config_real(key, val); return true; }
  if (key == "dysbiosis_sampling_interval") {
    cfg.dysbiosis_sampling_interval = parse_config_real(key, val);
    return true;
  }
  if (key == "dysbiosis_sample_count") {
    cfg.dysbiosis_sample_count = parse_config_int(key, val);
    return true;
  }
  return false;
}

bool apply_oxygen_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "oxygen.preset" || key == "oxygen_preset") {
    if (const auto preset = oxygen_presets::lookup_robin_preset(val)) {
      cfg.chem_env.oxygen.preset = val;
      cfg.chem_env.oxygen.enabled = true;
      cfg.oxygen_epithelial_boundary = "robin";
      cfg.chem_env.oxygen.epithelial_conc = oxygen_presets::tissue_conc;
      cfg.oxygen_epithelial_transfer_coeff = preset->transfer_coeff;
      cfg.oxygen_epithelial_flux = 0.0;
      cfg.chem_env.oxygen.vbf_sink = preset->vbf_sink;
      cfg.chem_env.oxygen.luminal_robin_enabled = preset->luminal_robin_enabled;
      cfg.chem_env.oxygen.luminal_boundary_conc = preset->luminal_boundary_conc;
      cfg.chem_env.oxygen.luminal_transfer_coeff =
          preset->luminal_transfer_coeff;
      cfg.chem_env.oxygen.luminal_transfer_coeff_explicit = false;
      cfg.chem_env.oxygen.luminal_dtn_auto = preset->luminal_dtn_auto;
      cfg.chem_env.oxygen.robin_face_extrapolated =
          preset->robin_face_extrapolated;
      cfg.oxygen_z_gradient_enabled = false;
      cfg.chem_env.oxygen.delivery_uptake_enabled = true;
      cfg.chem_env.oxygen.respiration_driver = "funded";
      cfg.chem_env.oxygen.metabolic_switch_enabled = true;
      if (cfg.fixes.metabolism.uptake_limit == "none") {
        cfg.fixes.metabolism.uptake_limit = "delivery";
      }
      return true;
    }
    if (val == "anoxic" || val == "o2_off") {
      cfg.chem_env.oxygen.preset = val;
      cfg.chem_env.oxygen.enabled = false;
      cfg.oxygen_epithelial_boundary = "dirichlet";
      cfg.chem_env.oxygen.epithelial_conc = 0.0;
      cfg.oxygen_epithelial_transfer_coeff = 0.0;
      cfg.oxygen_epithelial_flux = 0.0;
      cfg.chem_env.oxygen.vbf_sink = 1.0e-3;
      cfg.chem_env.oxygen.luminal_robin_enabled = false;
      cfg.chem_env.oxygen.luminal_boundary_conc = 0.0;
      cfg.chem_env.oxygen.luminal_transfer_coeff = 0.0;
      cfg.chem_env.oxygen.luminal_transfer_coeff_explicit = false;
      cfg.chem_env.oxygen.luminal_dtn_auto = false;
      cfg.chem_env.oxygen.robin_face_extrapolated = false;
      cfg.oxygen_z_gradient_enabled = false;
      cfg.chem_env.oxygen.delivery_uptake_enabled = false;
      cfg.chem_env.oxygen.respiration_driver = "ambient";
      cfg.chem_env.oxygen.metabolic_switch_enabled = false;
      return true;
    }
    throw ConfigError(
        "invalid oxygen.preset: expected 'tissue_robin_healthy_dtn', "
        "'tissue_robin_antibiotic_dtn', 'tissue_robin_inflamed_dtn', "
        "'tissue_robin_healthy_legacy_neumann', 'tissue_robin_healthy', "
        "'tissue_robin_healthy_150um', 'tissue_robin_inflamed', 'anoxic', or "
        "'o2_off', got '" + val + "'");
  }
  if (key == "oxygen.enabled" || key == "oxygen_enabled") {
    cfg.chem_env.oxygen.enabled = parse_bool_config(val); return true;
  }
  if (key == "oxygen.epithelial_conc" || key == "oxygen_epithelial_conc") {
    cfg.chem_env.oxygen.epithelial_conc = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.epithelial_boundary"
      || key == "oxygen_epithelial_boundary") {
    (void)parse_epithelial_boundary_mode(key, val);
    cfg.oxygen_epithelial_boundary = val;
    return true;
  }
  if (key == "oxygen.epithelial_transfer_coeff"
      || key == "oxygen_epithelial_transfer_coeff") {
    cfg.oxygen_epithelial_transfer_coeff = parse_config_real(key, val);
    return true;
  }
  if (key == "oxygen.epithelial_flux"
      || key == "oxygen_epithelial_flux") {
    cfg.oxygen_epithelial_flux = parse_config_real(key, val);
    return true;
  }
  if (key == "oxygen.delivery_uptake_enabled"
      || key == "oxygen_delivery_uptake_enabled") {
    cfg.chem_env.oxygen.delivery_uptake_enabled = parse_bool_config(val);
    return true;
  }
  if (key == "oxygen.respiration_driver"
      || key == "oxygen_respiration_driver") {
    if (val != "ambient" && val != "funded") {
      throw ConfigError(
          "invalid oxygen.respiration_driver: expected 'ambient' or "
          "'funded', got '" + val + "'");
    }
    cfg.chem_env.oxygen.respiration_driver = val;
    return true;
  }
  if (key == "oxygen.ros_driver" || key == "oxygen_ros_driver") {
    if (val != "ambient" && val != "funded") {
      throw ConfigError(
          "invalid oxygen.ros_driver: expected 'ambient' or 'funded', got '"
          + val + "'");
    }
    cfg.chem_env.oxygen.ros_driver = val;
    return true;
  }
  if (key == "oxygen.D_free" || key == "oxygen_D_free") {
    cfg.chem_env.oxygen.D_free = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.Km" || key == "oxygen_Km") {
    cfg.chem_env.oxygen.Km = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.boost_max" || key == "oxygen_boost_max") {
    cfg.chem_env.oxygen.boost_max = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.metabolic_switch_enabled"
      || key == "oxygen_metabolic_switch_enabled") {
    cfg.chem_env.oxygen.metabolic_switch_enabled = parse_bool_config(val); return true;
  }
  if (key == "oxygen.mu_crit" || key == "oxygen_mu_crit") {
    cfg.chem_env.oxygen.mu_crit = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.aerobic_mu_factor" || key == "oxygen_aerobic_mu_factor") {
    cfg.chem_env.oxygen.aerobic_mu_factor = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.anaerobic_mu_factor" || key == "oxygen_anaerobic_mu_factor") {
    cfg.chem_env.oxygen.anaerobic_mu_factor = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.aerobic_carbon_cost_factor"
      || key == "oxygen_aerobic_carbon_cost_factor") {
    cfg.chem_env.oxygen.aerobic_carbon_cost_factor = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.anaerobic_carbon_cost_factor"
      || key == "oxygen_anaerobic_carbon_cost_factor") {
    cfg.chem_env.oxygen.anaerobic_carbon_cost_factor = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.tau_metabolic_switch"
      || key == "oxygen_tau_metabolic_switch") {
    cfg.chem_env.oxygen.tau_metabolic_switch = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.ferm_acid_yield" || key == "oxygen_ferm_acid_yield") {
    cfg.chem_env.oxygen.ferm_acid_yield = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.anaerobic_maintenance_factor"
      || key == "oxygen_anaerobic_maintenance_factor") {
    cfg.chem_env.oxygen.anaerobic_maintenance_factor = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.q_consumption" || key == "oxygen_q_consumption") {
    cfg.chem_env.oxygen.q_consumption = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.q_maintenance" || key == "oxygen_q_maintenance") {
    cfg.chem_env.oxygen.q_maintenance = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.vbf_sink" || key == "oxygen_vbf_sink") {
    cfg.chem_env.oxygen.vbf_sink = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.k_ROS" || key == "oxygen_k_ROS") {
    cfg.chem_env.oxygen.k_ROS = parse_config_real(key, val); return true;
  }
  if (key == "oxygen.k_ROS_respiratory"
      || key == "oxygen_k_ROS_respiratory") {
    cfg.chem_env.oxygen.k_ROS_respiratory = parse_config_real(key, val);
    return true;
  }
  if (key == "oxygen.k_ROS_funded"
      || key == "oxygen_k_ROS_funded") {
    cfg.chem_env.oxygen.k_ROS_funded = parse_config_real(key, val);
    return true;
  }
  if (key == "oxygen.luminal_robin_enabled"
      || key == "oxygen_luminal_robin_enabled") {
    cfg.chem_env.oxygen.luminal_robin_enabled = parse_bool_config(val);
    return true;
  }
  if (key == "oxygen.luminal_boundary_conc"
      || key == "oxygen_luminal_boundary_conc") {
    cfg.chem_env.oxygen.luminal_boundary_conc = parse_config_real(key, val);
    return true;
  }
  if (key == "oxygen.luminal_transfer_coeff"
      || key == "oxygen_luminal_transfer_coeff") {
    cfg.chem_env.oxygen.luminal_transfer_coeff = parse_config_real(key, val);
    cfg.chem_env.oxygen.luminal_transfer_coeff_explicit = true;
    return true;
  }
  if (key == "oxygen.luminal_dtn_auto"
      || key == "oxygen_luminal_dtn_auto") {
    cfg.chem_env.oxygen.luminal_dtn_auto = parse_bool_config(val);
    return true;
  }
  if (key == "oxygen.robin_face_extrapolated"
      || key == "oxygen_robin_face_extrapolated") {
    cfg.chem_env.oxygen.robin_face_extrapolated = parse_bool_config(val);
    return true;
  }
  return false;
}

bool apply_acetate_dyn_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "acetate.enabled" || key == "acetate_enabled") {
    cfg.chem_env.acetate.enabled = parse_bool_config(val); return true;
  }
  if (key == "acetate.D_free" || key == "acetate_D_free") {
    cfg.chem_env.acetate.D_free = parse_config_real(key, val); return true;
  }
  if (key == "acetate.initial_conc" || key == "acetate_initial_conc") {
    cfg.chem_env.acetate.initial_conc = parse_config_real(key, val); return true;
  }
  if (key == "acetate.boundary_conc" || key == "acetate_boundary_conc") {
    cfg.chem_env.acetate.boundary_conc = parse_config_real(key, val); return true;
  }
  if (key == "acetate.vbf_production" || key == "acetate_vbf_production") {
    cfg.chem_env.acetate.vbf_production = parse_config_real(key, val); return true;
  }
  if (key == "acetate.vbf_consumption" || key == "acetate_vbf_consumption") {
    cfg.chem_env.acetate.vbf_consumption = parse_config_real(key, val); return true;
  }
  if (key == "acetate.overflow_threshold" || key == "acetate_overflow_threshold") {
    cfg.chem_env.acetate.overflow_threshold = parse_config_real(key, val); return true;
  }
  if (key == "acetate.overflow_rate" || key == "acetate_overflow_rate") {
    cfg.chem_env.acetate.overflow_rate = parse_config_real(key, val); return true;
  }
  if (key == "acetate.scavenge_Km" || key == "acetate_scavenge_Km") {
    cfg.chem_env.acetate.scavenge_Km = parse_config_real(key, val); return true;
  }
  if (key == "acetate.scavenge_rate" || key == "acetate_scavenge_rate") {
    cfg.chem_env.acetate.scavenge_rate = parse_config_real(key, val); return true;
  }
  if (key == "acetate.epithelial_uptake" || key == "acetate_epithelial_uptake") {
    cfg.chem_env.acetate.epithelial_uptake = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_mucin_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "mucin.enabled" || key == "mucin_enabled") {
    cfg.chem_env.mucin.enabled = parse_bool_config(val); return true;
  }
  if (key == "mucin.secretion_rate" || key == "mucin_secretion_rate") {
    cfg.chem_env.mucin.secretion_rate = parse_config_real(key, val); return true;
  }
  if (key == "mucin.Km_degradation" || key == "mucin_Km_degradation") {
    cfg.chem_env.mucin.Km_degradation = parse_config_real(key, val); return true;
  }
  if (key == "mucin.k_liberation" || key == "mucin_k_liberation") {
    cfg.chem_env.mucin.k_liberation = parse_config_real(key, val); return true;
  }
  if (key == "mucin.initial_conc" || key == "mucin_initial_conc") {
    cfg.chem_env.mucin.initial_conc = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_protease_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "protease.enabled" || key == "protease_enabled") {
    cfg.chem_env.protease.enabled = parse_bool_config(val); return true;
  }
  if (key == "protease.default_half_life" || key == "protease_default_half_life") {
    cfg.chem_env.protease.default_half_life = parse_config_real(key, val); return true;
  }
  if (key == "protease.dilution_rate" || key == "protease_dilution_rate") {
    cfg.chem_env.protease.dilution_rate = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_fur_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "fur.enabled" || key == "fur_enabled") {
    cfg.cell_bio.fur.enabled = parse_bool_config(val); return true;
  }
  if (key == "fur.Km" || key == "fur_Km") {
    cfg.cell_bio.fur.Km = parse_config_real(key, val); return true;
  }
  if (key == "fur.upregulation_max" || key == "fur_upregulation_max") {
    cfg.cell_bio.fur.upregulation_max = parse_config_real(key, val); return true;
  }
  if (key == "fur.receptor_max" || key == "fur_receptor_max") {
    cfg.cell_bio.fur.receptor_max = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_cdi_key(SimulationConfig& cfg, std::string_view key, const std::string& val) {
  if (key == "cdi.enabled" || key == "cdi_enabled") {
    cfg.cell_bio.cdi.enabled = parse_bool_config(val); return true;
  }
  if (key == "cdi.kill_rate" || key == "cdi_kill_rate") {
    cfg.cell_bio.cdi.kill_rate = parse_config_real(key, val); return true;
  }
  if (key == "cdi.contact_radius" || key == "cdi_contact_radius") {
    cfg.cell_bio.cdi.contact_radius = parse_config_real(key, val); return true;
  }
  if (key == "cdi.corpse_persistence" || key == "cdi_corpse_persistence") {
    cfg.cell_bio.cdi.corpse_persistence = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_run_key(SimulationConfig& cfg, std::string_view key,
                            const std::string& val) {
  if (key == "motility.enabled" || key == "motility_enabled") {
    cfg.cell_bio.motility.enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.swim_speed" || key == "motility_swim_speed") {
    cfg.cell_bio.motility.swim_speed = parse_config_real(key, val); return true;
  }
  if (key == "motility.run_mean_duration" || key == "motility_run_mean_duration") {
    cfg.cell_bio.motility.run_mean_duration = parse_config_real(key, val); return true;
  }
  if (key == "motility.stop_probability" || key == "motility_stop_probability") {
    cfg.cell_bio.motility.stop_probability = parse_config_real(key, val); return true;
  }
  if (key == "motility.stop_duration" || key == "motility_stop_duration") {
    cfg.cell_bio.motility.stop_duration = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_chemotaxis_key(SimulationConfig& cfg, std::string_view key,
                                   const std::string& val) {
  if (key == "motility.chemotaxis_enabled" || key == "motility_chemotaxis_enabled") {
    cfg.cell_bio.motility.chemotaxis_enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.chi_carbon" || key == "motility_chi_carbon") {
    cfg.cell_bio.motility.chi_carbon = parse_config_real(key, val); return true;
  }
  if (key == "motility.chemotaxis_threshold" || key == "motility_chemotaxis_threshold") {
    cfg.cell_bio.motility.chemotaxis_threshold = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_aerotaxis_key(SimulationConfig& cfg, std::string_view key,
                                  const std::string& val) {
  if (key == "motility.aerotaxis_enabled" || key == "motility_aerotaxis_enabled") {
    cfg.cell_bio.motility.aerotaxis_enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.aerotaxis_sensitivity" || key == "motility_aerotaxis_sensitivity") {
    cfg.cell_bio.motility.aerotaxis_sensitivity = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_energy_key(SimulationConfig& cfg, std::string_view key,
                               const std::string& val) {
  if (key == "motility.energy_taxis_enabled" || key == "motility_energy_taxis_enabled") {
    cfg.cell_bio.motility.energy_taxis_enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.energy_taxis_floor" || key == "motility_energy_taxis_floor") {
    cfg.cell_bio.motility.energy_taxis_floor = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_surface_key(SimulationConfig& cfg, std::string_view key,
                                const std::string& val) {
  if (key == "motility.surface_sensing_enabled" || key == "motility_surface_sensing_enabled") {
    cfg.cell_bio.motility.surface_sensing_enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.surface_sensing_depth" || key == "motility_surface_sensing_depth") {
    cfg.cell_bio.motility.surface_sensing_depth = parse_config_real(key, val); return true;
  }
  if (key == "motility.surface_sensing_floor" || key == "motility_surface_sensing_floor") {
    cfg.cell_bio.motility.surface_sensing_floor = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_mucin_key(SimulationConfig& cfg, std::string_view key,
                              const std::string& val) {
  if (key == "motility.mucin_drag_enabled" || key == "motility_mucin_drag_enabled") {
    cfg.cell_bio.motility.mucin_drag_enabled = parse_bool_config(val); return true;
  }
  if (key == "motility.mucin_drag_reference" || key == "motility_mucin_drag_reference") {
    cfg.cell_bio.motility.mucin_drag_reference = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_cluster_key(SimulationConfig& cfg, std::string_view key,
                                const std::string& val) {
  if (key == "motility.cluster_suppress_radius" || key == "motility_cluster_suppress_radius") {
    cfg.cell_bio.motility.cluster_suppress_radius = parse_config_real(key, val); return true;
  }
  if (key == "motility.cluster_suppress_threshold" || key == "motility_cluster_suppress_threshold") {
    cfg.cell_bio.motility.cluster_suppress_threshold = parse_config_int(key, val); return true;
  }
  if (key == "motility.cluster_tumble_factor" || key == "motility_cluster_tumble_factor") {
    cfg.cell_bio.motility.cluster_tumble_factor = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_motility_key(SimulationConfig& cfg, std::string_view key,
                        const std::string& val) {
  return apply_motility_run_key(cfg, key, val)
      || apply_motility_chemotaxis_key(cfg, key, val)
      || apply_motility_aerotaxis_key(cfg, key, val)
      || apply_motility_energy_key(cfg, key, val)
      || apply_motility_surface_key(cfg, key, val)
      || apply_motility_mucin_key(cfg, key, val)
      || apply_motility_cluster_key(cfg, key, val);
}

bool apply_quorum_sensing_key(SimulationConfig& cfg, std::string_view key,
                              const std::string& val) {
  if (key == "quorum_sensing.enabled" || key == "quorum_sensing_enabled") {
    cfg.quorum_sensing.enabled = parse_bool_config(val); return true;
  }
  if (key == "quorum_sensing.ai2_basal_rate" || key == "quorum_sensing_ai2_basal_rate") {
    cfg.quorum_sensing.ai2_basal_rate = parse_config_real(key, val); return true;
  }
  if (key == "quorum_sensing.ai2_growth_coupled"
      || key == "quorum_sensing_ai2_growth_coupled") {
    cfg.quorum_sensing.ai2_growth_coupled = parse_config_real(key, val); return true;
  }
  if (key == "quorum_sensing.lsr_vmax" || key == "quorum_sensing_lsr_vmax") {
    cfg.quorum_sensing.lsr_vmax = parse_config_real(key, val); return true;
  }
  if (key == "quorum_sensing.lsr_km" || key == "quorum_sensing_lsr_km") {
    cfg.quorum_sensing.lsr_km = parse_config_real(key, val); return true;
  }
  if (key == "quorum_sensing.ai2_D_free" || key == "quorum_sensing_ai2_D_free") {
    cfg.quorum_sensing.ai2_D_free = parse_config_real(key, val); return true;
  }
  if (key == "quorum_sensing.ai2_decay_rate" || key == "quorum_sensing_ai2_decay_rate") {
    cfg.quorum_sensing.ai2_decay_rate = parse_config_real(key, val); return true;
  }
  // Spec key name is ai2_chemotaxis (maps to ai2_chemotaxis_enabled)
  if (key == "quorum_sensing.ai2_chemotaxis" || key == "quorum_sensing_ai2_chemotaxis") {
    cfg.quorum_sensing.ai2_chemotaxis_enabled = parse_bool_config(val); return true;
  }
  if (key == "quorum_sensing.chi_ai2" || key == "quorum_sensing_chi_ai2") {
    cfg.quorum_sensing.chi_ai2 = parse_config_real(key, val); return true;
  }
  return false;
}

bool apply_prophage_key(SimulationConfig& cfg, std::string_view key,
                        const std::string& val) {
  if (key == "prophage.enabled") {
    cfg.prophage.enabled = parse_bool_config(val); return true;
  }
  if (key == "prophage.lysogen_prevalence_init") {
    cfg.prophage.lysogen_prevalence_init = parse_config_real(key, val); return true;
  }
  if (key == "prophage.active_inducible_fraction") {
    cfg.prophage.active_inducible_fraction = parse_config_real(key, val); return true;
  }
  if (key == "prophage.k_spont") {
    cfg.prophage.k_spont = parse_config_real(key, val); return true;
  }
  if (key == "prophage.k_max_damage") {
    cfg.prophage.k_max_damage = parse_config_real(key, val); return true;
  }
  if (key == "prophage.K_damage") {
    cfg.prophage.K_damage = parse_config_real(key, val); return true;
  }
  if (key == "prophage.K_occ_nuclease") {
    cfg.prophage.K_occ_nuclease = parse_config_real(key, val); return true;
  }
  if (key == "prophage.hill_n") {
    cfg.prophage.hill_n = parse_config_real(key, val); return true;
  }
  if (key == "prophage.damage_stimulus") {
    cfg.prophage.damage_stimulus = parse_config_real(key, val); return true;
  }
  if (key == "prophage.nuclease_damage_weight") {
    cfg.prophage.nuclease_damage_weight = parse_config_real(key, val); return true;
  }
  if (key == "prophage.ros_damage_weight") {
    throw ConfigError(
        "legacy config key 'prophage.ros_damage_weight' is no longer supported "
        "because ROS induction is now a linear hazard channel (1/s) separated "
        "from dimensionless Hill inputs; migrate to 'prophage.ros_hazard_scale' "
        "(default 1.0)");
  }
  if (key == "prophage.ros_hazard_scale") {
    cfg.prophage.ros_hazard_scale = parse_config_real(key, val); return true;
  }
  if (key == "prophage.lysis_delay_s") {
    cfg.prophage.lysis_delay_s = parse_config_real(key, val); return true;
  }
  if (key == "prophage.virion_burst_size") {
    cfg.prophage.virion_burst_size = parse_config_real(key, val); return true;
  }
  if (key == "prophage.D_virion") {
    cfg.prophage.D_virion = parse_config_real(key, val); return true;
  }
  if (key == "prophage.virion_retardation") {
    cfg.prophage.virion_retardation = parse_config_real(key, val); return true;
  }
  if (key == "prophage.k_virion_decay") {
    cfg.prophage.k_virion_decay = parse_config_real(key, val); return true;
  }
  if (key == "prophage.virion_washout_scale") {
    cfg.prophage.virion_washout_scale = parse_config_real(key, val); return true;
  }
  if (key == "prophage.k_adsorb") {
    cfg.prophage.k_adsorb = parse_config_real(key, val); return true;
  }
  if (key == "prophage.p_lysogeny") {
    cfg.prophage.p_lysogeny = parse_config_real(key, val); return true;
  }
  if (key == "prophage.adsorption_receptor") {
    cfg.prophage.adsorption_receptor = val; return true;
  }
  return false;
}

std::vector<Int> parse_config_int_list(std::string_view key,
                                       const std::string& val) {
  std::string inner = trim_config(val);
  if (inner.size() >= 2 && inner.front() == '[' && inner.back() == ']') {
    inner = trim_config(std::string_view(inner).substr(1, inner.size() - 2));
  }
  std::vector<Int> out;
  if (inner.empty()) return out;
  size_t start = 0;
  while (start <= inner.size()) {
    const size_t comma = inner.find(',', start);
    const std::string token = trim_config(
        comma == std::string::npos
            ? std::string_view(inner).substr(start)
            : std::string_view(inner).substr(start, comma - start));
    if (token.empty()) {
      throw ConfigError("empty integer entry in '" + std::string(key) + "'");
    }
    out.push_back(parse_config_int(key, token));
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  return out;
}

Real parse_unit_interval_real(std::string_view key, const std::string& val) {
  const Real parsed = parse_config_real(key, val);
  if (!std::isfinite(parsed) || parsed < 0.0 || parsed > 1.0) {
    throw ConfigError(std::format("{} must be finite and in [0, 1]", key));
  }
  return parsed;
}

bool apply_layer2_option_b_key(Layer2Config& c,
                               std::string_view key,
                               std::string_view sub,
                               const std::string& val) {
  if (sub == "inner_penetration") {
    c.inner_penetration = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "outer_retention") {
    c.outer_retention = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "lattice_enabled") { c.lattice_enabled = parse_bool_config(val); return true; }
  if (sub == "lattice_nx") { c.lattice_nx = parse_positive_config_int(key, val); return true; }
  if (sub == "lattice_ny") { c.lattice_ny = parse_positive_config_int(key, val); return true; }
  if (sub == "patch_spacing_um") { c.patch_spacing_um = parse_positive_config_real(key, val); return true; }
  if (sub == "lattice_p_local") { c.lattice_p_local = parse_config_real(key, val); return true; }
  if (sub == "lattice_periodic_bc") { c.lattice_periodic_bc = parse_bool_config(val); return true; }
  if (sub == "use_patch_table_v2") { c.use_patch_table_v2 = parse_bool_config(val); return true; }
  if (sub == "patch_table_v2_path") { c.patch_table_v2_path = val; return true; }
  if (sub == "allow_reference_patch_table_v2") { c.allow_reference_patch_table_v2 = parse_bool_config(val); return true; }
  if (sub == "allow_legacy_v1_schema") { c.allow_legacy_v1_schema = parse_bool_config(val); return true; }
  if (sub == "genotype_aware_tabulated") { c.genotype_aware_tabulated = parse_bool_config(val); return true; }
  if (sub == "colicin_enabled") { c.colicin_enabled = parse_bool_config(val); return true; }
  if (sub == "t_unit_patch_mol_m3") { c.t_unit_patch_mol_m3 = parse_positive_config_real(key, val); return true; }
  if (sub == "t_unit_recalibration_status") { c.t_unit_recalibration_status = val; return true; }
  if (sub == "colicin_receptor") { c.colicin_receptor = val; return true; }
  if (sub == "colicin_ligand_conc_mol_m3") { c.colicin_ligand_conc_mol_m3 = parse_config_real(key, val); return true; }
  if (sub == "sos_basal_lysis_rate_per_s") { c.sos_basal_lysis_rate_per_s = parse_config_real(key, val); return true; }
  if (sub == "use_dualzone_150um_stratum") { c.use_dualzone_150um_stratum = parse_bool_config(val); return true; }
  return false;
}

// Spec 13 Phase 1 — Layer-2 mucus-segment keys (layer2.*). All flat;
// per-type fields are spelled layer2.<crypt|proximal|distal>_<field>
// where field ∈ {fraction, disruption_prob, single_cell_loss_per_h,
// supply_mult}. Off by default; see src/layer2/layer2_config.h.
bool apply_layer2_key(SimulationConfig& cfg, std::string_view key,
                      const std::string& val) {
  if (!key.starts_with("layer2.")) return false;
  const std::string_view sub = key.substr(7);
  Layer2Config& c = cfg.layer2;

  const size_t us = sub.find('_');
  const std::string_view head = us == std::string_view::npos
                                    ? sub
                                    : sub.substr(0, us);
  Layer2TypeConfig* tc = nullptr;
  if (head == "crypt") tc = &c.crypt;
  if (head == "proximal") tc = &c.exposed_proximal;
  if (head == "distal") tc = &c.exposed_distal;
  if (tc != nullptr) {
    const std::string_view field =
        us == std::string_view::npos ? std::string_view{} : sub.substr(us + 1);
    if (field == "fraction") {
      tc->fraction = parse_config_real(key, val); return true;
    }
    if (field == "disruption_prob") {
      tc->disruption_prob = parse_config_real(key, val); return true;
    }
    if (field == "single_cell_loss_per_h") {
      tc->single_cell_loss_per_s = parse_config_real(key, val) / 3600.0;
      return true;
    }
    if (field == "supply_mult") {
      tc->supply_mult = parse_config_real(key, val); return true;
    }
    return false;
  }

  if (sub == "enabled") { c.enabled = parse_bool_config(val); return true; }
  if (sub == "n_patches") { c.n_patches = parse_positive_config_int(key, val); return true; }
  if (sub == "patch_lateral_m") { c.patch_lateral_m = parse_positive_config_real(key, val); return true; }
  if (sub == "patch_depth_m") { c.patch_depth_m = parse_positive_config_real(key, val); return true; }
  if (sub == "mucus_thickness_m") { c.mucus_thickness_m = parse_positive_config_real(key, val); return true; }
  if (sub == "contraction_rate_per_min") { c.contraction_rate_per_min = parse_config_real(key, val); return true; }
  if (sub == "agent_loss_fraction") { c.agent_loss_fraction = parse_config_real(key, val); return true; }
  if (sub == "transit_half_life_s") { c.transit_half_life_s = parse_positive_config_real(key, val); return true; }
  if (sub == "transit_half_life_h") { c.transit_half_life_s = parse_positive_config_real(key, val) * 3600.0; return true; }
  if (sub == "reattach_prob_per_transit") { c.reattach_prob_per_transit = parse_config_real(key, val); return true; }
  if (sub == "establish_prob_single") { c.establish_prob_single = parse_config_real(key, val); return true; }
  if (sub == "establish_ratio") { c.establish_ratio = parse_config_real(key, val); return true; }
  if (key == "layer2.live_immigration_rate_per_s") {
    const Real parsed = parse_config_real(key, val);
    if (parsed < 0.0 || !std::isfinite(parsed)) {
      throw ConfigError(std::string(key) + " must be finite and >= 0");
    }
    c.live_immigration_rate_per_s = parsed;
    return true;
  }
  if (key == "layer2.live_immigration_z_slab_fraction") {
    const Real parsed = parse_config_real(key, val);
    if (parsed <= 0.0 || parsed > 1.0 || !std::isfinite(parsed)) {
      throw ConfigError(std::string(key) + " must be finite in (0, 1]");
    }
    c.live_immigration_z_slab_fraction = parsed;
    return true;
  }
  if (sub == "occupancy_min_agents") { c.occupancy_min_agents = parse_positive_config_int(key, val); return true; }
  if (sub == "initial_patch_fraction") { c.initial_patch_fraction = parse_config_real(key, val); return true; }
  if (sub == "initial_founder_cells") { c.initial_founder_cells = parse_positive_config_int(key, val); return true; }
  if (sub == "initial_pool_cells") { c.initial_pool_cells = parse_config_int(key, val); return true; }
  if (sub == "bloom_factor") {
    const Real parsed = parse_config_real(key, val);
    if (parsed < 0.0) {
      throw ConfigError(std::string(key) + " must be non-negative");
    }
    c.bloom_factor = parsed;
    return true;
  }
  if (sub == "bloom_sustain_s") { c.bloom_sustain_s = parse_positive_config_real(key, val); return true; }
  if (sub == "spatial_packing_fraction") { c.spatial_packing_fraction = parse_positive_config_real(key, val); return true; }
  if (sub == "cell_radius_m") { c.cell_radius_m = parse_positive_config_real(key, val); return true; }
  if (sub == "segment_dysbiosis_threshold") { c.segment_dysbiosis_threshold = parse_config_real(key, val); return true; }
  if (sub == "segment_guard_window_s") { c.segment_guard_window_s = parse_positive_config_real(key, val); return true; }
  if (sub == "invalid_patch_fraction_stop") { c.invalid_patch_fraction_stop = parse_config_real(key, val); return true; }
  if (key == "layer2.audit_patch_index" || key == "layer2.audit.patch_index") {
    if (!c.audit.patch_indices.empty()) {
      throw ConfigError(
          "layer2 cannot specify both audit.patch_index and "
          "audit.patch_indices");
    }
    c.audit.patch_index = parse_config_int(key, val);
    return true;
  }
  if (key == "layer2.audit_patch_indices" ||
      key == "layer2.audit.patch_indices") {
    if (c.audit.patch_index != -1) {
      throw ConfigError(
          "layer2 cannot specify both audit.patch_index and "
          "audit.patch_indices");
    }
    c.audit.patch_indices = parse_config_int_list(key, val);
    return true;
  }
  if (sub == "audit_interval_s" || sub == "audit.interval_s") {
    c.audit.interval_s = parse_positive_config_real(key, val); return true;
  }
  if (sub == "audit_tolerance" || sub == "audit.tolerance") {
    c.audit.tolerance = parse_positive_config_real(key, val); return true;
  }
  if (sub == "audit_halt" || sub == "audit.halt" ||
      sub == "audit.halt_on_exceed") {
    c.audit.halt_on_exceed = parse_bool_config(val); return true;
  }
  if (sub == "audit_lineage_file" || sub == "audit.lineage_file") {
    c.audit.lineage_file = val; return true;
  }
  if (key == "layer2.live_physics_mode") {
    c.live_physics_mode = val; return true;
  }
  if (key == "layer2.live_oxygen_preset") {
    c.live_oxygen_preset = val; return true;
  }
  if (key == "layer2.live_crypt_flow_for_crypt_patches" ||
      key == "layer2.live_crypt_flow_on_crypt_patches") {
    c.live_crypt_flow_for_crypt_patches = parse_bool_config(val); return true;
  }
  if (key == "layer2.live_inherit_oxygen") {
    c.live_inherit_oxygen = parse_bool_config(val); return true;
  }
  if (key == "layer2.live_crypt_contraction_shelter_scale") {
    c.live_crypt_contraction_shelter_scale = parse_config_real(key, val);
    return true;
  }
  if (key == "layer2.live_align_patch_table_delivery") {
    c.live_align_patch_table_delivery = parse_bool_config(val); return true;
  }
  if (sub == "timeseries_file") { c.timeseries_file = val; return true; }
  if (sub == "summary_interval_steps") { c.summary_interval_steps = parse_positive_config_int(key, val); return true; }
  if (sub == "provenance_file") { c.provenance_file = val; return true; }
  if (sub == "checkpoint_file") { c.checkpoint_file = val; return true; }
  if (sub == "checkpoint_interval_steps") { c.checkpoint_interval_steps = parse_config_int(key, val); return true; }
  if (sub == "checkpoint_final") { c.checkpoint_final = parse_bool_config(val); return true; }
  if (sub == "lean_snapshot_file") {
    c.lean_snapshot_file = val;
    return true;
  }
  if (sub == "lean_snapshot_interval_steps") {
    const Int v = parse_config_int(key, val);
    if (v < 0) {
      throw ConfigError("layer2.lean_snapshot_interval_steps must be >= 0");
    }
    c.lean_snapshot_interval_steps = v;
    return true;
  }
  if (sub == "lean_snapshot_z_barrier_um") {
    c.lean_snapshot_z_barrier_um = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "lean_snapshot_n_z_bins") {
    const Int v = parse_positive_config_int(key, val);
    if (v > static_cast<Int>(std::numeric_limits<int>::max())) {
      throw ConfigError("layer2.lean_snapshot_n_z_bins exceeds int range");
    }
    c.lean_snapshot_n_z_bins = static_cast<int>(v);
    return true;
  }
  if (sub == "lean_snapshot_patch_spacing_um") {
    c.lean_snapshot_patch_spacing_um = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "lean_snapshot_compression_level") {
    const Int v = parse_config_int(key, val);
    if (v < 0 || v > 9) {
      throw ConfigError("layer2.lean_snapshot_compression_level must be in [0, 9]");
    }
    c.lean_snapshot_compression_level = static_cast<int>(v);
    return true;
  }
  return apply_layer2_option_b_key(c, key, sub, val);
}

DepositStratum parse_deposit_stratum(std::string_view key,
                                     const std::string& val) {
  std::string lowered = trim_config(val);
  std::ranges::transform(lowered, lowered.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  if (lowered == "outer") {
    return DepositStratum::Outer;
  }
  if (lowered == "inner_direct") {
    return DepositStratum::InnerDirect;
  }
  throw ConfigError(std::format(
      "{} must be 'outer' or 'inner_direct', got '{}'", key, val));
}

Real parse_nonneg_config_real(std::string_view key, const std::string& val) {
  const Real parsed = parse_config_real(key, val);
  if (!std::isfinite(parsed) || parsed < 0.0) {
    throw ConfigError(std::format("{} must be finite and non-negative", key));
  }
  return parsed;
}

std::vector<uint8_t> parse_guild_id_list(std::string_view key,
                                         const std::string& val) {
  const std::vector<Int> raw = parse_config_int_list(key, val);
  std::vector<uint8_t> out;
  out.reserve(raw.size());
  for (const Int id : raw) {
    if (id < 0 || id > 255) {
      throw ConfigError(std::format(
          "{} entry {} must be in [0, 255]", key, id));
    }
    out.push_back(static_cast<uint8_t>(id));
  }
  return out;
}

std::array<Real, 3> parse_k_micro_triplet(std::string_view key,
                                          const std::string& val) {
  std::array<Real, 3> out{0.0, 0.0, 0.0};
  std::string cleaned = val;
  if (!cleaned.empty() && cleaned.front() == '[' && cleaned.back() == ']') {
    cleaned = cleaned.substr(1, cleaned.size() - 2);
  }
  size_t count = 0;
  size_t start = 0;
  while (start <= cleaned.size()) {
    const size_t comma = cleaned.find(',', start);
    const std::string token = (comma == std::string::npos)
                                  ? cleaned.substr(start)
                                  : cleaned.substr(start, comma - start);
    if (count >= 3) {
      throw ConfigError(std::string(key) +
                        " expects exactly 3 comma-separated positive numbers");
    }
    out[count++] = parse_positive_config_real(key, token);
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  if (count != 3) {
    throw ConfigError(std::string(key) +
                      " expects exactly 3 comma-separated positive numbers");
  }
  if (out[1] < out[0] || out[2] < out[0]) {
    throw ConfigError(
        std::string(key) +
        " violates INV-A2 (outer exposed capacities must be >= inner crypt capacity)");
  }
  return out;
}

Real parse_open_unit_real(std::string_view key, const std::string& val) {
  const Real parsed = parse_positive_config_real(key, val);
  if (parsed > 1.0) {
    throw ConfigError(std::string(key) + " must be in (0, 1]");
  }
  return parsed;
}

bool apply_layer3_region_option_b_field(Layer3RegionConfig& rc,
                                        std::string_view key,
                                        std::string_view field,
                                        const std::string& val) {
  if (field == "mucus_accessibility") {
    rc.mucus_accessibility = parse_unit_interval_real(key, val);
    rc.has_mucus_accessibility = true;
    return true;
  }
  if (field == "f_ecoli") {
    rc.f_ecoli = parse_open_unit_real(key, val);
    rc.has_f_ecoli = true;
    return true;
  }
  if (field == "lumen_k_scale") {
    rc.lumen_k_scale = parse_positive_config_real(key, val);
    rc.has_lumen_k_scale = true;
    return true;
  }
  if (field == "mucosal_ph_buffered") {
    rc.mucosal_ph_buffered = parse_positive_config_real(key, val);
    rc.has_mucosal_ph_buffered = true;
    return true;
  }
  if (field == "k_micro_per_mm2") {
    rc.k_micro_per_mm2 = parse_k_micro_triplet(key, val);
    rc.has_k_micro_per_mm2 = true;
    return true;
  }
  if (field == "inner_penetration") {
    rc.inner_penetration = parse_unit_interval_real(key, val);
    rc.has_inner_penetration = true;
    return true;
  }
  if (field == "outer_retention") {
    rc.outer_retention = parse_unit_interval_real(key, val);
    rc.has_outer_retention = true;
    return true;
  }
  if (field == "deposit_stratum") {
    rc.deposit_stratum = parse_deposit_stratum(key, val);
    rc.has_deposit_stratum = true;
    return true;
  }
  if (field == "ligand_b12_mol_m3") {
    rc.ligand_b12_mol_m3 = parse_nonneg_config_real(key, val);
    rc.has_ligand_b12 = true;
    return true;
  }
  if (field == "ligand_iron_mol_m3") {
    rc.ligand_iron_mol_m3 = parse_nonneg_config_real(key, val);
    rc.has_ligand_iron = true;
    return true;
  }
  return false;
}

std::vector<Int> parse_cohousing_host_row(std::string_view key,
                                          std::string_view host_tok) {
  std::vector<Int> host_ids;
  std::stringstream id_ss(trim_config(host_tok));
  std::string id_tok;
  while (std::getline(id_ss, id_tok, ',')) {
    const std::string t = trim_config(id_tok);
    if (t.empty()) {
      throw ConfigError("empty entry in layer3.cohousing_initial_host_strains");
    }
    const Int sid = parse_config_int(key, t);
    if (sid < 0) {
      throw ConfigError(
          "layer3.cohousing_initial_host_strains indices must be >= 0");
    }
    host_ids.push_back(sid);
  }
  if (host_ids.empty()) {
    throw ConfigError(
        "layer3.cohousing_initial_host_strains host entry cannot be empty");
  }
  return host_ids;
}

std::vector<std::vector<Int>> parse_cohousing_host_strains_text(
    std::string_view key, const std::string& val) {
  std::vector<std::vector<Int>> rows;
  const std::string trimmed = trim_config(val);
  if (trimmed.empty()) {
    return rows;
  }
  if (trimmed.back() == ';') {
    throw ConfigError(
        "layer3.cohousing_initial_host_strains host entry cannot be empty");
  }
  std::stringstream host_ss(trimmed);
  std::string host_tok;
  while (std::getline(host_ss, host_tok, ';')) {
    rows.push_back(parse_cohousing_host_row(key, host_tok));
  }
  return rows;
}

bool apply_layer3_option_b_key(Layer3Config& c,
                               std::string_view key,
                               std::string_view sub,
                               const std::string& val) {
  if (sub == "inner_penetration") {
    c.inner_penetration = parse_unit_interval_real(key, val);
    c.has_inner_penetration = true;
    return true;
  }
  if (sub == "outer_retention") {
    c.outer_retention = parse_unit_interval_real(key, val);
    c.has_outer_retention = true;
    return true;
  }
  if (sub == "deposit_stratum") {
    c.deposit_stratum = parse_deposit_stratum(key, val);
    c.has_deposit_stratum = true;
    return true;
  }
  if (sub == "use_patch_table_v2") {
    c.use_patch_table_v2 = parse_bool_config(val);
    return true;
  }
  if (sub == "patch_table_v2_path") {
    c.patch_table_v2_path = val;
    return true;
  }
  if (sub == "allow_reference_patch_table_v2") {
    c.allow_reference_patch_table_v2 = parse_bool_config(val);
    return true;
  }
  if (sub == "patch_table_v2_stratum_supply_mode") {
    const auto parsed = patch_table_v2_stratum_supply_mode_from_string(val);
    if (!parsed.has_value()) {
      throw ConfigError(
          "invalid layer3.patch_table_v2_stratum_supply_mode: '" + val +
          "' (expected layer2_stratum_defaults or uniform_regional)");
    }
    c.patch_table_v2_stratum_supply_mode = *parsed;
    c.has_patch_table_v2_stratum_supply_mode = true;
    return true;
  }
  if (sub == "patch_table_v2_mc_replicate_seed") {
    c.patch_table_v2_mc_replicate_seed = parse_strict_config_uint64(key, val);
    c.has_patch_table_v2_mc_replicate_seed = true;
    return true;
  }
  if (sub == "patch_table_v2_t_unit_scale") {
    c.patch_table_v2_t_unit_scale = parse_nonneg_config_real(key, val);
    c.has_patch_table_v2_t_unit_scale = true;
    return true;
  }
  if (sub == "use_dualzone_150um_stratum") {
    c.use_dualzone_150um_stratum = parse_bool_config(val);
    return true;
  }
  if (sub == "guild_id_by_strain") {
    c.guild_id_by_strain = parse_guild_id_list(key, val);
    return true;
  }
  if (sub == "ligand_b12_mol_m3") {
    c.ligand_b12_mol_m3 = parse_nonneg_config_real(key, val);
    c.has_ligand_b12 = true;
    return true;
  }
  if (sub == "ligand_iron_mol_m3") {
    c.ligand_iron_mol_m3 = parse_nonneg_config_real(key, val);
    c.has_ligand_iron = true;
    return true;
  }
  if (sub == "interfaces_v2_mode") {
    c.interfaces_v2_mode = parse_bool_config(val);
    return true;
  }
  if (sub == "coupling_mode") {
    const auto parsed =
        interfaces_v2::microcolony_coupling_mode_from_string(val);
    if (!parsed.has_value()) {
      throw ConfigError("invalid layer3.coupling_mode: '" + val +
                        "' (expected sparse_microcolony_occupancy, "
                        "monoculture_v2, or uniform_dilution)");
    }
    c.coupling_mode = *parsed;
    c.has_coupling_mode = true;
    return true;
  }
  if (sub == "f_ecoli") {
    c.f_ecoli = parse_open_unit_real(key, val);
    c.has_f_ecoli = true;
    return true;
  }
  if (sub == "k_micro_per_mm2") {
    c.k_micro_per_mm2 = parse_k_micro_triplet(key, val);
    c.has_k_micro_per_mm2 = true;
    return true;
  }
  if (sub == "lumen_k_scale") {
    c.lumen_k_scale = parse_positive_config_real(key, val);
    c.has_lumen_k_scale = true;
    return true;
  }
  if (sub == "mucosal_ph_mode") {
    const auto parsed = interfaces_v2::mucosal_ph_mode_from_string(val);
    if (!parsed.has_value()) {
      throw ConfigError("invalid layer3.mucosal_ph_mode: '" + val +
                        "' (expected juxtamucosal_hco3_buffered or "
                        "bulk_luminal_unbuffered)");
    }
    c.mucosal_ph_mode = *parsed;
    c.has_mucosal_ph_mode = true;
    return true;
  }
  if (sub == "mucosal_ph_buffered") {
    c.mucosal_ph_buffered = parse_positive_config_real(key, val);
    c.has_mucosal_ph_buffered = true;
    return true;
  }
  if (sub == "ecological_macro_dt_s") {
    c.ecological_macro_dt_s = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "colicin_enabled") {
    c.colicin_enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "allow_deprecated_mucus_accessibility") {
    c.allow_deprecated_mucus_accessibility = parse_bool_config(val);
    return true;
  }
  // Stage 1 Track C (PR-C1 / C1-07) ecology, purge, and recalibration hooks.
  if (sub == "ecology_v2_enabled") {
    c.ecology_v2_enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "per_benchmark_cost_override_prohibited") {
    const bool parsed = parse_bool_config(val);
    if (!parsed) {
      throw ConfigError(
          "layer3.per_benchmark_cost_override_prohibited cannot be disabled");
    }
    c.per_benchmark_cost_override_prohibited = true;
    return true;
  }
  if (sub == "eco_env_stoch_enabled") {
    c.eco_env_stoch_enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "eco_env_tau_days") {
    c.eco_env_tau_days = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "eco_env_sigma_shared") {
    c.eco_env_sigma_shared = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_env_sigma_guild") {
    c.eco_env_sigma_guild = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "guild_partition_alpha") {
    c.guild_partition_alpha = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "eco_host_load_log_sigma") {
    c.eco_host_load_log_sigma = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_discrete_threshold") {
    c.eco_discrete_threshold = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_patch_reattach_p0") {
    c.eco_patch_reattach_p0 = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_patch_shed_base_per_h") {
    c.eco_patch_shed_base_per_h = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_patch_priority_strength") {
    c.eco_patch_priority_strength = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "eco_lumen_bloom_density_scale") {
    c.eco_lumen_bloom_density_scale = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "eco_neutral_immigrant_regions") {
    c.eco_neutral_immigrant_regions = parse_bool_config(val);
    return true;
  }
  if (sub == "eco_immigration_enabled") {
    c.eco_immigration_enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "eco_immigration_rate_per_day") {
    c.eco_immigration_rate_per_day = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_immigration_bolus_cells") {
    c.eco_immigration_bolus_cells = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "eco_immigrant_fitness_mean") {
    c.eco_immigrant_fitness_mean = parse_config_real(key, val);
    return true;
  }
  if (sub == "eco_immigrant_fitness_sd") {
    c.eco_immigrant_fitness_sd = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_mutation_enabled") {
    c.eco_mutation_enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "eco_mutation_rate_per_day") {
    c.eco_mutation_rate_per_day = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "eco_mutant_fitness_mean") {
    c.eco_mutant_fitness_mean = parse_config_real(key, val);
    return true;
  }
  if (sub == "eco_mutant_fitness_sd") {
    c.eco_mutant_fitness_sd = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "t_unit_patch_mol_m3") {
    c.t_unit_patch_mol_m3 = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "t_unit_recalibration_status") {
    c.t_unit_recalibration_status = val;
    return true;
  }
  if (sub == "spatial_hetero_overlap") {
    c.spatial_hetero_overlap = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "sos_basal_vivo_scale") {
    c.sos_basal_vivo_scale = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "sos_lysis_prob_div") {
    c.sos_lysis_prob_div = parse_unit_interval_real(key, val);
    return true;
  }
  if (sub == "plasmid_carriage_cost") {
    const Real v = parse_nonneg_config_real(key, val);
    if (v >= 1.0) {
      throw ConfigError(std::string(key) + " must be in [0, 1)");
    }
    c.plasmid_carriage_cost = v;
    return true;
  }
  if (sub == "resistance_cost") {
    const Real v = parse_nonneg_config_real(key, val);
    if (v >= 1.0) {
      throw ConfigError(std::string(key) + " must be in [0, 1)");
    }
    c.resistance_cost = v;
    return true;
  }
  if (sub == "toxin_protease_decay_s") {
    c.toxin_protease_decay_s = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "coprophagy_transfer_rate_per_day") {
    c.coprophagy_transfer_rate_per_day = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "coprophagy_bolus_cells") {
    c.coprophagy_bolus_cells = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "coprophagy_pellet_halflife_h") {
    c.coprophagy_pellet_halflife_h = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "cohousing_n_hosts") {
    c.cohousing_n_hosts = parse_positive_config_int(key, val);
    return true;
  }
  if (sub == "cohousing_initial_host_strains") {
    c.cohousing_initial_host_strains =
        parse_cohousing_host_strains_text(key, val);
    return true;
  }
  if (sub == "prophage_inducible_hazard_per_s") {
    c.prophage_inducible_hazard_per_s = parse_nonneg_config_real(key, val);
    c.has_prophage_inducible_hazard = true;
    return true;
  }
  if (sub == "prophage_recalibration_status") {
    c.prophage_recalibration_status = val;
    return true;
  }
  if (sub == "purge.enabled") {
    c.purge.enabled = parse_bool_config(val);
    return true;
  }
  if (sub == "purge.protocol") {
    const auto parsed = interfaces_v2::purge_protocol_from_string(val);
    if (!parsed.has_value()) {
      throw ConfigError("invalid layer3.purge.protocol: '" + val +
                        "' (expected lumen_only or coordinated_mucosal_flush)");
    }
    c.purge.protocol = *parsed;
    return true;
  }
  if (sub == "purge.trigger_time_h") {
    c.purge.trigger_time_h = parse_nonneg_config_real(key, val);
    return true;
  }
  if (sub == "purge.duration_h") {
    c.purge.duration_h = parse_positive_config_real(key, val);
    return true;
  }
  if (sub == "purge.lumen_wash_mult") {
    const Real v = parse_config_real(key, val);
    if (!std::isfinite(v) || v < 1.0) {
      throw ConfigError("layer3.purge.lumen_wash_mult must be finite and >= 1");
    }
    c.purge.lumen_wash_mult = v;
    return true;
  }
  if (sub == "purge.mucosa_shear_mult") {
    const Real v = parse_config_real(key, val);
    if (!std::isfinite(v) || v < 1.0) {
      throw ConfigError("layer3.purge.mucosa_shear_mult must be finite and >= 1");
    }
    c.purge.mucosa_shear_mult = v;
    return true;
  }
  if (sub == "purge.f_ecoli_post_purge") {
    const Real v = parse_config_real(key, val);
    if (!std::isfinite(v) || (v != -1.0 && (v <= 0.0 || v > 1.0))) {
      throw ConfigError(
          "layer3.purge.f_ecoli_post_purge must be -1 (retain) or in (0, 1]");
    }
    c.purge.f_ecoli_post_purge = v;
    return true;
  }
  return false;
}

bool apply_layer3_key(SimulationConfig& cfg, std::string_view key,
                      const std::string& val) {
  if (!key.starts_with("layer3.")) return false;
  const std::string_view sub = key.substr(7);
  Layer3Config& c = cfg.layer3;

  const size_t us = sub.find('_');
  const std::string_view head = us == std::string_view::npos
                                    ? sub
                                    : sub.substr(0, us);
  Layer3RegionConfig* rc = nullptr;
  if (head == "cecum") rc = &c.cecum;
  if (head == "transverse") rc = &c.transverse;
  if (head == "descending") rc = &c.descending;
  if (rc != nullptr) {
    const std::string_view field =
        us == std::string_view::npos ? std::string_view{} : sub.substr(us + 1);
    if (field == "transit_h") {
      rc->transit_h = parse_positive_config_real(key, val); return true;
    }
    if (field == "ph") {
      rc->ph = parse_positive_config_real(key, val); return true;
    }
    if (field == "lumen_carbon_mol_m3") {
      rc->lumen_carbon_mol_m3 = parse_positive_config_real(key, val);
      return true;
    }
    if (field == "lumen_volume_l") {
      rc->lumen_volume_L = parse_positive_config_real(key, val);
      return true;
    }
    if (field == "contraction_k0_per_min") {
      rc->contraction_k0_per_min = parse_config_real(key, val);
      return true;
    }
    if (field == "outflow_survival") {
      rc->outflow_survival = parse_config_real(key, val); return true;
    }
    if (field == "flora_density_cfu_ml") {
      rc->flora_density_cfu_ml = parse_positive_config_real(key, val);
      return true;
    }
    if (field == "patch_supply_scale") {
      rc->patch_supply_scale = parse_positive_config_real(key, val);
      return true;
    }
    if (field == "mucosal_area_m2") {
      rc->mucosal_area_m2 = parse_positive_config_real(key, val);
      return true;
    }
    if (field == "scalar_mix_h") {
      const Real parsed = parse_config_real(key, val);
      if (parsed < 0.0) {
        throw ConfigError(std::string(key) + " must be non-negative");
      }
      rc->scalar_mix_h = parsed;
      return true;
    }
    if (field == "background_scfa_mol_m3") {
      const Real parsed = parse_config_real(key, val);
      if (parsed < 0.0) {
        throw ConfigError(std::string(key) + " must be non-negative");
      }
      rc->background_scfa_mol_m3 = parsed;
      return true;
    }
    return apply_layer3_region_option_b_field(*rc, key, field, val);
  }

  if (sub == "enabled") { c.enabled = parse_bool_config(val); return true; }
  if (sub == "host_preset") { apply_layer3_host_preset(c, val); return true; }
  if (sub == "scale_pool_exit_by_area_fraction") {
    c.scale_pool_exit_by_area_fraction = parse_bool_config(val); return true;
  }
  if (sub == "uniform_profile") { c.uniform_profile = parse_bool_config(val); return true; }
  if (sub == "n_patches_per_region") { c.n_patches_per_region = parse_positive_config_int(key, val); return true; }
  if (sub == "f_edge") { c.f_edge = parse_config_real(key, val); return true; }
  if (sub == "reattach_p0") { c.reattach_p0 = parse_config_real(key, val); return true; }
  if (sub == "lumen_carbon_maintenance_rate") {
    const Real parsed = parse_config_real(key, val);
    if (parsed < 0.0) {
      throw ConfigError(std::string(key) + " must be non-negative");
    }
    c.lumen_carbon_maintenance_rate = parsed;
    return true;
  }
  if (sub == "lumen_anaerobic_maintenance_factor") {
    const Real parsed = parse_config_real(key, val);
    if (parsed < 0.0) {
      throw ConfigError(std::string(key) + " must be non-negative");
    }
    c.lumen_anaerobic_maintenance_factor = parsed;
    return true;
  }
  if (sub == "hapc_rate_per_day") { c.hapc_rate_per_day = parse_config_real(key, val); return true; }
  if (sub == "hapc_antegrade_fraction") { c.hapc_antegrade_fraction = parse_config_real(key, val); return true; }
  if (sub == "hapc_day_fraction") { c.hapc_day_fraction = parse_config_real(key, val); return true; }
  if (sub == "hapc_day_start_h") { c.hapc_day_start_h = parse_config_real(key, val); return true; }
  if (sub == "alpha_hapc_per_min") { c.alpha_hapc_per_min = parse_config_real(key, val); return true; }
  if (sub == "stool_g_per_day") { c.stool_g_per_day = parse_positive_config_real(key, val); return true; }
  if (sub == "flatness_bound") { c.flatness_bound = parse_positive_config_real(key, val); return true; }
  if (sub == "lumen_seed_cells") { c.lumen_seed_cells = parse_config_real(key, val); return true; }
  if (sub == "purge_at_s") { c.purge_at_s = parse_config_real(key, val); return true; }
  if (sub == "purge_at_h") { c.purge_at_s = parse_config_real(key, val) * 3600.0; return true; }
  if (sub == "purge_fraction") { c.purge_fraction = parse_config_real(key, val); return true; }
  if (sub == "timeseries_file") { c.timeseries_file = val; return true; }
  if (sub == "strain_timeseries_file") { c.strain_timeseries_file = val; return true; }
  if (sub == "stool_window_s") { c.stool_window_s = parse_nonneg_config_real(key, val); return true; }
  if (sub == "summary_interval_steps") { c.summary_interval_steps = parse_positive_config_int(key, val); return true; }
  if (sub == "provenance_file") { c.provenance_file = val; return true; }
  if (sub == "checkpoint_file") { c.checkpoint_file = val; return true; }
  if (sub == "checkpoint_interval_steps") { c.checkpoint_interval_steps = parse_config_int(key, val); return true; }
  if (sub == "checkpoint_final") { c.checkpoint_final = parse_bool_config(val); return true; }
  return apply_layer3_option_b_key(c, key, sub, val);
}

bool apply_memory_key(SimulationConfig& cfg, std::string_view key,
                      const std::string& val) {
  if (key == "memory.max_host_chemical_gb") {
    const Real max_gb = parse_config_real(key, val);
    if (!std::isfinite(max_gb) || max_gb < 0.0) {
      throw ConfigError(
          "memory.max_host_chemical_gb must be finite and non-negative");
    }
    cfg.memory.max_host_chemical_gb = max_gb;
    return true;
  }
  if (key == "memory.replicated_oom_policy") {
    if (val != "error" && val != "auto_slab" && val != "warn") {
      throw ConfigError(
          "invalid memory.replicated_oom_policy: expected 'error', "
          "'auto_slab', or 'warn', got '" + val + "'");
    }
    cfg.memory.replicated_oom_policy = val;
    return true;
  }
  return false;
}

bool apply_space_retention_key(SimulationConfig& cfg, std::string_view key,
                               const std::string& val) {
  if (key == "mucosal_retention.enabled") {
    cfg.mucosal_retention.enabled = parse_bool_config(val);
    cfg.mucosal_retention.key_present = true;
    return true;
  }
  if (key == "mucosal_retention.inward_velocity_m_per_s") {
    cfg.mucosal_retention.inward_velocity_m_per_s = parse_config_real(key, val);
    cfg.mucosal_retention.key_present = true;
    return true;
  }
  if (key == "mucosal_retention.depth_m") {
    cfg.mucosal_retention.depth_m = parse_config_real(key, val);
    cfg.mucosal_retention.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.enabled") {
    cfg.space_limited_growth.enabled = parse_bool_config(val);
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.probe_radius_m") {
    cfg.space_limited_growth.probe_radius_m = parse_config_real(key, val);
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.mode") {
    cfg.space_limited_growth.mode = val;
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.arrest_volume_fraction") {
    cfg.space_limited_growth.arrest_volume_fraction = parse_config_real(key, val);
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.arrest_areal_fraction") {
    cfg.space_limited_growth.arrest_areal_fraction = parse_config_real(key, val);
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "space_limited_growth.slab_height_m") {
    cfg.space_limited_growth.slab_height_m = parse_config_real(key, val);
    cfg.space_limited_growth.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.enabled") {
    cfg.mucosal_adhesion.enabled = parse_bool_config(val);
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.site_density_per_m3") {
    cfg.mucosal_adhesion.site_density_per_m3 = parse_config_real(key, val);
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.k_on_per_s") {
    cfg.mucosal_adhesion.k_on_per_s = parse_config_real(key, val);
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.k_off_per_s") {
    cfg.mucosal_adhesion.k_off_per_s = parse_config_real(key, val);
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.binding_zone_mode") {
    cfg.mucosal_adhesion.binding_zone_mode = val;
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  if (key == "mucosal_adhesion.binding_zone_depth_m") {
    cfg.mucosal_adhesion.binding_zone_depth_m = parse_config_real(key, val);
    cfg.mucosal_adhesion.key_present = true;
    return true;
  }
  return false;
}

bool apply_mucus_dualzone_key(SimulationConfig& cfg, std::string_view key,
                              const std::string& val) {
  if (key == "mucus_dualzone.enabled") {
    cfg.mucus_dualzone.enabled = parse_bool_config(val);
    return true;
  }
  if (key == "mucus_dualzone.inner_thickness_m") {
    const Real thickness = parse_config_real(key, val);
    if (!std::isfinite(thickness) || thickness < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.inner_thickness_m' must be finite and "
          "non-negative");
    }
    cfg.mucus_dualzone.inner_thickness_m = thickness;
    return true;
  }
  if (key == "mucus_dualzone.inner_penetration") {
    const Real penetration = parse_config_real(key, val);
    if (!std::isfinite(penetration) || penetration < 0.0 || penetration > 1.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.inner_penetration' must be finite and "
          "in [0, 1]");
    }
    cfg.mucus_dualzone.inner_penetration = penetration;
    return true;
  }
  if (key == "mucus_dualzone.outer_radial_turnover_per_s") {
    const Real turnover = parse_config_real(key, val);
    if (!std::isfinite(turnover) || turnover < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.outer_radial_turnover_per_s' must be "
          "finite and non-negative");
    }
    cfg.mucus_dualzone.outer_radial_turnover_per_s = turnover;
    return true;
  }
  if (key == "mucus_dualzone.lumen_top_carbon_robin") {
    cfg.mucus_dualzone.lumen_top_carbon_robin = parse_bool_config(val);
    return true;
  }
  if (key == "mucus_dualzone.lumen_top_carbon_conc_mol_m3") {
    const Real conc = parse_config_real(key, val);
    if (!std::isfinite(conc) || conc < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.lumen_top_carbon_conc_mol_m3' must be "
          "finite and non-negative");
    }
    cfg.mucus_dualzone.lumen_top_carbon_conc_mol_m3 = conc;
    return true;
  }
  if (key == "mucus_dualzone.lumen_top_carbon_transfer_m_per_s") {
    const Real transfer = parse_config_real(key, val);
    if (!std::isfinite(transfer) || transfer < 0.0) {
      throw ConfigError(
          "config key 'mucus_dualzone.lumen_top_carbon_transfer_m_per_s' must "
          "be finite and non-negative");
    }
    cfg.mucus_dualzone.lumen_top_carbon_transfer_m_per_s = transfer;
    return true;
  }
  return false;
}

constexpr std::array<FlatKeyHandler, 37> k_flat_key_handlers = {
  apply_time_key,
  apply_domain_key,
  apply_chemistry_key,
  apply_advection_key,
  apply_qssa_key,
  apply_vbf_key,
  apply_chemical_key,
  apply_bacteriocin_key,
  apply_plasmid_override_key,
  apply_metabolism_key,
  apply_receptor_key,
  apply_conjugation_key,
  apply_mutation_key,
  apply_mechanics_key,
  apply_io_key,
  apply_hdf5_key,
  apply_dt_key,
  apply_immigration_key,
  apply_initial_population_key,
  apply_closure_key,
  apply_memory_key,
  apply_misc_key,
  apply_oxygen_key,
  apply_acetate_dyn_key,
  apply_mucin_key,
  apply_protease_key,
  apply_siderophore_key,
  apply_ferrichrome_key,
  apply_fur_key,
  apply_cdi_key,
  apply_motility_key,
  apply_quorum_sensing_key,
  apply_prophage_key,
  apply_mucus_dualzone_key,
  apply_space_retention_key,
  apply_layer2_key,
  apply_layer3_key,
};

bool parse_legacy_key_value(const std::string& line,
                            std::string& key_out,
                            std::string& val_out) {
  std::string trimmed = trim_config(line);
  if (trimmed.empty() || trimmed[0] == '#' || trimmed[0] == '/' ||
      trimmed[0] == '{' || trimmed[0] == '}') {
    return false;
  }

  auto colon = trimmed.find(':');
  if (colon == std::string::npos) return false;

  std::string key = trim_config(std::string_view(trimmed).substr(0, colon));
  std::string val = trim_config(std::string_view(trimmed).substr(colon + 1));
  if (key.empty() || key.front() == '_') return false;

  if (key.size() >= 2 && key.front() == '"' && key.back() == '"') {
    key = key.substr(1, key.size() - 2);
    if (!key.empty() && key.front() == '_') return false;
  }

  if (!val.empty() && val.back() == ',') val.pop_back();
  val = trim_config(val);
  if (val.size() >= 2 && val.front() == '"' && val.back() == '"') {
    val = val.substr(1, val.size() - 2);
  }

  key_out = std::move(key);
  val_out = std::move(val);
  return true;
}

void parse_legacy_flat_keys(const std::string& content, SimulationConfig& cfg) {
  std::istringstream lines(content);
  std::string line;
  std::vector<std::pair<std::string, std::string>> entries;
  while (std::getline(lines, line)) {
    std::string key;
    std::string val;
    if (!parse_legacy_key_value(line, key, val)) continue;
    entries.emplace_back(std::move(key), std::move(val));
  }
  // Apply layer3.host_preset before explicit layer3.* overrides so flat files
  // match JSON key-order invariance (config_json.cpp).
  for (const auto& [key, val] : entries) {
    if (key == "layer3.host_preset") {
      if (!InputParser::apply_flat_key(cfg, key, val)) {
        warn_unknown_config_key(key);
      }
    }
  }
  for (const auto& [key, val] : entries) {
    if (key == "layer3.host_preset") continue;
    if (!InputParser::apply_flat_key(cfg, key, val)) {
      warn_unknown_config_key(key);
    }
  }
}

}  // namespace

void InputParser::handle_unknown_config_key(std::string_view key) {
  if (strict_config_enabled()) {
    throw ConfigError("unknown config key '" + std::string(key) + "'");
  }
  std::cerr << "Warning: unknown config key '" << key << "' ignored\n";
}

bool InputParser::apply_flat_key(SimulationConfig& cfg,
                                 std::string_view key,
                                 const std::string& val) {
  for (FlatKeyHandler handler : k_flat_key_handlers) {
    if (handler(cfg, key, val)) return true;
  }
  return false;
}

SimulationConfig InputParser::parse(const std::string& filename) {
  SimulationConfig cfg = default_config();

  std::string config_path;
  try {
    config_path = validate_input_file_path(filename);
  } catch (const IOError& ex) {
    throw IOError("cannot open config file '" + filename + "': " + ex.what());
  }

  std::ifstream ifs(config_path);
  if (!ifs.is_open()) {
    throw IOError("cannot open config file '" + config_path + "'");
  }

  std::ostringstream content_stream;
  content_stream << ifs.rdbuf();
  const std::string content = content_stream.str();

  if (ConfigJson::parse_document(cfg, content)) {
    finalize_config(cfg);
    return cfg;
  }

  parse_legacy_flat_keys(content, cfg);

  if (auto strains = ConfigJson::parse_initial_strains(content); strains.found) {
    cfg.initial_strains = std::move(strains.strains);
  }

  if (auto fixes = ConfigJson::parse_enabled_fixes(content); fixes.found) {
    cfg.enabled_fixes = std::move(fixes.names);
  }

  finalize_config(cfg);
  return cfg;
}

std::string InputParser::trim(std::string_view s) {
  return trim_config(s);
}

Real InputParser::parse_real(const std::string& key, const std::string& val) {
  return parse_config_real(key, val);
}

Int InputParser::parse_int(const std::string& key, const std::string& val) {
  return parse_config_int(key, val);
}

}  // namespace gutibm
