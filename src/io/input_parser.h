/* -----------------------------------------------------------------------
   GutIBM – JSON configuration parser
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_INPUT_PARSER_H
#define GUTIBM_INPUT_PARSER_H

#include "types.h"
#include "domain.h"
#include "advection.h"
#include "vbf.h"
#include "chemical_field.h"
#include "chem_environment_config.h"
#include "fur_config.h"
#include "cdi_config.h"
#include "motility_config.h"
#include "quorum_sensing_config.h"
#include "qssa_solver.h"
#include "fix_metabolism.h"
#include "fix_receptor.h"
#include "fix_bacteriocin.h"
#include "fix_prophage.h"
#include "fix_conjugation.h"
#include "fix_mutation.h"
#include "fix_mechanics.h"
#include "hdf5_writer.h"
#include "layer2_config.h"
#include "layer3_config.h"

#include <functional>
#include "hdf5_reader.h"
#include "gpu_config.h"
#include "immigration_config.h"

#include <array>
#include <string>
#include <string_view>
#include <map>
#include <optional>
#include <unordered_map>
#include <vector>
#include <fstream>
#include <sstream>

namespace gutibm {

struct TimeControlConfig {
  Real total_time = 86400.0;
  Real bio_dt = 60.0;
  Real output_interval = 3600.0;
};

struct AdaptiveTimestepConfig {
  bool enabled = false;
  Real min = 1.0;
  Real max = 300.0;
  Real safety = 0.8;
  Real growth_limit = 0.1;
};

struct ChemicalEnvironmentConfig {
  OxygenConfig oxygen;
  AcetateConfig acetate;
  MucinConfig mucin;
  ProteaseConfig protease;
  SiderophoreConfig siderophore;
  FerrichromeConfig ferrichrome;
};

struct CellBiologyConfig {
  FurConfig fur;
  CdiConfig cdi;
  MotilityConfig motility;
};

struct InitialPopulationConfig {
  std::string placement = "legacy";
  Real z_min = 0.0;
  Real z_max = 1.0e-6;
  Real anatomic_exclusion_floor = 20.0e-6;
  Real anatomic_exponential_scale = 40.0e-6;
  Real anatomic_outer_extent = 150.0e-6;
  // Optional asynchronous steady-state founder mass/radius initialization:
  // p(m) = 2 m0 / m^2 on [m0, 2 m0), mean = 2 ln(2) m0.
  bool async_cell_cycle = false;
};

struct FixPluginsConfig {
  MetabolismConfig metabolism;
  ReceptorConfig receptor;
  BacteriocinConfig bacteriocin;
  ConjugationConfig conjugation;
  MutationConfig mutation;
  MechanicsConfig mechanics;
};

struct ClosureConfig {
  bool enforce_delivery_realization = true;
  Int zero_realization_grace_steps = 5;
  bool enforce_reaction_clip = false;
  Real reaction_clip_tolerance_fraction = 0.0;
  Real all_species_clip_to_flux_max = 1.0e-4;
};

struct MemoryConfig {
  // Maximum host memory budget (GiB) allowed for node-total ChemicalField
  // allocations. 0.0 uses 90% of available host RAM from /proc/meminfo.
  Real max_host_chemical_gb = 0.0;
  // Action when replicated ChemicalField exceeds the host budget:
  // "error" (fail fast before allocation), "auto_slab" (switch to slab when
  // active features support slab mode), or "warn" (log diagnostic and proceed).
  std::string replicated_oom_policy = "error";
};

struct SimulationConfig {
  TimeControlConfig time;
  AdaptiveTimestepConfig adaptive_dt;
  ClosureConfig closure;
  MemoryConfig memory;

  DomainConfig domain;
  // Chemistry layout selector; stage 2a retains global storage in both modes.
  std::string chemistry_decomposition = "replicated";
  // Scientific chemistry model variant; full retains the historical species set.
  std::string species_subset = "full";
  AdvectionConfig advection;
  VBFConfig vbf;
  Real carbon_boundary_conc = 5.0e-3;
  Real carbon_z_amplitude = 0.0;
  std::optional<Real> carbon_initial_conc;
  bool carbon_bulk_chemostat_mode = false;
  // Multiscale Redesign Track D (PR-D3): opt-in secondary private carbon
  // substrate (e.g. sorbitol for Bakkeren et al. 2025 COL-01 Part B)
  // sharing locked metabolism.yield_carbon. Disabled by default.
  struct Carbon2Config {
    bool enabled = false;
    Real boundary_conc = 0.0;                  // mol/m^3 (mM)
    std::optional<Real> initial_conc;          // defaults to boundary_conc
    Real Km = 5.0e-3;                          // mol/m^3 (mM)
    Real diffusivity = 5.0e-10;                // m^2/s
    std::string epithelial_boundary = "dirichlet";
    Real epithelial_transfer_coeff = 0.0;      // Robin k (m/s)
    Real epithelial_flux = 0.0;                // fixed flux J (mol/m^2/s)
  };
  Carbon2Config carbon2;
  Real iron_initial_conc = 1.0e-4;
  Real iron_boundary_conc = 1.0e-4;
  Real b12_initial_conc = 1.0e-3;
  // Optional well-mixed culture dilution rate (1/s). Zero retains the
  // closed-batch/mucus default; positive values are chemostat-style assays.
  Real culture_dilution_rate = 0.0;
  // Optional global spatial position mixing once per biological step (COL-06,
  // Kerr et al. 2002 mixed-plate / mixed-flask control). Defaults to false.
  bool culture_mix_positions_each_step = false;
  std::string carbon_epithelial_boundary = "dirichlet";
  Real carbon_epithelial_transfer_coeff = 0.0;
  Real carbon_epithelial_flux = 0.0;
  std::string oxygen_epithelial_boundary = "dirichlet";
  Real oxygen_epithelial_transfer_coeff = 0.0;
  Real oxygen_epithelial_flux = 0.0;
  bool oxygen_z_gradient_enabled = true;
  std::vector<ChemicalSpec> chemicals;
  QSSAConfig qssa;
  FixPluginsConfig fixes;
  HDF5Config hdf5;

  struct CheckpointConfig {
    std::string file;
    std::string step;
  };
  CheckpointConfig checkpoint;

  // Closed midstream restart artifacts (separate from live hdf5 analysis trail).
  // When enabled, Simulation writes restart/step_NNNNNN.h5 every interval_steps.
  struct RestartConfig {
    bool enabled = false;
    std::string directory = "restart";
    Int interval_steps = 0;  // 0 = disabled even if enabled=true
  };
  RestartConfig restart;

  struct InitialStrain {
    Int type = 0;
    Int count = 0;
    Real mu_max = 5.0e-4;
    std::vector<std::string> plasmids;
    bool conjugative = false;
    uint16_t cdi_type = 0;
    uint16_t cdi_immunity = 0;
    std::map<std::string, Real, std::less<>> receptor_expression;
    std::optional<Real> lysogen_prevalence;
    std::optional<Real> active_inducible_fraction;
    Real growth_rate_multiplier = 1.0;
    Real can_utilize_carbon2 = 0.0;
    // Stage 1 Track C (PR-C1 / C1-02): optional open-genotype & colicin traits.
    std::string name;
    std::string phylogroup = "A";
    Int guild_id = 0;
    std::array<Real, 3> regional_mu_bias{0.0, 0.0, 0.0};
    std::array<Real, 3> regional_attach_bias{1.0, 1.0, 1.0};
    std::string phenotype;
    std::string target_receptor;
    bool is_immune = false;
    Real toxin_affinity = 1.0;
    std::optional<Real> plasmid_cost;
    std::optional<Real> resistance_cost;
    std::optional<bool> sos_lysis_enabled;
    bool is_lysogen = false;
  };
  struct PlasmidOverride {
    std::optional<Real> retardation;
    std::optional<Real> diff_coeff;
    std::optional<Real> burst_size;
    std::optional<Real> protease_half_life;
    std::optional<ReleaseMode> release_mode;
  };
  std::map<std::string, PlasmidOverride, std::less<>> plasmid_overrides;
  std::vector<InitialStrain> initial_strains;
  InitialPopulationConfig initial_population;
  std::vector<std::string> enabled_fixes;
  // Exact Fix names skipped by FixRegistry; audit labels belong below.
  std::vector<std::string> disabled_fixes;
  std::vector<std::string> disabled_mechanisms;
  uint64_t seed = 42;
  GpuConfig gpu;
  ChemicalEnvironmentConfig chem_env;
  CellBiologyConfig cell_bio;
  QuorumSensingConfig quorum_sensing;
  ProphageConfig prophage;
  ImmigrationConfig immigration;
  bool profile_steps = false;

  // Spec 5 §4 — Dysbiosis safety net. When > 0, the run halts after a
  // persistent, increasing, non-decelerating density excursion above this
  // threshold. See docs/OPERATING_ENVELOPE.md. 0 disables the check.
  Real dysbiosis_threshold = 1.0e8;   // cells/mL, 0 = disabled
  Real dysbiosis_sampling_interval = 300.0;  // simulated seconds
  Int dysbiosis_sample_count = 7;            // 30-minute trajectory window

  // Multiscale Redesign Track A (PR-A1): opt-in 150 um dual-zone mucus steric
  // barrier (inner dense Muc2 layer + outer loose mucus) and optional luminal
  // top-carbon Robin boundary at z = L_z. Disabled by default for zero
  // regression on Track D anoxic and legacy 60 um runs.
  struct MucusDualZoneConfig {
    bool enabled = false;
    Real inner_thickness_m = 100.0e-6;            // z_barrier (m)
    Real inner_penetration = 0.05;                // alpha_in in [0, 1]
    Real outer_radial_turnover_per_s = 0.0;       // washout rate for z >= z_barrier (1/s)
    bool lumen_top_carbon_robin = false;          // Robin carbon BC at z = L_z
    Real lumen_top_carbon_conc_mol_m3 = 1.0e-2;   // luminal carbon reservoir (mol/m^3)
    Real lumen_top_carbon_transfer_m_per_s = 2.0e-6;  // luminal carbon k (m/s)
  };
  MucusDualZoneConfig mucus_dualzone;

  // PR #636 minimal PatchTableV2 remediation mechanisms. Both are strictly
  // opt-in Layer-1 physics and ship disabled; neither consumes RNG.
  struct MucosalRetentionConfig {
    bool enabled = false;
    Real inward_velocity_m_per_s = 0.0;
    Real depth_m = 0.0;
    bool key_present = false;
  };
  MucosalRetentionConfig mucosal_retention;

  struct MucosalAdhesionConfig {
    bool enabled = false;
    Real site_density_per_m3 = 0.0;
    Real k_on_per_s = 0.0;
    Real k_off_per_s = 0.0;
    std::string binding_zone_mode = "inner_mucus";
    Real binding_zone_depth_m = 0.0;
    Real resolved_binding_zone_depth_m = 0.0;
    bool key_present = false;
  };
  MucosalAdhesionConfig mucosal_adhesion;

  struct SpaceLimitedGrowthConfig {
    bool enabled = false;
    std::string mode;
    Real probe_radius_m = 0.0;
    Real arrest_volume_fraction = 0.0;
    Real arrest_areal_fraction = 0.0;
    Real slab_height_m = 0.0;
    bool key_present = false;

    [[nodiscard]] bool use_projected_2d() const {
      return mode == "projected_2d"
          || (mode.empty() && arrest_areal_fraction > 0.0
              && arrest_volume_fraction <= 0.0);
    }
  };
  SpaceLimitedGrowthConfig space_limited_growth;

  // Spec 13 Phase 1 — Layer-2 mucus segment. Disabled by default; when
  // enabled, main() runs MucusSegment instead of Simulation.
  Layer2Config layer2;
  Layer3Config layer3;
};

class InputParser {
 public:
  // Parse a simple JSON-like config file
  static SimulationConfig parse(const std::string& filename);

  // Create default config with standard gut parameters
  static SimulationConfig default_config();

  // Register optional chemical species and apply feature-flag side effects
  static void finalize_config(SimulationConfig& cfg);

  // Apply a single flat config key (used by JSON and legacy line parsers).
  // Returns true if the key was recognized and applied, false otherwise.
  static bool apply_flat_key(SimulationConfig& cfg,
                             std::string_view key,
                             const std::string& val);

  // Apply the configured strictness policy to an unrecognized key.
  static void handle_unknown_config_key(std::string_view key);

 private:
  static std::string trim(std::string_view s);
  static Real parse_real(const std::string& key, const std::string& val);
  static Int parse_int(const std::string& key, const std::string& val);
};

}  // namespace gutibm

#endif  // GUTIBM_INPUT_PARSER_H
