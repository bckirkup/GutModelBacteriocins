/* -----------------------------------------------------------------------
   GutIBM – Simulation engine implementation
   ----------------------------------------------------------------------- */

#include "simulation.h"
#include "mechanics_participation.h"
#include "stop_signal.h"
#include "species_names.h"
#include "agent_transfer.h"
#include "fix_registry.h"
#include "fix_motility.h"
#include "founder_genotype.h"
#include "plasmid.h"
#include "dispatch.h"
#include "chemistry_pipeline.h"
#include "gpu_profile.h"
#include "neumann_image_series.h"
#ifdef GUTIBM_CUDA
#include "device.h"
#include "gpu_kernels.h"
#include "device_memory.h"
#include <cuda_runtime.h>
#endif

#include <format>
#include <iostream>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <numeric>
#include <optional>
#include <ranges>
#include <iomanip>
#include <set>
#include <sstream>
#include "error.h"
#include <utility>
#ifdef GUTIBM_OPENMP
#include <omp.h>
#endif

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

namespace gutibm {

namespace {

constexpr uint64_t kImmigrationSeedMix = 0x9e3779b97f4a7c15ULL;
constexpr uint64_t kMixPositionsSeedMix = 0xd1b54a32d192ed03ULL;
constexpr uint64_t kMixPositionsRankMix = 0x9e3779b97f4a7c15ULL;
constexpr uint64_t kMixPositionsStepMix = 0xbf58476d1ce4e5b9ULL;

uint64_t mix_positions_seed(uint64_t seed, Int rank, Int step) {
  uint64_t mixed = seed ^ kMixPositionsSeedMix;
  mixed ^= (static_cast<uint64_t>(rank) + 1ULL) * kMixPositionsRankMix;
  mixed ^= (static_cast<uint64_t>(step) + 1ULL) * kMixPositionsStepMix;
  return mixed;
}

constexpr uint64_t kMucosalAdhesionSalt = 0x51a7d3c9e2b4f601ULL;

Real mucosal_adhesion_uniform(uint64_t seed, Int step, TagID tag) {
  uint64_t z = seed ^ kMucosalAdhesionSalt;
  z += (static_cast<uint64_t>(step) + 1ULL) * 0x9e3779b97f4a7c15ULL;
  z ^= static_cast<uint64_t>(tag) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  z = z ^ (z >> 31);
  return static_cast<Real>(z >> 11) * 0x1.0p-53;
}

void reject_unsupported_slab_surfaces(
    const SimulationConfig& cfg, const Domain& domain) {
  if (cfg.chemistry_decomposition != "slab") return;
  (void)domain;
}

void reject_unsupported_delivery_configuration(const SimulationConfig& cfg) {
  if (cfg.chemistry_decomposition != "slab"
      || cfg.fixes.metabolism.delivery_far_field_radius <= 0.0) {
    return;
  }
  throw ConfigError(
      std::format(
          "metabolism.delivery_far_field_radius={:f}"
          " is unsupported for regularized delivery deposition in slab "
          "chemistry; slab configurations must set "
          "metabolism.delivery_far_field_radius = 0.0 to opt into the "
          "grid-dependent single-voxel delivery model",
          cfg.fixes.metabolism.delivery_far_field_radius));
}

void enforce_chemical_memory_guard(SimulationConfig& cfg, Domain& domain) {
  const Int nprocs = std::max<Int>(1, domain.nprocs());
  Int ranks_per_node = ChemicalField::query_ranks_per_node(nprocs);
  std::optional<uint64_t> available_bytes =
      ChemicalField::query_available_host_memory_bytes();
#ifdef GUTIBM_MPI
  int mpi_initialized = 0;
  int mpi_finalized = 0;
  MPI_Initialized(&mpi_initialized);
  MPI_Finalized(&mpi_finalized);
  if (mpi_initialized && !mpi_finalized && nprocs > 1) {
    Int max_ranks_per_node = ranks_per_node;
    MPI_Allreduce(&ranks_per_node, &max_ranks_per_node, 1, MPI_INT,
                  MPI_MAX, MPI_COMM_WORLD);
    ranks_per_node = std::max<Int>(1, max_ranks_per_node);

    int has_avail = available_bytes.has_value() ? 1 : 0;
    int all_have_avail = 0;
    MPI_Allreduce(&has_avail, &all_have_avail, 1, MPI_INT,
                  MPI_MIN, MPI_COMM_WORLD);
    if (all_have_avail != 0) {
      auto local_avail =
          static_cast<unsigned long long>(*available_bytes);
      unsigned long long min_avail = local_avail;
      MPI_Allreduce(&local_avail, &min_avail, 1, MPI_UNSIGNED_LONG_LONG,
                    MPI_MIN, MPI_COMM_WORLD);
      available_bytes = static_cast<uint64_t>(min_avail);
    } else {
      available_bytes = std::nullopt;
    }
  }
#endif

  const Int required_halo = std::max<Int>(
      1, static_cast<Int>(std::ceil(domain.ghost_width() / domain.dx_x())));
  const Int effective_slab_halo =
      std::max(cfg.domain.grid_halo_width, required_halo);
  const Int min_local_nx = domain.nx() / nprocs;
  const bool delivery_any = std::ranges::any_of(
      cfg.chemicals, [](const ChemicalSpec& spec) {
        return spec.delivery_enabled;
      });
  const bool slab_feature_eligible =
      (cfg.fixes.metabolism.uptake_limit_mode != UptakeLimitMode::Delivery
       || cfg.fixes.metabolism.delivery_far_field_radius <= 0.0)
      && (min_local_nx >= effective_slab_halo);

  ChemicalFieldMemoryGuardInput input;
  input.nx = domain.nx();
  input.ny = domain.ny();
  input.nz = domain.nz();
  input.num_species = static_cast<Int>(cfg.chemicals.size());
  input.nprocs = nprocs;
  input.ranks_per_node = ranks_per_node;
  input.slab_mode = (cfg.chemistry_decomposition == "slab");
  input.delivery_any = delivery_any;
  input.halo_width = domain.grid_halo_width();
  input.required_slab_halo_width = effective_slab_halo;
  input.slab_feature_eligible = slab_feature_eligible;
  input.max_host_chemical_gb = cfg.memory.max_host_chemical_gb;
  input.replicated_oom_policy = cfg.memory.replicated_oom_policy;
  input.available_host_memory_bytes = available_bytes;

  const ChemicalFieldMemoryGuardDecision decision =
      ChemicalField::evaluate_memory_guard(input);

  if (domain.rank() == 0
      && (decision.emit_replicated_diagnostic
          || (decision.exceeds_budget && !decision.should_throw))
      && !decision.diagnostic_message.empty()) {
    std::cerr << decision.diagnostic_message << "\n";
  }

  if (decision.switch_to_slab) {
    cfg.chemistry_decomposition = "slab";
    if (cfg.fixes.metabolism.uptake_limit_mode != UptakeLimitMode::Delivery) {
      cfg.fixes.metabolism.delivery_far_field_radius = 0.0;
    }
    if (cfg.domain.grid_halo_width < effective_slab_halo) {
      cfg.domain.grid_halo_width = effective_slab_halo;
      domain.init(cfg.domain);
    }
    return;
  }

  if (decision.should_throw) {
    throw MemoryLimitError(decision.diagnostic_message);
  }
}

Real global_density_cells_per_mL(const Domain& domain, Int global_agents) {
  const Vec3 size = domain.size();
  const Real volume_m3 = size[0] * size[1] * size[2];
  constexpr Real kMillilitersPerCubicMeter = 1.0e6;
  const Real volume_mL = volume_m3 * kMillilitersPerCubicMeter;
  return volume_mL > 0.0 ? static_cast<Real>(global_agents) / volume_mL : 0.0;
}

std::optional<RuntimeDriftEnvelopeBasis> runtime_basis_for_plasmid(
    const SimulationConfig& cfg, const std::string& plasmid_name) {
  const PlasmidEntry* entry = PlasmidLibrary::find(plasmid_name);
  if (entry == nullptr) return std::nullopt;
  const BICluster cluster = configured_plasmid_cluster(cfg, *entry);
  const Real d_eff = cluster.diff_coeff / cluster.retardation;
  if (!(d_eff > 0.0)) return std::nullopt;
  return RuntimeDriftEnvelopeBasis{entry->name, d_eff};
}

std::optional<RuntimeDriftEnvelopeBasis> configured_runtime_drift_basis(
    const SimulationConfig& cfg) {
  std::optional<RuntimeDriftEnvelopeBasis> result;
  for (const auto& strain : cfg.initial_strains) {
    for (const auto& plasmid_name : strain.plasmids) {
      const auto basis = runtime_basis_for_plasmid(cfg, plasmid_name);
      if (!basis.has_value()) continue;
      if (!result.has_value() || basis->d_eff < result->d_eff) {
        result = basis;
      }
    }
  }
  return result;
}

void tag_crypt_resident(Agent& agent, const AdvectionField& advection) {
  if (advection.in_crypt_zone(agent.x[2])) {
    agent.flags.in_crypt = true;
  }
}

// Prefer strain mu_max from config when older checkpoints omit /mu_max.
// Never substitute mu_realized — that permanently caps growth after a stressed
// snapshot and triggers a one-step combinatorial washout wipe on resume.
Real fallback_mu_max(const SimulationConfig& cfg, Int type) {
  for (const auto& strain : cfg.initial_strains) {
    if (strain.type == type && strain.mu_max > 0.0) {
      return strain.growth_rate_multiplier == 1.0
          ? strain.mu_max
          : strain.mu_max * strain.growth_rate_multiplier;
    }
  }
  return 5.0e-4;
}

Real fallback_can_utilize_carbon2(const SimulationConfig& cfg, Int type) {
  for (const auto& strain : cfg.initial_strains) {
    if (strain.type == type) {
      return std::clamp(strain.can_utilize_carbon2, 0.0, 1.0);
    }
  }
  return 0.0;
}

std::vector<size_t> build_bi_offsets(const std::vector<Int>& num_bi_loci) {
  const size_t n = num_bi_loci.size();
  std::vector<size_t> offsets(n + 1, 0);
  for (size_t i = 0; i < n; ++i) {
    offsets[i + 1] = offsets[i] + static_cast<size_t>(num_bi_loci[i]);
  }
  return offsets;
}

void validate_checkpoint_genome(const HDF5CheckpointSnapshot& snap,
                              const std::vector<size_t>& bi_offsets) {
  if (!snap.genome.present) return;
  const size_t expected_bi = bi_offsets.back();
  if (snap.genome.bi_toxin_id.size() != expected_bi) {
    throw SimulationError("checkpoint BI locus count mismatch in genome group");
  }
}

void validate_lumped_toxin_species(const SimulationConfig& cfg,
                                   const ChemicalField& chem) {
  if (cfg.qssa.toxin_lumping != "lumped") return;
  if (chem.find(species::BACTERIOCIN_LUMPED) < 0) {
    throw ConfigError(
        "toxin_lumping=lumped requires the bacteriocin_lumped species");
  }
}

bool fix_enabled(const SimulationConfig& cfg, std::string_view name) {
  if (std::ranges::find(cfg.disabled_fixes, name) != cfg.disabled_fixes.end()) {
    return false;
  }
  return cfg.enabled_fixes.empty()
      || std::ranges::find(cfg.enabled_fixes, name) != cfg.enabled_fixes.end();
}

void require_species(const ChemicalField& chem,
                     std::string_view mechanism,
                     const char* name,
                     std::string_view enabling_key) {
  if (chem.find(name) >= 0) return;
  throw ConfigError(
      "mechanism '" + std::string(mechanism) + "' requires species '" + name
      + "'; enable " + std::string(enabling_key)
      + " or repair chemistry.species_subset");
}

void validate_required_species(const SimulationConfig& cfg,
                               const ChemicalField& chem) {
  using enum ReceptorType;
  if (fix_enabled(cfg, "metabolism")) {
    require_species(chem, "fix_metabolism", species::CARBON,
                    "fixes.metabolism");
    if (cfg.fixes.metabolism.iron_uptake_enabled) {
      require_species(chem, "fix_metabolism", species::IRON,
                      "fixes.metabolism.iron_uptake_enabled");
    }
    if (cfg.fixes.metabolism.b12_uptake_enabled
        && cfg.fixes.metabolism.b12_growth_essential) {
      require_species(chem, "fix_metabolism", species::B12,
                      "fixes.metabolism.b12_uptake_enabled");
    }
    if (cfg.chem_env.oxygen.enabled) {
      require_species(chem, "fix_metabolism", species::OXYGEN,
                      "oxygen.enabled");
    }
    if (cfg.chem_env.acetate.enabled) {
      require_species(chem, "fix_metabolism", species::ACETATE,
                      "acetate.enabled");
    }
    if (cfg.fixes.metabolism.eut_enabled) {
      require_species(chem, "fix_metabolism", species::ETHANOLAMINE,
                      "fixes.metabolism.eut_enabled");
    }
    if (cfg.chem_env.siderophore.enabled) {
      require_species(chem, "fix_metabolism", species::SIDEROPHORE,
                      "siderophore.enabled");
      require_species(chem, "fix_metabolism",
                      species::FERRIC_ENTEROBACTIN, "siderophore.enabled");
      require_species(chem, "fix_metabolism", species::IRON,
                      "siderophore.enabled");
    }
  }

  if (fix_enabled(cfg, "receptor")) {
    require_species(chem, "fix_receptor", species::B12, "fixes.receptor");
    require_species(chem, "fix_receptor",
                    species::FERRIC_ENTEROBACTIN, "fixes.receptor");
    if (cfg.chem_env.ferrichrome.enabled) {
      require_species(chem, "fix_receptor", species::FERRICHROME,
                      "ferrichrome.enabled");
    }
    for (ReceptorType target : {BtuB, FepA, CirA, FhuA}) {
      require_species(chem, "fix_receptor",
                      species::bacteriocin_species_for(
                          target, cfg.qssa.toxin_lumping == "lumped"),
                      "fixes.receptor");
    }
  }

  if (fix_enabled(cfg, "bacteriocin")) {
    for (ReceptorType target : {BtuB, FepA, CirA, FhuA}) {
      require_species(chem, "fix_bacteriocin",
                      species::bacteriocin_species_for(
                          target, cfg.qssa.toxin_lumping == "lumped"),
                      "fixes.bacteriocin");
    }
  }

  if (fix_enabled(cfg, "motility") && cfg.cell_bio.motility.enabled) {
    require_species(chem, "fix_motility", species::CARBON,
                    "motility.enabled");
    if (cfg.chem_env.oxygen.enabled
        && cfg.cell_bio.motility.aerotaxis_enabled) {
      require_species(chem, "fix_motility", species::OXYGEN,
                      "oxygen.enabled + motility.aerotaxis_enabled");
    }
    if (cfg.cell_bio.motility.mucin_drag_enabled) {
      require_species(chem, "fix_motility", species::MUCIN,
                      "mucin.enabled + motility.mucin_drag_enabled");
    }
    if (cfg.quorum_sensing.enabled
        && cfg.quorum_sensing.ai2_chemotaxis_enabled) {
      require_species(chem, "fix_motility", species::AI2,
                      "quorum_sensing.ai2_chemotaxis_enabled");
    }
  }

  if (fix_enabled(cfg, "quorum_sensing") && cfg.quorum_sensing.enabled) {
    require_species(chem, "fix_quorum_sensing", species::AI2,
                    "quorum_sensing.enabled");
  }

  if (fix_enabled(cfg, "prophage") && cfg.prophage.enabled) {
    require_species(chem, "fix_prophage", species::VIRION,
                    "prophage.enabled");
  }

  if (const bool vbf_carbon_enabled =
          cfg.vbf.mucin_liberation > 0.0
          || cfg.vbf.carbon_sink_vmax > 0.0
          || cfg.vbf.use_dynamic_mucin;
      vbf_carbon_enabled) {
    require_species(chem, "VBF", species::CARBON,
                    "vbf.mucin_liberation or vbf.carbon_sink_vmax");
  }
  if (cfg.vbf.nutrient_sink > 0.0) {
    require_species(chem, "VBF", species::IRON, "vbf.nutrient_sink");
  }
  if (cfg.chem_env.oxygen.enabled && cfg.chem_env.oxygen.vbf_sink > 0.0) {
    require_species(chem, "VBF", species::OXYGEN, "oxygen.vbf_sink");
  }
  if (cfg.chem_env.acetate.enabled
      && (cfg.chem_env.acetate.vbf_production > 0.0
          || cfg.chem_env.acetate.vbf_consumption > 0.0
          || cfg.chem_env.acetate.epithelial_uptake > 0.0)) {
    require_species(chem, "VBF", species::ACETATE,
                    "acetate.vbf_production / acetate.vbf_consumption");
  }
  if (cfg.chem_env.mucin.enabled
      && (cfg.chem_env.mucin.secretion_rate > 0.0
          || cfg.vbf.use_dynamic_mucin)) {
    require_species(chem, "VBF", species::MUCIN,
                    "mucin.enabled / vbf.use_dynamic_mucin");
  }
}

void validate_checkpoint_toxin_species(
    const SimulationConfig& cfg,
    const HDF5CheckpointSnapshot& snap) {
  constexpr std::array<const char*, 4> receptor_names = {
      species::BACTERIOCIN_BTUB, species::BACTERIOCIN_FEPA,
      species::BACTERIOCIN_CIRA, species::BACTERIOCIN_FHUA};
  const bool has_lumped =
      snap.grid.species.contains(species::BACTERIOCIN_LUMPED);
  bool has_receptor = true;
  for (const char* name : receptor_names) {
    has_receptor = has_receptor && snap.grid.species.contains(name);
  }
  if (cfg.qssa.toxin_lumping == "lumped" && (!has_lumped || has_receptor)) {
    throw ConfigError(
        "checkpoint bacteriocin species do not match toxin_lumping=lumped");
  }
  if (cfg.qssa.toxin_lumping != "lumped" && (has_lumped || !has_receptor)) {
    throw ConfigError(
        "checkpoint bacteriocin species do not match toxin_lumping=per_receptor");
  }
}

void validate_checkpoint_species_set(
    const SimulationConfig& cfg,
    const HDF5CheckpointSnapshot& snap) {
  std::set<std::string, std::less<>> expected;
  for (const auto& spec : cfg.chemicals) expected.insert(spec.name);
  std::set<std::string, std::less<>> actual;
  for (const auto& [name, values] : snap.grid.species) {
    (void)values;
    actual.insert(name);
  }
  if (expected != actual) {
    throw ConfigError(
        "checkpoint chemical species set does not match current "
        "chemistry.species_subset");
  }
}

void restore_receptor_fields(Agent& agent,
                             const HDF5CheckpointSnapshot& snap,
                             size_t agent_index) {
  const auto& gen = snap.genome;
  Int r = 0;
  for (Real& expr : agent.genome.receptor_expression) {
    const size_t idx = agent_index * NUM_RECEPTORS + static_cast<size_t>(r);
    expr = gen.receptor_expression[idx];
    agent.genome.toxin_affinity[r] = gen.toxin_affinity[idx];
    agent.genome.ligand_affinity[r] = gen.ligand_affinity[idx];
    agent.receptor_expr[r] = gen.receptor_expression[idx];
    agent.receptor_expr_base[r] = gen.receptor_expression[idx];
    ++r;
  }
}

void restore_bi_loci(Agent& agent,
                     const HDF5CheckpointSnapshot& snap,
                     size_t agent_index,
                     const std::vector<size_t>& bi_offsets) {
  const auto& gen = snap.genome;
  const auto& lin = snap.lineage;
  agent.genome.bi_loci.clear();
  agent.genome.bi_loci.reserve(static_cast<size_t>(lin.num_bi_loci[agent_index]));
  for (size_t b = bi_offsets[agent_index]; b < bi_offsets[agent_index + 1]; ++b) {
    BICluster bi;
    bi.toxin_id = static_cast<uint16_t>(gen.bi_toxin_id[b]);
    bi.immunity_id = static_cast<uint16_t>(gen.bi_immunity_id[b]);
    bi.target = static_cast<ReceptorType>(gen.bi_target[b]);
    bi.bclass = static_cast<BacteriocinClass>(gen.bi_bclass[b]);
    if (!gen.bi_release_mode.empty()) {
      bi.release_mode = static_cast<ReleaseMode>(gen.bi_release_mode[b]);
    }
    bi.pI = gen.bi_pI[b];
    bi.diff_coeff = gen.bi_diff_coeff[b];
    bi.retardation = gen.bi_retardation[b];
    bi.molecular_weight = gen.bi_molecular_weight[b];
    bi.immunity_binding_affinity = gen.bi_immunity_binding_affinity[b];
    if (b < gen.bi_protease_half_life.size()) {
      bi.protease_half_life = gen.bi_protease_half_life[b];
    }
    if (b < gen.bi_is_nuclease.size()) {
      bi.is_nuclease = (gen.bi_is_nuclease[b] != 0);
    }
    if (b < gen.bi_burst_size.size()) {
      bi.burst_size = gen.bi_burst_size[b];
    }
    if (b < gen.bi_phage_induction_rate.size()) {
      bi.phage_induction_rate = gen.bi_phage_induction_rate[b];
    }
    if (b < gen.bi_phage_burst_size.size()) {
      bi.phage_burst_size = gen.bi_phage_burst_size[b];
    }
    if (b < gen.bi_phage_lysogeny_rate.size()) {
      bi.phage_lysogeny_rate = gen.bi_phage_lysogeny_rate[b];
    }
    agent.genome.bi_loci.push_back(bi);
  }
}

#ifdef GUTIBM_LEGACY_CHECKPOINTS
// Restore genome fields from pre-genome-group checkpoints (no /genome dataset).
// Disabled by default; build with -DGUTIBM_LEGACY_CHECKPOINTS to enable.
void restore_legacy_genome(Agent& agent, const HDF5CheckpointSnapshot& snap, size_t agent_index) {
  Int r = 0;
  for (Real& expr : agent.genome.receptor_expression) {
    expr = agent.receptor_expr[r++];
  }
  agent.genome.bi_loci.clear();
  agent.genome.bi_loci.resize(static_cast<size_t>(snap.lineage.num_bi_loci[agent_index]));
}
#endif  // GUTIBM_LEGACY_CHECKPOINTS

void restore_checkpoint_grid(ChemicalField& chem,
                             const Domain& domain,
                             const HDF5CheckpointSnapshot& snap) {
  for (const auto& [name, values] : snap.grid.species) {
    Int spec = chem.find(name);
    if (spec < 0) {
      if (domain.rank() == 0) {
        std::cerr << "Warning: checkpoint grid species '" << name
                  << "' not in simulation config — skipped\n";
      }
      continue;
    }
    if (static_cast<Int>(values.size()) != chem.global_ncells()) {
      throw SimulationError("checkpoint grid size mismatch for species: " + name);
    }
    chem.mark_host_conc_dirty(spec);
    if (chem.slab_mode()) {
      for (Int iz = 0; iz < domain.nz(); ++iz) {
        for (Int iy = 0; iy < domain.ny(); ++iy) {
          for (Int ix = chem.owned_global_x_begin();
               ix < chem.owned_global_x_end(); ++ix) {
            const Int global_cell = domain.cell_index(ix, iy, iz);
            chem.conc_global(spec, global_cell) =
                values[static_cast<size_t>(global_cell)];
          }
        }
      }
    } else {
      Int c = 0;
      for (const Real val : values) {
        chem.conc(spec, c++) = val;
      }
    }
  }
  if (chem.slab_mode()) {
    chem.exchange_concentration_halos();
  }
}

void schedule_output_from_time(Real time, Real interval, Real& next_output, Real& next_snapshot) {
  if (time <= 0.0) {
    next_output = 0.0;
    next_snapshot = 0.0;
    return;
  }
  next_output = (std::floor(time / interval) + 1.0) * interval;
  next_snapshot = next_output;
}

bool try_exit_crypt(Agent& agent, Real dt, Real crypt_z, Real epsilon,
                    Real exit_rate, RNG& rng, Int& crypt_pop) {
  if (!agent.flags.in_crypt) return false;
  if (Real p_exit = 1.0 - std::exp(-exit_rate * dt); !rng.bernoulli(p_exit)) return false;
  agent.x[2] = crypt_z + epsilon;
  agent.flags.in_crypt = false;
  --crypt_pop;
  return true;
}

struct CryptEntryParams {
  Real crypt_z;
  Real crypt_depth;
  Real lo_z;
  Real entry_rate;
  Int carrying_capacity;
};

bool try_enter_crypt(Agent& agent, Real dt, const CryptEntryParams& params,
                     RNG& rng, Int& crypt_pop) {
  if (agent.flags.in_crypt) return false;
  if (agent.x[2] >= params.crypt_z + params.crypt_depth) return false;
  if (crypt_pop >= params.carrying_capacity) return false;
  if (Real p_entry = 1.0 - std::exp(-params.entry_rate * dt); !rng.bernoulli(p_entry)) return false;
  agent.x[2] = rng.uniform(params.lo_z, params.crypt_z);
  agent.flags.in_crypt = true;
  agent.flags.mucosal_attached = false;
  ++crypt_pop;
  return true;
}


#ifdef GUTIBM_MPI
int64_t count_owned_crypt_residents(const AgentPool& agents) {
  int64_t count = 0;
  for (const Agent& agent : agents) {
    if (agent.state != PhenoState::DEAD && !agent.flags.is_ghost
        && agent.flags.in_crypt) {
      ++count;
    }
  }
  return count;
}

int64_t rank_ordered_allocation(int64_t local_count, int64_t global_needed) {
  if (global_needed <= 0) return 0;
  int64_t inclusive_count = local_count;
  MPI_Scan(&local_count, &inclusive_count, 1, MPI_INT64_T, MPI_SUM,
           MPI_COMM_WORLD);
  const int64_t exclusive_count = inclusive_count - local_count;
  return std::clamp(global_needed - exclusive_count, int64_t{0}, local_count);
}

void extrude_crypt_resident(Agent& agent, Real exit_z) {
  agent.flags.in_crypt = false;
  agent.x[2] = exit_z;
}

struct CryptMigrationMpiParams {
  Real dt;
  Real crypt_z;
  Real lo_z;
  Real epsilon;
  Real crypt_depth;
  Real entry_rate;
  Real exit_rate;
  Int carrying_capacity;
};

void evict_excess_crypt_residents_mpi(
    AgentPool& agents, int64_t& global_residents,
    const CryptMigrationMpiParams& params) {
  const int64_t excess =
      global_residents - static_cast<int64_t>(params.carrying_capacity);
  if (excess <= 0) return;
  std::vector<Agent*> residents;
  for (Agent& agent : agents) {
    if (agent.state != PhenoState::DEAD && !agent.flags.is_ghost
        && agent.flags.in_crypt) {
      residents.push_back(&agent);
    }
  }
  const int64_t rejections = rank_ordered_allocation(
      static_cast<int64_t>(residents.size()), excess);
  for (int64_t i = 0; i < rejections; ++i) {
    extrude_crypt_resident(
        *residents[static_cast<size_t>(i)], params.crypt_z + params.epsilon);
  }
  global_residents -= excess;
}

void crypt_migration_mpi(
    AgentPool& agents, RNG& rng, const CryptMigrationMpiParams& params) {
  Int local_residents = 0;
  for (const Agent& agent : agents) {
    if (agent.state != PhenoState::DEAD && !agent.flags.is_ghost
        && agent.flags.in_crypt) {
      ++local_residents;
    }
  }
  std::vector<Agent*> exited;
  for (Agent& agent : agents) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    if (try_exit_crypt(agent, params.dt, params.crypt_z, params.epsilon,
                       params.exit_rate, rng, local_residents)) {
      exited.push_back(&agent);
    }
  }

  int64_t local_count = count_owned_crypt_residents(agents);
  int64_t global_residents = local_count;
  MPI_Allreduce(&local_count, &global_residents, 1, MPI_INT64_T,
                MPI_SUM, MPI_COMM_WORLD);
  evict_excess_crypt_residents_mpi(agents, global_residents, params);

  const int64_t available = std::max<int64_t>(
      0, static_cast<int64_t>(params.carrying_capacity) - global_residents);
  if (available <= 0) return;

  std::vector<Agent*> candidates;
  const Real p_entry = 1.0 - std::exp(-params.entry_rate * params.dt);
  for (Agent& agent : agents) {
    if (static_cast<int64_t>(candidates.size()) >= available) break;
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.flags.in_crypt
        || std::ranges::find(exited, &agent) != exited.end()
        || agent.x[2] >= params.crypt_z + params.crypt_depth) {
      continue;
    }
    if (rng.bernoulli(p_entry)) {
      candidates.push_back(&agent);
    }
  }

  const int64_t admitted = rank_ordered_allocation(
      static_cast<int64_t>(candidates.size()), available);
  for (int64_t i = 0; i < admitted; ++i) {
    Agent& agent = *candidates[static_cast<size_t>(i)];
    agent.x[2] = rng.uniform(params.lo_z, params.crypt_z);
    agent.flags.in_crypt = true;
    agent.flags.mucosal_attached = false;
  }
}
#endif

enum class MigrateSide { None, Lo, Hi };

MigrateSide classify_migration(const Agent& agent, Int my_rank, Int axis,
                               const Domain& domain) {
  using enum MigrateSide;
  if (const Int dest = domain.owner_rank(agent.x); dest == my_rank) {
    return None;
  } else if (dest == domain.rank_lo()) {
    return Lo;
  } else if (dest == domain.rank_hi()) {
    return Hi;
  }
  return (agent.x[axis] < domain.local_lo_x()) ? Lo : Hi;
}

std::string gpu_fallback_reason(const GpuConfig& gpu) {
  if (!gpu.enabled) return {};
#ifndef GUTIBM_CUDA
  return "binary built without CUDA (cmake .. -DGUTIBM_USE_CUDA=ON && make gut_ibm)";
#else
  if (DeviceContext::device_count() <= 0) {
    const std::string err = DeviceContext::last_error();
    return err.empty() ? "no CUDA devices visible (check nvidia-smi)" : err;
  }
  const std::string err = DeviceContext::last_error();
  return err.empty() ? "cudaSetDevice failed" : err;
#endif
}

void print_gpu_status_banner(bool gpu_active, const GpuConfig& gpu) {
  const char* gpu_enabled_str = gpu.enabled ? "true" : "false";
  const std::string gpu_status = gpu_active
      ? std::format(" (device {})", gpu_device().device_id())
      : std::format(" (gpu_enabled={}, device_id={})",
                    gpu_enabled_str,
                    gpu.device_id);
  std::cout << "  GPU: " << (gpu_active ? "ON" : "OFF") << gpu_status << "\n";
  if (!gpu_active && gpu.enabled) {
    std::cerr << "  GPU requested (gpu_enabled) but inactive: "
              << gpu_fallback_reason(gpu) << "\n";
  }
}

#ifdef GUTIBM_MPI
struct RankedByteMessage {
  std::vector<int> counts;
  std::vector<int> displs;
  std::vector<char> flat;
};

std::vector<std::vector<Agent>> partition_agents_by_owner_rank(
    AgentPool& agents, const Domain& domain, Int nprocs, Int my_rank) {
  std::vector<std::vector<Agent>> outgoing(static_cast<size_t>(nprocs));
  std::vector<Int> to_remove;
  for (Int i = 0; i < agents.size(); ++i) {
    const Agent& agent = agents[i];
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    const Int dest = std::clamp(domain.owner_rank(agent.x), Int{0}, nprocs - 1);
    if (dest == my_rank) continue;
    outgoing[static_cast<size_t>(dest)].push_back(agent);
    to_remove.push_back(i);
  }
  std::sort(to_remove.rbegin(), to_remove.rend());
  for (Int idx : to_remove) {
    agents.remove(idx);
  }
  return outgoing;
}

RankedByteMessage pack_ranked_agents(
    const std::vector<std::vector<Agent>>& outgoing) {
  const auto nprocs = static_cast<Int>(outgoing.size());
  RankedByteMessage message;
  message.counts.assign(static_cast<size_t>(nprocs), 0);
  message.displs.assign(static_cast<size_t>(nprocs), 0);
  std::vector<std::vector<char>> per_rank_bufs(static_cast<size_t>(nprocs));
  int total_send = 0;
  for (Int rank = 0; rank < nprocs; ++rank) {
    const auto ri = static_cast<size_t>(rank);
    if (!outgoing[ri].empty()) {
      agent_transfer_serialize(outgoing[ri], per_rank_bufs[ri]);
      message.counts[ri] = static_cast<int>(per_rank_bufs[ri].size());
    }
    message.displs[ri] = total_send;
    total_send += message.counts[ri];
  }
  message.flat.resize(static_cast<size_t>(total_send));
  for (Int rank = 0; rank < nprocs; ++rank) {
    const auto ri = static_cast<size_t>(rank);
    if (message.counts[ri] <= 0) continue;
    std::memcpy(message.flat.data() + message.displs[ri],
                per_rank_bufs[ri].data(),
                static_cast<size_t>(message.counts[ri]));
  }
  return message;
}

RankedByteMessage exchange_ranked_bytes(const RankedByteMessage& send) {
  const auto nprocs = static_cast<Int>(send.counts.size());
  RankedByteMessage received;
  received.counts.assign(static_cast<size_t>(nprocs), 0);
  MPI_Alltoall(send.counts.data(), 1, MPI_INT,
               received.counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  received.displs.assign(static_cast<size_t>(nprocs), 0);
  int total_recv = 0;
  for (Int rank = 0; rank < nprocs; ++rank) {
    const auto ri = static_cast<size_t>(rank);
    received.displs[ri] = total_recv;
    total_recv += received.counts[ri];
  }
  received.flat.resize(static_cast<size_t>(total_recv));
  MPI_Alltoallv(send.flat.data(), send.counts.data(), send.displs.data(),
                MPI_CHAR, received.flat.data(), received.counts.data(),
                received.displs.data(), MPI_CHAR, MPI_COMM_WORLD);
  return received;
}

void append_received_agents(const RankedByteMessage& received,
                            AgentPool& agents, Int my_rank) {
  for (size_t rank = 0; rank < received.counts.size(); ++rank) {
    if (received.counts[rank] <= 0) continue;
    std::vector<char> chunk(
        received.flat.begin() + received.displs[rank],
        received.flat.begin() + received.displs[rank] + received.counts[rank]);
    auto incoming = agent_transfer_deserialize(chunk);
    for (Agent& agent : incoming) {
      agent.identity.owner_rank = my_rank;
      agent.flags.is_ghost = false;
      agents.push_back(std::move(agent));
    }
  }
}

void redistribute_agents_by_owner_rank(AgentPool& agents,
                                       const Domain& domain,
                                       Int my_rank) {
  int mpi_initialized = 0;
  int mpi_finalized = 0;
  MPI_Initialized(&mpi_initialized);
  MPI_Finalized(&mpi_finalized);
  const Int nprocs = domain.nprocs();
  if (mpi_initialized == 0 || mpi_finalized != 0 || nprocs <= 1) return;

  const auto outgoing = partition_agents_by_owner_rank(
      agents, domain, nprocs, my_rank);
  const RankedByteMessage send = pack_ranked_agents(outgoing);
  const RankedByteMessage received = exchange_ranked_bytes(send);
  append_received_agents(received, agents, my_rank);
}
#endif

void validate_immigration(const SimulationConfig& cfg,
                          ImmigrationEngine& immigration) {
  immigration.validate(cfg.immigration,
                       static_cast<Int>(cfg.initial_strains.size()),
                       cfg.domain.lo, cfg.domain.hi);
}

}  // namespace

void Simulation::init(const SimulationConfig& cfg) {
  cfg_ = cfg;
  reset_chemistry_placement();
  event_ledger_.step_events.reset();
  event_ledger_.summary_events.reset();
  event_ledger_.cumulative_events.reset();
  event_ledger_.mechanics_step.reset();
  event_ledger_.mechanics_summary.reset();
  event_ledger_.mechanics_cumulative.reset();
  event_ledger_.window_start_step = 1;
  event_ledger_.window_start_time = 0.0;
  reject_unsupported_delivery_configuration(cfg_);
  InputParser::finalize_config(cfg_);
  if (cfg_.gpu.enabled && cfg_.species_subset != "full") {
    throw ConfigError(
        "gpu_enabled=true is not supported with "
        "chemistry.species_subset != full");
  }
  validate_immigration(cfg_, immigration_);
  rng_.seed(cfg_.seed);
  immigration_.seed(cfg_.seed ^ kImmigrationSeedMix);
  immigration_.set_start_step(0);

  // Domain
  domain_.init(cfg_.domain);
  enforce_chemical_memory_guard(cfg_, domain_);
  reject_unsupported_slab_surfaces(cfg_, domain_);

  // Chemical fields
  chem_.init(domain_, cfg_.chemicals, cfg_.chemistry_decomposition,
             cfg_.fixes.metabolism.delivery_far_field_radius);
  validate_lumped_toxin_species(cfg_, chem_);
  validate_required_species(cfg_, chem_);
  if (cfg_.prophage.enabled && !fix_enabled(cfg_, "prophage")
      && domain_.rank() == 0) {
    std::cerr << "Warning: prophage.enabled=true has no effect because "
                 "'prophage' is excluded from fixes\n";
  }

  // Advection
  advection_.init(cfg.advection, domain_);

  // VBF
  vbf_.init(cfg.vbf, domain_);

  // QSSA solver
  const std::optional<RuntimeDriftEnvelopeBasis> runtime_drift_basis =
      configured_runtime_drift_basis(cfg_);
  qssa_.init(cfg.qssa, domain_, advection_, cfg.profile_steps,
             &cfg.chemicals,
             runtime_drift_basis.has_value() ? &*runtime_drift_basis : nullptr);
  capture_robin_provenance_baseline();

  // Lineage tracker
  lineage_.init(cfg.time.output_interval);

  // HDF5 output
  hdf5_.init(cfg.hdf5, domain_);
  hdf5_.write_run_provenance(*this);

  // GPU acceleration
  gpu_set_config(cfg.gpu);
  gpu_init_for_rank(domain_.rank(), domain_.nprocs());
  gpu_.active = gpu_runtime_enabled();
  if (gpu_.active && qssa_.agent_sampling()) {
    throw ConfigError(
        "chemistry.toxin_evaluation=agents is not supported with GPU execution");
  }
  if (gpu_.active) {
    gpu_.chem.init(chem_);
    gpu_.agents.sync_from_host(agents_);
  }

  // Register biological fixes via plugin registry
  fixes_ = FixRegistry::create_all(*this, cfg_);

  // Initialize fixes
  for (const auto& fix : fixes_) {
    fix->init();
  }

  // Create initial population (only agents local to this rank)
  init_population(cfg);

  // Initial coupling
  rebuild_spatial_hash();
  update_grid_coupling();
  // Slab concentration halos are valid for all biology field reads from this
  // point until chemistry modifies owned concentrations below.
  chem_.exchange_concentration_halos();

  // Initial global stats
  allreduce_global_stats();

  // Timers
  clock_.time          = 0.0;
  clock_.step_count    = 0;
  clock_.next_output   = 0.0;
  clock_.next_snapshot = 0.0;
  dysbiosis_.configure(cfg_.dysbiosis_threshold,
                       cfg_.dysbiosis_sampling_interval,
                       cfg_.dysbiosis_sample_count);
  dysbiosis_.reset(clock_.time);

  int rank = domain_.rank();
  if (rank == 0) {
    if (cfg.dysbiosis_threshold > 0.0 &&
        cfg.dysbiosis_sampling_interval > 0.0 &&
        cfg.dysbiosis_sampling_interval < cfg.time.bio_dt) {
      std::cerr << "Warning: dysbiosis sampling interval ("
                << cfg.dysbiosis_sampling_interval
                << " s) is shorter than bio_dt (" << cfg.time.bio_dt
                << " s); at most one density sample will be taken per step.\n";
    }
    std::cout << "GutIBM initialized:\n"
              << "  Domain: " << domain_.nx() << "x" << domain_.ny()
              << "x" << domain_.nz() << " cells"
              << " (" << domain_.ncells() << " total)\n"
              << "  MPI ranks: " << domain_.nprocs() << "\n"
              << "  Slab [" << domain_.local_lo_x() << ", "
              << domain_.local_hi_x() << ") m\n"
              << "  Local agents: " << agents_.size()
              << "  Global agents: " << mpi_ghost_.stats.global_agent_count << "\n"
              << "  Global density: "
              << global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count)
              << " cells/mL\n"
              << "  Chemical species: " << chem_.num_species() << "\n"
              << "  Chemistry species subset: " << cfg_.species_subset << "\n";
    if (!cfg_.disabled_mechanisms.empty()) {
      std::cout << "  Disabled mechanisms:";
      for (const auto& mechanism : cfg_.disabled_mechanisms) {
        std::cout << " " << mechanism;
      }
      std::cout << "\n";
    }
    const std::string adaptive_dt_status = cfg.adaptive_dt.enabled
        ? std::format(" [{}s, {}s]", cfg.adaptive_dt.min, cfg.adaptive_dt.max)
        : "";
    std::cout << "  Bio dt: " << cfg.time.bio_dt << " s\n"
              << "  Adaptive dt: " << (cfg.adaptive_dt.enabled ? "ON" : "OFF")
              << adaptive_dt_status << "\n"
              << "  Total time: " << cfg.time.total_time << " s\n";
    print_gpu_status_banner(gpu_.active, cfg.gpu);
    std::cout << std::flush;
  }
}

void Simulation::prepare_step_events_for_summary() {
  event_ledger_.summary_events = event_ledger_.step_events;
  event_ledger_.summary_events.refresh_prophage_daily_rate();
#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    std::array<Int, 15 + MAX_AGENT_TYPES> local = {
        event_ledger_.step_events.sos_inductions,
        event_ledger_.step_events.phage_inductions,
        event_ledger_.step_events.mortality_colicin,
        event_ledger_.step_events.mortality_cdi,
        event_ledger_.step_events.outflow_washout,
        event_ledger_.step_events.outflow_boundary,
        event_ledger_.step_events.outflow_dilution,
        event_ledger_.step_events.mortality_lysis,
        event_ledger_.step_events.divisions,
        event_ledger_.step_events.conjugation_transfers,
        event_ledger_.step_events.mutations,
        event_ledger_.step_events.immigrations,
        event_ledger_.step_events.prophage_inductions,
        event_ledger_.step_events.prophage_lytic_kills,
        event_ledger_.step_events.prophage_lysogen_conversions};
    for (Int i = 0; i < MAX_AGENT_TYPES; ++i) {
      local[static_cast<size_t>(15 + i)] =
          event_ledger_.step_events.divisions_by_type[static_cast<size_t>(i)];
    }
    std::array<Int, 15 + MAX_AGENT_TYPES> global{};
    MPI_Allreduce(local.data(), global.data(), static_cast<int>(local.size()),
                  MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    event_ledger_.summary_events.sos_inductions = global[0];
    event_ledger_.summary_events.phage_inductions = global[1];
    event_ledger_.summary_events.mortality_colicin = global[2];
    event_ledger_.summary_events.mortality_cdi = global[3];
    event_ledger_.summary_events.outflow_washout = global[4];
    event_ledger_.summary_events.outflow_boundary = global[5];
    event_ledger_.summary_events.outflow_dilution = global[6];
    event_ledger_.summary_events.mortality_lysis = global[7];
    event_ledger_.summary_events.divisions = global[8];
    event_ledger_.summary_events.conjugation_transfers = global[9];
    event_ledger_.summary_events.mutations = global[10];
    event_ledger_.summary_events.immigrations = global[11];
    event_ledger_.summary_events.prophage_inductions = global[12];
    event_ledger_.summary_events.prophage_lytic_kills = global[13];
    event_ledger_.summary_events.prophage_lysogen_conversions = global[14];
    for (Int i = 0; i < MAX_AGENT_TYPES; ++i) {
      event_ledger_.summary_events.divisions_by_type[static_cast<size_t>(i)] =
          global[static_cast<size_t>(15 + i)];
    }
    const std::array<Real, 18> local_rates = {
        event_ledger_.step_events.sos_basal_rate,
        event_ledger_.step_events.sos_post_division_rate,
        event_ledger_.step_events.sos_nuclease_cross_induction_rate,
        event_ledger_.step_events.sos_ros_rate,
        event_ledger_.step_events.virions_released,
        event_ledger_.step_events.virions_adsorbed,
        event_ledger_.step_events.virions_decayed,
        event_ledger_.step_events.prophage_bacterium_seconds,
        event_ledger_.step_events.prophage_inducible_bacterium_seconds,
        event_ledger_.step_events.sos_eligible_bacterium_seconds,
        event_ledger_.step_events.sos_basal_expected_events,
        event_ledger_.step_events.sos_post_division_expected_events,
        event_ledger_.step_events.sos_nuclease_cross_expected_events,
        event_ledger_.step_events.sos_ros_expected_events,
        event_ledger_.step_events.prophage_spontaneous_expected_events,
        event_ledger_.step_events.prophage_nuclease_expected_events,
        event_ledger_.step_events.prophage_ros_expected_events,
        event_ledger_.step_events.prophage_exogenous_expected_events};
    std::array<Real, 18> global_rates{};
    MPI_Allreduce(local_rates.data(), global_rates.data(),
                  static_cast<int>(local_rates.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    event_ledger_.summary_events.sos_basal_rate = global_rates[0];
    event_ledger_.summary_events.sos_post_division_rate = global_rates[1];
    event_ledger_.summary_events.sos_nuclease_cross_induction_rate =
        global_rates[2];
    event_ledger_.summary_events.sos_ros_rate = global_rates[3];
    event_ledger_.summary_events.virions_released = global_rates[4];
    event_ledger_.summary_events.virions_adsorbed = global_rates[5];
    event_ledger_.summary_events.virions_decayed = global_rates[6];
    event_ledger_.summary_events.prophage_bacterium_seconds = global_rates[7];
    event_ledger_.summary_events.prophage_inducible_bacterium_seconds =
        global_rates[8];
    event_ledger_.summary_events.sos_eligible_bacterium_seconds =
        global_rates[9];
    event_ledger_.summary_events.sos_basal_expected_events = global_rates[10];
    event_ledger_.summary_events.sos_post_division_expected_events =
        global_rates[11];
    event_ledger_.summary_events.sos_nuclease_cross_expected_events =
        global_rates[12];
    event_ledger_.summary_events.sos_ros_expected_events = global_rates[13];
    event_ledger_.summary_events.prophage_spontaneous_expected_events =
        global_rates[14];
    event_ledger_.summary_events.prophage_nuclease_expected_events =
        global_rates[15];
    event_ledger_.summary_events.prophage_ros_expected_events =
        global_rates[16];
    event_ledger_.summary_events.prophage_exogenous_expected_events =
        global_rates[17];
    event_ledger_.summary_events.refresh_prophage_daily_rate();
  }
#endif
}

void Simulation::prepare_mechanics_stats_for_summary() {
  event_ledger_.mechanics_summary = event_ledger_.mechanics_step;
#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    Int global = 0;
    MPI_Allreduce(&event_ledger_.mechanics_step.displacement_clamps,
                  &global, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    event_ledger_.mechanics_summary.displacement_clamps = global;
  }
#endif
}

void Simulation::prepare_population_stocks_for_summary() {
  PopulationStocks local;
  for (const Agent& agent : agents_) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    if (agent.mu_realized
        < cfg_.fixes.metabolism.bacteriostasis_threshold) {
      ++local.bacteriostatic_live;
    }
    if (agent.mu_realized < advection_.washout_rate(agent.x[2])) {
      ++local.washout_trapped_live;
    }
  }

#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    const std::array<Int, 2> local_values = {
        local.bacteriostatic_live, local.washout_trapped_live};
    std::array<Int, 2> global_values{};
    MPI_Allreduce(local_values.data(), global_values.data(),
                  static_cast<int>(local_values.size()), MPI_INT, MPI_SUM,
                  MPI_COMM_WORLD);
    event_ledger_.population_stocks = {
        global_values[0], global_values[1]};
    return;
  }
#endif
  event_ledger_.population_stocks = local;
}

void Simulation::init_population(const SimulationConfig& cfg) {
  agents_.configure_tags(AgentPool::first_tag_for_rank(domain_.rank(), domain_.nprocs()),
                           AgentPool::tag_stride(domain_.nprocs()));

  const bool anatomic = cfg.initial_population.placement == "anatomic";
  const Real z_min = cfg.initial_population.placement == "z_slab"
      ? cfg.initial_population.z_min : domain_.lo()[2];
  const Real z_max = cfg.initial_population.placement == "z_slab"
      ? cfg.initial_population.z_max : domain_.hi()[2] * 0.5;

  uint64_t founder_serial = 0;
  for (const auto& strain : cfg.initial_strains) {
    for (Int i = 0; i < strain.count; ++i) {
      ++founder_serial;
      Vec3 pos = {
        rng_.uniform(domain_.lo()[0], domain_.hi()[0]),
        rng_.uniform(domain_.lo()[1], domain_.hi()[1]), 0.0
      };
      if (anatomic) {
        do {
          pos[2] = cfg.initial_population.anatomic_exclusion_floor
              + rng_.exponential(
                  1.0 / cfg.initial_population.anatomic_exponential_scale);
        } while (pos[2] >= cfg.initial_population.anatomic_outer_extent);
      } else {
        pos[2] = rng_.uniform(z_min, z_max);
      }

      const Real async_u = cfg.initial_population.async_cell_cycle
          ? rng_.uniform(0.0, 1.0 - 1.0e-9) : 0.0;

      // Only keep agents that belong to this rank's slab
      if (!domain_.is_local(pos)) continue;

      Agent a = create_strain_agent(strain, pos, !anatomic, founder_serial);
      if (cfg.initial_population.async_cell_cycle) {
        // Exact steady-state exponential cell-cycle mass distribution:
        // p(m) = 2 m0 / m^2 on [m0, 2 m0), inverse-CDF m = 2 m0 / (2 - u),
        // mean = 2 ln(2) m0.
        const Real m0 = sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
        const Real m = (2.0 * m0) / (2.0 - async_u);
        a.biomass = m;
        a.mass = m;
        const Real vol = m / CELL_DENSITY_DEFAULT;
        a.radius = std::cbrt(3.0 * vol / (4.0 * PI));
        a.outer_radius = a.radius * 1.05;
      }
      agents_.push_back(std::move(a));
    }
  }
}

void Simulation::init_from_checkpoint(const SimulationConfig& cfg,
                                      const std::string& h5_file,
                                      const std::string& step) {
  cfg_ = cfg;
  reset_chemistry_placement();
  event_ledger_.step_events.reset();
  event_ledger_.summary_events.reset();
  event_ledger_.cumulative_events.reset();
  event_ledger_.mechanics_step.reset();
  event_ledger_.mechanics_summary.reset();
  event_ledger_.mechanics_cumulative.reset();
  event_ledger_.window_start_step = 1;
  event_ledger_.window_start_time = 0.0;
  reject_unsupported_delivery_configuration(cfg_);
  InputParser::finalize_config(cfg_);
  if (cfg_.gpu.enabled && cfg_.species_subset != "full") {
    throw ConfigError(
        "gpu_enabled=true is not supported with "
        "chemistry.species_subset != full");
  }
  validate_immigration(cfg_, immigration_);
  rng_.seed(cfg_.seed);
  immigration_.seed(cfg_.seed ^ kImmigrationSeedMix);

  domain_.init(cfg_.domain);
  enforce_chemical_memory_guard(cfg_, domain_);
  reject_unsupported_slab_surfaces(cfg_, domain_);
  chem_.init(domain_, cfg_.chemicals, cfg_.chemistry_decomposition,
             cfg_.fixes.metabolism.delivery_far_field_radius);
  validate_lumped_toxin_species(cfg_, chem_);
  validate_required_species(cfg_, chem_);
  if (cfg_.prophage.enabled && !fix_enabled(cfg_, "prophage")
      && domain_.rank() == 0) {
    std::cerr << "Warning: prophage.enabled=true has no effect because "
                 "'prophage' is excluded from fixes\n";
  }
  advection_.init(cfg.advection, domain_);
  vbf_.init(cfg.vbf, domain_);
  const std::optional<RuntimeDriftEnvelopeBasis> runtime_drift_basis =
      configured_runtime_drift_basis(cfg_);
  qssa_.init(cfg.qssa, domain_, advection_, cfg.profile_steps,
             &cfg.chemicals,
             runtime_drift_basis.has_value() ? &*runtime_drift_basis : nullptr);
  capture_robin_provenance_baseline();
  lineage_.init(cfg.time.output_interval);
  hdf5_.init(cfg.hdf5, domain_);
  hdf5_.write_run_provenance(*this);
  fixes_ = FixRegistry::create_all(*this, cfg_);
  for (const auto& fix : fixes_) {
    fix->init();
  }

  gpu_set_config(cfg.gpu);
  gpu_init_for_rank(domain_.rank(), domain_.nprocs());
  gpu_.active = gpu_runtime_enabled();
  if (gpu_.active && qssa_.agent_sampling()) {
    throw ConfigError(
        "chemistry.toxin_evaluation=agents is not supported with GPU execution");
  }

#ifndef GUTIBM_HDF5
  (void)h5_file;
  (void)step;
  throw SimulationError("checkpoint restart requires HDF5 support");
#else
  HDF5CheckpointSnapshot snap = HDF5Reader::load_snapshot(h5_file, step);
  validate_checkpoint_species_set(cfg_, snap);
  validate_checkpoint_toxin_species(cfg_, snap);
  if (snap.metadata.has_grid_spacing) {
    const Vec3 expected = {
        domain_.dx_x(), domain_.dx_y(), domain_.dx_z()};
    for (Int axis = 0; axis < 3; ++axis) {
      if (std::abs(snap.metadata.grid_spacing[static_cast<size_t>(axis)]
                   - expected[static_cast<size_t>(axis)])
          > 1.0e-12 * std::max(1.0, expected[static_cast<size_t>(axis)])) {
        throw SimulationError(
            "checkpoint chemistry spacing does not match requested stride");
      }
    }
  }
  apply_checkpoint_snapshot(snap);
  dysbiosis_.configure(cfg_.dysbiosis_threshold,
                       cfg_.dysbiosis_sampling_interval,
                       cfg_.dysbiosis_sample_count);
  dysbiosis_.reset(clock_.time);

  // Sync GPU mirrors *after* host restore (agents/grid were empty above).
  if (gpu_.active) {
    gpu_.chem.init(chem_);
    gpu_.agents.sync_from_host(agents_);
  }

  rebuild_spatial_hash();
  update_grid_coupling();
  allreduce_global_stats();

  int rank = domain_.rank();
  if (rank == 0) {
    std::cout << "GutIBM restored from checkpoint:\n"
              << "  File: " << h5_file << "\n"
              << "  Step group: " << snap.step_name << "\n"
              << "  Restored time: " << clock_.time << " s\n"
              << "  Restored step: " << clock_.step_count << "\n"
              << "  Global agents: " << mpi_ghost_.stats.global_agent_count << "\n"
              << "  Local agents: " << agents_.size() << "\n"
              << "  Global density: "
              << global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count)
              << " cells/mL\n";
    print_gpu_status_banner(gpu_.active, cfg_.gpu);
    std::cout << std::flush;
  }
#endif
}

void Simulation::apply_checkpoint_snapshot(const HDF5CheckpointSnapshot& snap) {
  const auto& atoms = snap.agents;
  const auto& lin   = snap.lineage;
  const auto& gen   = snap.genome;
  const size_t n    = atoms.id.size();

  TagID max_tag = 0;
  agents_.reserve(static_cast<Int>(n));

  const std::vector<size_t> bi_offsets = build_bi_offsets(lin.num_bi_loci);
  validate_checkpoint_genome(snap, bi_offsets);

  constexpr size_t kNucTargets = species::BACTERIOCIN_RECEPTOR_TARGETS.size();
  const bool has_sampled_nuclease =
      atoms.sampled_nuclease_conc.size() == n * kNucTargets;
  std::vector<Real> local_sampled_nuclease;
  if (has_sampled_nuclease) {
    local_sampled_nuclease.reserve(n * kNucTargets);
  }

  size_t i = 0;
  for (int64_t id : atoms.id) {
    max_tag = std::max(max_tag, static_cast<TagID>(id));
    Vec3 pos = {atoms.x[i], atoms.y[i], atoms.z[i]};
    if (!domain_.is_local(pos)) {
      ++i;
      continue;
    }

    Real mu_guess = std::max(atoms.mu[i], 1.0e-8);
    Agent a = Agent::create_default(static_cast<TagID>(atoms.id[i]),
                                    atoms.type[i], pos, mu_guess);
    a.identity.owner_rank   = domain_.rank();
    a.state        = static_cast<PhenoState>(atoms.state[i]);
    a.radius       = atoms.radius[i];
    a.outer_radius = (i < atoms.outer_radius.size())
        ? atoms.outer_radius[i] : atoms.radius[i] * 1.05;
    a.biomass      = atoms.biomass[i];
    a.mass         = (i < atoms.mass.size())
        ? atoms.mass[i] : sphere_mass(a.radius, CELL_DENSITY_DEFAULT);
    a.mu_realized  = atoms.mu[i];
    if (i < atoms.age.size()) a.timers.age = atoms.age[i];
    if (i < atoms.sos_timer.size()) a.timers.sos_timer = atoms.sos_timer[i];
    if (i < atoms.prophage_lysis_timer.size()) {
      a.timers.prophage_lysis_timer = atoms.prophage_lysis_timer[i];
    }
    if (i < atoms.death_time.size()) a.timers.death_time = atoms.death_time[i];
    if (i < atoms.pending_growth_chemistry_biomass.size()) {
      a.pending_growth_chemistry_biomass =
          atoms.pending_growth_chemistry_biomass[i];
    }
    // Intrinsic capacity must survive low mu_realized snapshots. Older files
    // omit /mu_max — fall back to the matching strain (never to mu_realized).
    if (i < atoms.mu_max.size() && atoms.mu_max[i] > 0.0) {
      a.mu_max = atoms.mu_max[i];
    } else {
      a.mu_max = fallback_mu_max(cfg_, atoms.type[i]);
    }
    if (i < atoms.can_utilize_carbon2.size()) {
      a.can_utilize_carbon2 =
          std::clamp(atoms.can_utilize_carbon2[i], 0.0, 1.0);
    } else {
      a.can_utilize_carbon2 =
          fallback_can_utilize_carbon2(cfg_, atoms.type[i]);
    }
    if (i < atoms.realized_fermentation_fraction.size()) {
      a.realized_fermentation_fraction =
          std::clamp(atoms.realized_fermentation_fraction[i], 0.0, 1.0);
    }
    if (i < atoms.respired_oxygen_rate.size()) {
      a.respired_oxygen_rate = atoms.respired_oxygen_rate[i];
    }

    a.genome.lineage_id = static_cast<TagID>(atoms.lineage[i]);
    a.genome.generation = static_cast<uint32_t>(lin.generation[i]);
    a.receptor_expr[to_underlying(ReceptorType::BtuB)] = lin.btuB_expression[i];
    a.receptor_expr[to_underlying(ReceptorType::FepA)] = lin.fepA_expression[i];

    if (gen.present) {
      a.genome.parent_id = static_cast<TagID>(gen.parent_id[i]);
      a.genome.mutations = static_cast<uint32_t>(gen.mutations[i]);
      a.genome.has_conjugative_plasmid = (gen.has_conjugative_plasmid[i] != 0);
      a.genome.plasmid_cost_amelioration = gen.plasmid_cost_amelioration[i];
      restore_receptor_fields(a, snap, i);
      restore_bi_loci(a, snap, i, bi_offsets);
      if (!gen.cdi_type.empty()) {
        a.genome.cdi_type = static_cast<uint16_t>(gen.cdi_type[i]);
        a.genome.cdi_immunity = static_cast<uint16_t>(gen.cdi_immunity[i]);
      }
    } else {
#ifdef GUTIBM_LEGACY_CHECKPOINTS
      restore_legacy_genome(a, snap, i);
#else
      throw SimulationError(
          "checkpoint has no genome group (legacy format); rebuild with "
          "-DGUTIBM_LEGACY_CHECKPOINTS to load pre-genome snapshots");
#endif
    }

    if ((i + 1) * NUM_RECEPTORS <= atoms.receptor_expr.size()) {
      for (Int r = 0; r < NUM_RECEPTORS; ++r) {
        a.receptor_expr[r] =
            atoms.receptor_expr[i * NUM_RECEPTORS + static_cast<size_t>(r)];
      }
    }
    if ((i + 1) * NUM_RECEPTORS <= atoms.receptor_expr_base.size()) {
      for (Int r = 0; r < NUM_RECEPTORS; ++r) {
        a.receptor_expr_base[r] =
            atoms.receptor_expr_base[i * NUM_RECEPTORS + static_cast<size_t>(r)];
      }
    }
    if (i < atoms.motility_dir_x.size() && i < atoms.motility_dir_y.size()
        && i < atoms.motility_dir_z.size()) {
      a.motility.swim_direction = {
          atoms.motility_dir_x[i], atoms.motility_dir_y[i],
          atoms.motility_dir_z[i]};
    }
    if (i < atoms.motility_swim_speed.size()) {
      a.motility.swim_speed = atoms.motility_swim_speed[i];
    }
    if (i < atoms.motility_run_timer.size()) {
      a.motility.run_timer = atoms.motility_run_timer[i];
    }
    if (i < atoms.motility_is_stopped.size()) {
      a.motility.is_stopped = (atoms.motility_is_stopped[i] != 0);
    }
    if (i < atoms.motility_stop_timer.size()) {
      a.motility.stop_timer = atoms.motility_stop_timer[i];
    }
    if (i < atoms.motility_prev_carbon.size()) {
      a.motility.prev_carbon = atoms.motility_prev_carbon[i];
    }
    if (i < atoms.motility_prev_oxygen.size()) {
      a.motility.prev_oxygen = atoms.motility_prev_oxygen[i];
    }
    if (i < atoms.motility_prev_ai2.size()) {
      a.motility.prev_ai2 = atoms.motility_prev_ai2[i];
    }

    if (i < atoms.in_crypt.size()) {
      a.flags.in_crypt = (atoms.in_crypt[i] != 0);
    } else {
      tag_crypt_resident(a, advection_);
    }
    if (i < atoms.microcin_penalty_applied.size()) {
      a.flags.microcin_penalty_applied =
          (atoms.microcin_penalty_applied[i] != 0);
    } else {
      a.flags.microcin_penalty_applied = std::ranges::any_of(
          a.genome.bi_loci, [](const BICluster& bi) {
            return bi.release_mode == ReleaseMode::CONTINUOUS;
          });
    }
    if (i < atoms.has_prophage_immunity.size()) {
      a.flags.has_prophage_immunity = (atoms.has_prophage_immunity[i] != 0);
    }
    if (i < atoms.has_inducible_prophage.size()) {
      a.flags.has_inducible_prophage = (atoms.has_inducible_prophage[i] != 0);
    }
    if (i < atoms.prophage_induced.size()) {
      a.flags.prophage_induced = (atoms.prophage_induced[i] != 0);
    }
    if (cfg_.mucosal_adhesion.enabled && i < atoms.mucosal_attached.size()) {
      a.flags.mucosal_attached = (atoms.mucosal_attached[i] != 0);
    }

    max_tag = std::max(max_tag, static_cast<TagID>(atoms.id[i]));
    agents_.push_back(std::move(a));
    if (has_sampled_nuclease) {
      for (size_t t = 0; t < kNucTargets; ++t) {
        local_sampled_nuclease.push_back(
            atoms.sampled_nuclease_conc[i * kNucTargets + t]);
      }
    }
    ++i;
  }

  if (has_sampled_nuclease) {
    qssa_.restore_sampled_nuclease_conc(agents_, local_sampled_nuclease);
  }

  const bool same_tag_partition =
      snap.metadata.next_tags.size() == static_cast<size_t>(domain_.nprocs());
  if (const auto rank_idx = static_cast<size_t>(domain_.rank());
      same_tag_partition && snap.metadata.next_tags[rank_idx] > 0) {
    agents_.configure_tags(
        static_cast<TagID>(snap.metadata.next_tags[rank_idx]),
        AgentPool::tag_stride(domain_.nprocs()));
  } else {
    agents_.configure_tags(
        AgentPool::next_tag_after_max(max_tag, domain_.rank(), domain_.nprocs()),
        AgentPool::tag_stride(domain_.nprocs()));
  }

  bacteriocin_.bursts.clear();
  if (snap.metadata.has_toxin_bursts) {
    for (const ToxinBurstSource& burst : snap.metadata.toxin_bursts) {
      if (domain_.nprocs() <= 1 || domain_.is_local(burst.pos)) {
        bacteriocin_.bursts.push_back(burst);
      }
    }
  }

  restore_checkpoint_grid(chem_, domain_, snap);

  clock_.time       = snap.metadata.time;
  clock_.step_count = snap.metadata.step;
  event_ledger_.cumulative_events = snap.metadata.cumulative_events;
  // Checkpoints written before the at-risk denominator existed cannot
  // reconstruct historical inducible exposure. Use the all-live exposure as
  // the conservative upper bound; otherwise old inductions would be divided
  // only by post-restart exposure and the cumulative hazard would jump.
  if (event_ledger_.cumulative_events.prophage_inductions > 0
      && event_ledger_.cumulative_events.prophage_inducible_bacterium_seconds
             == 0.0
      && event_ledger_.cumulative_events.prophage_bacterium_seconds > 0.0) {
    event_ledger_.cumulative_events.prophage_inducible_bacterium_seconds =
        event_ledger_.cumulative_events.prophage_bacterium_seconds;
  }
  event_ledger_.cumulative_events.refresh_prophage_daily_rate();
  if (snap.metadata.flux_accounting.boundary_interval.size()
      == static_cast<size_t>(chem_.num_species())) {
    chem_.flux_accounting() = snap.metadata.flux_accounting;
    auto& flux = chem_.flux_accounting();
    flux.resize_species_arrays(static_cast<size_t>(chem_.num_species()));
    // A closed restart closes the current reporting window at write time.
    // Restore cumulative totals, but never reopen that already-closed window.
    flux.reset_open_reporting_window();
  }
  event_ledger_.window_start_step = snap.metadata.event_window_end_step > 0
      ? snap.metadata.event_window_end_step + 1
      : clock_.step_count + 1;
  event_ledger_.window_start_time = snap.metadata.event_window_end_step > 0
      ? snap.metadata.event_window_end_time
      : clock_.time;

  const bool same_seed =
      !snap.metadata.has_rng_seed || snap.metadata.rng_seed == cfg_.seed;
  const bool same_rng_partition =
      snap.metadata.simulation_rng_states.size() ==
      static_cast<size_t>(domain_.nprocs());
  const bool exact_continuation = same_seed && same_rng_partition;
  if (snap.metadata.has_rng_state && exact_continuation) {
    if (const auto rank_idx = static_cast<size_t>(domain_.rank());
        !snap.metadata.simulation_rng_states[rank_idx].empty()) {
      std::istringstream iss(snap.metadata.simulation_rng_states[rank_idx]);
      if (!(iss >> rng_.engine())) {
        throw CheckpointError("corrupt simulation RNG state in HDF5 checkpoint");
      }
    }
    if (!snap.metadata.immigration_rng_state.empty()) {
      std::istringstream iss(snap.metadata.immigration_rng_state);
      if (!(iss >> immigration_.rng().engine())) {
        throw CheckpointError("corrupt immigration RNG state in HDF5 checkpoint");
      }
    }
  } else if (domain_.rank() > 0) {
    // Burn-in fork or MPI rank-repartitioned restart: ensure distinct per-rank
    // simulation RNG streams when not replaying rank-matched checkpoint states.
    rng_.seed(cfg_.seed ^
              (static_cast<uint64_t>(domain_.rank()) * 0x9e3779b97f4a7c15ULL));
  }
  const bool preserve_immigration_phase =
      exact_continuation && snap.metadata.has_immigration_start_step &&
      (!snap.metadata.has_immigration_enabled ||
       snap.metadata.immigration_was_enabled == cfg_.immigration.enabled);
  if (preserve_immigration_phase) {
    immigration_.set_start_step(snap.metadata.immigration_start_step);
  } else {
    immigration_.set_start_step(clock_.step_count);
  }
  schedule_output_from_time(clock_.time, cfg_.time.output_interval, clock_.next_output, clock_.next_snapshot);
}

Agent Simulation::create_strain_agent(
    const SimulationConfig::InitialStrain& strain, Vec3 pos, bool tag_crypt,
    uint64_t founder_stream_id) {
  Agent agent = Agent::create_default(agents_.next_tag(), strain.type, pos,
                                      strain.mu_max);
  agent.identity.owner_rank = domain_.rank();
  agent.can_utilize_carbon2 = strain.can_utilize_carbon2;
  apply_founder_genotype(agent, strain, cfg_, founder_stream_id);
  if (tag_crypt) tag_crypt_resident(agent, advection_);
  if (cfg_.cell_bio.motility.enabled) {
    FixMotility::init_agent_motility(agent, cfg_.cell_bio.motility,
                                     rng_);
  }
  return agent;
}

void Simulation::maybe_write_restart() {
  if (!cfg_.restart.enabled || cfg_.restart.interval_steps <= 0) return;
  if (clock_.step_count <= 0) return;
  if (clock_.step_count % cfg_.restart.interval_steps != 0) return;
  write_restart_now();
}

void Simulation::write_restart_now() {
  if (!cfg_.restart.enabled) return;
  if (cfg_.restart.directory.empty()) return;

  const std::string step_name = std::format("step_{:06}", clock_.step_count);
  const std::string path = cfg_.restart.directory + "/" + step_name + ".h5";
  const auto write_t0 = std::chrono::steady_clock::now();
  const bool preserve_event_counters = cfg_.hdf5.enabled
      && cfg_.hdf5.schedule.summary > 0
      && clock_.step_count % cfg_.hdf5.schedule.summary == 0;
  const StepEvents saved_step_events = step_events();
  const StepEvents saved_summary_events = summary_events();
  const StepEvents saved_cumulative_events = cumulative_events();
  const Int saved_window_start_step = event_window_start_step();
  const Real saved_window_start_time = event_window_start_time();
  const bool ok = HDF5Writer::write_closed_restart(
      *this, path, clock_.step_count, clock_.time, cfg_.time.bio_dt,
      preserve_event_counters);
  if (!ok && !preserve_event_counters) {
    step_events() = saved_step_events;
    summary_events() = saved_summary_events;
    cumulative_events() = saved_cumulative_events;
    set_event_window_start(saved_window_start_step, saved_window_start_time);
  }
  const double write_s = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - write_t0).count();
  if (ok && domain_.rank() == 0) {
    const auto old_precision = std::cout.precision();
    std::cout << "Wrote closed restart: " << path
              << "  (t=" << clock_.time << "s step=" << clock_.step_count
              << " write_s=" << std::fixed << std::setprecision(3) << write_s
              << ")\n"
              << std::flush;
    std::cout.unsetf(std::ios_base::floatfield);
    std::cout.precision(old_precision);
  } else if (!ok && domain_.rank() == 0) {
    const auto old_precision = std::cerr.precision();
    std::cerr << "Closed restart failed: " << path
              << "  (write_s=" << std::fixed << std::setprecision(3) << write_s
              << ")\n"
              << std::flush;
    std::cerr.unsetf(std::ios_base::floatfield);
    std::cerr.precision(old_precision);
  }
}

std::vector<std::string> Simulation::fix_names() const {
  std::vector<std::string> names;
  names.reserve(fixes_.size());
  for (const auto& fix : fixes_) {
    names.push_back(fix->name());
  }
  return names;
}

Real Simulation::compute_adaptive_dt() const {
  if (!cfg_.adaptive_dt.enabled) return cfg_.time.bio_dt;

  Real dt = cfg_.adaptive_dt.max;

  // Growth rate constraint: mu_max * dt < growth_limit
  if (mpi_ghost_.stats.global_max_abs_mu > 0) {
    dt = std::min(
        dt, cfg_.adaptive_dt.growth_limit / mpi_ghost_.stats.global_max_abs_mu);
  }

  // SOS cascade constraint: reduce dt during active lysis
  if (mpi_ghost_.stats.global_sos_count > 5)  dt = std::min(dt, 10.0);
  if (mpi_ghost_.stats.global_sos_count > 20) dt = std::min(dt, 2.0);

  // Agent density constraint
  const Real density = global_density_cells_per_mL(
      domain_, mpi_ghost_.stats.global_agent_count);
  // 1e15 cells/m^3 is 1e9 cells/mL.
  if (constexpr Real kDensityLimitCellsPerML = 1.0e9;
      density > kDensityLimitCellsPerML) {
    dt = std::min(dt, 10.0);
  }

  // Apply safety factor and bounds
  dt *= cfg_.adaptive_dt.safety;
  dt = std::clamp(dt, cfg_.adaptive_dt.min, cfg_.adaptive_dt.max);
  return dt;
}

void Simulation::print_step_profile() const {
  if (step_profile_.step_count <= 0) return;

  const int n = step_profile_.step_count;
  const double inv = 1.0 / static_cast<double>(n);
  const double total = step_profile_.total_s() * inv;

  std::cout << "Step profile (mean wall time per step, s):\n"
            << "  ghost_exchange=" << step_profile_.ghost_exchange_s * inv << "\n"
            << "  spatial_hash=" << step_profile_.spatial_hash_s * inv << "\n"
            << "  biology=" << step_profile_.biology_s * inv << "\n"
            << "  chemistry=" << step_profile_.chemistry_s * inv << "\n"
            << "  physics=" << step_profile_.physics_s * inv << "\n"
            << "  mpi_migrate=" << step_profile_.mpi_migrate_s * inv << "\n"
            << "  cleanup=" << step_profile_.cleanup_s * inv << "\n"
            << "  gpu_h2d=" << step_profile_.gpu_h2d_s * inv << "\n"
            << "  gpu_d2h=" << step_profile_.gpu_d2h_s * inv << "\n"
            << "  gpu_h2d_bytes_total=" << step_profile_.gpu_h2d_bytes << "\n"
            << "  gpu_d2h_bytes_total=" << step_profile_.gpu_d2h_bytes << "\n"
            << "  gpu_h2d_calls_total=" << step_profile_.gpu_h2d_calls << "\n"
            << "  gpu_d2h_calls_total=" << step_profile_.gpu_d2h_calls << "\n"
            << "  gpu_pinned_staging_active="
            << (step_profile_.gpu_pinned_staging_active ? 1 : 0) << "\n"
            << "  gpu_slab_x_roundtrip="
            << step_profile_.gpu_slab_x_roundtrip_s * inv << "\n"
            << "  mpi_reaction_reduce=" << step_profile_.mpi_reaction_reduce_s * inv << "\n"
            << "  hdf5=" << step_profile_.hdf5_s * inv << "\n"
            << "  total=" << total << "\n";
  auto sites = step_profile_.gpu_transfer_sites;
  std::ranges::sort(sites, [](const auto& lhs, const auto& rhs) {
    const auto lhs_bytes = lhs.h2d_bytes + lhs.d2h_bytes;
    if (const auto rhs_bytes = rhs.h2d_bytes + rhs.d2h_bytes;
        lhs_bytes != rhs_bytes) {
      return lhs_bytes > rhs_bytes;
    }
    return lhs.label < rhs.label;
  });
  for (const auto& site : sites) {
    std::cout << "  gpu_transfer_site label=" << site.label
              << " h2d_s=" << site.h2d_s
              << " d2h_s=" << site.d2h_s
              << " h2d_bytes=" << site.h2d_bytes
              << " d2h_bytes=" << site.d2h_bytes
              << " h2d_calls=" << site.h2d_calls
              << " d2h_calls=" << site.d2h_calls << "\n";
  }
  std::cout << "PROFILE_CSV steps=" << n
            << " ghost_s=" << step_profile_.ghost_exchange_s * inv
            << " hash_s=" << step_profile_.spatial_hash_s * inv
            << " biology_s=" << step_profile_.biology_s * inv
            << " chemistry_s=" << step_profile_.chemistry_s * inv
            << " physics_s=" << step_profile_.physics_s * inv
            << " mpi_s=" << step_profile_.mpi_migrate_s * inv
            << " cleanup_s=" << step_profile_.cleanup_s * inv
            << " gpu_h2d_s=" << step_profile_.gpu_h2d_s * inv
            << " gpu_d2h_s=" << step_profile_.gpu_d2h_s * inv
            << " gpu_h2d_bytes_total=" << step_profile_.gpu_h2d_bytes
            << " gpu_d2h_bytes_total=" << step_profile_.gpu_d2h_bytes
            << " gpu_h2d_calls_total=" << step_profile_.gpu_h2d_calls
            << " gpu_d2h_calls_total=" << step_profile_.gpu_d2h_calls
            << " gpu_pinned_staging_active="
            << (step_profile_.gpu_pinned_staging_active ? 1 : 0)
            << " gpu_slab_x_roundtrip_s="
            << step_profile_.gpu_slab_x_roundtrip_s * inv
            << " mpi_reaction_reduce_s=" << step_profile_.mpi_reaction_reduce_s * inv
            << " hdf5_s=" << step_profile_.hdf5_s * inv
            << " total_s=" << total
            << " agents=" << mpi_ghost_.stats.global_agent_count
            << " ranks=" << domain_.nprocs()
            << "\n"
            << std::flush;
}

namespace {
constexpr Int kPopulationStopThreshold = 1;

// Progress line fields parsed by deploy/aws/entry.sh into status.json.
}  // namespace

ProgressMetrics calculate_progress_metrics(Real sim_time,
                                           Real attempt_sim_time,
                                           Real total_time,
                                           double wall_elapsed_s) {
  ProgressMetrics metrics;
  metrics.pct = (total_time > 0.0) ? (100.0 * sim_time / total_time) : 0.0;
  metrics.rate = (wall_elapsed_s > 0.0)
                     ? static_cast<double>(attempt_sim_time) / wall_elapsed_s
                     : 0.0;
  if (metrics.rate > 0.0 && total_time > sim_time) {
    metrics.eta_s = static_cast<double>(total_time - sim_time) / metrics.rate;
  }
  return metrics;
}

namespace {
struct ProgressLineData {
  Int step_count;
  Real sim_time;
  Real dt;
  Int global_agents;
  Real global_density;
  Int local_agents;
  Real mu_avg;
  Real total_time;
  Real attempt_sim_time;
  double wall_elapsed_s;
};

void print_progress_line(const ProgressLineData& data) {
  const ProgressMetrics metrics =
      calculate_progress_metrics(data.sim_time, data.attempt_sim_time,
                                 data.total_time, data.wall_elapsed_s);
  std::cout << "Step " << data.step_count
            << "  t=" << data.sim_time << "s"
            << "  dt=" << std::setprecision(3) << data.dt << "s"
            << "  global_agents=" << data.global_agents
            << "  density_cells_per_mL=" << data.global_density
            << "  local_agents=" << data.local_agents
            << "  mu_avg=" << data.mu_avg
            << "  pct=" << std::setprecision(4) << metrics.pct
            << "  rate=" << std::setprecision(4) << metrics.rate
            << "  eta_s=" << std::setprecision(0) << std::fixed
            << metrics.eta_s
            << "\n" << std::flush;
  std::cout.unsetf(std::ios_base::floatfield);
}

void print_heartbeat_line(Int step_count, Real sim_time, double wall_elapsed_s) {
  std::cout << "Heartbeat step=" << step_count
            << "  t=" << sim_time << "s"
            << "  wall_elapsed_s=" << wall_elapsed_s
            << "\n" << std::flush;
}
}  // namespace

void Simulation::write_hdf5_step(Real dt) {
  if (!hdf5_.is_enabled()) return;
  if (qssa_.agent_sampling() && hdf5_.grid_output_due(clock_.step_count)
      && !bacteriocin_.grid_materialized) {
    materialize_bacteriocin_fields_for_output();
  }
  const auto hdf5_t0 = std::chrono::steady_clock::now();
  hdf5_.write_step(*this, clock_.step_count, clock_.time, dt);
  if (cfg_.profile_steps) {
    const auto hdf5_t1 = std::chrono::steady_clock::now();
    step_profile_.hdf5_s +=
        std::chrono::duration<double>(hdf5_t1 - hdf5_t0).count();
  }
}

void Simulation::emit_heartbeat(
    const std::chrono::steady_clock::time_point& wall_start,
    const std::chrono::steady_clock::time_point& wall_now,
    std::chrono::steady_clock::time_point& next_heartbeat,
    bool& heartbeat_emitted) const {
  if (domain_.rank() != 0 ||
      (heartbeat_emitted && wall_now < next_heartbeat)) {
    return;
  }
  const double wall_elapsed_s =
      std::chrono::duration<double>(wall_now - wall_start).count();
  print_heartbeat_line(clock_.step_count, clock_.time, wall_elapsed_s);
  heartbeat_emitted = true;
  next_heartbeat = wall_now + std::chrono::seconds(60);
}

void Simulation::emit_progress_if_due(
    Real dt, const std::chrono::steady_clock::time_point& wall_start,
    Real attempt_start_sim_time,
    const std::chrono::steady_clock::time_point& wall_now) {
  if (clock_.time < clock_.next_output) return;
  if (domain_.rank() == 0) {
    const double wall_elapsed_s =
        std::chrono::duration<double>(wall_now - wall_start).count();
    const ProgressLineData data{
        clock_.step_count,
        clock_.time,
        dt,
        mpi_ghost_.stats.global_agent_count,
        global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count),
        agents_.size(),
        mpi_ghost_.stats.global_mu_avg,
        cfg_.time.total_time,
        clock_.time - attempt_start_sim_time,
        wall_elapsed_s};
    print_progress_line(data);
  }
  clock_.next_output += cfg_.time.output_interval;
}

void Simulation::update_lineage_snapshot_if_due() {
  if (clock_.time < clock_.next_snapshot) return;
  take_lineage_snapshot();
  clock_.next_snapshot += cfg_.time.output_interval;
}

bool Simulation::population_stop(int rank) const {
  if (mpi_ghost_.stats.global_agent_count > kPopulationStopThreshold) {
    return false;
  }
  if (rank == 0) {
    std::cout << "Population stop: " << mpi_ghost_.stats.global_agent_count
              << " cell(s) — ending simulation.\n"
              << std::flush;
  }
  return true;
}

bool Simulation::dysbiosis_threshold_exceeded(int rank) {
  if (cfg_.dysbiosis_threshold <= 0.0) return false;
  const Real density_cells_per_mL =
      global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count);
  if (!dysbiosis_.observe(clock_.time, density_cells_per_mL)) return false;
  if (rank == 0) {
    std::cerr << "DYSBIOSIS THRESHOLD EXCEEDED: "
              << density_cells_per_mL
              << " cells/mL > " << cfg_.dysbiosis_threshold
              << " cells/mL, increasing at "
              << dysbiosis_.density_rate_cells_per_mL_per_s()
              << " cells/mL/s with non-decelerating growth"
              << " — halting simulation.\n"
              << std::flush;
  }
  return true;
}

bool Simulation::closure_violation(std::string& detail) {
  const bool delivery_mode =
      cfg_.fixes.metabolism.uptake_limit == "delivery";
  const bool delivery_gate = cfg_.closure.enforce_delivery_realization
      && delivery_mode && !cfg_.carbon_bulk_chemostat_mode;
  const bool reaction_gate = cfg_.closure.enforce_reaction_clip;
  if (!delivery_gate && !reaction_gate) {
    return false;
  }
  const auto& flux = chem_.flux_accounting();
  bool local_violation = false;

  const auto delivery_failure = [&](Int species, Int& zero_steps,
                                    Real demand, Real realized,
                                    std::string_view species_name) {
    if (!delivery_gate || species < 0) return;
    if (demand > 0.0 && realized == 0.0) {
      ++zero_steps;
    } else {
      zero_steps = 0;
    }
    if (zero_steps > cfg_.closure.zero_realization_grace_steps
        && !local_violation) {
      local_violation = true;
      detail = std::format(
          "species={} step={} demand={} realized_removal={}",
          species_name, clock_.step_count, demand, realized);
    }
  };

  const auto is_strict_zero_clip_species = [](std::string_view name) {
    return name == species::OXYGEN
        || name == species::CARBON
        || name == species::CARBON2
        || name == species::SIDEROPHORE
        || name == species::IRON
        || name == species::FERRIC_ENTEROBACTIN
        || name == species::VIRION;
  };

  const Int carbon = chem_.find(species::CARBON);
  if (!delivery_gate) {
    zero_realization_steps_ = 0;
  }
  if (carbon >= 0) {
    const Real demand = flux.uptake_demand_for_step(carbon)
        + flux.maintenance_for_step(carbon)
        + flux.maintenance_shortfall_last_step[
            static_cast<size_t>(carbon)];
    const Real realized = flux.agent_uptake_for_step(carbon)
        + flux.maintenance_for_step(carbon);
    delivery_failure(carbon, zero_realization_steps_, demand, realized,
                     species::CARBON);
  }

  const Int carbon2 = chem_.find(species::CARBON2);
  if (!delivery_gate) {
    zero_realization_steps_carbon2_ = 0;
  }
  if (carbon2 >= 0) {
    const Real demand2 = flux.uptake_demand_for_step(carbon2);
    const Real realized2 = flux.agent_uptake_for_step(carbon2);
    delivery_failure(carbon2, zero_realization_steps_carbon2_, demand2,
                     realized2, species::CARBON2);
  }

  if (reaction_gate && !local_violation) {
    constexpr Real kScaleFloor = 1.0e-18;
    for (Int s = 0; s < chem_.num_species(); ++s) {
      const std::string_view species_name = chem_.spec(s).name;
      const Real clip = std::abs(flux.reaction_clip_for_step(s));
      if (is_strict_zero_clip_species(species_name)) {
        if (clip > 0.0) {
          local_violation = true;
          detail = std::format(
              "species={} step={} reaction_clip={} tolerance=0 (strict-zero)",
              species_name, clock_.step_count, clip);
          break;
        }
        continue;
      }
      const Real scale_s = std::max({
          std::abs(flux.boundary_for_step(s)),
          std::abs(flux.gradient_source_for_step(s)),
          std::abs(flux.vbf_source_for_step(s)),
          std::abs(flux.vbf_sink_for_step(s)),
          std::abs(flux.agent_uptake_for_step(s)),
          std::abs(flux.uptake_demand_for_step(s)),
          std::abs(flux.maintenance_for_step(s)),
          kScaleFloor
      });
      const Real tolerance = scale_s <= kScaleFloor
          ? 0.0
          : cfg_.closure.all_species_clip_to_flux_max * scale_s;
      if (clip > tolerance) {
        local_violation = true;
        detail = std::format(
            "species={} step={} reaction_clip={} scale_s={} tolerance={}",
            species_name, clock_.step_count, clip, scale_s, tolerance);
        break;
      }
    }
  }
#ifdef GUTIBM_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (!initialized || finalized) return local_violation;
  int global_violation = local_violation ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &global_violation, 1, MPI_INT, MPI_MAX,
                MPI_COMM_WORLD);
  if (global_violation != 0 && !local_violation) {
    detail = "closure violation reported by another MPI rank";
  }
  return global_violation != 0;
#else
  return local_violation;
#endif
}

int Simulation::run() {
  int rank = domain_.rank();
  Real last_dt = cfg_.time.bio_dt;
  bool stopped_for_population = false;
  dysbiosis_.reset(clock_.time);
  const auto wall_start = std::chrono::steady_clock::now();
  const Real attempt_start_sim_time = clock_.time;
  auto next_heartbeat = wall_start;
  bool heartbeat_emitted = false;

  dysbiosis_.observe(
      clock_.time,
      global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count));

  // Initial snapshot only for fresh runs (not checkpoint resume).
  if (hdf5_.is_enabled() && clock_.step_count == 0) {
    hdf5_.write_step(*this, 0, clock_.time, last_dt);
  }
  if (rank == 0) {
    take_lineage_snapshot();
  }

  stopped_for_population = population_stop(rank);
  termination_cause_ = stopped_for_population
      ? TerminationCause::PopulationStop : TerminationCause::IncompleteUnknown;
  termination_detail_ = stopped_for_population
      ? "population stop threshold reached" : "run in progress";

  while (!stopped_for_population && !dysbiosis_.halted() &&
         clock_.time < cfg_.time.total_time) {
    if (gutibm_stop_requested()) {
      termination_cause_ = TerminationCause::StopRequested;
      termination_detail_ = "stop requested before next timestep";
      break;
    }

    Real dt = compute_adaptive_dt();
    last_dt = dt;

    // Clamp so we don't overshoot total_time
    if (clock_.time + dt > cfg_.time.total_time) dt = cfg_.time.total_time - clock_.time;

    step(dt);

    maybe_write_restart();

    // Persist the triggering step before a closure violation breaks the loop.
    write_hdf5_step(last_dt);

    if (closure_violation(termination_detail_)) {
      termination_cause_ = TerminationCause::ClosureViolation;
      break;
    }

    const auto wall_now = std::chrono::steady_clock::now();
    emit_heartbeat(wall_start, wall_now, next_heartbeat, heartbeat_emitted);

    // Console progress and in-memory lineage snapshots use output_interval (seconds).
    emit_progress_if_due(dt, wall_start, attempt_start_sim_time, wall_now);

    // Lineage snapshots
    update_lineage_snapshot_if_due();

    stopped_for_population = population_stop(rank);
    if (!stopped_for_population) {
      const bool halted_for_dysbiosis = dysbiosis_threshold_exceeded(rank);
      if (halted_for_dysbiosis) {
        termination_cause_ = TerminationCause::DysbiosisGuard;
        termination_detail_ = "dysbiosis guard threshold exceeded";
      }
      if (halted_for_dysbiosis && hdf5_.is_enabled()) {
        hdf5_.write_halt_metadata(*this, clock_.step_count);
      }
    } else {
      termination_cause_ = TerminationCause::PopulationStop;
      termination_detail_ = "population stop threshold reached";
    }
  }

  if (termination_cause_ == TerminationCause::IncompleteUnknown) {
    if (clock_.time >= cfg_.time.total_time) {
      termination_cause_ = TerminationCause::HorizonReached;
      termination_detail_ = "requested simulation horizon reached";
    } else if (dysbiosis_.halted()) {
      termination_cause_ = TerminationCause::DysbiosisGuard;
      termination_detail_ = "dysbiosis guard threshold exceeded";
    }
  }

  // Final closed restart so Spot/SIGTERM/early-exit still leaves a usable artifact.
  if (const bool already_checkpointed = cfg_.restart.interval_steps > 0
          && clock_.step_count % cfg_.restart.interval_steps == 0;
      cfg_.restart.enabled && clock_.step_count > 0
      && (dysbiosis_.halted() || !already_checkpointed)) {
    write_restart_now();
  }

  termination_wall_seconds_ = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - wall_start).count();
  finalize_neumann_image_series_stats();
  if (rank == 0) {
    const auto& chemical = chemical_field();
    const auto& flux = chemical.flux_accounting();
    for (Int species = 0; species < chemical.num_species(); ++species) {
      const auto index = static_cast<size_t>(species);
      const Real negative_events =
          flux.negative_delivery_events_cumulative[index]
          + flux.negative_delivery_events_interval[index];
      const Real negative_mass =
          flux.negative_delivery_mass_cumulative[index]
          + flux.negative_delivery_mass_interval[index];
      if (negative_events > 0.0 || negative_mass > 0.0) {
        std::cerr << "Warning: delivery species "
                  << chemical.spec(species).name
                  << " had " << negative_events
                  << " negative-concentration excursion events across "
                     "directional delivery solves, creating "
                  << negative_mass << " mol via its sink term\n";
      }
    }
  }
  if (hdf5_.is_enabled()) {
    hdf5_.write_run_termination(*this, clock_.step_count, clock_.time);
  }
  hdf5_.finalize();

  if (rank == 0) {
    Real retention = lineage_.resident_retention(cfg_.time.total_time * 0.5);
    const auto cause = termination_cause_name(termination_cause_);
    const bool complete = termination_cause_ == TerminationCause::HorizonReached;
    const std::string detail = complete
        ? "" : "  detail=" + termination_detail_;
    std::cout << "\nSimulation " << (complete ? "complete" : "ended early")
              << ": cause=" << cause
              << "  reached_time=" << clock_.time
              << "s  requested_time=" << cfg_.time.total_time
              << "s  step=" << clock_.step_count << detail << "\n"
              << "  Final global agents: " << mpi_ghost_.stats.global_agent_count << "\n"
              << "  Final global density: "
              << global_density_cells_per_mL(domain_, mpi_ghost_.stats.global_agent_count)
              << " cells/mL\n"
              << "  Steps taken: " << clock_.step_count << "\n"
              << "  Resident retention: " << retention * 100.0 << "%\n"
              << "  Dominant lineage: " << lineage_.dominant_lineage() << "\n"
              << std::flush;
    if (cfg_.profile_steps) {
      print_step_profile();
    }
  }
  return termination_cause_ == TerminationCause::ClosureViolation ? 1 : 0;
}

void Simulation::finalize_neumann_image_series_stats() {
  const uint64_t local_hits = qssa_.gf().image_series_cap_hits();
  const uint64_t local_low_screening =
      qssa_.gf().low_screening_evaluations();
  const uint64_t local_drift_envelope =
      qssa_.gf().drift_envelope_evaluations();
  const uint64_t local_drift_modal =
      qssa_.gf().drift_modal_evaluations();
  const uint64_t local_peclet_dispatched =
      qssa_.gf().peclet_auto_dispatched_sources();
  const uint64_t local_negative_count =
      qssa_.gf().negative_field_count();
  const Real local_most_negative = qssa_.gf().most_negative_field();
  const uint64_t local_kernel_evaluations =
      qssa_.gf().kernel_evaluations();
#ifdef GUTIBM_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (!initialized || finalized) {
    neumann_image_series_cap_hits_ = local_hits;
    neumann_low_screening_evaluations_ = local_low_screening;
    neumann_drift_envelope_evaluations_ = local_drift_envelope;
    neumann_drift_modal_evaluations_ = local_drift_modal;
    neumann_peclet_auto_dispatched_sources_ = local_peclet_dispatched;
    neumann_negative_field_count_ = local_negative_count;
    neumann_most_negative_field_ = local_most_negative;
    green_function_kernel_evaluations_ = local_kernel_evaluations;
    return;
  }
  unsigned long long global_hits = 0;
  unsigned long long global_low_screening = 0;
  unsigned long long global_drift_envelope = 0;
  unsigned long long global_drift_modal = 0;
  unsigned long long global_peclet_dispatched = 0;
  unsigned long long global_negative_count = 0;
  unsigned long long global_kernel_evaluations = 0;
  const auto local_value =
      static_cast<unsigned long long>(local_hits);
  const auto local_kernel_value =
      static_cast<unsigned long long>(local_kernel_evaluations);
  const auto local_low_screening_value =
      static_cast<unsigned long long>(local_low_screening);
  const auto local_drift_envelope_value =
      static_cast<unsigned long long>(local_drift_envelope);
  const auto local_drift_modal_value =
      static_cast<unsigned long long>(local_drift_modal);
  const auto local_peclet_dispatched_value =
      static_cast<unsigned long long>(local_peclet_dispatched);
  const auto local_negative_count_value =
      static_cast<unsigned long long>(local_negative_count);
  MPI_Allreduce(&local_value, &global_hits, 1, MPI_UNSIGNED_LONG_LONG,
                MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_low_screening_value, &global_low_screening, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_drift_envelope_value, &global_drift_envelope, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_drift_modal_value, &global_drift_modal, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_peclet_dispatched_value, &global_peclet_dispatched, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_negative_count_value, &global_negative_count, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  Real global_most_negative = 0.0;
  MPI_Allreduce(&local_most_negative, &global_most_negative, 1, MPI_DOUBLE,
                MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&local_kernel_value, &global_kernel_evaluations, 1,
                MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  neumann_image_series_cap_hits_ = static_cast<uint64_t>(global_hits);
  neumann_low_screening_evaluations_ =
      static_cast<uint64_t>(global_low_screening);
  neumann_drift_envelope_evaluations_ =
      static_cast<uint64_t>(global_drift_envelope);
  neumann_drift_modal_evaluations_ =
      static_cast<uint64_t>(global_drift_modal);
  neumann_peclet_auto_dispatched_sources_ =
      static_cast<uint64_t>(global_peclet_dispatched);
  neumann_negative_field_count_ =
      static_cast<uint64_t>(global_negative_count);
  neumann_most_negative_field_ = global_most_negative;
  green_function_kernel_evaluations_ =
      static_cast<uint64_t>(global_kernel_evaluations);
#else
  neumann_image_series_cap_hits_ = local_hits;
  neumann_low_screening_evaluations_ = local_low_screening;
  neumann_drift_envelope_evaluations_ = local_drift_envelope;
  neumann_drift_modal_evaluations_ = local_drift_modal;
  neumann_peclet_auto_dispatched_sources_ = local_peclet_dispatched;
  neumann_negative_field_count_ = local_negative_count;
  neumann_most_negative_field_ = local_most_negative;
  green_function_kernel_evaluations_ = local_kernel_evaluations;
#endif
  if (domain_.rank() == 0 && neumann_image_series_cap_hits_ != 0) {
    std::cerr << "Warning: Neumann image series reached its configured "
                 "shell budget (M_MAX="
              << neumann::kMaxImageShells << ", low-screening fallback="
              << neumann::kLowScreeningShells << ") on "
              << neumann_image_series_cap_hits_
              << " evaluations; bounded QSSA steady state may be "
                 "under-resolved\n";
  }
  if (domain_.rank() == 0 && neumann_negative_field_count_ != 0) {
    std::cerr << "Warning: Neumann/Robin field was negative before clipping "
              << neumann_negative_field_count_ << " times; most negative="
              << neumann_most_negative_field_ << "\n";
  }
}

void Simulation::capture_robin_provenance_baseline() {
  const auto& table_cache = robin::global_table_cache();
  robin_tables_built_baseline_ = table_cache.tables_built();
  robin_table_evictions_baseline_ = table_cache.table_evictions();
  robin_table_identity_baseline_ = table_cache.built_identity();
}

uint64_t Simulation::robin_tables_built() const {
  return robin::global_table_cache().tables_built()
      - robin_tables_built_baseline_;
}

uint64_t Simulation::robin_table_evictions() const {
  return robin::global_table_cache().table_evictions()
      - robin_table_evictions_baseline_;
}

std::string Simulation::robin_table_hash() const {
  const uint64_t identity = robin::global_table_cache().built_identity()
      ^ robin_table_identity_baseline_;
  return robin::format_identity_hash(identity);
}

void Simulation::step(Real dt) {
  bacteriocin_.fields_current = false;
  bacteriocin_.grid_materialized = false;
  if (cfg_.profile_steps) {
    gpu_transfer_profile_set_enabled(gpu_.active);
  }

  StepProfiler profiler(cfg_.profile_steps);
  profiler.start();

  for (Agent& a : agents_) {
    a.flags.just_divided = false;
  }

  // Update advection time for peristaltic oscillation
  advection_.set_time(clock_.time);

  // Pre-step: clear ghosts from previous step
  clear_ghost_agents();
  const auto& immigration = cfg_.immigration;
  immigration_.inject(
      immigration, clock_.step_count, dt, agents_, domain_,
      [this](const Vec3& position) {
        const auto& strain = cfg_.initial_strains[static_cast<size_t>(
            cfg_.immigration.strain_index)];
        agents_.push_back(create_strain_agent(strain, position));
        ++event_ledger_.step_events.immigrations;
      });
  if (gpu_.active) {
    gpu_.chem.zero_reactions_on_device();
  }
  chem_.zero_reactions();

  // Reversible saturating mucosal adhesion (stateless SplitMix64, rank-invariant)
  apply_mucosal_adhesion(dt);

  // Exchange ghost agents for cross-boundary neighbor queries
  exchange_ghost_agents();
  profiler.lap(step_profile_.ghost_exchange_s);

  // Chemistry changed owned concentrations in the previous step; refresh the
  // halos before any ghost-agent or gradient/stencil read in biology, and
  // before the device mirror is uploaded.
  chem_.exchange_concentration_halos();

  if (gpu_.active) {
    GpuTransferSite agent_site("step_agents");
    gpu_.agents.sync_from_host(agents_);
    {
      GpuTransferSite concentration_site("step_conc_upload");
      gpu_.chem.sync_concentrations_to_device(chem_);
    }
#ifdef GUTIBM_CUDA
    gpu::launch_grid_coupling_kernel(
        gpu_.agents.x(), gpu_.agents.y(), gpu_.agents.z(),
        gpu_.agents.grid_cell(), gpu_.agents.state(),
        domain_.lo()[0], domain_.lo()[1], domain_.lo()[2],
        domain_.dx_x(), domain_.dx_y(), domain_.dx_z(),
        domain_.nx(), domain_.ny(), domain_.nz(),
        agents_.size(), gpu_compute_stream());
    gpu_sync_compute();
    gpu_check_error("grid_coupling_kernel");
    gpu_.agents.sync_to_host(agents_);
#endif
  }

  rebuild_spatial_hash();
  update_grid_coupling();
  profiler.lap(step_profile_.spatial_hash_s);

  for (const auto& fix : fixes_) {
    fix->pre_step(dt);
  }

  // 1. Biology module (uses ghost agents for neighbor interactions)
  module_biology(dt);
  profiler.lap(step_profile_.biology_s);

  // Clear ghosts before physics to avoid moving them
  clear_ghost_agents();
  rebuild_spatial_hash();
  update_grid_coupling();

  // 2. Chemistry module (QSSA, instantaneous)
  module_chemistry(dt);
  profiler.lap(step_profile_.chemistry_s);
  for (const auto& fix : fixes_) {
    fix->post_chemistry(dt);
  }
  chem_.debug_report_step(domain_);

  // 3. Physics module (advection + mechanics)
  module_physics(dt);
  profiler.lap(step_profile_.physics_s);

  // Post-step
  for (const auto& fix : fixes_) {
    fix->post_step(dt);
  }

  // Optional global spatial position mixing (COL-06: Kerr 2002 mixed control).
  if (cfg_.culture_mix_positions_each_step) {
    mix_agent_positions();
  }

  // Migrate agents that crossed slab boundaries
  migrate_agents();
  profiler.lap(step_profile_.mpi_migrate_s);

  // Spec 13 Layer-2 hook: post-migration, pre-washout/cleanup.
  if (late_step_hook_) {
    late_step_hook_();
  }

  // Cleanup
  apply_culture_dilution(dt);
  apply_outer_mucus_turnover(dt);
  check_washout();
  remove_dead_agents();

  // Mixing and washout change agent order and positions. Refresh nuclease
  // samples so the next biology step's SOS induction reads the post-mix
  // exposure for the cells that now occupy each local index.
  if (cfg_.culture_mix_positions_each_step
      && bacteriocin_fields_have_consumers()) {
    bacteriocin_.fields_current = false;
    update_bacteriocin_fields();
  }

  // Compute global statistics
  allreduce_global_stats();
  profiler.lap(step_profile_.cleanup_s);

  if (cfg_.profile_steps) {
    step_profile_.step_count++;
    const GpuTransferProfile xfer = gpu_transfer_profile_snapshot();
    const auto sites = gpu_transfer_site_profiles();
    step_profile_.gpu_h2d_s += xfer.h2d_s;
    step_profile_.gpu_d2h_s += xfer.d2h_s;
    step_profile_.gpu_h2d_bytes += xfer.h2d_bytes;
    step_profile_.gpu_d2h_bytes += xfer.d2h_bytes;
    step_profile_.gpu_h2d_calls += xfer.h2d_calls;
    step_profile_.gpu_d2h_calls += xfer.d2h_calls;
    step_profile_.gpu_pinned_staging_active =
        step_profile_.gpu_pinned_staging_active
        || xfer.pinned_staging_active
        || gpu_transfer_pinned_staging_active();
    for (const auto& site : sites) {
      const auto existing = std::ranges::find_if(
          step_profile_.gpu_transfer_sites,
          [&site](const auto& value) { return value.label == site.label; });
      if (existing == step_profile_.gpu_transfer_sites.end()) {
        step_profile_.gpu_transfer_sites.push_back(site);
        continue;
      }
      existing->h2d_s += site.h2d_s;
      existing->d2h_s += site.d2h_s;
      existing->h2d_bytes += site.h2d_bytes;
      existing->d2h_bytes += site.d2h_bytes;
      existing->h2d_calls += site.h2d_calls;
      existing->d2h_calls += site.d2h_calls;
    }
    step_profile_.gpu_slab_x_roundtrip_s += xfer.slab_x_roundtrip_s;
    gpu_transfer_profile_reset();
  }

  clock_.time += dt;
  clock_.step_count++;
}

bool Simulation::bacteriocin_fields_have_consumers() const {
  return cfg_.fixes.receptor.kill_rate_colicin > 0.0
      || cfg_.fixes.receptor.kill_rate_microcin > 0.0
      || cfg_.fixes.bacteriocin.sos_cross_induction_rate_per_occ > 0.0
      || (cfg_.prophage.enabled && cfg_.prophage.nuclease_damage_weight > 0.0)
      || cfg_.hdf5.schedule.grid > 0;
}

void Simulation::update_bacteriocin_fields() {
  if (bacteriocin_.fields_current) return;

  prune_toxin_bursts(clock_.time);

  ChemicalFieldGpu* chem_gpu_ptr = gpu_.active ? &gpu_.chem : nullptr;
  const bool materialize_grid =
      hdf5_.grid_output_due(clock_.step_count + 1);
  const Real coupled_dilution_rate =
      (cfg_.fixes.bacteriocin.couple_dilution_washout
       && cfg_.culture_dilution_rate > 0.0)
      ? cfg_.culture_dilution_rate
      : 0.0;
  const ExogenousToxinBackground exogenous_bg =
      evaluate_exogenous_bacteriocin_background(
          cfg_.fixes.bacteriocin, clock_.time, cfg_.culture_dilution_rate);
  qssa_.solve_all_bacteriocin_fields(
      agents_, bacteriocin_.bursts, clock_.time, cfg_.chem_env.protease,
      advection_, chem_, chem_gpu_ptr, materialize_grid,
      coupled_dilution_rate, exogenous_bg);
  bacteriocin_.fields_current = true;
  bacteriocin_.grid_materialized = materialize_grid;
}

Simulation::BacteriocinOutputSnapshot
Simulation::snapshot_bacteriocin_output_state() const {
  BacteriocinOutputSnapshot snap;
  if (!qssa_.agent_sampling()) return snap;
  snap.active = true;
  snap.bursts = bacteriocin_.bursts;
  snap.fields_current = bacteriocin_.fields_current;
  snap.grid_materialized = bacteriocin_.grid_materialized;
  snap.qssa_samples = qssa_.snapshot_sampled_fields();

  auto save_species = [this, &snap](Int idx) {
    if (idx < 0) return;
    for (const auto& [saved_idx, _] : snap.toxin_grids) {
      if (saved_idx == idx) return;
    }
    snap.toxin_grids.emplace_back(idx, chem_.raw_species_concentration(idx));
    snap.toxin_host_dirty.emplace_back(idx, chem_.host_conc_dirty(idx));
  };
  for (const ReceptorType target : species::BACTERIOCIN_RECEPTOR_TARGETS) {
    if (const char* name = species::bacteriocin_species_for(target);
        name != nullptr) {
      save_species(chem_.find(name));
    }
  }
  save_species(chem_.find(species::BACTERIOCIN_LUMPED));
  return snap;
}

void Simulation::restore_bacteriocin_sampled_state(
    const BacteriocinOutputSnapshot& snap) {
  if (!snap.active) return;
  bacteriocin_.bursts = snap.bursts;
  qssa_.restore_sampled_fields(snap.qssa_samples);
}

void Simulation::restore_bacteriocin_output_state(
    BacteriocinOutputSnapshot&& snap) {
  if (!snap.active) return;
  bacteriocin_.bursts = std::move(snap.bursts);
  bacteriocin_.fields_current = snap.fields_current;
  bacteriocin_.grid_materialized = snap.grid_materialized;
  qssa_.restore_sampled_fields(std::move(snap.qssa_samples));
  for (size_t i = 0; i < snap.toxin_grids.size(); ++i) {
    const Int idx = snap.toxin_grids[i].first;
    chem_.raw_mutable_species_concentration(idx) =
        std::move(snap.toxin_grids[i].second);
    if (snap.toxin_host_dirty[i].second) {
      chem_.mark_host_conc_dirty(idx);
    } else {
      chem_.clear_host_conc_dirty(idx);
    }
  }
}

void Simulation::materialize_bacteriocin_fields_for_output() {
  if (!qssa_.agent_sampling()) return;
  prune_toxin_bursts(clock_.time);
  ChemicalFieldGpu* chem_gpu_ptr = gpu_.active ? &gpu_.chem : nullptr;
  const Real coupled_dilution_rate =
      (cfg_.fixes.bacteriocin.couple_dilution_washout
       && cfg_.culture_dilution_rate > 0.0)
      ? cfg_.culture_dilution_rate
      : 0.0;
  const ExogenousToxinBackground exogenous_bg =
      evaluate_exogenous_bacteriocin_background(
          cfg_.fixes.bacteriocin, clock_.time, cfg_.culture_dilution_rate);
  qssa_.solve_all_bacteriocin_fields(
      agents_, bacteriocin_.bursts, clock_.time, cfg_.chem_env.protease,
      advection_, chem_, chem_gpu_ptr, true, coupled_dilution_rate,
      exogenous_bg);
  bacteriocin_.fields_current = true;
  bacteriocin_.grid_materialized = true;
}

void Simulation::module_biology(Real dt) {
  for (const auto& fix : fixes_) {
    // Receptor killing and DNA-damage prophage induction read the current-step
    // bacteriocin/nuclease fields; deposit active sources before either runs.
    if (bacteriocin_fields_have_consumers()
        && (fix->name() == "receptor"
            || (cfg_.prophage.enabled && fix->name() == "prophage"))) {
      update_bacteriocin_fields();
    }
    fix->compute(dt);
  }
}

void Simulation::module_chemistry(Real dt) {
  if (bacteriocin_fields_have_consumers()) {
    update_bacteriocin_fields();
  } else {
    // A carriage-matched kill-null still lyses and releases burst inventory,
    // but no dynamic consumer reads those fields. Keep retiring expired source
    // metadata without paying the toxin-transport solve.
    prune_toxin_bursts(clock_.time);
  }

  ChemistryPipelineInput pipeline{
      .gpu_active = gpu_.active,
      .delivery_mode = cfg_.fixes.metabolism.uptake_limit_mode
          == UptakeLimitMode::Delivery,
      .bulk_chemostat_mode = cfg_.carbon_bulk_chemostat_mode,
      .agents_gpu = gpu_.agents,
      .chem_gpu = gpu_.chem,
      .chem = chem_,
      .domain = domain_,
      .vbf = vbf_,
      .qssa = qssa_,
      .agents = agents_,
      .oxygen = cfg_.chem_env.oxygen,
      .acetate = cfg_.chem_env.acetate,
      .mucin = cfg_.chem_env.mucin,
      .num_agents = agents_.size(),
      .flux_accounting = chem_.flux_accounting(),
      .step_profile = cfg_.profile_steps ? &step_profile_ : nullptr,
  };
  const ChemistryPipelineResult result =
      run_chemistry_pipeline(pipeline, dt);
  chemistry_host_diffusion_seen_ |= !result.diffusion_on_gpu;
  chemistry_device_diffusion_seen_ |= result.diffusion_on_gpu;
  chemistry_device_delivery_seen_ |= result.delivery_on_gpu;
  chemistry_delivery_host_forced_ |=
      result.delivery_chemistry_host_forced;
}

const char* Simulation::chemistry_placement() const {
  if (chemistry_device_delivery_seen_) {
    return chemistry_host_diffusion_seen_ ? "mixed" : "device_delivery";
  }
  if (chemistry_device_diffusion_seen_) {
    return chemistry_host_diffusion_seen_ ? "mixed" : "device";
  }
  if (chemistry_delivery_host_forced_) {
    return "host_forced_delivery";
  }
  return "host";
}

void Simulation::reset_chemistry_placement() {
  chemistry_host_diffusion_seen_ = false;
  chemistry_device_diffusion_seen_ = false;
  chemistry_device_delivery_seen_ = false;
  chemistry_delivery_host_forced_ = false;
}

namespace {
std::vector<Real> snapshot_agent_z(const AgentPool& agents) {
  std::vector prev_z(static_cast<size_t>(agents.size()), Real{0.0});
  for (Int i = 0; i < agents.size(); ++i) {
    prev_z[static_cast<size_t>(i)] = agents[i].x[2];
  }
  return prev_z;
}
}  // namespace

void Simulation::apply_mucus_dualzone_barrier(
    const std::vector<Real>& prev_z) {
  if (!cfg_.mucus_dualzone.enabled) return;
  const Real z_barrier =
      domain_.lo()[2] + cfg_.mucus_dualzone.inner_thickness_m;
  const Real z_cap = std::max(z_barrier, domain_.hi()[2] - 1.0e-12);
  const Real alpha_in = cfg_.mucus_dualzone.inner_penetration;
  const Int count = std::min(static_cast<Int>(prev_z.size()), agents_.size());
  for (Int i = 0; i < count; ++i) {
    Agent& agent = agents_[i];
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.flags.in_crypt) {
      continue;
    }
    if (prev_z[static_cast<size_t>(i)] >= z_barrier && agent.x[2] < z_barrier
        && !rng_.bernoulli(alpha_in)) {
      const Real reflected = z_barrier + (z_barrier - agent.x[2]);
      agent.x[2] = std::min(reflected, z_cap);
    }
  }
}

Real Simulation::effective_adhesion_binding_depth() const {
  const auto& adhesion = cfg_.mucosal_adhesion;
  if (adhesion.resolved_binding_zone_depth_m > 0.0) {
    return adhesion.resolved_binding_zone_depth_m;
  }
  if (adhesion.binding_zone_mode == "explicit_depth") {
    return adhesion.binding_zone_depth_m;
  }
  if (cfg_.mucus_dualzone.enabled) {
    return cfg_.mucus_dualzone.inner_thickness_m;
  }
  return 0.0;
}

void Simulation::apply_mucosal_adhesion(Real dt) {
  if (!cfg_.mucosal_adhesion.enabled || dt <= 0.0) return;
  const Real z_bind = effective_adhesion_binding_depth();
  if (z_bind <= 0.0) return;

  const Real z_hi_bind = domain_.lo()[2] + z_bind;
  const Real patch_area = (domain_.hi()[0] - domain_.lo()[0])
      * (domain_.hi()[1] - domain_.lo()[1]);
  const Real n_sites =
      cfg_.mucosal_adhesion.site_density_per_m3 * patch_area * z_bind;

  int64_t local_attached = 0;
  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.flags.mucosal_attached) {
      if (a.flags.in_crypt || a.x[2] >= z_hi_bind) {
        a.flags.mucosal_attached = false;
      } else {
        ++local_attached;
      }
    }
  }

  int64_t global_attached = local_attached;
#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    MPI_Allreduce(&local_attached, &global_attached, 1, MPI_INT64_T, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif

  const Real f_free = (n_sites > 0.0)
      ? std::max(0.0, 1.0 - static_cast<Real>(global_attached) / n_sites)
      : 0.0;
  const Real p_off = 1.0 - std::exp(-cfg_.mucosal_adhesion.k_off_per_s * dt);
  const Real p_on =
      1.0 - std::exp(-cfg_.mucosal_adhesion.k_on_per_s * f_free * dt);

  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.flags.in_crypt) {
      a.flags.mucosal_attached = false;
      continue;
    }
    const Real u =
        mucosal_adhesion_uniform(cfg_.seed, clock_.step_count, a.identity.tag);
    if (a.flags.mucosal_attached) {
      if (u < p_off) {
        a.flags.mucosal_attached = false;
      }
    } else if (a.x[2] < z_hi_bind && p_on > 0.0 && u < p_on) {
      a.flags.mucosal_attached = true;
    }
  }
}

void Simulation::module_physics(Real dt) {
  // Crypt migration (stochastic entry/exit) before advection
  crypt_migration(dt);

  std::vector<Real> prev_z =
      cfg_.mucus_dualzone.enabled ? snapshot_agent_z(agents_)
                                  : std::vector<Real>{};

  // Advection pass: each agent independent (read-only on fields)
  #ifdef GUTIBM_OPENMP
  #pragma omp parallel for schedule(static)
  #endif
  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) continue;

    if (!a.flags.mucosal_attached) {
      // Overdamped mechanics: advection and mechanics displacement translate agents.
      advection_.advect(a.x, dt);

      if (cfg_.cell_bio.motility.enabled) {
        a.x[0] += a.motility.step_displacement[0];
        a.x[1] += a.motility.step_displacement[1];
        a.x[2] += a.motility.step_displacement[2];
        a.motility.step_displacement = {0.0, 0.0, 0.0};
      }
    } else if (cfg_.cell_bio.motility.enabled) {
      a.motility.step_displacement = {0.0, 0.0, 0.0};
    }

    if (cfg_.mucosal_retention.enabled && !a.flags.is_ghost) {
      const Real z_rel = std::max(0.0, a.x[2] - domain_.lo()[2]);
      const Real depth = cfg_.mucosal_retention.depth_m;
      if (z_rel < depth) {
        a.x[2] -= cfg_.mucosal_retention.inward_velocity_m_per_s
            * (1.0 - z_rel / depth) * dt;
      }
    }

    // PBC / boundary
    domain_.apply_pbc(a.x);
  }

  if (cfg_.mucus_dualzone.enabled) {
    apply_mucus_dualzone_barrier(prev_z);
    prev_z = snapshot_agent_z(agents_);
  }

  // Mechanical repulsion handled by FixMechanics (registered as a fix)
  for (const auto& fix : fixes_) {
    if (fix->name() == "mechanics") {
      fix->compute(dt);
      break;
    }
  }

  if (cfg_.mucus_dualzone.enabled) {
    apply_mucus_dualzone_barrier(prev_z);
  }

  confine_crypt_residents();

  if (cfg_.mucosal_adhesion.enabled) {
    const Real z_hi_bind = domain_.lo()[2] + effective_adhesion_binding_depth();
    for (Agent& a : agents_) {
      if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
      if (a.flags.mucosal_attached && (a.flags.in_crypt || a.x[2] >= z_hi_bind)) {
        a.flags.mucosal_attached = false;
      }
    }
  }
}

void Simulation::rebuild_spatial_hash() {
  domain_.spatial_hash().clear();
  Int i = 0;
  for (const Agent& a : agents_) {
    if (mechanics_participates(
            to_underlying(a.state), a.timers.death_time, clock_.time,
            cfg_.cell_bio.cdi.enabled ? 1 : 0,
            cfg_.cell_bio.cdi.corpse_persistence)) {
      domain_.spatial_hash().insert(i, a.x);
    }
    ++i;
  }
}

void Simulation::update_grid_coupling() {
  #ifdef GUTIBM_OPENMP
  #pragma omp parallel for schedule(static)
  #endif
  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) continue;

    Int ix = 0;
    Int iy = 0;
    Int iz = 0;
    domain_.pos_to_grid(a.x, ix, iy, iz);
    a.grid_cell = domain_.cell_index(ix, iy, iz);
  }
}

void Simulation::apply_culture_dilution(Real dt) {
  if (cfg_.culture_dilution_rate <= 0.0) return;
  const Real p_remove =
      1.0 - std::exp(-cfg_.culture_dilution_rate * dt);
  for (Agent& agent : agents_) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    if (!rng_.bernoulli(p_remove)) continue;
    agent.state = PhenoState::DEAD;
    ++event_ledger_.step_events.outflow_dilution;
    if (provenance_enabled()) {
      KillProvenanceEvent event;
      event.victim_id = agent.identity.tag;
      event.position = agent.x;
      event.strain = agent.identity.type;
      event.cause = ProvenanceCause::DILUTION;
      record_kill_provenance(event);
    }
    lineage_.record_washout(agent.identity.tag, agent.genome.lineage_id,
                            agent.x);
  }
}

void Simulation::mix_agent_positions() {
  const Vec3& lo = domain_.lo();
  const Vec3& hi = domain_.hi();
  const Int my_rank = domain_.rank();
  // Rank- and step-distinct stream: founder placement draws the same values
  // on every rank, so mixing from rng_ would overlap equal-radius cells.
  RNG mix_rng(mix_positions_seed(cfg_.seed, my_rank, clock_.step_count));

  for (Agent& agent : agents_) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    // Leave luminal departures in place so check_washout can still remove them.
    if (!agent.flags.in_crypt && agent.x[2] >= hi[2]) continue;
    const Real radius = std::max(agent.radius, 0.0);
    for (int d = 0; d < 3; ++d) {
      const Real span = hi[d] - lo[d];
      const Real pad = std::min(radius, 0.5 * span);
      const Real min_coord = lo[d] + pad;
      const Real max_coord = hi[d] - pad;
      Real coord = (max_coord > min_coord)
          ? mix_rng.uniform(min_coord, max_coord)
          : 0.5 * (lo[d] + hi[d]);
      if (span > 0.0 && coord >= hi[d]) {
        coord = std::nextafter(hi[d], lo[d]);
      }
      agent.x[d] = coord;
    }
    agent.v = {0.0, 0.0, 0.0};
    agent.flags.mucosal_attached = false;
    agent.identity.owner_rank = domain_.owner_rank(agent.x);
  }

#ifdef GUTIBM_MPI
  redistribute_agents_by_owner_rank(agents_, domain_, my_rank);
#else
  (void)my_rank;
#endif

  rebuild_spatial_hash();
  update_grid_coupling();
  if (gpu_.active) {
    gpu_.agents.sync_from_host(agents_);
  }
}

void Simulation::apply_outer_mucus_turnover(Real dt) {
  if (!cfg_.mucus_dualzone.enabled
      || cfg_.mucus_dualzone.outer_radial_turnover_per_s <= 0.0
      || dt <= 0.0) {
    return;
  }
  const Real z_barrier =
      domain_.lo()[2] + cfg_.mucus_dualzone.inner_thickness_m;
  const Real p_remove =
      1.0 - std::exp(-cfg_.mucus_dualzone.outer_radial_turnover_per_s * dt);
  for (Agent& agent : agents_) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.flags.in_crypt || agent.flags.mucosal_attached) {
      continue;
    }
    if (agent.x[2] < z_barrier) continue;
    if (!rng_.bernoulli(p_remove)) continue;
    if (departure_hook_) {
      departure_hook_(agent);
    }
    agent.state = PhenoState::DEAD;
    ++event_ledger_.step_events.outflow_boundary;
    if (provenance_enabled()) {
      KillProvenanceEvent event;
      event.victim_id = agent.identity.tag;
      event.position = agent.x;
      event.strain = agent.identity.type;
      event.cause = ProvenanceCause::BOUNDARY;
      record_kill_provenance(event);
    }
    lineage_.record_washout(agent.identity.tag, agent.genome.lineage_id,
                            agent.x);
  }
}

void Simulation::check_washout() {
  // Agents that have been advected past the luminal boundary
  // (z > domain_hi) are "washed out"
  Real z_max = domain_.hi()[2];

  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) continue;

    // Agents in crypt refugia bypass washout entirely
    if (a.flags.in_crypt) continue;

    if (a.x[2] >= z_max) {
      // Export before the DEAD mark: the packet copy must carry the
      // departing cell's live phenotype state (the mark is internal
      // bookkeeping for remove_dead_agents, not migrant state).
      if (departure_hook_) {
        departure_hook_(a);  // Spec 13 Layer-2: export before deletion
      }
      a.state = PhenoState::DEAD;
      event_ledger_.step_events.outflow_boundary++;
      if (provenance_enabled()) {
        KillProvenanceEvent event;
        event.victim_id = a.identity.tag;
        event.position = a.x;
        event.strain = a.identity.type;
        event.cause = ProvenanceCause::BOUNDARY;
        record_kill_provenance(event);
      }
      lineage_.record_washout(a.identity.tag, a.genome.lineage_id, a.x);
      continue;
    }

    if (cfg_.advection.washout_trap == WashoutTrapMode::IMPOSED) {
      // The imposed variant removes cells before transport reaches the lumen.
      Real gamma = advection_.washout_rate(a.x[2]);
      if (a.mu_realized < gamma) {
        if (departure_hook_) {
          departure_hook_(a);  // Spec 13 Layer-2: export before deletion
        }
        a.state = PhenoState::DEAD;
        event_ledger_.step_events.outflow_washout++;
        if (provenance_enabled()) {
          KillProvenanceEvent event;
          event.victim_id = a.identity.tag;
          event.position = a.x;
          event.strain = a.identity.type;
          event.cause = ProvenanceCause::WASHOUT;
          record_kill_provenance(event);
        }
        lineage_.record_washout(a.identity.tag, a.genome.lineage_id, a.x);
      }
    }
  }
}

void Simulation::confine_crypt_residents() {
  if (!cfg_.advection.crypts_enabled) return;
  const Real z_min = domain_.lo()[2];
  const Real depth = cfg_.advection.crypt_depth;
  if (!(depth > 0.0)) return;
  const Real boundary = z_min + depth;
  const Real epsilon = depth * 0.01;
  const Real z_upper = std::max(z_min, boundary - epsilon);
  for (Agent& agent : agents_) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || !agent.flags.in_crypt) {
      continue;
    }
    agent.x[2] = std::clamp(agent.x[2], z_min, z_upper);
  }
}

void Simulation::crypt_migration(Real dt) {
  if (!cfg_.advection.crypts_enabled) return;

  Real crypt_z = domain_.lo()[2] + cfg_.advection.crypt_depth;
  Real lo_z    = domain_.lo()[2];
  Real epsilon = cfg_.advection.crypt_depth * 0.01;  // small offset above crypt boundary

#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    const CryptMigrationMpiParams params{
      dt, crypt_z, lo_z, epsilon, cfg_.advection.crypt_depth,
      cfg_.advection.crypt_entry_rate, cfg_.advection.crypt_exit_rate,
      cfg_.advection.crypt_carrying_capacity,
    };
    crypt_migration_mpi(agents_, rng_, params);
    return;
  }
#endif

  // Count agents currently in the crypt for carrying-capacity enforcement.
  Int crypt_pop = 0;
  for (const Agent& a : agents_) {
    if (a.state != PhenoState::DEAD && !a.flags.is_ghost && a.flags.in_crypt)
      ++crypt_pop;
  }

  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) continue;

    if (try_exit_crypt(a, dt, crypt_z, epsilon, cfg_.advection.crypt_exit_rate,
                       rng_, crypt_pop)) {
      continue;
    }
    const CryptEntryParams entry_params{
      crypt_z, cfg_.advection.crypt_depth, lo_z,
      cfg_.advection.crypt_entry_rate, cfg_.advection.crypt_carrying_capacity,
    };
    try_enter_crypt(a, dt, entry_params, rng_, crypt_pop);
  }
}

void Simulation::remove_dead_agents() {
  for (Int i = agents_.size() - 1; i >= 0; --i) {
    if (agents_[i].state != PhenoState::DEAD) continue;
    if (cfg_.cell_bio.cdi.enabled && agents_[i].timers.death_time >= 0.0
        && (clock_.time - agents_[i].timers.death_time) < cfg_.cell_bio.cdi.corpse_persistence) {
      continue;
    }
    agents_.remove(i);
  }
}

void Simulation::take_lineage_snapshot() {
  std::vector<std::pair<TagID, TagID>> lineages;
  for (const Agent& a : agents_) {
    if (a.state != PhenoState::DEAD) {
      lineages.emplace_back(a.identity.tag, a.genome.lineage_id);
    }
  }
  lineage_.take_snapshot(clock_.time, lineages);
}

// ---------------------------------------------------------------------------
//  MPI domain decomposition helpers (serialization in agent_transfer.cpp)
// ---------------------------------------------------------------------------

#ifdef GUTIBM_MPI
namespace {

struct MpiSlabPeers {
  Int rank_lo = -1;
  Int rank_hi = -1;
};

struct MpiDistinctTags {
  int lo_send = 0;
  int lo_recv = 0;
  int hi_send = 0;
  int hi_recv = 0;
};

struct MpiPayloadSizes {
  int send_lo = 0;
  int send_hi = 0;
  int recv_lo = 0;
  int recv_hi = 0;
};

struct MpiBufferXfer {
  const std::vector<char>* send_lo = nullptr;
  const std::vector<char>* send_hi = nullptr;
  std::vector<char>* recv_lo = nullptr;
  std::vector<char>* recv_hi = nullptr;
  int recv_lo_size = 0;
  int recv_hi_size = 0;
};

// Non-blocking neighbor exchange. Sequential MPI_Sendrecv(lo) then
// MPI_Sendrecv(hi) deadlocks on a periodic ring when nprocs > 2: every rank
// waits on its lo neighbor first, forming a wait cycle. Isend/Irecv + Waitall
// posts all outstanding ops before blocking.
void mpi_wait_all(int nreq, MPI_Request* reqs) {
  if (nreq > 0) {
    MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
  }
}

void mpi_exchange_sizes_distinct(const MpiSlabPeers& peers,
                                 const MpiDistinctTags& tags,
                                 MpiPayloadSizes& sizes) {
  std::array<MPI_Request, 4> reqs{};
  int nreq = 0;
  if (peers.rank_lo >= 0) {
    MPI_Isend(&sizes.send_lo, 1, MPI_INT, peers.rank_lo, tags.lo_send,
              MPI_COMM_WORLD, &reqs[nreq++]);
    MPI_Irecv(&sizes.recv_lo, 1, MPI_INT, peers.rank_lo, tags.lo_recv,
              MPI_COMM_WORLD, &reqs[nreq++]);
  }
  if (peers.rank_hi >= 0) {
    MPI_Isend(&sizes.send_hi, 1, MPI_INT, peers.rank_hi, tags.hi_send,
              MPI_COMM_WORLD, &reqs[nreq++]);
    MPI_Irecv(&sizes.recv_hi, 1, MPI_INT, peers.rank_hi, tags.hi_recv,
              MPI_COMM_WORLD, &reqs[nreq++]);
  }
  mpi_wait_all(nreq, reqs.data());
}

void mpi_exchange_buffers_distinct(const MpiSlabPeers& peers,
                                   const MpiDistinctTags& tags,
                                   const MpiBufferXfer& xfer) {
  std::array<MPI_Request, 4> reqs{};
  int nreq = 0;
  // Stable address for zero-count ops (MPI does not dereference count==0).
  char sink = 0;
  const void* send_lo_ptr =
      xfer.send_lo->empty() ? static_cast<const void*>(&sink)
                            : static_cast<const void*>(xfer.send_lo->data());
  const void* send_hi_ptr =
      xfer.send_hi->empty() ? static_cast<const void*>(&sink)
                            : static_cast<const void*>(xfer.send_hi->data());
  void* recv_lo_ptr =
      xfer.recv_lo_size > 0 ? static_cast<void*>(xfer.recv_lo->data())
                            : static_cast<void*>(&sink);
  void* recv_hi_ptr =
      xfer.recv_hi_size > 0 ? static_cast<void*>(xfer.recv_hi->data())
                            : static_cast<void*>(&sink);

  if (peers.rank_lo >= 0) {
    MPI_Isend(send_lo_ptr, static_cast<int>(xfer.send_lo->size()), MPI_CHAR,
              peers.rank_lo, tags.lo_send, MPI_COMM_WORLD, &reqs[nreq++]);
    MPI_Irecv(recv_lo_ptr, xfer.recv_lo_size, MPI_CHAR, peers.rank_lo,
              tags.lo_recv, MPI_COMM_WORLD, &reqs[nreq++]);
  }
  if (peers.rank_hi >= 0) {
    MPI_Isend(send_hi_ptr, static_cast<int>(xfer.send_hi->size()), MPI_CHAR,
              peers.rank_hi, tags.hi_send, MPI_COMM_WORLD, &reqs[nreq++]);
    MPI_Irecv(recv_hi_ptr, xfer.recv_hi_size, MPI_CHAR, peers.rank_hi,
              tags.hi_recv, MPI_COMM_WORLD, &reqs[nreq++]);
  }
  mpi_wait_all(nreq, reqs.data());
}

void mpi_exchange_sizes_collapsed(Int neighbor, int tag, MpiPayloadSizes& sizes) {
  std::array<int, 2> sizes_send = {sizes.send_lo, sizes.send_hi};
  std::array<int, 2> sizes_recv = {0, 0};
  MPI_Sendrecv(sizes_send.data(), 2, MPI_INT, neighbor, tag,
               sizes_recv.data(), 2, MPI_INT, neighbor, tag,
               MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  sizes.recv_lo = sizes_recv[0];
  sizes.recv_hi = sizes_recv[1];
}

void mpi_exchange_buffers_collapsed(Int neighbor, int tag,
                                    const MpiBufferXfer& xfer) {
  std::vector<char> send_buf;
  send_buf.reserve(xfer.send_lo->size() + xfer.send_hi->size());
  send_buf.insert(send_buf.end(), xfer.send_lo->begin(), xfer.send_lo->end());
  send_buf.insert(send_buf.end(), xfer.send_hi->begin(), xfer.send_hi->end());

  xfer.recv_lo->resize(static_cast<size_t>(xfer.recv_lo_size));
  xfer.recv_hi->resize(static_cast<size_t>(xfer.recv_hi_size));
  std::vector<char> recv_buf(static_cast<size_t>(xfer.recv_lo_size + xfer.recv_hi_size));

  MPI_Sendrecv(send_buf.data(), static_cast<int>(send_buf.size()), MPI_CHAR, neighbor, tag,
               recv_buf.data(), static_cast<int>(recv_buf.size()), MPI_CHAR, neighbor, tag,
               MPI_COMM_WORLD, MPI_STATUS_IGNORE);

  if (xfer.recv_lo_size > 0) {
    std::memcpy(xfer.recv_lo->data(), recv_buf.data(),
                static_cast<size_t>(xfer.recv_lo_size));
  }
  if (xfer.recv_hi_size > 0) {
    std::memcpy(xfer.recv_hi->data(), recv_buf.data() + xfer.recv_lo_size,
                static_cast<size_t>(xfer.recv_hi_size));
  }
}

}  // namespace
#endif

void Simulation::migrate_agents() {
#ifdef GUTIBM_MPI
  if (domain_.nprocs() <= 1) return;

  Int axis = domain_.config().mpi_decomp_axis;
  Int my_rank = domain_.rank();

  // Collect agents that need to migrate to lo/hi neighbors
  std::vector<Agent> send_lo;
  std::vector<Agent> send_hi;
  std::vector<Int> to_remove;

  Int i = 0;
  for (Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) {
      ++i;
      continue;
    }

    const MigrateSide side = classify_migration(a, my_rank, axis, domain_);
    if (side == MigrateSide::None) {
      ++i;
      continue;
    }

    a.identity.owner_rank = domain_.owner_rank(a.x);
    if (side == MigrateSide::Lo) {
      send_lo.push_back(a);
    } else {
      send_hi.push_back(a);
    }
    to_remove.push_back(i);
    ++i;
  }

  // Remove migrated agents (reverse order)
  std::sort(to_remove.rbegin(), to_remove.rend());
  for (Int idx : to_remove) {
    agents_.remove(idx);
  }

  // Serialize
  std::vector<char> buf_send_lo;
  std::vector<char> buf_send_hi;
  agent_transfer_serialize(send_lo, buf_send_lo);
  agent_transfer_serialize(send_hi, buf_send_hi);

  MpiPayloadSizes sizes;
  sizes.send_lo = static_cast<int>(buf_send_lo.size());
  sizes.send_hi = static_cast<int>(buf_send_hi.size());

  const MpiSlabPeers peers{domain_.rank_lo(), domain_.rank_hi()};
  if (domain_.neighbors_collapsed()) {
    mpi_exchange_sizes_collapsed(domain_.rank_lo(), 0, sizes);
  } else {
    mpi_exchange_sizes_distinct(peers, {0, 1, 1, 0}, sizes);
  }

  std::vector<char> buf_recv_lo(sizes.recv_lo);
  std::vector<char> buf_recv_hi(sizes.recv_hi);
  const MpiBufferXfer xfer{
      &buf_send_lo, &buf_send_hi, &buf_recv_lo, &buf_recv_hi,
      sizes.recv_lo, sizes.recv_hi};

  if (domain_.neighbors_collapsed()) {
    mpi_exchange_buffers_collapsed(domain_.rank_lo(), 2, xfer);
  } else {
    mpi_exchange_buffers_distinct(peers, {2, 3, 3, 2}, xfer);
  }

  // Unpack received agents
  auto recv_lo = agent_transfer_deserialize(buf_recv_lo);
  auto recv_hi = agent_transfer_deserialize(buf_recv_hi);

  for (auto& a : recv_lo) {
    a.identity.owner_rank = my_rank;
    a.flags.is_ghost = false;
    agents_.push_back(std::move(a));
  }
  for (auto& a : recv_hi) {
    a.identity.owner_rank = my_rank;
    a.flags.is_ghost = false;
    agents_.push_back(std::move(a));
  }
#endif
}

void Simulation::exchange_ghost_agents() {
#ifdef GUTIBM_MPI
  if (domain_.nprocs() <= 1) return;

  Int axis = domain_.config().mpi_decomp_axis;
  Real gw = domain_.ghost_width();

  // Collect agents near slab boundaries to send as ghosts
  std::vector<Agent> ghost_lo;
  std::vector<Agent> ghost_hi;

  for (const Agent& a : agents_) {
    if (a.state == PhenoState::DEAD) continue;

    Real pos_ax = a.x[axis];
    if (domain_.rank_lo() >= 0 && pos_ax < domain_.local_lo_x() + gw) {
      ghost_lo.push_back(a);
    }
    if (domain_.rank_hi() >= 0 && pos_ax >= domain_.local_hi_x() - gw) {
      ghost_hi.push_back(a);
    }
  }

  // Serialize
  std::vector<char> buf_send_lo;
  std::vector<char> buf_send_hi;
  agent_transfer_serialize(ghost_lo, buf_send_lo);
  agent_transfer_serialize(ghost_hi, buf_send_hi);

  MpiPayloadSizes sizes;
  sizes.send_lo = static_cast<int>(buf_send_lo.size());
  sizes.send_hi = static_cast<int>(buf_send_hi.size());

  const MpiSlabPeers peers{domain_.rank_lo(), domain_.rank_hi()};
  if (domain_.neighbors_collapsed()) {
    mpi_exchange_sizes_collapsed(domain_.rank_lo(), 10, sizes);
  } else {
    mpi_exchange_sizes_distinct(peers, {10, 11, 11, 10}, sizes);
  }

  std::vector<char> buf_recv_lo(sizes.recv_lo);
  std::vector<char> buf_recv_hi(sizes.recv_hi);
  const MpiBufferXfer xfer{
      &buf_send_lo, &buf_send_hi, &buf_recv_lo, &buf_recv_hi,
      sizes.recv_lo, sizes.recv_hi};

  if (domain_.neighbors_collapsed()) {
    mpi_exchange_buffers_collapsed(domain_.rank_lo(), 12, xfer);
  } else {
    mpi_exchange_buffers_distinct(peers, {12, 13, 13, 12}, xfer);
  }

  // Unpack and add as ghost agents
  auto recv_lo = agent_transfer_deserialize(buf_recv_lo);
  auto recv_hi = agent_transfer_deserialize(buf_recv_hi);

  mpi_ghost_.ghost_indices.clear();
  for (auto& a : recv_lo) {
    Int idx = agents_.size();
    mpi_ghost_.ghost_indices.push_back(idx);
    a.flags.is_ghost = true;
    agents_.push_back(std::move(a));
  }
  for (auto& a : recv_hi) {
    Int idx = agents_.size();
    mpi_ghost_.ghost_indices.push_back(idx);
    a.flags.is_ghost = true;
    agents_.push_back(std::move(a));
  }
#endif
}

void Simulation::clear_ghost_agents() {
#ifdef GUTIBM_MPI
  if (mpi_ghost_.ghost_indices.empty()) return;

  // Remove ghosts in reverse index order
  std::sort(mpi_ghost_.ghost_indices.rbegin(), mpi_ghost_.ghost_indices.rend());
  for (Int idx : mpi_ghost_.ghost_indices) {
    if (idx < agents_.size()) {
      agents_.remove(idx);
    }
  }
  mpi_ghost_.ghost_indices.clear();
#endif
}

void Simulation::allreduce_global_stats() {
  // Compute local stats
  Int local_count = 0;
  Int local_sos_count = 0;
  Real local_mu_sum = 0.0;
  Real local_max_abs_mu = 0.0;
  for (const Agent& a : agents_) {
    if (a.state != PhenoState::DEAD) {
      local_count++;
      local_mu_sum += a.mu_realized;
      // Ghosts duplicate an owned agent, so including one in this max is
      // harmless; the global maximum is unchanged.
      local_max_abs_mu = std::max(local_max_abs_mu, std::abs(a.mu_realized));
      if (a.state == PhenoState::SOS_INDUCED) local_sos_count++;
    }
  }

#ifdef GUTIBM_MPI
  if (domain_.nprocs() > 1) {
    const std::array<Real, 3> local_sums = {
        static_cast<Real>(local_count), static_cast<Real>(local_sos_count),
        local_mu_sum};
    std::array<Real, 3> global_sums = {};
    MPI_Allreduce(local_sums.data(), global_sums.data(), 3, MPI_DOUBLE,
                  MPI_SUM, MPI_COMM_WORLD);
    Real global_max_abs_mu = 0.0;
    MPI_Allreduce(&local_max_abs_mu, &global_max_abs_mu, 1, MPI_DOUBLE,
                  MPI_MAX, MPI_COMM_WORLD);
    mpi_ghost_.stats.global_agent_count =
        static_cast<Int>(global_sums[0]);
    mpi_ghost_.stats.global_sos_count =
        static_cast<Int>(global_sums[1]);
    mpi_ghost_.stats.global_mu_avg =
        global_sums[0] > 0.0 ? global_sums[2] / global_sums[0] : 0.0;
    mpi_ghost_.stats.global_max_abs_mu = global_max_abs_mu;
    return;
  }
#endif

  mpi_ghost_.stats.global_agent_count = local_count;
  mpi_ghost_.stats.global_sos_count = local_sos_count;
  mpi_ghost_.stats.global_mu_avg = local_count > 0 ? local_mu_sum / local_count : 0.0;
  mpi_ghost_.stats.global_max_abs_mu = local_max_abs_mu;
}

Real Simulation::local_O2(const Agent& agent) const {
  if (!cfg_.chem_env.oxygen.enabled) return 0.0;
  Int i_o2 = chem_.find(species::OXYGEN);
  if (i_o2 < 0 || agent.grid_cell < 0) return 0.0;
  return chem_.conc(i_o2, agent.grid_cell);
}

Real Simulation::ros_induction_rate(const Agent& agent) const {
  if (!cfg_.chem_env.oxygen.enabled) return 0.0;
  if (cfg_.chem_env.oxygen.ros_driver_mode == RosDriver::Funded) {
    if (agent.respired_oxygen_rate <= 0.0) {
      return 0.0;
    }
    if (cfg_.chem_env.oxygen.k_ROS_funded > 0.0) {
      return cfg_.chem_env.oxygen.k_ROS_funded
          * agent.respired_oxygen_rate;
    }
    if (agent.biomass <= 0.0) return 0.0;
    return cfg_.chem_env.oxygen.k_ROS_respiratory
        * agent.respired_oxygen_rate
        / agent.biomass;
  }
  if (cfg_.chem_env.oxygen.k_ROS <= 0.0) return 0.0;
  return cfg_.chem_env.oxygen.k_ROS * local_O2(agent) * std::max(agent.mu_realized, 0.0);
}

Real Simulation::local_nuclease_toxin(const Agent& /*agent*/,
                                      Int agent_index) const {
  return qssa_.sampled_nuclease_conc(agent_index);
}

void Simulation::add_toxin_burst(const ToxinBurstSource& burst) {
  bacteriocin_.bursts.push_back(burst);
}

void Simulation::record_kill_provenance(const KillProvenanceEvent& event) {
  KillProvenanceEvent stamped = event;
  stamped.event_step = clock_.step_count;
  stamped.event_time_s = clock_.time;
  event_ledger_.kill_provenance.push_back(stamped);
}

void Simulation::prune_toxin_bursts(Real current_time) {
  if (bacteriocin_.bursts.empty()) return;

  std::vector<ToxinBurstSource> kept;
  kept.reserve(bacteriocin_.bursts.size());

  for (const ToxinBurstSource& burst : bacteriocin_.bursts) {
    // A non-positive release timescale contributes no source (see
    // append_burst_sources), so such a burst is dropped rather than retained.
    if (burst.release_tau <= 0.0) continue;
    const Real age = std::max(0.0, current_time - burst.creation_time);
    const Real max_age = 5.0 * burst.release_tau;
    if (age <= max_age) {
      kept.push_back(burst);
    }
  }

  bacteriocin_.bursts.swap(kept);
}

}  // namespace gutibm
