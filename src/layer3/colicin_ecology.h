/* -----------------------------------------------------------------------
   GutIBM – Stage 1 Track C (PR-C1): Layer-3 Colicin Ecology & Demography

   Clean C++20 port of the Cycle 6C Track C ecology engine:
     - C1-01: Per-region/per-guild Ornstein-Uhlenbeck demography,
              guild niche partitioning (guild_partition_alpha), and
              host load log-normal scaling with bit-exact G3 region-order
              permutation invariance.
     - C1-02: Open genotype axis with dynamic StrainRegistry, opt-in
              Poisson oral immigration (Region 0 lumen), opt-in strictly
              mass-conserving within-host mutation, and extinct pruning.
     - C1-03: Receptor-competitive Hill colicin kernel (BtuB, FepA, CirA,
              FhuA locked to FixReceptor HEAD), luminal protease decay,
              and pre-step luminal toxin advection snapshotting.
     - C1-04: Strictly decoupled prophage induction on is_lysogen strains
              (independent of sos_lysis_enabled and colicin_enabled),
              isolated per-(compartment, region, strain_id) PRNG streams,
              routing 0 deaths to colicin burst release (ADV-044).
     - C1-05: Windowed PurgeProtocol alongside legacy one-time flush.

   Quarantine contract: T_unit_patch and prophage_inducible_hazard carry
   zero hardcoded calibration values in production sources and must be
   explicitly JSON-injected.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER3_COLICIN_ECOLOGY_H
#define GUTIBM_LAYER3_COLICIN_ECOLOGY_H

#include "fix_receptor.h"
#include "interfaces_v2.h"
#include "layer3_config.h"
#include "patch_table_v2.h"
#include "random.h"
#include "types.h"

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

namespace gutibm {

struct SimulationConfig;

constexpr int kColicinReceptorCount = 4;
constexpr int kEcologyGuildCount = 4;
constexpr Real kColicinHillRhoHalfPerMl = 4.0e7;

enum class StrainOrigin : uint8_t {
  Seed = 0,
  Immigrant = 1,
  Mutant = 2,
};

[[nodiscard]] std::string_view to_string(StrainOrigin origin) noexcept;

enum class ColicinPhenotype : uint8_t {
  Neutral = 0,    // "N"
  Producer = 1,   // "C"
  Killer = 2,     // "K"
  Sensitive = 3,  // "S"
  Resistant = 4,  // "R"
};

[[nodiscard]] std::string_view to_string(ColicinPhenotype pheno) noexcept;
[[nodiscard]] std::optional<ColicinPhenotype> colicin_phenotype_from_string(
    std::string_view name) noexcept;

enum class ColicinReceptor : int {
  None = -1,
  BtuB = 0,
  FepA = 1,
  CirA = 2,
  FhuA = 3,
};

[[nodiscard]] std::string_view to_string(ColicinReceptor rec) noexcept;
[[nodiscard]] std::optional<ColicinReceptor> colicin_receptor_from_string(
    std::string_view name) noexcept;

// Read-only receptor kinetics locked to FixReceptor HEAD defaults.
struct ReceptorKineticEntry {
  Real kd_tox = 0.0;        // mol/m^3
  Real kd_lig = 0.0;        // mol/m^3
  Real kill_rate = 1.0e-3;  // 1/s
  Real ligand_scale = 1.0;  // dimensionless fraction of competitor pool
};

[[nodiscard]] ReceptorKineticEntry resolve_receptor_kinetics(
    ColicinReceptor receptor, const ReceptorConfig& rcfg) noexcept;

// Exact competitive receptor occupancy:
//   theta_tox = receptor_expr * (T_eff / Kd_tox)
//               / (1 + T_eff / Kd_tox + L_eff / Kd_lig)
[[nodiscard]] Real competitive_receptor_occupancy(
    Real tox_conc, Real lig_conc, ColicinReceptor receptor,
    const ReceptorConfig& rcfg, Real receptor_expr = 1.0,
    Real toxin_aff = 1.0, Real ligand_aff = 1.0) noexcept;

// Exact quadratic Hill encounter-density factor:
//   h(rho) = rho^2 / (rho^2 + rho_half^2)
[[nodiscard]] Real hill_density_factor(Real rho, Real rho_half) noexcept;

// Validate prophage recalibration status tag for non-zero prophage hazard.
[[nodiscard]] bool is_valid_prophage_recalibration_status(
    std::string_view status) noexcept;

// Dynamic strain specification (C1-02).
struct StrainSpecV2 {
  Int strain_id = 0;
  std::string name;
  StrainOrigin origin = StrainOrigin::Seed;
  Int parent_id = -1;
  Real arrival_day = 0.0;
  std::string phylogroup = "A";
  Int guild_id = 0;
  std::array<Real, kRegionCount> regional_mu_bias{0.0, 0.0, 0.0};
  std::array<Real, kRegionCount> regional_attach_bias{1.0, 1.0, 1.0};
  ColicinPhenotype phenotype = ColicinPhenotype::Neutral;
  ColicinReceptor target_receptor = ColicinReceptor::None;
  bool is_immune = false;
  Real toxin_affinity = 1.0;
  Real plasmid_cost = 0.0;
  Real resistance_cost = 0.0;
  bool sos_lysis_enabled = false;
  bool is_lysogen = false;  // Decoupled from sos_lysis_enabled (ADV-044)
};

// Dynamic clonal strain registry preserving lineage IDs across pruning.
class StrainRegistry {
 public:
  void clear();
  void init(const std::vector<StrainSpecV2>& initial);
  Int append(StrainSpecV2 spec);
  [[nodiscard]] Int allocate_strain_id() noexcept { return next_strain_id_++; }

  [[nodiscard]] size_t size() const noexcept { return strains_.size(); }
  [[nodiscard]] bool empty() const noexcept { return strains_.empty(); }
  [[nodiscard]] const std::vector<StrainSpecV2>& strains() const noexcept {
    return strains_;
  }
  [[nodiscard]] const StrainSpecV2& at(size_t idx) const {
    return strains_.at(idx);
  }
  [[nodiscard]] const std::map<Int, StrainOrigin>& all_origins() const noexcept {
    return all_origins_;
  }
  [[nodiscard]] const std::map<Int, ColicinPhenotype>& all_phenotypes()
      const noexcept {
    return all_phenotypes_;
  }
  [[nodiscard]] const std::map<Int, std::string>& all_names() const noexcept {
    return all_names_;
  }
  [[nodiscard]] std::optional<ColicinPhenotype> phenotype_of(
      Int strain_id) const noexcept {
    const auto it = all_phenotypes_.find(strain_id);
    if (it == all_phenotypes_.end()) return std::nullopt;
    return it->second;
  }
  [[nodiscard]] Int next_strain_id() const noexcept { return next_strain_id_; }

  // Retain only indices in `keep` (strictly ascending), preserving lineage IDs.
  void retain_indices(const std::vector<size_t>& keep);

  // Restore full registry state from a format_version=4 checkpoint.
  void restore(std::vector<StrainSpecV2> strains,
               std::map<Int, StrainOrigin> all_origins,
               std::map<Int, ColicinPhenotype> all_phenotypes,
               std::map<Int, std::string> all_names, Int next_strain_id);

 private:
  std::vector<StrainSpecV2> strains_;
  std::map<Int, StrainOrigin> all_origins_;
  std::map<Int, ColicinPhenotype> all_phenotypes_;
  std::map<Int, std::string> all_names_;
  Int next_strain_id_ = 0;
};

// Detailed mass-balance ledger for Track C ecology (synced to ChainLedger).
struct EcologyLedgerV2 {
  Real initial_cells = 0.0;
  Real mucosal_births = 0.0;
  Real luminal_births = 0.0;
  Real mucosal_exit_upscale = 0.0;
  Real luminal_immigrations = 0.0;
  Real stool_exports = 0.0;
  Real luminal_transfer_deaths = 0.0;
  Real luminal_toxin_deaths = 0.0;
  Real luminal_sos_deaths = 0.0;
  Real luminal_prophage_deaths = 0.0;
  Real luminal_extinction_deaths = 0.0;
  Real mucosal_toxin_deaths = 0.0;
  Real mucosal_sos_deaths = 0.0;
  Real mucosal_prophage_deaths = 0.0;
  Real mucosal_other_deaths = 0.0;
  Real purged = 0.0;
  Int mutation_conversions = 0;
  Real colicin_release_lyses_mucosal = 0.0;
  Real colicin_release_lyses_luminal = 0.0;
  Real coprophagy_ingested_cells = 0.0;
  Real coprophagy_exported_cells = 0.0;
  // Knuth TwoSum compensated running expected stock (prevents 1e10-scale
  // catastrophic cancellation over 84-180 day runs while keeping strict 1e-12
  // mass-conservation closure).
  Real net_expected_hi = 0.0;
  Real net_expected_lo = 0.0;
  bool net_expected_tracked = false;

  void init_expected(Real init_cells) noexcept {
    initial_cells = init_cells;
    net_expected_hi = init_cells;
    net_expected_lo = 0.0;
    net_expected_tracked = true;
  }

  void add_net(Real delta) noexcept {
    if (!net_expected_tracked || delta == 0.0) return;
    const Real s = net_expected_hi + delta;
    const Real bb = s - net_expected_hi;
    const Real err = (net_expected_hi - (s - bb)) + (delta - bb);
    net_expected_lo += err;
    const Real s2 = s + net_expected_lo;
    net_expected_lo = (s - s2) + net_expected_lo;
    net_expected_hi = s2;
  }

  [[nodiscard]] Real total_mucosal_deaths() const noexcept {
    return mucosal_toxin_deaths + mucosal_sos_deaths +
           mucosal_prophage_deaths + mucosal_other_deaths;
  }

  [[nodiscard]] Real total_luminal_deaths() const noexcept {
    return luminal_transfer_deaths + luminal_toxin_deaths +
           luminal_sos_deaths + luminal_prophage_deaths +
           luminal_extinction_deaths;
  }

  [[nodiscard]] Real expected_stocks() const noexcept {
    if (net_expected_tracked) {
      return net_expected_hi + net_expected_lo;
    }
    return initial_cells + mucosal_births + luminal_births +
           mucosal_exit_upscale + luminal_immigrations +
           coprophagy_ingested_cells - stool_exports -
           total_luminal_deaths() - total_mucosal_deaths() - purged;
  }
};

// Stochastic removal helper shared across mucosal/luminal compartments.
[[nodiscard]] Real draw_stochastic_removal(RNG& rng, Real count, Real prob,
                                           Real discrete_threshold);

// SplitMix64 deterministic seed mixing for order-independent RNG streams.
[[nodiscard]] uint64_t ecology_mix_seed(uint64_t seed, uint64_t a,
                                        uint64_t b = 0, uint64_t c = 0,
                                        uint64_t d = 0) noexcept;

// Branch C (v2.2.0): Precomputed per-(region, geometry_stratum) biophysical
// parameters sourced from promoted Layer-1/Layer-2 PatchTableV2 knots.
constexpr size_t kPatchStratumCount = 3;

struct PatchStratumParamsV2 {
  Real K_cells = 0.0;                 // k_micro_per_mm2_stat.mean * A_patch_mm2
  Real mu_gross_per_s = 0.0;          // mu_gross_stat.mean (pre-acid-factor)
  Real shed_passive_per_s = 0.0;      // shed_rate_per_s_stat.mean (additive)
  Real t_unit_patch_mol_m3 = 0.0;     // resolved per-stratum T_unit_patch
  Real supply_mult_effective = 1.0;   // rc.patch_supply_scale * stratum_mult
  bool t_unit_from_measured_knot = false;
};

// Deterministic cumulative-deficit prefix-balanced stratum schedule
// (0: Crypt, 1: ExposedProximal, 2: ExposedDistal) matching normalized
// `fracs` at every active prefix k in [1, n_patches].
[[nodiscard]] std::vector<uint8_t> build_prefix_balanced_strata(
    Int n_patches, const std::array<Real, kPatchStratumCount>& fracs);

// Full Track C Layer-3 colicin ecology & stochastic demography engine.
class ColicinEcologyEngine {
 public:
  void init(const SimulationConfig& cfg,
            const std::vector<Layer3RegionConfig>& resolved_regions,
            std::shared_ptr<const layer2::PatchTableV2> shared_table_v2 = nullptr);

  // Advance by `dt` seconds using `region_eval_order` (any permutation of
  // {0, 1, 2}); guaranteed bit-exact G3 permutation-invariant.
  void step(Real dt, const std::vector<Int>& region_eval_order);

  // Prune globally extinct strains (> 4 active strains) while preserving
  // lineage IDs and zero ledger drift.
  void prune_extinct();

  // Legacy one-time luminal flush conserving purged cells in ledger.
  Real apply_legacy_purge(Real fraction);

  // Multi-host co-housing fecal-oral coprophagy hooks (mass-conserving).
  void inject_coprophagy_cells(const StrainSpecV2& donor_spec, Real count);
  void record_coprophagy_export(Real count) noexcept;
  Real purge_strain(Int strain_id);
  void immigrate_strain(const StrainSpecV2& spec, Real count);
  [[nodiscard]] const StrainSpecV2* find_strain(Int strain_id) const noexcept;

  [[nodiscard]] Real stocks() const noexcept;
  [[nodiscard]] Real ledger_rel_err() const noexcept;
  [[nodiscard]] bool ledger_closed() const noexcept {
    return ledger_rel_err() <= 1.0e-12;
  }
  [[nodiscard]] uint64_t fingerprint() const noexcept;

  [[nodiscard]] const EcologyLedgerV2& ledger() const noexcept {
    return ledger_;
  }
  [[nodiscard]] const StrainRegistry& registry() const noexcept {
    return registry_;
  }
  [[nodiscard]] Real time() const noexcept { return time_s_; }
  [[nodiscard]] Int step_count() const noexcept { return step_count_; }
  [[nodiscard]] Real host_load_scale() const noexcept {
    return host_load_scale_;
  }
  [[nodiscard]] bool purge_window_active() const noexcept;
  [[nodiscard]] Real purge_overlap_fraction(Real dt) const noexcept;
  [[nodiscard]] Real effective_region_f_ecoli(Int r) const noexcept {
    return region_f_ecoli_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_exit_scale(Int r) const noexcept {
    return exit_scale_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_mucosal_total(Int r) const noexcept;
  [[nodiscard]] Real region_luminal_total(Int r) const noexcept;
  [[nodiscard]] std::vector<Real> region_mucosal_by_strain(Int r) const;
  [[nodiscard]] std::vector<Real> region_luminal_by_strain(Int r) const;
  [[nodiscard]] const std::array<Real, kColicinReceptorCount>&
  region_lumen_toxin(Int r) const noexcept {
    return lumen_toxin_[static_cast<size_t>(r)];
  }
  [[nodiscard]] const std::array<Real, kRegionCount>& env_shared() const noexcept {
    return env_shared_;
  }
  [[nodiscard]] const std::array<std::array<Real, kEcologyGuildCount>, kRegionCount>&
  env_guild() const noexcept {
    return env_guild_;
  }
  [[nodiscard]] Real region_last_shed_rate(Int r) const noexcept {
    return last_shed_rate_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_last_colicin_kill_rate(Int r) const noexcept {
    return last_colicin_kill_rate_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_last_sos_lysis_rate(Int r) const noexcept {
    return last_sos_lysis_rate_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_last_mean_mu(Int r) const noexcept {
    return last_mean_mu_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Int region_occupied_patches(Int r) const noexcept;
  [[nodiscard]] Int region_active_patches(Int r) const noexcept {
    return active_patch_counts_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_inner_mucus_fraction(Int r) const noexcept {
    return region_inner_frac_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_mucosal_births(Int r) const noexcept {
    return region_mucosal_births_[static_cast<size_t>(r)];
  }
  [[nodiscard]] const std::vector<std::pair<Int, Real>>&
  last_step_stool_by_strain() const noexcept {
    return last_step_stool_by_strain_;
  }
  [[nodiscard]] Real strain_toxin_deaths(Int r, Int strain_id) const noexcept;
  [[nodiscard]] Real strain_sos_deaths(Int r, Int strain_id) const noexcept;
  [[nodiscard]] Real strain_prophage_deaths(Int r,
                                            Int strain_id) const noexcept;
  [[nodiscard]] const std::map<Int, Real>& region_strain_toxin_deaths(
      Int r) const noexcept {
    return strain_toxin_deaths_[static_cast<size_t>(r)];
  }
  [[nodiscard]] const std::map<Int, Real>& region_strain_sos_deaths(
      Int r) const noexcept {
    return strain_sos_deaths_[static_cast<size_t>(r)];
  }
  [[nodiscard]] const std::map<Int, Real>& region_strain_prophage_deaths(
      Int r) const noexcept {
    return strain_prophage_deaths_[static_cast<size_t>(r)];
  }

  // Branch C (v2.2.0): PatchTableV2 coupling provenance and cache accessors.
  [[nodiscard]] bool patch_table_v2_coupled() const noexcept {
    return patch_table_v2_coupled_;
  }
  [[nodiscard]] const char* patch_table_version() const noexcept {
    return patch_table_v2_coupled_ ? "patch_table_v2_coupled_ecology_v2"
                                   : "track_c_ecology_v2";
  }
  [[nodiscard]] const std::shared_ptr<const layer2::PatchTableV2>&
  patch_table_v2() const noexcept {
    return table_v2_;
  }
  [[nodiscard]] const PatchStratumParamsV2& stratum_params(
      Int r, size_t st) const noexcept {
    return stratum_cache_[static_cast<size_t>(r)][st];
  }
  [[nodiscard]] const std::vector<uint8_t>& patch_strata() const noexcept {
    return patch_stratum_;
  }
  [[nodiscard]] const std::array<Real, kPatchStratumCount>&
  stratum_weights() const noexcept {
    return stratum_weights_;
  }
  [[nodiscard]] uint64_t patch_table_v2_mc_seed() const noexcept {
    return patch_table_v2_mc_seed_;
  }
  [[nodiscard]] Real region_mucosal_acid_factor(Int r) const noexcept {
    return mucosal_acid_fac_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_lumen_t_unit_patch(Int r) const noexcept {
    return region_lumen_t_unit_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_inner_thickness_um(Int r) const noexcept {
    return region_inner_thickness_um_[static_cast<size_t>(r)];
  }
  [[nodiscard]] Real region_outer_thickness_um(Int r) const noexcept {
    return region_outer_thickness_um_[static_cast<size_t>(r)];
  }
  [[nodiscard]] bool any_stratum_t_unit_from_measured_knot() const noexcept;

#ifdef GUTIBM_HDF5
  void write_state(hid_t fid, const std::string& prefix) const;
  void read_state(hid_t fid, const std::string& prefix);
#endif

 private:
  struct RegionStepOutput {
    std::vector<Real> patches_flat;  // M * n_s
    std::vector<Real> lumen_res;     // n_s
    std::vector<Real> out_plan;      // n_s
    std::array<Real, kColicinReceptorCount> new_lumen_toxin{0.0, 0.0, 0.0, 0.0};
    Real d_m_births = 0.0;
    Real d_l_births = 0.0;
    Real d_m_upscale = 0.0;
    Real d_m_sos = 0.0;
    Real d_m_prophage = 0.0;
    Real d_m_tox = 0.0;
    Real d_l_sos = 0.0;
    Real d_l_prophage = 0.0;
    Real d_l_tox = 0.0;
    Real d_l_starve = 0.0;
    Real d_l_extinct = 0.0;
    Real d_purged = 0.0;
    Real d_rel_m = 0.0;
    Real d_rel_l = 0.0;
    Real d_shed_cells = 0.0;
    Real mean_mu = 0.0;
    std::vector<Real> d_strain_tox;
    std::vector<Real> d_strain_sos;
    std::vector<Real> d_strain_prophage;
  };

  void init_patch_table_v2_coupling(
      const SimulationConfig& cfg,
      std::shared_ptr<const layer2::PatchTableV2> shared_table_v2);
  void populate_region_stratum_cache(
      size_t idx, const Layer3RegionConfig& rc, const Layer3Config& c,
      layer2::OxygenRegime o2_regime,
      const std::array<Real, kPatchStratumCount>& stratum_supply_mult,
      Real patch_area_mm2, bool explicit_zero_t_unit);
#ifdef GUTIBM_HDF5
  void verify_patch_table_v2_checkpoint(hid_t fid, const std::string& prefix) const;
#endif
  void rebuild_traits();
  void append_strain_storage(StrainSpecV2 spec, Real init_lumen_r0);
  void apply_open_genotype_events(Real dt, RNG& grng);
  void update_purge_f_ecoli_if_needed();
  [[nodiscard]] RegionStepOutput compute_region_step(
      Int r, Real dt, Real hapc_boost, Real purge_overlap,
      const std::array<std::array<Real, kColicinReceptorCount>, kRegionCount>&
          prev_lumen_toxin);

  const SimulationConfig* cfg_ = nullptr;
  std::vector<Layer3RegionConfig> regions_cfg_;
  uint64_t base_seed_ = 42;
  Int n_patches_ = 400;
  Real host_load_scale_ = 1.0;

  StrainRegistry registry_;
  // Mucosal patch counts: region r -> flat M * n_s array ([p * n_s + g]).
  std::array<std::vector<Real>, kRegionCount> patches_;
  // Luminal strain counts: region r -> n_s vector.
  std::array<std::vector<Real>, kRegionCount> lumen_;
  // Luminal toxin concentration (mol/m^3) per region x receptor.
  std::array<std::array<Real, kColicinReceptorCount>, kRegionCount> lumen_toxin_{};

  // OU environmental state per region.
  std::array<Real, kRegionCount> env_shared_{0.0, 0.0, 0.0};
  std::array<std::array<Real, kEcologyGuildCount>, kRegionCount> env_guild_{};

  // Precomputed per-region physiology & geometry.
  std::array<Real, kRegionCount> transit_s_{};
  std::array<Real, kRegionCount> vol_L_{};
  std::array<Real, kRegionCount> vol_m3_{};
  std::array<Real, kRegionCount> out_surv_{};
  std::array<Real, kRegionCount> region_f_ecoli_{};
  std::array<Real, kRegionCount> exit_scale_{};
  std::array<Int, kRegionCount> active_patch_counts_{};
  // Branch C (v2.2.0): PatchTableV2 coupled stratified patch state.
  bool patch_table_v2_coupled_ = false;
  uint64_t patch_table_v2_mc_seed_ = 0;
  PatchTableV2StratumSupplyMode patch_table_v2_supply_mode_ =
      PatchTableV2StratumSupplyMode::Layer2StratumDefaults;
  Real patch_table_v2_t_unit_scale_ = 1.0;
  std::shared_ptr<const layer2::PatchTableV2> table_v2_;
  std::array<Real, kPatchStratumCount> stratum_weights_{0.10, 0.45, 0.45};
  std::array<std::array<PatchStratumParamsV2, kPatchStratumCount>, kRegionCount>
      stratum_cache_{};
  std::vector<uint8_t> patch_stratum_;
  std::array<Real, kRegionCount> region_lumen_t_unit_{};
  std::array<Real, kRegionCount> region_inner_thickness_um_{100.0, 100.0, 100.0};
  std::array<Real, kRegionCount> region_outer_thickness_um_{50.0, 50.0, 50.0};

  std::array<Real, kRegionCount> patch_K_{};
  std::array<Real, kRegionCount> patch_mu_{};
  std::array<Real, kRegionCount> lumen_K_{};
  std::array<Real, kRegionCount> acid_fac_{};
  std::array<Real, kRegionCount> mucosal_acid_fac_{};
  std::array<Real, kRegionCount> mu_base_l_{};
  std::array<Real, kRegionCount> shed_mult_r_{};
  std::array<Real, kRegionCount> reattach_acc_f_{};
  std::array<std::array<Real, kEcologyGuildCount>, kRegionCount> guild_weights_{};
  std::array<std::array<Real, kEcologyGuildCount>, kRegionCount> guild_K_{};

  // Cached per-strain traits rebuilt when registry changes.
  std::vector<Int> guild_ids_;
  std::vector<Real> cost_mult_;
  std::vector<uint8_t> sos_enabled_;
  std::vector<uint8_t> is_lysogen_;
  std::vector<int> prod_rec_;
  std::array<std::vector<Real>, kColicinReceptorCount> imm_mask_;
  std::array<std::vector<Real>, kColicinReceptorCount> tox_aff_;
  std::array<std::array<std::vector<Real>, kColicinReceptorCount>, kRegionCount>
      app_kd_;
  std::array<Real, kColicinReceptorCount> kill_rates_{};

  // Per-region diagnostics & per-strain death telemetry (PR-C2).
  std::array<Real, kRegionCount> region_inner_frac_{0.25, 0.25, 0.25};
  std::array<Real, kRegionCount> region_mucosal_births_{0.0, 0.0, 0.0};
  std::array<std::map<Int, Real>, kRegionCount> strain_toxin_deaths_;
  std::array<std::map<Int, Real>, kRegionCount> strain_sos_deaths_;
  std::array<std::map<Int, Real>, kRegionCount> strain_prophage_deaths_;
  std::vector<std::pair<Int, Real>> last_step_stool_by_strain_;

  std::array<Real, kRegionCount> last_shed_rate_{0.0, 0.0, 0.0};
  std::array<Real, kRegionCount> last_colicin_kill_rate_{0.0, 0.0, 0.0};
  std::array<Real, kRegionCount> last_sos_lysis_rate_{0.0, 0.0, 0.0};
  std::array<Real, kRegionCount> last_mean_mu_{0.0, 0.0, 0.0};

  EcologyLedgerV2 ledger_;
  bool post_purge_f_ecoli_applied_ = false;
  Real time_s_ = 0.0;
  Int step_count_ = 0;
};

}  // namespace gutibm

#endif  // GUTIBM_LAYER3_COLICIN_ECOLOGY_H
