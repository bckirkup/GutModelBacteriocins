/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3: three-region colonic chain driver

   Region r owns one MucusSegment (within-region mechanics are the
   merged Phase-1 Layer 2) and one LumenCompartment (S8 population).
   Coupling is unidirectional proximal->distal:
     mucosa -(3 channels)-> region pool -> pool exit -> region lumen
     lumen -(outflow @ transit)-> downstream lumen -> ... -> stool
     lumen -(reattach p0*(1-occ))-> region mucosa (try_deposit)
     stool = region-2 lumen outflow x outflow_survival

   The chain ledger closes across the mucosa/lumen boundary and across
   region boundaries: a mucosal departure is a transfer, luminal
   division and washout-to-stool are new ledger events.
     stocks == initial + births_seg + births_lumen - stool - deaths - purged
   where births_seg = sum over segments' ledger.births and every
   internal transfer (external_arrivals, distal exits, deposits,
   upstream arrivals) cancels pairwise.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER3_CHAIN_H
#define GUTIBM_LAYER3_CHAIN_H

#include "agent.h"
#include "colicin_ecology.h"
#include "layer3_config.h"
#include "lumen.h"
#include "random.h"
#include "segment.h"
#include "termination.h"
#include "types.h"

#include <array>
#include <deque>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace gutibm {

struct SimulationConfig;

// Chain-level population ledger. Mucosal stocks are integer cells;
// luminal stocks are Real counts, so the ledger is Real throughout and
// closure uses a small relative tolerance (fixed-point drift only).
struct ChainLedger {
  Real initial_cells = 0.0;
  Real mucosal_births = 0.0;   // sum of segment ledger.births
  Real luminal_births = 0.0;   // deterministic luminal divisions
  Real mucosal_exit_upscale = 0.0;  // excess cells from 1/area_fraction pool-exit scaling
  Real stool_exports = 0.0;    // cells leaving region 2 to stool
  Real luminal_deaths = 0.0;   // transfer-survival losses between regions
  Real mucosal_deaths = 0.0;   // sum of segment ledger.biological_deaths
  Real purged = 0.0;           // one-time or windowed purge flush
  // Stage 1 Track C (PR-C1) extended breakdown fields (default-zero in legacy runs).
  Real luminal_immigrations = 0.0;
  Real mucosal_prophage_deaths = 0.0;
  Real luminal_prophage_deaths = 0.0;
  Real mucosal_toxin_deaths = 0.0;
  Real luminal_toxin_deaths = 0.0;
  Real mucosal_sos_deaths = 0.0;
  Real luminal_sos_deaths = 0.0;
  Int mutation_conversions = 0;
  Real colicin_release_lyses_mucosal = 0.0;
  Real colicin_release_lyses_luminal = 0.0;
  Real coprophagy_ingested_cells = 0.0;
  Real coprophagy_exported_cells = 0.0;
  Real compensated_expected_stocks = 0.0;
  bool has_compensated_expected = false;

  [[nodiscard]] Real expected_stocks() const {
    if (has_compensated_expected) {
      return compensated_expected_stocks;
    }
    return initial_cells + mucosal_births + luminal_births +
           mucosal_exit_upscale + luminal_immigrations +
           coprophagy_ingested_cells - stool_exports -
           luminal_deaths - mucosal_deaths - purged;
  }
};

// Explicit stool-flux compartment (PR-C2 / ADV-014): accumulates surviving
// Region 2 (DescendingSigmoid) luminal outflow per lineage and per strain into
// both a resettable sampling window (e.g. daily 24 h pellet) and cumulative
// totals satisfying |sum(cum_lineage_counts) - ledger.stool_exports| <= 1e-12.
struct StoolFluxCompartment {
  std::map<TagID, Real> window_lineage_counts;
  std::map<TagID, Real> cum_lineage_counts;
  std::map<TagID, Int> lineage_strain_ids;
  std::map<Int, Real> window_strain_counts;
  std::map<Int, Real> cum_strain_counts;
  Real window_start_s = 0.0;
  Real window_end_s = 0.0;
  Real total_stool_exports = 0.0;
  Real pre_v4_unallocated_exports = 0.0;

  void clear() {
    window_lineage_counts.clear();
    cum_lineage_counts.clear();
    lineage_strain_ids.clear();
    window_strain_counts.clear();
    cum_strain_counts.clear();
    window_start_s = 0.0;
    window_end_s = 0.0;
    total_stool_exports = 0.0;
    pre_v4_unallocated_exports = 0.0;
  }

  void reset_window(Real now_s) {
    window_lineage_counts.clear();
    window_strain_counts.clear();
    window_start_s = now_s;
    window_end_s = now_s;
  }

  void add_export(TagID lineage_id, Int strain_id, Real count, Real now_s) {
    window_end_s = now_s;
    if (count <= 0.0) return;
    window_lineage_counts[lineage_id] += count;
    cum_lineage_counts[lineage_id] += count;
    lineage_strain_ids[lineage_id] = strain_id;
    window_strain_counts[strain_id] += count;
    cum_strain_counts[strain_id] += count;
    total_stool_exports += count;
  }

  [[nodiscard]] Real window_total() const {
    Real sum = 0.0;
    for (const auto& [id, c] : window_lineage_counts) {
      (void)id;
      sum += c;
    }
    return sum;
  }

  [[nodiscard]] Real cum_total() const {
    Real sum = 0.0;
    for (const auto& [id, c] : cum_lineage_counts) {
      (void)id;
      sum += c;
    }
    return sum;
  }
};

// Per-region C/S/R phenotype census summary (PR-C2 / ADV-013).
struct RegionPhenotypeCensus {
  Real mucosa_c_cells = 0.0;
  Real mucosa_s_cells = 0.0;
  Real mucosa_r_cells = 0.0;
  Real lumen_c_cells = 0.0;
  Real lumen_s_cells = 0.0;
  Real lumen_r_cells = 0.0;
  Real stool_window_c_cells = 0.0;
  Real stool_window_s_cells = 0.0;
  Real stool_window_r_cells = 0.0;
  Real toxin_kill_deaths_cum = 0.0;
  Real sos_lysis_deaths_cum = 0.0;
  Real prophage_lytic_deaths_cum = 0.0;
  Real mucosa_inner_cells = 0.0;
  Real mucosa_outer_cells = 0.0;
};

// Per-step observables for one region's luminal compartment.
struct LumenObservables {
  Real total_cells = 0.0;
  Int n_lineages = 0;
  Real mean_mu_per_s = 0.0;
  LuminalScalars scalars;
};

// One HAPC event drawn for the step; `regions` are the indices the
// event's propagation path covers this step.
struct HapcEvent {
  bool fired = false;
  bool antegrade = true;
  Int origin = 0;
  std::vector<bool> regions{false, false, false};
};

class ColonicChain {
 public:
  ColonicChain();
  ~ColonicChain();
  ColonicChain(ColonicChain&&) = delete;
  ColonicChain& operator=(ColonicChain&&) = delete;
  ColonicChain(const ColonicChain&) = delete;
  ColonicChain& operator=(const ColonicChain&) = delete;

  void init(const SimulationConfig& cfg);
  void init_from_checkpoint(const SimulationConfig& cfg,
                            const std::string& h5_file);
  int run();

  // One chain timestep of length cfg.time.bio_dt (exposed for tests).
  void step(Real dt);

  // INTERFACES_V2 (PR-B2): one ecological macro step of length
  // layer3.ecological_macro_dt_s, executing exact internal bio_dt substeps.
  void step_macro();

  // Deterministic full-state fingerprint over segment fingerprints,
  // luminal counts/exemplars, scalars, and ledger counters.
  [[nodiscard]] uint64_t fingerprint() const;

  // Test hook: permute region processing order for a step. Under G3
  // the trajectory must be identical for any permutation.
  void permute_region_order_for_testing(const std::vector<Int>& order);

  struct RegionView {
    const MucusSegment& segment;
    const LumenCompartment& lumen;
    const Layer3RegionConfig& config;
  };
  [[nodiscard]] RegionView region(Int i) const {
    return {*regions_[static_cast<size_t>(i)].segment,
            regions_[static_cast<size_t>(i)].lumen,
            region_cfg(static_cast<RegionKind>(i))};
  }
  [[nodiscard]] const Layer3RegionConfig& region_cfg(RegionKind r) const;
  [[nodiscard]] const ChainLedger& ledger() const { return ledger_; }
  [[nodiscard]] TerminationCause termination_cause() const {
    return termination_cause_;
  }
  [[nodiscard]] const std::string& termination_detail() const {
    return termination_detail_;
  }
  [[nodiscard]] Real time() const { return time_; }
  [[nodiscard]] Int step_count() const { return step_count_; }
  [[nodiscard]] Real stocks() const;
  [[nodiscard]] Real ledger_rel_err() const;
  [[nodiscard]] bool ledger_closed() const;
  [[nodiscard]] LumenObservables lumen_observables(Int i) const;
  [[nodiscard]] Real stool_cfu_per_g() const;
  [[nodiscard]] interfaces_v2::FocalExitScaling region_focal_scaling(
      Int i) const;
  [[nodiscard]] RegionMucosalCouplingObservables
  region_coupling_observables(Int i) const;
  [[nodiscard]] Real whole_mucosa_cfu_ml() const;

  // Harmonized Layer-2 -> Layer-3 Option B / Track B & C read-only exports.
  [[nodiscard]] RegionMicroEcologyExport region_micro_ecology(
      size_t region_idx) const;
  [[nodiscard]] std::vector<RegionMicroEcologyExport>
  export_region_micro_ecology() const;
  [[nodiscard]] LumenBoundaryState lumen_boundary_state(
      size_t region_idx) const;

  // Stage 1 Track C (PR-C1): read-only access to the frozen ecology engine
  // when layer3.ecology_v2_enabled == true (nullptr otherwise).
  [[nodiscard]] const ColicinEcologyEngine* ecology_v2() const noexcept {
    return ecology_v2_.get();
  }

  // Stage 1 Track C (PR-C2): explicit stool-flux compartment & census accessors.
  [[nodiscard]] const StoolFluxCompartment& stool() const noexcept {
    return stool_;
  }
  void reset_stool_window() { stool_.reset_window(time_); }
  [[nodiscard]] bool stool_ledger_consistent() const;
  [[nodiscard]] RegionPhenotypeCensus region_phenotype_census(Int i) const;

  // Multi-host co-housing coprophagy & telemetry hooks.
  [[nodiscard]] const std::vector<std::pair<Int, Real>>&
  last_step_stool_by_strain() const noexcept {
    return last_step_stool_by_strain_;
  }
  void inject_coprophagy_cells(Int strain_id, const StrainSpecV2* donor_spec,
                               Real count);
  void record_coprophagy_export(Real count);
  Real purge_strain(Int strain_id);
  void immigrate_strain(const StrainSpecV2& spec, Real count);
  [[nodiscard]] const SimulationConfig& config() const { return *cfg_; }
  [[nodiscard]] const HapcEvent& last_hapc() const noexcept {
    return last_hapc_;
  }
  [[nodiscard]] static const char* timeseries_header() noexcept;
  [[nodiscard]] static const char* strain_timeseries_header() noexcept;
  void emit_timeseries_row(std::ofstream& out) const;
  void emit_strain_timeseries_rows(std::ofstream& out) const;

  // Checkpoint I/O (requires GUTIBM_HDF5).
  void write_checkpoint(const std::filesystem::path& path) const;

 private:
  struct RegionState {
    std::unique_ptr<MucusSegment> segment;
    LumenCompartment lumen;
    TagID next_deposit_tag = 0;  // prefix | (0xFF<<48) | serial
    Real exit_upscale = 0.0;     // cumulative (1/area_fraction - 1) mucosal exits
    Real cont_mucosal_births = 0.0;
    Real cont_mucosal_deaths = 0.0;
    Real last_step_mucosal_exits = 0.0;
    Real last_shed_to_lumen_rate_per_s = 0.0;
    Real last_pool_reseed_rate_per_s = 0.0;
    Real last_colicin_kill_rate_per_s = 0.0;
    Real last_sos_lysis_rate_per_s = 0.0;
    Real last_external_arrival_rate_per_s = 0.0;
    std::vector<Real> last_arrival_strain_weights;
  };

  void validate_config() const;
  [[nodiscard]] Real region_area_fraction(Int r) const;
  [[nodiscard]] Real effective_region_f_ecoli(Int r) const;
  [[nodiscard]] bool is_sparse_v2_active() const;
  [[nodiscard]] Real applied_exit_scale(Int r) const;
  // Shared init prelude for init() and init_from_checkpoint(): resolves
  // the uniform-aware region rows, the shared luminal physiology, and the
  // empty regions/order containers.
  void resolve_common_config(const SimulationConfig& cfg);
  // Emplaces and derives one region's SimulationConfig copy.
  SimulationConfig& emplace_region_cfg(const SimulationConfig& cfg, Int r);
  // Attaches the pool-exit sink and the region contraction override.
  void wire_region(Int r);
  [[nodiscard]] std::vector<Agent> seed_lumen_exemplars() const;
  [[nodiscard]] size_t resolve_strain_index(const Agent& exemplar) const;
  [[nodiscard]] std::vector<Real> normalize_lumen_strain_weights(
      const LumenCompartment& lumen) const;
  void process_reattach(Int r, Real dt, const LumenStepPlan& plan,
                        std::map<TagID, Int>& deposited);
  void update_region_step_metrics(Int r, Real dt, Real pre_mucosal_cells,
                                  const SegmentEcologySummary& pre_eco,
                                  const SegmentLedger& pre_ledger);
  [[nodiscard]] bool step_mucosal_phase(Real dt);
  void step_luminal_phase(Real dt);
  void refresh_mucosal_ledger();
  void sync_from_ecology_v2();
  [[nodiscard]] std::shared_ptr<const layer2::PatchTableV2>
  load_shared_patch_table_v2(const SimulationConfig& cfg) const;
  [[nodiscard]] HapcEvent draw_hapc(Real dt, Int step_index) const;
  [[nodiscard]] Real hapc_rate_per_s(Real time_s) const;
  void write_provenance(const std::string& path) const;
  void terminate(TerminationCause cause, std::string detail);

  static uint64_t mix_seed(uint64_t seed, uint64_t a, uint64_t b);
  static uint64_t mix_seed(uint64_t seed, uint64_t a);
  static uint64_t mix_seed(uint64_t seed, const char* tag);

  const SimulationConfig* cfg_ = nullptr;
  LumenPhysio physio_;
  std::vector<Layer3RegionConfig> regions_cfg_;  // resolved (uniform-aware)
  std::vector<RegionState> regions_;             // kRegionCount
  std::vector<Agent> strain_exemplars_;          // founder exemplars for continuous exits
  // Per-region SimulationConfig copies backing each segment's cfg_
  // pointer; deque so addresses are stable across the init loop.
  std::deque<SimulationConfig> region_cfgs_;
  std::vector<Int> order_;                     // region processing order
  HapcEvent last_hapc_;

  std::unique_ptr<ColicinEcologyEngine> ecology_v2_;
  std::vector<std::pair<Int, Real>> last_step_stool_by_strain_;
  ChainLedger ledger_;
  StoolFluxCompartment stool_;
  std::array<Real, kRegionCount> last_mean_mu_{};
  std::array<interfaces_v2::FocalExitScaling, kRegionCount> region_scaling_{};
  bool purged_ = false;
  bool restored_from_checkpoint_ = false;

  Real time_ = 0.0;
  Int step_count_ = 0;
  TerminationCause termination_cause_ = TerminationCause::IncompleteUnknown;
  std::string termination_detail_;
};

}  // namespace gutibm

#endif  // GUTIBM_LAYER3_CHAIN_H
