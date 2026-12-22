/* -----------------------------------------------------------------------
   GutIBM – Layer-3 Multi-Host Co-Housing Cage Engine (COL-07: Kirkup &
   Riley 2004, Nature 3-mouse co-housed C-S-R cyclic dominance).

   Synchronizes cohousing_n_hosts ColonicChain instances in lockstep and
   couples them via mass-conserving stochastic fecal-oral coprophagy from
   cage-mates' unconsumed StoolFluxCompartment pools into each recipient's
   proximal cecum lumen (Region 0).

   Invariants enforced by construction:
     1. Zero-rate exact equivalence: coprophagy_transfer_rate_per_day == 0
        reproduces exact independent single-host ColonicChain trajectories.
     2. Host-index permutation invariance (G3 extension): all per-recipient
        PRNG streams are keyed by host_seed (not slot index) and all cross-
        host sums iterate in canonical ascending host_seed order.
     3. Exact cage-wide mass conservation & non-negativity:
          sum(coprophagy_ingested) == sum(coprophagy_exported)
          cage_stocks == sum(initial) + sum(births + upscale + immigrations)
                         - sum(net_stool) - sum(deaths) - sum(purged)
        within relative tolerance <= 1e-12.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER3_COHOUSING_CAGE_H
#define GUTIBM_LAYER3_COHOUSING_CAGE_H

#include "chain.h"
#include "input_parser.h"
#include "termination.h"
#include "types.h"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace gutibm {

struct CageLedger {
  Real initial_cells = 0.0;
  Real mucosal_births = 0.0;
  Real luminal_births = 0.0;
  Real mucosal_exit_upscale = 0.0;
  Real luminal_immigrations = 0.0;
  Real gross_stool_exports = 0.0;
  Real coprophagy_ingested_cells = 0.0;
  Real coprophagy_exported_cells = 0.0;
  Real coprophagy_pellet_cleared_cells = 0.0;
  Real luminal_deaths = 0.0;
  Real mucosal_deaths = 0.0;
  Real purged = 0.0;
  Int coprophagy_events = 0;
  Real compensated_expected_stocks = 0.0;
  bool has_compensated_expected = false;

  [[nodiscard]] Real net_stool_exports() const noexcept {
    return gross_stool_exports - coprophagy_exported_cells;
  }

  [[nodiscard]] Real transfer_imbalance() const noexcept {
    return std::abs(coprophagy_ingested_cells - coprophagy_exported_cells);
  }

  [[nodiscard]] Real expected_stocks() const noexcept {
    if (has_compensated_expected) {
      return compensated_expected_stocks +
             (coprophagy_exported_cells - coprophagy_ingested_cells);
    }
    return initial_cells + mucosal_births + luminal_births +
           mucosal_exit_upscale + luminal_immigrations - net_stool_exports() -
           luminal_deaths - mucosal_deaths - purged;
  }
};

struct CageCsrTotals {
  Real c_cells = 0.0;
  Real s_cells = 0.0;
  Real r_cells = 0.0;
  Real total_cells = 0.0;
};

class MultiHostCageDriver {
 public:
  MultiHostCageDriver() = default;
  ~MultiHostCageDriver() = default;
  MultiHostCageDriver(const MultiHostCageDriver&) = delete;
  MultiHostCageDriver& operator=(const MultiHostCageDriver&) = delete;
  MultiHostCageDriver(MultiHostCageDriver&&) = delete;
  MultiHostCageDriver& operator=(MultiHostCageDriver&&) = delete;

  // Initialize with canonical per-host seeds: cfg.seed + host_idx.
  void init(const SimulationConfig& cfg);

  // Initialize with explicit per-host seeds (supports G3 permutation tests).
  void init(const SimulationConfig& cfg,
            const std::vector<uint64_t>& host_seeds);

  void step(Real dt);
  int run();

  [[nodiscard]] size_t n_hosts() const noexcept { return hosts_.size(); }
  [[nodiscard]] const ColonicChain& host(size_t h) const {
    return *hosts_.at(h);
  }
  [[nodiscard]] const std::vector<uint64_t>& host_seeds() const noexcept {
    return host_seeds_;
  }
  [[nodiscard]] const CageLedger& ledger() const noexcept {
    return cage_ledger_;
  }
  [[nodiscard]] Real cage_stocks() const noexcept;
  [[nodiscard]] Real remaining_bedding_cells() const noexcept;
  [[nodiscard]] Real bedding_ledger_rel_err() const noexcept;
  [[nodiscard]] Real cage_ledger_rel_err() const noexcept;
  [[nodiscard]] bool cage_ledger_closed() const noexcept;

  // Mass-conserving ecological intervention hooks (for tests & protocols).
  Real purge_strain_in_host(size_t h, Int strain_id);
  Real purge_strain_in_all_hosts(Int strain_id);
  void immigrate_strain_in_host(size_t h, const StrainSpecV2& spec, Real count);
  void set_coprophagy_transfer_rate_per_day(Real rate);
  [[nodiscard]] Real time() const noexcept { return time_; }
  [[nodiscard]] Int step_count() const noexcept { return step_count_; }
  [[nodiscard]] Int cum_coprophagy_events() const noexcept {
    return cage_ledger_.coprophagy_events;
  }
  [[nodiscard]] TerminationCause termination_cause() const noexcept {
    return termination_cause_;
  }
  [[nodiscard]] const std::string& termination_detail() const noexcept {
    return termination_detail_;
  }
  [[nodiscard]] const std::map<Int, Real>& available_stool_by_strain(
      size_t h) const {
    return available_stool_by_strain_.at(h);
  }
  [[nodiscard]] std::map<Int, Real> host_strain_totals(size_t h) const;
  [[nodiscard]] std::map<Int, Real> cage_strain_totals() const;
  [[nodiscard]] CageCsrTotals host_csr_totals(size_t h) const;
  [[nodiscard]] CageCsrTotals cage_csr_totals() const;

  [[nodiscard]] static const char* cage_timeseries_header() noexcept;
  [[nodiscard]] static std::filesystem::path derive_host_file_path(
      const std::string& base_path, size_t host_idx);
  [[nodiscard]] static std::filesystem::path derive_cage_timeseries_path(
      const std::string& timeseries_path);

  void write_checkpoint(const std::filesystem::path& path) const;
  void init_from_checkpoint(const SimulationConfig& cfg,
                            const std::string& h5_file);

 private:
  void validate_cage_config(const SimulationConfig& cfg,
                            const std::vector<uint64_t>& host_seeds) const;
  void decay_host_bedding_pool(size_t h, Real dt);
  bool advance_host_step(size_t h, Real dt, bool& all_extinct);
  [[nodiscard]] std::vector<Real> snapshot_donor_stool_totals() const;
  [[nodiscard]] std::vector<std::vector<Real>> sample_single_donor_demands(
      Real dt, const std::vector<Real>& avail_total);
  void execute_donor_transfers(size_t donor_idx, Real avail_total_j,
                               const std::vector<std::vector<Real>>& demand);
  Real transfer_donor_strains_to_recipient(
      size_t donor_idx, size_t recip_idx, Real transfer_ij, Real avail_total_j,
      const std::map<Int, Real>& snapshot_j);
  void apply_coprophagy_step(Real dt);
  void refresh_cage_ledger();
  void emit_aggregate_timeseries_rows(std::ofstream& out) const;
  void emit_aggregate_strain_timeseries_rows(std::ofstream& out) const;
  void emit_cage_timeseries_rows(std::ofstream& out) const;
  void emit_periodic_telemetry(std::ofstream& agg_ts, std::ofstream& cage_ts,
                               std::vector<std::ofstream>& host_ts,
                               std::ofstream& agg_strain_ts,
                               std::vector<std::ofstream>& host_strain_ts) const;
  void write_provenance(const std::string& path) const;
  void terminate(TerminationCause cause, std::string detail);

  SimulationConfig base_cfg_;
  std::vector<SimulationConfig> host_cfgs_;
  std::vector<uint64_t> host_seeds_;
  std::vector<size_t> sorted_hosts_;
  std::vector<std::unique_ptr<ColonicChain>> hosts_;

  // Unconsumed cage-mate stool pools (per host -> strain_id -> viable cells).
  std::vector<std::map<Int, Real>> available_stool_by_strain_;
  // Cached donor strain specs (per host -> strain_id -> StrainSpecV2).
  std::vector<std::map<Int, StrainSpecV2>> donor_strain_specs_;

  CageLedger cage_ledger_;
  Real time_ = 0.0;
  Int step_count_ = 0;
  TerminationCause termination_cause_ = TerminationCause::IncompleteUnknown;
  std::string termination_detail_;
};

}  // namespace gutibm

#endif  // GUTIBM_LAYER3_COHOUSING_CAGE_H
