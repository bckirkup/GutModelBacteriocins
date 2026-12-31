/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 1: Layer-2 mucus segment

   One segment couples `n_patches` mucosal patches through a single
   luminal transit pool. Every patch is a lightweight tabulated colony
   whose growth/capacity is interpolated from the CARBON_LADDER_CAMPAIGN
   (#314) ladder; optionally one slot is substituted by a live
   Simulation instance as the audit gate.

   Design contract: docs/SPEC13_IMPLEMENTATION_REVIEW.md
     S1 two loss channels (single-cell washout, contraction fragment)
        feed one luminal pool with distinct reseeding kernels; exactly
        one debit per departing agent.
     S2 a crypt-type patch discounts disruption by type only — no
        agent-level in_crypt double discount exists at Layer 2.
     S5 per-patch status is independent of run TerminationCause.
     G2 contraction = per-step Bernoulli(rate*dt), fired after
        physics/migration and before washout/cleanup.
     G3 all draws use streams seeded by stable ids — results are
        invariant to patch iteration order, rank count, and device.
     G4 pool/colonist serialization reuses agent_transfer format.
     G5 occupancy is type-stratified; segment mean =
        sum_t f_t * occ_t * density_t and is never quoted bare.
     G6 CFU/cm^2 is reported alongside volumetric density.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_SEGMENT_H
#define GUTIBM_LAYER2_SEGMENT_H

#include "agent.h"
#include "layer2_config.h"
#include "random.h"
#include "simulation.h"
#include "termination.h"
#include "types.h"

#ifdef GUTIBM_HDF5
extern "C" {
#include <hdf5.h>
}
#endif

#include <array>
#include <cstdint>
#include <deque>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace gutibm {

namespace layer2 {
class PatchTableV2;
}  // namespace layer2

struct SimulationConfig;

// One mucosal patch. `colonists` are real Agent objects so BI-locus
// composition, lineage, and serialization are uniform between the pool
// and patch containers.
struct Patch {
  Int id = 0;
  PatchType type = PatchType::ExposedProximal;
  PatchStatus status = PatchStatus::Active;
  std::vector<Agent> colonists;
  // Cell tags are patch-scoped: (id + 1) << 32 | local serial. This keeps
  // tags (and the pool-packet stream keys derived from them) stable
  // under patch iteration permutations (G3).
  TagID next_cell_tag = 0;
  Int baseline_count = 0;        // post-seed count; bloom guard reference
  Real bloom_excess_since = -1;  // sim time the population first exceeded bound
  bool disrupted = false;        // this step's contraction decision
  bool live = false;             // audit slot: stepped via Simulation
  bool focal_active = true;      // INTERFACES_V2 small-host focal habitat mask
  RNG rng;
  // Option B (PR-A3) 2D lattice coordinates and genotype-aware dual-stratum
  // cell stocks (empty when genotype_aware_tabulated is inactive).
  Int ix = 0;
  Int iy = 0;
  std::vector<Real> n_inner_by_strain;
  std::vector<Real> n_outer_by_strain;
};

// A clonal or single-cell packet in luminal transit.
struct LuminalPacket {
  uint64_t id = 0;
  PacketKind kind = PacketKind::Single;
  std::vector<Agent> cells;
  Real entry_time = 0.0;
  RNG rng;
};

// Population ledger for the closure gate: every cell is either in a
// patch, in the pool, exported distally, biologically dead, or never
// existed. Internal patch<->pool transfers are net-zero; closure reads
//   stocks == initial + births + external_arrivals
//             - distal_losses - biological_deaths.
// `external_arrivals` counts cells injected by a Layer-3 driver via
// try_deposit (a mucosal arrival crossing the luminal boundary is a
// transfer-in at this ledger, which the chain ledger pairs with a
// luminal decrement). `biological_deaths` is the only channel that
// removes a cell without a packet: kills inside a live patch
// (colicin/CDI/lysis) harvested from the embedded Simulation's
// StepEvents mortality counters each step, decomposed into
// `sos_lysis_deaths`, `toxin_kill_deaths`, and `prophage_lytic_deaths`.
struct SegmentLedger {
  Int initial_cells = 0;
  Int births = 0;
  Int washout_departures = 0;      // cells patch->pool, single channel
  Int contraction_departures = 0;  // cells patch->pool, fragment channel
  Int edge_departures = 0;         // cells patch->pool, growth-edge channel
  Int reseeds = 0;                 // cells pool->patch
  Int distal_losses = 0;           // cells pool->distal exit
  Int external_arrivals = 0;       // cells external->patch (Layer-3)
  Int biological_deaths = 0;       // cells killed inside a live patch
  Int sos_lysis_deaths = 0;        // producer SOS/bacteriocin lysis deaths
  Int toxin_kill_deaths = 0;       // receptor colicin + CDI kill deaths
  Int prophage_lytic_deaths = 0;   // Spec 14 temperate prophage lytic deaths
  Real pulse_washout = 0.0;        // cells flushed by scheduled layer2.pulses
  Real pulse_deaths = 0.0;         // cells killed by scheduled layer2.pulses

  [[nodiscard]] Real expected_stocks() const {
    return initial_cells + births + external_arrivals - distal_losses -
           biological_deaths - pulse_washout - pulse_deaths;
  }
};

struct TypeObservables {
  Int n_patches = 0;
  Int n_occupied = 0;
  Int n_halted = 0;
  Real occupancy = 0.0;
  Real mean_density_occupied = 0.0;  // cells/mL over occupied patches
};

struct SegmentObservables {
  std::array<TypeObservables, kPatchTypeCount> per_type{};
  Real segment_mean_cfu_ml = 0.0;
  Real segment_cfu_cm2 = 0.0;
  Int pool_cells = 0;
  Int pool_packets = 0;
  Int patch_cells = 0;
  Int n_occupied_total = 0;
};

struct AuditRecord {
  Real time = 0.0;
  Int patch_id = -1;
  Int n_live = 0;
  Int n_shadow = 0;
  Real rel_diff = 0.0;
};

struct HaltedPatchRecord {
  Int patch_id = -1;
  PatchStatus status = PatchStatus::Active;
  Int halt_step = 0;
  Real halt_time_s = 0.0;
};

struct PulseEventRecord {
  Int pulse_index = -1;
  Int step = 0;
  Real time_s = 0.0;
  Real washed_out = 0.0;
  Real killed = 0.0;
  Int patches_affected = 0;
};

// Compact 2D patch-lattice snapshot record for PR-A4b binary snapshots.
struct LatticePatchSnapshot {
  uint16_t patch_id = 0;
  uint8_t ix = 0;
  uint8_t iy = 0;
  uint8_t patch_type = 0;
  uint16_t n_inner_c = 0;
  uint16_t n_inner_s = 0;
  uint16_t n_inner_r = 0;
  uint16_t n_outer_c = 0;
  uint16_t n_outer_s = 0;
  uint16_t n_outer_r = 0;
};

// Area-normalized dual-stratum segment ecology summary for PR-A4b and PR-A5.
struct SegmentEcologySummary {
  Real inner_cells = 0.0;
  Real outer_cells = 0.0;
  Real pool_cells = 0.0;
  Real segment_area_mm2 = 0.0;
  Real inner_thickness_um = 0.0;
  Real outer_thickness_um = 0.0;
  Real inner_density_per_mm2 = 0.0;
  Real outer_density_per_mm2 = 0.0;
  Real outer_to_inner_vol_ratio = 0.0;
  Real inner_occupancy_frac = 0.0;
  Real outer_occupancy_frac = 0.0;
  std::vector<Real> cells_by_strain;
  Real cum_sos_lyses = 0.0;
  Real cum_colicin_kills = 0.0;
  Real delta_f_producer = 0.0;
  Real max_ledger_rel_err = 0.0;
  uint64_t max_negative_o2_excursions = 0;
  std::string patch_table_version;
};

// Exact floating-point conservation ledger for genotype-aware dual-stratum mode.
struct ContinuousSegmentLedger {
  Real initial_cells = 0.0;
  Real births = 0.0;
  Real external_arrivals = 0.0;
  Real washout = 0.0;
  Real sos_lyses = 0.0;
  Real colicin_kills = 0.0;
  Real pool_exit = 0.0;
};

// Internal bookkeeping for a live audit slot.
struct LivePatchState {
  std::unique_ptr<Simulation> sim;
  std::vector<Agent> harvested_singles;   // washout exports pending packets
  std::vector<std::vector<Agent>> harvested_fragment_runs;
  Real pending_fragment_fraction = 0.0;      // legacy loss envelope pre-step
  Real pending_fragment_harvest_scale = 1.0;   // per-cell harvest probability
  RNG fragment_rng;                            // accessibility shelter draws
  Patch shadow;                           // tabulated twin for the discrepancy
  Real window_start_time = -1;
  bool shadow_valid = false;
  Int last_live_birth_count = 0;
  Int last_live_death_count = 0;          // cumulative mortality counters seen
  Int last_live_sos_lysis_count = 0;      // cumulative SOS/bacteriocin lysis seen
  Int last_live_toxin_kill_count = 0;     // cumulative colicin/CDI kills seen
  Int last_live_prophage_lytic_count = 0; // cumulative Spec 14 prophage kills seen
  Int last_live_immigration_count = 0;    // cumulative luminal inoculation arrivals seen
  TagID live_seed = 0;                // resolved Simulation seed (provenance)
  // Cumulative cells exported patch->pool per founder lineage
  // (single-channel cells + fragment-channel cells).
  std::unordered_map<TagID, Int> emigrants_by_lineage;
};

class MucusSegment {
 public:
  // Out-of-line ctor: LivePatchState/table_ hold unique_ptrs to
  // forward-declared types; instantiation must stay in segment.cpp.
  MucusSegment();
  ~MucusSegment();
  // Non-movable: audit hooks registered on live patches capture `this`.
  MucusSegment(MucusSegment&&) = delete;
  MucusSegment& operator=(MucusSegment&&) = delete;
  MucusSegment(const MucusSegment&) = delete;
  MucusSegment& operator=(const MucusSegment&) = delete;

  void init(const SimulationConfig& cfg);
  void init_from_checkpoint(const SimulationConfig& cfg,
                            const std::string& h5_file);
  int run();

  // One segment timestep of length cfg.time.bio_dt (exposed for tests).
  void step(Real dt);

  // Deterministic full-state fingerprint: covers per-patch population,
  // type, status, pool packet kinds/sizes, and ledger counters. Order of
  // `order_` does not enter the hash (keys are stable patch/packet ids).
  [[nodiscard]] uint64_t fingerprint() const;

  // Test hook: permute the per-step patch iteration order. Under G3 the
  // trajectory must be identical for any permutation.
  void permute_patch_order_for_testing(const std::vector<Int>& order);
  void set_patch_status_for_testing(Int patch_id, PatchStatus status);

  // Test-only readback of the effective Layer-2 receptor-ligand concentration
  // after Layer-3 region inheritance/override resolution.
  [[nodiscard]] Real colicin_ligand_conc_mol_m3_for_testing() const;

  // Layer-3 coupling hooks (all inert in standalone Layer-2 runs).
  // Override the contraction frequency for subsequent steps (rate < 0
  // restores the config value); the chain driver uses this to apply
  // the k0 + alpha_HAPC * I_HAPC(t) schedule per region.
  void set_contraction_rate_per_min(Real rate_per_min);
  // Route pool distal exits to a caller instead of dropping them. The
  // cells still count as distal_losses at this ledger; the receiving
  // (luminal) ledger books the same cells as arrivals.
  void set_pool_exit_sink(std::function<void(std::vector<Agent>&&)> sink);
  // Route continuous genotype-tabulated pool distal exits (cells by strain) to
  // a caller (Layer-3 ColonicChain) instead of dropping them.
  void set_continuous_pool_exit_sink(
      std::function<void(const std::vector<Real>&)> sink);
  // Suppress standalone segment-level PopulationStop when an external luminal
  // compartment (Layer-3 ColonicChain) can re-colonize empty Active patches.
  void set_allow_empty_survival(bool allow) { allow_empty_survival_ = allow; }
  // One external arrival attempt into the mucosal layer: the target
  // patch is drawn via `stream_key` (caller supplies an order-stable key
  // so results are order-invariant under G3). The draw is uniform at the
  // legacy neutral mucus accessibility and uniformly penetration-attenuated
  // below it.
  // Succeeds when the draw lands on an Active patch (and for a live
  // patch, within-domain coordinates after outermost-cell z-landing);
  // returns false otherwise and the caller keeps the cell.
  bool try_deposit(Agent&& a, uint64_t stream_key);

  [[nodiscard]] const std::vector<Patch>& patches() const { return patches_; }
  [[nodiscard]] const std::deque<LuminalPacket>& pool() const { return pool_; }
  [[nodiscard]] const SegmentLedger& ledger() const { return ledger_; }
  [[nodiscard]] SegmentObservables observables() const;
  [[nodiscard]] Int patch_count(const Patch& patch) const;

  // Read-only traversal of every live patch colonist (testing/audit
  // observability; no RNG draws).
  template <typename Fn>
  void for_each_colonist(Fn&& f) const;
  // Same traversal with the owning patch (per-patch strain censuses).
  template <typename Fn>
  void for_each_patch_colonist(Fn&& f) const;
  [[nodiscard]] TerminationCause termination_cause() const {
    return termination_cause_;
  }
  [[nodiscard]] const std::string& termination_detail() const {
    return termination_detail_;
  }
  [[nodiscard]] Real time() const { return time_; }
  [[nodiscard]] Int step_count() const { return step_count_; }
  [[nodiscard]] const std::vector<AuditRecord>& audit_records() const {
    return audit_records_;
  }
  [[nodiscard]] const std::vector<HaltedPatchRecord>& halted_patches() const {
    return halted_patches_;
  }
  [[nodiscard]] const std::vector<PulseEventRecord>& pulse_events() const {
    return pulse_events_;
  }
  [[nodiscard]] SimulationConfig live_config_for(const Patch& patch) const;
  [[nodiscard]] bool ledger_closed() const;

  // Decoupled smooth mucus barrier accessors (PR-A3).
  [[nodiscard]] bool has_decoupled_mucus() const;
  [[nodiscard]] Real effective_inner_penetration() const;
  [[nodiscard]] Real effective_outer_retention() const;
  [[nodiscard]] Real accessibility_penetration_scale() const;
  [[nodiscard]] Real effective_disruption_prob(PatchType type) const;
  [[nodiscard]] Real effective_single_cell_loss_per_s(PatchType type) const;
  [[nodiscard]] Real effective_agent_loss_fraction(PatchType type) const;
  [[nodiscard]] Real effective_reattach_prob_per_transit() const;
  [[nodiscard]] Real effective_establish_prob_single() const;
  [[nodiscard]] Real pool_exit_rate_scale() const;
  [[nodiscard]] Real effective_mucosal_acid_inhibition() const;
  [[nodiscard]] Int active_focal_patch_count() const;

  // Genotype-aware dual-stratum tabulated patches, 2D lattice & PR-A4b/PR-A5
  // read-only contracts (PR-A3).
  [[nodiscard]] bool genotype_aware_tabulated_active() const {
    return genotype_tabulated_active_;
  }
  [[nodiscard]] std::vector<LatticePatchSnapshot>
  lattice_patch_snapshots() const;
  [[nodiscard]] SegmentEcologySummary ecology_summary() const;
  void deposit_to_outer_stratum(const std::vector<Real>& cells_by_strain);
  void set_patch_strain_counts(Int patch_id,
                               const std::vector<Real>& n_inner,
                               const std::vector<Real>& n_outer);
  void reset_ecology_baseline();
  [[nodiscard]] Real f_producer() const;
  [[nodiscard]] Real f_producer_initial() const { return f_producer_initial_; }
  [[nodiscard]] Real delta_f_producer() const {
    return f_producer() - f_producer_initial_;
  }
  [[nodiscard]] Real cum_sos_lyses() const { return cum_sos_lyses_; }
  [[nodiscard]] Real cum_colicin_kills() const { return cum_colicin_kills_; }
  [[nodiscard]] Real max_ledger_rel_err() const { return max_ledger_rel_err_; }
  // Exact total mucosal cell stock (continuous inner/outer/pool + live slot
  // living agents + discrete pool packets in genotype-aware mode; integer
  // patch+pool cells in legacy mode).
  [[nodiscard]] Real total_exact_mucosal_cells() const;
  [[nodiscard]] const std::vector<Real>& pool_by_strain() const {
    return pool_by_strain_;
  }
  [[nodiscard]] const std::vector<Real>& pool_single_by_strain() const {
    return pool_single_by_strain_;
  }
  [[nodiscard]] const std::vector<Real>& pool_fragment_by_strain() const {
    return pool_fragment_by_strain_;
  }
  [[nodiscard]] const std::vector<StrainColicinRole>& strain_roles() const {
    return strain_roles_;
  }
  [[nodiscard]] Real live_shadow_parity_ratio() const;
  [[nodiscard]] size_t live_slot_count() const;
  [[nodiscard]] const Simulation* live_slot_simulation(size_t slot_idx) const;
  [[nodiscard]] Int live_slot_patch_id(size_t slot_idx) const;

  // Checkpoint I/O (requires GUTIBM_HDF5; throws ConfigError otherwise).
  void write_checkpoint(const std::string& path) const;
  // Layer-3 checkpoint I/O: state nests under `prefix` inside `path`
  // ("" = the standalone layout). `truncate` controls whether the file
  // is recreated (first region of a chain) or opened for append.
  void write_checkpoint_group(const std::string& path,
                              const std::string& prefix,
                              bool truncate) const;
  void init_from_checkpoint_group(const SimulationConfig& cfg,
                                  const std::string& path,
                                  const std::string& prefix);

 private:
  friend struct SingleSlotReentryFixture;

  // init helpers
  void validate_config() const;
  void assign_patch_types();
  void apply_focal_active_mask();
  void seed_initial_colonists();
  void seed_initial_pool();
  void admissibility_check() const;
  void init_live_slots();

  // per-step phases
  // `ledger=true` accounts births/departures into the real ledger and
  // pool; the audit shadow passes false so its fictional dynamics never
  // touch the real counters.
  void grow_tabulated(Patch& patch, Real dt, bool ledger);
  void contract_tabulated(Patch& patch, bool ledger);
  void washout_tabulated(Patch& patch, Real dt, bool ledger);
  void step_live(Patch& patch, Real dt);
  void harvest_live_fragments(LivePatchState& st);
  void pool_phase(Real dt);
  void apply_pulses(Real dt);
  void apply_single_pulse(size_t pulse_idx, const Layer2Pulse& pulse,
                          Real step_end);
  bool insert_pool_packet(Patch& dest, std::vector<Agent>& cells);
  void audit_check();
  void shadow_step(Patch& live_patch, Real dt);
  void guard_update(Patch& patch, Real dt);
  void run_level_guards();
  void emit_timeseries_row(std::ofstream& out) const;
  void emit_lineage_rows(std::ofstream& out) const;
  void write_provenance(const std::string& path) const;
  void write_checkpoint_now() const;
#ifdef GUTIBM_HDF5
  // Prefixed group bodies used by write/init_from_checkpoint_group;
  // declared against hid_t so callers only pass the file and a path.
  void write_state(hid_t fid, const std::string& prefix,
                   const std::string& staging_dir) const;
  void read_state(hid_t fid, const std::string& prefix);
  void read_checkpoint_header(hid_t fid, const std::string& prefix);
  void read_checkpoint_patches(hid_t fid, const std::string& prefix);
  void read_checkpoint_pool(hid_t fid, const std::string& prefix);
  void read_checkpoint_history(hid_t fid, const std::string& prefix);
  void read_checkpoint_pulses(hid_t fid, const std::string& prefix);
#endif

  // helpers
  const Layer2TypeConfig& type_config(PatchType t) const;
  // SPAT-10/SPAT-09 local kernels: mucus_accessibility == 0.5 is the
  // legacy neutral point. Higher values shelter exposed patches toward
  // crypt-like retention; lower values restrict access to the protected
  // Crypt/inner-mucus refuge while exposed outer-mucus patches remain
  // anatomically accessible.
  [[nodiscard]] Real accessibility_shelter_weight() const;

  // Option B (PR-A3) genotype-aware dual-stratum & 2D lattice helpers
  // implemented in segment_lattice.cpp.
  void init_genotype_tabulated();
  void seed_continuous_pool_from_packets(size_t n_strains);
  void step_genotype_tabulated(Real dt);
  void apply_pulse_genotype_tabulated(const Layer2Pulse& pulse,
                                      Real& washed,
                                      Real& killed);
  [[nodiscard]] std::optional<size_t> strain_index_for_type(
      Int strain_type) const noexcept;
  [[nodiscard]] bool insert_agents_into_genotype_patch(
      Patch& dest, const std::vector<Agent>& cells);
  [[nodiscard]] bool is_population_extinct() const;
  void reset_live_genotype_shadow_from_live(Int patch_id);
  void audit_check_genotype();
  void update_live_shadow_genotype(Int patch_id, Real dt);
  [[nodiscard]] Real apply_genotype_pool_phase(
      Real dt,
      const std::vector<Real>& d_pool_single,
      const std::vector<Real>& d_pool_fragment,
      Int active_tabulated);
  void step_live_slots_genotype(Real dt, Real contraction_rate_per_s);
  [[nodiscard]] Real total_continuous_cells() const;
  [[nodiscard]] uint64_t hash_genotype_state(uint64_t h) const;
  [[nodiscard]] Real reattachment_surface_scale() const;
  [[nodiscard]] Real patch_access_weight(PatchType type) const;
  [[nodiscard]] Int draw_target_patch(RNG& rng) const;
  Real patch_volume_mL() const;
  Int spatial_capacity_cells() const;
  // `stream_key` seeds the packet's RNG; callers pass an order-stable
  // identity (departing cell tag or patch id x step) so results are
  // invariant under patch iteration order (G3).
  void push_packet(PacketKind kind, std::vector<Agent> cells,
                   uint64_t stream_key);
  void terminate(TerminationCause cause, std::string detail);
  static uint64_t mix_seed(uint64_t seed, uint64_t a, uint64_t b);
  static uint64_t mix_seed(uint64_t seed, uint64_t a);
  static uint64_t mix_seed(uint64_t seed, const char* tag);

  const SimulationConfig* cfg_ = nullptr;

  std::vector<Patch> patches_;
  std::vector<Int> order_;          // patch iteration order (G3-invariant)
  std::deque<LuminalPacket> pool_;
  std::map<Int, LivePatchState> live_;  // ordered by patch id
  std::unique_ptr<class PatchTable> table_;

  SegmentLedger ledger_;
  RNG contraction_stream_;
  RNG init_stream_;

  Real time_ = 0.0;
  Int step_count_ = 0;
  bool resumed_from_checkpoint_ = false;
  // Pool-origin cell tags live above the patch ranges.
  TagID next_tag_ = 0;
  uint64_t next_packet_id_ = 0;
  std::deque<std::pair<Real, Real>> mean_window_;  // (time, segment mean)
  Real audit_next_time_ = -1;

  TerminationCause termination_cause_ = TerminationCause::IncompleteUnknown;
  std::string termination_detail_;
  std::vector<AuditRecord> audit_records_;
  std::vector<HaltedPatchRecord> halted_patches_;
  std::vector<bool> pulse_fired_;
  std::vector<PulseEventRecord> pulse_events_;

  // Layer-3 coupling state (inert in standalone runs).
  Real contraction_rate_override_ = -1.0;  // <0 = use config value
  std::function<void(std::vector<Agent>&&)> pool_exit_sink_;
  std::function<void(const std::vector<Real>&)> continuous_pool_exit_sink_;
  bool allow_empty_survival_ = false;

  // Option B (PR-A3) genotype-aware dual-stratum & 2D lattice state.
  bool genotype_tabulated_active_ = false;
  std::unique_ptr<layer2::PatchTableV2> table_v2_;
  std::string patch_table_version_;
  std::vector<StrainColicinRole> strain_roles_;
  std::vector<Real> pool_by_strain_;
  std::vector<Real> pool_single_by_strain_;
  std::vector<Real> pool_fragment_by_strain_;
  ContinuousSegmentLedger cont_ledger_;
  Real f_producer_initial_ = 0.0;
  Real cum_sos_lyses_ = 0.0;
  Real cum_colicin_kills_ = 0.0;
  Real max_ledger_rel_err_ = 0.0;
  std::map<Int, std::pair<std::vector<Real>, std::vector<Real>>>
      live_genotype_shadows_;
};

template <typename Fn>
void MucusSegment::for_each_colonist(Fn&& f) const {
  for_each_patch_colonist(
      [&f](const Patch&, const Agent& a) { f(a); });
}

template <typename Fn>
void MucusSegment::for_each_patch_colonist(Fn&& f) const {
  for (const Patch& patch : patches_) {
    if (patch.live) {
      const auto it = live_.find(patch.id);
      if (it == live_.end()) continue;
      for (const Agent& a : it->second.sim->agents()) {
        if (a.state == PhenoState::DEAD) continue;
        f(patch, a);
      }
    } else {
      for (const Agent& a : patch.colonists) {
        f(patch, a);
      }
    }
  }
}

}  // namespace gutibm

#endif  // GUTIBM_LAYER2_SEGMENT_H
