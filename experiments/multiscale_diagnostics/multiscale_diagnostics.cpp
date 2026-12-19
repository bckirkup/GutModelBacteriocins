/* -----------------------------------------------------------------------
   Spec 13 post-merge multiscale empirical diagnostic harness.

   This is a measurement executable, not a model variant. It steps the
   shipped Layer-2/3 drivers directly, scans their public state, and emits
   one JSON record with explicit git SHA, seed, physical time labels, exact
   count-thresholded patch occupancy, reseed destinations, bloom guard
   state, audit drift, and ledger closure.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "gutibm_git_sha.h"
#include "input_parser.h"
#include "path_utils.h"
#include "segment.h"
#include "termination.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace gutibm {
namespace {

constexpr std::array<Int, 3> kThresholds{1, 10, 50};
constexpr std::array<Real, 3> kHorizons{86400.0, 172800.0, 259200.0};
constexpr Real kDt = 60.0;
constexpr Real kSampleInterval = 3600.0;

struct Options {
  uint64_t seed = 20261201;
  std::string output;
  bool smoke = false;
};

struct OccupancyScan {
  std::array<Int, 3> type_patches{};
  std::array<Int, 3> type_occupied{};
  std::array<std::array<Int, 3>, 3> type_threshold_occupied{};
  std::array<Int, 3> threshold_occupied{};
  std::array<Int, 3> status_patches{};
  Int live_patches = 0;
  Int live_occupied = 0;
  Int crypt_live_patches = 0;
  Int crypt_live_occupied = 0;
  Int patch_cells = 0;
  Int pool_cells = 0;
  Int pool_packets = 0;
};

struct SegmentSample {
  Real time_s = 0.0;
  OccupancyScan scan;
};

struct ChainLumenMeasurement {
  Real total_cells = 0.0;
  Int n_lineages = 0;
  Real mean_mu_per_s = 0.0;
  Real carbon_mol_m3 = 0.0;
  Real acetate_mol_m3 = 0.0;
};

struct ChainSample {
  Real time_s = 0.0;
  std::array<OccupancyScan, 3> regions;
  std::array<ChainLumenMeasurement, 3> lumen;
  Real stocks = 0.0;
  Real expected_stocks = 0.0;
  Real stool_cfu_per_g = 0.0;
  bool ledger_closed = false;
};

struct CellSnapshot {
  std::unordered_set<TagID> pool_tags;
  std::unordered_set<TagID> all_colonist_tags;
  std::unordered_map<TagID, Int> tabulated_patch_by_tag;
};

struct ReseedExample {
  Int step = 0;
  Real time_s = 0.0;
  TagID tag = 0;
  Int destination_patch = -1;
  std::string destination_type;
  bool destination_live = false;
  std::string status_after;
};

struct DestinationTotal {
  Int patch_id = -1;
  std::string type;
  bool live = false;
  std::string status_after;
  Int cells = 0;
};

struct ReseedMeasurement {
  Int tracked_steps = 0;
  Int observed_cells = 0;
  Int unknown_destination_cells = 0;
  Int ledger_cells_at_start = 0;
  Int ledger_cells_at_end = 0;
  std::vector<DestinationTotal> destinations;
  std::vector<ReseedExample> examples;
};

struct BloomMeasurement {
  Real factor = 0.0;
  Int bloom_halt_events = 0;
  Int spatial_halt_events = 0;
  Real first_bloom_time_s = -1.0;
  Real first_bloom_count_over_baseline = 0.0;
  Real first_bloom_required_ratio = 0.0;
  Real max_active_count_over_baseline = 0.0;
  Int active_over_bound_patch_steps = 0;
};

struct AuditMeasurement {
  Int records = 0;
  Real max_rel_diff = 0.0;
  Real final_rel_diff = 0.0;
  Int final_live_count = 0;
  Int final_shadow_count = 0;
};

struct SegmentLedgerMeasurement {
  Int initial_cells = 0;
  Int births = 0;
  Int washout_departures = 0;
  Int contraction_departures = 0;
  Int edge_departures = 0;
  Int reseeds = 0;
  Int distal_losses = 0;
  Int external_arrivals = 0;
  Int biological_deaths = 0;
  Int sos_lysis_deaths = 0;
  Int toxin_kill_deaths = 0;
  Int prophage_lytic_deaths = 0;
  Int pulse_washout = 0;
  Int pulse_deaths = 0;
  Int stocks = 0;
  Int expected_stocks = 0;
  Int stock_residual = 0;
  Int death_split_residual = 0;
  bool closed = false;
};

struct Layer2Result {
  std::string name;
  uint64_t seed = 0;
  Real horizon_s = 0.0;
  Int steps_completed = 0;
  std::string termination_cause;
  std::string termination_detail;
  bool live_probe = false;
  Int live_patch_id = -1;
  std::string live_patch_type;
  BloomMeasurement bloom;
  AuditMeasurement audit;
  ReseedMeasurement reseeds;
  SegmentLedgerMeasurement ledger;
  Int closure_failures = 0;
  Int first_closure_failure_step = -1;
  std::vector<SegmentSample> samples;
};

struct ChainLedgerMeasurement {
  Real initial_cells = 0.0;
  Real mucosal_births = 0.0;
  Real luminal_births = 0.0;
  Real stool_exports = 0.0;
  Real luminal_deaths = 0.0;
  Real mucosal_deaths = 0.0;
  Real purged = 0.0;
  Real stocks = 0.0;
  Real expected_stocks = 0.0;
  Real residual = 0.0;
  bool closed = false;
};

struct ChainResult {
  uint64_t seed = 0;
  Real horizon_s = 0.0;
  Int steps_completed = 0;
  std::string termination_cause;
  std::string termination_detail;
  ChainLedgerMeasurement ledger;
  Int closure_failures = 0;
  Int first_closure_failure_step = -1;
  std::array<SegmentLedgerMeasurement, 3> segment_ledgers;
  ReseedMeasurement reseeds;
  std::vector<ChainSample> samples;
};

std::string json_escape(std::string_view s) {
  std::string out;
  out.reserve(s.size() + 8);
  for (const char ch : s) {
    switch (ch) {
      case '"': out += R"(\")"; break;
      case '\\': out += R"(\\)"; break;
      case '\n': out += "\\n"; break;
      case '\t': out += "\\t"; break;
      default: out += ch; break;
    }
  }
  return out;
}

Options parse_options(int argc, char** argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg(argv[i]);
    if (arg == "--seed" && i + 1 < argc) {
      opt.seed = std::stoull(argv[++i]);
    } else if (arg == "--out" && i + 1 < argc) {
      opt.output = argv[++i];
    } else if (arg == "--smoke") {
      opt.smoke = true;
    } else {
      throw ConfigError("unknown multiscale_diagnostics argument: " +
                        std::string(arg));
    }
  }
  if (opt.output.empty()) {
    throw ConfigError("multiscale_diagnostics requires --out <json>");
  }
  validate_output_file_path(opt.output);
  return opt;
}

SimulationConfig base_config(uint64_t seed) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.time.bio_dt = kDt;
  cfg.time.total_time = 0.0;  // the harness owns the physical horizon
  cfg.seed = seed;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 100;
  strain.mu_max = 5.0e-4;
  strain.plasmids = {"ColE1"};
  cfg.initial_strains.push_back(strain);
  return cfg;
}

void set_phase1_admissible_layer2(Layer2Config& l, Int n_patches) {
  l.enabled = true;
  l.n_patches = n_patches;
  l.initial_patch_fraction = 0.01;
  l.initial_founder_cells = 20;
  l.initial_pool_cells = 120;
  l.contraction_rate_per_min = 0.5;
  l.agent_loss_fraction = 0.2;
  l.crypt = {0.10, 0.07, 0.02 / 3600.0, 2.0};
  l.exposed_proximal = {0.45, 0.50, 0.10 / 3600.0, 1.0};
  l.exposed_distal = {0.45, 0.50, 0.20 / 3600.0, 0.5};
  l.transit_half_life_s = 4.0 * 3600.0;
  l.reattach_prob_per_transit = 0.05;
  l.establish_prob_single = 0.01;
  l.establish_ratio = 10.0;
  l.occupancy_min_agents = 1;
  l.bloom_sustain_s = 3600.0;
  l.invalid_patch_fraction_stop = 1.0;
}

SimulationConfig layer2_measurement_config(uint64_t seed, Real bloom_factor,
                                           bool forced_exposure) {
  SimulationConfig cfg = base_config(seed);
  set_phase1_admissible_layer2(cfg.layer2, 200);
  if (forced_exposure) {
    auto& l = cfg.layer2;
    l.initial_patch_fraction = 0.20;
    l.initial_founder_cells = 10;
    l.initial_pool_cells = 300;
    l.crypt = {0.10, 0.05, 0.02 / 3600.0, 2.0};
    l.exposed_proximal = {0.45, 0.20, 0.05 / 3600.0, 1.0};
    l.exposed_distal = {0.45, 0.20, 0.10 / 3600.0, 0.5};
    l.contraction_rate_per_min = 0.05;
    l.agent_loss_fraction = 0.05;
    l.transit_half_life_s = 2.0 * 3600.0;
    l.reattach_prob_per_transit = 0.5;
    l.establish_prob_single = 0.05;
    l.establish_ratio = 10.0;
  }
  cfg.layer2.bloom_factor = bloom_factor;
  return cfg;
}

Int first_crypt_patch(const SimulationConfig& cfg) {
  SimulationConfig probe_cfg = cfg;
  probe_cfg.layer2.audit.patch_index = -1;
  probe_cfg.layer2.audit.patch_indices.clear();
  MucusSegment probe;
  probe.init(probe_cfg);
  for (const Patch& patch : probe.patches()) {
    if (patch.type == PatchType::Crypt) return patch.id;
  }
  return -1;
}

SimulationConfig layer2_live_probe_config(uint64_t seed) {
  SimulationConfig cfg = base_config(seed);
  auto& l = cfg.layer2;
  l.enabled = true;
  l.n_patches = 12;
  l.patch_lateral_m = 60.0e-6;
  l.patch_depth_m = 60.0e-6;
  l.initial_patch_fraction = 0.5;
  l.initial_founder_cells = 20;
  l.initial_pool_cells = 120;
  l.crypt = {0.50, 0.10, 0.10 / 3600.0, 2.0};
  l.exposed_proximal = {0.25, 0.50, 0.20 / 3600.0, 1.0};
  l.exposed_distal = {0.25, 0.50, 0.30 / 3600.0, 0.5};
  l.contraction_rate_per_min = 1.0;
  l.agent_loss_fraction = 0.2;
  l.transit_half_life_s = 600.0;
  l.reattach_prob_per_transit = 1.0;
  l.establish_prob_single = 0.3;
  l.establish_ratio = 10.0;
  l.bloom_factor = 10.0;
  l.bloom_sustain_s = 3600.0;
  l.invalid_patch_fraction_stop = 1.0;
  l.audit.interval_s = 1800.0;
  l.audit.tolerance = 0.25;
  l.audit.halt_on_exceed = false;
  l.audit.patch_indices.clear();
  l.audit.patch_index = first_crypt_patch(cfg);
  cfg.enabled_fixes = {"metabolism", "bacteriocin"};
  cfg.fixes.bacteriocin.sos_basal_rate = 0.02;
  cfg.layer2.live_align_patch_table_delivery = true;
  return cfg;
}

SimulationConfig chain_measurement_config(uint64_t seed) {
  SimulationConfig cfg = base_config(seed);
  set_phase1_admissible_layer2(cfg.layer2, 200);
  cfg.layer2.bloom_factor = 10.0;
  auto& c = cfg.layer3;
  c.enabled = true;
  c.n_patches_per_region = 200;
  c.f_edge = 0.2;
  c.reattach_p0 = 0.05;
  c.hapc_rate_per_day = 6.0;
  c.hapc_antegrade_fraction = 0.95;
  c.hapc_day_fraction = 0.8;
  c.hapc_day_start_h = 8.0;
  c.alpha_hapc_per_min = 0.2;
  c.stool_g_per_day = 128.0;
  c.lumen_seed_cells = 3000.0;
  c.purge_at_s = -1.0;  // unperturbed baseline saturation measurement
  return cfg;
}

OccupancyScan scan_segment(const MucusSegment& seg) {
  OccupancyScan scan;
  for (const Patch& patch : seg.patches()) {
    const auto type = static_cast<size_t>(to_underlying(patch.type));
    const auto status = static_cast<size_t>(to_underlying(patch.status));
    const Int n = seg.patch_count(patch);
    ++scan.type_patches[type];
    ++scan.status_patches[status];
    scan.patch_cells += n;
    if (patch.live) {
      ++scan.live_patches;
      if (patch.type == PatchType::Crypt) ++scan.crypt_live_patches;
    }
    if (n < 1) continue;
    ++scan.type_occupied[type];
    if (patch.live) {
      ++scan.live_occupied;
      if (patch.type == PatchType::Crypt) ++scan.crypt_live_occupied;
    }
    for (size_t ti = 0; ti < kThresholds.size(); ++ti) {
      if (n >= kThresholds[ti]) {
        ++scan.threshold_occupied[ti];
        ++scan.type_threshold_occupied[type][ti];
      }
    }
  }
  for (const LuminalPacket& packet : seg.pool()) {
    scan.pool_cells += static_cast<Int>(packet.cells.size());
  }
  scan.pool_packets = static_cast<Int>(seg.pool().size());
  return scan;
}

CellSnapshot snapshot_cells(const MucusSegment& seg) {
  CellSnapshot snap;
  for (const LuminalPacket& packet : seg.pool()) {
    for (const Agent& cell : packet.cells) {
      snap.pool_tags.insert(cell.identity.tag);
    }
  }
  seg.for_each_colonist([&snap](const Agent& cell) {
    snap.all_colonist_tags.insert(cell.identity.tag);
  });
  for (const Patch& patch : seg.patches()) {
    if (patch.live) continue;
    for (const Agent& cell : patch.colonists) {
      snap.tabulated_patch_by_tag[cell.identity.tag] = patch.id;
    }
  }
  return snap;
}

Int single_live_patch_id(const MucusSegment& seg) {
  Int id = -1;
  Int count = 0;
  for (const Patch& patch : seg.patches()) {
    if (!patch.live) continue;
    id = patch.id;
    ++count;
  }
  return count == 1 ? id : -1;
}

DestinationTotal& destination_total(ReseedMeasurement& measurement,
                                    const Patch& patch) {
  const std::string type = patch_type_name(patch.type);
  const std::string status = patch_status_name(patch.status);
  for (DestinationTotal& total : measurement.destinations) {
    if (total.patch_id == patch.id && total.type == type &&
        total.live == patch.live && total.status_after == status) {
      return total;
    }
  }
  measurement.destinations.emplace_back(patch.id, type, patch.live, status, 0);
  return measurement.destinations.back();
}

void record_reseeds(const CellSnapshot& before, const CellSnapshot& after,
                    const MucusSegment& seg, Int step, Real time_s,
                    ReseedMeasurement& measurement) {
  const Int live_id = single_live_patch_id(seg);
  std::unordered_map<Int, const Patch*> by_id;
  for (const Patch& patch : seg.patches()) {
    by_id.emplace(patch.id, &patch);
  }
  for (const TagID tag : after.all_colonist_tags) {
    if (!before.pool_tags.contains(tag) ||
        before.all_colonist_tags.contains(tag)) {
      continue;
    }
    Int dest = -1;
    if (const auto it = after.tabulated_patch_by_tag.find(tag);
        it != after.tabulated_patch_by_tag.end()) {
      dest = it->second;
    } else if (live_id >= 0) {
      dest = live_id;
    }
    ++measurement.observed_cells;
    if (dest < 0 || !by_id.contains(dest)) {
      ++measurement.unknown_destination_cells;
      continue;
    }
    const Patch& patch = *by_id.at(dest);
    ++destination_total(measurement, patch).cells;
    if (measurement.examples.size() < 16) {
      measurement.examples.emplace_back(
          step, time_s, tag, dest, patch_type_name(patch.type), patch.live,
          patch_status_name(patch.status));
    }
  }
}

SegmentLedgerMeasurement segment_ledger_measurement(const MucusSegment& seg) {
  const SegmentLedger& ledger = seg.ledger();
  const OccupancyScan scan = scan_segment(seg);
  SegmentLedgerMeasurement out;
  out.initial_cells = ledger.initial_cells;
  out.births = ledger.births;
  out.washout_departures = ledger.washout_departures;
  out.contraction_departures = ledger.contraction_departures;
  out.edge_departures = ledger.edge_departures;
  out.reseeds = ledger.reseeds;
  out.distal_losses = ledger.distal_losses;
  out.external_arrivals = ledger.external_arrivals;
  out.biological_deaths = ledger.biological_deaths;
  out.sos_lysis_deaths = ledger.sos_lysis_deaths;
  out.toxin_kill_deaths = ledger.toxin_kill_deaths;
  out.prophage_lytic_deaths = ledger.prophage_lytic_deaths;
  out.pulse_washout = ledger.pulse_washout;
  out.pulse_deaths = ledger.pulse_deaths;
  out.stocks = scan.patch_cells + scan.pool_cells;
  out.expected_stocks = ledger.expected_stocks();
  out.stock_residual = out.stocks - out.expected_stocks;
  out.death_split_residual =
      ledger.biological_deaths -
      (ledger.sos_lysis_deaths + ledger.toxin_kill_deaths +
       ledger.prophage_lytic_deaths);
  out.closed = seg.ledger_closed();
  return out;
}

void update_bloom_measurement(const MucusSegment& seg, Real bloom_factor,
                              size_t& halted_cursor,
                              BloomMeasurement& bloom) {
  bloom.factor = bloom_factor;
  for (const Patch& patch : seg.patches()) {
    if (patch.status != PatchStatus::Active || patch.baseline_count <= 0) {
      continue;
    }
    const Real ratio = static_cast<Real>(seg.patch_count(patch)) /
                       static_cast<Real>(patch.baseline_count);
    bloom.max_active_count_over_baseline =
        std::max(bloom.max_active_count_over_baseline, ratio);
    const auto bound = static_cast<Int>(
        std::llround(bloom_factor * static_cast<Real>(patch.baseline_count)));
    if (seg.patch_count(patch) > bound) ++bloom.active_over_bound_patch_steps;
  }
  const auto& halted = seg.halted_patches();
  while (halted_cursor < halted.size()) {
    const HaltedPatchRecord& rec = halted[halted_cursor++];
    const Patch& patch = seg.patches()[static_cast<size_t>(rec.patch_id)];
    if (rec.status == PatchStatus::BloomHalted) {
      ++bloom.bloom_halt_events;
      if (bloom.first_bloom_time_s < 0.0) {
        bloom.first_bloom_time_s = rec.halt_time_s;
        bloom.first_bloom_count_over_baseline =
            patch.baseline_count > 0
                ? static_cast<Real>(seg.patch_count(patch)) /
                      static_cast<Real>(patch.baseline_count)
                : 0.0;
        const auto bound = static_cast<Int>(std::llround(
            bloom_factor * static_cast<Real>(patch.baseline_count)));
        bloom.first_bloom_required_ratio =
            patch.baseline_count > 0
                ? static_cast<Real>(bound) /
                      static_cast<Real>(patch.baseline_count)
                : 0.0;
      }
    } else if (rec.status == PatchStatus::SpatialHalted) {
      ++bloom.spatial_halt_events;
    }
  }
}

void finalize_audit_measurement(const MucusSegment& seg,
                                AuditMeasurement& audit) {
  audit.records = static_cast<Int>(seg.audit_records().size());
  for (const AuditRecord& rec : seg.audit_records()) {
    audit.max_rel_diff = std::max(audit.max_rel_diff, rec.rel_diff);
    audit.final_rel_diff = rec.rel_diff;
    audit.final_live_count = rec.n_live;
    audit.final_shadow_count = rec.n_shadow;
  }
}

void assign_live_probe_type(const MucusSegment& seg, Layer2Result& result) {
  result.live_patch_id = single_live_patch_id(seg);
  for (const Patch& patch : seg.patches()) {
    if (patch.id == result.live_patch_id) {
      result.live_patch_type = patch_type_name(patch.type);
    }
  }
}

void note_layer2_closure(const MucusSegment& seg, Layer2Result& result) {
  if (seg.ledger_closed()) return;
  ++result.closure_failures;
  if (result.first_closure_failure_step < 0) {
    result.first_closure_failure_step = seg.step_count();
  }
}

void track_layer2_reseeds(const CellSnapshot& before, const MucusSegment& seg,
                          Layer2Result& result, Int& reseeds_at_tracking_end,
                          Real reseed_track_until_s) {
  ++result.reseeds.tracked_steps;
  record_reseeds(before, snapshot_cells(seg), seg, seg.step_count(),
                 seg.time(), result.reseeds);
  if (seg.time() >= reseed_track_until_s) {
    reseeds_at_tracking_end = seg.ledger().reseeds;
  }
}

void maybe_sample_layer2(const MucusSegment& seg, Int sample_every,
                         Layer2Result& result) {
  if (seg.step_count() % sample_every == 0) {
    result.samples.emplace_back(seg.time(), scan_segment(seg));
  }
}

void finalize_layer2_result(const MucusSegment& seg, Int steps,
                            Int reseeds_at_tracking_end, Layer2Result& result) {
  if (!result.samples.empty() &&
      result.samples.back().time_s != seg.time()) {
    result.samples.emplace_back(seg.time(), scan_segment(seg));
  }
  const bool layer2_horizon_reached =
      result.steps_completed == steps &&
      seg.termination_cause() == TerminationCause::IncompleteUnknown;
  result.termination_cause =
      layer2_horizon_reached
          ? "horizon_reached"
          : std::string(termination_cause_name(seg.termination_cause()));
  result.termination_detail = layer2_horizon_reached
                                  ? "measurement horizon reached"
                                  : seg.termination_detail();
  result.reseeds.ledger_cells_at_end =
      reseeds_at_tracking_end >= 0 ? reseeds_at_tracking_end
                                   : seg.ledger().reseeds;
  result.ledger = segment_ledger_measurement(seg);
  finalize_audit_measurement(seg, result.audit);
}

Layer2Result run_layer2(const SimulationConfig& cfg, std::string_view name,
                        Real horizon_s, Real bloom_factor,
                        Real reseed_track_until_s, bool live_probe) {
  MucusSegment seg;
  seg.init(cfg);
  Layer2Result result;
  result.name = std::string(name);
  result.seed = cfg.seed;
  result.horizon_s = horizon_s;
  result.live_probe = live_probe;
  if (live_probe) assign_live_probe_type(seg, result);
  result.samples.emplace_back(0.0, scan_segment(seg));
  result.reseeds.ledger_cells_at_start = seg.ledger().reseeds;

  const auto steps = static_cast<Int>(std::llround(horizon_s / kDt));
  const auto sample_every = static_cast<Int>(std::llround(kSampleInterval / kDt));
  size_t halted_cursor = 0;
  Int reseeds_at_tracking_end = -1;
  for (Int step = 0; step < steps; ++step) {
    const bool track_reseeds = seg.time() < reseed_track_until_s;
    CellSnapshot before;
    if (track_reseeds) before = snapshot_cells(seg);
    seg.step(kDt);
    result.steps_completed = seg.step_count();
    note_layer2_closure(seg, result);
    if (track_reseeds) {
      track_layer2_reseeds(before, seg, result, reseeds_at_tracking_end,
                           reseed_track_until_s);
    }
    update_bloom_measurement(seg, bloom_factor, halted_cursor, result.bloom);
    maybe_sample_layer2(seg, sample_every, result);
    if (seg.termination_cause() != TerminationCause::IncompleteUnknown) break;
  }
  finalize_layer2_result(seg, steps, reseeds_at_tracking_end, result);
  return result;
}

ChainLedgerMeasurement chain_ledger_measurement(const ColonicChain& chain) {
  const ChainLedger& ledger = chain.ledger();
  ChainLedgerMeasurement out;
  out.initial_cells = ledger.initial_cells;
  out.mucosal_births = ledger.mucosal_births;
  out.luminal_births = ledger.luminal_births;
  out.stool_exports = ledger.stool_exports;
  out.luminal_deaths = ledger.luminal_deaths;
  out.mucosal_deaths = ledger.mucosal_deaths;
  out.purged = ledger.purged;
  out.stocks = chain.stocks();
  out.expected_stocks = ledger.expected_stocks();
  out.residual = out.stocks - out.expected_stocks;
  out.closed = chain.ledger_closed();
  return out;
}

ChainSample scan_chain_sample(const ColonicChain& chain) {
  ChainSample sample;
  sample.time_s = chain.time();
  for (Int r = 0; r < kRegionCount; ++r) {
    sample.regions[static_cast<size_t>(r)] =
        scan_segment(chain.region(r).segment);
    const LumenObservables obs = chain.lumen_observables(r);
    sample.lumen[static_cast<size_t>(r)] =
        {obs.total_cells, obs.n_lineages, obs.mean_mu_per_s,
         obs.scalars.carbon_mol_m3, obs.scalars.acetate_mol_m3};
  }
  sample.stocks = chain.stocks();
  sample.expected_stocks = chain.ledger().expected_stocks();
  sample.stool_cfu_per_g = chain.stool_cfu_per_g();
  sample.ledger_closed = chain.ledger_closed();
  return sample;
}

Int chain_reseed_ledger_sum(const ColonicChain& chain) {
  Int total = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    total += chain.region(r).segment.ledger().reseeds;
  }
  return total;
}

std::array<CellSnapshot, 3> snapshot_chain_regions(const ColonicChain& chain) {
  std::array<CellSnapshot, 3> before;
  for (Int r = 0; r < kRegionCount; ++r) {
    before[static_cast<size_t>(r)] = snapshot_cells(chain.region(r).segment);
  }
  return before;
}

void note_chain_closure(const ColonicChain& chain, ChainResult& result) {
  if (chain.ledger_closed()) return;
  ++result.closure_failures;
  if (result.first_closure_failure_step < 0) {
    result.first_closure_failure_step = chain.step_count();
  }
}

void track_chain_reseeds(const std::array<CellSnapshot, 3>& before,
                         const ColonicChain& chain, ChainResult& result,
                         Int& reseeds_at_tracking_end,
                         Real reseed_track_until_s) {
  ++result.reseeds.tracked_steps;
  for (Int r = 0; r < kRegionCount; ++r) {
    record_reseeds(before[static_cast<size_t>(r)],
                   snapshot_cells(chain.region(r).segment),
                   chain.region(r).segment, chain.step_count(),
                   chain.time(), result.reseeds);
  }
  if (chain.time() >= reseed_track_until_s) {
    reseeds_at_tracking_end = chain_reseed_ledger_sum(chain);
  }
}

void maybe_sample_chain(const ColonicChain& chain, Int sample_every,
                        ChainResult& result) {
  if (chain.step_count() % sample_every == 0) {
    result.samples.push_back(scan_chain_sample(chain));
  }
}

void finalize_chain_result(const ColonicChain& chain, Int steps,
                           Int reseeds_at_tracking_end, ChainResult& result) {
  if (!result.samples.empty() &&
      result.samples.back().time_s != chain.time()) {
    result.samples.push_back(scan_chain_sample(chain));
  }
  const bool chain_horizon_reached =
      result.steps_completed == steps &&
      chain.termination_cause() == TerminationCause::IncompleteUnknown;
  result.termination_cause =
      chain_horizon_reached
          ? "horizon_reached"
          : std::string(termination_cause_name(chain.termination_cause()));
  result.termination_detail = chain_horizon_reached
                                  ? "measurement horizon reached"
                                  : chain.termination_detail();
  result.ledger = chain_ledger_measurement(chain);
  Int final_reseeds = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    result.segment_ledgers[static_cast<size_t>(r)] =
        segment_ledger_measurement(chain.region(r).segment);
    final_reseeds += chain.region(r).segment.ledger().reseeds;
  }
  result.reseeds.ledger_cells_at_end =
      reseeds_at_tracking_end >= 0 ? reseeds_at_tracking_end : final_reseeds;
}

ChainResult run_chain(const SimulationConfig& cfg, Real horizon_s,
                      Real reseed_track_until_s) {
  ColonicChain chain;
  chain.init(cfg);
  ChainResult result;
  result.seed = cfg.seed;
  result.horizon_s = horizon_s;
  result.samples.push_back(scan_chain_sample(chain));
  result.reseeds.ledger_cells_at_start = chain_reseed_ledger_sum(chain);

  const auto steps = static_cast<Int>(std::llround(horizon_s / kDt));
  const auto sample_every = static_cast<Int>(std::llround(kSampleInterval / kDt));
  Int reseeds_at_tracking_end = -1;
  for (Int step = 0; step < steps; ++step) {
    const bool track_reseeds = chain.time() < reseed_track_until_s;
    std::array<CellSnapshot, 3> before;
    if (track_reseeds) before = snapshot_chain_regions(chain);
    chain.step(kDt);
    result.steps_completed = chain.step_count();
    note_chain_closure(chain, result);
    if (track_reseeds) {
      track_chain_reseeds(before, chain, result, reseeds_at_tracking_end,
                          reseed_track_until_s);
    }
    maybe_sample_chain(chain, sample_every, result);
    if (chain.termination_cause() != TerminationCause::IncompleteUnknown) {
      break;
    }
  }
  finalize_chain_result(chain, steps, reseeds_at_tracking_end, result);
  return result;
}

template <typename T>
void write_json_array(std::ostream& out, const std::vector<T>& values,
                      const std::function<void(std::ostream&, const T&)>& write,
                      int indent);

void write_indent(std::ostream& out, int indent) {
  out << std::string(static_cast<size_t>(indent), ' ');
}

template <typename T>
void write_json_array(std::ostream& out, const std::vector<T>& values,
                      const std::function<void(std::ostream&, const T&)>& write,
                      int indent) {
  out << "[";
  if (!values.empty()) out << '\n';
  for (size_t i = 0; i < values.size(); ++i) {
    write_indent(out, indent + 2);
    write(out, values[i]);
    if (i + 1 < values.size()) out << ',';
    out << '\n';
  }
  if (!values.empty()) write_indent(out, indent);
  out << "]";
}

void write_int_array3(std::ostream& out, const std::array<Int, 3>& values) {
  out << '[' << values[0] << ',' << values[1] << ',' << values[2] << ']';
}

void write_scan(std::ostream& out, const OccupancyScan& scan) {
  out << "{\"type_patches\":";
  write_int_array3(out, scan.type_patches);
  out << ",\"type_occupied_ge1\":";
  write_int_array3(out, scan.type_occupied);
  out << ",\"type_occupied_thresholds\":[[";
  for (size_t type = 0; type < 3; ++type) {
    if (type > 0) out << ",[";
    for (size_t ti = 0; ti < 3; ++ti) {
      if (ti > 0) out << ',';
      out << scan.type_threshold_occupied[type][ti];
    }
    out << ']';
  }
  out << "],\"occupied_thresholds\":";
  write_int_array3(out, scan.threshold_occupied);
  out << ",\"status_patches_active_bloom_spatial\":";
  write_int_array3(out, scan.status_patches);
  out << ",\"live_patches\":" << scan.live_patches
      << ",\"live_occupied\":" << scan.live_occupied
      << ",\"crypt_live_patches\":" << scan.crypt_live_patches
      << ",\"crypt_live_occupied\":" << scan.crypt_live_occupied
      << ",\"patch_cells\":" << scan.patch_cells
      << ",\"pool_cells\":" << scan.pool_cells
      << ",\"pool_packets\":" << scan.pool_packets << '}';
}

void write_segment_sample(std::ostream& out, const SegmentSample& sample) {
  out << "{\"time_s\":" << sample.time_s << ",\"scan\":";
  write_scan(out, sample.scan);
  out << '}';
}

void write_chain_sample(std::ostream& out, const ChainSample& sample) {
  out << "{\"time_s\":" << sample.time_s << ",\"regions\":[";
  Int patch_cells = 0;
  Int pool_cells = 0;
  Real luminal_cells = 0.0;
  for (size_t r = 0; r < sample.regions.size(); ++r) {
    if (r > 0) out << ',';
    write_scan(out, sample.regions[r]);
    patch_cells += sample.regions[r].patch_cells;
    pool_cells += sample.regions[r].pool_cells;
    luminal_cells += sample.lumen[r].total_cells;
  }
  out << "],\"lumen\":[";
  for (size_t r = 0; r < sample.lumen.size(); ++r) {
    if (r > 0) out << ',';
    const ChainLumenMeasurement& l = sample.lumen[r];
    out << "{\"total_cells\":" << l.total_cells
        << ",\"n_lineages\":" << l.n_lineages
        << ",\"mean_mu_per_s\":" << l.mean_mu_per_s
        << ",\"carbon_mol_m3\":" << l.carbon_mol_m3
        << ",\"acetate_mol_m3\":" << l.acetate_mol_m3 << '}';
  }
  out << "],\"mucosal_patch_cells\":" << patch_cells
      << ",\"mucosal_pool_cells\":" << pool_cells
      << ",\"luminal_cells\":" << luminal_cells
      << ",\"stool_cfu_per_g\":" << sample.stool_cfu_per_g
      << ",\"stocks\":" << sample.stocks
      << ",\"expected_stocks\":" << sample.expected_stocks
      << ",\"ledger_closed\":" << (sample.ledger_closed ? "true" : "false")
      << '}';
}

void write_segment_ledger(std::ostream& out,
                          const SegmentLedgerMeasurement& ledger) {
  out << "{\"initial_cells\":" << ledger.initial_cells
      << ",\"births\":" << ledger.births
      << ",\"washout_departures\":" << ledger.washout_departures
      << ",\"contraction_departures\":" << ledger.contraction_departures
      << ",\"edge_departures\":" << ledger.edge_departures
      << ",\"reseeds\":" << ledger.reseeds
      << ",\"distal_losses\":" << ledger.distal_losses
      << ",\"external_arrivals\":" << ledger.external_arrivals
      << ",\"biological_deaths\":" << ledger.biological_deaths
      << ",\"sos_lysis_deaths\":" << ledger.sos_lysis_deaths
      << ",\"toxin_kill_deaths\":" << ledger.toxin_kill_deaths
      << ",\"prophage_lytic_deaths\":" << ledger.prophage_lytic_deaths
      << ",\"pulse_washout\":" << ledger.pulse_washout
      << ",\"pulse_deaths\":" << ledger.pulse_deaths
      << ",\"stocks\":" << ledger.stocks
      << ",\"expected_stocks\":" << ledger.expected_stocks
      << ",\"stock_residual\":" << ledger.stock_residual
      << ",\"death_split_residual\":" << ledger.death_split_residual
      << ",\"closed\":" << (ledger.closed ? "true" : "false") << '}';
}

void write_reseeds(std::ostream& out, const ReseedMeasurement& reseeds,
                   int indent) {
  write_indent(out, indent);
  out << R"("reseed_measurement":{"tracked_steps":)"
      << reseeds.tracked_steps
      << ",\"observed_cells\":" << reseeds.observed_cells
      << ",\"unknown_destination_cells\":"
      << reseeds.unknown_destination_cells
      << ",\"ledger_cells_at_start\":" << reseeds.ledger_cells_at_start
      << ",\"ledger_cells_at_end\":" << reseeds.ledger_cells_at_end
      << ",\"destinations\":";
  write_json_array<DestinationTotal>(
      out, reseeds.destinations,
      [](std::ostream& os, const DestinationTotal& total) {
        os << R"({"patch_id":)" << total.patch_id
           << R"(,"type":")" << total.type << R"(")"
           << R"(,"live":)" << (total.live ? "true" : "false")
           << R"(,"status_after":")" << total.status_after << R"(")"
           << R"(,"cells":)" << total.cells << '}';
      },
      indent);
  out << ",\"examples\":";
  write_json_array<ReseedExample>(
      out, reseeds.examples,
      [](std::ostream& os, const ReseedExample& ex) {
        os << R"({"step":)" << ex.step << R"(,"time_s":)" << ex.time_s
           << R"(,"tag":)" << ex.tag
           << R"(,"destination_patch":)" << ex.destination_patch
           << R"(,"destination_type":")" << ex.destination_type << R"(")"
           << R"(,"destination_live":)"
           << (ex.destination_live ? "true" : "false")
           << R"(,"status_after":")" << ex.status_after << R"("})";
      },
      indent);
  out << '}';
}

void write_bloom(std::ostream& out, const BloomMeasurement& bloom) {
  out << "{\"factor\":" << bloom.factor
      << ",\"bloom_halt_events\":" << bloom.bloom_halt_events
      << ",\"spatial_halt_events\":" << bloom.spatial_halt_events
      << ",\"first_bloom_time_s\":" << bloom.first_bloom_time_s
      << ",\"first_bloom_count_over_baseline\":"
      << bloom.first_bloom_count_over_baseline
      << ",\"first_bloom_required_ratio\":"
      << bloom.first_bloom_required_ratio
      << ",\"max_active_count_over_baseline\":"
      << bloom.max_active_count_over_baseline
      << ",\"active_over_bound_patch_steps\":"
      << bloom.active_over_bound_patch_steps << '}';
}

void write_layer2_result(std::ostream& out, const Layer2Result& result,
                         int indent) {
  write_indent(out, indent);
  out << '"' << result.name << R"(":{"seed":)" << result.seed
      << R"(,"horizon_s":)" << result.horizon_s
      << R"(,"steps_completed":)" << result.steps_completed
      << R"(,"termination_cause":")"
      << json_escape(result.termination_cause) << R"(")"
      << R"(,"termination_detail":")"
      << json_escape(result.termination_detail) << R"(")"
      << R"(,"live_probe":)" << (result.live_probe ? "true" : "false")
      << R"(,"live_patch_id":)" << result.live_patch_id
      << R"(,"live_patch_type":")" << result.live_patch_type << R"(")"
      << R"(,"bloom_measurement":)";
  write_bloom(out, result.bloom);
  out << R"(,"audit_measurement":{"records":)" << result.audit.records
      << R"(,"max_rel_diff":)" << result.audit.max_rel_diff
      << R"(,"final_rel_diff":)" << result.audit.final_rel_diff
      << R"(,"final_live_count":)" << result.audit.final_live_count
      << R"(,"final_shadow_count":)" << result.audit.final_shadow_count
      << R"(},"ledger":)";
  write_segment_ledger(out, result.ledger);
  out << ",\"closure_failures\":" << result.closure_failures
      << ",\"first_closure_failure_step\":"
      << result.first_closure_failure_step << ','
      << '\n';
  write_reseeds(out, result.reseeds, indent);
  out << ",\n";
  write_indent(out, indent);
  out << "\"compressed_hourly_samples\":";
  write_json_array<SegmentSample>(out, result.samples, write_segment_sample,
                                  indent);
  out << '}';
}

void write_chain_ledger(std::ostream& out, const ChainLedgerMeasurement& l) {
  out << "{\"initial_cells\":" << l.initial_cells
      << ",\"mucosal_births\":" << l.mucosal_births
      << ",\"luminal_births\":" << l.luminal_births
      << ",\"stool_exports\":" << l.stool_exports
      << ",\"luminal_deaths\":" << l.luminal_deaths
      << ",\"mucosal_deaths\":" << l.mucosal_deaths
      << ",\"purged\":" << l.purged << ",\"stocks\":" << l.stocks
      << ",\"expected_stocks\":" << l.expected_stocks
      << ",\"residual\":" << l.residual
      << ",\"closed\":" << (l.closed ? "true" : "false") << '}';
}

void write_chain_result(std::ostream& out, const ChainResult& result,
                        int indent) {
  write_indent(out, indent);
  out << R"("layer3_chain":{"seed":)" << result.seed
      << R"(,"horizon_s":)" << result.horizon_s
      << R"(,"steps_completed":)" << result.steps_completed
      << R"(,"termination_cause":")"
      << json_escape(result.termination_cause) << R"(")"
      << R"(,"termination_detail":")"
      << json_escape(result.termination_detail) << R"(")"
      << R"(,"ledger":)";
  write_chain_ledger(out, result.ledger);
  out << ",\"closure_failures\":" << result.closure_failures
      << ",\"first_closure_failure_step\":"
      << result.first_closure_failure_step << ",\"segment_ledgers\":[";
  for (size_t r = 0; r < result.segment_ledgers.size(); ++r) {
    if (r > 0) out << ',';
    write_segment_ledger(out, result.segment_ledgers[r]);
  }
  out << "],\n";
  write_reseeds(out, result.reseeds, indent);
  out << ",\n";
  write_indent(out, indent);
  out << "\"compressed_hourly_samples\":";
  write_json_array<ChainSample>(out, result.samples, write_chain_sample,
                                indent);
  out << '}';
}

}  // namespace
}  // namespace gutibm

int main(int argc, char** argv) {
  using namespace gutibm;
  try {
    const Options opt = parse_options(argc, argv);
    const Real layer2_horizon = opt.smoke ? 10.0 * 60.0 : 72.0 * 3600.0;
    const Real chain_horizon = opt.smoke ? 10.0 * 60.0 : 72.0 * 3600.0;
    const Real live_horizon = opt.smoke ? 5.0 * 60.0 : 2.0 * 3600.0;
    const Real reseed_track_until = opt.smoke ? 10.0 * 60.0 : 6.0 * 3600.0;

    std::cout << "multiscale diagnostics seed=" << opt.seed
              << " git_sha=" << GUTIBM_GIT_SHA << '\n';
    Layer2Result bloom2_reference = run_layer2(
        layer2_measurement_config(opt.seed, 2.0, false),
        "layer2_bloom_factor_2_reference", layer2_horizon, 2.0,
        reseed_track_until, false);
    std::cout << "  layer2 bloom2 reference complete steps="
              << bloom2_reference.steps_completed << '\n';
    Layer2Result bloom10_reference = run_layer2(
        layer2_measurement_config(opt.seed, 10.0, false),
        "layer2_bloom_factor_10_reference", layer2_horizon, 10.0,
        reseed_track_until, false);
    std::cout << "  layer2 bloom10 reference complete steps="
              << bloom10_reference.steps_completed << '\n';
    Layer2Result bloom2_forced = run_layer2(
        layer2_measurement_config(opt.seed, 2.0, true),
        "layer2_bloom_factor_2_forced", layer2_horizon, 2.0,
        reseed_track_until, false);
    std::cout << "  layer2 bloom2 forced complete steps="
              << bloom2_forced.steps_completed << '\n';
    Layer2Result bloom10_forced = run_layer2(
        layer2_measurement_config(opt.seed, 10.0, true),
        "layer2_bloom_factor_10_forced", layer2_horizon, 10.0,
        reseed_track_until, false);
    std::cout << "  layer2 bloom10 forced complete steps="
              << bloom10_forced.steps_completed << '\n';
    Layer2Result live = run_layer2(
        layer2_live_probe_config(opt.seed), "layer2_live_crypt_probe",
        live_horizon, 10.0, live_horizon, true);
    std::cout << "  layer2 live probe complete steps=" << live.steps_completed
              << '\n';
    ChainResult chain = run_chain(chain_measurement_config(opt.seed),
                                  chain_horizon, reseed_track_until);
    std::cout << "  layer3 chain complete steps=" << chain.steps_completed
              << '\n';

    std::ofstream out(opt.output, std::ios::trunc);
    if (!out) throw IOError("cannot open diagnostics output: " + opt.output);
    out << std::setprecision(12);
    out << "{\n";
    out << R"(  "schema_version":2,)" << '\n';
    out << R"(  "git_sha":")" << GUTIBM_GIT_SHA << R"(",)" << '\n';
    out << R"(  "seed":)" << opt.seed << R"(,)" << '\n';
    out << R"(  "dt_s":)" << kDt << R"(,)" << '\n';
    out << R"(  "physical_horizons_s":[)" << kHorizons[0] << ',' << kHorizons[1]
        << ',' << kHorizons[2] << R"(],)" << '\n';
    out << R"(  "compression":{"sample_interval_s":)" << kSampleInterval
        << R"(,"meaning":"hourly compressed observability; dynamics step at the physical dt and all horizon labels are simulated physical seconds"},)"
        << '\n';
    out << "  \"count_thresholds_cells_per_patch\":[" << kThresholds[0] << ','
        << kThresholds[1] << ',' << kThresholds[2] << "],\n";
    out << "  \"reseed_tracking_window_s\":" << reseed_track_until << ",\n";
    out << "  \"arms\":{\n";
    write_layer2_result(out, bloom2_reference, 4);
    out << ",\n";
    write_layer2_result(out, bloom10_reference, 4);
    out << ",\n";
    write_layer2_result(out, bloom2_forced, 4);
    out << ",\n";
    write_layer2_result(out, bloom10_forced, 4);
    out << ",\n";
    write_layer2_result(out, live, 4);
    out << ",\n";
    write_chain_result(out, chain, 4);
    out << "\n  }\n}\n";
    if (!out) throw IOError("failed while writing diagnostics output: " + opt.output);
    std::cout << "wrote " << opt.output << '\n';
    return 0;
  } catch (const Error& e) {
    std::cerr << "multiscale_diagnostics error: " << e.what() << '\n';
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "multiscale_diagnostics std::exception: " << e.what() << '\n';
    return 2;
  }
}
