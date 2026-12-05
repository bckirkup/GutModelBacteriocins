/* -----------------------------------------------------------------------
   Advisory Board Cycle 1 Phase-1 diagnostics (ADV-006/007/013).

   Measurement executable, not a model variant. Two modes:
     live  : standalone Layer-2 with >=10 live patches and two isogenic
             (neutral) strains; per-patch strain census, pool->live
             reseeding, BloomHalted freeze times, neutral exclusion.
     chain : Layer-3 chain with a reattach_p0 override; per-region and
             per-patch-type count-thresholded occupancy over 48-72 h.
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
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace gutibm {
namespace {

constexpr Real kDt = 60.0;
constexpr Real kSample = 3600.0;

struct Options {
  std::string mode;
  uint64_t seed = 1;
  std::string out;
  Real horizon_h = 48.0;
  // live
  std::string live_mode = "inherit";
  Real bloom_factor = 10.0;
  Int n_live = 12;
  Int n_patches = 60;
  Real lateral_um = 60.0;
  Real depth_um = 60.0;
  Real contraction_rate = -1.0;  // <0 keeps the harness value
  Real shelter_scale = 0.0;      // live_crypt_contraction_shelter_scale
  // chain
  Real reattach_p0 = 0.05;
  Real layer2_reattach = 0.05;
  Int patches_per_region = 400;
};

Options parse(int argc, char** argv) {
  Options o;
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string_view k(argv[i]);
    const std::string v(argv[i + 1]);
    if (k == "--mode") o.mode = v;
    else if (k == "--seed") o.seed = std::stoull(v);
    else if (k == "--out") o.out = v;
    else if (k == "--horizon-h") o.horizon_h = std::stod(v);
    else if (k == "--live-mode") o.live_mode = v;
    else if (k == "--bloom-factor") o.bloom_factor = std::stod(v);
    else if (k == "--n-live") o.n_live = std::stoi(v);
    else if (k == "--n-patches") o.n_patches = std::stoi(v);
    else if (k == "--lateral-um") o.lateral_um = std::stod(v);
    else if (k == "--depth-um") o.depth_um = std::stod(v);
    else if (k == "--contraction-rate") o.contraction_rate = std::stod(v);
    else if (k == "--shelter-scale") o.shelter_scale = std::stod(v);
    else if (k == "--reattach-p0") o.reattach_p0 = std::stod(v);
    else if (k == "--layer2-reattach") o.layer2_reattach = std::stod(v);
    else if (k == "--patches-per-region") o.patches_per_region = std::stoi(v);
    else throw ConfigError("unknown argument: " + std::string(k));
  }
  if (o.out.empty() || (o.mode != "live" && o.mode != "chain")) {
    throw ConfigError("usage: --mode live|chain --out <json> [...]");
  }
  validate_output_file_path(o.out);
  return o;
}

SimulationConfig base_config(uint64_t seed, bool two_strains) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.time.bio_dt = kDt;
  cfg.time.total_time = 0.0;
  cfg.seed = seed;
  cfg.initial_strains.clear();
  for (Int t = 1; t <= (two_strains ? 2 : 1); ++t) {
    SimulationConfig::InitialStrain s;
    s.type = t;
    s.count = 100;
    s.mu_max = 5.0e-4;
    if (!two_strains) s.plasmids = {"ColE1"};
    cfg.initial_strains.push_back(s);
  }
  return cfg;
}

// Phase-1 admissible corner (analysis/spec13_gradient/run_readout.py LAYER2).
void admissible_layer2(Layer2Config& l, Int n_patches) {
  l.enabled = true;
  l.n_patches = n_patches;
  l.initial_patch_fraction = 0.01;
  l.initial_founder_cells = 20;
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

void write_indent(std::ostream& o, int n) { o << std::string(n, ' '); }

// ---------------------------------------------------------------- live
struct PatchCensus {
  std::array<Int, 3> by_type{};  // index = strain type (1, 2)
};

std::map<Int, PatchCensus> census(const MucusSegment& seg) {
  std::map<Int, PatchCensus> out;
  for (const Patch& p : seg.patches()) out[p.id];
  seg.for_each_patch_colonist([&out](const Patch& p, const Agent& a) {
    const Int t = std::clamp<Int>(a.identity.type, 0, 2);
    ++out[p.id].by_type[static_cast<size_t>(t)];
  });
  return out;
}

std::vector<Int> choose_live(SimulationConfig cfg, Int n_live) {
  cfg.enabled_fixes.clear();  // probe has no live slot to execute them
  MucusSegment probe;
  probe.init(cfg);
  std::vector<Int> crypt, exposed;
  for (const Patch& p : probe.patches()) {
    if (p.colonists.empty()) continue;
    (p.type == PatchType::Crypt ? crypt : exposed).push_back(p.id);
  }
  std::vector<Int> chosen;
  for (const Int id : crypt) {
    if (static_cast<Int>(chosen.size()) < n_live) chosen.push_back(id);
  }
  for (const Int id : exposed) {
    if (static_cast<Int>(chosen.size()) < n_live) chosen.push_back(id);
  }
  std::sort(chosen.begin(), chosen.end());
  return chosen;
}

int run_live(const Options& o) {
  SimulationConfig cfg = base_config(o.seed, true);
  auto& l = cfg.layer2;
  admissible_layer2(l, o.n_patches);
  // Small 60 um live domains (multiscale live probe geometry) keep the
  // Layer-1 incubators affordable; crypt fraction raised so >=1/3 of the
  // live slots are crypts.
  l.patch_lateral_m = o.lateral_um * 1.0e-6;
  l.patch_depth_m = o.depth_um * 1.0e-6;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 20;
  l.initial_pool_cells = 120;
  l.crypt = {0.30, 0.07, 0.02 / 3600.0, 2.0};
  l.exposed_proximal = {0.35, 0.50, 0.10 / 3600.0, 1.0};
  l.exposed_distal = {0.35, 0.50, 0.20 / 3600.0, 0.5};
  l.transit_half_life_s = 2.0 * 3600.0;
  l.reattach_prob_per_transit = 0.5;
  l.establish_prob_single = 0.05;
  l.bloom_factor = o.bloom_factor;
  if (o.contraction_rate >= 0.0) l.contraction_rate_per_min = o.contraction_rate;
  l.live_physics_mode = o.live_mode;
  l.live_crypt_contraction_shelter_scale = o.shelter_scale;
  l.audit.interval_s = 3600.0;
  l.audit.tolerance = 0.25;
  l.audit.halt_on_exceed = false;
  cfg.enabled_fixes = {"metabolism"};
  const std::vector<Int> live_ids = choose_live(cfg, o.n_live);
  l.audit.patch_indices = live_ids;

  MucusSegment seg;
  seg.init(cfg);
  const std::unordered_set<Int> live_set(live_ids.begin(), live_ids.end());

  std::map<Int, Int> reseeds_into_live;  // patch -> cells from pool
  const Int steps = static_cast<Int>(std::llround(o.horizon_h * 3600.0 / kDt));
  const Int every = static_cast<Int>(std::llround(kSample / kDt));
  std::vector<std::pair<Real, std::map<Int, PatchCensus>>> samples;
  std::vector<std::pair<Real, std::map<Int, Int>>> status_samples;
  auto status_map = [&seg]() {
    std::map<Int, Int> s;
    for (const Patch& p : seg.patches()) s[p.id] = to_underlying(p.status);
    return s;
  };
  samples.emplace_back(0.0, census(seg));
  status_samples.emplace_back(0.0, status_map());
  Int closure_failures = 0;
  for (Int step = 0; step < steps; ++step) {
    std::unordered_set<TagID> pool_tags;
    for (const LuminalPacket& pk : seg.pool()) {
      for (const Agent& a : pk.cells) pool_tags.insert(a.identity.tag);
    }
    std::unordered_map<TagID, Int> before_live;
    seg.for_each_patch_colonist([&](const Patch& p, const Agent& a) {
      if (p.live) before_live[a.identity.tag] = p.id;
    });
    seg.step(kDt);
    seg.for_each_patch_colonist([&](const Patch& p, const Agent& a) {
      if (!p.live) return;
      if (pool_tags.contains(a.identity.tag) &&
          !before_live.contains(a.identity.tag)) {
        ++reseeds_into_live[p.id];
      }
    });
    if (!seg.ledger_closed()) ++closure_failures;
    if (seg.step_count() % every == 0) {
      samples.emplace_back(seg.time(), census(seg));
      status_samples.emplace_back(seg.time(), status_map());
    }
    if (seg.termination_cause() != TerminationCause::IncompleteUnknown) break;
  }

  std::ofstream out(o.out, std::ios::trunc);
  if (!out) throw IOError("cannot open " + o.out);
  out << std::setprecision(10) << "{\"schema\":\"advisory_phase1_live_v1\""
      << ",\"git_sha\":\"" << GUTIBM_GIT_SHA << "\",\"seed\":" << o.seed
      << ",\"live_mode\":\"" << o.live_mode << "\""
      << ",\"bloom_factor\":" << o.bloom_factor
      << ",\"shelter_scale\":" << o.shelter_scale
      << ",\"horizon_s\":" << o.horizon_h * 3600.0
      << ",\"time_s\":" << seg.time()
      << ",\"termination\":\"" << termination_cause_name(seg.termination_cause())
      << "\",\"closure_failures\":" << closure_failures
      << ",\"lateral_um\":" << o.lateral_um << ",\"depth_um\":" << o.depth_um
      << ",\"contraction_rate_per_min\":" << l.contraction_rate_per_min
      << ",\"ledger\":{\"births\":" << seg.ledger().births
      << ",\"washout\":" << seg.ledger().washout_departures
      << ",\"contraction\":" << seg.ledger().contraction_departures
      << ",\"edge\":" << seg.ledger().edge_departures
      << ",\"bio_deaths\":" << seg.ledger().biological_deaths
      << ",\"distal\":" << seg.ledger().distal_losses << '}'
      << ",\"ledger_reseeds\":" << seg.ledger().reseeds
      << ",\"patches\":[";
  bool first = true;
  for (const Patch& p : seg.patches()) {
    if (!first) out << ',';
    first = false;
    Real halt = -1.0;
    for (const auto& h : seg.halted_patches()) {
      if (h.patch_id == p.id) halt = h.halt_time_s;
    }
    out << "{\"id\":" << p.id << ",\"type\":\"" << patch_type_name(p.type)
        << "\",\"live\":" << (live_set.contains(p.id) ? "true" : "false")
        << ",\"baseline\":" << p.baseline_count
        << ",\"halt_time_s\":" << halt << ",\"pool_to_live_cells\":"
        << (reseeds_into_live.contains(p.id) ? reseeds_into_live.at(p.id) : 0)
        << '}';
  }
  out << "],\"samples\":[";
  for (size_t i = 0; i < samples.size(); ++i) {
    if (i > 0) out << ',';
    out << "{\"t\":" << samples[i].first << ",\"n1\":[";
    bool f = true;
    for (const auto& [id, c] : samples[i].second) {
      out << (f ? "" : ",") << c.by_type[1];
      f = false;
    }
    out << "],\"n2\":[";
    f = true;
    for (const auto& [id, c] : samples[i].second) {
      out << (f ? "" : ",") << c.by_type[2];
      f = false;
    }
    out << "],\"status\":[";
    f = true;
    for (const auto& [id, s] : status_samples[i].second) {
      out << (f ? "" : ",") << s;
      f = false;
    }
    out << "]}";
  }
  out << "]}\n";
  std::cout << "live seed=" << o.seed << " mode=" << o.live_mode
            << " bf=" << o.bloom_factor << " t=" << seg.time() << '\n';
  return 0;
}

// --------------------------------------------------------------- chain
int run_chain(const Options& o) {
  SimulationConfig cfg = base_config(o.seed, false);
  admissible_layer2(cfg.layer2, o.patches_per_region);
  cfg.layer2.reattach_prob_per_transit = o.layer2_reattach;
  auto& c = cfg.layer3;
  c.enabled = true;
  c.n_patches_per_region = o.patches_per_region;
  c.f_edge = 0.2;
  c.reattach_p0 = o.reattach_p0;
  c.lumen_seed_cells = 3000.0;
  c.purge_at_s = -1.0;
  ColonicChain chain;
  chain.init(cfg);
  const Int steps = static_cast<Int>(std::llround(o.horizon_h * 3600.0 / kDt));
  const Int every = static_cast<Int>(std::llround(kSample / kDt));
  std::ofstream out(o.out, std::ios::trunc);
  if (!out) throw IOError("cannot open " + o.out);
  out << std::setprecision(10) << "{\"schema\":\"advisory_phase1_chain_v1\""
      << ",\"git_sha\":\"" << GUTIBM_GIT_SHA << "\",\"seed\":" << o.seed
      << ",\"reattach_p0\":" << o.reattach_p0
      << ",\"layer2_reattach\":" << o.layer2_reattach
      << ",\"patches_per_region\":" << o.patches_per_region
      << ",\"samples\":[";
  bool first_sample = true;
  auto emit = [&]() {
    out << (first_sample ? "" : ",") << "{\"t\":" << chain.time()
        << ",\"stool_cfu_g\":" << chain.stool_cfu_per_g()
        << ",\"ledger_closed\":" << (chain.ledger_closed() ? 1 : 0)
        << ",\"regions\":[";
    first_sample = false;
    for (Int r = 0; r < kRegionCount; ++r) {
      const MucusSegment& seg = chain.region(r).segment;
      // [type][threshold 1,10,50] occupied counts and type patch totals.
      std::array<std::array<Int, 3>, 3> occ{};
      std::array<Int, 3> tot{};
      Int cells = 0;
      for (const Patch& p : seg.patches()) {
        const auto t = static_cast<size_t>(to_underlying(p.type));
        const Int n = seg.patch_count(p);
        cells += n;
        ++tot[t];
        if (n >= 1) ++occ[t][0];
        if (n >= 10) ++occ[t][1];
        if (n >= 50) ++occ[t][2];
      }
      const LumenObservables lo = chain.lumen_observables(r);
      out << (r ? "," : "") << "{\"tot\":[" << tot[0] << ',' << tot[1] << ','
          << tot[2] << "],\"occ\":[";
      for (size_t t = 0; t < 3; ++t) {
        out << (t ? "," : "") << '[' << occ[t][0] << ',' << occ[t][1] << ','
            << occ[t][2] << ']';
      }
      out << "],\"patch_cells\":" << cells
          << ",\"reseeds\":" << seg.ledger().reseeds
          << ",\"external\":" << seg.ledger().external_arrivals
          << ",\"lumen_cells\":" << lo.total_cells << '}';
    }
    out << "]}";
  };
  emit();
  for (Int step = 0; step < steps; ++step) {
    chain.step(kDt);
    if (chain.step_count() % every == 0) emit();
    if (chain.termination_cause() != TerminationCause::IncompleteUnknown) break;
  }
  out << "],\"termination\":\""
      << termination_cause_name(chain.termination_cause()) << "\"}\n";
  std::cout << "chain seed=" << o.seed << " p0=" << o.reattach_p0
            << " t=" << chain.time() << '\n';
  return 0;
}

}  // namespace
}  // namespace gutibm

int main(int argc, char** argv) {
  using namespace gutibm;
  try {
    const Options o = parse(argc, argv);
    return o.mode == "live" ? run_live(o) : run_chain(o);
  } catch (const std::exception& e) {
    std::cerr << "advisory_phase1 error: " << e.what() << '\n';
    return 2;
  }
}
