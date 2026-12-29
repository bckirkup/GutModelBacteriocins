/* -----------------------------------------------------------------------
   Spec 13 Phase 1 — Layer-2 mucus-segment unit coverage.

   Required by the Phase-1 validation gate:
     (i)   population-ledger closure across patches + pool
     (ii)  seed-fixed invariance under patch-order permutation (G3)
     (iii) checkpoint round-trip of pool + occupancy + patch identity
     (iv)  single-debit attribution per departing agent

   Plus bounds/invariant coverage per the observables contract (G5/G6).
   ----------------------------------------------------------------------- */

#include "error.h"
#include "founder_genotype.h"
#include "genotype_test_helpers.h"
#include "input_parser.h"
#include "layer2_config.h"
#include "layer3_config.h"
#include "lumen.h"
#include "mechanism_capability.h"
#include "mucin_diffusivity.h"
#include "path_utils.h"
#include "plasmid.h"
#include "segment.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <format>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace gutibm;

namespace {

SimulationConfig base_cfg() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 3600.0;
  cfg.seed = 1234;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 100;
  strain.mu_max = 5.0e-4;
  strain.plasmids = {"ColE1"};
  cfg.initial_strains.push_back(strain);

  auto& l = cfg.layer2;
  l.enabled = true;
  l.n_patches = 40;
  l.initial_patch_fraction = 0.5;
  l.initial_founder_cells = 20;
  l.contraction_rate_per_min = 0.5;
  l.agent_loss_fraction = 0.3;
  l.crypt = {0.2, 0.10, 5.6e-6, 2.0};
  l.exposed_proximal = {0.5, 0.5, 2.8e-5, 1.0};
  l.exposed_distal = {0.3, 0.5, 5.6e-5, 0.5};
  l.transit_half_life_s = 3600.0;
  l.reattach_prob_per_transit = 0.5;
  l.establish_prob_single = 0.2;
  l.establish_ratio = 10.0;
  l.invalid_patch_fraction_stop = 1.0;  // never stop mid-test on invalidity
  return cfg;
}

// Drive `n` steps; returns false if the run terminated early.
bool run_steps(MucusSegment& seg, Real dt, int n) {
  for (int i = 0; i < n; ++i) {
    seg.step(dt);
    if (seg.termination_cause() != TerminationCause::IncompleteUnknown) {
      return false;
    }
  }
  return true;
}

// ── (i) Ledger closure across patches + pool ─────────────────────────────
// Every cell is patch resident, in the pool, exported distally, or never
// existed: stocks == initial + births - distal at every step.
void test_ledger_closure() {
  SimulationConfig cfg = base_cfg();
  MucusSegment seg;
  seg.init(cfg);
  const Real dt = cfg.time.bio_dt;

  Int patch_before = 0;
  Int pool_before = 0;
  for (const auto& p : seg.patches()) patch_before += static_cast<Int>(p.colonists.size());
  for (const auto& q : seg.pool()) pool_before += static_cast<Int>(q.cells.size());
  assert(patch_before + pool_before ==
         seg.ledger().initial_cells);

  for (int step = 0; step < 200; ++step) {
    const Int births_before = seg.ledger().births;
    const Int wash_before = seg.ledger().washout_departures;
    const Int con_before = seg.ledger().contraction_departures;
    const Int res_before = seg.ledger().reseeds;
    const Int dist_before = seg.ledger().distal_losses;

    seg.step(dt);
    assert(seg.termination_cause() == TerminationCause::IncompleteUnknown);

    Int patches = 0;
    for (const auto& p : seg.patches()) patches += static_cast<Int>(p.colonists.size());
    Int pool = 0;
    for (const auto& q : seg.pool()) pool += static_cast<Int>(q.cells.size());

    // Closure: total stocks track births minus the only true sink.
    assert(patches + pool ==
           seg.ledger().initial_cells + seg.ledger().births -
               seg.ledger().distal_losses);
    // Per-step patch delta: births enter, both loss channels and the
    // single reseed direction move between patch and pool stocks.
    const Int departures =
        (seg.ledger().washout_departures - wash_before) +
        (seg.ledger().contraction_departures - con_before);
    const Int arrivals = seg.ledger().reseeds - res_before;
    assert(patches - patch_before ==
           (seg.ledger().births - births_before) - departures + arrivals);
    const Int exits = seg.ledger().distal_losses - dist_before;
    assert(pool - pool_before == departures - arrivals - exits);
    patch_before = patches;
    pool_before = pool;
  }
  // All four channels must have been exercised to make this a real test.
  assert(seg.ledger().births > 0);
  assert(seg.ledger().contraction_departures > 0);
  assert(seg.ledger().washout_departures > 0);
  assert(seg.ledger().distal_losses > 0);
  std::cout << "ledger_closure: births=" << seg.ledger().births
            << " washout=" << seg.ledger().washout_departures
            << " contraction=" << seg.ledger().contraction_departures
            << " reseeds=" << seg.ledger().reseeds
            << " distal=" << seg.ledger().distal_losses << '\n';
}

// ── (iv) Single-debit attribution ────────────────────────────────────────
// With both channels firing on the same patch in the same step, the
// number of cells leaving that patch equals contraction + washout
// departures — each departing agent is debited exactly once.
void test_single_debit_attribution() {
  SimulationConfig cfg = base_cfg();
  auto& l = cfg.layer2;
  l.n_patches = 12;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 50;
  l.contraction_rate_per_min = 60.0;  // fires every step at dt=60 s
  l.agent_loss_fraction = 0.4;
  l.crypt = {1.0, 0.5, 5.6e-4, 2.0};   // all crypt: high single-cell loss
  l.exposed_proximal = {0.0, 0.5, 2.8e-5, 1.0};
  l.exposed_distal = {0.0, 0.5, 5.6e-5, 0.5};
  l.reattach_prob_per_transit = 0.0;   // isolate departures
  l.establish_prob_single = 0.0;

  MucusSegment seg;
  seg.init(cfg);
  const Real dt = cfg.time.bio_dt;

  for (int step = 0; step < 30; ++step) {
    std::vector<Int> before;
    for (const auto& p : seg.patches()) {
      before.push_back(static_cast<Int>(p.colonists.size()));
    }
    const Int wash_before = seg.ledger().washout_departures;
    const Int con_before = seg.ledger().contraction_departures;
    const Int births_before = seg.ledger().births;
    const Int res_before = seg.ledger().reseeds;

    seg.step(dt);

    const Int departures =
        (seg.ledger().washout_departures - wash_before) +
        (seg.ledger().contraction_departures - con_before);
    const Int births = seg.ledger().births - births_before;
    const Int arrivals = seg.ledger().reseeds - res_before;

    // Patch-level single debit: departed cells = ledger increments.
    for (size_t i = 0; i < seg.patches().size(); ++i) {
      const auto n_now =
          static_cast<Int>(seg.patches()[i].colonists.size());
      // Each patch's population can only drop by what left it.
      assert(n_now <= before[i] + births + arrivals);
    }
    // births/arrivals are spread over patches; the aggregate identity is
    // what must hold exactly:  delta(patch_cells) = births + reseeds - losses
    Int patch_now = 0;
    for (const auto& p : seg.patches()) {
      patch_now += static_cast<Int>(p.colonists.size());
    }
    Int patch_then = 0;
    for (const Int v : before) patch_then += v;
    assert(patch_now == patch_then + births + arrivals - departures);
  }
  assert(seg.ledger().contraction_departures > 0);
  assert(seg.ledger().washout_departures > 0);
  std::cout << "single_debit: washout=" << seg.ledger().washout_departures
            << " contraction=" << seg.ledger().contraction_departures
            << '\n';
}

// ── (ii) Seed-fixed invariance under patch-order permutation (G3) ────────
void test_seed_invariance_under_permutation() {
  SimulationConfig cfg = base_cfg();

  MucusSegment seg_a;
  seg_a.init(cfg);
  const bool ok_a = run_steps(seg_a, cfg.time.bio_dt, 120);
  assert(ok_a);

  MucusSegment seg_b;
  seg_b.init(cfg);
  // Reverse permutation: every patch's draws must be keyed to its own
  // stream, so the trajectory is identical under any iteration order.
  std::vector<Int> rev(static_cast<size_t>(cfg.layer2.n_patches));
  std::iota(rev.begin(), rev.end(), 0);
  std::ranges::reverse(rev);
  seg_b.permute_patch_order_for_testing(rev);
  const bool ok_b = run_steps(seg_b, cfg.time.bio_dt, 120);
  assert(ok_b);

  assert(seg_a.fingerprint() == seg_b.fingerprint());
  std::cout << "seed_invariance: fingerprint=" << seg_a.fingerprint()
            << '\n';
}

// ── (iii) Checkpoint round-trip: pool + occupancy + patch identity ───────
void test_checkpoint_roundtrip() {
#ifdef GUTIBM_HDF5
  const std::string path =
      resolve_test_h5_path("GUTIBM_LAYER2_CKPT_H5", "layer2_segment");

  SimulationConfig cfg = base_cfg();
  const Real dt = cfg.time.bio_dt;

  MucusSegment seg_a;
  seg_a.init(cfg);
  assert(run_steps(seg_a, dt, 90));
  seg_a.write_checkpoint(path);

  MucusSegment seg_b;
  seg_b.init_from_checkpoint(cfg, path);
  assert(run_steps(seg_b, dt, 90));

  MucusSegment seg_ref;
  seg_ref.init(cfg);
  assert(run_steps(seg_ref, dt, 180));

  assert(seg_b.fingerprint() == seg_ref.fingerprint());
  // Patch identity persisted: same type/status assignment.
  for (size_t i = 0; i < seg_b.patches().size(); ++i) {
    assert(seg_b.patches()[i].type == seg_ref.patches()[i].type);
    assert(seg_b.patches()[i].id == seg_ref.patches()[i].id);
  }
  // Ledger restores identically.
  assert(seg_b.ledger().initial_cells ==
         seg_ref.ledger().initial_cells);
  assert(seg_b.ledger().births == seg_ref.ledger().births);
  assert(seg_b.ledger().washout_departures ==
         seg_ref.ledger().washout_departures);
  assert(seg_b.ledger().contraction_departures ==
         seg_ref.ledger().contraction_departures);
  assert(seg_b.ledger().reseeds == seg_ref.ledger().reseeds);
  assert(seg_b.ledger().distal_losses ==
         seg_ref.ledger().distal_losses);
  std::cout << "checkpoint_roundtrip: fingerprint=" << seg_b.fingerprint()
            << " pool=" << seg_b.pool().size() << '\n';
#else
  std::cout << "checkpoint_roundtrip: skipped (no HDF5 build)\n";
#endif
}

// ── Bounds and observable invariants (G5/G6) ─────────────────────────────
void test_observables_bounds() {
  SimulationConfig cfg = base_cfg();
  MucusSegment seg;
  seg.init(cfg);
  const Real dt = cfg.time.bio_dt;
  for (int i = 0; i < 60; ++i) {
    seg.step(dt);
    const auto o = seg.observables();
    for (const auto& to : o.per_type) {
      assert(to.occupancy >= 0.0 && to.occupancy <= 1.0);
      assert(to.n_occupied <= to.n_patches);
      assert(std::isfinite(to.mean_density_occupied));
    }
    assert(std::isfinite(o.segment_mean_cfu_ml));
    assert(o.segment_mean_cfu_ml >= 0.0);
    // G6 identity: CFU/cm^2 = cells/mL * thickness(cm).
    const Real expected =
        o.segment_mean_cfu_ml * cfg.layer2.mucus_thickness_m * 100.0;
    assert(std::abs(o.segment_cfu_cm2 - expected) < 1e-9 * (expected + 1));
    assert(seg.ledger_closed());
  }
  std::cout << "observables_bounds: mean="
            << seg.observables().segment_mean_cfu_ml << '\n';
}

// ── Config parsing ────────────────────────────────────────────────────────
void test_layer2_config_parsing() {
  const std::string path =
      std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/layer2_config.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.layer2.enabled);
  assert(cfg.layer2.n_patches == 64);
  assert(std::abs(cfg.layer2.contraction_rate_per_min - 0.7) < 1e-12);
  assert(std::abs(cfg.layer2.crypt.fraction - 0.1) < 1e-12);
  assert(std::abs(cfg.layer2.crypt.disruption_prob - 0.08) < 1e-12);
  assert(std::abs(cfg.layer2.crypt.single_cell_loss_per_s -
                  0.02 / 3600.0) < 1e-15);
  assert(std::abs(cfg.layer2.exposed_proximal.supply_mult - 1.5) < 1e-12);
  assert(std::abs(cfg.layer2.establish_ratio - 25.0) < 1e-12);

  // Nested and flat JSON parsing for audit.patch_indices + validation rejections
  {
    const std::string tmp = secure_temp_file("gutibm_l2_cfg_");
    {
      std::ofstream out(tmp);
      out << R"({"layer2": {"enabled": true, "n_patches": 8, "audit": {"patch_indices": [0, 3, 7], "halt_on_exceed": false, "tolerance": 0.4}}})";
    }
    SimulationConfig parsed = InputParser::parse(tmp);
    assert((parsed.layer2.audit.patch_indices == std::vector<Int>{0, 3, 7}));
    assert(!parsed.layer2.audit.halt_on_exceed);
    assert(std::abs(parsed.layer2.audit.tolerance - 0.4) < 1e-12);

    // Reject specifying both patch_index and patch_indices in JSON
    {
      std::ofstream out(tmp);
      out << R"({"layer2": {"enabled": true, "n_patches": 8, "audit": {"patch_index": 0, "patch_indices": [1]}}})";
    }
    bool rejected_both = false;
    try {
      (void)InputParser::parse(tmp);
    } catch (const ConfigError&) {
      rejected_both = true;
    }
    assert(rejected_both);

    // Reject duplicate entries in patch_indices in JSON
    {
      std::ofstream out(tmp);
      out << R"({"layer2.enabled": true, "layer2.n_patches": 8, "layer2.audit.patch_indices": [2, 2]})";
    }
    bool rejected_dup = false;
    try {
      (void)InputParser::parse(tmp);
    } catch (const ConfigError&) {
      rejected_dup = true;
    }
    assert(rejected_dup);
    std::remove(tmp.c_str());
  }

  std::cout << "config_parsing: n_patches=" << cfg.layer2.n_patches
            << " ratio=" << cfg.layer2.establish_ratio << '\n';
}

// ── Patch-level guards do not kill the run (S5) ───────────────────────────
void test_bloom_halt_is_patch_local() {
  SimulationConfig cfg = base_cfg();
  auto& l = cfg.layer2;
  l.n_patches = 8;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 5;
  l.initial_pool_cells = 2000;     // heavy inflow drives a bloom
  l.transit_half_life_s = 600.0;   // frequent transit draws
  l.reattach_prob_per_transit = 1.0;
  l.establish_prob_single = 1.0;
  l.bloom_factor = 1.5;            // bound = 7 cells per seeded patch
  l.bloom_sustain_s = 0.0;
  l.contraction_rate_per_min = 0.0;
  l.invalid_patch_fraction_stop = 1.0;

  MucusSegment seg;
  seg.init(cfg);
  bool any_halted = false;
  for (int i = 0; i < 60; ++i) {
    if (any_halted) break;
    seg.step(cfg.time.bio_dt);
    for (const auto& p : seg.patches()) {
      if (p.status != PatchStatus::Active) any_halted = true;
    }
  }
  assert(any_halted);
  assert(seg.termination_cause() ==
         TerminationCause::IncompleteUnknown);  // run survives
  assert(seg.ledger_closed());
  std::cout << "bloom_halt: run survived with halted patches\n";
}

// ── Founder genotype propagation (external audit, step 1) ────────────
// The declared resistant phenotype, configured plasmid cluster and CDI
// fields must reach every construction site — patch founders AND the
// initial pool — not just the live-Simulation path.
void test_founder_genotype_propagation() {
  SimulationConfig cfg = base_cfg();
  cfg.initial_strains.clear();

  SimulationConfig::InitialStrain s_strain;  // sensitive, no plasmids
  s_strain.type = 1;
  s_strain.count = 50;
  s_strain.mu_max = 5.0e-4;

  SimulationConfig::InitialStrain r_strain;  // declared R phenocopy
  r_strain.type = 2;
  r_strain.count = 50;
  r_strain.mu_max = 4.0e-4;
  r_strain.plasmids = {"ColE1"};
  test::declare_resistant_founder(r_strain);
  cfg.initial_strains = {s_strain, r_strain};

  auto& l = cfg.layer2;
  l.n_patches = 8;
  l.initial_patch_fraction = 1.0;  // every patch seeded
  l.initial_founder_cells = 8;     // proportional 4 + 4 split
  l.initial_pool_cells = 4;        // 2 + 2 pool singles

  MucusSegment seg;
  seg.init(cfg);

  // Layer-2 founders carry the scoped mucin-charge retardation model;
  // explicit overrides are covered in test_layered_mucin_diffusivity_model.
  const Real expected_ret = mucin_diffusivity::charge_retardation(
      PlasmidLibrary::find("ColE1")->cluster.pI,
      cfg.fixes.bacteriocin.mucin_charge.ph);
  const Int btub = to_underlying(ReceptorType::BtuB);

  int r_colonists = 0;
  int s_colonists = 0;
  seg.for_each_colonist([&r_colonists, &s_colonists, expected_ret](const Agent& a) {
    const Int btub = to_underlying(ReceptorType::BtuB);
    if (a.identity.type == 2) {
      ++r_colonists;
      test::expect_declared_r_phenotype(a, btub);
      test::expect_configured_cluster(a, expected_ret);
      assert(a.genome.lineage_id == a.identity.tag);
    } else {
      ++s_colonists;
      assert(a.state != PhenoState::RESISTANT);
      assert(a.genome.cdi_type == 0);
    }
  });
  assert(r_colonists > 0);
  assert(s_colonists > 0);

  int r_pool = 0;
  int s_pool = 0;
  for (const auto& q : seg.pool()) {
    for (const auto& a : q.cells) {
      if (a.identity.type == 2) {
        ++r_pool;
        test::expect_declared_r_phenotype(a, btub);
        test::expect_configured_cluster(a, expected_ret);
        assert(a.genome.lineage_id == a.identity.tag);
      } else {
        ++s_pool;
      }
    }
  }
  assert(r_pool > 0);
  assert(s_pool > 0);
  std::cout << "founder_genotype: r_colonists=" << r_colonists
            << " s_colonists=" << s_colonists << " r_pool=" << r_pool
            << " s_pool=" << s_pool << '\n';
}

// plasmid_overrides change the carried cluster through
// configured_plasmid_cluster — the same semantics the live path applies.
void test_founder_genotype_helper_contract() {
  SimulationConfig cfg = base_cfg();
  auto& strain = cfg.initial_strains.front();
  test::declare_resistant_founder(strain);
  cfg.plasmid_overrides["ColE1"].retardation = 1.2;
  cfg.plasmid_overrides["ColE1"].burst_size = 42.0;

  Agent a = Agent::create_default(1001, strain.type, Vec3{0, 0, 0},
                                  strain.mu_max);
  apply_founder_genotype(a, strain, cfg);
  const Int btub = to_underlying(ReceptorType::BtuB);
  test::expect_declared_r_phenotype(a, btub);
  assert(a.genome.bi_loci.size() == 1);
  assert(a.genome.bi_loci[0].retardation == 1.2);
  assert(a.genome.bi_loci[0].burst_size == 42.0);
  std::cout << "founder_genotype_helper: overrides applied\n";
}

// Declared phenotype survives checkpoint/restart via the agent_transfer
// blobs that already serialize patch + pool cells.
void test_genotype_survives_checkpoint() {
#ifdef GUTIBM_HDF5
  const std::string path =
      resolve_test_h5_path("GUTIBM_LAYER2_CKPT_H5", "layer2_genotype");

  SimulationConfig cfg = base_cfg();
  auto& strain = cfg.initial_strains.front();
  test::declare_resistant_founder(strain);
  cfg.layer2.n_patches = 8;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 8;
  cfg.layer2.initial_pool_cells = 4;

  MucusSegment seg_a;
  seg_a.init(cfg);
  seg_a.write_checkpoint(path);

  MucusSegment seg_b;
  seg_b.init_from_checkpoint(cfg, path);

  const Int btub = to_underlying(ReceptorType::BtuB);
  int restored = 0;
  seg_b.for_each_colonist([&restored](const Agent& a) {
    ++restored;
    test::expect_declared_r_phenotype(a, to_underlying(ReceptorType::BtuB));
    assert(a.genome.bi_loci.size() == 1);
  });
  assert(restored > 0);
  int pool_restored = 0;
  for (const auto& q : seg_b.pool()) {
    for (const auto& a : q.cells) {
      ++pool_restored;
      test::expect_declared_r_phenotype(a, btub);
    }
  }
  assert(pool_restored > 0);
  std::cout << "genotype_checkpoint: colonists=" << restored
            << " pool=" << pool_restored << '\n';
#else
  std::cout << "genotype_checkpoint: skipped (no HDF5 build)\n";
#endif
}

// ── Capability limit (external audit, step 1) ────────────────────────
// A tabulated-layer config that sets mechanism-dynamics parameters is a
// sweep of unused parameters: validate_config must refuse it and name
// the unsupported keys rather than produce identical outputs.
void test_capability_limit_reports_dead_params() {
  // A clean tabulated config passes, and founder genotype declarations
  // are carried state — they must NOT be flagged as mechanism knobs.
  {
    SimulationConfig cfg = base_cfg();
    cfg.initial_strains[0].plasmids = {"ColE1"};
    test::declare_resistant_founder(cfg.initial_strains[0]);
    assert(unexecuted_mechanism_params(cfg).empty());
    MucusSegment seg;
    seg.init(cfg);
  }

  const int refused = test::expect_dead_knobs_refused(
      {
          {"sos_lysis_prob sweep", "fixes.bacteriocin.sos_lysis_prob",
           test::knob_sos_lysis},
          {"retardation override sweep", "plasmid_overrides",
           test::knob_retardation_override},
          {"fix list", "enabled_fixes", test::knob_fix_list},
          {"receptor affinity", "fixes.receptor.kd_b12_btuB",
           [](SimulationConfig& c) {
             c.fixes.receptor.kd_b12_btuB = 1e-3;
           }},
          {"ROS mortality", "chem_env.oxygen.k_ROS",
           [](SimulationConfig& c) { c.chem_env.oxygen.k_ROS = 1e-6; }},
          {"immigration", "immigration.enabled",
           [](SimulationConfig& c) { c.immigration.enabled = true; }},
          {"motility knob", "cell_bio.motility.enabled",
           [](SimulationConfig& c) {
             c.cell_bio.motility.enabled = false;
           }},
          {"toxin lumping", "qssa.toxin_lumping",
           [](SimulationConfig& c) { c.qssa.toxin_lumping = "lumped"; }},
      },
      base_cfg(),
      [](const SimulationConfig& c) {
        MucusSegment seg;
        seg.init(c);
      });
  std::cout << "capability_limit: " << refused << " dead knobs refused\n";
}

// ── Live audit slot (Edison step 2): mechanism-capable patch ────────────
// One small-domain patch substituted by a real Simulation so each step
// is fast enough for unit coverage.
SimulationConfig live_cfg_for_test() {
  SimulationConfig cfg = base_cfg();
  auto& l = cfg.layer2;
  l.n_patches = 1;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 20;
  l.patch_lateral_m = 60.0e-6;
  l.patch_depth_m = 60.0e-6;
  l.contraction_rate_per_min = 0.0;
  l.transit_half_life_s = 600.0;
  l.reattach_prob_per_transit = 0.0;
  l.establish_prob_single = 0.0;
  l.audit.patch_index = 0;
  l.audit.halt_on_exceed = false;
  return cfg;
}

SegmentLedger run_crypt_arm(bool l1_crypt, Real shelter_scale,
                            std::string_view prov_path) {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.seed = 20261122;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 20.0 * 60.0;
  cfg.layer2.n_patches = 1;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 40.0e-6;
  cfg.layer2.crypt = {1.0, 0.10, 5.6e-6, 2.0};
  cfg.layer2.exposed_proximal = {0.0, 0.90, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.0, 0.90, 5.6e-5, 0.5};
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 30;
  cfg.layer2.contraction_rate_per_min = 60.0;  // contraction fires every step
  cfg.layer2.agent_loss_fraction = 0.2;
  cfg.layer2.reattach_prob_per_transit = 0.0;
  cfg.layer2.bloom_factor = 100.0;
  cfg.layer2.invalid_patch_fraction_stop = 1.0;
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.live_crypt_flow_for_crypt_patches = l1_crypt;
  cfg.layer2.live_crypt_contraction_shelter_scale = shelter_scale;
  cfg.layer2.live_inherit_oxygen = true;
  cfg.chem_env.oxygen.enabled = true;
  cfg.advection.radial_turnover = 600.0;  // brisk flow to expose L1 shelter
  cfg.advection.crypt_depth = 20.0e-6;
  cfg.layer2.provenance_file = prov_path;

  MucusSegment seg;
  seg.init(cfg);
  const int rc = seg.run();
  assert(rc == 0);
  assert(seg.ledger_closed());
  return seg.ledger();
}

SimulationConfig make_comparability_cfg(bool align_delivery) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.profile_steps = false;
  cfg.seed = 20261028;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 12.0 * 3600.0;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 30;
  strain.mu_max = 5.0e-4;
  cfg.initial_strains.push_back(strain);

  // Match GAP-07 60x60x60 um crypt patch (2x supply => PatchTable K = 57.402)
  // with default uniform founder placement and metabolism+mechanics.
  cfg.enabled_fixes = {"metabolism", "mechanics"};

  auto& l = cfg.layer2;
  l.enabled = true;
  l.n_patches = 1;
  l.patch_lateral_m = 60.0e-6;
  l.patch_depth_m = 60.0e-6;
  l.crypt = {1.0, 0.0, 0.0, 2.0};
  l.exposed_proximal = {0.0, 0.0, 0.0, 1.0};
  l.exposed_distal = {0.0, 0.0, 0.0, 0.5};
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 30;
  l.contraction_rate_per_min = 0.0;
  l.reattach_prob_per_transit = 0.0;
  l.bloom_factor = 10.0;
  l.bloom_sustain_s = 3600.0;
  l.invalid_patch_fraction_stop = 1.0;
  l.audit.patch_index = 0;
  l.audit.interval_s = 21600.0;
  l.audit.halt_on_exceed = false;
  if (align_delivery) {
    l.live_physics_mode = "ladder_delivery";
  }
  return cfg;
}

int singleton_live_contraction_survivors(Real accessibility, int n_seeds) {
  int survivors = 0;
  for (int i = 0; i < n_seeds; ++i) {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.seed = static_cast<uint64_t>(3000 + i);
    cfg.initial_strains.front().mu_max = 0.0;
    auto& l = cfg.layer2;
    l.initial_founder_cells = 1;
    l.contraction_rate_per_min = 60.0;
    l.agent_loss_fraction = 1.0;
    l.mucus_accessibility = accessibility;
    l.crypt = {0.0, 1.0, 0.0, 2.0};
    l.exposed_proximal = {1.0, 1.0, 0.0, 1.0};
    l.exposed_distal = {0.0, 1.0, 0.0, 0.5};

    MucusSegment seg;
    seg.init(cfg);
    assert(seg.patches()[0].live);
    Int founders = 0;
    seg.for_each_colonist([&founders](const Agent&) { ++founders; });
    assert(founders == 1);
    seg.step(cfg.time.bio_dt);
    assert(seg.ledger_closed());
    if (seg.ledger().contraction_departures == 0) {
      ++survivors;
    }
  }
  return survivors;
}

// High-accessibility entrainment shelter must also act in sparse live
// patches. The legacy integer ceil still defines the downstream fragment
// envelope, but sheltered cells inside that envelope are retained
// probabilistically; a singleton is therefore no longer doomed whenever a
// contraction fires.
void test_live_patch_accessibility_shelters_sparse_contraction() {
  constexpr int kSeeds = 12;
  const int neutral_survivors =
      singleton_live_contraction_survivors(0.5, kSeeds);
  const int sheltered_survivors =
      singleton_live_contraction_survivors(1.0, kSeeds);
  assert(neutral_survivors == 0);
  assert(sheltered_survivors > 0);
  std::cout << "live_accessibility_shelter: survivors=" << sheltered_survivors
            << '/' << kSeeds << " neutral=" << neutral_survivors << '\n';
}

// When shelter retains cells between harvested neighbours, the departure is
// no longer one contiguous gel fragment. Export each contiguous x-run as its
// own contraction packet while preserving the total cell ledger.
void test_live_patch_accessibility_splits_interrupted_fragment_runs() {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.seed = 5000;
  cfg.initial_strains.front().mu_max = 0.0;
  auto& l = cfg.layer2;
  l.initial_founder_cells = 20;
  l.contraction_rate_per_min = 60.0;
  l.agent_loss_fraction = 1.0;
  l.mucus_accessibility = 0.75;
  l.transit_half_life_s = 1.0e12;
  l.crypt = {0.0, 1.0, 0.0, 2.0};
  l.exposed_proximal = {1.0, 1.0, 0.0, 1.0};
  l.exposed_distal = {0.0, 1.0, 0.0, 0.5};

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.patches()[0].live);
  seg.step(cfg.time.bio_dt);
  assert(seg.ledger_closed());
  const Int departed = seg.ledger().contraction_departures;
  assert(departed > 0);
  Int fragment_packets = 0;
  Int packet_cells = 0;
  for (const auto& pkt : seg.pool()) {
    if (pkt.kind != PacketKind::Fragment) continue;
    ++fragment_packets;
    packet_cells += static_cast<Int>(pkt.cells.size());
  }
  std::cout << "live_accessibility_fragment_runs: packets=" << fragment_packets
            << " cells=" << packet_cells << '\n';
  assert(fragment_packets > 1);
  assert(packet_cells == departed);
}

// Biological deaths inside the live engine book into
// ledger_.biological_deaths: with basal SOS lysis forcing kills while
// contraction harvests fragments, closure must hold at every step —
// the same cells cannot be counted as both death and departure.
void test_live_patch_death_accounting() {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.layer2.contraction_rate_per_min = 60.0;  // fragment harvest every step
  cfg.fixes.bacteriocin.sos_basal_rate = 0.02; // ~70% SOS induction per step

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.patches()[0].live);

  Int colonists = 0;
  seg.for_each_colonist([&colonists](const Agent&) { ++colonists; });
  assert(colonists == 20);  // founders mirrored into the live engine

  for (int i = 0; i < 15; ++i) {
    seg.step(cfg.time.bio_dt);
    // Every cell lysing or departing early is a legitimate stop; the
    // ledger must still have closed at the final step.
    assert(seg.termination_cause() ==
               TerminationCause::IncompleteUnknown ||
           seg.termination_cause() == TerminationCause::PopulationStop);
    assert(seg.ledger_closed());
    // Explicit conservation identity: cells in == cells out + deaths.
    Int stocks = 0;
    seg.for_each_colonist([&stocks](const Agent&) { ++stocks; });
    for (const auto& q : seg.pool()) {
      stocks += static_cast<Int>(q.cells.size());
    }
    const auto& L = seg.ledger();
    assert(stocks + L.distal_losses + L.biological_deaths ==
           L.initial_cells + L.births + L.external_arrivals);
    if (seg.termination_cause() != TerminationCause::IncompleteUnknown) {
      break;
    }
  }
  assert(seg.ledger().biological_deaths > 0);
  assert(seg.ledger().contraction_departures > 0);
  std::cout << "live_death_accounting: deaths="
            << seg.ledger().biological_deaths
            << " contraction=" << seg.ledger().contraction_departures
            << " births=" << seg.ledger().births << '\n';
}

// Influx: a pre-seeded luminal pool reattaching into the (only, live)
// patch lands inside the embedded Simulation, not the colonist vector.
void test_live_patch_pool_influx() {
  SimulationConfig cfg = live_cfg_for_test();
  // This test isolates pool re-entry bookkeeping; positional redistribution
  // from run-and-tumble motility is outside the mechanism under test.
  cfg.cell_bio.motility.enabled = false;
  auto& l = cfg.layer2;
  l.initial_pool_cells = 60;
  l.transit_half_life_s = 300.0;
  l.reattach_prob_per_transit = 1.0;
  l.establish_prob_single = 1.0;

  MucusSegment seg;
  seg.init(cfg);
  for (int i = 0; i < 60 && seg.ledger().reseeds == 0; ++i) {
    seg.step(cfg.time.bio_dt);
    assert(seg.termination_cause() ==
               TerminationCause::IncompleteUnknown ||
           seg.termination_cause() == TerminationCause::PopulationStop);
    assert(seg.ledger_closed());
  }
  assert(seg.ledger().reseeds > 0);
  // Reseeded cells are visible through the live-aware colonist view.
  Int colonists = 0;
  seg.for_each_colonist([&colonists](const Agent&) { ++colonists; });
  assert(colonists > 20);
  std::cout << "live_pool_influx: reseeds=" << seg.ledger().reseeds
            << " colonists=" << colonists << '\n';
}

// Efflux + handoff: pool distal exits routed through the pool-exit sink
// land in a LumenCompartment keyed by founder lineage_id — the minimal
// segment->chain handoff the Layer-3 driver wires identically.
void test_live_patch_pool_handoff() {
  SimulationConfig cfg = live_cfg_for_test();
  auto& l = cfg.layer2;
  l.n_patches = 2;
  l.crypt = {0.0, 0.0, 0.0, 0.0};
  l.exposed_proximal = {1.0, 0.9, 1e-3, 1.0};  // heavy single-cell washout
  l.exposed_distal = {0.0, 0.9, 1e-3, 1.0};
  l.transit_half_life_s = 300.0;
  l.reattach_prob_per_transit = 0.0;

  Layer3RegionConfig rc;
  LumenCompartment lumen;
  lumen.init(rc, {}, 0.0);
  MucusSegment seg;
  seg.init(cfg);
  seg.set_pool_exit_sink(
      [&lumen](std::vector<Agent>&& cells) {
        lumen.add_cells(std::move(cells));
      });

  for (int i = 0; i < 60 && seg.ledger().distal_losses == 0; ++i) {
    seg.step(cfg.time.bio_dt);
    assert(seg.termination_cause() ==
               TerminationCause::IncompleteUnknown ||
           seg.termination_cause() == TerminationCause::PopulationStop);
    assert(seg.ledger_closed());
  }
  assert(seg.ledger().distal_losses > 0);
  assert(!lumen.lineages().empty());
  // Every delivered cell resolves to its founder lineage.
  Real total = 0.0;
  for (const auto& [lin, entry] : lumen.lineages()) {
    assert(lin == entry.exemplar.genome.lineage_id);
    total += entry.count;
  }
  assert(std::abs(total - static_cast<Real>(seg.ledger().distal_losses)) <
         1e-9);
  std::cout << "live_pool_handoff: distal=" << seg.ledger().distal_losses
            << " lumen_lineages=" << lumen.lineages().size() << '\n';
}

// Seed invariance for the live slot: two segments with the same config
// produce identical live-patch trajectories (fingerprint covers live
// agent tags + lineage ids now).
void test_live_patch_seed_invariance() {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.layer2.contraction_rate_per_min = 5.0;

  MucusSegment seg_a;
  seg_a.init(cfg);
  MucusSegment seg_b;
  seg_b.init(cfg);
  for (int i = 0; i < 10; ++i) {
    seg_a.step(cfg.time.bio_dt);
    seg_b.step(cfg.time.bio_dt);
    // Identical seeds must terminate identically (population_stop on a
    // fully drained patch is a legitimate identical end).
    assert(seg_a.termination_cause() == seg_b.termination_cause());
  }
  assert(seg_a.fingerprint() == seg_b.fingerprint());
  std::cout << "live_seed_invariance: fingerprint=" << seg_a.fingerprint()
            << '\n';
}

// The audit slot is the sanctioned mechanism-execution hole in the
// capability gate: the same sos_basal_rate that is refused on a fully
// tabulated segment is admitted when a live patch hosts it.
void test_audit_slot_admits_mechanism_config() {
  SimulationConfig live_cfg = live_cfg_for_test();
  live_cfg.fixes.bacteriocin.sos_basal_rate = 0.02;
  {
    MucusSegment seg;
    seg.init(live_cfg);  // audit.patch_index = 0: admitted
  }
  SimulationConfig tab_cfg = live_cfg;
  tab_cfg.layer2.audit.patch_index = -1;
  bool refused = false;
  try {
    MucusSegment seg;
    seg.init(tab_cfg);
  } catch (const ConfigError& e) {
    refused = std::string(e.what()).find("sos_basal_rate") !=
              std::string::npos;
  }
  assert(refused);
  std::cout << "audit_capability: mechanism config admitted only "
               "with live slot\n";
}

// Minimal RFC-8259 unique-key checker for JSON documents emitted by prov.json.
class JsonUniqueKeyParser {
 public:
  explicit JsonUniqueKeyParser(std::string_view text) : text_(text) {}

  bool parse() { return parse_val(); }

 private:
  void skip_ws() {
    while (pos_ < text_.size() &&
           std::isspace(static_cast<unsigned char>(text_[pos_]))) {
      ++pos_;
    }
  }

  std::string parse_str() {
    assert(pos_ < text_.size() && text_[pos_] == '"');
    ++pos_;
    std::string s;
    while (pos_ < text_.size()) {
      const char ch = text_[pos_++];
      if (ch == '"') return s;
      if (ch == '\\' && pos_ < text_.size()) {
        s.push_back(text_[pos_++]);
      } else {
        s.push_back(ch);
      }
    }
    assert(false && "unterminated JSON string");
    return s;
  }

  bool parse_object() {
    ++pos_;
    skip_ws();
    if (pos_ < text_.size() && text_[pos_] == '}') {
      ++pos_;
      return true;
    }
    std::set<std::string> seen_keys;
    while (true) {
      skip_ws();
      if (const std::string key = parse_str(); !seen_keys.insert(key).second) {
        return false;  // duplicate key in same JSON object
      }
      skip_ws();
      assert(pos_ < text_.size() && text_[pos_] == ':');
      ++pos_;
      if (!parse_val()) return false;
      skip_ws();
      assert(pos_ < text_.size());
      if (text_[pos_] == '}') {
        ++pos_;
        return true;
      }
      assert(text_[pos_] == ',');
      ++pos_;
    }
  }

  bool parse_array() {
    ++pos_;
    skip_ws();
    if (pos_ < text_.size() && text_[pos_] == ']') {
      ++pos_;
      return true;
    }
    while (true) {
      if (!parse_val()) return false;
      skip_ws();
      assert(pos_ < text_.size());
      if (text_[pos_] == ']') {
        ++pos_;
        return true;
      }
      assert(text_[pos_] == ',');
      ++pos_;
    }
  }

  bool parse_val() {
    skip_ws();
    assert(pos_ < text_.size());
    const char c = text_[pos_];
    if (c == '{') return parse_object();
    if (c == '[') return parse_array();
    if (c == '"') {
      (void)parse_str();
      return true;
    }
    while (pos_ < text_.size() && text_[pos_] != ',' && text_[pos_] != '}' &&
           text_[pos_] != ']' &&
           !std::isspace(static_cast<unsigned char>(text_[pos_]))) {
      ++pos_;
    }
    return true;
  }

  std::string_view text_;
  size_t pos_ = 0;
};

bool has_unique_json_keys(const std::string& text) {
  return JsonUniqueKeyParser(text).parse();
}

// ── Issue #476: terminal deduplication, horizon cause, multi-slot prov.json ─
void test_layer2_io_dedup_horizon_and_provenance() {
  assert(has_unique_json_keys(R"({"a": 1, "b": [{"a": 2}, {"a": 3}]})"));
  assert(!has_unique_json_keys(R"({"audit_live": {"patch": 0}, "audit_live": {"patch": 1}})"));

  const std::string ts_path = secure_temp_file("gutibm_l2_io_ts_");
  const std::string lin_path = secure_temp_file("gutibm_l2_io_lineage_");
  const std::string prov_path = secure_temp_file("gutibm_l2_io_prov_");

  // Case A: total_steps (4) % summary_interval_steps (2) == 0, 2 live patches,
  // plus BloomHalted patch transition.
  {
    SimulationConfig cfg = base_cfg();
    cfg.time.bio_dt = 60.0;
    cfg.time.total_time = 240.0;  // 4 steps
    auto& l = cfg.layer2;
    l.n_patches = 4;
    l.patch_lateral_m = 60.0e-6;
    l.patch_depth_m = 60.0e-6;
    l.initial_patch_fraction = 1.0;
    l.initial_founder_cells = 6;
    l.initial_pool_cells = 300;
    l.transit_half_life_s = 60.0;
    l.reattach_prob_per_transit = 1.0;
    l.establish_prob_single = 1.0;
    l.bloom_factor = 1.2;
    l.bloom_sustain_s = 0.0;
    l.contraction_rate_per_min = 0.0;
    l.invalid_patch_fraction_stop = 1.0;
    l.summary_interval_steps = 2;
    l.audit.patch_indices = {0, 2};
    l.audit.halt_on_exceed = false;
    l.audit.lineage_file = lin_path;
    l.timeseries_file = ts_path;
    l.provenance_file = prov_path;

    MucusSegment seg;
    seg.init(cfg);
    const int rc = seg.run();
    assert(rc == 0);
    assert(seg.termination_cause() == TerminationCause::HorizonReached);
    assert(seg.termination_detail() == "reached configured horizon");
    assert(!seg.halted_patches().empty());

    // Verify ts.csv: steps {0, 2, 4} each emitted exactly once.
    {
      std::ifstream in(ts_path);
      std::string header;
      assert(std::getline(in, header));
      assert(header.find("deaths_cum,sos_lysis_deaths_cum,toxin_kill_deaths_cum") !=
             std::string::npos);
      std::vector<Int> steps;
      std::string line;
      while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        std::string step_tok;
        assert(std::getline(ss, step_tok, ','));
        steps.push_back(std::stoi(step_tok));
      }
      assert((steps == std::vector<Int>{0, 2, 4}));
    }

    // Verify lineage.csv: unique (step, patch_id, lineage_id) rows, steps {0, 2, 4},
    // and both live patches {0, 2} present.
    {
      std::ifstream in(lin_path);
      std::string header;
      assert(std::getline(in, header));
      std::set<std::tuple<Int, Int, TagID>> seen;
      std::set<Int> steps;
      std::set<Int> patches;
      std::string line;
      while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        std::string step_s;
        std::string time_s;
        std::string patch_s;
        std::string lin_s;
        assert(std::getline(ss, step_s, ','));
        assert(std::getline(ss, time_s, ','));
        assert(std::getline(ss, patch_s, ','));
        assert(std::getline(ss, lin_s, ','));
        const Int st = std::stoi(step_s);
        const Int pid = std::stoi(patch_s);
        const TagID lid = std::stoll(lin_s);
        assert(seen.emplace(st, pid, lid).second);
        steps.insert(st);
        patches.insert(pid);
      }
      assert((steps == std::set<Int>{0, 2, 4}));
      assert((patches == std::set<Int>{0, 2}));
    }

    // Verify prov.json: RFC-8259 unique keys, horizon_reached, audit_live_patches,
    // halted_patches, and split death ledger keys.
    {
      std::ifstream in(prov_path);
      std::ostringstream ss;
      ss << in.rdbuf();
      const std::string prov = ss.str();
      assert(has_unique_json_keys(prov));
      assert(prov.find("\"termination_cause\": \"horizon_reached\"") !=
             std::string::npos);
      assert(prov.find("\"incomplete_unknown\"") == std::string::npos);
      assert(prov.find("\"audit_live\":") == std::string::npos);
      assert(prov.find("\"audit_live_patches\": [{\"patch\": 0, \"live_seed\": ") !=
             std::string::npos);
      assert(prov.find("{\"patch\": 2, \"live_seed\": ") != std::string::npos);
      assert(prov.find("\"halted_patches\": [{\"patch_id\": ") !=
             std::string::npos);
      assert(prov.find("\"status\": \"bloom_halted\"") != std::string::npos);
      assert(prov.find("\"sos_lysis_deaths\": ") != std::string::npos);
      assert(prov.find("\"toxin_kill_deaths\": ") != std::string::npos);
    }
  }

  // Case B: total_steps (3) % summary_interval_steps (2) != 0, 1 live patch
  // (backward-compatible "audit_live" + "audit_live_patches"), plus SpatialHalted.
  {
    SimulationConfig cfg = base_cfg();
    cfg.time.bio_dt = 60.0;
    cfg.time.total_time = 180.0;  // 3 steps
    cfg.mucosal_retention.enabled = true;
    cfg.mucosal_retention.inward_velocity_m_per_s = 1.0e-8;
    cfg.mucosal_retention.depth_m = 30.0e-6;
    cfg.space_limited_growth.enabled = true;
    cfg.space_limited_growth.probe_radius_m = 3.0e-6;
    cfg.space_limited_growth.arrest_volume_fraction = 0.25;
    auto& l = cfg.layer2;
    l.n_patches = 2;
    l.patch_lateral_m = 40.0e-6;
    l.patch_depth_m = 30.0e-6;
    l.cell_radius_m = 10.0e-6;  // small spatial capacity (~6 cells)
    l.spatial_packing_fraction = 0.6;
    l.initial_patch_fraction = 1.0;
    l.initial_founder_cells = 4;
    l.initial_pool_cells = 80;
    l.transit_half_life_s = 60.0;
    l.reattach_prob_per_transit = 1.0;
    l.establish_prob_single = 1.0;
    l.bloom_factor = 100.0;
    l.contraction_rate_per_min = 0.0;
    l.invalid_patch_fraction_stop = 1.0;
    l.summary_interval_steps = 2;
    l.audit.patch_indices = {1};
    l.audit.halt_on_exceed = false;
    l.audit.lineage_file = lin_path;
    l.timeseries_file = ts_path;
    l.provenance_file = prov_path;

    MucusSegment seg;
    seg.init(cfg);
    const int rc = seg.run();
    assert(rc == 0);
    assert(seg.termination_cause() == TerminationCause::HorizonReached);

    std::ifstream in(ts_path);
    std::string header;
    assert(std::getline(in, header));
    std::vector<Int> steps;
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      std::istringstream ss(line);
      std::string step_tok;
      assert(std::getline(ss, step_tok, ','));
      steps.push_back(std::stoi(step_tok));
    }
    assert((steps == std::vector<Int>{0, 2, 3}));

    std::ifstream pin(prov_path);
    std::ostringstream pss;
    pss << pin.rdbuf();
    const std::string prov = pss.str();
    assert(has_unique_json_keys(prov));
    assert(prov.find("\"audit_live\": {\"patch\": 1,") != std::string::npos);
    assert(prov.find("\"audit_live_patches\": [{\"patch\": 1,") !=
           std::string::npos);
    assert(prov.find("\"mucosal_retention\": {\"enabled\": true") !=
           std::string::npos);
    assert(prov.find("\"inward_velocity_m_per_s\": 1e-08") !=
           std::string::npos);
    assert(prov.find("\"space_limited_growth\": {\"enabled\": true") !=
           std::string::npos);
    assert(prov.find("\"arrest_volume_fraction\": 0.25") !=
           std::string::npos);
    assert(prov.find("\"status\": \"spatial_halted\"") != std::string::npos);
  }

  std::remove(ts_path.c_str());
  std::remove(lin_path.c_str());
  std::remove(prov_path.c_str());
  std::cout << "layer2_io_dedup_horizon_and_provenance: passed\n";
}

// ── Issue #465: single-slot patch_indices: [k] vs patch_index: k parity ──
void test_single_slot_patch_indices_bitwise_parity() {
  // Config validation rejects simultaneous specification, duplicates, and OOB.
  {
    SimulationConfig bad = live_cfg_for_test();
    bad.layer2.n_patches = 4;
    bad.layer2.audit.patch_index = 0;
    bad.layer2.audit.patch_indices = {1};
    bool rejected = false;
    try {
      MucusSegment seg;
      seg.init(bad);
    } catch (const ConfigError&) {
      rejected = true;
    }
    assert(rejected);
  }
  {
    SimulationConfig bad = live_cfg_for_test();
    bad.layer2.n_patches = 4;
    bad.layer2.audit.patch_index = -1;
    bad.layer2.audit.patch_indices = {2, 2};
    bool rejected = false;
    try {
      MucusSegment seg;
      seg.init(bad);
    } catch (const ConfigError&) {
      rejected = true;
    }
    assert(rejected);
  }
  {
    SimulationConfig bad = live_cfg_for_test();
    bad.layer2.n_patches = 4;
    bad.layer2.audit.patch_index = -1;
    bad.layer2.audit.patch_indices = {0, 4};
    bool rejected = false;
    try {
      MucusSegment seg;
      seg.init(bad);
    } catch (const ConfigError&) {
      rejected = true;
    }
    assert(rejected);
  }

  for (const Int k : {0, 2}) {
    SimulationConfig cfg_scalar = live_cfg_for_test();
    cfg_scalar.layer2.n_patches = 4;
    cfg_scalar.layer2.initial_founder_cells = 12;
    cfg_scalar.layer2.initial_pool_cells = 15;
    cfg_scalar.layer2.contraction_rate_per_min = 20.0;
    cfg_scalar.layer2.reattach_prob_per_transit = 0.8;
    cfg_scalar.layer2.establish_prob_single = 0.8;
    cfg_scalar.fixes.bacteriocin.sos_basal_rate = 0.01;
    cfg_scalar.layer2.audit.patch_index = k;
    cfg_scalar.layer2.audit.patch_indices.clear();

    SimulationConfig cfg_vec = cfg_scalar;
    cfg_vec.layer2.audit.patch_index = -1;
    cfg_vec.layer2.audit.patch_indices = {k};

    MucusSegment seg_scalar;
    seg_scalar.init(cfg_scalar);
    MucusSegment seg_vec;
    seg_vec.init(cfg_vec);
    assert(seg_scalar.fingerprint() == seg_vec.fingerprint());

    for (int step = 0; step < 15; ++step) {
      seg_scalar.step(cfg_scalar.time.bio_dt);
      seg_vec.step(cfg_vec.time.bio_dt);
      assert(seg_scalar.fingerprint() == seg_vec.fingerprint());
      assert(seg_scalar.ledger().births == seg_vec.ledger().births);
      assert(seg_scalar.ledger().reseeds == seg_vec.ledger().reseeds);
      assert(seg_scalar.ledger().biological_deaths ==
             seg_vec.ledger().biological_deaths);
      assert(seg_scalar.ledger().sos_lysis_deaths ==
             seg_vec.ledger().sos_lysis_deaths);
      assert(seg_scalar.ledger().toxin_kill_deaths ==
             seg_vec.ledger().toxin_kill_deaths);
    }

    std::vector<Agent> cells_s;
    std::vector<Agent> cells_v;
    seg_scalar.for_each_colonist(
        [&cells_s](const Agent& a) { cells_s.push_back(a); });
    seg_vec.for_each_colonist(
        [&cells_v](const Agent& a) { cells_v.push_back(a); });
    assert(cells_s.size() == cells_v.size());
    for (size_t i = 0; i < cells_s.size(); ++i) {
      assert(cells_s[i].identity.tag == cells_v[i].identity.tag);
      assert(cells_s[i].genome.lineage_id == cells_v[i].genome.lineage_id);
      assert(cells_s[i].x == cells_v[i].x);
    }
  }
  std::cout << "single_slot_patch_indices_bitwise_parity: passed\n";
}

// ── Issue #465: live try_deposit onto Active vs Halted live patches ──────
void test_live_try_deposit_active_vs_halted() {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.layer2.n_patches = 1;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 30.0e-6;
  cfg.domain.grid_dx = 2.0e-6;
  cfg.layer2.initial_founder_cells = 1;
  cfg.layer2.audit.patch_index = -1;
  cfg.layer2.audit.patch_indices = {0};

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.patches()[0].live);
  assert(seg.patches()[0].status == PatchStatus::Active);

  // Upper-boundary arrival (z >= D = 30 um) lands at outermost grid cell
  // center z = L_z - 0.5 * dz = 29 um.
  const TagID deposit_tag = (static_cast<TagID>(0xFF) << 48) | 1;
  Agent boundary_cell =
      Agent::create_default(deposit_tag, 1, Vec3{7.0e-6, 11.0e-6, 30.0e-6},
                            5.0e-4);
  boundary_cell.genome.lineage_id = deposit_tag;
  assert(seg.try_deposit(std::move(boundary_cell), 101));
  assert(seg.ledger().external_arrivals == 1);
  assert(seg.ledger_closed());

  bool found_boundary = false;
  seg.for_each_colonist([&found_boundary, deposit_tag](const Agent& a) {
    if (a.identity.tag == deposit_tag) {
      found_boundary = true;
      assert(std::abs(a.x[0] - 7.0e-6) < 1e-18);
      assert(std::abs(a.x[1] - 11.0e-6) < 1e-18);
      assert(std::abs(a.x[2] - 29.0e-6) < 1e-18);
    }
  });
  assert(found_boundary);

  // Out-of-bounds lateral coordinate is rejected without incrementing ledger.
  Agent bad_cell =
      Agent::create_default(deposit_tag + 1, 1,
                            Vec3{-1.0e-6, 11.0e-6, 15.0e-6}, 5.0e-4);
  assert(!seg.try_deposit(std::move(bad_cell), 102));
  assert(seg.ledger().external_arrivals == 1);
  assert(seg.ledger_closed());

  // Transition patch 0 to BloomHalted and verify try_deposit rejects it.
  SimulationConfig halt_cfg = cfg;
  halt_cfg.layer2.bloom_factor = 0.4;
  halt_cfg.layer2.bloom_sustain_s = 0.0;
  halt_cfg.layer2.invalid_patch_fraction_stop = 1.0;
  MucusSegment halted_seg;
  halted_seg.init(halt_cfg);
  halted_seg.step(halt_cfg.time.bio_dt);
  assert(halted_seg.patches()[0].status == PatchStatus::BloomHalted);
  Agent halted_attempt =
      Agent::create_default(deposit_tag + 2, 1,
                            Vec3{7.0e-6, 11.0e-6, 30.0e-6}, 5.0e-4);
  assert(!halted_seg.try_deposit(std::move(halted_attempt), 103));
  assert(halted_seg.ledger().external_arrivals == 0);
  assert(halted_seg.ledger_closed());
  std::cout << "live_try_deposit_active_vs_halted: passed\n";
}

// ── Issue #465: multi-slot (2, 3, and 10 all-live) C/S/R reseeding & split deaths ─
void run_multi_slot_csr_case(Int n_patches,
                             const std::vector<Int>& live_indices,
                             int n_steps) {
  SimulationConfig cfg = base_cfg();
  cfg.seed = 20261121;
  cfg.b12_initial_conc = 1.0e-5;  // unshielded BtuB so colicin E kills fire
  for (auto& chem : cfg.chemicals) {
    if (chem.name == "b12") {
      chem.initial_conc = 1.0e-5;
      chem.boundary_conc = 1.0e-5;
    }
  }
  cfg.fixes.bacteriocin.sos_basal_rate = 0.005;
  cfg.fixes.bacteriocin.burst_release_tau = 60.0;
  cfg.fixes.receptor.kill_rate_colicin = 0.1;

  cfg.initial_strains.clear();
  // Strain 1: Producer (C) carrying ColE2
  SimulationConfig::InitialStrain c_strain;
  c_strain.type = 1;
  c_strain.count = 35;
  c_strain.mu_max = 8.0e-4;
  c_strain.plasmids = {"ColE2"};
  // Strain 2: Sensitive (S)
  SimulationConfig::InitialStrain s_strain;
  s_strain.type = 2;
  s_strain.count = 35;
  s_strain.mu_max = 8.0e-4;
  // Strain 3 is the resistant founder with BtuB expression set to zero.
  SimulationConfig::InitialStrain r_strain;
  r_strain.type = 3;
  r_strain.count = 30;
  r_strain.mu_max = 7.5e-4;
  test::declare_resistant_founder(r_strain);
  cfg.initial_strains = {c_strain, s_strain, r_strain};

  auto& l = cfg.layer2;
  l.enabled = true;
  l.n_patches = n_patches;
  l.patch_lateral_m = 40.0e-6;
  l.patch_depth_m = 30.0e-6;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 20;
  l.initial_pool_cells = 0;
  l.contraction_rate_per_min = 30.0;
  l.agent_loss_fraction = 0.25;
  l.crypt.disruption_prob = 0.6;
  l.exposed_proximal.disruption_prob = 0.6;
  l.exposed_distal.disruption_prob = 0.6;
  l.transit_half_life_s = 120.0;
  l.reattach_prob_per_transit = 1.0;
  l.establish_prob_single = 1.0;
  l.establish_ratio = 10.0;
  l.bloom_factor = 100.0;
  l.invalid_patch_fraction_stop = 1.0;
  l.audit.patch_index = -1;
  l.audit.patch_indices = live_indices;
  l.audit.halt_on_exceed = false;

  MucusSegment seg;
  seg.init(cfg);

  for (const Int idx : live_indices) {
    assert(seg.patches()[static_cast<size_t>(idx)].live);
  }

  Int max_cross_patch_colonists = 0;
  for (int step = 0; step < n_steps; ++step) {
    seg.step(cfg.time.bio_dt);
    assert(seg.termination_cause() == TerminationCause::IncompleteUnknown);
    assert(seg.ledger_closed());

    const SegmentLedger& L = seg.ledger();
    assert(L.biological_deaths == L.sos_lysis_deaths + L.toxin_kill_deaths);

    Int alive_patch = 0;
    seg.for_each_colonist(
        [&alive_patch](const Agent&) { ++alive_patch; });
    Int alive_pool = 0;
    for (const auto& pkt : seg.pool()) {
      alive_pool += static_cast<Int>(pkt.cells.size());
    }
    // Exact closed cell conservation identity across patches + pool:
    assert(L.initial_cells + L.births + L.external_arrivals ==
           alive_patch + alive_pool + L.distal_losses + L.biological_deaths);
    // Pool balance identity: departures from patches feed pool, reseeds and
    // distal exits drain pool:
    assert(L.washout_departures + L.contraction_departures +
               L.edge_departures ==
           alive_pool + L.reseeds + L.distal_losses);

    std::vector<Int> counts_per_patch;
    counts_per_patch.reserve(seg.patches().size());
    for (const auto& p : seg.patches()) {
      counts_per_patch.push_back(seg.patch_count(p));
    }
    Int cur_patch = 0;
    Int idx_in_patch = 0;
    Int step_cross_patch = 0;
    seg.for_each_colonist(
        [&counts_per_patch, &cur_patch, &idx_in_patch, &step_cross_patch,
         n_patches](const Agent& a) {
      while (cur_patch < static_cast<Int>(counts_per_patch.size()) &&
             idx_in_patch >= counts_per_patch[static_cast<size_t>(cur_patch)]) {
        ++cur_patch;
        idx_in_patch = 0;
      }
      assert(cur_patch < n_patches);
      const auto origin_patch =
          static_cast<Int>((a.genome.lineage_id >> 32) - 1);
      assert(origin_patch >= 0 && origin_patch < n_patches);
      if (origin_patch != cur_patch) {
        ++step_cross_patch;
      }
      ++idx_in_patch;
    });
    max_cross_patch_colonists =
        std::max(max_cross_patch_colonists, step_cross_patch);
  }

  const SegmentLedger& L = seg.ledger();
  assert(L.reseeds > 0);
  assert(L.sos_lysis_deaths > 0);
  assert(L.toxin_kill_deaths > 0);
  assert(L.biological_deaths == L.sos_lysis_deaths + L.toxin_kill_deaths);
  assert(max_cross_patch_colonists > 0);
  std::cout << "multi_slot_csr(n_patches=" << n_patches
            << ", live=" << live_indices.size()
            << "): reseeds=" << L.reseeds
            << " max_cross_patch=" << max_cross_patch_colonists
            << " sos_lysis=" << L.sos_lysis_deaths
            << " toxin_kills=" << L.toxin_kill_deaths
            << " total_deaths=" << L.biological_deaths << '\n';
}

void test_multi_slot_csr_interpatch_reseed_and_split_deaths() {
  run_multi_slot_csr_case(2, {0, 1}, 12);
  run_multi_slot_csr_case(3, {0, 1, 2}, 12);
  run_multi_slot_csr_case(10, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, 8);
}

// ── Issue #466 (GAP-03): live_config_for crypt flow, oxygen/ROS inheritance,
//    and anti-double-counting contraction shelter control ──────────────────
void test_live_physics_crypt_and_oxygen_modes() {
  // 1. Default ladder_compat preserves legacy live_config_for overrides.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.n_patches = 3;
    cfg.layer2.crypt.fraction = 1.0;
    cfg.layer2.exposed_proximal.fraction = 0.0;
    cfg.layer2.exposed_distal.fraction = 0.0;
    cfg.chem_env.oxygen.enabled = true;
    cfg.chem_env.oxygen.k_ROS = 1.0e-3;
    cfg.chem_env.oxygen.k_ROS_respiratory = 2.0e-3;
    cfg.chem_env.oxygen.k_ROS_funded = 3.0e-3;
    cfg.advection.crypts_enabled = true;

    MucusSegment seg;
    seg.init(cfg);
    assert(seg.patches()[0].type == PatchType::Crypt);
    const SimulationConfig live = seg.live_config_for(seg.patches()[0]);
    assert(!live.advection.crypts_enabled);
    assert(!live.chem_env.oxygen.enabled);
    assert(live.chem_env.oxygen.k_ROS == 0.0);
    assert(live.chem_env.oxygen.k_ROS_respiratory == 0.0);
    assert(live.chem_env.oxygen.k_ROS_funded == 0.0);
  }

  // 2. Selective per-PatchType crypt flow + oxygen/ROS inheritance.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.n_patches = 6;
    cfg.layer2.live_crypt_flow_for_crypt_patches = true;
    cfg.layer2.live_inherit_oxygen = true;
    cfg.chem_env.oxygen.enabled = true;
    cfg.chem_env.oxygen.k_ROS = 1.5e-3;
    cfg.chem_env.oxygen.k_ROS_respiratory = 2.5e-3;
    cfg.chem_env.oxygen.k_ROS_funded = 0.0;

    MucusSegment seg;
    seg.init(cfg);

    Patch crypt_patch;
    crypt_patch.id = 0;
    crypt_patch.type = PatchType::Crypt;
    Patch prox_patch;
    prox_patch.id = 1;
    prox_patch.type = PatchType::ExposedProximal;
    Patch dist_patch;
    dist_patch.id = 2;
    dist_patch.type = PatchType::ExposedDistal;

    const SimulationConfig lc = seg.live_config_for(crypt_patch);
    const SimulationConfig lp = seg.live_config_for(prox_patch);
    const SimulationConfig ld = seg.live_config_for(dist_patch);
    assert(lc.advection.crypts_enabled);
    assert(!lp.advection.crypts_enabled);
    assert(!ld.advection.crypts_enabled);
    for (const SimulationConfig* live_ptr : {&lc, &lp, &ld}) {
      assert(live_ptr->chem_env.oxygen.enabled);
      assert(std::abs(live_ptr->chem_env.oxygen.k_ROS - 1.5e-3) < 1e-15);
      assert(std::abs(live_ptr->chem_env.oxygen.k_ROS_respiratory - 2.5e-3) <
             1e-15);
    }

    // Preset live_physics_mode = "inherit" turns both on without explicit flags.
    SimulationConfig inherit_cfg = cfg;
    inherit_cfg.layer2.live_physics_mode = "inherit";
    inherit_cfg.layer2.live_crypt_flow_for_crypt_patches = false;
    inherit_cfg.layer2.live_inherit_oxygen = false;
    MucusSegment inherit_seg;
    inherit_seg.init(inherit_cfg);
    const SimulationConfig inc = inherit_seg.live_config_for(crypt_patch);
    const SimulationConfig inp = inherit_seg.live_config_for(prox_patch);
    assert(inc.advection.crypts_enabled);
    assert(!inp.advection.crypts_enabled);
    assert(inc.chem_env.oxygen.enabled);
  }

  // 3. Anti-double-counting shelter scale graded sweep + paired washout &
  //    contraction comparison + prov.json provenance check.
  {
    Layer2Config l2;
    l2.crypt.disruption_prob = 0.10;
    l2.exposed_proximal.disruption_prob = 0.50;
    l2.live_crypt_flow_for_crypt_patches = true;

    const std::vector scales = {0.0, 0.5, 1.0};
    std::vector<Real> eff_probs;
    for (const Real s : scales) {
      l2.live_crypt_contraction_shelter_scale = s;
      eff_probs.push_back(l2.effective_live_crypt_disruption_prob());
    }
    assert(std::abs(eff_probs[0] - 0.50) < 1e-12);
    assert(std::abs(eff_probs[1] - 0.30) < 1e-12);
    assert(std::abs(eff_probs[2] - 0.10) < 1e-12);
    l2.live_crypt_contraction_shelter_scale = 0.0;
    assert(!l2.live_crypt_double_counting_risk());
    l2.live_crypt_contraction_shelter_scale = 1.0;
    assert(l2.live_crypt_double_counting_risk());
  }

  // Paired live Crypt washout and contraction comparison across the
  // legacy ladder, the anti-double-counting shelter scale, and the
  // double-counted Layer-1 plus Layer-2 shelter scale.
  const std::string prov_safe = secure_temp_file("gutibm_l2_phys_safe_");
  const std::string prov_risk = secure_temp_file("gutibm_l2_phys_risk_");
  const SegmentLedger led_legacy = run_crypt_arm(false, 0.0, "");
  const SegmentLedger led_safe = run_crypt_arm(true, 0.0, prov_safe);
  const SegmentLedger led_double = run_crypt_arm(true, 1.0, prov_risk);

  // Layer-1 crypt flow shelters cells near the epithelium from radial washout.
  assert(led_safe.washout_departures <= led_legacy.washout_departures);
  // Suppressing Layer-2 crypt contraction shelter (scale=0.0, p_disrupt=0.90)
  // yields strictly more contraction departures than double-counting (scale=1.0,
  // p_disrupt=0.10).
  // Crypt-aware harvest: on a live Crypt patch with Layer-1 crypt flow,
  // residence in the crypt zone — not the Layer-2 shelter scale —
  // decides whether a cell is swept by contraction, so BOTH crypt-flow
  // arms keep nearly every founder (the scale now grades only the cells
  // outside the crypt zone). Direction is covered by the graded
  // crypt-depth sweep in test_crypt_aware_contraction_harvest().
  const Int founders = 30;
  assert(led_safe.contraction_departures < founders / 4);
  assert(led_double.contraction_departures < founders / 4);

  // Verify prov.json records live_physics and double_counting_risk accurately.
  {
    std::ifstream in(prov_safe);
    std::ostringstream ss;
    ss << in.rdbuf();
    const std::string prov = ss.str();
    assert(has_unique_json_keys(prov));
    assert(prov.find("\"live_physics\":") != std::string::npos);
    assert(prov.find("\"crypt_flow_for_crypt_patches\": true") !=
           std::string::npos);
    assert(prov.find("\"inherit_oxygen\": true") != std::string::npos);
    assert(prov.find("\"double_counting_risk\": false") != std::string::npos);
  }
  {
    std::ifstream in(prov_risk);
    std::ostringstream ss;
    ss << in.rdbuf();
    const std::string prov = ss.str();
    assert(has_unique_json_keys(prov));
    assert(prov.find("\"double_counting_risk\": true") != std::string::npos);
  }
  std::remove(prov_safe.c_str());
  std::remove(prov_risk.c_str());
  std::cout << "live_physics_crypt_and_oxygen_modes: legacy_wash="
            << led_legacy.washout_departures
            << " safe_wash=" << led_safe.washout_departures
            << " safe_contract=" << led_safe.contraction_departures
            << " double_contract=" << led_double.contraction_departures
            << " passed\n";
}

// ── Issue #469 (GAP-07): live-slot delivery alignment & PatchTable
//    trajectory comparability (K ~ 57 vs runaway BloomHalted) ──────────────
void test_live_delivery_alignment_and_patch_table_comparability() {
  // Config-level verification for ladder_compat vs ladder_delivery / explicit bool.
  {
    const SimulationConfig cfg_none = make_comparability_cfg(false);
    MucusSegment seg_none;
    seg_none.init(cfg_none);
    const SimulationConfig lc_none = seg_none.live_config_for(seg_none.patches()[0]);
    assert(lc_none.fixes.metabolism.uptake_limit == "none");
    assert(lc_none.fixes.metabolism.uptake_limit_mode == UptakeLimitMode::None);

    const SimulationConfig cfg_del = make_comparability_cfg(true);
    MucusSegment seg_del;
    seg_del.init(cfg_del);
    const SimulationConfig lc_del = seg_del.live_config_for(seg_del.patches()[0]);
    assert(lc_del.fixes.metabolism.uptake_limit == "delivery");
    assert(lc_del.fixes.metabolism.uptake_limit_mode == UptakeLimitMode::Delivery);
    assert(std::abs(lc_del.fixes.metabolism.delivery_far_field_radius - 1.0e-5) <
           1e-15);
    assert(std::abs(lc_del.domain.grid_dx - 4.0e-6) < 1e-15);
    bool carbon_delivery = false;
    for (const auto& c : lc_del.chemicals) {
      if (c.name == "carbon") carbon_delivery = c.delivery_enabled;
    }
    assert(carbon_delivery);

    SimulationConfig cfg_flag = make_comparability_cfg(false);
    cfg_flag.layer2.live_align_patch_table_delivery = true;
    MucusSegment seg_flag;
    seg_flag.init(cfg_flag);
    const SimulationConfig lc_flag = seg_flag.live_config_for(seg_flag.patches()[0]);
    assert(lc_flag.fixes.metabolism.uptake_limit == "delivery");
    assert(std::abs(lc_flag.domain.grid_dx - 4.0e-6) < 1e-15);
  }

  // Part A: Live-vs-shadow PatchTable comparability over 12.5 h.
  //   - Incubator mismatch arm (damped advection, no contraction,
  //     uptake_limit="none" — matching GAP-07 placement config): runs away
  //     past 10x founders (300) and trips BloomHalted.
  //   - Ladder-matched arm (shipped advection, default Layer-2 crypt
  //     contraction, ladder_delivery): stays Active, persists (n_ladder > 0),
  //     and tracks near PatchTable shadow K = 57.4.
  SimulationConfig cfg_runaway = make_comparability_cfg(false);
  cfg_runaway.domain.grid_dx = 4.0e-6;
  cfg_runaway.advection.radial_turnover = 1.0e9;
  cfg_runaway.advection.distal_transit_time = 1.0e9;
  cfg_runaway.time.total_time = 12.5 * 3600.0;

  SimulationConfig cfg_ladder = make_comparability_cfg(true);
  cfg_ladder.layer2.contraction_rate_per_min = 0.5;
  cfg_ladder.layer2.crypt.disruption_prob = 0.05;
  cfg_ladder.layer2.agent_loss_fraction = 0.22;
  cfg_ladder.time.total_time = 12.5 * 3600.0;

  MucusSegment seg_runaway;
  seg_runaway.init(cfg_runaway);
  assert(seg_runaway.run() == 0);
  assert(seg_runaway.ledger_closed());

  MucusSegment seg_ladder;
  seg_ladder.init(cfg_ladder);
  assert(seg_ladder.run() == 0);
  assert(seg_ladder.ledger_closed());

  const Int n_runaway = seg_runaway.patch_count(seg_runaway.patches()[0]);
  const Int n_ladder = seg_ladder.patch_count(seg_ladder.patches()[0]);
  assert(seg_runaway.patches()[0].status == PatchStatus::BloomHalted);
  assert(n_runaway > 300);
  assert(seg_ladder.patches()[0].status == PatchStatus::Active);
  assert(!seg_ladder.audit_records().empty());
  const Int live_6h = seg_ladder.audit_records().front().n_live;
  const Int shadow_6h = seg_ladder.audit_records().front().n_shadow;
  assert(shadow_6h > 0 && shadow_6h <= 100);
  assert(live_6h > 0 && live_6h < n_runaway);
  assert(n_ladder > 0 && n_ladder < n_runaway);

  // Part B: Pure uptake-regime contrast (none vs ladder_delivery) at matched
  // damped advection, 4 um grid, and high carbon demand where delivery caps
  // flux (literature wet-mass carbon demand scale).
  SimulationConfig cfg_high_none = make_comparability_cfg(false);
  cfg_high_none.domain.grid_dx = 4.0e-6;
  cfg_high_none.advection.radial_turnover = 1.0e9;
  cfg_high_none.advection.distal_transit_time = 1.0e9;
  cfg_high_none.fixes.metabolism.yield_carbon = 20.0;  // mol C / kg wet mass
  for (auto& c : cfg_high_none.chemicals) {
    if (c.name == "carbon") c.z_gradient_enabled = false;
  }
  cfg_high_none.time.total_time = 4.0 * 3600.0;

  SimulationConfig cfg_high_del = cfg_high_none;
  cfg_high_del.layer2.live_physics_mode = "ladder_delivery";

  MucusSegment seg_high_none;
  seg_high_none.init(cfg_high_none);
  assert(seg_high_none.run() == 0);
  assert(seg_high_none.ledger_closed());

  MucusSegment seg_high_del;
  seg_high_del.init(cfg_high_del);
  assert(seg_high_del.run() == 0);
  assert(seg_high_del.ledger_closed());

  const Int n_high_none = seg_high_none.patch_count(seg_high_none.patches()[0]);
  const Int n_high_del = seg_high_del.patch_count(seg_high_del.patches()[0]);
  assert(n_high_del < n_high_none);

  std::cout << "live_delivery_alignment_and_patch_table_comparability: "
            << "runaway_N=" << n_runaway
            << " (" << patch_status_name(seg_runaway.patches()[0].status) << ")"
            << " ladder_N=" << n_ladder
            << " (" << patch_status_name(seg_ladder.patches()[0].status) << ")"
            << " shadow_6h=" << shadow_6h
            << " high_demand(none=" << n_high_none
            << ", delivery=" << n_high_del << ") passed\n";
}

// ── Issue #474 (GAP-09): optional Layer-2 perturbation pulse schedule ───────
void test_scheduled_perturbation_pulses() {
  // 1. Graded sensitivity sweep over washout_fraction in {0.0, 0.5, 0.9}.
  {
    const std::vector fracs = {0.0, 0.5, 0.9};
    std::vector<Int> washed_counts;
    std::vector<Int> post_stocks;
    for (const Real f : fracs) {
      SimulationConfig cfg = base_cfg();
      cfg.layer2.n_patches = 24;
      cfg.layer2.initial_patch_fraction = 1.0;
      cfg.layer2.initial_founder_cells = 40;
      cfg.layer2.contraction_rate_per_min = 0.0;
      cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
      cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
      cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
      Layer2Pulse pulse;
      pulse.time_s = 120.0;
      pulse.washout_fraction = f;
      cfg.layer2.pulses = {pulse};

      MucusSegment seg;
      seg.init(cfg);
      assert(run_steps(seg, cfg.time.bio_dt, 5));
      assert(seg.ledger_closed());
      assert(seg.pulse_events().size() == 1);
      washed_counts.push_back(seg.ledger().pulse_washout);
      post_stocks.push_back(seg.observables().patch_cells);
    }
    assert(washed_counts[0] == 0);
    assert(washed_counts[0] < washed_counts[1]);
    assert(washed_counts[1] < washed_counts[2]);
    assert(post_stocks[0] > post_stocks[1]);
    assert(post_stocks[1] > post_stocks[2]);
    assert(washed_counts[2] > washed_counts[1] + 100);
  }

  // 2. PatchType targeting (crypt refugia spared) + combined washout & mortality
  //    + G3 patch-order permutation invariance + prov.json / ts.csv output.
  {
    const std::string ts_path = secure_temp_file("gutibm_l2_pulse_ts_");
    const std::string prov_path = secure_temp_file("gutibm_l2_pulse_prov_");

    SimulationConfig cfg = base_cfg();
    cfg.time.bio_dt = 60.0;
    cfg.time.total_time = 600.0;  // 10 steps
    cfg.layer2.n_patches = 30;
    cfg.layer2.initial_patch_fraction = 1.0;
    cfg.layer2.initial_founder_cells = 30;
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.crypt = {0.34, 0.0, 0.0, 2.0};
    cfg.layer2.exposed_proximal = {0.33, 0.0, 0.0, 1.0};
    cfg.layer2.exposed_distal = {0.33, 0.0, 0.0, 0.5};
    cfg.layer2.summary_interval_steps = 5;
    cfg.layer2.timeseries_file = ts_path;
    cfg.layer2.provenance_file = prov_path;

    Layer2Pulse exposed_pulse;
    exposed_pulse.time_s = 180.0;
    exposed_pulse.washout_fraction = 0.5;
    exposed_pulse.mortality_fraction = 0.3;
    exposed_pulse.patch_types = {PatchType::ExposedProximal,
                                 PatchType::ExposedDistal};
    cfg.layer2.pulses = {exposed_pulse};

    MucusSegment seg_a;
    seg_a.init(cfg);
    // Count crypt cells before pulse fires (step 2 = t=120s).
    assert(run_steps(seg_a, cfg.time.bio_dt, 2));
    Int crypt_before = 0;
    Int exposed_before = 0;
    for (const auto& p : seg_a.patches()) {
      if (p.type == PatchType::Crypt) {
        crypt_before += seg_a.patch_count(p);
      } else {
        exposed_before += seg_a.patch_count(p);
      }
    }
    assert(crypt_before > 0 && exposed_before > 0);
    // Step 3 reaches t = 180 s -> pulse fires.
    seg_a.step(cfg.time.bio_dt);
    assert(seg_a.ledger_closed());
    assert(seg_a.pulse_events().size() == 1);
    assert(seg_a.ledger().pulse_washout > 0);
    assert(seg_a.ledger().pulse_deaths > 0);

    Int crypt_after = 0;
    Int exposed_after = 0;
    for (const auto& p : seg_a.patches()) {
      if (p.type == PatchType::Crypt) {
        crypt_after += seg_a.patch_count(p);
      } else {
        exposed_after += seg_a.patch_count(p);
      }
    }
    // Crypt refugia were excluded by patch_types, so they only grew/stayed intact,
    // while exposed patches dropped sharply (~80% removed).
    assert(crypt_after >= crypt_before);
    assert(exposed_after < exposed_before / 2);

    // G3 invariance under reversed patch iteration order (run full horizon).
    MucusSegment seg_ref;
    seg_ref.init(cfg);
    assert(seg_ref.run() == 0);
    assert(seg_ref.ledger_closed());

    SimulationConfig cfg_rev = cfg;
    cfg_rev.layer2.timeseries_file.clear();
    cfg_rev.layer2.provenance_file.clear();
    MucusSegment seg_rev;
    seg_rev.init(cfg_rev);
    std::vector<Int> rev(static_cast<size_t>(cfg.layer2.n_patches));
    std::iota(rev.begin(), rev.end(), 0);
    std::ranges::reverse(rev);
    seg_rev.permute_patch_order_for_testing(rev);
    assert(seg_rev.run() == 0);
    assert(seg_ref.fingerprint() == seg_rev.fingerprint());

    // Verify prov.json and ts.csv include pulse accounting.
    {
      std::ifstream in(prov_path);
      std::ostringstream ss;
      ss << in.rdbuf();
      const std::string prov = ss.str();
      assert(has_unique_json_keys(prov));
      assert(prov.find("\"pulse_washout\": ") != std::string::npos);
      assert(prov.find("\"pulse_deaths\": ") != std::string::npos);
      assert(prov.find("\"pulses\": [{\"time_s\": 180") != std::string::npos);
      assert(prov.find("\"pulse_events\": [{\"pulse_index\": 0") !=
             std::string::npos);
    }
    {
      std::ifstream in(ts_path);
      std::string header;
      assert(std::getline(in, header));
      assert(header.find("pulse_washout_cum,pulse_deaths_cum") !=
             std::string::npos);
    }
    std::remove(ts_path.c_str());
    std::remove(prov_path.c_str());
  }

  // 3. Live-patch perturbation pulse: removes live agents cleanly without
  //    corrupting biological_deaths split, and preserves strict ledger closure.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.n_patches = 2;
    cfg.layer2.initial_founder_cells = 30;
    cfg.layer2.contraction_rate_per_min = 0.0;
    cfg.layer2.audit.patch_index = 0;
    cfg.layer2.audit.halt_on_exceed = false;
    Layer2Pulse pulse;
    pulse.time_s = 120.0;
    pulse.washout_fraction = 0.5;
    pulse.mortality_fraction = 0.2;
    cfg.layer2.pulses = {pulse};

    MucusSegment seg;
    seg.init(cfg);
    assert(run_steps(seg, cfg.time.bio_dt, 4));
    assert(seg.ledger_closed());
    assert(seg.pulse_events().size() == 1);
    assert(seg.ledger().pulse_washout > 0);
    assert(seg.ledger().pulse_deaths > 0);
    assert(seg.ledger().biological_deaths ==
           seg.ledger().sos_lysis_deaths + seg.ledger().toxin_kill_deaths);
  }

  // 4. HDF5 checkpoint round-trip across a two-pulse schedule (pulse 0 fires
  //    before checkpoint; pulse 1 fires after restore; pulse 0 must NOT refire).
#ifdef GUTIBM_HDF5
  {
    const std::string path =
        resolve_test_h5_path("GUTIBM_LAYER2_PULSE_CKPT_H5", "layer2_pulses");
    SimulationConfig cfg = base_cfg();
    cfg.layer2.n_patches = 20;
    cfg.layer2.initial_patch_fraction = 1.0;
    cfg.layer2.initial_founder_cells = 30;
    Layer2Pulse p0;
    p0.time_s = 120.0;
    p0.washout_fraction = 0.4;
    Layer2Pulse p1;
    p1.time_s = 360.0;
    p1.washout_fraction = 0.3;
    p1.mortality_fraction = 0.2;
    cfg.layer2.pulses = {p0, p1};

    MucusSegment seg_a;
    seg_a.init(cfg);
    assert(run_steps(seg_a, cfg.time.bio_dt, 4));  // t=240s: p0 fired, p1 pending
    assert(seg_a.ledger().pulse_washout > 0);
    assert(seg_a.ledger().pulse_deaths == 0);
    seg_a.write_checkpoint(path);

    MucusSegment seg_b;
    seg_b.init_from_checkpoint(cfg, path);
    assert(run_steps(seg_b, cfg.time.bio_dt, 4));  // t=480s: p1 fires once
    assert(seg_b.ledger_closed());

    MucusSegment seg_ref;
    seg_ref.init(cfg);
    assert(run_steps(seg_ref, cfg.time.bio_dt, 8));
    assert(seg_b.fingerprint() == seg_ref.fingerprint());
    assert(seg_b.ledger().pulse_washout == seg_ref.ledger().pulse_washout);
    assert(seg_b.ledger().pulse_deaths == seg_ref.ledger().pulse_deaths);
    assert(seg_b.ledger().pulse_deaths > 0);
  }
#endif
  std::cout << "scheduled_perturbation_pulses: passed\n";
}


// ── Post-merge hardening: funded O2/ROS reset when !inherit_oxygen,
//    chemistry_stride={1,1,1} under live delivery, stale in_crypt cleared on
//    surface reattachment, and pulse_events checkpoint persistence ───────────
void test_live_oxygen_funded_reset_crypt_flag_and_stride() {
  // 1. Parent config with funded O2 respiration + funded ROS + coarse
  //    chemistry_stride={2,2,2} must initialize ladder_delivery cleanly
  //    (!inherit_oxygen resets drivers to ambient; delivery resets stride={1,1,1}).
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.domain.chemistry_stride = {2, 2, 2};
    cfg.chem_env.oxygen.enabled = true;
    cfg.chem_env.oxygen.delivery_uptake_enabled = true;
    cfg.chem_env.oxygen.respiration_driver = "funded";
    cfg.chem_env.oxygen.respiration_driver_mode = RespirationDriver::Funded;
    cfg.chem_env.oxygen.ros_driver = "funded";
    cfg.chem_env.oxygen.ros_driver_mode = RosDriver::Funded;
    cfg.chem_env.oxygen.k_ROS_funded = 1.0e12;
    cfg.fixes.metabolism.uptake_limit = "delivery";
    cfg.fixes.metabolism.uptake_limit_mode = UptakeLimitMode::Delivery;
    bool saw_o2 = false;
    for (auto& c : cfg.chemicals) {
      if (c.name == "carbon" || c.name == "oxygen") c.delivery_enabled = true;
      if (c.name == "oxygen") saw_o2 = true;
    }
    if (!saw_o2) {
      ChemicalSpec o2{"oxygen", cfg.chem_env.oxygen.D_free, 1.0,
                      cfg.chem_env.oxygen.epithelial_conc,
                      cfg.chem_env.oxygen.epithelial_conc, 0.0, true, 30.0e-6,
                      true};
      o2.delivery_enabled = true;
      cfg.chemicals.push_back(o2);
    }

    cfg.layer2.live_physics_mode = "ladder_delivery";  // inherit_oxygen = false
    cfg.layer2.n_patches = 2;
    cfg.layer2.audit.patch_index = -1;
    cfg.layer2.audit.patch_indices = {0};

    MucusSegment seg;
    seg.init(cfg);
    const SimulationConfig lc = seg.live_config_for(seg.patches()[0]);
    assert(!lc.chem_env.oxygen.enabled);
    assert(lc.chem_env.oxygen.respiration_driver == "ambient");
    assert(lc.chem_env.oxygen.respiration_driver_mode ==
           RespirationDriver::Ambient);
    assert(lc.chem_env.oxygen.ros_driver == "ambient");
    assert(lc.chem_env.oxygen.ros_driver_mode == RosDriver::Ambient);
    assert(lc.domain.chemistry_stride[0] == 1 &&
           lc.domain.chemistry_stride[1] == 1 &&
           lc.domain.chemistry_stride[2] == 1);
    assert(run_steps(seg, cfg.time.bio_dt, 2));
    assert(seg.ledger_closed());
  }

  // 2. An external/pool cell carrying stale flags.in_crypt = true deposited onto
  //    an Active exposed live patch (crypts_enabled = false) must have in_crypt
  //    cleared on surface landing.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.n_patches = 1;
    cfg.layer2.crypt = {0.0, 0.0, 0.0, 2.0};
    cfg.layer2.exposed_proximal = {1.0, 0.0, 0.0, 1.0};
    cfg.layer2.exposed_distal = {0.0, 0.0, 0.0, 0.5};
    cfg.layer2.initial_founder_cells = 2;
    cfg.layer2.live_physics_mode = "inherit";
    cfg.layer2.audit.patch_index = 0;

    MucusSegment seg;
    seg.init(cfg);
    assert(seg.patches()[0].type == PatchType::ExposedProximal);

    const TagID probe_tag = 999999ULL;
    Agent emigrant = Agent::create_default(
        probe_tag, 1,
        {0.5 * cfg.layer2.patch_lateral_m, 0.5 * cfg.layer2.patch_lateral_m,
         cfg.layer2.patch_depth_m},
        5.0e-4);
    emigrant.flags.in_crypt = true;
    assert(seg.try_deposit(std::move(emigrant), 42ULL));

    bool found_probe = false;
    seg.for_each_colonist([&found_probe, probe_tag](const Agent& a) {
      if (a.identity.tag == probe_tag) {
        found_probe = true;
        assert(!a.flags.in_crypt);
      }
    });
    assert(found_probe);
    assert(seg.ledger_closed());
  }

#ifdef GUTIBM_HDF5
  // 3. PulseEventRecord history survives Layer-2 HDF5 checkpoint round-trip.
  {
    const std::string path = resolve_test_h5_path(
        "GUTIBM_LAYER2_PULSE_EVENTS_CKPT_H5", "layer2_pulse_events");
    SimulationConfig cfg = base_cfg();
    cfg.layer2.n_patches = 12;
    cfg.layer2.initial_patch_fraction = 1.0;
    cfg.layer2.initial_founder_cells = 25;
    Layer2Pulse p0;
    p0.time_s = 120.0;
    p0.washout_fraction = 0.5;
    p0.mortality_fraction = 0.2;
    cfg.layer2.pulses = {p0};

    MucusSegment seg_a;
    seg_a.init(cfg);
    assert(run_steps(seg_a, cfg.time.bio_dt, 3));
    assert(seg_a.pulse_events().size() == 1);
    seg_a.write_checkpoint(path);

    MucusSegment seg_b;
    seg_b.init_from_checkpoint(cfg, path);
    assert(seg_b.pulse_events().size() == 1);
    assert(seg_b.pulse_events()[0].washed_out ==
           seg_a.pulse_events()[0].washed_out);
    assert(seg_b.pulse_events()[0].killed == seg_a.pulse_events()[0].killed);
    std::remove(path.c_str());
  }
#endif
  std::cout << "live_oxygen_funded_reset_crypt_flag_and_stride: passed\n";
}

void test_live_patch_prophage_lytic_mortality_closure() {
  SimulationConfig cfg = live_cfg_for_test();
  const std::string ts_path = secure_temp_file("gutibm_l2_prophage_ts_");
  const std::string prov_path = secure_temp_file("gutibm_l2_prophage_prov_");

  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 240.0;
  cfg.layer2.n_patches = 2;
  cfg.layer2.initial_founder_cells = 30;
  cfg.layer2.summary_interval_steps = 2;
  cfg.layer2.timeseries_file = ts_path;
  cfg.layer2.provenance_file = prov_path;
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.contraction_rate_per_min = 0.0;

  SimulationConfig::InitialStrain donor;
  donor.type = 1;
  donor.count = 10;
  donor.mu_max = 0.0;
  donor.lysogen_prevalence = 1.0;
  donor.active_inducible_fraction = 1.0;

  SimulationConfig::InitialStrain recipient;
  recipient.type = 2;
  recipient.count = 20;
  recipient.mu_max = 0.0;
  recipient.lysogen_prevalence = 0.0;
  recipient.active_inducible_fraction = 0.0;
  cfg.initial_strains = {donor, recipient};

  cfg.prophage.enabled = true;
  cfg.prophage.k_spont = 0.0;
  cfg.prophage.k_max_damage = 0.5;
  cfg.prophage.K_damage = 1.0e-6;
  cfg.prophage.damage_stimulus = 1.0e-2;
  cfg.prophage.lysis_delay_s = 0.0;
  cfg.prophage.virion_burst_size = 250.0;
  cfg.prophage.D_virion = 5.0e-10;
  cfg.prophage.virion_retardation = 1.0;
  cfg.prophage.k_virion_decay = 0.0;
  cfg.prophage.virion_washout_scale = 0.0;
  cfg.prophage.k_adsorb = 1.0e-12;
  cfg.prophage.p_lysogeny = 0.0;
  InputParser::finalize_config(cfg);

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.run() == 0);
  assert(seg.ledger_closed());
  assert(seg.ledger().sos_lysis_deaths > 0);
  assert(seg.ledger().prophage_lytic_deaths > 0);
  assert(seg.ledger().biological_deaths ==
         seg.ledger().sos_lysis_deaths + seg.ledger().toxin_kill_deaths +
             seg.ledger().prophage_lytic_deaths);
  {
    std::ifstream prov_in(prov_path);
    const std::string prov_json((std::istreambuf_iterator<char>(prov_in)),
                                std::istreambuf_iterator<char>());
    const std::string expected_kv = std::format(
        "\"prophage_lytic_deaths\": {}",
        seg.ledger().prophage_lytic_deaths);
    assert(prov_json.find(expected_kv) != std::string::npos);

    std::ifstream ts_in(ts_path);
    std::string ts_header;
    assert(std::getline(ts_in, ts_header));
    assert(ts_header.find("prophage_lytic_deaths_cum") != std::string::npos);
  }
  std::remove(ts_path.c_str());
  std::remove(prov_path.c_str());

#ifdef GUTIBM_HDF5
  // Phase-1 Layer-2 HDF5 checkpoints operate on tabulated segments (live audit
  // slots are rejected by design); verify ledger dataset + founder lysogen
  // immunity/inducible flags round-trip cleanly across patches and luminal pool.
  {
    const std::string path = resolve_test_h5_path(
        "GUTIBM_LAYER2_PROPHAGE_CKPT_H5", "layer2_prophage");
    SimulationConfig tab_cfg = base_cfg();
    tab_cfg.layer2.n_patches = 6;
    tab_cfg.layer2.initial_patch_fraction = 1.0;
    tab_cfg.layer2.initial_founder_cells = 16;
    tab_cfg.layer2.initial_pool_cells = 8;
    auto& founder = tab_cfg.initial_strains.front();
    founder.lysogen_prevalence = 1.0;
    founder.active_inducible_fraction = 0.5;
    InputParser::finalize_config(tab_cfg);

    MucusSegment tab_seg;
    tab_seg.init(tab_cfg);
    assert(run_steps(tab_seg, tab_cfg.time.bio_dt, 2));
    tab_seg.write_checkpoint(path);

    {
      hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
      assert(fid >= 0);
      assert(H5Lexists(fid, "/ledger/prophage_lytic_deaths", H5P_DEFAULT) > 0);
      H5Fclose(fid);
    }

    MucusSegment restored;
    restored.init_from_checkpoint(tab_cfg, path);
    assert(restored.ledger_closed());
    assert(restored.fingerprint() == tab_seg.fingerprint());
    assert(restored.ledger().prophage_lytic_deaths ==
           tab_seg.ledger().prophage_lytic_deaths);

    Int immune_count = 0;
    Int inducible_count = 0;
    Int cryptic_count = 0;
    restored.for_each_colonist(
        [&immune_count, &inducible_count, &cryptic_count](const Agent& a) {
      if (a.flags.has_prophage_immunity) ++immune_count;
      if (a.flags.has_inducible_prophage) {
        ++inducible_count;
      } else {
        ++cryptic_count;
      }
    });
    assert(immune_count > 0);
    assert(inducible_count > 0);
    assert(cryptic_count > 0);
    std::remove(path.c_str());
  }
#endif
  std::cout << "live_patch_prophage_lytic_mortality_closure: passed (lytic="
            << seg.ledger().prophage_lytic_deaths << ")\n";
}

}  // namespace


// ── Crypt-aware live contraction harvest ─────────────────────────────
// Layer-1 crypt flow shelters cells from washout; it must also shelter
// them from the live contraction fragment harvest, which previously
// took the top agent_loss_fraction by x with no regard for in_crypt.
// With `live_physics_mode=inherit` shipping
// live_crypt_contraction_shelter_scale = 0 (Layer-2 shelter removed on
// the assumption Layer 1 provides it), the unsheltered harvest emptied
// live crypt incubators under contraction.
//
// Graded sensitivity: deepening the crypt zone puts more of the patch's
// cells out of the swept region, so contraction departures must fall.
Int contraction_departures_at_crypt_depth(Real crypt_depth_m) {
  SimulationConfig cfg = live_cfg_for_test();
  cfg.seed = 20261206;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 20.0 * 60.0;
  cfg.layer2.n_patches = 1;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 40.0e-6;
  cfg.layer2.crypt = {1.0, 0.50, 5.6e-6, 2.0};
  cfg.layer2.exposed_proximal = {0.0, 0.50, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.0, 0.50, 5.6e-5, 0.5};
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 30;
  cfg.layer2.contraction_rate_per_min = 60.0;  // fires every step
  cfg.layer2.agent_loss_fraction = 0.2;
  cfg.layer2.reattach_prob_per_transit = 0.0;
  cfg.layer2.bloom_factor = 100.0;
  cfg.layer2.invalid_patch_fraction_stop = 1.0;
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer2.live_physics_mode = "inherit";  // shipped shelter_scale = 0
  cfg.layer2.live_oxygen_preset = "anoxic";  // isolate crypt harvest from O2 delivery
  cfg.advection.radial_turnover = 600.0;
  cfg.advection.crypt_depth = crypt_depth_m;

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.patches()[0].live);
  assert(seg.run() == 0);
  assert(seg.ledger_closed());
  return seg.ledger().contraction_departures;
}

void test_crypt_aware_contraction_harvest() {
  const std::vector depths = {0.0, 10.0e-6, 40.0e-6};
  std::vector<Int> departures;
  departures.reserve(depths.size());
  for (const Real d : depths) departures.push_back(contraction_departures_at_crypt_depth(d));

  std::cout << "crypt_aware_harvest: departures="
            << departures[0] << '/' << departures[1] << '/'
            << departures[2] << " (crypt_depth 0/10/40 um)" << std::endl;
  // Monotone shelter: a deeper crypt zone never costs more cells.
  assert(std::is_sorted(departures.rbegin(), departures.rend()));
  // Live knob: a fully-crypt patch loses a small fraction of what an
  // all-exposed patch loses at the same disruption probability.
  assert(departures.front() > 4 * (departures.back() + 1));
}

// ── Bloom bound is computed in Real, not a narrowing Int cast ────────
// bloom_factor x baseline_count used to be rounded into an Int: a large
// bloom_factor (an "effectively off" guard) overflowed to a negative
// bound and halted every patch on the first step.
Int bloom_halted_patches(Real bloom_factor) {
  SimulationConfig cfg = base_cfg();
  auto& l = cfg.layer2;
  l.n_patches = 8;
  l.initial_patch_fraction = 1.0;
  l.initial_founder_cells = 5;
  l.initial_pool_cells = 2000;
  l.transit_half_life_s = 600.0;
  l.reattach_prob_per_transit = 1.0;
  l.establish_prob_single = 1.0;
  l.bloom_factor = bloom_factor;
  l.bloom_sustain_s = 0.0;
  l.contraction_rate_per_min = 0.0;
  l.invalid_patch_fraction_stop = 1.0;

  MucusSegment seg;
  seg.init(cfg);
  for (int i = 0; i < 60; ++i) seg.step(cfg.time.bio_dt);
  assert(seg.ledger_closed());
  Int halted = 0;
  for (const auto& p : seg.patches()) {
    if (p.status == PatchStatus::BloomHalted) ++halted;
  }
  return halted;
}

void test_bloom_bound_no_integer_overflow() {
  const Int tight = bloom_halted_patches(1.5);
  const Int loose = bloom_halted_patches(50.0);
  const Int off = bloom_halted_patches(1.0e9);
  assert(tight > 0);             // the guard still fires when it should
  assert(loose <= tight);        // graded: a looser bound halts no more
  assert(off == 0);              // 1e9 x baseline must not wrap negative
  std::cout << "bloom_bound_overflow: halted=" << tight << '/' << loose
            << '/' << off << " (bloom_factor 1.5/50/1e9)\n";
}

void test_phase3_bloom_factor_and_oxygen_presets() {
  // P3-2: Default bloom_factor = 100.0; bloom_factor = 0 disables relative halt.
  const SimulationConfig def = InputParser::default_config();
  assert(std::abs(def.layer2.bloom_factor - 100.0) < 1e-12);
  assert(def.layer2.live_oxygen_preset == "tissue_robin_healthy_dtn");

  assert(bloom_halted_patches(0.0) == 0);

  // PR-S0-2: Default matched DtN preset wires luminal Robin + face extrapolation.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.live_physics_mode = "inherit";
    assert(cfg.layer2.live_oxygen_preset == "tissue_robin_healthy_dtn");
    MucusSegment seg;
    seg.init(cfg);
    const SimulationConfig live = seg.live_config_for(seg.patches()[0]);
    assert(live.chem_env.oxygen.enabled);
    assert(live.oxygen_epithelial_boundary == "robin");
    assert(std::abs(live.oxygen_epithelial_transfer_coeff - 6.0e-6) < 1e-15);
    assert(std::abs(live.chem_env.oxygen.vbf_sink - 0.40) < 1e-15);
    assert(live.chem_env.oxygen.luminal_robin_enabled);
    assert(live.chem_env.oxygen.luminal_dtn_auto);
    assert(live.chem_env.oxygen.robin_face_extrapolated);
    assert(std::abs(live.chem_env.oxygen.luminal_transfer_coeff -
                    2.898275349237888e-5) < 1e-15);
    bool found_dtn_o2 = false;
    for (const auto& c : live.chemicals) {
      if (c.name == "oxygen") {
        assert(c.luminal_robin_enabled);
        assert(c.robin_face_extrapolated);
        assert(std::abs(c.luminal_transfer_coeff - 2.898275349237888e-5) < 1e-15);
        found_dtn_o2 = true;
      }
    }
    assert(found_dtn_o2);
  }

  // P3-6: Named Layer-2 oxygen presets (tissue_robin_healthy,
  // tissue_robin_inflamed, anoxic/o2_off) and parser oxygen.preset.
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.live_physics_mode = "inherit";
    cfg.layer2.live_oxygen_preset = "tissue_robin_healthy";
    MucusSegment seg;
    seg.init(cfg);
    const SimulationConfig live = seg.live_config_for(seg.patches()[0]);
    assert(live.chem_env.oxygen.enabled);
    assert(live.oxygen_epithelial_boundary == "robin");
    assert(std::abs(live.chem_env.oxygen.epithelial_conc - 5.5e-2) < 1e-12);
    assert(std::abs(live.oxygen_epithelial_transfer_coeff - 1.2e-6) < 1e-15);
    assert(std::abs(live.chem_env.oxygen.vbf_sink - 1.0e-1) < 1e-15);
    assert(live.chem_env.oxygen.delivery_uptake_enabled);
    assert(live.chem_env.oxygen.respiration_driver == "funded");
    bool found_robin_o2 = false;
    for (const auto& c : live.chemicals) {
      if (c.name == "oxygen") {
        assert(c.epithelial_boundary_mode == EpithelialBoundaryMode::Robin);
        assert(std::abs(c.boundary_conc - 5.5e-2) < 1e-12);
        assert(std::abs(c.epithelial_transfer_coeff - 1.2e-6) < 1e-15);
        found_robin_o2 = true;
      }
    }
    assert(found_robin_o2);
  }
  {
    SimulationConfig cfg = live_cfg_for_test();
    cfg.layer2.live_physics_mode = "inherit";
    cfg.layer2.live_oxygen_preset = "tissue_robin_inflamed";
    MucusSegment seg;
    seg.init(cfg);
    const SimulationConfig live = seg.live_config_for(seg.patches()[0]);
    assert(live.chem_env.oxygen.enabled);
    assert(live.oxygen_epithelial_boundary == "robin");
    assert(std::abs(live.oxygen_epithelial_transfer_coeff - 3.6e-6) < 1e-15);
    assert(std::abs(live.chem_env.oxygen.vbf_sink - 2.0e-4) < 1e-15);
  }
  for (const char* off_name : {"anoxic", "o2_off"}) {
    SimulationConfig cfg = live_cfg_for_test();
    assert(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                       "tissue_robin_healthy"));
    InputParser::finalize_config(cfg);
    cfg.layer2.live_physics_mode = "inherit";
    cfg.layer2.live_oxygen_preset = off_name;
    MucusSegment seg;
    seg.init(cfg);
    const SimulationConfig live = seg.live_config_for(seg.patches()[0]);
    assert(!live.chem_env.oxygen.enabled);
    assert(!live.chem_env.oxygen.delivery_uptake_enabled);
    assert(live.chem_env.oxygen.epithelial_conc == 0.0);
    for (const auto& c : live.chemicals) {
      assert(c.name != "oxygen");
    }
  }

  // Parser oxygen.preset support + invalid rejection.
  {
    SimulationConfig healthy = InputParser::default_config();
    assert(InputParser::apply_flat_key(healthy, "oxygen.preset",
                                       "tissue_robin_healthy"));
    InputParser::finalize_config(healthy);
    assert(healthy.chem_env.oxygen.enabled);
    assert(healthy.oxygen_epithelial_boundary == "robin");
    assert(std::abs(healthy.chem_env.oxygen.epithelial_conc - 5.5e-2) < 1e-12);
    assert(std::abs(healthy.oxygen_epithelial_transfer_coeff - 1.2e-6) < 1e-15);
    assert(healthy.fixes.metabolism.uptake_limit == "delivery");

    SimulationConfig inflamed = InputParser::default_config();
    assert(InputParser::apply_flat_key(inflamed, "oxygen.preset",
                                       "tissue_robin_inflamed"));
    InputParser::finalize_config(inflamed);
    assert(std::abs(inflamed.oxygen_epithelial_transfer_coeff - 3.6e-6) < 1e-15);

    SimulationConfig anoxic = InputParser::default_config();
    assert(InputParser::apply_flat_key(anoxic, "oxygen.preset", "o2_off"));
    InputParser::finalize_config(anoxic);
    assert(!anoxic.chem_env.oxygen.enabled);

    bool threw_bad_o2 = false;
    try {
      SimulationConfig bad = InputParser::default_config();
      (void)InputParser::apply_flat_key(bad, "oxygen.preset", "bad_preset");
    } catch (const ConfigError&) {
      threw_bad_o2 = true;
    }
    assert(threw_bad_o2);

    bool threw_bad_l2 = false;
    try {
      SimulationConfig bad = live_cfg_for_test();
      bad.layer2.live_oxygen_preset = "bad_preset";
      MucusSegment seg;
      seg.init(bad);
    } catch (const ConfigError&) {
      threw_bad_l2 = true;
    }
    assert(threw_bad_l2);
  }
  std::cout << "phase3_bloom_factor_and_oxygen_presets: passed\n";
}

// ── ADV-024: graded mucus-accessibility penetration and pool retention ──
// Three-point sensitivity on real observables: low accessibility admits fewer
// free-lumen deposits and fewer local-pool reseeds; neutral is the legacy
// point; high accessibility retains the local pool. Ledger closure is the
// invariant throughout.
constexpr int kAccessibilityDeposits = 240;

using AccessibilityDepositCounts = std::tuple<int, Int, Int>;

AccessibilityDepositCounts accessibility_external_deposits(Real accessibility) {
  SimulationConfig cfg = base_cfg();
  cfg.layer2.mucus_accessibility = accessibility;
  cfg.layer2.n_patches = 80;
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_pool_cells = 0;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
  MucusSegment seg;
  seg.init(cfg);
  int accepted = 0;
  for (int i = 0; i < kAccessibilityDeposits; ++i) {
    const TagID tag =
        (static_cast<TagID>(0xFE) << 48) + static_cast<TagID>(i + 1);
    Agent cell = Agent::create_default(
        tag, 1,
        Vec3{0.5 * cfg.layer2.patch_lateral_m,
             0.5 * cfg.layer2.patch_lateral_m,
             0.5 * cfg.layer2.patch_depth_m},
        5.0e-4);
    cell.genome.lineage_id = tag;
    if (seg.try_deposit(std::move(cell), static_cast<uint64_t>(5000 + i))) {
      ++accepted;
    }
  }
  Int crypt = 0;
  Int total = 0;
  for (const auto& patch : seg.patches()) {
        const auto n = static_cast<Int>(patch.colonists.size());
    total += n;
    if (patch.type == PatchType::Crypt) {
      crypt += n;
    }
  }
  assert(seg.ledger_closed());
  return {accepted, crypt, total};
}

struct AccessibilityPoolOutcome {
  Int reseeds = 0;
  Int distal_losses = 0;
  Int stocks = 0;
};

AccessibilityPoolOutcome accessibility_pool_retention(Real accessibility) {
  SimulationConfig cfg = base_cfg();
  cfg.layer2.mucus_accessibility = accessibility;
  cfg.layer2.n_patches = 80;
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_pool_cells = 600;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.transit_half_life_s = 600.0;
  cfg.layer2.reattach_prob_per_transit = 0.4;
  cfg.layer2.establish_prob_single = 0.2;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
  MucusSegment seg;
  seg.init(cfg);
  assert(run_steps(seg, cfg.time.bio_dt, 200));
  assert(seg.ledger_closed());
  AccessibilityPoolOutcome out;
  out.reseeds = seg.ledger().reseeds;
  out.distal_losses = seg.ledger().distal_losses;
  out.stocks = seg.observables().patch_cells + seg.observables().pool_cells;
  return out;
}

void test_mucus_accessibility_penetration_and_pool_retention() {
  const auto [low_external, low_crypt, low_total] =
      accessibility_external_deposits(0.05);
  const auto [neutral_external, neutral_crypt, neutral_total] =
      accessibility_external_deposits(0.5);
  const auto [high_external, high_crypt, high_total] =
      accessibility_external_deposits(0.9);
  assert(low_external == kAccessibilityDeposits);
  assert(neutral_external == kAccessibilityDeposits);
  assert(high_external == kAccessibilityDeposits);
  assert(low_total == kAccessibilityDeposits);
  assert(neutral_total == kAccessibilityDeposits);
  assert(high_total == kAccessibilityDeposits);
  assert(low_crypt < neutral_crypt);
  assert(low_crypt < high_crypt);

  {
    SimulationConfig zero = base_cfg();
    zero.layer2.mucus_accessibility = 0.0;
    zero.layer2.n_patches = 80;
    zero.layer2.initial_patch_fraction = 0.0;
    zero.layer2.initial_pool_cells = 0;
    MucusSegment seg;
    seg.init(zero);
    Agent cell = Agent::create_default(991, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
    assert(seg.try_deposit(std::move(cell), 991));
    Int crypt = 0;
    Int total = 0;
    for (const auto& patch : seg.patches()) {
      total += static_cast<Int>(patch.colonists.size());
      if (patch.type == PatchType::Crypt) {
        crypt += static_cast<Int>(patch.colonists.size());
      }
    }
    assert(total == 1);
    assert(crypt == 0);
  }

  {
    SimulationConfig crypt_only = base_cfg();
    crypt_only.layer2.mucus_accessibility = 0.0;
    crypt_only.layer2.n_patches = 10;
    crypt_only.layer2.initial_patch_fraction = 0.0;
    crypt_only.layer2.initial_pool_cells = 0;
    crypt_only.layer2.crypt.fraction = 1.0;
    crypt_only.layer2.exposed_proximal.fraction = 0.0;
    crypt_only.layer2.exposed_distal.fraction = 0.0;
    MucusSegment seg;
    seg.init(crypt_only);
    Agent cell = Agent::create_default(992, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
    assert(!seg.try_deposit(std::move(cell), 992));
  }

  const AccessibilityPoolOutcome low = accessibility_pool_retention(0.05);
  const AccessibilityPoolOutcome neutral = accessibility_pool_retention(0.5);
  const AccessibilityPoolOutcome high = accessibility_pool_retention(0.9);
  assert(low.reseeds <= neutral.reseeds);
  assert(neutral.reseeds * 3 < high.reseeds);
  assert(high.distal_losses < low.distal_losses);
  assert(high.stocks > neutral.stocks);

  for (const Real bad_access : {-0.01, 1.01}) {
    SimulationConfig bad = base_cfg();
    bad.layer2.mucus_accessibility = bad_access;
    bool threw = false;
    try {
      MucusSegment seg;
      seg.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }

  std::cout << "mucus_accessibility: crypt_deposits=" << low_crypt << '/'
            << neutral_crypt << '/' << high_crypt
            << " external=" << low_external << '/' << neutral_external << '/'
            << high_external << " reseeds=" << low.reseeds << '/'
            << neutral.reseeds << '/' << high.reseeds << "\n";
}

// ── ADV-018: Layer-2/3 molecular-weight and mucin-charge diffusivity ──
void test_layered_mucin_diffusivity_model() {
  namespace md = mucin_diffusivity;
  const Real acidic = md::charge_retardation(5.0, 7.0);
  const Real cationic = md::charge_retardation(9.0, 7.0);
  assert(acidic >= 1.0 && acidic < 1.1);
  assert(cationic > 2.9 && cationic <= md::kMaxCationicRetardation);
  assert(cationic / acidic > 2.5);
  assert(cationic / acidic < 3.0);

  const Real d_e1 = md::free_diff_coeff_from_molecular_weight(57000.0);
  const Real d_ia = md::free_diff_coeff_from_molecular_weight(69400.0);
  const Real d_mccv = md::free_diff_coeff_from_molecular_weight(8900.0);
  assert(d_ia < d_e1);
  assert(d_e1 < d_mccv);
  assert(d_mccv / d_e1 > 1.5);

  const auto first_cole1 = [](const MucusSegment& seg, BICluster& out) {
    bool found = false;
    seg.for_each_colonist([&found, &out](const Agent& a) {
      if (found) return;
      for (const BICluster& cluster : a.genome.bi_loci) {
        if (cluster.toxin_id == 1) {
          out = cluster;
          found = true;
          return;
        }
      }
    });
    return found;
  };

  SimulationConfig cfg = base_cfg();
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 1;
  cfg.layer2.contraction_rate_per_min = 0.0;
  MucusSegment seg;
  seg.init(cfg);
  BICluster cluster{};
  assert(first_cole1(seg, cluster));
  assert(std::abs(cluster.retardation - md::charge_retardation(9.0, 7.0)) <
         1e-12);
  assert(std::abs(cluster.diff_coeff - d_e1) / d_e1 < 1e-12);
  assert(cluster.retardation < 3.0);

  // Live-patch configuration receives equivalent per-plasmid values without
  // overwriting an explicit user override. The direct founder post-pass is
  // used here because a tabulated segment correctly refuses mechanism-only
  // plasmid_overrides as dead knobs when no live patch executes them.
  SimulationConfig live_cfg = cfg;
  md::apply_to_live_config(live_cfg);
  const auto& injected = live_cfg.plasmid_overrides.at("ColE1");
  assert(injected.retardation.has_value());
  assert(injected.diff_coeff.has_value());
  assert(std::abs(*injected.retardation - cluster.retardation) < 1e-12);
  assert(std::abs(*injected.diff_coeff - cluster.diff_coeff) < 1e-18);

  SimulationConfig overridden = cfg;
  auto& values = overridden.plasmid_overrides["ColE1"];
  values.retardation = 7.0;
  values.diff_coeff = 8.0e-12;
  Agent explicit_cell = Agent::create_default(
      991, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
  apply_founder_genotype(explicit_cell, overridden.initial_strains.front(),
                         overridden);
  md::apply_to_founder(explicit_cell,
                       overridden.initial_strains.front().plasmids,
                       overridden);
  assert(explicit_cell.genome.bi_loci.size() == 1);
  assert(std::abs(explicit_cell.genome.bi_loci[0].retardation - 7.0) < 1e-12);
  assert(std::abs(explicit_cell.genome.bi_loci[0].diff_coeff - 8.0e-12) <
         1e-18);

  // Preserve the legacy global-diffusivity contract: an explicit global
  // D_free_colicin is authoritative for lysis-burst colicins but is not a
  // continuous-microcin override. The microcin therefore still receives the
  // molecular-weight correction instead of falling through to its library
  // coefficient uncorrected.
  SimulationConfig global_cfg = cfg;
  global_cfg.fixes.bacteriocin.D_free_colicin = 7.0e-12;
  global_cfg.fixes.bacteriocin.D_free_colicin_explicit = true;
  const PlasmidEntry* cole1_entry = PlasmidLibrary::find("ColE1");
  const PlasmidEntry* mccv_entry = PlasmidLibrary::find("MccV");
  assert(cole1_entry != nullptr && mccv_entry != nullptr);
  BICluster burst_cluster = cole1_entry->cluster;
  burst_cluster.diff_coeff = global_cfg.fixes.bacteriocin.D_free_colicin;
  md::apply_to_cluster(burst_cluster, *cole1_entry, global_cfg);
  assert(std::abs(burst_cluster.diff_coeff - 7.0e-12) < 1e-18);
  BICluster microcin_cluster = mccv_entry->cluster;
  md::apply_to_cluster(microcin_cluster, *mccv_entry, global_cfg);
  assert(std::abs(microcin_cluster.diff_coeff - d_mccv) / d_mccv < 1e-12);

  global_cfg.initial_strains.front().plasmids.emplace_back("MccV");
  md::apply_to_live_config(global_cfg);
  const auto& global_cole1 = global_cfg.plasmid_overrides.at("ColE1");
  assert(global_cole1.diff_coeff.has_value());
  assert(std::abs(*global_cole1.diff_coeff - 7.0e-12) < 1e-18);
  assert(global_cfg.plasmid_overrides.at("MccV").diff_coeff.has_value());
  assert(std::abs(*global_cfg.plasmid_overrides.at("MccV").diff_coeff -
                  d_mccv) /
             d_mccv <
         1e-12);

  // An experiment-scoped release-mode override is part of the effective
  // transport contract in live patches: turning burst-release ColE1 into a
  // continuous secretor makes the explicit global burst diffusivity
  // inapplicable, while turning continuous MccV into a lysis-burst cargo
  // preserves that legacy global override.
  SimulationConfig continuous_release_cfg = cfg;
  continuous_release_cfg.fixes.bacteriocin.D_free_colicin = 7.0e-12;
  continuous_release_cfg.fixes.bacteriocin.D_free_colicin_explicit = true;
  continuous_release_cfg.plasmid_overrides["ColE1"].release_mode =
      ReleaseMode::CONTINUOUS;
  md::apply_to_live_config(continuous_release_cfg);
  const auto& continuous_cole1 =
      continuous_release_cfg.plasmid_overrides.at("ColE1");
  assert(continuous_cole1.diff_coeff.has_value());
  assert(std::abs(*continuous_cole1.diff_coeff - d_e1) / d_e1 < 1e-12);

  SimulationConfig burst_release_cfg = cfg;
  burst_release_cfg.initial_strains.front().plasmids.emplace_back("MccV");
  burst_release_cfg.fixes.bacteriocin.D_free_colicin = 7.0e-12;
  burst_release_cfg.fixes.bacteriocin.D_free_colicin_explicit = true;
  burst_release_cfg.plasmid_overrides["MccV"].release_mode =
      ReleaseMode::SOS_LYSIS;
  md::apply_to_live_config(burst_release_cfg);
  const auto& burst_mccv = burst_release_cfg.plasmid_overrides.at("MccV");
  assert(burst_mccv.diff_coeff.has_value());
  assert(std::abs(*burst_mccv.diff_coeff - 7.0e-12) < 1e-18);

  // The direct founder post-pass must produce the same transport contract
  // even though configured_plasmid_cluster() applies the legacy global
  // diffusivity before it applies the experiment-scoped release override.
  SimulationConfig continuous_founder_cfg = continuous_release_cfg;
  continuous_founder_cfg.plasmid_overrides.erase("ColE1");
  continuous_founder_cfg.plasmid_overrides["ColE1"].release_mode =
      ReleaseMode::CONTINUOUS;
  Agent continuous_cell = Agent::create_default(
      993, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
  apply_founder_genotype(continuous_cell,
                         continuous_founder_cfg.initial_strains.front(),
                         continuous_founder_cfg);
  md::apply_to_founder(continuous_cell,
                       continuous_founder_cfg.initial_strains.front().plasmids,
                       continuous_founder_cfg);
  assert(std::abs(continuous_cell.genome.bi_loci[0].diff_coeff - d_e1) /
             d_e1 <
         1e-12);

  SimulationConfig burst_founder_cfg = cfg;
  burst_founder_cfg.initial_strains.front().plasmids.emplace_back("MccV");
  burst_founder_cfg.fixes.bacteriocin.D_free_colicin = 7.0e-12;
  burst_founder_cfg.fixes.bacteriocin.D_free_colicin_explicit = true;
  burst_founder_cfg.plasmid_overrides["MccV"].release_mode =
      ReleaseMode::SOS_LYSIS;
  Agent burst_cell = Agent::create_default(
      994, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
  apply_founder_genotype(burst_cell,
                         burst_founder_cfg.initial_strains.front(),
                         burst_founder_cfg);
  md::apply_to_founder(burst_cell,
                       burst_founder_cfg.initial_strains.front().plasmids,
                       burst_founder_cfg);
  bool found_burst_mccv = false;
  for (const BICluster& bi : burst_cell.genome.bi_loci) {
    if (bi.toxin_id == mccv_entry->cluster.toxin_id) {
      assert(std::abs(bi.diff_coeff - 7.0e-12) < 1e-18);
      found_burst_mccv = true;
    }
  }
  assert(found_burst_mccv);

  std::cout << "mucin_diffusivity: charge_ratio=" << cationic / acidic
            << " d_mccv/d_e1=" << d_mccv / d_e1 << "\n";
}

int main() {
  test_ledger_closure();
  test_single_debit_attribution();
  test_seed_invariance_under_permutation();
  test_checkpoint_roundtrip();
  test_observables_bounds();
  test_layer2_config_parsing();
  test_bloom_halt_is_patch_local();
  test_founder_genotype_propagation();
  test_founder_genotype_helper_contract();
  test_genotype_survives_checkpoint();
  test_capability_limit_reports_dead_params();
  test_live_patch_death_accounting();
  test_live_patch_pool_influx();
  test_live_patch_pool_handoff();
  test_live_patch_seed_invariance();
  test_live_patch_accessibility_shelters_sparse_contraction();
  test_live_patch_accessibility_splits_interrupted_fragment_runs();
  test_audit_slot_admits_mechanism_config();
  test_layer2_io_dedup_horizon_and_provenance();
  test_single_slot_patch_indices_bitwise_parity();
  test_live_try_deposit_active_vs_halted();
  test_multi_slot_csr_interpatch_reseed_and_split_deaths();
  test_live_physics_crypt_and_oxygen_modes();
  test_crypt_aware_contraction_harvest();
  test_bloom_bound_no_integer_overflow();
  test_phase3_bloom_factor_and_oxygen_presets();
  test_live_delivery_alignment_and_patch_table_comparability();
  test_scheduled_perturbation_pulses();
  test_live_oxygen_funded_reset_crypt_flag_and_stride();
  test_live_patch_prophage_lytic_mortality_closure();
  test_mucus_accessibility_penetration_and_pool_retention();
  test_layered_mucin_diffusivity_model();
  std::cout << "test_layer2_segment: all passed\n";
  return 0;
}
