/* -----------------------------------------------------------------------
   Spec 13 Phase 3 — Layer-3 colonic-chain unit coverage.

   Required by the Phase-3 validation gate:
     (i)   population-ledger closure across the mucosa/lumen boundary
           and across region boundaries
     (ii)  seed-fixed invariance under region/lineage iteration order
     (iii) checkpoint round-trip of luminal counts + genotypes +
           per-region state
     (iv)  genotype-preserving count->agent instantiation on
           reattachment
   ----------------------------------------------------------------------- */

#include "agent.h"
#include "chain.h"
#include "error.h"
#include "genotype_test_helpers.h"
#include "input_parser.h"
#include "layer3_config.h"
#include "lumen.h"
#include "mechanism_capability.h"
#include "path_utils.h"
#include "plasmid.h"
#include "segment.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

// Deposit tags minted by the chain carry the 0xFF marker in bits
// 48-55; seed exemplar lineage ids carry 0xFD there. See chain.cpp.
constexpr TagID kDepositMarkerMask = static_cast<TagID>(0xFF) << 48;
constexpr TagID kSeedLineageTag =
    (static_cast<TagID>(0xFD) << 48) | 1;  // strain index 0 + 1

bool is_deposit_tag(TagID t) {
  return (t & kDepositMarkerMask) == kDepositMarkerMask;
}

SimulationConfig base_cfg(bool uniform = false) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 3600.0;
  cfg.seed = 777;
  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain strain;
  strain.type = 1;
  strain.count = 100;
  strain.mu_max = 5.0e-4;
  strain.plasmids = {"ColE1"};
  cfg.initial_strains.push_back(strain);

  auto& l = cfg.layer2;
  l.n_patches = 40;  // overridden per-region by layer3
  l.initial_patch_fraction = 0.5;
  l.initial_founder_cells = 20;
  l.contraction_rate_per_min = 0.5;
  l.agent_loss_fraction = 0.3;
  // Mucus-turnover channel active but slow enough that reseeds
  // replenish it (the run must survive all 200 steps).
  l.crypt = {0.2, 0.10, 0.5 / 3600.0, 2.0};
  l.exposed_proximal = {0.5, 0.5, 1.0 / 3600.0, 1.0};
  l.exposed_distal = {0.3, 0.5, 2.0 / 3600.0, 0.5};
  l.transit_half_life_s = 600.0;
  l.reattach_prob_per_transit = 0.5;
  l.establish_prob_single = 0.2;
  l.establish_ratio = 10.0;
  l.invalid_patch_fraction_stop = 1.0;

  auto& c = cfg.layer3;
  c.enabled = true;
  c.uniform_profile = uniform;
  c.n_patches_per_region = 40;
  c.f_edge = 0.2;
  c.reattach_p0 = 0.5;
  // Fast luminal transit so outflow/stool channels fire every step.
  c.cecum.transit_h = 0.1;
  c.transverse.transit_h = 0.08;
  c.descending.transit_h = 0.12;
  c.cecum.outflow_survival = 0.90;
  c.transverse.outflow_survival = 0.85;
  c.descending.outflow_survival = 0.95;
  c.cecum.contraction_k0_per_min = 0.5;
  c.transverse.contraction_k0_per_min = 0.4;
  c.descending.contraction_k0_per_min = 0.3;
  // These unit arms treat the simulated patch grid as the WHOLE region
  // mucosa, so luminal reattachment attempts are not area-diluted
  // (attach area fraction clamps to 1). Region-scale area dilution is
  // covered by test_reattach_area_scaling().
  c.cecum.mucosal_area_m2 = 1.0e-9;
  c.transverse.mucosal_area_m2 = 1.0e-9;
  c.descending.mucosal_area_m2 = 1.0e-9;
  c.lumen_seed_cells = 3000.0;
  c.hapc_rate_per_day = 20.0;
  c.alpha_hapc_per_min = 0.5;
  c.purge_at_s = 600.0;         // exercise the purge channel once
  c.purge_fraction = 0.9;
  return cfg;
}

// ── (i) Ledger closure across mucosa/lumen + region boundaries ────────
// Chain stocks == initial + seg_births + luminal_births - stool -
// deaths - purged at every step; internal transfers (mucosal
// departures, pool exits, deposits, downstream arrivals) cancel.
void test_ledger_closure() {
  SimulationConfig cfg = base_cfg();
  ColonicChain chain;
  chain.init(cfg);
  const Real dt = cfg.time.bio_dt;
  assert(std::abs(chain.stocks() - chain.ledger().initial_cells) <
         0.5);

  for (int step = 0; step < 200; ++step) {
    chain.step(dt);
    assert(chain.termination_cause() ==
           TerminationCause::IncompleteUnknown);
    assert(chain.ledger_closed());
  }
  // Every channel must have fired for this to be a real test.
  const ChainLedger& led = chain.ledger();
  assert(led.mucosal_births > 0);
  assert(led.luminal_births > 0);
  assert(led.stool_exports > 0);
  assert(led.luminal_deaths > 0);
  assert(led.purged > 0);
  Int external = 0;
  Int departures = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const ColonicChain::RegionView rv = chain.region(r);
    external += rv.segment.ledger().external_arrivals;
    departures += rv.segment.ledger().distal_losses +
                  rv.segment.ledger().contraction_departures;
  }
  assert(external > 0);   // lumen -> mucosa reattachment happened
  assert(departures > 0); // mucosa -> lumen transfers happened
  std::cout << "ledger_closure: stocks=" << chain.stocks()
            << " expected=" << led.expected_stocks()
            << " stool=" << led.stool_exports
            << " deaths=" << led.luminal_deaths
            << " purged=" << led.purged
            << " external=" << external << '\n';
}

// ── (ii) Seed-fixed invariance under region/lineage iteration order ───
// Lineage order is key-sorted by construction; region processing order
// is permutable by the test hook. Same seed + permuted order => same
// trajectory fingerprint.
void test_order_invariance() {
  const Real dt = 60.0;
  const int steps = 60;

  auto run_ordered = [&](const std::vector<Int>& order) {
    SimulationConfig cfg = base_cfg();
    ColonicChain chain;
    chain.init(cfg);
    chain.permute_region_order_for_testing(order);
    for (int i = 0; i < steps; ++i) {
      chain.step(dt);
      assert(chain.termination_cause() ==
             TerminationCause::IncompleteUnknown);
    }
    return chain.fingerprint();
  };

  const uint64_t forward = run_ordered({0, 1, 2});
  const uint64_t reversed = run_ordered({2, 1, 0});
  const uint64_t rotated = run_ordered({2, 0, 1});
  const uint64_t repeat = run_ordered({0, 1, 2});
  assert(forward == reversed);
  assert(forward == rotated);
  assert(forward == repeat);
  std::cout << "order_invariance: fingerprint=" << forward << '\n';
}

// ── (iv) Genotype-preserving count->agent reattachment ─────────────────
// Chain-minted deposits carry a deposit marker tag. Every deposit
// landing in mucosa must carry the lineage exemplar's genotype: seed
// lineage id, the founder's BI loci, declared phenotype (RESISTANT
// state, receptor expression, CDI fields), and parent_id == exemplar
// tag.
void test_genotype_preserving_reattach() {
  SimulationConfig cfg = base_cfg();
  auto& strain = cfg.initial_strains.front();  // seed lineage 0
  test::declare_resistant_founder(strain);
  cfg.layer2.initial_patch_fraction = 0.1;
  cfg.layer3.reattach_p0 = 0.9;
  ColonicChain chain;
  chain.init(cfg);
  const Real dt = cfg.time.bio_dt;
  for (int i = 0; i < 100; ++i) {
    chain.step(dt);
    assert(chain.termination_cause() ==
           TerminationCause::IncompleteUnknown);
  }

  const Int btub = to_underlying(ReceptorType::BtuB);
  Int deposits = 0;
  Int genotype_ok = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    chain.region(r).segment.for_each_colonist(
        [&deposits, &genotype_ok, btub](const Agent& a) {
          if (!is_deposit_tag(a.identity.tag)) return;
          ++deposits;
          if (a.genome.lineage_id == kSeedLineageTag &&
              a.genome.parent_id == kSeedLineageTag &&
              test::carries_declared_r_genotype(a, btub)) {
            ++genotype_ok;
          }
        });
  }
  // With lumen_seed_cells = 3000 and p0 = 0.9 the seed lineage must have
  // deposited intact — full declared phenotype — at least once.
  assert(deposits > 0);
  assert(genotype_ok > 0);
  std::cout << "genotype_reattach: deposits=" << deposits
            << " genotype_ok=" << genotype_ok << '\n';
}

// ── Founder genotype propagation (external audit, step 1) ─────────────
// Every region's lumen must seed its lineages from the full founder
// declaration — receptor expression, RESISTANT state, configured plasmid
// cluster, CDI fields — not a bare Agent::create_default.
void test_lumen_exemplar_genotype() {
  SimulationConfig cfg = base_cfg();
  auto& strain = cfg.initial_strains.front();
  test::declare_resistant_founder(strain);

  const Real expected_ret = test::declared_cluster_retardation(cfg);
  const Int btub = to_underlying(ReceptorType::BtuB);

  ColonicChain chain;
  chain.init(cfg);
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto& lineages = chain.region(r).lumen.lineages();
    const auto it = lineages.find(kSeedLineageTag);
    assert(it != lineages.end());
    const Agent& a = it->second.exemplar;
    test::expect_declared_r_phenotype(a, btub);
    test::expect_configured_cluster(a, expected_ret);
  }
  std::cout << "lumen_exemplar_genotype: all regions carry declared "
               "phenotype\n";
}

// ── Capability limit (external audit, step 1) ─────────────────────────
// Layer 3 executes no mechanism-dynamics parameters; a config that sets
// them must be refused with the unsupported keys named.
void test_capability_limit_reports_dead_params() {
  // Founder genotype declarations are carried state, not mechanism
  // knobs — a clean cfg with them must pass validation.
  {
    SimulationConfig cfg = base_cfg();
    test::declare_resistant_founder(cfg.initial_strains[0]);
    assert(unexecuted_mechanism_params(cfg).empty());
    ColonicChain chain;
    chain.init(cfg);
  }

  const int refused = test::expect_dead_knobs_refused(
      {
          {"sos_lysis_prob sweep", "fixes.bacteriocin.sos_lysis_prob",
           test::knob_sos_lysis},
          {"retardation override sweep", "plasmid_overrides",
           test::knob_retardation_override},
          {"fix list", "enabled_fixes", test::knob_fix_list},
          {"receptor kill rate", "fixes.receptor.kill_rate_colicin",
           [](SimulationConfig& c) {
             c.fixes.receptor.kill_rate_colicin = 1e-2;
           }},
          {"toxin evaluation", "qssa.toxin_evaluation",
           [](SimulationConfig& c) {
             c.qssa.toxin_evaluation = "brute";
           }},
      },
      base_cfg(),
      [](const SimulationConfig& c) {
        ColonicChain chain;
        chain.init(c);
      });
  std::cout << "capability_limit: " << refused << " dead knobs refused\n";
}

// ── (iii) Checkpoint round-trip ────────────────────────────────────────
#ifdef GUTIBM_HDF5
void test_checkpoint_roundtrip() {
  const std::string path =
      resolve_test_h5_path("GUTIBM_LAYER3_CKPT_H5", "layer3_chain");
  const Real dt = 60.0;

  SimulationConfig cfg = base_cfg();
  ColonicChain chain;
  chain.init(cfg);
  for (int i = 0; i < 50; ++i) {
    chain.step(dt);
  }
  chain.write_checkpoint(path);

  // State comparison before continuing: luminal counts, lineage ids,
  // exemplar genotype sizes, per-region state.
  ColonicChain restored;
  restored.init_from_checkpoint(cfg, path);
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto& a = chain.region(r).lumen.lineages();
    const auto& b = restored.region(r).lumen.lineages();
    assert(a.size() == b.size());
    for (const auto& [id, lin] : a) {
      const auto it = b.find(id);
      assert(it != b.end());
      assert(it->second.count == lin.count);
      assert(it->second.exemplar.genome.lineage_id ==
             lin.exemplar.genome.lineage_id);
      assert(it->second.exemplar.genome.bi_loci.size() ==
             lin.exemplar.genome.bi_loci.size());
    }
    assert(restored.region(r).lumen.scalars().carbon_mol_m3 ==
           chain.region(r).lumen.scalars().carbon_mol_m3);
  }
  assert(restored.step_count() == chain.step_count());
  assert(restored.fingerprint() == chain.fingerprint());

  // Trajectory equivalence after resume.
  for (int i = 0; i < 50; ++i) {
    chain.step(dt);
    restored.step(dt);
    assert(chain.termination_cause() ==
           TerminationCause::IncompleteUnknown);
    assert(restored.termination_cause() ==
           TerminationCause::IncompleteUnknown);
  }
  assert(restored.fingerprint() == chain.fingerprint());
  std::cout << "checkpoint_roundtrip: fingerprint="
            << restored.fingerprint() << '\n';
}
#endif  // GUTIBM_HDF5

// ── Issue #465: Layer-3 multi-slot live pass-through & try_deposit ─────
void test_layer3_live_patch_try_deposit_and_closure() {
  SimulationConfig cfg = base_cfg();
  cfg.b12_initial_conc = 1.0e-5;
  for (auto& chem : cfg.chemicals) {
    if (chem.name == "b12") {
      chem.initial_conc = 1.0e-5;
      chem.boundary_conc = 1.0e-5;
    }
  }
  cfg.fixes.bacteriocin.sos_basal_rate = 0.015;
  cfg.fixes.bacteriocin.burst_release_tau = 60.0;
  cfg.fixes.receptor.kill_rate_colicin = 0.1;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain c_strain;
  c_strain.type = 1;
  c_strain.count = 40;
  c_strain.mu_max = 8.0e-4;
  c_strain.plasmids = {"ColE2"};
  SimulationConfig::InitialStrain s_strain;
  s_strain.type = 2;
  s_strain.count = 40;
  s_strain.mu_max = 8.0e-4;
  SimulationConfig::InitialStrain r_strain;
  r_strain.type = 3;
  r_strain.count = 20;
  r_strain.mu_max = 7.5e-4;
  test::declare_resistant_founder(r_strain);
  cfg.initial_strains = {c_strain, s_strain, r_strain};

  cfg.domain.grid_dx = 2.0e-6;
  cfg.layer2.patch_lateral_m = 40.0e-6;
  cfg.layer2.patch_depth_m = 30.0e-6;
  cfg.layer2.initial_patch_fraction = 0.5;
  cfg.layer2.initial_founder_cells = 12;
  cfg.layer2.initial_pool_cells = 12;
  cfg.layer2.bloom_factor = 100.0;
  cfg.layer2.audit.patch_index = -1;
  cfg.layer2.audit.patch_indices = {0, 1};
  cfg.layer2.audit.halt_on_exceed = false;

  cfg.layer3.n_patches_per_region = 2;
  cfg.layer3.lumen_seed_cells = 3000.0;
  cfg.layer3.reattach_p0 = 0.9;

  ColonicChain chain;
  chain.init(cfg);

  // Verify after step 1 that luminal-to-mucosal try_deposit lands on Active
  // live patches at outermost grid cell center z = L_z - 0.5 * dz = 29 um.
  chain.step(cfg.time.bio_dt);
  assert(chain.termination_cause() == TerminationCause::IncompleteUnknown);
  assert(chain.ledger_closed());

  Int step1_live_deposits = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto rv = chain.region(r);
    assert(rv.segment.patches()[0].live && rv.segment.patches()[1].live);
    assert(rv.segment.ledger_closed());
    rv.segment.for_each_colonist([&](const Agent& a) {
      if (is_deposit_tag(a.identity.tag)) {
        ++step1_live_deposits;
        assert(std::abs(a.x[2] - 29.0e-6) < 1e-18);
      }
    });
  }
  assert(step1_live_deposits > 0);

  for (int step = 1; step < 8; ++step) {
    chain.step(cfg.time.bio_dt);
    assert(chain.termination_cause() == TerminationCause::IncompleteUnknown);
    assert(chain.ledger_closed());
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto rv = chain.region(r);
      assert(rv.segment.ledger_closed());
      const auto& L = rv.segment.ledger();
      assert(L.biological_deaths == L.sos_lysis_deaths + L.toxin_kill_deaths);
    }
  }

  Int total_external = 0;
  Int total_deaths = 0;
  Int total_sos = 0;
  Int total_kill = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const auto& L = chain.region(r).segment.ledger();
    total_external += L.external_arrivals;
    total_deaths += L.biological_deaths;
    total_sos += L.sos_lysis_deaths;
    total_kill += L.toxin_kill_deaths;
  }
  assert(total_external > 0);
  assert(total_sos > 0);
  assert(total_kill > 0);
  assert(total_deaths == total_sos + total_kill);
  assert(std::abs(chain.ledger().mucosal_deaths -
                  static_cast<Real>(total_deaths)) < 1e-9);
  std::cout << "layer3_live_try_deposit: external=" << total_external
            << " sos_lysis=" << total_sos
            << " toxin_kills=" << total_kill
            << " mucosal_deaths=" << total_deaths << '\n';
}


// ── Post-merge hardening: 100% mucosal pulse clearance re-colonizes from
//    regional lumen without premature PopulationStop, and init_from_checkpoint
//    immediately restores chain.ledger().mucosal_deaths & ledger_closed() ─────
void test_layer3_pulse_recovery_and_checkpoint_mucosal_deaths() {
  SimulationConfig cfg = base_cfg();
  cfg.layer2.n_patches = 12;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 15;
  cfg.layer2.initial_pool_cells = 0;
  cfg.layer2.contraction_rate_per_min = 0.0;
  cfg.layer2.crypt.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_proximal.single_cell_loss_per_s = 0.0;
  cfg.layer2.exposed_distal.single_cell_loss_per_s = 0.0;
  cfg.layer3.f_edge = 0.0;
  cfg.layer3.cecum.contraction_k0_per_min = 0.0;
  cfg.layer3.transverse.contraction_k0_per_min = 0.0;
  cfg.layer3.descending.contraction_k0_per_min = 0.0;
  cfg.layer3.n_patches_per_region = 12;
  cfg.layer3.lumen_seed_cells = 5000.0;
  cfg.layer3.reattach_p0 = 0.95;
  cfg.layer3.hapc_rate_per_day = 0.0;
  cfg.layer3.purge_at_s = -1.0;

  // Complete mucosal mortality pulse at t = 120 s empties every mucosal patch
  // and pool while the lumen remains populated (~5000 cells/region).
  Layer2Pulse wipe_mucosa;
  wipe_mucosa.time_s = 120.0;
  wipe_mucosa.washout_fraction = 0.0;
  wipe_mucosa.mortality_fraction = 1.0;
  cfg.layer2.pulses = {wipe_mucosa};

  ColonicChain chain;
  chain.init(cfg);
  for (int step = 0; step < 6; ++step) {
    chain.step(cfg.time.bio_dt);
    assert(chain.termination_cause() == TerminationCause::IncompleteUnknown);
    assert(chain.ledger_closed());
  }
  assert(chain.ledger().mucosal_deaths > 0.0);

  Int mucosal_recolonized = 0;
  for (Int r = 0; r < kRegionCount; ++r) {
    mucosal_recolonized += chain.region(r).segment.observables().patch_cells;
  }
  assert(mucosal_recolonized > 0);

#ifdef GUTIBM_HDF5
  const std::string path = resolve_test_h5_path(
      "GUTIBM_LAYER3_PULSE_CKPT_H5", "layer3_pulse_mucosal_deaths");
  chain.write_checkpoint(path);

  ColonicChain restored;
  restored.init_from_checkpoint(cfg, path);
  assert(std::abs(restored.ledger().mucosal_deaths -
                  chain.ledger().mucosal_deaths) <= 1e-9);
  assert(restored.ledger_closed());

  restored.step(cfg.time.bio_dt);
  chain.step(cfg.time.bio_dt);
  assert(restored.ledger_closed());
  assert(restored.fingerprint() == chain.fingerprint());
  std::remove(path.c_str());
#endif
  std::cout << "layer3_pulse_recovery_and_checkpoint_mucosal_deaths: "
               "mucosal_deaths=" << chain.ledger().mucosal_deaths
            << " recolonized=" << mucosal_recolonized << '\n';
}

}  // namespace


// ── Area-scaled luminal reattachment ─────────────────────────────────
// Reattachment attempts are drawn from the WHOLE regional luminal pool
// (~1e9 cells in a real region), but can only land on the simulated
// patch grid, which covers a sliver of the region's mucosa. Without the
// simulated-area / mucosal-area factor, crypt occupancy saturated at
// >=0.99 four decades below the default reattach_p0.
void test_reattach_area_scaling() {
  const auto arrivals_for_area = [](Real area_m2, Real stool_g_per_day) {
    SimulationConfig cfg = base_cfg();
    cfg.layer3.reattach_p0 = 0.9;
    cfg.layer3.cecum.mucosal_area_m2 = area_m2;
    cfg.layer3.transverse.mucosal_area_m2 = area_m2;
    cfg.layer3.descending.mucosal_area_m2 = area_m2;
    cfg.layer3.stool_g_per_day = stool_g_per_day;
    ColonicChain chain;
    chain.init(cfg);
    for (int i = 0; i < 60; ++i) chain.step(cfg.time.bio_dt);
    assert(chain.ledger_closed());
    Int external = 0;
    for (Int r = 0; r < kRegionCount; ++r) {
      external += chain.region(r).segment.ledger().external_arrivals;
    }
    return external;
  };

  // 40 patches x (300 um)^2 = 3.6e-6 m^2 of simulated mucosa.
  const Real stool = SimulationConfig{}.layer3.stool_g_per_day;
  const Int full = arrivals_for_area(1.0e-9, stool);   // fraction clamps to 1
  const Int sliver = arrivals_for_area(1.0e-3, stool); // ~3.6e-3 of the region
  const Int region = arrivals_for_area(0.10, stool);   // shipped region area

  assert(full > 0);
  assert(full >= sliver);
  assert(sliver >= region);
  // Live knob: covering the shipped region area must cut arrivals by
  // more than an order of magnitude relative to the undiluted arm.
  assert(region * 10 < full);

  // Negative control: an observation-only knob must not move arrivals.
  assert(arrivals_for_area(1.0e-9, 2.0 * stool) == full);
  std::cout << "reattach_area_scaling: arrivals=" << full << '/' << sliver
            << '/' << region << " (area 1e-9/1e-3/0.1 m^2)\n";
}

int main() {
  test_ledger_closure();
  test_order_invariance();
  test_genotype_preserving_reattach();
  test_reattach_area_scaling();
#ifdef GUTIBM_HDF5
  test_checkpoint_roundtrip();
#endif
  test_lumen_exemplar_genotype();
  test_capability_limit_reports_dead_params();
  test_layer3_live_patch_try_deposit_and_closure();
  test_layer3_pulse_recovery_and_checkpoint_mucosal_deaths();
  std::cout << "test_layer3_chain: all tests passed\n";
  return 0;
}
