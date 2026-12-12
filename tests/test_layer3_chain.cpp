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
#include "config_json.h"
#include "error.h"
#include "genotype_test_helpers.h"
#include "input_parser.h"
#include "layer3_config.h"
#include "lumen.h"
#include "mechanism_capability.h"
#include "mucin_diffusivity.h"
#include "path_utils.h"
#include "plasmid.h"
#include "segment.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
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

  const Real expected_ret = mucin_diffusivity::charge_retardation(
      PlasmidLibrary::find("ColE1")->cluster.pI,
      cfg.fixes.bacteriocin.mucin_charge.ph);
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

// ── Decoupled luminal scalar mixing (scalar_mix_h) ───────────────────
// Exercises graded sensitivity across scalar_mix_h (0.25x, 1.0x, 2.0x,
// 4.0x transit_h), bit-identical coupled default (scalar_mix_h == 0.0)
// vs explicit scalar_mix_h == transit_h, bounds/ledger closure, negative
// control (stool_g_per_day), and ConfigError on negative scalar_mix_h.
void test_scalar_mix_decoupling() {
  struct MixOutcome {
    Real lumen_cells = 0.0;
    Real stool_exports = 0.0;
    Real stool_cfu_per_g = 0.0;
    Real desc_carbon = 0.0;
    uint64_t fingerprint = 0;
  };

  const auto run_mix = [](Real mix_scale, Real stool_g_per_day) -> MixOutcome {
    SimulationConfig cfg = base_cfg();
    cfg.layer3.purge_at_s = -1.0;
    cfg.layer3.hapc_rate_per_day = 0.0;
    cfg.layer3.stool_g_per_day = stool_g_per_day;
    cfg.layer3.cecum.transit_h = 2.0;
    cfg.layer3.transverse.transit_h = 1.5;
    cfg.layer3.descending.transit_h = 2.0;
    cfg.layer3.cecum.lumen_volume_L = 0.01;
    cfg.layer3.transverse.lumen_volume_L = 0.01;
    cfg.layer3.descending.lumen_volume_L = 0.01;
    cfg.layer3.cecum.mucosal_area_m2 = 0.10;
    cfg.layer3.transverse.mucosal_area_m2 = 0.10;
    cfg.layer3.descending.mucosal_area_m2 = 0.10;
    cfg.layer3.lumen_seed_cells = 5.0e7;
    if (mix_scale > 0.0) {
      cfg.layer3.cecum.scalar_mix_h = mix_scale * cfg.layer3.cecum.transit_h;
      cfg.layer3.transverse.scalar_mix_h =
          mix_scale * cfg.layer3.transverse.transit_h;
      cfg.layer3.descending.scalar_mix_h =
          mix_scale * cfg.layer3.descending.transit_h;
    }

    ColonicChain chain;
    chain.init(cfg);
    for (int i = 0; i < 480; ++i) {
      chain.step(cfg.time.bio_dt);
      assert(chain.termination_cause() == TerminationCause::IncompleteUnknown);
      assert(chain.ledger_closed());
    }

    MixOutcome out;
    for (Int r = 0; r < kRegionCount; ++r) {
      const auto& lum = chain.region(r).lumen;
      assert(std::isfinite(lum.total_cells()) && lum.total_cells() >= 0.0);
      assert(std::isfinite(lum.scalars().carbon_mol_m3) &&
             lum.scalars().carbon_mol_m3 >= 0.0);
      assert(std::isfinite(lum.scalars().acetate_mol_m3) &&
             lum.scalars().acetate_mol_m3 >= 0.0);
      out.lumen_cells += lum.total_cells();
    }
    out.stool_exports = chain.ledger().stool_exports;
    out.stool_cfu_per_g = chain.stool_cfu_per_g();
    out.desc_carbon = chain.region(2).lumen.scalars().carbon_mol_m3;
    out.fingerprint = chain.fingerprint();
    assert(std::isfinite(out.stool_exports) && out.stool_exports > 0.0);
    return out;
  };

  const Real stool = SimulationConfig{}.layer3.stool_g_per_day;
  const MixOutcome fast = run_mix(0.25, stool);
  const MixOutcome coupled_default = run_mix(0.0, stool);
  const MixOutcome explicit_1x = run_mix(1.0, stool);
  const MixOutcome slow_2x = run_mix(2.0, stool);
  const MixOutcome slow_4x = run_mix(4.0, stool);

  // Coupled default (0.0) must be bit-identical to explicit scalar_mix_h == transit_h.
  assert(coupled_default.fingerprint == explicit_1x.fingerprint);
  assert(std::abs(coupled_default.lumen_cells - explicit_1x.lumen_cells) < 1e-6);
  assert(std::abs(coupled_default.stool_exports - explicit_1x.stool_exports) < 1e-6);

  // Graded monotonic sensitivity: faster scalar mixing increases carbon supply,
  // raising both luminal biomass stock and cumulative stool exports.
  assert(fast.lumen_cells > coupled_default.lumen_cells);
  assert(coupled_default.lumen_cells > slow_2x.lumen_cells);
  assert(slow_2x.lumen_cells > slow_4x.lumen_cells);
  assert(fast.lumen_cells > 1.5 * coupled_default.lumen_cells);
  assert(coupled_default.lumen_cells > 1.5 * slow_4x.lumen_cells);

  assert(fast.stool_exports > coupled_default.stool_exports);
  assert(coupled_default.stool_exports > slow_2x.stool_exports);
  assert(slow_2x.stool_exports > slow_4x.stool_exports);

  // Negative control: stool_g_per_day is observation-only and must not move
  // luminal stock or raw stool exports (only stool_cfu_per_g scales inversely).
  const MixOutcome double_stool = run_mix(0.25, 2.0 * stool);
  assert(double_stool.fingerprint == fast.fingerprint);
  assert(std::abs(double_stool.lumen_cells - fast.lumen_cells) < 1e-6);
  assert(std::abs(double_stool.stool_exports - fast.stool_exports) < 1e-6);
  assert(std::abs(double_stool.stool_cfu_per_g * 2.0 - fast.stool_cfu_per_g) <=
         1e-6 * fast.stool_cfu_per_g);

  // Invalid negative scalar_mix_h must throw ConfigError.
  SimulationConfig bad = base_cfg();
  bad.layer3.cecum.scalar_mix_h = -0.25;
  bool threw = false;
  try {
    ColonicChain chain;
    chain.init(bad);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);

  std::cout << "scalar_mix_decoupling: lumen=" << fast.lumen_cells << '/'
            << coupled_default.lumen_cells << '/' << slow_2x.lumen_cells << '/'
            << slow_4x.lumen_cells << " (0.25x/1x/2x/4x)\n";
}

// ── Host transit / volume / stool-mass consistency provenance ──────────
// Verifies that provenance records host_scale_consistency and flags
// mixed-host configurations (e.g. murine transit with human lumen volume
// and stool mass) while leaving consistent host parameterizations clean.
void test_host_scale_consistency_provenance() {
  const auto run_and_read_prov = [](Real transit_cecum, Real transit_trans,
                                    Real transit_desc, Real vol_cecum,
                                    Real vol_trans, Real vol_desc,
                                    Real area_each, Real stool_g) {
    const std::string prov_path = secure_temp_file("gutibm_l3_prov");
    SimulationConfig cfg = base_cfg();
    cfg.time.total_time = 120.0;
    cfg.layer3.purge_at_s = -1.0;
    cfg.layer3.hapc_rate_per_day = 0.0;
    cfg.layer3.stool_g_per_day = stool_g;
    cfg.layer3.cecum.transit_h = transit_cecum;
    cfg.layer3.transverse.transit_h = transit_trans;
    cfg.layer3.descending.transit_h = transit_desc;
    cfg.layer3.cecum.lumen_volume_L = vol_cecum;
    cfg.layer3.transverse.lumen_volume_L = vol_trans;
    cfg.layer3.descending.lumen_volume_L = vol_desc;
    cfg.layer3.cecum.mucosal_area_m2 = area_each;
    cfg.layer3.transverse.mucosal_area_m2 = area_each;
    cfg.layer3.descending.mucosal_area_m2 = area_each;
    cfg.layer3.provenance_file = prov_path;

    ColonicChain chain;
    chain.init(cfg);
    assert(chain.run() == 0);
    std::ifstream in(prov_path);
    std::ostringstream ss;
    ss << in.rdbuf();
    std::remove(prov_path.c_str());
    return ss.str();
  };

  // Consistent human defaults: descending outflow 720 g/d vs 128 g/d -> ratio 5.625.
  const std::string human_prov =
      run_and_read_prov(12.0, 8.0, 10.0, 0.40, 0.35, 0.30, 0.10, 128.0);
  assert(human_prov.find("\"host_scale_consistency\"") != std::string::npos);
  assert(human_prov.find("\"scalar_mix_h\"") != std::string::npos);
  assert(human_prov.find("\"host_scale_warning\": false") != std::string::npos);

  // Mixed-host mismatch (murine transit 1/1.5/1.5 h + human 0.30 L & 128 g/d):
  // implied descending outflow 4800 g/d -> ratio 37.5 (> 20) triggers warning.
  const std::string mixed_prov =
      run_and_read_prov(1.0, 1.5, 1.5, 0.40, 0.35, 0.30, 0.10, 128.0);
  assert(mixed_prov.find("\"host_scale_warning\": true") != std::string::npos);

  // Consistent murine scale (0.0004/0.0003/0.0003 L, 1/1.5/1.5 h, 1.0 g/d):
  // implied descending outflow 4.8 g/d -> ratio 4.8 (clean).
  const std::string murine_prov = run_and_read_prov(
      1.0, 1.5, 1.5, 0.0004, 0.0003, 0.0003, 4.2e-4, 1.0);
  assert(murine_prov.find("\"host_scale_warning\": false") !=
         std::string::npos);

  std::cout << "host_scale_consistency_provenance: human/murine clean, "
               "mixed-host flagged\n";
}

// ── Reattachment above INT32_MAX (~2.15e9) luminal lineage count ───────
// Regression guard for int32_t overflow UB in LumenCompartment::compute:
// realistic cecal luminal stocks (~2.55e9 cells) exceed INT32_MAX, so
// static_cast<Int>(resident) previously wrapped to INT32_MIN and silently
// zeroed out reattachment. Verifies graded monotonic reattachment across
// 1e9, 3e9, and 1e10 cells, a p0=0 negative control, and chain ledger closure.
void test_reattach_above_int32_max() {
  const auto total_attempts = [](Real seed_cells, Real p0) {
    SimulationConfig cfg = base_cfg();
    cfg.layer3.reattach_p0 = p0;
    cfg.layer3.cecum.transit_h = 12.0;
    cfg.layer3.cecum.lumen_volume_L = 0.40;
    cfg.layer3.cecum.mucosal_area_m2 = 0.10;
    Agent exemplar = Agent::create_default(1, 1, Vec3{0.0, 0.0, 0.0}, 5.0e-4);
    exemplar.genome.lineage_id = kSeedLineageTag;
    LumenCompartment lum;
    lum.init(cfg.layer3.cecum, {exemplar}, seed_cells);
    const LumenPhysio physio;
    const LuminalScalars inflow{physio.diet_carbon_mol_m3, 0.0};
    Int attempts = 0;
    for (int step = 0; step < 20; ++step) {
      const LumenStepPlan plan = lum.compute(
          60.0, cfg.layer3.cecum, cfg.layer3, physio, inflow, 0.1, 1.8e-4,
          step, 0, 20261201ULL);
      for (const auto& [id, n] : plan.reattach_events) {
        (void)id;
        assert(n > 0);
        attempts += n;
      }
    }
    return attempts;
  };

  const Int a_1e9 = total_attempts(1.0e9, 0.05);
  const Int a_3e9 = total_attempts(3.0e9, 0.05);
  const Int a_1e10 = total_attempts(1.0e10, 0.05);
  const Int a_zero = total_attempts(1.0e10, 0.0);

  assert(a_1e9 > 0);
  assert(a_3e9 > a_1e9);
  assert(a_1e10 > a_3e9);
  assert(a_1e10 > 5 * a_1e9);
  assert(a_zero == 0);

  // Full ColonicChain step with >INT32_MAX luminal seed must deliver
  // external arrivals and preserve exact ledger closure.
  SimulationConfig cfg = base_cfg();
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer3.purge_at_s = -1.0;
  cfg.layer3.hapc_rate_per_day = 0.0;
  cfg.layer3.reattach_p0 = 0.05;
  cfg.layer3.cecum.transit_h = 12.0;
  cfg.layer3.transverse.transit_h = 8.0;
  cfg.layer3.descending.transit_h = 10.0;
  cfg.layer3.cecum.mucosal_area_m2 = 0.10;
  cfg.layer3.transverse.mucosal_area_m2 = 0.10;
  cfg.layer3.descending.mucosal_area_m2 = 0.10;
  cfg.layer3.lumen_seed_cells = 3.0e9;

  ColonicChain chain;
  chain.init(cfg);
  for (int i = 0; i < 20; ++i) {
    chain.step(cfg.time.bio_dt);
    assert(chain.ledger_closed());
  }
  assert(chain.region(0).segment.ledger().external_arrivals > 0);

  std::cout << "reattach_above_int32_max: attempts=" << a_1e9 << '/'
            << a_3e9 << '/' << a_1e10 << " (1e9/3e9/1e10), cecum_ext="
            << chain.region(0).segment.ledger().external_arrivals << '\n';
}

static Real p3_lumen_growth_after(Real bg_scfa, Real ki, Real maint_rate,
                                  Real& final_carbon) {
  Layer3Config global;
  Layer3RegionConfig rc;
  rc.transit_h = 12.0;
  rc.lumen_volume_L = 0.203;
  rc.ph = 6.0;
  rc.lumen_carbon_mol_m3 = 0.02;
  rc.background_scfa_mol_m3 = bg_scfa;
  LumenPhysio p;
  p.acid_inhibition_ki = ki;
  p.carbon_maintenance_rate = maint_rate;
  Agent a{};
  a.identity.tag = 1;
  a.genome.lineage_id = 1;
  a.mu_max = 5.0e-4;
  a.biomass = 1.0e-15;
  LumenCompartment l;
  l.init(rc, {a}, 1.0e9);
  LuminalScalars upstream{rc.lumen_carbon_mol_m3, 0.0};
  for (int step = 0; step < 30; ++step) {
    const LumenStepPlan plan = l.compute(
        60.0, rc, global, p, upstream, 0.0, 0.0, step, 0, 12345);
    l.apply(plan, nullptr, 1.0, {});
  }
  final_carbon = l.scalars().carbon_mol_m3;
  return l.total_cells();
}

static std::pair<Real, Real> p3_run_murine(bool scale_exit) {
  SimulationConfig cfg = base_cfg();
  apply_layer3_host_preset(cfg.layer3, "murine_consistent");
  cfg.layer3.scale_pool_exit_by_area_fraction = scale_exit;
  cfg.layer3.n_patches_per_region = 16;
  cfg.layer3.lumen_seed_cells = 0.0;
  cfg.layer3.purge_at_s = -1.0;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.contraction_rate_per_min = 0.5;
  cfg.layer2.transit_half_life_s = 300.0;
  ColonicChain chain;
  chain.init(cfg);
  for (int i = 0; i < 60; ++i) {
    chain.step(cfg.time.bio_dt);
    assert(chain.ledger_closed());
  }
  return {chain.region(0).lumen.total_cells() +
              chain.region(1).lumen.total_cells() +
              chain.region(2).lumen.total_cells(),
          chain.ledger().mucosal_exit_upscale};
}

void test_phase3_locked_defaults_and_presets() {
  // P3-1, P3-3, P3-4, P3-5 locked defaults check.
  const SimulationConfig def = InputParser::default_config();
  assert(std::abs(def.layer3.reattach_p0 - 5.0e-4) < 1e-12);
  assert(std::abs(def.fixes.metabolism.yield_carbon - 3.18) < 1e-12);
  assert(std::abs(def.fixes.metabolism.acid_inhibition_Ki - 2.0) < 1e-12);
  assert(std::abs(def.layer3.cecum.background_scfa_mol_m3 - 125.0) < 1e-12);
  assert(std::abs(def.layer3.transverse.background_scfa_mol_m3 - 100.0) < 1e-12);
  assert(std::abs(def.layer3.descending.background_scfa_mol_m3 - 80.0) < 1e-12);
  assert(std::abs(def.layer3.lumen_carbon_maintenance_rate - 2.1e-5) < 1e-12);
  assert(std::abs(def.layer3.lumen_anaerobic_maintenance_factor - 5.5) < 1e-12);
  assert(def.layer3.host_preset == "human_mri");
  assert(!def.layer3.scale_pool_exit_by_area_fraction);

  LumenPhysio physio;
  assert(std::abs(physio.yield_carbon - def.fixes.metabolism.yield_carbon) < 1e-12);
  assert(std::abs(physio.acid_inhibition_ki - def.fixes.metabolism.acid_inhibition_Ki) < 1e-12);
  assert(std::abs(physio.carbon_maintenance_rate - 2.1e-5) < 1e-12);
  assert(std::abs(physio.anaerobic_maintenance_factor - 5.5) < 1e-12);

  // P3-5/ADV-013: registry contains human, murine, rat, and porcine
  // consistent presets, all with host_scale_warning == false.
  assert(layer3_host_presets().size() >= 4);
  for (const char* preset_name :
       {"human_mri", "murine_consistent", "rat_consistent",
        "porcine_consistent"}) {
    const Layer3HostPreset* p = find_layer3_host_preset(preset_name);
    assert(p != nullptr);
    SimulationConfig pcfg = InputParser::default_config();
    assert(InputParser::apply_flat_key(pcfg, "layer3.enabled", "true"));
    assert(InputParser::apply_flat_key(pcfg, "layer3.host_preset", preset_name));
    InputParser::finalize_config(pcfg);
    assert(pcfg.layer3.host_preset == preset_name);
    const std::vector<Layer3RegionConfig> regs = {
        pcfg.layer3.cecum, pcfg.layer3.transverse, pcfg.layer3.descending};
    const HostScaleConsistency hsc =
        compute_host_scale_consistency(regs, pcfg.layer3.stool_g_per_day);
    assert(!hsc.host_scale_warning);
    assert(hsc.hydraulic_to_stool_ratio >= 0.2 &&
           hsc.hydraulic_to_stool_ratio <= 20.0);
  }
  // ADV-018 locked human gross-area split: 0.30 m^2 total, distributed
  // 29.1% / 32.7% / 38.3% across the three Layer-3 regions.
  {
    SimulationConfig human = InputParser::default_config();
    // The parser materializes its labelled human_mri default before any
    // user keys are applied; applying the same preset again is idempotent.
    assert(std::abs(human.layer3.cecum.mucosal_area_m2 - 0.087) < 1e-12);
    assert(std::abs(human.layer3.transverse.mucosal_area_m2 - 0.098) < 1e-12);
    assert(std::abs(human.layer3.descending.mucosal_area_m2 - 0.115) < 1e-12);
    const Real total_area = human.layer3.cecum.mucosal_area_m2 +
                            human.layer3.transverse.mucosal_area_m2 +
                            human.layer3.descending.mucosal_area_m2;
    assert(std::abs(total_area - 0.30) < 1e-12);
    assert(std::abs(human.layer3.cecum.mucus_accessibility - 0.90) < 1e-12);
    assert(std::abs(human.layer3.transverse.mucus_accessibility - 0.70) < 1e-12);
    assert(std::abs(human.layer3.descending.mucus_accessibility - 0.05) < 1e-12);
    apply_layer3_host_preset(human.layer3, "human_mri");
    assert(std::abs(human.layer3.cecum.mucosal_area_m2 - 0.087) < 1e-12);
    assert(std::abs(human.layer3.cecum.mucus_accessibility - 0.90) < 1e-12);
  }

  // ADV-013 locked rat tuple and hydraulic consistency. The numerical tuple
  // is the primary-specification acceptance value, not a fitted constant.
  {
    const Layer3HostPreset* rat = find_layer3_host_preset("rat_consistent");
    assert(rat != nullptr);
    assert(std::abs(rat->cecum_transit_h - 9.5) < 1e-12);
    assert(std::abs(rat->transverse_transit_h - 3.5) < 1e-12);
    assert(std::abs(rat->descending_transit_h - 2.5) < 1e-12);
    assert(std::abs(rat->cecum_lumen_volume_L - 2.8e-3) < 1e-15);
    assert(std::abs(rat->transverse_lumen_volume_L - 0.7e-3) < 1e-15);
    assert(std::abs(rat->descending_lumen_volume_L - 0.7e-3) < 1e-15);
    assert(std::abs(rat->cecum_mucosal_area_m2 - 3.45e-3) < 1e-15);
    assert(std::abs(rat->transverse_mucosal_area_m2 - 2.25e-3) < 1e-15);
    assert(std::abs(rat->descending_mucosal_area_m2 - 2.40e-3) < 1e-15);
    assert(std::abs(rat->stool_g_per_day - 12.0) < 1e-12);
    assert(rat->scale_pool_exit_by_area_fraction);

    SimulationConfig rat_cfg = InputParser::default_config();
    apply_layer3_host_preset(rat_cfg.layer3, "rat_consistent");
    const std::vector<Layer3RegionConfig> regs = {
        rat_cfg.layer3.cecum, rat_cfg.layer3.transverse,
        rat_cfg.layer3.descending};
    const HostScaleConsistency hsc = compute_host_scale_consistency(
        regs, rat_cfg.layer3.stool_g_per_day);
    assert(!hsc.host_scale_warning);
    assert(std::abs(hsc.hydraulic_to_stool_ratio - 0.560) < 1e-9);
    assert(std::abs(rat_cfg.layer3.cecum.mucus_accessibility - 0.90) < 1e-12);
    assert(std::abs(rat_cfg.layer3.transverse.mucus_accessibility - 0.70) < 1e-12);
    assert(std::abs(rat_cfg.layer3.descending.mucus_accessibility - 0.05) < 1e-12);
    assert(std::abs(rat_cfg.layer3.cecum.background_scfa_mol_m3 - 63.3) <
           1e-12);
    assert(std::abs(rat_cfg.layer3.transverse.background_scfa_mol_m3 - 50.0) <
           1e-12);
    assert(std::abs(rat_cfg.layer3.descending.background_scfa_mol_m3 - 40.0) <
           1e-12);
  }

  // ADV-024 streptomycin-SPF cohort separation: the murine geometry preset
  // carries the same normalized axial accessibility shape, while the cohort
  // table supplies the lower measured SCFA background.
  {
    SimulationConfig murine_cfg = InputParser::default_config();
    apply_layer3_host_preset(murine_cfg.layer3, "murine_consistent");
    assert(std::abs(murine_cfg.layer3.cecum.mucus_accessibility - 0.90) <
           1e-12);
    assert(std::abs(murine_cfg.layer3.transverse.mucus_accessibility - 0.70) <
           1e-12);
    assert(std::abs(murine_cfg.layer3.descending.mucus_accessibility - 0.05) <
           1e-12);
    assert(std::abs(murine_cfg.layer3.cecum.background_scfa_mol_m3 - 15.8) <
           1e-12);
    assert(std::abs(murine_cfg.layer3.transverse.background_scfa_mol_m3 - 12.0) <
           1e-12);
    assert(std::abs(murine_cfg.layer3.descending.background_scfa_mol_m3 - 10.0) <
           1e-12);
  }

  assert(find_layer3_host_preset("nonexistent_host") == nullptr);
  bool threw_unknown = false;
  try {
    SimulationConfig bad = InputParser::default_config();
    (void)InputParser::apply_flat_key(bad, "layer3.host_preset", "nonexistent_host");
  } catch (const ConfigError&) {
    threw_unknown = true;
  }
  assert(threw_unknown);

  // JSON key-order invariance: host_preset appearing after a regional override
  // must not clobber the explicit override.
  {
    SimulationConfig parsed = InputParser::default_config();
    const std::string doc =
        "{\n"
        "  \"layer3\": {\n"
        "    \"cecum_transit_h\": 6.25,\n"
        "    \"host_preset\": \"murine_consistent\"\n"
        "  }\n"
        "}\n";
    assert(ConfigJson::parse_document(parsed, doc));
    assert(parsed.layer3.host_preset == "murine_consistent");
    assert(std::abs(parsed.layer3.cecum.transit_h - 6.25) < 1e-12);
    assert(std::abs(parsed.layer3.transverse.transit_h - 2.0) < 1e-12);
    assert(parsed.layer3.scale_pool_exit_by_area_fraction);
  }

  // Inconsistent mixed-host geometry triggers host_scale_warning = true.
  {
    SimulationConfig mixed = InputParser::default_config();
    assert(InputParser::apply_flat_key(mixed, "layer3.host_preset", "human_mri"));
    assert(InputParser::apply_flat_key(mixed, "layer3.stool_g_per_day", "1.0"));
    const std::vector<Layer3RegionConfig> regs = {
        mixed.layer3.cecum, mixed.layer3.transverse, mixed.layer3.descending};
    const HostScaleConsistency hsc =
        compute_host_scale_consistency(regs, mixed.layer3.stool_g_per_day);
    assert(hsc.host_scale_warning);
  }

  // P3-4: Graded sensitivity of luminal growth to acid_inhibition_Ki (1.0-2.5 mM),
  // regional background SCFA (0 vs 125 mM), and anaerobic carbon maintenance.
  Real c_no_scfa = 0.0;
  Real c_bg_scfa = 0.0;
  Real c_ki_low = 0.0;
  Real c_ki_high = 0.0;
  Real c_no_maint = 0.0;
  Real c_with_maint = 0.0;
  const Real n_no_scfa = p3_lumen_growth_after(0.0, 2.0, 0.0, c_no_scfa);
  const Real n_bg_scfa = p3_lumen_growth_after(125.0, 2.0, 0.0, c_bg_scfa);
  const Real n_ki_low = p3_lumen_growth_after(125.0, 1.0, 0.0, c_ki_low);
  const Real n_ki_high = p3_lumen_growth_after(125.0, 2.5, 0.0, c_ki_high);
  (void)p3_lumen_growth_after(125.0, 2.0, 0.0, c_no_maint);
  (void)p3_lumen_growth_after(125.0, 2.0, 2.1e-5, c_with_maint);
  assert(n_bg_scfa < n_no_scfa);
  assert(n_ki_low < n_ki_high);
  assert(c_with_maint < c_no_maint);

  // Carbon-budget conservation: when maintenance exhausts available luminal
  // carbon, planned births must be capped to 0 (never unfunded growth).
  {
    Layer3Config global;
    Layer3RegionConfig rc;
    rc.transit_h = 12.0;
    rc.lumen_volume_L = 0.001;
    rc.ph = 7.0;
    rc.lumen_carbon_mol_m3 = 1.0e-4;
    rc.background_scfa_mol_m3 = 0.0;
    LumenPhysio p;
    p.carbon_maintenance_rate = 1.0e-2;
    Agent a{};
    a.identity.tag = 1;
    a.genome.lineage_id = 1;
    a.mu_max = 5.0e-4;
    a.biomass = 1.0e-15;
    LumenCompartment l;
    l.init(rc, {a}, 1.0e12);
    const LumenStepPlan plan = l.compute(
        60.0, rc, global, p, {rc.lumen_carbon_mol_m3, 0.0},
        0.0, 0.0, 0, 0, 12345);
    assert(plan.births == 0.0);
    assert(plan.scalars.carbon_mol_m3 == 0.0);
  }

  // P3-5: murine_consistent 1/area_fraction scaling on pool_exit_sink ->
  // lumen.add_cells amplifies luminal seeding while closing the chain ledger.
  const auto [murine_unscaled_cells, murine_unscaled_up] = p3_run_murine(false);
  const auto [murine_scaled_cells, murine_scaled_up] = p3_run_murine(true);
  assert(murine_unscaled_up == 0.0);
  assert(murine_scaled_up > 0.0);
  assert(murine_scaled_cells > murine_unscaled_cells * 10.0);

  // Porcine stays at the neutral legacy accessibility point until a direct
  // porcine proximal/distal mucus-penetrability measurement is sourced.
  {
    SimulationConfig porcine_cfg = InputParser::default_config();
    apply_layer3_host_preset(porcine_cfg.layer3, "porcine_consistent");
    assert(std::abs(porcine_cfg.layer3.cecum.mucus_accessibility - 0.50) <
           1e-12);
    assert(std::abs(porcine_cfg.layer3.transverse.mucus_accessibility - 0.50) <
           1e-12);
    assert(std::abs(porcine_cfg.layer3.descending.mucus_accessibility - 0.50) <
           1e-12);
  }

  // Invalid Layer-2 probability inputs must fail before any accessibility
  // coupling or clamping can launder them into valid effective probabilities.
  const auto expect_invalid_layer2_probability = [](auto mutate) {
    SimulationConfig bad = base_cfg();
    mutate(bad);
    bool threw = false;
    try {
      ColonicChain chain;
      chain.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  };
  expect_invalid_layer2_probability(
      [](SimulationConfig& bad) { bad.layer2.establish_prob_single = 1.2; });
  expect_invalid_layer2_probability(
      [](SimulationConfig& bad) { bad.layer2.reattach_prob_per_transit = -0.1; });
  expect_invalid_layer2_probability(
      [](SimulationConfig& bad) { bad.layer2.crypt.disruption_prob = 1.2; });

#ifdef GUTIBM_HDF5
  // Verify murine_consistent checkpoint/restore preserves exit_upscale closure.
  {
    const std::string ckpt = secure_temp_file("gutibm_l3_murine_upscale");
    SimulationConfig cfg = base_cfg();
    apply_layer3_host_preset(cfg.layer3, "murine_consistent");
    cfg.layer3.n_patches_per_region = 16;
    cfg.layer3.lumen_seed_cells = 0.0;
    cfg.layer3.purge_at_s = -1.0;
    cfg.layer2.initial_patch_fraction = 1.0;
    cfg.layer2.initial_founder_cells = 20;
    cfg.layer2.transit_half_life_s = 300.0;

    ColonicChain a;
    a.init(cfg);
    for (int i = 0; i < 30; ++i) a.step(cfg.time.bio_dt);
    assert(a.ledger().mucosal_exit_upscale > 0.0);
    assert(a.ledger_closed());
    a.write_checkpoint(ckpt);

    ColonicChain b;
    b.init_from_checkpoint(cfg, ckpt);
    assert(b.ledger_closed());
    assert(std::abs(b.ledger().mucosal_exit_upscale -
                    a.ledger().mucosal_exit_upscale) < 1e-6);
    for (int i = 0; i < 15; ++i) {
      a.step(cfg.time.bio_dt);
      b.step(cfg.time.bio_dt);
      assert(b.ledger_closed());
    }
    assert(std::abs(a.ledger().mucosal_exit_upscale -
                    b.ledger().mucosal_exit_upscale) < 1e-6);
    std::remove(ckpt.c_str());
  }
#endif

  std::cout << "phase3_locked_defaults_and_presets: murine_cells="
            << murine_unscaled_cells << "->" << murine_scaled_cells
            << " upscale=" << murine_scaled_up << '\n';
}

int main() {
  test_ledger_closure();
  test_order_invariance();
  test_genotype_preserving_reattach();
  test_reattach_area_scaling();
  test_reattach_above_int32_max();
  test_scalar_mix_decoupling();
  test_host_scale_consistency_provenance();
  test_phase3_locked_defaults_and_presets();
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
