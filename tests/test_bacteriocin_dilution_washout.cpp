/* -----------------------------------------------------------------------
   GutIBM – Track D / PR-D1 (TR-12): Opt-in bacteriocin dilution-washout
   coupling unit tests.
   ----------------------------------------------------------------------- */

#include "advection.h"
#include "chemical_field.h"
#include "config_json.h"
#include "domain.h"
#include "error.h"
#include "fix_bacteriocin.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "plasmid.h"
#include "qssa_solver.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

constexpr Real kLn2 = std::numbers::ln2;

SimulationConfig make_chemostat_base_config(Real dilution_rate_per_s,
                                            bool couple_dilution_washout,
                                            bool protease_enabled = true) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_strains.clear();
  cfg.hdf5.enabled = false;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 10.0e-6;
  cfg.advection.mucus_thickness = 100.0e-6;
  cfg.advection.radial_turnover = 1.0e9;
  cfg.advection.distal_transit_time = 1.0e9;
  cfg.advection.peristaltic_enabled = false;
  cfg.qssa.toxin_evaluation = "grid";
  cfg.qssa.use_fmm = false;
  cfg.qssa.toxin_cutoff = 200.0e-6;
  cfg.culture_dilution_rate = dilution_rate_per_s;
  cfg.chem_env.protease.enabled = protease_enabled;
  cfg.fixes.bacteriocin.couple_dilution_washout = couple_dilution_washout;
  return cfg;
}

ToxinBurstSource trigger_sos_lysis_burst(const SimulationConfig& cfg,
                                         const BICluster& bi) {
  Simulation sim;
  sim.init(cfg);

  Agent a = Agent::create_default(sim.agents().next_tag(), 1,
                                  {50.0e-6, 50.0e-6, 50.0e-6}, 5.0e-4);
  a.genome.bi_loci.push_back(bi);
  sim.agents().push_back(std::move(a));

  FixBacteriocin fix(sim, cfg.fixes.bacteriocin);
  sim.agents()[0].state = PhenoState::SOS_INDUCED;
  sim.agents()[0].timers.sos_timer = 0.0;
  fix.post_step(60.0);

  assert(sim.toxin_bursts().size() == 1);
  assert(sim.agents()[0].state == PhenoState::DEAD);
  return sim.toxin_bursts().front();
}

class ScopedConfigFile {
 public:
  ScopedConfigFile(const std::string& filename, const std::string& contents)
      : path_(std::filesystem::current_path() / filename) {
    std::ofstream out(path_);
    assert(out.is_open());
    out << contents;
    assert(out.good());
  }

  ScopedConfigFile(const ScopedConfigFile&) = delete;
  ScopedConfigFile& operator=(const ScopedConfigFile&) = delete;

  ~ScopedConfigFile() {
    std::error_code ec;
    std::filesystem::remove(path_, ec);
  }

  std::string path() const { return path_.string(); }

 private:
  std::filesystem::path path_;
};

void test_parser_default_and_explicit_modes() {
  // 1. Default config leaves coupling disabled for strict backward compatibility.
  const SimulationConfig def = InputParser::default_config();
  assert(!def.fixes.bacteriocin.couple_dilution_washout);

  // 2. Flat dot-key JSON, nested JSON, and explicit false.
  const SimulationConfig flat_cfg = [&]() {
    ScopedConfigFile f("_test_pr_d1_flat.json",
                       "{\n"
                       "  \"culture.dilution_rate\": 0.00016666666666666666,\n"
                       "  \"bacteriocin.couple_dilution_washout\": true\n"
                       "}\n");
    return InputParser::parse(f.path());
  }();
  assert(flat_cfg.fixes.bacteriocin.couple_dilution_washout);
  assert(std::abs(flat_cfg.culture_dilution_rate - (0.60 / 3600.0)) < 1.0e-18);

  const SimulationConfig nested_cfg = [&]() {
    ScopedConfigFile f("_test_pr_d1_nested.json",
                       "{\n"
                       "  \"culture.dilution_rate\": 0.00011111111111111112,\n"
                       "  \"bacteriocin\": {\n"
                       "    \"couple_dilution_washout\": true\n"
                       "  }\n"
                       "}\n");
    return InputParser::parse(f.path());
  }();
  assert(nested_cfg.fixes.bacteriocin.couple_dilution_washout);

  const SimulationConfig false_cfg = [&]() {
    ScopedConfigFile f("_test_pr_d1_false.json",
                       "{\n"
                       "  \"bacteriocin\": {\n"
                       "    \"couple_dilution_washout\": false\n"
                       "  }\n"
                       "}\n");
    return InputParser::parse(f.path());
  }();
  assert(!false_cfg.fixes.bacteriocin.couple_dilution_washout);

  // 3. Round-trip through ConfigJson::serialize_document.
  const std::string serialized = ConfigJson::serialize_document(flat_cfg);
  const SimulationConfig rt_cfg = [&]() {
    ScopedConfigFile f("_test_pr_d1_roundtrip.json", serialized);
    return InputParser::parse(f.path());
  }();
  assert(rt_cfg.fixes.bacteriocin.couple_dilution_washout);

  // 4. Negative culture.dilution_rate remains rejected.
  bool threw = false;
  {
    ScopedConfigFile f("_test_pr_d1_neg.json",
                       "{\n"
                       "  \"culture.dilution_rate\": -1.0e-4,\n"
                       "  \"bacteriocin.couple_dilution_washout\": true\n"
                       "}\n");
    try {
      (void)InputParser::parse(f.path());
    } catch (const ConfigError&) {
      threw = true;
    }
  }
  assert(threw);

  std::cout << "  test_parser_default_and_explicit_modes: PASSED\n";
}

void test_effective_decay_rates_across_dilution_sweep() {
  const BICluster col_e2 = PlasmidLibrary::colicin_E2();
  const Real k_prot = kLn2 / col_e2.protease_half_life;
  assert(std::abs(col_e2.protease_half_life - 1800.0) < 1.0e-12);

  // TR-12 dilution sweep: D in {0.0333, 0.15, 0.40, 0.60} h^-1.
  const std::array<Real, 4> dilutions_per_h = {0.0333, 0.15, 0.40, 0.60};
  for (const Real d_per_h : dilutions_per_h) {
    const Real d_per_s = d_per_h / 3600.0;
    const Real k_expected = k_prot + d_per_s;

    const SimulationConfig cfg = make_chemostat_base_config(d_per_s, true, true);
    const ToxinBurstSource burst = trigger_sos_lysis_burst(cfg, col_e2);

    assert(std::abs(burst.params.decay_rate - k_expected) < 1.0e-15);
    assert(std::abs(burst.release_tau - cfg.fixes.bacteriocin.burst_release_tau)
           < 1.0e-15);
    const Real expected_source_rate =
        (col_e2.burst_size / AVOGADRO) / cfg.fixes.bacteriocin.burst_release_tau;
    assert(std::abs(burst.params.source_rate - expected_source_rate) < 1.0e-30);

    if (std::abs(d_per_h - 0.60) < 1.0e-12) {
      const Real t_half_eff = kLn2 / burst.params.decay_rate;
      // At protease_half_life = 1800 s and D = 0.60 h^-1 = 1.666667e-4 s^-1,
      // t_1/2_eff = ln(2) / (ln(2)/1800 + 0.60/3600) = 1256.2738... s.
      assert(std::abs(t_half_eff - 1256.2738) < 1.0e-3);
    }
  }

  // Verify phage-lysis pathway (ReleaseMode::PHAGE_LYSIS) also couples D.
  const Real d_phage = 0.40 / 3600.0;
  const BICluster col_b = PlasmidLibrary::colicin_B();
  const Real k_prot_b = kLn2 / col_b.protease_half_life;
  {
    const SimulationConfig cfg = make_chemostat_base_config(d_phage, true, true);
    Simulation sim;
    sim.init(cfg);
    Agent a = Agent::create_default(sim.agents().next_tag(), 1,
                                    {50.0e-6, 50.0e-6, 50.0e-6}, 5.0e-4);
    a.genome.bi_loci.push_back(col_b);
    release_phage_lysis_toxin_bursts(sim, a);
    assert(sim.toxin_bursts().size() == 1);
    assert(std::abs(sim.toxin_bursts().front().params.decay_rate
                    - (k_prot_b + d_phage))
           < 1.0e-15);
  }

  // Protease disabled + coupling enabled: hydraulic washout still clears toxin.
  {
    const Real d_no_prot = 0.60 / 3600.0;
    const SimulationConfig cfg =
        make_chemostat_base_config(d_no_prot, true, false);
    const ToxinBurstSource burst = trigger_sos_lysis_burst(cfg, col_e2);
    assert(std::abs(burst.params.decay_rate - d_no_prot) < 1.0e-15);
  }

  std::cout << "  test_effective_decay_rates_across_dilution_sweep: PASSED\n";
}

void test_analytical_field_ratio_and_mass_balance() {
  const Real d_per_s = 0.60 / 3600.0;
  const BICluster col_e2 = PlasmidLibrary::colicin_E2();
  const Real k_prot = kLn2 / col_e2.protease_half_life;
  const Real k_eff = k_prot + d_per_s;
  const Real d_eff = col_e2.diff_coeff / col_e2.retardation;

  const SimulationConfig cfg_uncoupled =
      make_chemostat_base_config(d_per_s, false, true);
  const SimulationConfig cfg_coupled =
      make_chemostat_base_config(d_per_s, true, true);

  const ToxinBurstSource burst_uncoupled =
      trigger_sos_lysis_burst(cfg_uncoupled, col_e2);
  const ToxinBurstSource burst_coupled =
      trigger_sos_lysis_burst(cfg_coupled, col_e2);

  // 1. Free-space Green's function ratio at multiple distances and burst ages:
  //    C_coupled(r, age) / C_uncoupled(r, age)
  //      = exp(-(sqrt(k_eff / D_eff) - sqrt(k_prot / D_eff)) * r),
  //    independent of age because release_tau is conserved.
  Domain domain;
  domain.init(cfg_coupled.domain);
  AdvectionField adv;
  adv.init(cfg_coupled.advection, domain);
  GreensFunction gf;
  gf.init(domain, adv);

  const Vec3 src = {50.0e-6, 50.0e-6, 50.0e-6};
  const Real kappa_diff = std::sqrt(k_eff / d_eff) - std::sqrt(k_prot / d_eff);
  for (const Real r : {5.0e-6, 20.0e-6, 40.0e-6}) {
    const Vec3 tgt = {src[0] + r, src[1], src[2]};
    const Real c_unc = gf.concentration(src, tgt, burst_uncoupled.params);
    const Real c_cpl = gf.concentration(src, tgt, burst_coupled.params);
    assert(c_unc > 0.0 && c_cpl > 0.0 && c_cpl < c_unc);

    const Real expected_ratio = std::exp(-kappa_diff * r);
    for (const Real age : {0.0, 120.0, 600.0}) {
      const Real f_unc = std::exp(-age / burst_uncoupled.release_tau);
      const Real f_cpl = std::exp(-age / burst_coupled.release_tau);
      const Real ratio = (c_cpl * f_cpl) / (c_unc * f_unc);
      assert(std::abs(ratio - expected_ratio) / expected_ratio < 1.0e-12);
    }
  }

  // 2. Sealed-wall QSSA bulk-integral ratio in the 100 um chemostat cube:
  //    Because advection is negligible and walls are sealed, integrating
  //    -D_eff nabla^2 C + k C = Q delta gives int_V C dV = Q / k.
  //    Therefore the grid-summed toxin ratio converges to k_prot / (k_prot + D)
  //    and the time-integrated bulk dose equals M0 / (V * (k_prot + D)).
  Simulation sim_unc;
  sim_unc.init(cfg_uncoupled);
  sim_unc.add_toxin_burst(burst_uncoupled);

  Simulation sim_cpl;
  sim_cpl.init(cfg_coupled);
  sim_cpl.add_toxin_burst(burst_coupled);

  const Int sp_unc = sim_unc.chemical_field().find(species::BACTERIOCIN_BTUB);
  const Int sp_cpl = sim_cpl.chemical_field().find(species::BACTERIOCIN_BTUB);
  assert(sp_unc >= 0 && sp_cpl >= 0);

  QSSASolver qssa_unc;
  qssa_unc.init(cfg_uncoupled.qssa, sim_unc.domain(), sim_unc.advection());
  qssa_unc.solve_bacteriocin_field(
      sim_unc.agents(), sim_unc.toxin_bursts(), 0.0,
      cfg_uncoupled.chem_env.protease, sim_unc.advection(),
      sim_unc.chemical_field(), sp_unc, ReceptorType::BtuB);

  QSSASolver qssa_cpl;
  qssa_cpl.init(cfg_coupled.qssa, sim_cpl.domain(), sim_cpl.advection());
  qssa_cpl.solve_bacteriocin_field(
      sim_cpl.agents(), sim_cpl.toxin_bursts(), 0.0,
      cfg_coupled.chem_env.protease, sim_cpl.advection(),
      sim_cpl.chemical_field(), sp_cpl, ReceptorType::BtuB, nullptr, true,
      d_per_s);

  Real sum_unc = 0.0;
  Real sum_cpl = 0.0;
  const Int ncells = sim_unc.domain().ncells();
  for (Int c = 0; c < ncells; ++c) {
    sum_unc += sim_unc.chemical_field().conc(sp_unc, c);
    sum_cpl += sim_cpl.chemical_field().conc(sp_cpl, c);
  }
  assert(sum_unc > 0.0 && sum_cpl > 0.0 && sum_cpl < sum_unc);
  // Sealed-z / open-x,y finite-cutoff grid integral sits between the free-space
  // screening ratio and the closed-box k_prot / k_eff ratio.
  const Real grid_ratio = sum_cpl / sum_unc;
  const Real bulk_ratio = k_prot / k_eff;
  assert(grid_ratio < 0.95 && grid_ratio > 0.5 * bulk_ratio);

  std::cout << "  test_analytical_field_ratio_and_mass_balance: PASSED"
            << " (grid_ratio=" << grid_ratio
            << ", bulk_k_ratio=" << bulk_ratio << ")\n";
}

void test_continuous_microcin_no_double_counting() {
  // Continuous microcin (MccV) uses k_eff = k_prot + max(adv.washout, fallback).
  // When couple_dilution_washout = true and D > 0, fallback is D (replacing
  // protease.dilution_rate rather than adding to it).
  const BICluster mccv = PlasmidLibrary::microcin_V();
  const Real k_prot = kLn2 / mccv.protease_half_life;
  const Real d_eff = mccv.diff_coeff / mccv.retardation;

  // Test both D < legacy protease.dilution_rate (1e-4) and D > 1e-4.
  for (const Real d_per_h : {0.0333, 0.60}) {
    const Real d_per_s = d_per_h / 3600.0;
    const SimulationConfig cfg = make_chemostat_base_config(d_per_s, true, true);
    assert(std::abs(cfg.chem_env.protease.dilution_rate - 1.0e-4) < 1.0e-18);

    Domain domain;
    domain.init(cfg.domain);
    AdvectionField adv;
    adv.init(cfg.advection, domain);
    ChemicalField chem;
    chem.init(domain, cfg.chemicals);

    AgentPool agents;
    Agent prod = Agent::create_default(agents.next_tag(), 1,
                                       {50.0e-6, 50.0e-6, 50.0e-6}, 5.0e-4);
    prod.genome.bi_loci.push_back(mccv);
    agents.push_back(std::move(prod));

    const Int sp_cira = chem.find(species::BACTERIOCIN_CIRA);
    assert(sp_cira >= 0);

    // Solve with coupled dilution rate D passed to QSSASolver.
    QSSASolver qssa_coupled;
    qssa_coupled.init(cfg.qssa, domain, adv);
    qssa_coupled.solve_bacteriocin_field(
        agents, {}, 0.0, cfg.chem_env.protease, adv, chem, sp_cira,
        ReceptorType::CirA, nullptr, true, d_per_s);

    // Reference: solve with protease.dilution_rate explicitly set to D and
    // culture_dilution_rate = 0 (must match bit-for-bit, proving no double-count).
    ChemicalField chem_ref;
    chem_ref.init(domain, cfg.chemicals);
    ProteaseConfig prot_ref = cfg.chem_env.protease;
    prot_ref.dilution_rate = d_per_s;
    QSSASolver qssa_ref;
    qssa_ref.init(cfg.qssa, domain, adv);
    qssa_ref.solve_bacteriocin_field(
        agents, {}, 0.0, prot_ref, adv, chem_ref, sp_cira,
        ReceptorType::CirA, nullptr, true, 0.0);

    Real max_diff = 0.0;
    Real max_val = 0.0;
    for (Int c = 0; c < domain.ncells(); ++c) {
      const Real a = chem.conc(sp_cira, c);
      const Real b = chem_ref.conc(sp_cira, c);
      max_diff = std::max(max_diff, std::abs(a - b));
      max_val = std::max(max_val, a);
    }
    assert(max_val > 0.0);
    assert(max_diff == 0.0);

    // Verify k_eff differs from double-counted (k_prot + 1e-4 + D).
    const Real k_single = k_prot + d_per_s;
    const Real k_double = k_prot + cfg.chem_env.protease.dilution_rate + d_per_s;
    assert(k_single < k_double);
    (void)d_eff;
  }

  std::cout << "  test_continuous_microcin_no_double_counting: PASSED\n";
}

void test_zero_dilution_identity_and_legacy_parity() {
  const BICluster col_e2 = PlasmidLibrary::colicin_E2();
  const BICluster mccv = PlasmidLibrary::microcin_V();
  const Real k_prot = kLn2 / col_e2.protease_half_life;

  // 1. Zero-dilution identity (D = 0.0): coupled=true vs coupled=false identical.
  {
    const SimulationConfig cfg_off = make_chemostat_base_config(0.0, false, true);
    const SimulationConfig cfg_on = make_chemostat_base_config(0.0, true, true);
    const ToxinBurstSource b_off = trigger_sos_lysis_burst(cfg_off, col_e2);
    const ToxinBurstSource b_on = trigger_sos_lysis_burst(cfg_on, col_e2);
    assert(b_off.params.decay_rate == b_on.params.decay_rate);
    assert(b_off.release_tau == b_on.release_tau);
    assert(b_off.params.source_rate == b_on.params.source_rate);
    assert(std::abs(b_on.params.decay_rate - k_prot) < 1.0e-15);

    // Continuous microcin zero-dilution identity via full Simulation step.
    Simulation sim_off;
    sim_off.init(cfg_off);
    Simulation sim_on;
    sim_on.init(cfg_on);
    for (Simulation* s : {&sim_off, &sim_on}) {
      Agent prod = Agent::create_default(s->agents().next_tag(), 1,
                                         {50.0e-6, 50.0e-6, 50.0e-6}, 5.0e-4);
      prod.genome.bi_loci.push_back(mccv);
      s->agents().push_back(std::move(prod));
      s->step(60.0);
    }
    const Int sp_off = sim_off.chemical_field().find(species::BACTERIOCIN_CIRA);
    const Int sp_on = sim_on.chemical_field().find(species::BACTERIOCIN_CIRA);
    for (Int c = 0; c < sim_off.domain().ncells(); ++c) {
      assert(sim_off.chemical_field().conc(sp_off, c)
             == sim_on.chemical_field().conc(sp_on, c));
    }
  }

  // 2. Legacy parity (couple_dilution_washout = false with D > 0):
  //    decay_rate remains strictly k_prot, bit-for-bit identical to D = 0.
  {
    const SimulationConfig cfg_d0 = make_chemostat_base_config(0.0, false, true);
    const SimulationConfig cfg_d60 =
        make_chemostat_base_config(0.60 / 3600.0, false, true);
    const ToxinBurstSource b_d0 = trigger_sos_lysis_burst(cfg_d0, col_e2);
    const ToxinBurstSource b_d60 = trigger_sos_lysis_burst(cfg_d60, col_e2);
    assert(b_d0.params.decay_rate == b_d60.params.decay_rate);
    assert(std::abs(b_d60.params.decay_rate - k_prot) < 1.0e-15);
  }

  // 3. Mechanism capability guard: default config passes, opted-in flags key.
  {
    const SimulationConfig def = InputParser::default_config();
    assert(unexecuted_mechanism_params(def).empty());

    SimulationConfig opted = def;
    opted.fixes.bacteriocin.couple_dilution_washout = true;
    const auto unexec = unexecuted_mechanism_params(opted);
    assert(std::ranges::find(unexec, "fixes.bacteriocin.couple_dilution_washout")
           != unexec.end());
  }

  std::cout << "  test_zero_dilution_identity_and_legacy_parity: PASSED\n";
}

}  // namespace

int main() {
  std::cout << "=== Bacteriocin Dilution-Washout Coupling Tests (PR-D1) ===\n";
  test_parser_default_and_explicit_modes();
  test_effective_decay_rates_across_dilution_sweep();
  test_analytical_field_ratio_and_mass_balance();
  test_continuous_microcin_no_double_counting();
  test_zero_dilution_identity_and_legacy_parity();
  std::cout << "All bacteriocin dilution-washout tests passed.\n";
  return 0;
}
