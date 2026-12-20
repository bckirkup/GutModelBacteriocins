/* -----------------------------------------------------------------------
   GutIBM – PR-S0-3 tests:
   Shared FixReceptor competitive occupancy, dimensionally homogeneous
   FixProphage / FixBacteriocin, legacy config migration, and post-gate
   dt-weighted SOS/prophage telemetry reconciliation.
   ----------------------------------------------------------------------- */

#include "fix_bacteriocin.h"
#include "fix_prophage.h"
#include "fix_receptor.h"
#include "input_parser.h"
#include "path_utils.h"
#include "plasmid.h"
#include "simulation.h"
#include "species_names.h"

#ifdef GUTIBM_HDF5
#include "hdf5_reader.h"
#include "hdf5_test_helpers.h"
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace gutibm;

namespace {

SimulationConfig make_unit_base_config(uint64_t seed = 9301) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.domain.hi = {60.0e-6, 60.0e-6, 40.0e-6};
  cfg.domain.grid_dx = 10.0e-6;
  cfg.domain.hash_cell_size = 10.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 600.0;
  cfg.time.output_interval = 600.0;
  cfg.seed = seed;
  cfg.hdf5.enabled = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.advection.radial_turnover = 1.0e12;
  cfg.advection.distal_transit_time = 1.0e12;
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.chem_env.protease.enabled = false;
  cfg.chem_env.oxygen.enabled = true;
  cfg.chem_env.oxygen.k_ROS = 0.0;
  cfg.qssa.use_fmm = false;
  cfg.qssa.toxin_cutoff = 100.0e-6;
  cfg.initial_strains.clear();
  return cfg;
}

Agent make_center_agent(Simulation& sim, Int type, bool inducible = true) {
  const Vec3 pos = {30.0e-6, 30.0e-6, 20.0e-6};
  Agent a = Agent::create_default(sim.agents().next_tag(), type, pos, 5.0e-4);
  a.mu_realized = 5.0e-4;
  a.flags.has_prophage_immunity = inducible;
  a.flags.has_inducible_prophage = inducible;
  a.flags.prophage_induced = false;
  Int ix = 0;
  Int iy = 0;
  Int iz = 0;
  sim.domain().pos_to_grid(a.x, ix, iy, iz);
  a.grid_cell = sim.domain().cell_index(ix, iy, iz);
  return a;
}

ToxinBurstSource make_nuclease_burst(ReceptorType target, const Vec3& pos,
                                     Real source_rate) {
  ToxinBurstSource burst;
  burst.pos = pos;
  burst.params.diff_coeff = 3.5e-11;
  burst.params.retardation = 2.0;
  burst.params.pI = 6.5;
  burst.params.source_rate = source_rate;
  burst.params.decay_rate = 0.0;
  burst.creation_time = 0.0;
  burst.release_tau = 300.0;
  burst.is_nuclease = true;
  burst.target = target;
  return burst;
}

void set_uniform_species(Simulation& sim, const char* name, Real value) {
  const Int idx = sim.chemical_field().find(name);
  assert(idx >= 0);
  auto& chem = sim.chemical_field();
  for (Int cell = 0; cell < chem.ncells(); ++cell) {
    chem.conc(idx, cell) = value;
  }
}

ProphageHazardBreakdown run_btub_shielding_case(
    Real b12_conc, Real btuB_expr,
    Real free_fraction = 1.0,
    Real analog_kd_ratio = 1.0,
    Real explicit_override = -1.0) {
  SimulationConfig cfg = make_unit_base_config(9311);
  cfg.prophage.enabled = true;
  cfg.prophage.k_spont = 0.0;
  cfg.prophage.k_max_damage = 1.0e-3;
  cfg.prophage.K_occ_nuclease = 0.50;
  cfg.prophage.hill_n = 2.0;
  cfg.prophage.nuclease_damage_weight = 1.0;
  cfg.prophage.ros_hazard_scale = 0.0;
  cfg.prophage.damage_stimulus = 0.0;
  cfg.fixes.receptor.b12_free_fraction = free_fraction;
  cfg.fixes.receptor.corrinoid_analog_kd_ratio = analog_kd_ratio;
  cfg.fixes.receptor.btuB_competitor_conc = explicit_override;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  set_uniform_species(sim, species::B12, b12_conc);

  Agent a = make_center_agent(sim, 1, true);
  a.receptor_expr[static_cast<size_t>(to_underlying(ReceptorType::BtuB))] = btuB_expr;
  sim.agents().push_back(std::move(a));

  // Add a ColE2 nuclease burst at a slight offset so local C ~ 1e-6 mol/m^3 (1 nM).
  const Vec3 burst_pos = {34.0e-6, 30.0e-6, 20.0e-6};
  sim.add_toxin_burst(
      make_nuclease_burst(ReceptorType::BtuB, burst_pos, 1.0e-21));
  sim.qssa().solve_all_bacteriocin_fields(
      sim.agents(), sim.toxin_bursts(), 0.0, sim.config().chem_env.protease,
      sim.advection(), sim.chemical_field(), nullptr, false);

  FixProphage fix(sim, cfg.prophage);
  return fix.compute_hazard_breakdown(sim.agents()[0], 0);
}

void BtuB_B12_ShieldingAttenuation_Ge99Pct() {

  // Exact competitive occupancy checks at 1 nM (1e-6 mol/m^3) and 5 nM (5e-6 mol/m^3)
  // ColE2 for 1 uM (1e-3 mol/m^3) vs 1 pM (1e-9 mol/m^3) B12, plus monotonic
  // attenuation across {0, 1 pM, 3 nM, 44.3 nM, 1 uM}.
  {
    SimulationConfig cfg = make_unit_base_config(9310);
    cfg.prophage.enabled = true;
    cfg.prophage.k_spont = 0.0;
    cfg.prophage.k_max_damage = 1.0e-3;
    cfg.prophage.K_occ_nuclease = 0.50;
    cfg.prophage.hill_n = 2.0;
    cfg.prophage.nuclease_damage_weight = 1.0;
    cfg.prophage.ros_hazard_scale = 0.0;
    cfg.prophage.damage_stimulus = 0.0;
    InputParser::finalize_config(cfg);

    Simulation sim;
    sim.init(cfg);
    Agent a = make_center_agent(sim, 1, true);
    sim.agents().push_back(std::move(a));
    const auto& rcfg = sim.config().fixes.receptor;

    const auto eval_h = [&](Real b12, Real cole2) {
      set_uniform_species(sim, species::B12, b12);
      const ReceptorOccupancyResult occ = compute_competitive_receptor_occupancy(
          sim, rcfg, sim.agents()[0], ReceptorType::BtuB, cole2, true);
      return evaluate_prophage_hazard_breakdown(
          occ.shielded_occupancy, 0.0, 0.0, cfg.prophage).h_nuclease;
    };

    const Real h_1nM_1pM = eval_h(1.0e-9, 1.0e-6);
    const Real h_1nM_1uM = eval_h(1.0e-3, 1.0e-6);
    const Real atten_1nM = 1.0 - (h_1nM_1uM / h_1nM_1pM);
    assert(atten_1nM >= 0.9999);

    const Real h_5nM_1pM = eval_h(1.0e-9, 5.0e-6);
    const Real h_5nM_1uM = eval_h(1.0e-3, 5.0e-6);
    const Real atten_5nM = 1.0 - (h_5nM_1uM / h_5nM_1pM);
    assert(atten_5nM >= 0.999);

    constexpr std::array<Real, 5> b12_ladder = {
        0.0, 1.0e-9, 3.0e-6, 4.43e-5, 1.0e-3};
    Real prev_h = std::numeric_limits<Real>::infinity();
    for (const Real b12 : b12_ladder) {
      const Real h = eval_h(b12, 1.0e-6);
      assert(h < prev_h);
      prev_h = h;
    }
  }

  const ProphageHazardBreakdown bd_zero_b12 = run_btub_shielding_case(0.0, 1.0);
  const ProphageHazardBreakdown bd_mid_b12 = run_btub_shielding_case(3.0e-7, 1.0);
  const ProphageHazardBreakdown bd_high_b12 = run_btub_shielding_case(1.0e-3, 1.0);
  const ProphageHazardBreakdown bd_no_btub = run_btub_shielding_case(0.0, 0.0);

  assert(bd_zero_b12.theta_nuc > 0.0);
  assert(bd_zero_b12.h_nuclease > 0.0);
  // Graded shielding: 0 < B12=3e-7 (at Kd_B12) < B12=1e-3 (physiological)
  assert(bd_mid_b12.theta_nuc < bd_zero_b12.theta_nuc);
  assert(bd_high_b12.theta_nuc < bd_mid_b12.theta_nuc);
  assert(bd_mid_b12.h_nuclease < bd_zero_b12.h_nuclease);
  assert(bd_high_b12.h_nuclease < bd_mid_b12.h_nuclease);

  // >= 99% attenuation under 1e-3 mol/m^3 B12
  const Real attenuation = 1.0 - (bd_high_b12.h_nuclease / bd_zero_b12.h_nuclease);
  assert(attenuation >= 0.99);

  // Zero BtuB expression completely abolishes nuclease induction
  assert(bd_no_btub.theta_nuc == 0.0);
  assert(bd_no_btub.h_nuclease == 0.0);

  // Verify b12_free_fraction / corrinoid_analog_kd_ratio scaling vs explicit override
  const ProphageHazardBreakdown bd_scaled = run_btub_shielding_case(1.0e-3, 1.0, 0.1, 2.0, -1.0);
  const ProphageHazardBreakdown bd_equiv_override =
      run_btub_shielding_case(0.0, 1.0, 1.0, 1.0, 1.0e-3 * 0.1 / 2.0);
  assert(std::abs(bd_scaled.theta_nuc - bd_equiv_override.theta_nuc) <= 1.0e-15);
  assert(std::abs(bd_scaled.h_nuclease - bd_equiv_override.h_nuclease) <= 1.0e-15);

  std::cout << "  BtuB_B12_ShieldingAttenuation_Ge99Pct: PASSED (attenuation="
            << attenuation * 100.0 << "%)\n";
}

void GroupB_FepA_SiderophoreCompetition() {
  SimulationConfig cfg = make_unit_base_config(9312);
  cfg.chem_env.siderophore.enabled = true;
  cfg.chem_env.ferrichrome.enabled = true;
  cfg.prophage.enabled = true;
  cfg.prophage.k_spont = 0.0;
  cfg.prophage.k_max_damage = 1.0e-3;
  cfg.prophage.K_occ_nuclease = 0.50;
  cfg.prophage.hill_n = 2.0;
  cfg.prophage.nuclease_damage_weight = 1.0;
  cfg.prophage.ros_hazard_scale = 0.0;
  cfg.prophage.damage_stimulus = 0.0;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  Agent a = make_center_agent(sim, 1, true);
  sim.agents().push_back(std::move(a));
  const auto& rcfg = sim.config().fixes.receptor;
  const Real c_tox = 1.0e-6;

  // FepA competition with Fe-enterobactin
  set_uniform_species(sim, species::FERRIC_ENTEROBACTIN, 0.0);
  const ReceptorOccupancyResult fep_zero = compute_competitive_receptor_occupancy(
      sim, rcfg, sim.agents()[0], ReceptorType::FepA, c_tox, false);

  const Real fe_ent_mid = rcfg.kd_enterobactin;
  set_uniform_species(sim, species::FERRIC_ENTEROBACTIN, fe_ent_mid);
  const ReceptorOccupancyResult fep_mid = compute_competitive_receptor_occupancy(
      sim, rcfg, sim.agents()[0], ReceptorType::FepA, c_tox, false);

  const Real fe_ent_high = 100.0 * rcfg.kd_enterobactin;
  set_uniform_species(sim, species::FERRIC_ENTEROBACTIN, fe_ent_high);
  const ReceptorOccupancyResult fep_high = compute_competitive_receptor_occupancy(
      sim, rcfg, sim.agents()[0], ReceptorType::FepA, c_tox, false);

  const Real expected_fep_high =
      c_tox / (rcfg.kd_colicinB_fepA * (1.0 + fe_ent_high / rcfg.kd_enterobactin) + c_tox);
  assert(fep_zero.occupancy > fep_mid.occupancy);
  assert(fep_mid.occupancy > fep_high.occupancy);
  assert(std::abs(fep_high.occupancy - expected_fep_high) <= 1.0e-15);

  // CirA competition with linearized enterobactin (cirA_linearized_fraction * FeEnt)
  const ReceptorOccupancyResult cir_high = compute_competitive_receptor_occupancy(
      sim, rcfg, sim.agents()[0], ReceptorType::CirA, c_tox, false);
  const Real expected_cir_ligand = rcfg.cirA_linearized_fraction * fe_ent_high;
  const Real expected_cir_occ =
      c_tox / (rcfg.kd_colicinIa_cirA * (1.0 + expected_cir_ligand / rcfg.kd_lin_enterobactin) + c_tox);
  assert(std::abs(cir_high.ligand_conc - expected_cir_ligand) <= 1.0e-15);
  assert(std::abs(cir_high.occupancy - expected_cir_occ) <= 1.0e-15);

  // FhuA competition with ferrichrome
  const Real ferrichrome_high = 50.0 * rcfg.kd_ferrichrome;
  set_uniform_species(sim, species::FERRICHROME, ferrichrome_high);
  const ReceptorOccupancyResult fhu_high = compute_competitive_receptor_occupancy(
      sim, rcfg, sim.agents()[0], ReceptorType::FhuA, c_tox, false);
  const Real expected_fhu_occ =
      c_tox / (rcfg.kd_colicinM_fhuA * (1.0 + ferrichrome_high / rcfg.kd_ferrichrome) + c_tox);
  assert(std::abs(fhu_high.occupancy - expected_fhu_occ) <= 1.0e-15);

  // FixProphage honors FepA siderophore competition for a FepA-targeted nuclease burst
  const Vec3 burst_pos = {34.0e-6, 30.0e-6, 20.0e-6};
  sim.add_toxin_burst(
      make_nuclease_burst(ReceptorType::FepA, burst_pos, 1.0e-18));
  sim.qssa().solve_all_bacteriocin_fields(
      sim.agents(), sim.toxin_bursts(), 0.0, sim.config().chem_env.protease,
      sim.advection(), sim.chemical_field(), nullptr, false);

  FixProphage fix(sim, cfg.prophage);
  set_uniform_species(sim, species::FERRIC_ENTEROBACTIN, 0.0);
  const ProphageHazardBreakdown pp_zero_fe =
      fix.compute_hazard_breakdown(sim.agents()[0], 0);
  set_uniform_species(sim, species::FERRIC_ENTEROBACTIN, fe_ent_high);
  const ProphageHazardBreakdown pp_high_fe =
      fix.compute_hazard_breakdown(sim.agents()[0], 0);

  assert(pp_zero_fe.theta_nuc > 0.0);
  assert(pp_high_fe.theta_nuc < pp_zero_fe.theta_nuc);
  assert(pp_high_fe.h_nuclease < pp_zero_fe.h_nuclease);

  std::cout << "  GroupB_FepA_SiderophoreCompetition: PASSED\n";
}

std::pair<Real, Real> eval_cross_induction_rate(
    Real b12_conc, Real source_rate, Real btuB_expr, bool with_immunity,
    bool pore_forming_immunity = false) {
  SimulationConfig cfg = make_unit_base_config(9313);
  cfg.fixes.bacteriocin.sos_basal_rate = 0.0;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.0;
  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);
  set_uniform_species(sim, species::B12, b12_conc);

  Agent a = make_center_agent(sim, 1, false);
  a.receptor_expr[static_cast<size_t>(to_underlying(ReceptorType::BtuB))] = btuB_expr;
  if (with_immunity) {
    BICluster imm = pore_forming_immunity
        ? PlasmidLibrary::colicin_E1()
        : PlasmidLibrary::colicin_E2();
    imm.immunity_binding_affinity = 0.25;
    a.genome.bi_loci.push_back(imm);
  }
  sim.agents().push_back(std::move(a));

  const Vec3 burst_pos = {34.0e-6, 30.0e-6, 20.0e-6};
  sim.add_toxin_burst(
      make_nuclease_burst(ReceptorType::BtuB, burst_pos, source_rate));
  sim.qssa().solve_all_bacteriocin_fields(
      sim.agents(), sim.toxin_bursts(), 0.0, sim.config().chem_env.protease,
      sim.advection(), sim.chemical_field(), nullptr, false);

  const Real conc =
      sim.qssa().sampled_nuclease_conc(0, ReceptorType::BtuB);
  FixBacteriocin fix(sim, cfg.fixes.bacteriocin);
  const Real rate = fix.nuclease_cross_induction_rate(sim.agents()[0], 0);
  return std::pair<Real, Real>{conc, rate};
}

void FixBacteriocin_CrossInduction_BtuBShielded() {
  // Verify locked default sos_cross_induction_rate_per_occ = 5.0e-4 s^-1
  BacteriocinConfig default_bcfg;
  assert(std::abs(default_bcfg.sos_cross_induction_rate_per_occ - 5.0e-4) <= 1.0e-18);

  const auto eval_cross_rate = [](Real b12, Real source_rate, Real btuB_expr,
                                  bool with_immunity) {
    return eval_cross_induction_rate(
        b12, source_rate, btuB_expr, with_immunity, false);
  };

  // Sub-Kd regime: slope ~ 5.0e-4 / 5.0e-7 = 1.0e3 s^-1/(mol/m^3) when B12 = 0
  const auto [c_low, r_low] = eval_cross_rate(0.0, 1.0e-25, 1.0, false);
  assert(c_low > 0.0 && c_low < 1.0e-9);
  const Real slope = r_low / c_low;
  assert(std::abs(slope - 1.0e3) / 1.0e3 < 0.01);

  // Saturating regime: even at enormous source_rate, rate <= 5.0e-4 s^-1
  const auto [c_sat, r_sat] = eval_cross_rate(0.0, 1.0e-12, 1.0, false);
  assert(c_sat > 1.0e-3);
  assert(r_sat <= 5.0e-4 + 1.0e-15);
  assert(r_sat > 4.9e-4);

  // BtuB/B12 shielding: >= 99% attenuation at physiological 1 nM exposure
  const auto [c_mod, r_zero_b12] = eval_cross_rate(0.0, 1.0e-21, 1.0, false);
  const auto [c_mod2, r_high_b12] = eval_cross_rate(1.0e-3, 1.0e-21, 1.0, false);
  assert(std::abs(c_mod - c_mod2) <= 1.0e-15 * std::max(1.0, c_mod));
  const Real attenuation = 1.0 - (r_high_b12 / r_zero_b12);
  assert(attenuation >= 0.99);

  // Receptor knockout gives zero cross-induction
  const auto [c_ko, r_ko] = eval_cross_rate(0.0, 1.0e-21, 0.0, false);
  assert(c_ko > 0.0);
  assert(r_ko == 0.0);

  // Immunity factor scales cross-induction exactly
  const auto [c_imm, r_imm] = eval_cross_rate(0.0, 1.0e-21, 1.0, true);
  assert(c_imm > 0.0);
  const Real expected_imm_factor =
      InputParser::default_config().fixes.receptor.immunity_factor * 0.25;
  assert(std::abs(r_imm - r_zero_b12 * expected_imm_factor) <= 1.0e-15);

  // Nuclease cross-induction must ignore pore-forming ColE1 immunity exactly as
  // FixProphage does; only nuclease immunity shields a nuclease damage signal.
  const auto [c_pore_imm, r_pore_imm] = eval_cross_induction_rate(
      0.0, 1.0e-21, 1.0, true, true);
  assert(c_pore_imm > 0.0);
  assert(std::abs(c_pore_imm - c_mod) <= 1.0e-15 * std::max(1.0, c_mod));
  assert(std::abs(r_pore_imm - r_zero_b12) <= 1.0e-15);

  std::cout << "  FixBacteriocin_CrossInduction_BtuBShielded: PASSED (attenuation="
            << attenuation * 100.0 << "%)\n";
}

void expect_config_error(std::string_view content,
                         std::string_view required_substr,
                         bool is_json) {
  const std::string base = gutibm::resolve_test_h5_path(
      "GUTIBM_TEST_S03_LEGACY_CFG",
      is_json ? "s03_legacy_test_json" : "s03_legacy_test_cfg");
  const std::filesystem::path tmp_path =
      base + (is_json ? ".json" : ".cfg");
  {
    std::ofstream out(tmp_path);
    out << content;
  }
  bool threw = false;
  try {
    (void)InputParser::parse(tmp_path.string());
  } catch (const ConfigError& e) {
    const std::string msg = e.what();
    threw = msg.find(required_substr) != std::string::npos;
  }
  std::error_code ec;
  std::filesystem::remove(tmp_path, ec);
  assert(threw);
}

void DimensionalSeparation_RosVsNuclease() {
  // 1. Locked defaults
  const SimulationConfig def = InputParser::default_config();
  assert(std::abs(def.prophage.ros_hazard_scale - 1.0) <= 1.0e-18);
  assert(std::abs(def.prophage.K_occ_nuclease - 0.50) <= 1.0e-18);

  // 2. ROS hazard is strictly linear in ros_rate_per_s and decoupled from
  //    K_damage, K_occ_nuclease, k_max_damage, hill_n, theta_nuc, and d_exo.
  ProphageConfig cfg_a = def.prophage;
  cfg_a.k_spont = 1.2e-7;
  cfg_a.k_max_damage = 1.0e-3;
  cfg_a.K_occ_nuclease = 0.50;
  cfg_a.K_damage = 1.0e-6;
  cfg_a.hill_n = 2.0;
  cfg_a.ros_hazard_scale = 1.0;

  ProphageConfig cfg_b = cfg_a;
  cfg_b.k_max_damage = 0.25;
  cfg_b.K_occ_nuclease = 0.10;
  cfg_b.K_damage = 5.0e-4;
  cfg_b.hill_n = 4.0;

  const Real ros_rate = 3.5e-5;
  const ProphageHazardBreakdown bd_a =
      evaluate_prophage_hazard_breakdown(0.4, ros_rate, 2.0e-6, cfg_a);
  const ProphageHazardBreakdown bd_b =
      evaluate_prophage_hazard_breakdown(0.4, ros_rate, 2.0e-6, cfg_b);

  assert(std::abs(bd_a.h_ros - ros_rate) <= 1.0e-18);
  assert(std::abs(bd_b.h_ros - ros_rate) <= 1.0e-18);
  assert(std::abs(bd_a.h_spontaneous - cfg_a.k_spont) <= 1.0e-18);

  // Nuclease channel depends on K_occ_nuclease, NOT K_damage
  ProphageConfig cfg_kdam = cfg_a;
  cfg_kdam.K_damage = 1.0e-3;
  const ProphageHazardBreakdown bd_kdam =
      evaluate_prophage_hazard_breakdown(0.4, ros_rate, 2.0e-6, cfg_kdam);
  assert(std::abs(bd_kdam.h_nuclease - bd_a.h_nuclease) <= 1.0e-18);
  assert(bd_kdam.h_exogenous < bd_a.h_exogenous);

  // Exogenous channel depends on K_damage, NOT K_occ_nuclease
  ProphageConfig cfg_kocc = cfg_a;
  cfg_kocc.K_occ_nuclease = 0.20;
  const ProphageHazardBreakdown bd_kocc =
      evaluate_prophage_hazard_breakdown(0.4, ros_rate, 2.0e-6, cfg_kocc);
  assert(std::abs(bd_kocc.h_exogenous - bd_a.h_exogenous) <= 1.0e-18);
  assert(bd_kocc.h_nuclease > bd_a.h_nuclease);

  // Total equals sum of all four channels
  assert(std::abs(bd_a.total() - (bd_a.h_spontaneous + bd_a.h_nuclease
                                  + bd_a.h_ros + bd_a.h_exogenous)) <= 1.0e-18);

  // 3. Fail-closed legacy key rejection in BOTH flat-key and JSON parsers

  expect_config_error("prophage.ros_damage_weight: 1.0\n",
                      "prophage.ros_hazard_scale", false);
  expect_config_error(R"({"prophage": {"ros_damage_weight": 1.0}})",
                      "prophage.ros_hazard_scale", true);
  expect_config_error("sos_cross_induction_rate: 1000.0\n",
                      "sos_cross_induction_rate_per_occ", false);
  expect_config_error("bacteriocin.sos_cross_induction_rate: 1000.0\n",
                      "sos_cross_induction_rate_per_occ", false);
  expect_config_error(R"({"bacteriocin": {"sos_cross_induction_rate": 1000.0}})",
                      "sos_cross_induction_rate_per_occ", true);
  expect_config_error(R"({"sos_cross_induction_rate": 1000.0})",
                      "sos_cross_induction_rate_per_occ", true);

  // 4. Fail-closed validation of negative / non-positive / non-finite parameters
  expect_config_error("prophage.ros_hazard_scale: -0.1\n",
                      "prophage.ros_hazard_scale", false);
  expect_config_error("prophage.K_occ_nuclease: 0.0\n",
                      "prophage.K_occ_nuclease", false);
  expect_config_error("prophage.K_occ_nuclease: -0.5\n",
                      "prophage.K_occ_nuclease", false);
  expect_config_error("bacteriocin.sos_cross_induction_rate_per_occ: -1.0e-4\n",
                      "sos_cross_induction_rate_per_occ", false);

  std::cout << "  DimensionalSeparation_RosVsNuclease: PASSED\n";
}

void SosAndProphage_TelemetryReconciliation_Le5Pct() {
  // Run a large population over multiple steps with:
  // - Growth-gated SOS (mu_realized / mu_max = 0.5, exponent = 2.0 => gate = 0.25)
  //   so pre-gate rate*dt differs by 4x from post-gate expected events!
  // - Four-channel prophage hazard (spontaneous + exogenous + ROS).
  SimulationConfig cfg = make_unit_base_config(9315);
  cfg.domain.hi = {200.0e-6, 200.0e-6, 60.0e-6};
  cfg.domain.grid_dx = 20.0e-6;
  cfg.domain.hash_cell_size = 20.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 5.0 * cfg.time.bio_dt;
  cfg.enabled_fixes = {"bacteriocin", "prophage"};

  // SOS: basal + ROS under 0.25 growth gate
  cfg.chem_env.oxygen.enabled = true;
  cfg.chem_env.oxygen.ros_driver = "ambient";
  cfg.chem_env.oxygen.k_ROS = 1.0e-3;
  cfg.fixes.bacteriocin.sos_basal_rate = 1.2e-3;
  cfg.fixes.bacteriocin.sos_lysis_prob = 0.0;
  cfg.fixes.bacteriocin.sos_cross_induction_rate_per_occ = 0.0;
  cfg.fixes.bacteriocin.sos_growth_gate_exponent = 2.0;

  // Prophage: spontaneous + exogenous + ROS
  cfg.prophage.enabled = true;
  cfg.prophage.k_spont = 2.0e-4;
  cfg.prophage.k_max_damage = 6.0e-4;
  cfg.prophage.K_damage = 1.0e-6;
  cfg.prophage.hill_n = 2.0;
  cfg.prophage.damage_stimulus = 1.0e-6;  // h_exo = 0.5 * k_max_damage = 3e-4
  cfg.prophage.ros_hazard_scale = 1.0;
  cfg.prophage.k_adsorb = 0.0;
  cfg.prophage.lysis_delay_s = 1.0e9;  // Keep induced cells alive during steps

#ifdef GUTIBM_HDF5
  const std::string h5_path = gutibm::resolve_test_h5_path(
      "GUTIBM_TEST_S03_TELEMETRY_H5", "s03_telemetry");
  struct FileGuard {
    std::string path;
    explicit FileGuard(std::string p) : path(std::move(p)) {}
    FileGuard(const FileGuard&) = delete;
    FileGuard& operator=(const FileGuard&) = delete;
    FileGuard(FileGuard&&) = delete;
    FileGuard& operator=(FileGuard&&) = delete;
    ~FileGuard() {
      std::error_code ec;
      std::filesystem::remove(path, ec);
    }
  };
  const FileGuard cleaner{h5_path};
  cfg.hdf5.enabled = true;
  cfg.hdf5.filename = h5_path;
  cfg.hdf5.schedule.summary = 1;
  cfg.hdf5.schedule.agents = 5;
  cfg.hdf5.schedule.grid = 5;
  cfg.hdf5.schedule.lineage = 5;
#endif

  InputParser::finalize_config(cfg);

  Simulation sim;
  sim.init(cfg);

  // Add 12,000 SOS-capable ColE1 producers (no prophage) + 12,000 inducible
  // lysogens (no plasmids) so both pathways have ~2,000-4,000 realized events
  // and zero cross-contamination between SOS_INDUCED and prophage_induced.
  constexpr Int kSosAgents = 12000;
  constexpr Int kProphageAgents = 12000;
  Int next_id = 1;
  for (Int i = 0; i < kSosAgents; ++i) {
    Agent a = make_center_agent(sim, next_id++, false);
    a.identity.type = 1;
    a.mu_max = 1.0e-3;
    a.mu_realized = 0.5e-3;  // growth_gate = (0.5)^2 = 0.25
    a.genome.bi_loci.push_back(PlasmidLibrary::colicin_E1());
    sim.agents().push_back(std::move(a));
  }
  for (Int i = 0; i < kProphageAgents; ++i) {
    Agent a = make_center_agent(sim, next_id++, true);
    a.identity.type = 2;
    a.mu_max = 1.0e-3;
    a.mu_realized = 0.5e-3;
    sim.agents().push_back(std::move(a));
  }

  sim.step(cfg.time.bio_dt);
  sim.run();

  const StepEvents total = sim.cumulative_events();

  const Real sos_expected = total.sos_basal_expected_events
      + total.sos_post_division_expected_events
      + total.sos_nuclease_cross_expected_events
      + total.sos_ros_expected_events;
  const Real sos_pre_gate_expected = (total.sos_basal_rate
      + total.sos_post_division_rate
      + total.sos_nuclease_cross_induction_rate
      + total.sos_ros_rate) * cfg.time.bio_dt;
  const Real prophage_expected = total.prophage_spontaneous_expected_events
      + total.prophage_nuclease_expected_events
      + total.prophage_ros_expected_events
      + total.prophage_exogenous_expected_events;

  assert(total.sos_eligible_bacterium_seconds > 0.0);
  assert(total.prophage_inducible_bacterium_seconds > 0.0);
  assert(total.sos_inductions > 500);
  assert(total.prophage_inductions > 500);

  // Post-gate SOS expected events must be strictly 0.25x of pre-gate rate*dt
  assert(std::abs(sos_expected / sos_pre_gate_expected - 0.25) <= 1.0e-9);

  // Reconciliation: realized vs post-gate dt-weighted expected events <= 5%
  // (using small-step discrete hazard correction 1-exp(-h*dt) ~ h*dt)
  const Real sos_rel_err = std::abs(
      static_cast<Real>(total.sos_inductions) - sos_expected) / sos_expected;
  const Real pp_rel_err = std::abs(
      static_cast<Real>(total.prophage_inductions) - prophage_expected)
      / prophage_expected;
  assert(sos_rel_err <= 0.05);
  assert(pp_rel_err <= 0.05);

  // Mean hazard decomposition: cumulative_expected / eligible_bacterium_seconds
  const Real mean_sos_basal =
      total.sos_basal_expected_events / total.sos_eligible_bacterium_seconds;
  assert(std::abs(mean_sos_basal - 0.25 * cfg.fixes.bacteriocin.sos_basal_rate)
         <= 1.0e-12);
  const Real mean_pp_spont = total.prophage_spontaneous_expected_events
      / total.prophage_inducible_bacterium_seconds;
  assert(std::abs(mean_pp_spont - cfg.prophage.k_spont) <= 1.0e-12);
  const Real mean_pp_exo = total.prophage_exogenous_expected_events
      / total.prophage_inducible_bacterium_seconds;
  assert(std::abs(mean_pp_exo - 0.5 * cfg.prophage.k_max_damage) <= 1.0e-12);

#ifdef GUTIBM_HDF5
  const HDF5CheckpointSnapshot snap = HDF5Reader::load_snapshot(h5_path);
  const auto& h5_cum = snap.metadata.cumulative_events;
  assert(std::abs(h5_cum.sos_eligible_bacterium_seconds
                  - total.sos_eligible_bacterium_seconds) <= 1.0e-9);
  assert(std::abs(h5_cum.sos_basal_expected_events
                  - total.sos_basal_expected_events) <= 1.0e-9);
  assert(std::abs(h5_cum.sos_ros_expected_events
                  - total.sos_ros_expected_events) <= 1.0e-9);
  assert(std::abs(h5_cum.prophage_spontaneous_expected_events
                  - total.prophage_spontaneous_expected_events) <= 1.0e-9);
  assert(std::abs(h5_cum.prophage_exogenous_expected_events
                  - total.prophage_exogenous_expected_events) <= 1.0e-9);
  assert(std::abs(h5_cum.prophage_ros_expected_events
                  - total.prophage_ros_expected_events) <= 1.0e-9);
#endif

  std::cout << "  SosAndProphage_TelemetryReconciliation_Le5Pct: PASSED"
            << " (sos_err=" << sos_rel_err * 100.0
            << "%, prophage_err=" << pp_rel_err * 100.0 << "%)\n";
}

}  // namespace

int main() {
  std::cout << "=== PR-S0-3 Shared Receptor, Prophage & Telemetry Tests ===\n";
  BtuB_B12_ShieldingAttenuation_Ge99Pct();
  GroupB_FepA_SiderophoreCompetition();
  FixBacteriocin_CrossInduction_BtuBShielded();
  DimensionalSeparation_RosVsNuclease();
  SosAndProphage_TelemetryReconciliation_Le5Pct();
  std::cout << "All PR-S0-3 tests passed.\n";
  return 0;
}
