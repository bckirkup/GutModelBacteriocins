/* -----------------------------------------------------------------------
   GutIBM – Track D / PR-D4: Layer-1 ecological benchmark controls unit tests:
     1. Exogenous uniform bacteriocin filtrate background + decay (COL-05)
     2. Global spatial position mixing per biological step (COL-06)
     3. Per-strain intrinsic growth-rate multiplier across division,
        immigration pulses, spatial metabolism, and bulk chemostat mode (COL-06)
   ----------------------------------------------------------------------- */

#include "config_json.h"
#include "config_test_helpers.h"
#include "error.h"
#include "fix_bacteriocin.h"
#include "input_parser.h"
#include "mechanism_capability.h"
#include "qssa_solver.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

using namespace gutibm;
using gutibm::test::ScopedConfigFile;

namespace {

bool expect_config_error(const std::string& filename, const std::string& json) {
  ScopedConfigFile file(filename, json);
  try {
    (void)InputParser::parse(file.string_path());
  } catch (const ConfigError&) {
    return true;
  }
  return false;
}

struct Col05ConfigParams {
  std::string toxin_name;
  Real exogenous_conc_mol_m3 = 0.0;
  Real exogenous_decay_rate = 0.0;
  Real dilution_rate = 0.0;
  bool couple_dilution_washout = false;
  std::string_view toxin_eval;
  Int n_sensitive = 0;
  uint64_t seed = 20260401ULL;
};

SimulationConfig make_col05_config(const Col05ConfigParams& p) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = p.seed;
  cfg.hdf5.enabled = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = 1800.0;
  cfg.advection.mucus_thickness = 100.0e-6;
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.cell_bio.motility.enabled = false;
  cfg.qssa.toxin_evaluation = p.toxin_eval;
  cfg.qssa.use_fmm = false;
  cfg.qssa.toxin_cutoff = 200.0e-6;
  cfg.culture_dilution_rate = p.dilution_rate;
  cfg.fixes.bacteriocin.couple_dilution_washout = p.couple_dilution_washout;
  cfg.fixes.bacteriocin.exogenous_decay_rate = p.exogenous_decay_rate;
  cfg.fixes.bacteriocin.exogenous_conc.clear();
  if (p.exogenous_conc_mol_m3 > 0.0) {
    cfg.fixes.bacteriocin.exogenous_conc[p.toxin_name] = p.exogenous_conc_mol_m3;
  }
  // Low B12 so BtuB occupancy reflects ColE2 directly in the filtrate assay.
  assert(InputParser::apply_flat_key(cfg, "b12.initial_conc", "0.0"));
  cfg.fixes.metabolism.b12_growth_essential = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  // Isolate killing from division during the 30-min filtrate assay.
  cfg.enabled_fixes = {"bacteriocin", "receptor"};

  SimulationConfig::InitialStrain sensitive;
  sensitive.type = 0;
  sensitive.count = p.n_sensitive;
  sensitive.mu_max = 5.0e-4;
  cfg.initial_strains = {sensitive};
  cfg.initial_population.placement = "uniform";
  InputParser::finalize_config(cfg);
  return cfg;
}

struct Col05Outcome {
  Int live_end = 0;
  Int colicin_kills = 0;
};

Col05Outcome run_col05(const SimulationConfig& cfg, Int steps) {
  Simulation sim;
  sim.init(cfg);
  Int total_colicin_kills = 0;
  for (Int s = 0; s < steps; ++s) {
    sim.step(cfg.time.bio_dt);
    total_colicin_kills += sim.step_events().mortality_colicin;
  }
  Int live = 0;
  for (const Agent& a : sim.agents()) {
    if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
      ++live;
    }
  }
  return {live, total_colicin_kills};
}

void test_parser_validation_and_roundtrip() {
  const SimulationConfig def = InputParser::default_config();
  assert(def.fixes.bacteriocin.exogenous_conc.empty());
  assert(def.fixes.bacteriocin.exogenous_decay_rate == 0.0);
  assert(!def.culture_mix_positions_each_step);
  assert(SimulationConfig::InitialStrain{}.growth_rate_multiplier == 1.0);

  // Nested JSON parsing + round-trip serialization.
  const std::string nested_json = R"json({
    "bacteriocin": {
      "exogenous_conc": {
        "ColE2": 2.5e-6,
        "ColIa": 1.2e-6
      },
      "exogenous_decay_rate": 3.5e-4,
      "couple_dilution_washout": true
    },
    "culture": {
      "dilution_rate": 1.0e-4,
      "mix_positions_each_step": true
    },
    "initial_strains": [
      {"type": 0, "count": 5, "mu_max": 5.0e-4, "growth_rate_multiplier": 1.0},
      {"type": 1, "count": 5, "mu_max": 5.0e-4, "growth_rate_multiplier": 0.85}
    ]
  })json";
  ScopedConfigFile nested_file("pr_d4_nested_test.json", nested_json);
  const SimulationConfig parsed = InputParser::parse(nested_file.string_path());
  assert(parsed.fixes.bacteriocin.exogenous_conc.size() == 2);
  assert(std::abs(parsed.fixes.bacteriocin.exogenous_conc.at("ColE2") - 2.5e-6) < 1.0e-18);
  assert(std::abs(parsed.fixes.bacteriocin.exogenous_conc.at("ColIa") - 1.2e-6) < 1.0e-18);
  assert(std::abs(parsed.fixes.bacteriocin.exogenous_decay_rate - 3.5e-4) < 1.0e-18);
  assert(parsed.fixes.bacteriocin.couple_dilution_washout);
  assert(std::abs(parsed.culture_dilution_rate - 1.0e-4) < 1.0e-18);
  assert(parsed.culture_mix_positions_each_step);
  assert(parsed.initial_strains.size() == 2);
  assert(std::abs(parsed.initial_strains[0].growth_rate_multiplier - 1.0) < 1.0e-15);
  assert(std::abs(parsed.initial_strains[1].growth_rate_multiplier - 0.85) < 1.0e-15);

  const std::string serialized = ConfigJson::serialize_document(parsed);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, serialized));
  InputParser::finalize_config(roundtrip);
  assert(roundtrip.fixes.bacteriocin.exogenous_conc.size() == 2);
  assert(std::abs(roundtrip.fixes.bacteriocin.exogenous_conc.at("ColE2") - 2.5e-6) < 1.0e-18);
  assert(std::abs(roundtrip.fixes.bacteriocin.exogenous_conc.at("ColIa") - 1.2e-6) < 1.0e-18);
  assert(std::abs(roundtrip.fixes.bacteriocin.exogenous_decay_rate - 3.5e-4) < 1.0e-18);
  assert(roundtrip.culture_mix_positions_each_step);
  assert(std::abs(roundtrip.initial_strains[1].growth_rate_multiplier - 0.85) < 1.0e-15);

  // Flat dot-key parsing (including setting an entry back to 0.0).
  const std::string flat_json = R"json({
    "bacteriocin.exogenous_conc.ColM": 4.0e-6,
    "bacteriocin.exogenous_conc.ColE2": 0.0,
    "bacteriocin.exogenous_decay_rate": 2.0e-4,
    "culture.mix_positions_each_step": true
  })json";
  ScopedConfigFile flat_file("pr_d4_flat_test.json", flat_json);
  const SimulationConfig flat_cfg = InputParser::parse(flat_file.string_path());
  assert(flat_cfg.fixes.bacteriocin.exogenous_conc.size() == 1);
  assert(flat_cfg.fixes.bacteriocin.exogenous_conc.count("ColE2") == 0);
  assert(std::abs(flat_cfg.fixes.bacteriocin.exogenous_conc.at("ColM") - 4.0e-6) < 1.0e-18);
  assert(std::abs(flat_cfg.fixes.bacteriocin.exogenous_decay_rate - 2.0e-4) < 1.0e-18);
  assert(flat_cfg.culture_mix_positions_each_step);

  // Mechanism capability flagging.
  const auto unexec_default = unexecuted_mechanism_params(def);
  assert(std::ranges::find(unexec_default, "fixes.bacteriocin.exogenous_conc")
         == unexec_default.end());
  assert(std::ranges::find(unexec_default, "fixes.bacteriocin.exogenous_decay_rate")
         == unexec_default.end());
  assert(std::ranges::find(unexec_default, "culture.mix_positions_each_step")
         == unexec_default.end());

  const auto unexec_enabled = unexecuted_mechanism_params(parsed);
  assert(std::ranges::find(unexec_enabled, "fixes.bacteriocin.exogenous_conc")
         != unexec_enabled.end());
  assert(std::ranges::find(unexec_enabled, "fixes.bacteriocin.exogenous_decay_rate")
         != unexec_enabled.end());
  assert(std::ranges::find(unexec_enabled, "culture.mix_positions_each_step")
         != unexec_enabled.end());

  // Validation errors.
  assert(expect_config_error(
      "pr_d4_bad_neg_exo.json",
      R"json({"bacteriocin": {"exogenous_conc": {"ColE2": -1.0e-7}}})json"));
  assert(expect_config_error(
      "pr_d4_bad_unknown_nested.json",
      R"json({"bacteriocin": {"exogenous_conc": {"NotAToxin": 1.0e-7}}})json"));
  assert(expect_config_error(
      "pr_d4_bad_unknown_flat.json",
      R"json({"bacteriocin.exogenous_conc.NotAToxin": 1.0e-7})json"));
  assert(expect_config_error(
      "pr_d4_bad_neg_decay.json",
      R"json({"bacteriocin": {"exogenous_decay_rate": -1.0e-4}})json"));
  assert(expect_config_error(
      "pr_d4_bad_mult_zero.json",
      R"json({"initial_strains": [{"type": 0, "count": 5, "growth_rate_multiplier": 0.0}]})json"));
  assert(expect_config_error(
      "pr_d4_bad_mult_neg.json",
      R"json({"initial_strains": [{"type": 0, "count": 5, "growth_rate_multiplier": -0.2}]})json"));

  std::cout << "[PASS] parser, validation, round-trip, and capability checks\n";
}

void test_default_off_bit_for_bit_parity() {
  auto make_base = []() {
    SimulationConfig cfg = InputParser::default_config();
    cfg.seed = 424242ULL;
    cfg.hdf5.enabled = false;
    cfg.dysbiosis_threshold = 0.0;
    cfg.domain.lo = {0.0, 0.0, 0.0};
    cfg.domain.hi = {80.0e-6, 80.0e-6, 80.0e-6};
    cfg.domain.grid_dx = 20.0e-6;
    cfg.time.bio_dt = 60.0;
    SimulationConfig::InitialStrain s;
    s.type = 0;
    s.count = 20;
    s.mu_max = 5.0e-4;
    cfg.initial_strains = {s};
    return cfg;
  };

  SimulationConfig cfg_default = make_base();
  InputParser::finalize_config(cfg_default);

  SimulationConfig cfg_explicit = make_base();
  cfg_explicit.fixes.bacteriocin.exogenous_conc.clear();
  cfg_explicit.fixes.bacteriocin.exogenous_decay_rate = 0.0;
  cfg_explicit.culture_mix_positions_each_step = false;
  cfg_explicit.initial_strains[0].growth_rate_multiplier = 1.0;
  InputParser::finalize_config(cfg_explicit);

  Simulation sim_a;
  Simulation sim_b;
  sim_a.init(cfg_default);
  sim_b.init(cfg_explicit);
  for (Int s = 0; s < 5; ++s) {
    sim_a.step(cfg_default.time.bio_dt);
    sim_b.step(cfg_explicit.time.bio_dt);
  }
  assert(sim_a.agents().size() == sim_b.agents().size());
  for (Int i = 0; i < sim_a.agents().size(); ++i) {
    const Agent& a = sim_a.agents()[i];
    const Agent& b = sim_b.agents()[i];
    assert(a.identity.tag == b.identity.tag);
    assert(a.x[0] == b.x[0] && a.x[1] == b.x[1] && a.x[2] == b.x[2]);
    assert(a.biomass == b.biomass);
    assert(a.mu_max == b.mu_max);
    assert(a.state == b.state);
  }
  std::cout << "[PASS] default-off bit-for-bit parity\n";
}

void test_col05_exogenous_filtrate_killing_and_decay() {
  // 1. Direct analytic check of exponential decay + dilution coupling.
  {
    BacteriocinConfig bcfg;
    bcfg.exogenous_conc["ColE2"] = 1.0e-6;
    bcfg.exogenous_conc["ColIa"] = 2.0e-6;
    bcfg.exogenous_decay_rate = 1.0e-3;
    bcfg.couple_dilution_washout = false;
    const Real t = 600.0;
    const Real D = 5.0e-4;

    const auto bg_uncoupled =
        evaluate_exogenous_bacteriocin_background(bcfg, t, D);
    const Real expected_e2_unc = 1.0e-6 * std::exp(-1.0e-3 * t);
    const Real expected_ia_unc = 2.0e-6 * std::exp(-1.0e-3 * t);
    assert(bg_uncoupled.any_nonzero);
    assert(bg_uncoupled.cira_has_colicin);
    assert(!bg_uncoupled.cira_has_microcin);
    assert(std::abs(bg_uncoupled.per_receptor[0] - expected_e2_unc) < 1.0e-18);
    assert(std::abs(bg_uncoupled.per_receptor_nuclease[0] - expected_e2_unc) < 1.0e-18);
    assert(std::abs(bg_uncoupled.per_receptor[2] - expected_ia_unc) < 1.0e-18);
    assert(bg_uncoupled.per_receptor_nuclease[2] == 0.0);
    assert(std::abs(bg_uncoupled.total_lumped - (expected_e2_unc + expected_ia_unc)) < 1.0e-18);

    bcfg.couple_dilution_washout = true;
    const auto bg_coupled =
        evaluate_exogenous_bacteriocin_background(bcfg, t, D);
    const Real expected_e2_cpl = 1.0e-6 * std::exp(-(1.0e-3 + D) * t);
    const Real expected_ia_cpl = 2.0e-6 * std::exp(-(1.0e-3 + D) * t);
    assert(std::abs(bg_coupled.per_receptor[0] - expected_e2_cpl) < 1.0e-18);
    assert(std::abs(bg_coupled.per_receptor[2] - expected_ia_cpl) < 1.0e-18);
  }

  // 2. End-to-end 30-min pure sensitive population killing (0 producers) in
  //    both "agents" and "grid" toxin_evaluation modes.
  constexpr Int kN = 250;
  constexpr Int kSteps = 30;  // 1800 s = 30 min
  for (const char* eval_mode : {"agents", "grid"}) {
    const auto zero_out = run_col05(
        make_col05_config({"ColE2", 0.0, 0.0, 0.0, false, eval_mode, kN}),
        kSteps);
    assert(zero_out.colicin_kills == 0);
    assert(zero_out.live_end == kN);

    const auto low_out = run_col05(
        make_col05_config({"ColE2", 2.5e-7, 0.0, 0.0, false, eval_mode, kN}),
        kSteps);
    const auto high_out = run_col05(
        make_col05_config({"ColE2", 2.0e-6, 0.0, 0.0, false, eval_mode, kN}),
        kSteps);
    assert(low_out.colicin_kills > 20);
    assert(high_out.colicin_kills > low_out.colicin_kills);
    assert(high_out.live_end < low_out.live_end);

    // Exogenous decay reduces killing monotonically.
    const auto decayed_out = run_col05(
        make_col05_config({"ColE2", 2.0e-6, 2.0e-3, 0.0, false, eval_mode, kN}),
        kSteps);
    assert(decayed_out.colicin_kills < high_out.colicin_kills);
    assert(decayed_out.live_end > high_out.live_end);

    // Dilution-coupled exogenous washout reduces colicin killing relative to
    // uncoupled dilution at identical culture.dilution_rate.
    const auto dil_uncoupled = run_col05(
        make_col05_config({"ColE2", 2.0e-6, 0.0, 1.5e-3, false, eval_mode, kN}),
        kSteps);
    const auto dil_coupled = run_col05(
        make_col05_config({"ColE2", 2.0e-6, 0.0, 1.5e-3, true, eval_mode, kN}),
        kSteps);
    assert(dil_coupled.colicin_kills < dil_uncoupled.colicin_kills);
  }

  // 3. Non-BtuB receptor slot check: exogenous ColIa (CirA colicin, slot 2).
  const auto colia_out = run_col05(
      make_col05_config({"ColIa", 3.0e-6, 0.0, 0.0, false, "agents", kN}),
      kSteps);
  assert(colia_out.colicin_kills > 50);

  std::cout << "[PASS] COL-05 exogenous filtrate killing, decay, and dilution coupling\n";
}

void test_col05_lumped_grid_filtrate_without_grid_dumps() {
  // Default hdf5.schedule.grid is 0, so materialize_grid is false on every
  // biology step. Lumped grid evaluation must still keep the filtrate field.
  constexpr Int kN = 250;
  constexpr Int kSteps = 30;
  SimulationConfig cfg =
      make_col05_config({"ColE2", 2.0e-6, 0.0, 0.0, false, "grid", kN});
  cfg.qssa.toxin_lumping = "lumped";
  InputParser::finalize_config(cfg);
  const auto lumped_out = run_col05(cfg, kSteps);
  assert(lumped_out.colicin_kills > 20);
  assert(lumped_out.live_end < kN);

  SimulationConfig zero_cfg =
      make_col05_config({"ColE2", 0.0, 0.0, 0.0, false, "grid", kN});
  zero_cfg.qssa.toxin_lumping = "lumped";
  InputParser::finalize_config(zero_cfg);
  const auto zero_out = run_col05(zero_cfg, kSteps);
  assert(zero_out.colicin_kills == 0);
  assert(zero_out.live_end == kN);

  std::cout << "[PASS] COL-05 lumped grid filtrate remains active without grid dumps\n";
}

SimulationConfig make_mixing_config(bool mix_positions, uint64_t seed,
                                    Real extent, Int strain_count) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = seed;
  cfg.hdf5.enabled = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {extent, extent, extent};
  cfg.domain.grid_dx = 25.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.advection.mucus_thickness = extent;
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.cell_bio.motility.enabled = false;
  cfg.culture_mix_positions_each_step = mix_positions;
  cfg.enabled_fixes = {"receptor"};
  cfg.initial_strains.clear();
  if (strain_count > 0) {
    SimulationConfig::InitialStrain strain;
    strain.type = 0;
    strain.count = strain_count;
    strain.mu_max = 5.0e-4;
    cfg.initial_strains = {strain};
    cfg.initial_population.placement = "uniform";
  }
  InputParser::finalize_config(cfg);
  return cfg;
}

SimulationConfig make_cluster_mix_config(bool mix_positions, uint64_t seed) {
  return make_mixing_config(mix_positions, seed, 200.0e-6, 0);
}

void test_col06_global_position_mixing() {
  auto seed_corner_cluster = [](Simulation& sim, Int n) {
    for (Int i = 0; i < n; ++i) {
      const Real fx = static_cast<Real>(i % 5) * 1.5e-6;
      const Real fy = static_cast<Real>((i / 5) % 5) * 1.5e-6;
      const Real fz = static_cast<Real>(i / 25) * 1.5e-6;
      Agent a = Agent::create_default(
          sim.agents().next_tag(), 0,
          {6.0e-6 + fx, 6.0e-6 + fy, 6.0e-6 + fz}, 5.0e-4);
      sim.agents().push_back(std::move(a));
    }
  };

  auto x_stats = [](const Simulation& sim) -> std::pair<Real, Real> {
    Real sum = 0.0;
    Int count = 0;
    for (const Agent& a : sim.agents()) {
      if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
      sum += a.x[0];
      ++count;
    }
    const Real mean = sum / static_cast<Real>(count);
    Real sq = 0.0;
    for (const Agent& a : sim.agents()) {
      if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
      const Real diff = a.x[0] - mean;
      sq += diff * diff;
    }
    return {mean, std::sqrt(sq / static_cast<Real>(count))};
  };

  constexpr Int kAgents = 120;
  const SimulationConfig cfg_static = make_cluster_mix_config(false, 7777ULL);
  Simulation sim_static;
  sim_static.init(cfg_static);
  seed_corner_cluster(sim_static, kAgents);
  sim_static.step(cfg_static.time.bio_dt);
  const auto [static_mean, static_std] = x_stats(sim_static);
  assert(static_mean < 40.0e-6);
  assert(static_std < 25.0e-6);

  const SimulationConfig cfg_mixed = make_cluster_mix_config(true, 7777ULL);
  Simulation sim_mixed_a;
  Simulation sim_mixed_b;
  sim_mixed_a.init(cfg_mixed);
  sim_mixed_b.init(cfg_mixed);
  seed_corner_cluster(sim_mixed_a, kAgents);
  seed_corner_cluster(sim_mixed_b, kAgents);
  sim_mixed_a.step(cfg_mixed.time.bio_dt);
  sim_mixed_b.step(cfg_mixed.time.bio_dt);

  const auto [mixed_mean, mixed_std] = x_stats(sim_mixed_a);
  assert(mixed_mean > 65.0e-6 && mixed_mean < 135.0e-6);
  assert(mixed_std > 40.0e-6);

  // Bounds and deterministic reproducibility check.
  assert(sim_mixed_a.agents().size() == sim_mixed_b.agents().size());
  for (Int i = 0; i < sim_mixed_a.agents().size(); ++i) {
    const Agent& a = sim_mixed_a.agents()[i];
    const Agent& b = sim_mixed_b.agents()[i];
    for (int d = 0; d < 3; ++d) {
      assert(a.x[d] >= a.radius && a.x[d] <= 200.0e-6 - a.radius);
      assert(a.x[d] == b.x[d]);
    }
  }

  std::cout << "[PASS] COL-06 global spatial position mixing and determinism\n";
}

SimulationConfig make_washout_mix_config(bool mix_positions) {
  return make_mixing_config(mix_positions, 4242ULL, 100.0e-6, 8);
}

void test_col06_mixing_preserves_luminal_washout() {
  auto run_outlet_departure = [&](bool mix_positions) {
    const SimulationConfig cfg = make_washout_mix_config(mix_positions);
    Simulation sim;
    sim.init(cfg);
    assert(sim.agents().size() > 0);
    Agent& outlet = sim.agents()[0];
    outlet.flags.in_crypt = false;
    outlet.x[2] = cfg.domain.hi[2];
    const TagID outlet_tag = outlet.identity.tag;
    sim.step(cfg.time.bio_dt);
    bool outlet_alive = false;
    for (const Agent& agent : sim.agents()) {
      if (agent.identity.tag == outlet_tag && agent.state != PhenoState::DEAD
          && !agent.flags.is_ghost) {
        outlet_alive = true;
      }
    }
    return std::pair<bool, Int>{outlet_alive, sim.step_events().outflow_boundary};
  };

  const auto [unmixed_alive, unmixed_outflow] = run_outlet_departure(false);
  const auto [mixed_alive, mixed_outflow] = run_outlet_departure(true);
  assert(!unmixed_alive);
  assert(unmixed_outflow >= 1);
  assert(!mixed_alive);
  assert(mixed_outflow >= 1);

  std::cout << "[PASS] COL-06 mixing preserves luminal washout\n";
}

void disable_carbon_z_gradient(SimulationConfig& cfg) {
  for (auto& spec : cfg.chemicals) {
    if (spec.name == species::CARBON) {
      spec.z_gradient_enabled = false;
    }
  }
}

SimulationConfig make_col06_inheritance_cfg() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = 9001ULL;
  cfg.hdf5.enabled = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {100.0e-6, 100.0e-6, 100.0e-6};
  cfg.domain.grid_dx = 25.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.species_subset = "carbon_only";
  assert(InputParser::apply_flat_key(cfg, "carbon.initial_conc", "50.0"));
  assert(InputParser::apply_flat_key(cfg, "carbon.boundary_conc", "50.0"));
  disable_carbon_z_gradient(cfg);
  assert(InputParser::apply_flat_key(cfg, "carbon.bulk_chemostat_mode", "true"));
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.vbf.mucin_liberation = 0.0;
  cfg.vbf.carbon_sink_vmax = 0.0;
  cfg.vbf.agent_carbon_coupling = 0.0;
  cfg.vbf.nutrient_sink = 0.0;
  cfg.enabled_fixes = {"metabolism"};

  SimulationConfig::InitialStrain div_strain;
  div_strain.type = 0;
  div_strain.count = 10;
  div_strain.mu_max = 5.0e-4;
  div_strain.growth_rate_multiplier = 0.85;

  SimulationConfig::InitialStrain imm_strain;
  imm_strain.type = 1;
  imm_strain.count = 0;
  imm_strain.mu_max = 5.0e-4;
  imm_strain.growth_rate_multiplier = 0.80;

  cfg.initial_strains = {div_strain, imm_strain};
  cfg.immigration.enabled = true;
  cfg.immigration.schedule = "pulse";
  cfg.immigration.step = 2;
  cfg.immigration.count = 10;
  cfg.immigration.strain_index = 1;
  cfg.immigration.placement = "uniform";
  InputParser::finalize_config(cfg);
  return cfg;
}

void assert_multiplier_inheritance(const Simulation& sim) {
  Int count_0 = 0;
  Int count_1 = 0;
  for (const Agent& a : sim.agents()) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.identity.type == 0) {
      ++count_0;
      assert(std::abs(a.mu_max - 5.0e-4 * 0.85) < 1.0e-15);
    } else if (a.identity.type == 1) {
      ++count_1;
      assert(std::abs(a.mu_max - 5.0e-4 * 0.80) < 1.0e-15);
    }
  }
  assert(count_0 > 15);   // divided beyond initial 10
  assert(count_1 >= 10);  // injected via immigration pulse
}

SimulationConfig make_col06_growth_mode_cfg(bool bulk_mode) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.seed = bulk_mode ? 5552ULL : 5551ULL;
  cfg.hdf5.enabled = false;
  cfg.dysbiosis_threshold = 0.0;
  cfg.domain.lo = {0.0, 0.0, 0.0};
  cfg.domain.hi = {120.0e-6, 120.0e-6, 120.0e-6};
  cfg.domain.grid_dx = 30.0e-6;
  cfg.time.bio_dt = 60.0;
  cfg.species_subset = "carbon_only";
  assert(InputParser::apply_flat_key(cfg, "carbon.initial_conc", "20.0"));
  assert(InputParser::apply_flat_key(cfg, "carbon.boundary_conc", "20.0"));
  disable_carbon_z_gradient(cfg);
  assert(InputParser::apply_flat_key(
      cfg, "carbon.bulk_chemostat_mode", bulk_mode ? "true" : "false"));
  cfg.advection.radial_turnover = 1.0e20;
  cfg.advection.distal_transit_time = 1.0e20;
  cfg.advection.peristaltic_enabled = false;
  cfg.advection.crypts_enabled = false;
  cfg.cell_bio.motility.enabled = false;
  cfg.vbf.mucin_liberation = 0.0;
  cfg.vbf.carbon_sink_vmax = 0.0;
  cfg.vbf.agent_carbon_coupling = 0.0;
  cfg.vbf.nutrient_sink = 0.0;
  cfg.fixes.metabolism.iron_uptake_enabled = false;
  cfg.fixes.metabolism.b12_uptake_enabled = false;
  cfg.fixes.metabolism.b12_growth_essential = false;
  cfg.fixes.metabolism.eut_enabled = false;
  cfg.enabled_fixes = {"metabolism"};

  SimulationConfig::InitialStrain s_strain;
  s_strain.type = 0;
  s_strain.count = 20;
  s_strain.mu_max = 4.0e-4;
  s_strain.growth_rate_multiplier = 1.0;

  SimulationConfig::InitialStrain r_strain;
  r_strain.type = 1;
  r_strain.count = 20;
  r_strain.mu_max = 4.0e-4;
  r_strain.growth_rate_multiplier = 0.85;

  cfg.initial_strains = {s_strain, r_strain};
  InputParser::finalize_config(cfg);
  return cfg;
}

struct GrowthTally {
  Real mass_s = 0.0;
  Real mass_r = 0.0;
  Real mu_s_sum = 0.0;
  Real mu_r_sum = 0.0;
  Int n_s = 0;
  Int n_r = 0;
};

GrowthTally tally_growth_by_type(const Simulation& sim) {
  GrowthTally tally;
  for (const Agent& a : sim.agents()) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.identity.type == 0) {
      tally.mass_s += a.biomass;
      tally.mu_s_sum += a.mu_realized;
      ++tally.n_s;
    } else if (a.identity.type == 1) {
      tally.mass_r += a.biomass;
      tally.mu_r_sum += a.mu_realized;
      ++tally.n_r;
    }
  }
  return tally;
}

void assert_growth_mode_outcome(const GrowthTally& tally, bool bulk_mode) {
  assert(tally.n_s > 20 && tally.n_r > 20);
  assert(tally.mass_r < tally.mass_s);
  const Real mean_mu_s = tally.mu_s_sum / static_cast<Real>(tally.n_s);
  const Real mean_mu_r = tally.mu_r_sum / static_cast<Real>(tally.n_r);
  assert(mean_mu_r < mean_mu_s);
  // In well-fed/uniform carbon, realized growth ratio matches 0.85 closely.
  if (!bulk_mode) return;
  const Real ratio = mean_mu_r / mean_mu_s;
  assert(std::abs(ratio - 0.85) < 0.02);
}

void test_col06_growth_rate_multiplier_inheritance_and_modes() {
  // 1. Inheritance across cell division and immigration pulses.
  {
    const SimulationConfig cfg = make_col06_inheritance_cfg();
    Simulation sim;
    sim.init(cfg);
    for (Int s = 0; s < 40; ++s) {
      sim.step(cfg.time.bio_dt);
    }
    assert_multiplier_inheritance(sim);
  }

  // 2. Growth comparison in BOTH standard spatial metabolism and bulk
  //    chemostat mode (S multiplier=1.0 vs R multiplier=0.85).
  for (bool bulk_mode : {false, true}) {
    const SimulationConfig cfg = make_col06_growth_mode_cfg(bulk_mode);
    Simulation sim;
    sim.init(cfg);
    for (Int s = 0; s < 50; ++s) {
      sim.step(cfg.time.bio_dt);
    }
    assert_growth_mode_outcome(tally_growth_by_type(sim), bulk_mode);
  }

  std::cout << "[PASS] COL-06 growth_rate_multiplier inheritance and spatial/bulk modes\n";
}

}  // namespace

int main() {
  test_parser_validation_and_roundtrip();
  test_default_off_bit_for_bit_parity();
  test_col05_exogenous_filtrate_killing_and_decay();
  test_col05_lumped_grid_filtrate_without_grid_dumps();
  test_col06_global_position_mixing();
  test_col06_mixing_preserves_luminal_washout();
  test_col06_growth_rate_multiplier_inheritance_and_modes();
  std::cout << "All PR-D4 Layer-1 COL-05/COL-06 unit tests passed.\n";
  return 0;
}
