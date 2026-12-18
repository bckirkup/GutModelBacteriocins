/* -----------------------------------------------------------------------
   GutIBM – Example input file parsing tests
   ----------------------------------------------------------------------- */

#include "input_parser.h"
#include "config_json.h"
#include "simulation.h"
#include "founder_genotype.h"
#include "plasmid.h"
#include "error.h"
#include "species_names.h"
#include <array>
#include <cassert>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <ranges>
#include <string>
#include <fstream>
#include <sstream>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#ifndef GUTIBM_SOURCE_DIR
#define GUTIBM_SOURCE_DIR "."
#endif

using namespace gutibm;

class ScopedStrictConfig {
 public:
  ScopedStrictConfig(const ScopedStrictConfig&) = delete;
  ScopedStrictConfig& operator=(const ScopedStrictConfig&) = delete;

  explicit ScopedStrictConfig(const char* value) {
    const char* previous = std::getenv("GUTIBM_STRICT_CONFIG");
    had_previous_ = previous != nullptr;
    if (had_previous_) {
      previous_ = previous;
    }
    if (value == nullptr) {
      unsetenv("GUTIBM_STRICT_CONFIG");
    } else {
      setenv("GUTIBM_STRICT_CONFIG", value, 1);
    }
  }

  ~ScopedStrictConfig() {
    if (had_previous_) {
      setenv("GUTIBM_STRICT_CONFIG", previous_.c_str(), 1);
    } else {
      unsetenv("GUTIBM_STRICT_CONFIG");
    }
  }

 private:
  bool had_previous_ = false;
  std::string previous_;
};

class ScopedCerrCapture {
 public:
  ScopedCerrCapture() : previous_(std::cerr.rdbuf(buffer_.rdbuf())) {}

  ~ScopedCerrCapture() { std::cerr.rdbuf(previous_); }

  std::string str() const { return buffer_.str(); }

 private:
  std::stringstream buffer_;
  std::streambuf* previous_;
};

SimulationConfig parse_lenient_config(const std::string& path,
                                      std::string& warnings) {
  ScopedStrictConfig strict_config("0");
  ScopedCerrCapture capture;
  SimulationConfig cfg = InputParser::parse(path);
  warnings = capture.str();
  return cfg;
}

std::string expect_config_error(const std::string& path) {
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError& error) {
    return error.what();
  }
  assert(false && "InputParser::parse unexpectedly accepted invalid config");
  return {};
}

void test_single_colony_example() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/examples/single_colony/input.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.time.total_time - 86400.0) < 1e-6);
  assert(std::abs(cfg.time.bio_dt - 60.0) < 1e-6);
  assert(cfg.seed == 12345);
  assert(std::abs(cfg.domain.hi[0] - 0.001) < 1e-12);
  assert(cfg.hdf5.filename == "single_colony_output.h5");
  assert(cfg.hdf5.schedule.agents == 60);
  assert(cfg.hdf5.schedule.provenance == 0);
  std::cout << "  test_single_colony_example: PASSED\n";
}

void test_diversity_paradox_example() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/examples/diversity_paradox/input.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.time.total_time - 604800.0) < 1e-6);
  assert(cfg.seed == 42);
  assert(std::abs(cfg.domain.hi[0] - 0.002) < 1e-12);
  assert(cfg.hdf5.filename == "diversity_paradox_output.h5");
  assert(cfg.qssa.use_fmm == true);
  assert(std::abs(cfg.qssa.fmm_theta - 0.5) < 1e-12);
  assert(std::abs(cfg.qssa.toxin_cutoff - 200e-6) < 1e-15);
  assert(!cfg.qssa.fmm_near_cutoff.has_value());
  assert(std::abs(cfg.qssa.effective_fmm_near_cutoff() - 200e-6) < 1e-15);
  assert(std::abs(cfg.qssa.nutrient_cutoff - 50e-6) < 1e-15);
  std::cout << "  test_diversity_paradox_example: PASSED\n";
}

void test_single_colony_peristaltic_keys() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/examples/single_colony/input.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.advection.peristaltic_enabled == true);
  assert(std::abs(cfg.advection.peristaltic_period - 20.0) < 1e-12);
  assert(std::abs(cfg.advection.peristaltic_amplitude - 0.5) < 1e-12);
  assert(std::abs(cfg.advection.peristaltic_wavelength - 0.001) < 1e-15);
  std::cout << "  test_single_colony_peristaltic_keys: PASSED\n";
}

void test_fmm_peristaltic_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_fmm_peristaltic.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.time.total_time - 3600.0) < 1e-6);
  assert(cfg.seed == 99);
  assert(cfg.advection.peristaltic_enabled == true);
  assert(std::abs(cfg.advection.peristaltic_period - 15.0) < 1e-12);
  assert(std::abs(cfg.advection.peristaltic_amplitude - 0.3) < 1e-12);
  assert(std::abs(cfg.advection.peristaltic_wavelength - 0.0005) < 1e-15);
  assert(cfg.qssa.use_fmm == true);
  assert(std::abs(cfg.qssa.fmm_theta - 0.3) < 1e-12);
  assert(cfg.qssa.fmm_expansion_order == 2);
  assert(std::abs(cfg.qssa.toxin_cutoff - 100e-6) < 1e-15);
  assert(cfg.qssa.fmm_near_cutoff.has_value());
  assert(std::abs(*cfg.qssa.fmm_near_cutoff - 40e-6) < 1e-15);
  assert(std::abs(cfg.qssa.effective_fmm_near_cutoff() - 40e-6) < 1e-15);
  assert(std::abs(cfg.qssa.nutrient_cutoff - 25e-6) < 1e-15);
  const std::string resolved = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, resolved));
  assert(roundtrip.qssa.fmm_near_cutoff.has_value());
  assert(std::abs(*roundtrip.qssa.fmm_near_cutoff - 40e-6) < 1e-15);
  assert(std::abs(roundtrip.qssa.toxin_cutoff - 100e-6) < 1e-15);
  std::cout << "  test_fmm_peristaltic_fixture: PASSED\n";
}

void test_strain_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_strains.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.initial_strains.size() == 2);

  const auto& resident = cfg.initial_strains[0];
  assert(resident.type == 1);
  assert(resident.count == 12);
  assert(std::abs(resident.mu_max - 5.5e-4) < 1e-12);
  assert(resident.plasmids.size() == 1);
  assert(resident.plasmids[0] == "ColE1");
  assert(resident.conjugative == false);
  assert(resident.receptor_expression.size() == 2);
  assert(std::abs(resident.receptor_expression.at("BtuB")) < 1e-15);
  assert(std::abs(resident.receptor_expression.at("FepA") - 0.35) < 1e-12);
  assert(std::abs(cfg.b12_initial_conc - 3e-4) < 1e-15);
  assert(std::abs(cfg.fixes.bacteriocin.mucin_charge.r_min - 1.4) < 1e-12);
  assert(std::abs(cfg.fixes.bacteriocin.mucin_charge.amplitude - 42.0) < 1e-12);
  assert(std::abs(cfg.fixes.bacteriocin.mucin_charge.dz_half - 1.1) < 1e-12);
  assert(std::abs(cfg.fixes.bacteriocin.mucin_charge.width - 0.8) < 1e-12);
  assert(std::abs(cfg.fixes.bacteriocin.mucin_charge.ph - 6.8) < 1e-12);
  const auto b12 = std::ranges::find_if(
      cfg.chemicals,
      [](const ChemicalSpec& chemical) { return chemical.name == species::B12; });
  assert(b12 != cfg.chemicals.end());
  assert(std::abs(b12->initial_conc - 3e-4) < 1e-15);
  assert(std::abs(b12->boundary_conc - 3e-4) < 1e-15);
  assert(cfg.plasmid_overrides.size() == 1);
  const auto& colE1 = cfg.plasmid_overrides.at("ColE1");
  assert(colE1.retardation.has_value() && std::abs(*colE1.retardation - 25.0) < 1e-12);
  assert(colE1.diff_coeff.has_value() && std::abs(*colE1.diff_coeff - 8e-11) < 1e-20);
  assert(colE1.burst_size.has_value() && std::abs(*colE1.burst_size - 2e5) < 1e-6);
  SimulationConfig release_cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      release_cfg, "plasmid_overrides.ColIa.release_mode", "sos_lysis"));
  const BICluster colia = configured_plasmid_cluster(
      release_cfg, *PlasmidLibrary::find("ColIa"));
  assert(colia.release_mode == ReleaseMode::SOS_LYSIS);
  SimulationConfig release_roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(
      release_roundtrip, ConfigJson::serialize_document(release_cfg)));
  assert(release_roundtrip.plasmid_overrides.at("ColIa").release_mode
         == ReleaseMode::SOS_LYSIS);
  const std::string resolved = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, resolved));
  assert(std::abs(roundtrip.b12_initial_conc - 3e-4) < 1e-15);
  assert(std::abs(roundtrip.fixes.bacteriocin.mucin_charge.r_min - 1.4) < 1e-12);
  assert(std::abs(roundtrip.fixes.bacteriocin.mucin_charge.amplitude - 42.0) < 1e-12);
  assert(std::abs(roundtrip.fixes.bacteriocin.mucin_charge.dz_half - 1.1) < 1e-12);
  assert(std::abs(roundtrip.fixes.bacteriocin.mucin_charge.width - 0.8) < 1e-12);
  assert(std::abs(roundtrip.fixes.bacteriocin.mucin_charge.ph - 6.8) < 1e-12);
  const auto roundtrip_override = roundtrip.plasmid_overrides.find("ColE1");
  assert(roundtrip_override != roundtrip.plasmid_overrides.end());
  assert(roundtrip_override->second.retardation.has_value()
         && std::abs(*roundtrip_override->second.retardation - 25.0) < 1e-12);

  const auto& immigrant = cfg.initial_strains[1];
  assert(immigrant.type == 2);
  assert(immigrant.count == 4);
  assert(immigrant.plasmids.empty());
  std::cout << "  test_strain_fixture: PASSED\n";
}

void test_new_config_names_reject_unknown_values() {
  const std::string receptor_path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_invalid_receptor.json";
  bool receptor_rejected = false;
  try {
    (void)InputParser::parse(receptor_path);
  } catch (const ConfigError&) {
    receptor_rejected = true;
  }
  assert(receptor_rejected);

  const std::string plasmid_path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_invalid_plasmid_override.json";
  bool plasmid_rejected = false;
  try {
    (void)InputParser::parse(plasmid_path);
  } catch (const ConfigError&) {
    plasmid_rejected = true;
  }
  assert(plasmid_rejected);
  std::cout << "  test_new_config_names_reject_unknown_values: PASSED\n";
}

void test_carbon_maintenance_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_carbon_maintenance.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.fixes.metabolism.carbon_maintenance_rate - 2.0e-5)
         < 1.0e-15);
  const std::string resolved = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, resolved));
  assert(std::abs(roundtrip.fixes.metabolism.carbon_maintenance_rate - 2.0e-5)
         < 1.0e-15);
  std::cout << "  test_carbon_maintenance_fixture: PASSED\n";
}

void test_metabolic_mode_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_metabolic_mode.json";
  const SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.chem_env.oxygen.metabolic_switch_enabled);
  assert(std::abs(cfg.chem_env.oxygen.mu_crit - 2.5e-4) < 1e-12);
  assert(std::abs(cfg.chem_env.oxygen.anaerobic_carbon_cost_factor - 4.4)
         < 1e-12);
  assert(cfg.fixes.metabolism.acid_inhibition_enabled);
  assert(std::abs(cfg.fixes.metabolism.acid_inhibition_Ki - 45.0) < 1e-12);
  const std::string resolved = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, resolved));
  assert(roundtrip.chem_env.oxygen.metabolic_switch_enabled);
  assert(roundtrip.fixes.metabolism.acid_inhibition_enabled);
  std::cout << "  test_metabolic_mode_fixture: PASSED\n";
}

void test_immigration_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_immigration.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.immigration.enabled);
  assert(cfg.immigration.count == 2);
  assert(cfg.immigration.strain_index == 1);
  assert(cfg.immigration.placement == "z_slab");
  assert(cfg.immigration.schedule == "pulse");
  assert(std::abs(cfg.immigration.z_min - 1e-6) < 1e-15);
  assert(std::abs(cfg.immigration.z_max - 20e-6) < 1e-15);
  std::cout << "  test_immigration_fixture: PASSED\n";
}

void test_initial_population_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_initial_population.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.initial_population.placement == "z_slab");
  assert(std::abs(cfg.initial_population.z_min - 2e-6) < 1e-15);
  assert(std::abs(cfg.initial_population.z_max - 12e-6) < 1e-15);
  assert(std::abs(cfg.initial_population.anatomic_exclusion_floor - 21e-6)
         < 1e-15);
  assert(std::abs(cfg.initial_population.anatomic_exponential_scale - 42e-6)
         < 1e-15);
  assert(std::abs(cfg.initial_population.anatomic_outer_extent - 145e-6)
         < 1e-15);
  const std::string serialized = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, serialized));
  assert(std::abs(roundtrip.initial_population.anatomic_exclusion_floor
                  - 21e-6) < 1e-15);
  assert(std::abs(roundtrip.initial_population.anatomic_exponential_scale
                  - 42e-6) < 1e-15);
  assert(std::abs(roundtrip.initial_population.anatomic_outer_extent
                  - 145e-6) < 1e-15);
  std::cout << "  test_initial_population_fixture: PASSED\n";
}

void test_washout_trap_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_washout_trap.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.advection.washout_trap == WashoutTrapMode::IMPOSED);
  std::cout << "  test_washout_trap_fixture: PASSED\n";
}

void test_washout_trap_advection_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_washout_trap_advection.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.advection.washout_trap == WashoutTrapMode::IMPOSED);
  std::cout << "  test_washout_trap_advection_fixture: PASSED\n";
}

void test_washout_trap_rejects_invalid_value() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_washout_trap_invalid.json";
  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError& ex) {
    const std::string message = ex.what();
    threw = message.find("washout.trap") != std::string::npos
        && message.find("emergent") != std::string::npos
        && message.find("imposed") != std::string::npos;
  }
  assert(threw);
  std::cout << "  test_washout_trap_rejects_invalid_value: PASSED\n";
}

void test_initial_population_rejects_invalid_band() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_initial_population.json";
  SimulationConfig cfg = InputParser::parse(path);
  cfg.initial_population.z_min = 20e-6;
  cfg.initial_population.z_max = 10e-6;
  bool rejected = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected = std::string(error.what()).find("initial_population.z_min") !=
               std::string::npos;
  }
  assert(rejected);
  std::cout << "  test_initial_population_rejects_invalid_band: PASSED\n";
}

void test_anatomic_population_rejects_invalid_values() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.initial_population.placement = "anatomic";
  cfg.domain.hi[2] = 300e-6;

  cfg.initial_population.anatomic_exponential_scale = 0.0;
  bool rejected_scale = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected_scale = std::string(error.what()).find(
        "initial_population.anatomic_exponential_scale") != std::string::npos;
  }
  assert(rejected_scale);

  cfg = InputParser::default_config();
  cfg.initial_population.placement = "anatomic";
  cfg.domain.hi[2] = 300e-6;
  cfg.initial_population.anatomic_outer_extent =
      cfg.initial_population.anatomic_exclusion_floor;
  bool rejected_extent = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected_extent = std::string(error.what()).find(
        "initial_population.anatomic_outer_extent") != std::string::npos;
  }
  assert(rejected_extent);

  cfg = InputParser::default_config();
  cfg.initial_population.placement = "anatomic";
  cfg.domain.hi[2] = 300e-6;
  cfg.initial_population.anatomic_exclusion_floor = -1.0;
  bool rejected_floor = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected_floor = std::string(error.what()).find(
        "initial_population.anatomic_exclusion_floor") != std::string::npos;
  }
  assert(rejected_floor);

  cfg = InputParser::default_config();
  cfg.initial_population.placement = "anatomic";
  cfg.initial_population.anatomic_exclusion_floor = cfg.domain.hi[2];
  bool rejected_floor_outside_domain = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected_floor_outside_domain = std::string(error.what()).find(
        "initial_population.anatomic_exclusion_floor") != std::string::npos;
  }
  assert(rejected_floor_outside_domain);

  cfg = InputParser::default_config();
  cfg.initial_population.placement = "anatomic";
  cfg.initial_population.anatomic_outer_extent = cfg.domain.hi[2] + 1e-6;
  bool rejected_extent_outside_domain = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    rejected_extent_outside_domain = std::string(error.what()).find(
        "initial_population.anatomic_outer_extent") != std::string::npos;
  }
  assert(rejected_extent_outside_domain);
  std::cout << "  test_anatomic_population_rejects_invalid_values: PASSED\n";
}

void test_diversity_paradox_strains() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/examples/diversity_paradox/input.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.initial_strains.size() == 2);
  assert(cfg.initial_strains[0].plasmids.size() == 2);
  assert(cfg.initial_strains[0].plasmids[0] == "ColE1");
  assert(cfg.initial_strains[0].plasmids[1] == "ColB");
  assert(cfg.initial_strains[1].count == 100);
  std::cout << "  test_diversity_paradox_strains: PASSED\n";
}

void test_strain_spawn_integration() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_strains.json";
  SimulationConfig cfg = InputParser::parse(path);
  cfg.domain.hi = {50e-6, 50e-6, 25e-6};
  cfg.hdf5.enabled = false;
  cfg.time.total_time = 1.0;

  Simulation sim;
  sim.init(cfg);

  Int with_bi = 0;
  Int resistant_with_knockout = 0;
  Int with_transport_override = 0;
  for (const Agent& a : sim.agents()) {
    if (!a.genome.bi_loci.empty()) {
      ++with_bi;
      const auto& bi = a.genome.bi_loci.front();
      if (std::abs(bi.retardation - 25.0) < 1e-12
          && std::abs(bi.diff_coeff - 8.0e-11) < 1e-20
          && std::abs(bi.burst_size - 200000.0) < 1e-6) {
        ++with_transport_override;
      }
    }
    if (a.identity.type == 1
        && std::abs(a.receptor_expr_base[to_underlying(ReceptorType::BtuB)]) < 1e-15
        && a.state == PhenoState::RESISTANT
        && std::abs(a.genome.receptor_expression[to_underlying(ReceptorType::BtuB)]) < 1e-15) {
      ++resistant_with_knockout;
    }
  }
  assert(with_bi > 0);
  assert(with_transport_override == with_bi);
  assert(resistant_with_knockout > 0);
  std::cout << "  test_strain_spawn_integration: PASSED\n";
}

void test_fixes_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_fixes.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.enabled_fixes.size() == 2);
  assert(cfg.enabled_fixes[0] == "metabolism");
  assert(cfg.enabled_fixes[1] == "mechanics");
  assert(cfg.initial_strains.size() == 1);
  assert(cfg.initial_strains[0].count == 10);

  cfg.hdf5.enabled = false;
  Simulation sim;
  sim.init(cfg);
  auto names = sim.fix_names();
  assert(names.size() == 2);
  assert(names[0] == "metabolism");
  assert(names[1] == "mechanics");
  std::cout << "  test_fixes_fixture: PASSED\n";
}

void test_json_document_parser() {
  const std::string json = R"({
    "_comment": "inline JSON document test \u2014 batch rewrite \ud83d\ude80",
    "total_time": 1234,
    "seed": 99,
    "hdf5_file": "batch\u0020output.h5",
    "peristaltic_enabled": true,
    "initial_strains": [
      {"type": 1, "count": 3, "mu_max": 5e-4, "plasmids": ["ColE1"], "conjugative": false}
    ],
    "fixes": ["metabolism"]
  })";

  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_inline_json_doc.json";
  {
    std::ofstream out(path);
    out << json;
  }

  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.time.total_time - 1234.0) < 1e-6);
  assert(cfg.seed == 99);
  assert(cfg.hdf5.filename == "batch output.h5");
  assert(cfg.advection.peristaltic_enabled == true);
  assert(cfg.initial_strains.size() == 1);
  assert(cfg.initial_strains[0].plasmids[0] == "ColE1");
  assert(cfg.enabled_fixes.size() == 1);
  assert(cfg.enabled_fixes[0] == "metabolism");
  std::remove(path.c_str());
  std::cout << "  test_json_document_parser: PASSED\n";
}

void test_json_large_integer_round_trip() {
  const std::string json = R"({
    "seed": 20260828,
    "immigration": {"step": 1234567},
    "restart": {"interval_steps": 2345678},
    "hdf5": {"schedule": {"summary": 3456789}}
  })";
  const std::string path =
      std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_large_integer_doc.json";
  {
    std::ofstream out(path);
    out << json;
  }

  std::stringstream err;
  std::streambuf* old_err = std::cerr.rdbuf(err.rdbuf());
  SimulationConfig cfg = InputParser::parse(path);
  std::cerr.rdbuf(old_err);
  std::remove(path.c_str());

  const std::string warnings = err.str();
  if (!warnings.empty()) {
    std::cerr << "large integer parse warnings:\n" << warnings;
  }
  assert(warnings.empty());
  assert(cfg.seed == 20260828ULL);
  assert(cfg.immigration.step == 1234567);
  assert(cfg.restart.interval_steps == 2345678);
  assert(cfg.hdf5.schedule.summary == 3456789);

  std::stringstream roundtrip_err;
  old_err = std::cerr.rdbuf(roundtrip_err.rdbuf());
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(
      roundtrip, ConfigJson::serialize_document(cfg)));
  std::cerr.rdbuf(old_err);
  assert(roundtrip_err.str().empty());
  assert(roundtrip.seed == 20260828ULL);
  assert(roundtrip.immigration.step == 1234567);
  assert(roundtrip.restart.interval_steps == 2345678);
  assert(roundtrip.hdf5.schedule.summary == 3456789);

  const std::string large_seed_json = R"({"seed": 12345678901})";
  const std::string large_seed_path =
      std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_large_seed_doc.json";
  {
    std::ofstream out(large_seed_path);
    out << large_seed_json;
  }
  err.str("");
  err.clear();
  old_err = std::cerr.rdbuf(err.rdbuf());
  SimulationConfig large_seed = InputParser::parse(large_seed_path);
  std::cerr.rdbuf(old_err);
  std::remove(large_seed_path.c_str());
  assert(err.str().empty());
  assert(large_seed.seed == 12345678901ULL);

  std::cout << "  test_json_large_integer_round_trip: PASSED\n";
}

void test_malformed_numeric_warnings_json() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_bad_numeric.json";

  std::string warnings;
  SimulationConfig cfg = parse_lenient_config(path, warnings);

  assert(std::abs(cfg.domain.hi[0]) < 1e-15);
  assert(cfg.seed == 0);

  assert(warnings.find("domain_x") != std::string::npos);
  assert(warnings.find("1mm") != std::string::npos);
  assert(warnings.find("seed") != std::string::npos);
  assert(warnings.find("not_a_number") != std::string::npos);
  std::cout << "  test_malformed_numeric_warnings_json: PASSED\n";
}

void test_malformed_numeric_warnings_legacy() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_bad_numeric.legacy";

  std::string warnings;
  SimulationConfig cfg = parse_lenient_config(path, warnings);

  assert(std::abs(cfg.domain.hi[0]) < 1e-15);
  assert(cfg.seed == 0);

  assert(warnings.find("domain_x") != std::string::npos);
  assert(warnings.find("1mm") != std::string::npos);
  std::cout << "  test_malformed_numeric_warnings_legacy: PASSED\n";
}

void test_chem_env_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_chem_env.json";
  SimulationConfig cfg = InputParser::parse(path);

  assert(cfg.chem_env.oxygen.enabled == true);
  assert(std::abs(cfg.chem_env.oxygen.epithelial_conc - 60e-6) < 1e-15);
  assert(std::abs(cfg.chem_env.oxygen.boost_max - 1.8) < 1e-12);

  assert(cfg.chem_env.acetate.enabled == true);
  assert(std::abs(cfg.chem_env.acetate.vbf_production - 2e-3) < 1e-12);
  assert(std::abs(cfg.chem_env.acetate.overflow_rate - 2e-15) < 1e-18);

  assert(cfg.chem_env.mucin.enabled == true);
  assert(std::abs(cfg.chem_env.mucin.initial_conc - 2e-2) < 1e-12);
  assert(std::abs(cfg.chem_env.mucin.k_liberation - 2e-4) < 1e-12);

  assert(cfg.chem_env.protease.enabled == false);
  assert(std::abs(cfg.chem_env.protease.default_half_life - 1200.0) < 1e-6);
  assert(std::abs(cfg.chem_env.protease.dilution_rate - 2e-4) < 1e-12);

  assert(std::abs(cfg.chem_env.siderophore.secretion_rate - 1e-5) < 1e-12);
  assert(std::abs(cfg.chem_env.siderophore.Vmax_reimport - 1e-5) < 1e-12);

  assert(cfg.chem_env.ferrichrome.enabled == true);
  assert(std::abs(cfg.chem_env.ferrichrome.initial_conc - 2e-6) < 1e-15);
  assert(std::abs(cfg.chem_env.ferrichrome.boundary_conc - 4e-6) < 1e-15);
  assert(std::abs(cfg.carbon_boundary_conc - 7e-3) < 1e-15);
  assert(cfg.chemistry_decomposition == "slab");

  bool has_oxygen = false;
  bool has_acetate = false;
  bool has_mucin = false;
  bool has_ferrichrome = false;
  for (const auto& spec : cfg.chemicals) {
    if (spec.name == "oxygen") {
      has_oxygen = true;
      assert(std::abs(spec.boundary_conc - 60e-6) < 1e-15);
    } else if (spec.name == "acetate") {
      has_acetate = true;
    } else if (spec.name == "mucin") {
      has_mucin = true;
      assert(std::abs(spec.initial_conc - 2e-2) < 1e-12);
    } else if (spec.name == "ferrichrome") {
      has_ferrichrome = true;
      assert(std::abs(spec.initial_conc - 2e-6) < 1e-15);
      assert(std::abs(spec.boundary_conc - 4e-6) < 1e-15);
    } else if (spec.name == "carbon") {
      assert(std::abs(spec.boundary_conc - 7e-3) < 1e-15);
    }
  }
  assert(has_oxygen);
  assert(has_acetate);
  assert(has_mucin);
  assert(has_ferrichrome);

  std::cout << "  test_chem_env_fixture: PASSED\n";
}

void test_layer3_flora_density_defaults_and_override() {
  SimulationConfig cfg = InputParser::default_config();
  const auto& regions = cfg.layer3;
  const Real declared = Layer3RegionConfig{}.flora_density_cfu_ml;
  assert(declared == 1.0e8);
  assert(regions.cecum.flora_density_cfu_ml == declared);
  assert(regions.transverse.flora_density_cfu_ml == declared);
  assert(regions.descending.flora_density_cfu_ml == declared);

  const Real declared_area = Layer3RegionConfig{}.mucosal_area_m2;
  assert(declared_area == 0.10);
  const Layer3HostPreset* human = find_layer3_host_preset("human_mri");
  assert(human != nullptr);
  assert(regions.cecum.mucosal_area_m2 == human->cecum_mucosal_area_m2);
  assert(regions.transverse.mucosal_area_m2 ==
         human->transverse_mucosal_area_m2);
  assert(regions.cecum.mucus_accessibility ==
         human->cecum_mucus_accessibility);
  assert(regions.transverse.mucus_accessibility ==
         human->transverse_mucus_accessibility);
  assert(regions.descending.mucus_accessibility ==
         human->descending_mucus_accessibility);
  assert(InputParser::apply_flat_key(
      cfg, "layer3.cecum_mucosal_area_m2", "0.05"));
  assert(regions.cecum.mucosal_area_m2 == 0.05);
  assert(regions.transverse.mucosal_area_m2 ==
         human->transverse_mucosal_area_m2);

  assert(InputParser::apply_flat_key(
      cfg, "layer3.transverse_flora_density_cfu_ml", "2e8"));
  assert(regions.transverse.flora_density_cfu_ml == 2.0e8);
  assert(regions.cecum.flora_density_cfu_ml == declared);
  assert(regions.descending.flora_density_cfu_ml == declared);

  assert(regions.cecum.scalar_mix_h == 0.0);
  assert(regions.transverse.scalar_mix_h == 0.0);
  assert(regions.descending.scalar_mix_h == 0.0);
  assert(InputParser::apply_flat_key(cfg, "layer3.cecum_scalar_mix_h", "6.0"));
  assert(InputParser::apply_flat_key(
      cfg, "layer3.transverse_scalar_mix_h", "4.0"));
  assert(InputParser::apply_flat_key(
      cfg, "layer3.descending_scalar_mix_h", "5.0"));
  assert(std::abs(regions.cecum.scalar_mix_h - 6.0) < 1e-12);
  assert(std::abs(regions.transverse.scalar_mix_h - 4.0) < 1e-12);
  assert(std::abs(regions.descending.scalar_mix_h - 5.0) < 1e-12);

  for (const char* key : {"layer3.cecum_scalar_mix_h",
                          "layer3.transverse_scalar_mix_h",
                          "layer3.descending_scalar_mix_h"}) {
    SimulationConfig bad = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(bad, key, "-0.5");
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }
}

void test_carbon_z_amplitude_parser_keys() {
  const std::array<std::string, 2> amplitude_keys = {
      "carbon.z_amplitude", "carbon_z_amplitude"};
  const std::array<bool, 2> boundary_first = {true, false};
  for (const std::string& amplitude_key : amplitude_keys) {
    for (const bool apply_boundary_first : boundary_first) {
      SimulationConfig cfg = InputParser::default_config();
      if (apply_boundary_first) {
        assert(InputParser::apply_flat_key(
            cfg, "carbon.boundary_conc", "1e-3"));
        assert(InputParser::apply_flat_key(cfg, amplitude_key, "4e-3"));
      } else {
        assert(InputParser::apply_flat_key(cfg, amplitude_key, "4e-3"));
        assert(InputParser::apply_flat_key(
            cfg, "carbon.boundary_conc", "1e-3"));
      }

      const auto carbon = std::ranges::find_if(
          cfg.chemicals,
          [](const ChemicalSpec& spec) { return spec.name == species::CARBON; });
      assert(carbon != cfg.chemicals.end());
      assert(std::abs(cfg.carbon_z_amplitude - 4e-3) < 1e-15);
      assert(std::abs(carbon->initial_conc - 4e-3) < 1e-15);
      assert(std::abs(carbon->boundary_conc - 1e-3) < 1e-15);
    }
  }

  SimulationConfig boundary_only = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      boundary_only, "carbon_boundary_conc", "1e-3"));
  const auto carbon = std::ranges::find_if(
      boundary_only.chemicals,
      [](const ChemicalSpec& spec) { return spec.name == species::CARBON; });
  assert(carbon != boundary_only.chemicals.end());
  assert(std::abs(carbon->initial_conc - 1e-3) < 1e-15);
  assert(std::abs(carbon->boundary_conc - 1e-3) < 1e-15);
  std::cout << "  test_carbon_z_amplitude_parser_keys: PASSED\n";
}

void test_epithelial_boundary_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_epithelial_boundary.json";
  const SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.carbon_epithelial_boundary == "robin");
  assert(std::abs(cfg.carbon_epithelial_transfer_coeff - 2.5e-5) < 1e-15);
  assert(std::abs(cfg.carbon_epithelial_flux - 3.5e-7) < 1e-18);
  bool found = false;
  for (const auto& spec : cfg.chemicals) {
    if (spec.name == "carbon") {
      found = true;
      assert(spec.epithelial_boundary_mode
             == EpithelialBoundaryMode::Robin);
      assert(std::abs(spec.epithelial_transfer_coeff - 2.5e-5) < 1e-15);
      assert(std::abs(spec.epithelial_flux - 3.5e-7) < 1e-18);
    }
  }
  assert(found);
  std::cout << "  test_epithelial_boundary_fixture: PASSED\n";
}

void test_operating_envelope_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR) +
                           "/tests/fixtures/parser_operating_envelope.json";
  const SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.dysbiosis_threshold - 1.0e8) < 1.0);
  assert(std::abs(cfg.dysbiosis_sampling_interval - 300.0) < 1e-12);
  assert(cfg.dysbiosis_sample_count == 7);
  std::cout << "  test_operating_envelope_fixture: PASSED\n";
}

void test_fix_tunables_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_fix_tunables.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(std::abs(cfg.fixes.receptor.kd_colicinE_btuB - 1e-9) < 1e-15);
  assert(std::abs(cfg.fixes.receptor.kill_rate_colicin - 2e-3) < 1e-12);
  assert(std::abs(cfg.fixes.receptor.immunity_factor - 0.0005) < 1e-12);
  assert(std::abs(cfg.fixes.conjugation.base_transfer_rate - 2e-4) < 1e-12);
  assert(std::abs(cfg.fixes.conjugation.plasmid_copy_cost - 0.15) < 1e-12);
  assert(cfg.fixes.conjugation.pili_heterogeneity == true);
  assert(std::abs(cfg.fixes.conjugation.pili_length_min - 2e-6) < 1e-15);
  assert(std::abs(cfg.fixes.conjugation.pili_length_max - 3e-6) < 1e-15);
  assert(std::abs(cfg.fixes.mutation.bi_duplication_rate - 1e-4) < 1e-12);
  assert(cfg.fixes.mutation.max_bi_loci == 6);
  assert(std::abs(cfg.fixes.mutation.immunity_escape_prob - 0.75) < 1e-12);
  assert(std::abs(cfg.fixes.metabolism.bacteriostasis_threshold - 2e-4)
         < 1e-12);
  assert(cfg.hdf5.schedule.provenance == 7);
  std::cout << "  test_fix_tunables_fixture: PASSED\n";
}

void test_unknown_key_warning_json() {
  const std::string json = R"({
    "_comment": "unknown key warning test",
    "total_time": 100,
    "bogus_key_xyz": 5,
    "another.unknown_key": true,
    "bogus_object": {"nested": 1},
    "siderophore.recapture_fraction": 0.5
  })";

  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_unknown_key_doc.json";
  {
    std::ofstream out(path);
    out << json;
  }

  std::string warnings;
  SimulationConfig cfg = parse_lenient_config(path, warnings);
  std::remove(path.c_str());

  // Known key still applied.
  assert(std::abs(cfg.time.total_time - 100.0) < 1e-6);

  // Unknown keys are surfaced.
  assert(warnings.find("bogus_key_xyz") != std::string::npos);
  assert(warnings.find("another.unknown_key") != std::string::npos);
  assert(warnings.find("bogus_object") != std::string::npos);
  assert(warnings.find("siderophore.recapture_fraction") != std::string::npos);
  // Comment keys and recognized keys are not flagged.
  assert(warnings.find("_comment") == std::string::npos);
  assert(warnings.find("'total_time'") == std::string::npos);
  std::cout << "  test_unknown_key_warning_json: PASSED\n";
}

void test_unknown_key_warning_legacy() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_unknown_key.legacy";
  {
    std::ofstream out(path);
    out << "total_time: 200\n";
    out << "made_up_key: 3\n";
    out << "_comment: ignore me\n";
  }

  std::string warnings;
  SimulationConfig cfg = parse_lenient_config(path, warnings);
  std::remove(path.c_str());

  assert(std::abs(cfg.time.total_time - 200.0) < 1e-6);
  assert(warnings.find("made_up_key") != std::string::npos);
  assert(warnings.find("_comment") == std::string::npos);
  std::cout << "  test_unknown_key_warning_legacy: PASSED\n";
}

void test_gpu_enabled_fixture() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_gpu.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.gpu.enabled == true);
  assert(cfg.gpu.device_id == 0);
  std::cout << "  test_gpu_enabled_fixture: PASSED\n";
}

void test_strict_config_aborts_on_bad_numeric() {
  std::string path = std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_bad_numeric.json";

  ScopedStrictConfig strict_config("1");

  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }

  assert(threw);
  std::cout << "  test_strict_config_aborts_on_bad_numeric: PASSED\n";
}

void test_default_config_aborts_on_unknown_key() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_strict_unknown_key.json";
  {
    std::ofstream out(path);
    out << "{\"strict_unknown_key\": 1}\n";
  }
  ScopedStrictConfig strict_config(nullptr);

  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }

  std::remove(path.c_str());
  assert(threw);
  std::cout << "  test_default_config_aborts_on_unknown_key: PASSED\n";
}

void test_missing_named_config_aborts() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_missing_config_file.json";
  std::remove(path.c_str());

  bool threw = false;
  std::string message;
  try {
    (void)InputParser::parse(path);
  } catch (const IOError& error) {
    threw = true;
    message = error.what();
  }

  assert(threw);
  assert(message.find(path) != std::string::npos);
  std::cout << "  test_missing_named_config_aborts: PASSED\n";
}

void test_malformed_json_is_fatal() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_malformed_json_doc.json";
  {
    std::ofstream out(path);
    out << R"({"total_time": 123, "seed": })";
  }

  const std::string message = expect_config_error(path);
  std::remove(path.c_str());

  assert(message.find("JSON") != std::string::npos);
  std::cout << "  test_malformed_json_is_fatal: PASSED\n";
}

void test_legacy_flat_key_file_still_parses() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_valid_flat_config.legacy";
  {
    std::ofstream out(path);
    out << "total_time: 321\n";
    out << "seed: 77\n";
  }

  const SimulationConfig cfg = InputParser::parse(path);
  std::remove(path.c_str());

  assert(std::abs(cfg.time.total_time - 321.0) < 1e-12);
  assert(cfg.seed == 77);
  std::cout << "  test_legacy_flat_key_file_still_parses: PASSED\n";
}

void test_invalid_numeric_strict_by_default_and_lenient_by_opt_in() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_invalid_numeric_config.legacy";
  {
    std::ofstream out(path);
    out << "domain_x: not_a_number\n";
  }

  ScopedStrictConfig strict_config(nullptr);

  bool strict_threw = false;
  std::string strict_message;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError& error) {
    strict_threw = true;
    strict_message = error.what();
  }
  assert(strict_threw);
  assert(strict_message.find("domain_x") != std::string::npos);

  std::string warnings;
  const SimulationConfig lenient = parse_lenient_config(path, warnings);
  std::remove(path.c_str());

  assert(std::abs(lenient.domain.hi[0]) < 1e-15);
  assert(warnings.find("domain_x") != std::string::npos);
  std::cout << "  test_invalid_numeric_strict_by_default_and_lenient_by_opt_in:"
            << " PASSED\n";
}

void test_malformed_initial_strains_array_is_fatal() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_malformed_initial_strains.json";
  {
    std::ofstream out(path);
    out << R"({"initial_strains": [{"type": 1,}], "total_time": 7})";
  }

  const std::string message = expect_config_error(path);
  std::remove(path.c_str());

  assert(message.find("JSON") != std::string::npos);
  std::cout << "  test_malformed_initial_strains_array_is_fatal: PASSED\n";
}

void test_burst_release_tau_must_be_positive() {
  SimulationConfig cfg = InputParser::default_config();
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(cfg, "burst_release_tau", "0");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_burst_release_tau_must_be_positive: PASSED\n";
}

void test_chemistry_stride_requires_positive_integer() {
  for (const std::string value : {"0", "-2", "1.5", "abc"}) {
    SimulationConfig cfg = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(cfg, "chemistry_stride_x", value);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }
  std::cout << "  test_chemistry_stride_requires_positive_integer: PASSED\n";
}

void test_grid_halo_width_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_grid_halo_width.json";
  const SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.domain.grid_halo_width == 2);
  std::cout << "  test_grid_halo_width_fixture: PASSED\n";
}

void test_grid_halo_width_requires_positive_integer() {
  for (const std::string value : {"0", "-2", "1.5", "abc"}) {
    SimulationConfig cfg = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(cfg, "grid_halo_width", value);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }
  std::cout << "  test_grid_halo_width_requires_positive_integer: PASSED\n";
}

void test_delivery_far_field_radius_parser_and_slab_refusal() {
  const SimulationConfig defaults = InputParser::default_config();
  assert(std::abs(defaults.fixes.metabolism.delivery_far_field_radius - 1.0e-5)
         < 1.0e-18);

  SimulationConfig negative = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      negative, "delivery_far_field_radius", "-1e-6"));
  bool negative_refused = false;
  try {
    InputParser::finalize_config(negative);
  } catch (const ConfigError& error) {
    negative_refused = std::string(error.what()).find(
        "delivery_far_field_radius") != std::string::npos;
  }
  assert(negative_refused);

  SimulationConfig flat = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      flat, "delivery_far_field_radius", "1e-5"));
  assert(std::abs(flat.fixes.metabolism.delivery_far_field_radius - 1.0e-5)
         < 1.0e-18);
  SimulationConfig namespaced = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      namespaced, "metabolism.delivery_far_field_radius", "2e-5"));
  assert(std::abs(namespaced.fixes.metabolism.delivery_far_field_radius - 2.0e-5)
         < 1.0e-18);

  SimulationConfig json = InputParser::default_config();
  assert(ConfigJson::parse_document(
      json, R"({"delivery_far_field_radius":3e-5})"));
  assert(std::abs(json.fixes.metabolism.delivery_far_field_radius - 3.0e-5)
         < 1.0e-18);

  SimulationConfig slab = InputParser::default_config();
  slab.chemistry_decomposition = "slab";
  slab.domain.grid_dx = 2.0e-6;
  slab.domain.grid_halo_width = 2;
  slab.fixes.metabolism.delivery_far_field_radius = 5.0e-6;
  bool refused = false;
  try {
    InputParser::finalize_config(slab);
  } catch (const ConfigError& error) {
    const std::string message = error.what();
    refused = message.find("delivery_far_field_radius") != std::string::npos
        && message.find(std::to_string(5.0e-6)) != std::string::npos
        && message.find("single-voxel") != std::string::npos;
  }
  assert(refused);
  slab.domain.grid_halo_width = 8;
  slab.fixes.metabolism.delivery_far_field_radius = 1.0e-6;
  refused = false;
  try {
    InputParser::finalize_config(slab);
  } catch (const ConfigError&) {
    refused = true;
  }
  assert(refused);
  SimulationConfig runtime = InputParser::default_config();
  runtime.chemistry_decomposition = "slab";
  runtime.fixes.metabolism.delivery_far_field_radius = 1.0e-5;
  runtime.hdf5.enabled = false;
  bool runtime_refused = false;
  try {
    Simulation simulation;
    simulation.init(runtime);
  } catch (const ConfigError& error) {
    const std::string message = error.what();
    runtime_refused = message.find("delivery_far_field_radius") != std::string::npos
        && message.find(std::to_string(1.0e-5)) != std::string::npos
        && message.find("metabolism.delivery_far_field_radius = 0.0")
               != std::string::npos
        && message.find("single-voxel") != std::string::npos;
  }
  assert(runtime_refused);
  std::cout << "  test_delivery_far_field_radius_parser_and_slab_refusal:"
            << " PASSED\n";
}

void test_json_grid_halo_width_errors_are_not_swallowed() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_grid_halo_width.json";
  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_json_grid_halo_width_errors_are_not_swallowed: PASSED\n";
}

void test_json_chemistry_stride_errors_are_not_swallowed() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_chemistry_stride.json";
  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_json_chemistry_stride_errors_are_not_swallowed: PASSED\n";
}

void test_chemistry_decomposition_rejects_unimplemented_modes() {
  SimulationConfig cfg = InputParser::default_config();
  assert(cfg.chemistry_decomposition == "replicated");
  assert(InputParser::apply_flat_key(cfg, "chemistry_decomposition", "slab"));
  assert(cfg.chemistry_decomposition == "slab");
  for (const std::string mode : {"interface", "unknown"}) {
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(cfg, "chemistry_decomposition", mode);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }
  std::cout << "  test_chemistry_decomposition_rejects_unimplemented_modes: PASSED\n";
}

void test_toxin_evaluation_rejects_unknown_modes() {
  SimulationConfig cfg = InputParser::default_config();
  assert(cfg.qssa.toxin_evaluation == "grid");
  assert(InputParser::apply_flat_key(cfg, "toxin_evaluation", "agents"));
  assert(cfg.qssa.toxin_evaluation == "agents");
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(
        cfg, "chemistry.toxin_evaluation", "unknown");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);

  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_toxin_evaluation.json";
  threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_toxin_evaluation_rejects_unknown_modes: PASSED\n";
}

void test_toxin_lumping_rejects_unknown_modes() {
  SimulationConfig cfg = InputParser::default_config();
  assert(cfg.qssa.toxin_lumping == "per_receptor");
  assert(InputParser::apply_flat_key(cfg, "toxin_lumping", "lumped"));
  assert(cfg.qssa.toxin_lumping == "lumped");
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(
        cfg, "chemistry.toxin_lumping", "unknown");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);

  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_toxin_lumping.json";
  threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_toxin_lumping_rejects_unknown_modes: PASSED\n";
}

void test_species_subset_rejects_unknown_modes() {
  SimulationConfig cfg = InputParser::default_config();
  assert(cfg.species_subset == "full");
  assert(InputParser::apply_flat_key(
      cfg, "chemistry.species_subset", "nutrient_only"));
  assert(cfg.species_subset == "nutrient_only");
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(
        cfg, "chemistry.species_subset", "unknown");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);

  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_species_subset.json";
  threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_species_subset_rejects_unknown_modes: PASSED\n";
}

void test_epithelial_boundary_rejects_unknown_modes() {
  SimulationConfig cfg = InputParser::default_config();
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(
        cfg, "carbon.epithelial_boundary", "unknown");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);
  std::cout << "  test_epithelial_boundary_rejects_unknown_modes: PASSED\n";
}

void test_epithelial_boundary_rejects_nonpositive_transfer() {
  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "carbon_z_gradient", "false"));
  cfg.carbon_epithelial_boundary = "robin";
  cfg.carbon_epithelial_transfer_coeff = 0.0;
  bool threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    threw = std::string(error.what()).find(
        "carbon.epithelial_transfer_coeff") != std::string::npos;
  }
  assert(threw);
  std::cout
      << "  test_epithelial_boundary_rejects_nonpositive_transfer: PASSED\n";
}

void test_epithelial_boundary_rejects_gradient_conflict() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_epithelial_boundary_gradient_conflict.json";
  bool threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError& error) {
    threw = std::string(error.what()).find("z-gradient") != std::string::npos;
  }
  assert(threw);
  std::cout << "  test_epithelial_boundary_rejects_gradient_conflict: PASSED\n";
}

void test_oxygen_epithelial_boundary_configuration() {
  const SimulationConfig defaults = InputParser::default_config();
  assert(std::abs(defaults.oxygen_epithelial_transfer_coeff) < 1e-30);

  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.epithelial_boundary", "robin"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.epithelial_transfer_coeff", "1.2e-6"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.epithelial_conc", "5.0e-2"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen_z_gradient", "false"));
  cfg.chem_env.oxygen.enabled = true;
  InputParser::finalize_config(cfg);

  assert(cfg.oxygen_epithelial_boundary == "robin");
  assert(std::abs(cfg.oxygen_epithelial_transfer_coeff - 1.2e-6) < 1e-15);
  const auto it = std::ranges::find_if(
      cfg.chemicals, [](const ChemicalSpec& spec) {
        return spec.name == species::OXYGEN;
      });
  assert(it != cfg.chemicals.end());
  assert(it->epithelial_boundary_mode == EpithelialBoundaryMode::Robin);
  assert(std::abs(it->epithelial_transfer_coeff - 1.2e-6) < 1e-15);
  assert(std::abs(it->boundary_conc - 5.0e-2) < 1e-15);
  assert(!it->z_gradient_enabled);

  const std::string serialized = ConfigJson::serialize_document(cfg);
  SimulationConfig roundtrip = InputParser::default_config();
  assert(ConfigJson::parse_document(roundtrip, serialized));
  assert(roundtrip.oxygen_epithelial_boundary == "robin");
  assert(std::abs(roundtrip.oxygen_epithelial_transfer_coeff - 1.2e-6)
         < 1e-15);
  assert(std::abs(roundtrip.oxygen_epithelial_flux) < 1e-30);
  assert(!roundtrip.oxygen_z_gradient_enabled);
  std::cout << "  test_oxygen_epithelial_boundary_configuration: PASSED\n";
}

void test_oxygen_epithelial_boundary_rejections() {
  auto expect_rejection = [](
      const char* mode, const char* transfer, const char* gradient,
      std::string_view message) {
    SimulationConfig cfg = InputParser::default_config();
    assert(InputParser::apply_flat_key(
        cfg, "oxygen.epithelial_boundary", mode));
    assert(InputParser::apply_flat_key(
        cfg, "oxygen.epithelial_transfer_coeff", transfer));
    assert(InputParser::apply_flat_key(
        cfg, "oxygen_z_gradient", gradient));
    cfg.chem_env.oxygen.enabled = true;
    bool threw = false;
    try {
      InputParser::finalize_config(cfg);
    } catch (const ConfigError& error) {
      threw = std::string(error.what()).find(message) != std::string::npos;
    }
    assert(threw);
  };

  bool invalid_mode_threw = false;
  try {
    SimulationConfig cfg = InputParser::default_config();
    (void)InputParser::apply_flat_key(
        cfg, "oxygen.epithelial_boundary", "unknown");
  } catch (const ConfigError& error) {
    invalid_mode_threw =
        std::string(error.what()).find("oxygen.epithelial_boundary")
        != std::string::npos;
  }
  assert(invalid_mode_threw);
  expect_rejection("robin", "0.0", "false",
                   "oxygen.epithelial_transfer_coeff");
  expect_rejection("robin", "1.2e-6", "true", "oxygen z-gradient");
  std::cout << "  test_oxygen_epithelial_boundary_rejections: PASSED\n";
}

void test_uptake_limit_fixture() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_uptake_limit.json";
  const SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.fixes.metabolism.uptake_limit == "delivery");
  assert(cfg.fixes.metabolism.uptake_limit_mode == UptakeLimitMode::Delivery);
  std::cout << "  test_uptake_limit_fixture: PASSED\n";
}

void test_delivery_uptake_limit() {
  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  InputParser::finalize_config(cfg);
  assert(cfg.fixes.metabolism.uptake_limit == "delivery");
  assert(cfg.fixes.metabolism.uptake_limit_mode
         == UptakeLimitMode::Delivery);
  std::cout << "  test_delivery_uptake_limit: PASSED\n";
}

void test_oxygen_delivery_uptake_config() {
  SimulationConfig cfg = InputParser::default_config();
  assert(!cfg.chem_env.oxygen.delivery_uptake_enabled);
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  cfg.chem_env.oxygen.enabled = true;
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  InputParser::finalize_config(cfg);
  assert(cfg.chem_env.oxygen.delivery_uptake_enabled);
  const Int oxygen = [&cfg]() {
    for (Int i = 0; i < static_cast<Int>(cfg.chemicals.size()); ++i) {
      if (cfg.chemicals[static_cast<size_t>(i)].name == species::OXYGEN) {
        return i;
      }
    }
    return static_cast<Int>(-1);
  }();
  assert(oxygen >= 0);
  assert(cfg.chemicals[static_cast<size_t>(oxygen)].delivery_enabled);
  std::cout << "  test_oxygen_delivery_uptake_config: PASSED\n";
}

void test_oxygen_delivery_uptake_requires_delivery() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.chem_env.oxygen.delivery_uptake_enabled = true;
  bool threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    threw = std::string(error.what()).find(
        "oxygen.delivery_uptake_enabled") != std::string::npos;
  }
  assert(threw);
  std::cout << "  test_oxygen_delivery_uptake_requires_delivery: PASSED\n";
}

void test_funded_respiration_requires_delivery() {
  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      cfg, "oxygen_respiration_driver", "funded"));
  bool threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    threw = std::string(error.what()).find(
        "oxygen.respiration_driver=\"funded\"") != std::string::npos;
  }
  assert(threw);

  cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.respiration_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    threw = std::string(error.what()).find(
        "oxygen.respiration_driver=\"funded\"") != std::string::npos;
  }
  assert(threw);

  cfg = InputParser::default_config();
  cfg.gpu.enabled = true;
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.respiration_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  InputParser::finalize_config(cfg);
  assert(cfg.gpu.enabled);
  assert(cfg.chem_env.oxygen.respiration_driver_mode
         == RespirationDriver::Funded);
  assert(cfg.chem_env.oxygen.delivery_uptake_enabled);
  assert(cfg.fixes.metabolism.uptake_limit_mode
         == UptakeLimitMode::Delivery);
  std::cout << "  test_funded_respiration_requires_delivery: PASSED\n";
}

void test_funded_ros_requires_delivery_and_positive_yield() {
  SimulationConfig cfg = InputParser::default_config();
  bool invalid_driver_threw = false;
  try {
    (void)InputParser::apply_flat_key(cfg, "oxygen.ros_driver", "invalid");
  } catch (const ConfigError& error) {
    invalid_driver_threw =
        std::string(error.what()).find("oxygen.ros_driver") != std::string::npos;
  }
  assert(invalid_driver_threw);

  bool threw = false;
  cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "oxygen.ros_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.k_ROS_respiratory", "1.0"));
  threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    const std::string message = error.what();
    threw = message.find("oxygen.delivery_uptake_enabled=true")
        != std::string::npos
        && message.find("metabolism.uptake_limit=\"delivery\"")
        != std::string::npos;
  }
  assert(threw);

  cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "oxygen.ros_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.k_ROS_respiratory", "1.0"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.k_ROS_funded", "1.0"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    const std::string message = error.what();
    threw = message.find("exactly one") != std::string::npos
        && message.find("oxygen.k_ROS_funded") != std::string::npos
        && message.find("ambiguous") != std::string::npos;
  }
  assert(threw);

  cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "oxygen.ros_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  threw = false;
  try {
    InputParser::finalize_config(cfg);
  } catch (const ConfigError& error) {
    const std::string message = error.what();
    threw = message.find("exactly one") != std::string::npos
        && message.find("oxygen.k_ROS_respiratory") != std::string::npos
        && message.find("oxygen.k_ROS_funded") != std::string::npos
        && message.find("neither") != std::string::npos;
  }
  assert(threw);

  cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "oxygen.ros_driver", "funded"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.delivery_uptake_enabled", "true"));
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  assert(InputParser::apply_flat_key(
      cfg, "oxygen.k_ROS_funded", "1.0"));
  InputParser::finalize_config(cfg);
  assert(cfg.chem_env.oxygen.k_ROS_funded == 1.0);
  std::cout << "  test_funded_ros_requires_delivery_and_positive_yield: PASSED\n";
}

void test_delivery_uptake_allows_gpu() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.gpu.enabled = true;
  assert(InputParser::apply_flat_key(
      cfg, "metabolism.uptake_limit", "delivery"));
  InputParser::finalize_config(cfg);
  assert(cfg.gpu.enabled);
  assert(cfg.fixes.metabolism.uptake_limit == "delivery");
  assert(cfg.fixes.metabolism.uptake_limit_mode
         == UptakeLimitMode::Delivery);
  std::cout << "  test_delivery_uptake_allows_gpu: PASSED\n";
}

void test_uptake_limit_rejects_unknown_modes() {
  SimulationConfig cfg = InputParser::default_config();
  bool threw = false;
  try {
    (void)InputParser::apply_flat_key(cfg, "uptake_limit", "unknown");
  } catch (const ConfigError&) {
    threw = true;
  }
  assert(threw);

  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/parser_bad_uptake_limit.json";
  bool fixture_threw = false;
  try {
    (void)InputParser::parse(path);
  } catch (const ConfigError& error) {
    fixture_threw =
        std::string(error.what()).find("uptake_limit") != std::string::npos;
  }
  assert(fixture_threw);
  std::cout << "  test_uptake_limit_rejects_unknown_modes: PASSED\n";
}

void test_spec14_bacteriocin_and_btub_decoupling_keys() {
  const std::string path = std::string(GUTIBM_SOURCE_DIR)
      + "/tests/fixtures/_spec14_bacteriocin_btub_keys.json";
  {
    std::ofstream out(path);
    out << R"({
      "total_time": 60,
      "bio_dt": 60,
      "bacteriocin": {
        "sos_lysis_prob": 0.05,
        "D_free_colicin": 6.5e-11,
        "sos_lysis_delay_mean_s": 3600.0,
        "sos_lysis_delay_cv": 0.5,
        "sos_growth_gate_exponent": 1.0
      },
      "metabolism": {
        "b12_growth_essential": false,
        "plasmid_cost_per_locus": 0.003,
        "plasmid_cost_cap": 0.06
      },
      "culture.dilution_rate": 1.1e-4,
      "iron.initial_conc": 1e-8,
      "iron.boundary_conc": 1e-8,
      "receptor": {
        "btub_competitor_conc": 2.5e-6,
        "b12_free_fraction": 0.1,
        "corrinoid_analog_kd_ratio": 4.5
      }
    })";
  }
  const SimulationConfig cfg = InputParser::parse(path);
  std::remove(path.c_str());

  assert(std::abs(cfg.fixes.bacteriocin.sos_lysis_prob - 0.05) < 1e-15);
  assert(std::abs(cfg.fixes.bacteriocin.D_free_colicin - 6.5e-11) < 1e-20);
  assert(std::abs(cfg.fixes.bacteriocin.sos_lysis_delay_mean_s - 3600.0) < 1e-12);
  assert(std::abs(cfg.fixes.bacteriocin.sos_lysis_delay_cv - 0.5) < 1e-15);
  assert(std::abs(cfg.fixes.bacteriocin.sos_growth_gate_exponent - 1.0) < 1e-15);
  assert(std::abs(cfg.fixes.metabolism.plasmid_cost_per_locus - 0.003) < 1e-15);
  assert(std::abs(cfg.fixes.metabolism.plasmid_cost_cap - 0.06) < 1e-15);
  assert(std::abs(cfg.culture_dilution_rate - 1.1e-4) < 1e-15);
  assert(std::abs(cfg.iron_initial_conc - 1e-8) < 1e-20);
  assert(std::abs(cfg.iron_boundary_conc - 1e-8) < 1e-20);
  assert(std::abs(cfg.fixes.receptor.corrinoid_analog_kd_ratio - 4.5) < 1e-15);
  assert(cfg.fixes.bacteriocin.D_free_colicin_explicit);
  assert(std::abs(cfg.qssa.fallback_diff_coeff - 6.5e-11) < 1e-20);
  assert(!cfg.fixes.metabolism.b12_growth_essential);
  assert(std::abs(cfg.fixes.receptor.btuB_competitor_conc - 2.5e-6) < 1e-18);
  assert(std::abs(cfg.fixes.receptor.b12_free_fraction - 0.1) < 1e-15);

  // Invalid bounds must throw ConfigError
  for (const auto& [key, bad_val] :
       std::vector<std::pair<std::string, std::string>>{
           {"sos_lysis_prob", "-0.01"},
           {"sos_lysis_prob", "1.01"},
           {"D_free_colicin", "0.0"},
           {"D_free_colicin", "-1e-11"},
           {"receptor.btub_competitor_conc", "-0.5"},
           {"receptor.b12_free_fraction", "-0.1"},
           {"receptor.b12_free_fraction", "1.1"}}) {
    SimulationConfig bad_cfg = InputParser::default_config();
    bool threw = false;
    try {
      (void)InputParser::apply_flat_key(bad_cfg, key, bad_val);
    } catch (const ConfigError&) {
      threw = true;
    }
    assert(threw);
  }
  std::cout << "  test_spec14_bacteriocin_and_btub_decoupling_keys: PASSED\n";
}

void test_qssa_namespaced_keys_and_object() {
  SimulationConfig flat = InputParser::default_config();
  assert(InputParser::apply_flat_key(flat, "qssa.toxin_cutoff", "4.0e-5"));
  assert(InputParser::apply_flat_key(flat, "qssa.use_fmm", "true"));
  assert(InputParser::apply_flat_key(flat, "qssa.fmm_theta", "0.3"));
  assert(InputParser::apply_flat_key(flat, "qssa.fmm_expansion_order", "3"));
  assert(InputParser::apply_flat_key(flat, "qssa.nutrient_cutoff", "2.5e-5"));
  assert(InputParser::apply_flat_key(flat, "qssa.colicin_release_rate", "2.0e-18"));
  assert(InputParser::apply_flat_key(flat, "qssa.microcin_secretion", "3.0e-20"));
  assert(std::abs(flat.qssa.toxin_cutoff - 4.0e-5) < 1e-15);
  assert(flat.qssa.use_fmm);
  assert(std::abs(flat.qssa.fmm_theta - 0.3) < 1e-15);
  assert(flat.qssa.fmm_expansion_order == 3);
  assert(std::abs(flat.qssa.nutrient_cutoff - 2.5e-5) < 1e-15);
  assert(std::abs(flat.qssa.colicin_release_rate - 2.0e-18) < 1e-30);
  assert(std::abs(flat.qssa.microcin_secretion - 3.0e-20) < 1e-32);

  const std::string path =
      std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/_qssa_object_doc.json";
  {
    std::ofstream out(path);
    out << R"({"qssa":{"_comment":"nested metadata","toxin_cutoff":4.0e-5,"use_fmm":true,"fmm_theta":0.3,"fmm_expansion_order":3}})";
  }
  const SimulationConfig nested = InputParser::parse(path);
  std::remove(path.c_str());
  assert(std::abs(nested.qssa.toxin_cutoff - 4.0e-5) < 1e-15);
  assert(nested.qssa.use_fmm);
  assert(std::abs(nested.qssa.fmm_theta - 0.3) < 1e-15);
  assert(nested.qssa.fmm_expansion_order == 3);
  std::cout << "  test_qssa_namespaced_keys_and_object: PASSED\n";
}

void test_prophage_fixture_and_required_species() {
  const std::string path =
      std::string(GUTIBM_SOURCE_DIR) + "/tests/fixtures/parser_prophage.json";
  SimulationConfig cfg = InputParser::parse(path);
  assert(cfg.prophage.enabled);
  assert(std::abs(cfg.prophage.lysogen_prevalence_init - 0.75) < 1e-12);
  assert(std::abs(cfg.prophage.active_inducible_fraction - 0.5) < 1e-12);
  assert(std::abs(cfg.prophage.virion_burst_size - 15.0) < 1e-12);
  assert(cfg.prophage.adsorption_receptor == "BtuB");
  assert(cfg.initial_strains.size() == 2);
  assert(cfg.initial_strains[0].lysogen_prevalence.has_value());
  assert(std::abs(*cfg.initial_strains[0].lysogen_prevalence - 1.0) < 1e-12);
  bool has_virion = false;
  for (const auto& c : cfg.chemicals) {
    if (c.name == species::VIRION) has_virion = true;
  }
  assert(has_virion);

  // Enabling prophage under a reduced species_subset that omits VIRION must
  // be rejected by validate_required_species during Simulation::init.
  SimulationConfig missing_virion = cfg;
  missing_virion.hdf5.enabled = false;
  missing_virion.species_subset = "nutrient_only";
  bool rejected = false;
  try {
    Simulation sim;
    sim.init(missing_virion);
  } catch (const ConfigError& e) {
    const std::string msg = e.what();
    rejected = msg.find("fix_prophage") != std::string::npos
        && msg.find(species::VIRION) != std::string::npos
        && msg.find("chemistry.species_subset") != std::string::npos;
  }
  assert(rejected);
  std::cout << "  test_prophage_fixture_and_required_species: PASSED\n";
}

void test_luminal_robin_rejects_carbon_z_gradient() {
  SimulationConfig incompatible = InputParser::default_config();
  incompatible.mucus_dualzone.lumen_top_carbon_robin = true;
  bool rejected = false;
  try {
    InputParser::finalize_config(incompatible);
  } catch (const ConfigError& error) {
    rejected = std::string(error.what())
        == "mucus_dualzone.lumen_top_carbon_robin cannot be combined with "
           "carbon_z_gradient=true";
  }
  assert(rejected);

  SimulationConfig compatible = incompatible;
  assert(InputParser::apply_flat_key(
      compatible, "carbon_z_gradient", "false"));
  InputParser::finalize_config(compatible);
  const auto carbon = std::ranges::find_if(
      compatible.chemicals,
      [](const ChemicalSpec& spec) { return spec.name == species::CARBON; });
  assert(carbon != compatible.chemicals.end());
  assert(carbon->luminal_robin_enabled);
  std::cout << "  test_luminal_robin_rejects_carbon_z_gradient: PASSED\n";
}

void test_dualzone_requires_outer_mucus_layer() {
  SimulationConfig standalone = InputParser::default_config();
  standalone.mucus_dualzone.enabled = true;
  bool rejected = false;
  try {
    InputParser::finalize_config(standalone);
  } catch (const ConfigError& error) {
    rejected = std::string(error.what())
        == "mucus_dualzone.enabled requires mucus domain z-depth greater than "
           "mucus_dualzone.inner_thickness_m";
  }
  assert(rejected);

  SimulationConfig intended_patch = InputParser::default_config();
  intended_patch.layer2.enabled = true;
  intended_patch.layer2.patch_depth_m = 150.0e-6;
  intended_patch.mucus_dualzone.enabled = true;
  InputParser::finalize_config(intended_patch);

  SimulationConfig intended_chain = InputParser::default_config();
  intended_chain.layer3.enabled = true;
  intended_chain.layer2.patch_depth_m = 150.0e-6;
  intended_chain.mucus_dualzone.enabled = true;
  InputParser::finalize_config(intended_chain);
  std::cout << "  test_dualzone_requires_outer_mucus_layer: PASSED\n";
}

int main() {
  std::cout << "=== Input Parser Example Tests ===\n";
  test_single_colony_example();
  test_single_colony_peristaltic_keys();
  test_diversity_paradox_example();
  test_fmm_peristaltic_fixture();
  test_strain_fixture();
  test_new_config_names_reject_unknown_values();
  test_immigration_fixture();
  test_initial_population_fixture();
  test_washout_trap_fixture();
  test_washout_trap_advection_fixture();
  test_washout_trap_rejects_invalid_value();
  test_initial_population_rejects_invalid_band();
  test_anatomic_population_rejects_invalid_values();
  test_diversity_paradox_strains();
  test_strain_spawn_integration();
  test_fixes_fixture();
  test_chem_env_fixture();
  test_layer3_flora_density_defaults_and_override();
  test_carbon_z_amplitude_parser_keys();
  test_epithelial_boundary_fixture();
  test_operating_envelope_fixture();
  test_fix_tunables_fixture();
  test_json_document_parser();
  test_json_large_integer_round_trip();
  test_malformed_numeric_warnings_json();
  test_malformed_numeric_warnings_legacy();
  test_unknown_key_warning_json();
  test_unknown_key_warning_legacy();
  test_gpu_enabled_fixture();
  test_strict_config_aborts_on_bad_numeric();
  test_default_config_aborts_on_unknown_key();
  test_missing_named_config_aborts();
  test_malformed_json_is_fatal();
  test_legacy_flat_key_file_still_parses();
  test_invalid_numeric_strict_by_default_and_lenient_by_opt_in();
  test_malformed_initial_strains_array_is_fatal();
  test_burst_release_tau_must_be_positive();
  test_chemistry_stride_requires_positive_integer();
  test_grid_halo_width_fixture();
  test_grid_halo_width_requires_positive_integer();
  test_delivery_far_field_radius_parser_and_slab_refusal();
  test_json_grid_halo_width_errors_are_not_swallowed();
  test_json_chemistry_stride_errors_are_not_swallowed();
  test_chemistry_decomposition_rejects_unimplemented_modes();
  test_toxin_evaluation_rejects_unknown_modes();
  test_toxin_lumping_rejects_unknown_modes();
  test_species_subset_rejects_unknown_modes();
  test_epithelial_boundary_rejects_unknown_modes();
  test_epithelial_boundary_rejects_nonpositive_transfer();
  test_epithelial_boundary_rejects_gradient_conflict();
  test_oxygen_epithelial_boundary_configuration();
  test_oxygen_epithelial_boundary_rejections();
  test_uptake_limit_fixture();
  test_delivery_uptake_limit();
  test_oxygen_delivery_uptake_config();
  test_oxygen_delivery_uptake_requires_delivery();
  test_funded_respiration_requires_delivery();
  test_funded_ros_requires_delivery_and_positive_yield();
  test_delivery_uptake_allows_gpu();
  test_uptake_limit_rejects_unknown_modes();
  test_carbon_maintenance_fixture();
  test_metabolic_mode_fixture();
  test_spec14_bacteriocin_and_btub_decoupling_keys();
  test_qssa_namespaced_keys_and_object();
  test_prophage_fixture_and_required_species();
  test_luminal_robin_rejects_carbon_z_gradient();
  test_dualzone_requires_outer_mucus_layer();
  std::cout << "All input parser example tests passed.\n";
  return 0;
}
