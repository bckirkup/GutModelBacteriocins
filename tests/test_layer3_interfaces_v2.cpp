/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B2):
   Unit tests for INTERFACES_V2 Layer-3 micro-colony coupling, fail-closed
   ADV-034 uniform_dilution gate, cap-free piecewise focal exit scaling,
   symmetric acid inhibition + PRO-04 sensitivity, bio_dt <= 60 s floor,
   step_macro() substepping parity, and JSON key-order invariance.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "layer3_config.h"
#include "path_utils.h"
#include "types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

using gutibm::ColonicChain;
using gutibm::ConfigError;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Layer3Config;
using gutibm::Real;
using gutibm::RegionMucosalCouplingObservables;
using gutibm::SimulationConfig;
using gutibm::TerminationCause;
using gutibm::apply_layer3_host_preset;
using gutibm::interfaces_v2::FocalExitScaling;
using gutibm::interfaces_v2::MicroColonyCouplingMode;
using gutibm::interfaces_v2::MucosalPhMode;
using gutibm::interfaces_v2::compute_focal_exit_scaling;

namespace {

constexpr Real kBioDt = 60.0;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    std::exit(1);
  }
}

void check_near(Real got, Real expected, Real tol, std::string_view label) {
  if (!std::isfinite(got) || std::abs(got - expected) > tol) {
    std::cerr << std::format("FAIL: {} (got {:.12g}, expected {:.12g}, tol {:.3g})\n",
                             label, got, expected, tol);
    std::exit(1);
  }
}

template <typename Fn>
void expect_config_error(Fn&& fn, std::string_view label) {
  bool caught = false;
  try {
    fn();
  } catch (const ConfigError&) {
    caught = true;
  }
  check(caught, label);
}

struct TempFileGuard {
  std::filesystem::path path;
  explicit TempFileGuard(std::filesystem::path p) : path(std::move(p)) {}
  ~TempFileGuard() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
  TempFileGuard(const TempFileGuard&) = delete;
  TempFileGuard& operator=(const TempFileGuard&) = delete;
  TempFileGuard(TempFileGuard&&) = delete;
  TempFileGuard& operator=(TempFileGuard&&) = delete;
};

bool contains_substring(std::string_view haystack, std::string_view needle) {
  return !std::ranges::search(haystack, needle).empty();
}

SimulationConfig make_v2_chain_config(std::string_view preset_name,
                                      bool with_plasmid,
                                      Real total_time_s) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = 20261220;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = total_time_s;

  cfg.initial_strains.clear();
  SimulationConfig::InitialStrain s;
  s.type = 1;
  s.count = 20;
  s.mu_max = 5.0e-4;
  if (with_plasmid) {
    s.plasmids.emplace_back("ColE2");
  }
  cfg.initial_strains.push_back(std::move(s));

  cfg.layer2.enabled = true;
  cfg.layer2.patch_lateral_m = 300.0e-6;
  cfg.layer2.patch_depth_m = 150.0e-6;
  cfg.layer2.crypt = {0.10, 0.07, 5.6e-6, 2.0};
  cfg.layer2.exposed_proximal = {0.45, 0.50, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.45, 0.50, 5.6e-5, 0.5};
  cfg.layer2.agent_loss_fraction = 0.2;
  cfg.layer2.initial_patch_fraction = 0.05;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.bloom_factor = 0.0;
  cfg.layer2.invalid_patch_fraction_stop = 1.0;

  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = 400;
  cfg.layer3.lumen_seed_cells = 3000.0;
  cfg.layer3.purge_at_s = -1.0;
  apply_layer3_host_preset(cfg.layer3, preset_name);
  return cfg;
}

void test_cap_free_focal_exit_scaling_table() {
  std::cout << "[test] CapFreeFocalExitScalingTable\n";
  constexpr double kPatchArea = 300.0e-6 * 300.0e-6;  // 9e-8 m^2
  constexpr int kPatches = 400;

  // INTERFACES_V2 §4.1 exact reference table.
  const FocalExitScaling h_cecum =
      compute_focal_exit_scaling(0.003, 0.0870, kPatchArea, kPatches);
  check_near(h_cecum.exit_scale, 7.25, 1.0e-9, "human_mri_v2 cecum S_exit");
  check(h_cecum.n_active_patches == 400 && !h_cecum.small_host_regime,
        "human_mri_v2 cecum must stay in large-host regime");
  check_near(h_cecum.macro_density_scale, 0.003, 1.0e-12,
             "human_mri_v2 cecum macro_density_scale");

  const FocalExitScaling h_trans =
      compute_focal_exit_scaling(0.003, 0.0980, kPatchArea, kPatches);
  check_near(h_trans.exit_scale, 0.003 * 0.0980 / (400.0 * kPatchArea), 1.0e-9,
             "human_mri_v2 transverse S_exit");

  const FocalExitScaling h_desc =
      compute_focal_exit_scaling(0.003, 0.1150, kPatchArea, kPatches);
  check_near(h_desc.exit_scale, 0.003 * 0.1150 / (400.0 * kPatchArea), 1.0e-9,
             "human_mri_v2 descending S_exit");

  const FocalExitScaling porc =
      compute_focal_exit_scaling(0.003, 0.1800, kPatchArea, kPatches);
  check_near(porc.exit_scale, 15.0, 1.0e-9, "porcine cecum S_exit");
  check(porc.n_active_patches == 400 && !porc.small_host_regime,
        "porcine cecum must stay in large-host regime");

  const FocalExitScaling rat =
      compute_focal_exit_scaling(0.003, 0.0080, kPatchArea, kPatches);
  check_near(rat.exit_scale, 1.0, 1.0e-12, "rat cecum small-host S_exit");
  check(rat.n_active_patches == 267 && rat.small_host_regime,
        "rat cecum must activate 267/400 patches");

  const FocalExitScaling m_conv =
      compute_focal_exit_scaling(0.005, 0.0009, kPatchArea, kPatches);
  check_near(m_conv.exit_scale, 1.0, 1.0e-12, "murine_conventional_spf S_exit");
  check(m_conv.n_active_patches == 50 && m_conv.small_host_regime,
        "murine_conventional_spf cecum must activate 50/400 patches");

  const FocalExitScaling m_strep =
      compute_focal_exit_scaling(0.100, 0.0009, kPatchArea, kPatches);
  check_near(m_strep.exit_scale, 2.5, 1.0e-9, "murine_strep_spf cecum S_exit");
  check(m_strep.n_active_patches == 400 && !m_strep.small_host_regime,
        "murine_strep_spf cecum must activate 400/400 patches");

  const FocalExitScaling m_gf =
      compute_focal_exit_scaling(1.000, 0.0009, kPatchArea, kPatches);
  check_near(m_gf.exit_scale, 25.0, 1.0e-9, "murine_gf_dixenic cecum S_exit");
  check(m_gf.n_active_patches == 400 && !m_gf.small_host_regime,
        "murine_gf_dixenic cecum must activate 400/400 patches");

  // Cap-free verification: large f_ecoli * A_region / A_sim must NOT be capped
  // at 25x or 200x.
  const FocalExitScaling uncapped =
      compute_focal_exit_scaling(1.000, 0.1150, kPatchArea, kPatches);
  check_near(uncapped.exit_scale, 0.1150 / (400.0 * kPatchArea), 1.0e-6,
             "uncapped human descending monoculture S_exit (~3194.44x)");
  check(uncapped.exit_scale > 3000.0, "S_exit must never be arbitrarily capped");

  // End-to-end ColonicChain small-host patch activation check.
  SimulationConfig conv_cfg =
      make_v2_chain_config("murine_conventional_spf", false, 3600.0);
  ColonicChain chain;
  chain.init(conv_cfg);
  check(chain.region(0).segment.active_focal_patch_count() == 50,
        "ColonicChain murine_conventional_spf cecum must have 50 active patches");
  check(chain.region_focal_scaling(0).small_host_regime,
        "ColonicChain murine_conventional_spf cecum must report small_host_regime");
  check_near(chain.region_coupling_observables(0).exit_scale, 1.0, 1.0e-12,
             "ColonicChain murine_conventional_spf cecum exit_scale");
  for (Int s = 0; s < 30; ++s) {
    chain.step(kBioDt);
  }
  check(chain.ledger_closed() && chain.ledger_rel_err() <= 1.0e-12,
        "murine_conventional_spf chain ledger must close <= 1e-12");
  std::cout << "  PASS\n";
}

void test_uniform_dilution_fail_closed_and_validation() {
  std::cout << "[test] UniformDilutionFailClosedGateADV034\n";

  // 1. uniform_dilution + layer3.colicin_enabled=true -> ConfigError
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.coupling_mode = MicroColonyCouplingMode::UniformDilutionDiagnostic;
    cfg.layer3.colicin_enabled = true;
    ColonicChain chain;
    chain.init(cfg);
  }, "uniform_dilution with layer3.colicin_enabled=true must throw ConfigError");

  // 2. uniform_dilution + founder plasmid -> ConfigError
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", true, 3600.0);
    cfg.layer3.coupling_mode = MicroColonyCouplingMode::UniformDilutionDiagnostic;
    cfg.layer3.colicin_enabled = false;
    ColonicChain chain;
    chain.init(cfg);
  }, "uniform_dilution with colicin plasmid founder must throw ConfigError");

  // 3. uniform_dilution + layer2.colicin_enabled=true -> ConfigError
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.coupling_mode = MicroColonyCouplingMode::UniformDilutionDiagnostic;
    cfg.layer2.colicin_enabled = true;
    ColonicChain chain;
    chain.init(cfg);
  }, "uniform_dilution with layer2.colicin_enabled=true must throw ConfigError");

  // 4. uniform_dilution + colicin inactive -> diagnostic arm permitted
  {
    SimulationConfig diag_cfg =
        make_v2_chain_config("human_mri_v2", false, 1800.0);
    diag_cfg.layer3.coupling_mode =
        MicroColonyCouplingMode::UniformDilutionDiagnostic;
    diag_cfg.layer3.f_ecoli = 0.005;
    ColonicChain diag_chain;
    diag_chain.init(diag_cfg);
    for (Int s = 0; s < 30; ++s) {
      diag_chain.step(kBioDt);
    }
    check(diag_chain.ledger_closed() && diag_chain.ledger_rel_err() <= 1.0e-12,
          "uniform_dilution diagnostic arm must run and close ledger <= 1e-12");
  }

  // 5. f_ecoli out of (0, 1] -> ConfigError
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.f_ecoli = 0.0;
    ColonicChain chain;
    chain.init(cfg);
  }, "f_ecoli=0.0 must throw ConfigError");

  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.f_ecoli = 1.05;
    ColonicChain chain;
    chain.init(cfg);
  }, "f_ecoli > 1.0 must throw ConfigError");

  // 6. INV-A2 violation in k_micro_per_mm2 -> ConfigError
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.k_micro_per_mm2 = {6.5e4, 4.8e4, 5.9e4};
    ColonicChain chain;
    chain.init(cfg);
  }, "k_micro_per_mm2 violating INV-A2 must throw ConfigError");

  // 7. Deprecated mucus_accessibility rejected on v2 presets unless opted in
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    check(InputParser::apply_flat_key(cfg, "layer3.cecum_mucus_accessibility", "0.5"),
          "flat key parser should accept mucus_accessibility before chain validation");
    ColonicChain chain;
    chain.init(cfg);
  }, "deprecated layer3.cecum_mucus_accessibility on v2 preset must throw ConfigError");

  {
    SimulationConfig opt_in = make_v2_chain_config("human_mri_v2", false, 600.0);
    check(InputParser::apply_flat_key(opt_in, "layer3.cecum_mucus_accessibility", "0.5"),
          "flat key parser must accept mucus_accessibility");
    opt_in.layer3.allow_deprecated_mucus_accessibility = true;
    ColonicChain chain;
    chain.init(opt_in);
    chain.step(kBioDt);
    check(chain.ledger_closed(), "opt-in deprecated mucus_accessibility must run");
  }

  std::cout << "  PASS\n";
}

void test_symmetric_acid_inhibition_and_pro04() {
  std::cout << "[test] SymmetricAcidInhibitionAndPRO04\n";
  constexpr Real kHorizon24h = 24.0 * 3600.0;

  const auto run_arm = [&](bool acid_on, MucosalPhMode ph_mode,
                           const std::string& prov_path) {
    SimulationConfig cfg =
        make_v2_chain_config("human_mri_v2", false, kHorizon24h);
    cfg.fixes.metabolism.acid_inhibition_enabled = acid_on;
    cfg.layer3.mucosal_ph_mode = ph_mode;
    cfg.layer3.mucosal_ph_buffered = 7.05;
    cfg.layer3.provenance_file = prov_path;
    ColonicChain chain;
    chain.init(cfg);
    const int rc = chain.run();
    check(rc == gutibm::to_underlying(TerminationCause::HorizonReached),
          "24 h acid arm must reach HorizonReached");
    check(chain.ledger_closed() && chain.ledger_rel_err() <= 1.0e-12,
          "24 h acid arm ledger must close <= 1e-12");
    return chain.region_coupling_observables(0);
  };

  const std::filesystem::path prov_path{
      gutibm::secure_temp_file("gutibm_pr_b2_prov_")};
  TempFileGuard prov_guard{prov_path};

  const RegionMucosalCouplingObservables off_cecum =
      run_arm(false, MucosalPhMode::JuxtamucosalHco3Buffered, "");
  const RegionMucosalCouplingObservables buf_cecum =
      run_arm(true, MucosalPhMode::JuxtamucosalHco3Buffered, prov_path.string());
  const RegionMucosalCouplingObservables unbuf_cecum =
      run_arm(true, MucosalPhMode::BulkLuminalUnbuffered, "");

  check_near(off_cecum.mucosal_acid_inhibition, 0.0, 1.0e-12,
             "acid_inhibition_enabled=false must yield zero mucosal acid inhibition");
  check(buf_cecum.mucosal_acid_inhibition > 0.10 &&
            buf_cecum.mucosal_acid_inhibition < 0.30,
        "buffered juxtamucosal pH=7.05 must yield moderate cecal inhibition (~0.20)");
  check(unbuf_cecum.mucosal_acid_inhibition > 0.50,
        "PRO-04 unbuffered bulk pH=6.25 must yield strong cecal inhibition (>0.50)");
  check(unbuf_cecum.macro_mucosal_cfu_ml < 0.25 * buf_cecum.macro_mucosal_cfu_ml,
        std::format("PRO-04 unbuffered cecal density ({:.2f}) must be sharply "
                    "suppressed vs buffered ({:.2f})",
                    unbuf_cecum.macro_mucosal_cfu_ml,
                    buf_cecum.macro_mucosal_cfu_ml));

  // Verify provenance.json emits all required INTERFACES_V2 audit fields.
  std::ifstream in(prov_path);
  const std::string prov{std::istreambuf_iterator<char>(in),
                         std::istreambuf_iterator<char>()};
  check(contains_substring(prov, R"("acid_inhibition_enabled": true)"),
        "provenance must record acid_inhibition_enabled");
  check(contains_substring(prov, R"("mucosal_ph_mode": "juxtamucosal_hco3_buffered")"),
        "provenance must record mucosal_ph_mode");
  check(contains_substring(prov, R"("mucosal_ph_buffered": 7.05)"),
        "provenance must record mucosal_ph_buffered");
  check(contains_substring(prov, R"("coupling_mode": "sparse_microcolony_occupancy")"),
        "provenance must record coupling_mode");
  check(contains_substring(prov, R"("f_ecoli": 0.003)"),
        "provenance must record f_ecoli");
  check(contains_substring(prov, R"("lumen_k_scale": 1)"),
        "provenance must record lumen_k_scale");

  std::cout << std::format(
      "  PASS (cecum CFU/mL off={:.1f}, buf={:.1f}, unbuf_pro04={:.1f})\n",
      off_cecum.macro_mucosal_cfu_ml, buf_cecum.macro_mucosal_cfu_ml,
      unbuf_cecum.macro_mucosal_cfu_ml);
}

void test_bio_dt_floor_step_macro_and_json_parsing() {
  std::cout << "[test] BioDtFloorStepMacroAndJsonParsing\n";

  // 1. G-C1 bio_dt > 60 s rejected in INTERFACES_V2 mode.
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.time.bio_dt = 120.0;
    ColonicChain chain;
    chain.init(cfg);
  }, "time.bio_dt > 60.0 s in INTERFACES_V2 mode must throw ConfigError");

  // 2. Non-integer ecological_macro_dt_s / bio_dt rejected.
  expect_config_error([]() {
    SimulationConfig cfg = make_v2_chain_config("human_mri_v2", false, 3600.0);
    cfg.layer3.ecological_macro_dt_s = 100.0;
    ColonicChain chain;
    chain.init(cfg);
  }, "non-integer ecological_macro_dt_s / bio_dt must throw ConfigError");

  // 3. step_macro() with 3600 s == 60 internal bio_dt=60 s steps (bit-exact).
  {
    SimulationConfig cfg_fine =
        make_v2_chain_config("human_mri_v2", false, 7200.0);
    cfg_fine.layer3.ecological_macro_dt_s = 60.0;

    SimulationConfig cfg_macro =
        make_v2_chain_config("human_mri_v2", false, 7200.0);
    cfg_macro.layer3.ecological_macro_dt_s = 3600.0;

    ColonicChain fine;
    ColonicChain macro;
    fine.init(cfg_fine);
    macro.init(cfg_macro);
    for (Int s = 0; s < 120; ++s) {
      fine.step(kBioDt);
    }
    macro.step_macro();
    macro.step_macro();
    check(fine.step_count() == macro.step_count() && fine.step_count() == 120,
          "2 macro steps (3600 s) must execute 120 internal 60 s steps");
    check(fine.fingerprint() == macro.fingerprint(),
          "step_macro() must be bit-identical to explicit bio_dt substepping");
    check(macro.ledger_closed() && macro.ledger_rel_err() <= 1.0e-12,
          "step_macro() ledger must close <= 1e-12");
  }

  // 4. JSON parsing key-order invariance + array parsing for k_micro_per_mm2.
  {
    const std::filesystem::path cfg_path{
        gutibm::secure_temp_file("gutibm_pr_b2_json_")};
    TempFileGuard guard{cfg_path};
    {
      std::ofstream ofs(cfg_path, std::ios::trunc);
      ofs << R"({
  "layer3": {
    "enabled": true,
    "cecum_transit_h": 4.0,
    "k_micro_per_mm2": [50000.0, 70000.0, 62000.0],
    "mucosal_ph_mode": "bulk_luminal_unbuffered",
    "mucosal_ph_buffered": 7.12,
    "ecological_macro_dt_s": 3600.0,
    "host_preset": "murine_conventional_spf"
  }
})";
    }
    const SimulationConfig parsed = InputParser::parse(cfg_path.string());
    check(parsed.layer3.host_preset == "murine_conventional_spf",
          "JSON host_preset must parse murine_conventional_spf");
    check_near(parsed.layer3.cecum.transit_h, 4.0, 1.0e-12,
               "explicit cecum_transit_h override must survive host_preset");
    check_near(parsed.layer3.transverse.transit_h, 1.5, 1.0e-12,
               "preset transverse transit_h must apply");
    check_near(parsed.layer3.f_ecoli, 0.005, 1.0e-12,
               "preset f_ecoli must apply");
    check_near(parsed.layer3.lumen_k_scale, 0.15, 1.0e-12,
               "preset lumen_k_scale must apply");
    check_near(parsed.layer3.k_micro_per_mm2[0], 50000.0, 1.0e-9,
               "JSON k_micro_per_mm2[0]");
    check_near(parsed.layer3.k_micro_per_mm2[1], 70000.0, 1.0e-9,
               "JSON k_micro_per_mm2[1]");
    check_near(parsed.layer3.k_micro_per_mm2[2], 62000.0, 1.0e-9,
               "JSON k_micro_per_mm2[2]");
    check(parsed.layer3.mucosal_ph_mode == MucosalPhMode::BulkLuminalUnbuffered,
          "explicit mucosal_ph_mode override must survive host_preset");
    check_near(parsed.layer3.mucosal_ph_buffered, 7.12, 1.0e-12,
               "explicit mucosal_ph_buffered override must survive host_preset");
    check_near(parsed.layer3.ecological_macro_dt_s, 3600.0, 1.0e-12,
               "ecological_macro_dt_s must parse from JSON");
  }

  std::cout << "  PASS\n";
}

}  // namespace

int main() {
  test_cap_free_focal_exit_scaling_table();
  test_uniform_dilution_fail_closed_and_validation();
  test_symmetric_acid_inhibition_and_pro04();
  test_bio_dt_floor_step_macro_and_json_parsing();
  std::cout << "ALL PR-B2 LAYER-3 INTERFACES_V2 UNIT TESTS PASSED\n";
  return 0;
}
