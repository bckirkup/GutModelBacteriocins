/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B2):
   Unit tests for INTERFACES_V2 Layer-3 micro-colony coupling, fail-closed
   ADV-034 uniform_dilution gate, cap-free piecewise focal exit scaling,
   symmetric acid inhibition + PRO-04 sensitivity, bio_dt <= 60 s floor,
   step_macro() substepping parity, and JSON key-order invariance.
   ----------------------------------------------------------------------- */

#include "layer3_v2_test_helpers.h"
#include "path_utils.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>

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
using gutibm::test_v2::TempFileGuard;
using gutibm::test_v2::check;
using gutibm::test_v2::check_near;
using gutibm::test_v2::contains_substring;
using gutibm::test_v2::expect_config_error;
using gutibm::test_v2::kBioDt;
using gutibm::test_v2::make_v2_chain_config;

namespace {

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
      make_v2_chain_config("murine_conventional_spf", false, 3600.0, 20261220, 60);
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

void test_legacy_preset_sparse_exit_and_flat_key_order() {
  std::cout << "[test] LegacyPresetSparseExitAndFlatKeyOrder\n";

  // 1. Legacy preset (scale_pool_exit_by_area_fraction=false) + explicit sparse
  //    coupling must still apply focal exit scaling symmetrically with attach.
  SimulationConfig sparse_legacy =
      make_v2_chain_config("human_mri", false, 3600.0, 20261220, 400);
  sparse_legacy.layer3.scale_pool_exit_by_area_fraction = false;
  sparse_legacy.layer3.interfaces_v2_mode = true;
  sparse_legacy.layer3.coupling_mode =
      MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  sparse_legacy.layer3.f_ecoli = 0.003;
  sparse_legacy.fixes.metabolism.acid_inhibition_enabled = false;
  ColonicChain legacy_chain;
  legacy_chain.init(sparse_legacy);
  const RegionMucosalCouplingObservables c0 =
      legacy_chain.region_coupling_observables(0);
  check_near(c0.exit_scale, 7.25, 1.0e-9,
             "sparse mode on legacy preset must apply focal exit scale");

  // 2. Flat config file with override BEFORE layer3.host_preset must match
  //    override AFTER layer3.host_preset (key-order invariance).
  const std::filesystem::path f_before{
      gutibm::secure_temp_file("gutibm_pr_b2_flat_before_")};
  const std::filesystem::path f_after{
      gutibm::secure_temp_file("gutibm_pr_b2_flat_after_")};
  TempFileGuard g1{f_before};
  TempFileGuard g2{f_after};
  {
    std::ofstream out(f_before);
    out << "layer3.mucosal_ph_mode = bulk_luminal_unbuffered\n"
        << "layer3.f_ecoli = 0.007\n"
        << "layer3.host_preset = human_mri_v2\n";
  }
  {
    std::ofstream out(f_after);
    out << "layer3.host_preset = human_mri_v2\n"
        << "layer3.mucosal_ph_mode = bulk_luminal_unbuffered\n"
        << "layer3.f_ecoli = 0.007\n";
  }
  const SimulationConfig c_before = InputParser::parse(f_before.string());
  const SimulationConfig c_after = InputParser::parse(f_after.string());
  check(c_before.layer3.mucosal_ph_mode ==
            MucosalPhMode::BulkLuminalUnbuffered &&
            c_after.layer3.mucosal_ph_mode ==
                MucosalPhMode::BulkLuminalUnbuffered,
        "flat host_preset must not overwrite earlier mucosal_ph_mode override");
  check_near(c_before.layer3.f_ecoli, 0.007, 1.0e-12,
             "flat host_preset must preserve earlier f_ecoli override");
  check_near(c_after.layer3.f_ecoli, 0.007, 1.0e-12,
             "flat host_preset must preserve later f_ecoli override");
  std::cout << "  PASS\n";
}

}  // namespace

int main() {
  test_cap_free_focal_exit_scaling_table();
  test_uniform_dilution_fail_closed_and_validation();
  test_symmetric_acid_inhibition_and_pro04();
  test_bio_dt_floor_step_macro_and_json_parsing();
  test_legacy_preset_sparse_exit_and_flat_key_order();
  std::cout << "ALL PR-B2 LAYER-3 INTERFACES_V2 UNIT TESTS PASSED\n";
  return 0;
}
