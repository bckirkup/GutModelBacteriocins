/* -----------------------------------------------------------------------
   GutIBM – Stage 1 PR-C2 (C2-02, C2-03) HDF5 Checkpoint v4 & Stool Tests:
     - 3-day daily checkpoint-restart chain for Track C (OU demography +
       colicin + immigration + mutation + decoupled prophage):
         * bit-exact fingerprint parity vs continuous 3-day run
         * ledger_rel_err <= 1.0e-10 across every restart leg
         * /format_version == 4, /metadata/, expanded /ledger/, /stool/,
           and /ecology/ groups all written and verified
         * |sum(stool.cum_lineage_counts) - ledger.stool_exports| <= 1e-12
     - Standard (non-Track-C) v4 checkpoint-restart parity & /stool/ conservation
     - Backward-compatible read of a format_version = 3 checkpoint fixture
       (initializes empty /stool/ cleanly without error)
     - Fail-closed rejection when restoring Track C from a v3 checkpoint
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "h5_util.h"
#include "input_parser.h"
#include "path_utils.h"
#include "types.h"

extern "C" {
#include <hdf5.h>
}

#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

namespace {

using namespace gutibm;

int g_failures = 0;

void check(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
    ++g_failures;
  } else {
    std::cout << "  PASS: " << msg << '\n';
  }
}

SimulationConfig::InitialStrain make_strain(
    Int type, const std::string& name, const std::string& pheno,
    const std::string& receptor, bool is_immune, Real tox_aff,
    bool sos_enabled, bool is_lysogen, Int guild_id, Int count) {
  SimulationConfig::InitialStrain s;
  s.type = type;
  s.name = name;
  s.count = count;
  s.mu_max = 2.0e-4;
  s.phylogroup = "A";
  s.guild_id = guild_id;
  s.phenotype = pheno;
  s.target_receptor = receptor;
  s.is_immune = is_immune;
  s.toxin_affinity = tox_aff;
  s.sos_lysis_enabled = sos_enabled;
  s.is_lysogen = is_lysogen;
  return s;
}

SimulationConfig make_track_c_v4_config(uint64_t seed) {
  SimulationConfig cfg;
  cfg.seed = seed;
  cfg.time.bio_dt = 3600.0;
  cfg.time.total_time = 3.0 * 86400.0;
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.colicin_enabled = true;
  cfg.layer3.eco_env_stoch_enabled = true;
  cfg.layer3.eco_immigration_enabled = true;
  cfg.layer3.eco_immigration_rate_per_day = 0.5;
  cfg.layer3.eco_mutation_enabled = true;
  cfg.layer3.eco_mutation_rate_per_day = 0.5;
  cfg.layer3.n_patches_per_region = 64;
  cfg.layer3.lumen_seed_cells = 1.0e8;
  cfg.layer3.stool_window_s = 86400.0;
  // Test-local explicit fixture injection (strictly inside tests/)
  cfg.layer3.t_unit_patch_mol_m3 = 2.5e-8;
  cfg.layer3.t_unit_recalibration_status = "PENDING_POST_TRACK_D_RECALIBRATION";
  cfg.layer3.prophage_inducible_hazard_per_s = 4.0e-7;
  cfg.layer3.prophage_recalibration_status =
      "PENDING_POST_FIXPROPHAGE_RECALIBRATION";

  cfg.initial_strains = {
      make_strain(0, "Producer_C", "C", "BtuB", true, 0.0, true, false, 0, 100),
      make_strain(1, "Sensitive_S", "S", "BtuB", false, 1.0, false, true, 0,
                  100),
      make_strain(2, "Resistant_R", "R", "BtuB", false, 0.0, false, false, 1,
                  100),
  };
  return cfg;
}

void verify_v4_hdf5_layout(const std::filesystem::path& p, bool expect_eco) {
  h5::FileGuard fg{H5Fopen(p.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
  check(fg.f >= 0, "layout: opened v4 checkpoint file");
  check(h5::read_scalar_i64(fg.f, "/format_version") == 4,
        "layout: /format_version == 4");
  check(H5Lexists(fg.f, "/metadata/contract_id", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/coupling_mode", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/acid_inhibition_enabled", H5P_DEFAULT) >
                0 &&
            H5Lexists(fg.f, "/metadata/mucosal_ph_mode", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/bio_dt_s", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/ecological_macro_dt_s", H5P_DEFAULT) >
                0 &&
            H5Lexists(fg.f, "/metadata/t_unit_recalibration_status",
                      H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/prophage_recalibration_status",
                      H5P_DEFAULT) > 0,
        "layout: all required /metadata datasets present");
  check(H5Lexists(fg.f, "/ledger/mucosal_toxin_deaths", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/ledger/mucosal_sos_deaths", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/ledger/mucosal_prophage_deaths", H5P_DEFAULT) >
                0 &&
            H5Lexists(fg.f, "/ledger/luminal_toxin_deaths", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/ledger/luminal_sos_deaths", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/ledger/luminal_prophage_deaths", H5P_DEFAULT) >
                0 &&
            H5Lexists(fg.f, "/ledger/luminal_immigrations", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/ledger/mutation_conversions", H5P_DEFAULT) > 0,
        "layout: all expanded /ledger datasets present");
  check(H5Lexists(fg.f, "/stool/n_lineages", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/lineage_ids", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/lineage_strain_ids", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/window_counts", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/cum_counts", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/window_start_s", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/window_end_s", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/total_stool_exports", H5P_DEFAULT) > 0,
        "layout: all required /stool datasets present");
  if (expect_eco) {
    check(H5Lexists(fg.f, "/ecology/ou_shared", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/ou_guild", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/host_load_scale", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/next_strain_id", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/lumen_toxin", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/active_patch_counts", H5P_DEFAULT) >
                  0 &&
              H5Lexists(fg.f, "/ecology/strain_registry_table", H5P_DEFAULT) >
                  0,
          "layout: all required /ecology datasets present");
  }
}

void test_1_track_c_3day_daily_checkpoint_restart_parity() {
  std::cout << "[T1] Track C 3-day daily checkpoint-restart bit-exact parity\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_t1_"));
  const auto ck1 = tmp / "day1.h5";
  const auto ck2 = tmp / "test_pr_c2_day2.h5";
  const auto ck3 = tmp / "test_pr_c2_day3.h5";
  std::filesystem::remove(ck1);
  std::filesystem::remove(ck2);
  std::filesystem::remove(ck3);

  const SimulationConfig cfg = make_track_c_v4_config(424242);

  // Continuous 3-day reference run (72 hourly steps)
  ColonicChain ref;
  ref.init(cfg);
  for (int h = 0; h < 72; ++h) ref.step(3600.0);

  // Restarted 3-day run: Day 1 -> ck1 -> Day 2 -> ck2 -> Day 3 -> ck3
  ColonicChain leg1;
  leg1.init(cfg);
  for (int h = 0; h < 24; ++h) leg1.step(3600.0);
  leg1.write_checkpoint(ck1);
  verify_v4_hdf5_layout(ck1, true);

  ColonicChain leg2;
  leg2.init_from_checkpoint(cfg, ck1.string());
  check(leg2.ledger_rel_err() <= 1.0e-10,
        "T1: Day 1 restart ledger_rel_err <= 1e-10");
  check(leg2.stool_ledger_consistent(),
        "T1: Day 1 restart stool_ledger_consistent (<= 1e-12)");
  check(leg2.fingerprint() == leg1.fingerprint(),
        "T1: Day 1 immediate post-restore fingerprint matches bit-exact");
  for (int h = 0; h < 24; ++h) leg2.step(3600.0);
  leg2.write_checkpoint(ck2);

  ColonicChain leg3;
  leg3.init_from_checkpoint(cfg, ck2.string());
  check(leg3.ledger_rel_err() <= 1.0e-10,
        "T1: Day 2 restart ledger_rel_err <= 1e-10");
  check(leg3.stool_ledger_consistent(),
        "T1: Day 2 restart stool_ledger_consistent (<= 1e-12)");
  for (int h = 0; h < 24; ++h) leg3.step(3600.0);
  leg3.write_checkpoint(ck3);

  check(leg3.fingerprint() == ref.fingerprint(),
        "T1: 3-day daily checkpoint-restart fingerprint == continuous 3-day "
        "run bit-exact");
  check(leg3.ledger_rel_err() <= 1.0e-10 && ref.ledger_rel_err() <= 1.0e-12,
        "T1: Day 3 final ledger closure <= 1e-10");
  check(leg3.stool_ledger_consistent() && ref.stool_ledger_consistent(),
        "T1: Day 3 stool cumulative sum == ledger.stool_exports within 1e-12");
  check(std::abs(leg3.stool().window_total() - ref.stool().window_total()) <=
            1e-12 * std::max(1.0, ref.stool().window_total()),
        "T1: Day 3 stool window counts match continuous run");
  check(leg3.stool().window_start_s == 2.0 * 86400.0 &&
            leg3.stool().window_end_s == 3.0 * 86400.0,
        "T1: Day 3 stool window bounds exact [172800, 259200]");

  std::filesystem::remove_all(tmp);
}

void test_2_standard_v4_restart_and_v3_backward_compat() {
  std::cout << "[T2] Standard chain v4 restart + backward-compatible v3 read\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_t2_"));
  const auto v4_path = tmp / "std_v4.h5";
  const auto v3_path = tmp / "test_pr_c2_std_v3.h5";
  std::filesystem::remove(v4_path);
  std::filesystem::remove(v3_path);

  SimulationConfig cfg;
  cfg.seed = 77701;
  cfg.time.bio_dt = 300.0;
  cfg.time.total_time = 3600.0;
  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = 16;
  cfg.layer3.lumen_seed_cells = 1.0e5;
  cfg.initial_strains = {
      make_strain(0, "WT_A", "S", "", false, 1.0, false, false, 0, 20),
      make_strain(1, "WT_B", "R", "", false, 0.0, false, false, 0, 20),
  };

  ColonicChain ref;
  ref.init(cfg);
  for (int k = 0; k < 12; ++k) ref.step(300.0);

  ColonicChain half;
  half.init(cfg);
  for (int k = 0; k < 6; ++k) half.step(300.0);
  half.write_checkpoint(v4_path);
  verify_v4_hdf5_layout(v4_path, false);

  ColonicChain resumed;
  resumed.init_from_checkpoint(cfg, v4_path.string());
  check(resumed.stool_ledger_consistent(),
        "T2: standard v4 restored stool_ledger_consistent");
  for (int k = 0; k < 6; ++k) resumed.step(300.0);
  check(resumed.fingerprint() == ref.fingerprint(),
        "T2: standard v4 checkpoint-restart fingerprint matches continuous run");

  // Synthesize a legacy format_version = 3 fixture by copying v4 and removing
  // /stool, /metadata, and setting /format_version = 3.
  std::filesystem::copy_file(v4_path, v3_path,
                             std::filesystem::copy_options::overwrite_existing);
  {
    h5::FileGuard fg{H5Fopen(v3_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT)};
    H5Ldelete(fg.f, "/format_version", H5P_DEFAULT);
    h5::write_scalar_i64(fg.f, "/format_version", 3);
    H5Ldelete(fg.f, "/stool", H5P_DEFAULT);
    H5Ldelete(fg.f, "/metadata", H5P_DEFAULT);
  }

  ColonicChain from_v3;
  from_v3.init_from_checkpoint(cfg, v3_path.string());
  check(from_v3.ledger_closed(),
        "T2: backward-compatible v3 checkpoint loaded with closed ledger");
  check(from_v3.stool().cum_lineage_counts.empty() &&
            from_v3.stool().window_lineage_counts.empty(),
        "T2: v3 checkpoint initializes empty /stool/ safely");
  for (int k = 0; k < 6; ++k) from_v3.step(300.0);
  check(from_v3.ledger_closed() && from_v3.stool().window_total() > 0.0 &&
            from_v3.stool_ledger_consistent() &&
            from_v3.stool().pre_v4_unallocated_exports > 0.0,
        "T2: stepping after v3 load preserves ledger closure, tracks "
        "pre_v4_unallocated_exports, and accumulates new stool exports");

  // Attempting to restore Track C from a v3 checkpoint must fail closed
  SimulationConfig tc_cfg = make_track_c_v4_config(77701);
  bool threw_v3_tc = false;
  try {
    ColonicChain bad;
    bad.init_from_checkpoint(tc_cfg, v3_path.string());
  } catch (const HDF5Error&) {
    threw_v3_tc = true;
  }
  check(threw_v3_tc,
        "T2: Track C restore from v3 checkpoint fails closed with HDF5Error");

  std::filesystem::remove_all(tmp);
}


void test_3_branch_c_patch_table_v2_coupled_checkpoint_and_mismatch() {
  const auto tmp = std::filesystem::current_path() /
                   "gutibm_test_l3_ckpt_v4_branch_c";
  std::filesystem::remove_all(tmp);
  std::filesystem::create_directories(tmp);

  SimulationConfig cfg_coupled = make_track_c_v4_config(88801);
  cfg_coupled.layer3.use_patch_table_v2 = true;
  cfg_coupled.layer3.allow_reference_patch_table_v2 = true;
  cfg_coupled.layer3.patch_table_v2_mc_replicate_seed = 424242ULL;
  cfg_coupled.layer3.patch_table_v2_stratum_supply_mode =
      PatchTableV2StratumSupplyMode::Layer2StratumDefaults;

  // Continuous 2-day reference run
  ColonicChain cont;
  cont.init(cfg_coupled);
  for (int h = 0; h < 48; ++h) cont.step(3600.0);

  // Split 1-day checkpoint + restore + 1-day run
  const auto ckpt_coupled = tmp / "branch_c_day1.h5";
  ColonicChain leg1;
  leg1.init(cfg_coupled);
  for (int h = 0; h < 24; ++h) leg1.step(3600.0);
  leg1.write_checkpoint(ckpt_coupled.string());

  {
    h5::FileGuard fg{
        H5Fopen(ckpt_coupled.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
    check(fg.f >= 0, "T3: opened Branch C coupled v4 checkpoint");
    check(h5::read_scalar_i64(fg.f, "/ecology/patch_table_v2_coupled") == 1,
          "T3: /ecology/patch_table_v2_coupled == 1");
    check(h5::read_scalar_i64(fg.f, "/ecology/patch_table_v2_mc_seed") ==
              424242LL,
          "T3: /ecology/patch_table_v2_mc_seed == 424242");
    check(h5::read_scalar_i64(fg.f, "/ecology/patch_table_v2_stratum_supply_mode") ==
              static_cast<int64_t>(PatchTableV2StratumSupplyMode::Layer2StratumDefaults),
          "T3: /ecology/patch_table_v2_stratum_supply_mode persisted");
    check(std::abs(h5::read_scalar_f64(fg.f, "/ecology/patch_table_v2_t_unit_scale") -
                   1.0) <= 1.0e-12,
          "T3: /ecology/patch_table_v2_t_unit_scale persisted");
    check(H5Lexists(fg.f, "/ecology/stratum_cache_flat", H5P_DEFAULT) > 0 &&
              H5Lexists(fg.f, "/ecology/patch_stratum_ids", H5P_DEFAULT) > 0,
          "T3: Branch C stratum cache and schedule datasets persisted");
  }

  ColonicChain leg2;
  leg2.init_from_checkpoint(cfg_coupled, ckpt_coupled.string());
  for (int h = 0; h < 24; ++h) leg2.step(3600.0);

  check(leg2.ecology_v2() != nullptr &&
            leg2.ecology_v2()->fingerprint() ==
                cont.ecology_v2()->fingerprint(),
        "T3: Branch C coupled checkpoint-restart matches continuous run bit-exact");
  check(leg2.ledger_rel_err() <= 1.0e-12,
        "T3: Branch C coupled checkpoint-restart ledger closure <= 1e-12");

  // Fail-closed cross-mode restore: coupled checkpoint into uncoupled config
  SimulationConfig cfg_uncoupled = make_track_c_v4_config(88801);
  cfg_uncoupled.layer3.use_patch_table_v2 = false;
  bool threw_c2u = false;
  try {
    ColonicChain bad;
    bad.init_from_checkpoint(cfg_uncoupled, ckpt_coupled.string());
  } catch (const HDF5Error&) {
    threw_c2u = true;
  }
  check(threw_c2u,
        "T3: restoring coupled checkpoint with use_patch_table_v2=false fails closed");

  // Fail-closed cross-mode restore: uncoupled checkpoint into coupled config
  const auto ckpt_uncoupled = tmp / "legacy_day1.h5";
  ColonicChain leg_u;
  leg_u.init(cfg_uncoupled);
  for (int h = 0; h < 6; ++h) leg_u.step(3600.0);
  leg_u.write_checkpoint(ckpt_uncoupled.string());
  bool threw_u2c = false;
  try {
    ColonicChain bad;
    bad.init_from_checkpoint(cfg_coupled, ckpt_uncoupled.string());
  } catch (const HDF5Error&) {
    threw_u2c = true;
  }
  check(threw_u2c,
        "T3: restoring uncoupled checkpoint with use_patch_table_v2=true fails closed");

  // Fail-closed coupled parameter mismatches (MC seed, supply mode, t_unit_scale)
  auto expect_coupled_mismatch = [&](const SimulationConfig& bad_cfg,
                                     const std::string& label) {
    bool threw = false;
    try {
      ColonicChain bad;
      bad.init_from_checkpoint(bad_cfg, ckpt_coupled.string());
    } catch (const HDF5Error&) {
      threw = true;
    }
    check(threw, label);
  };

  SimulationConfig bad_seed = cfg_coupled;
  bad_seed.layer3.patch_table_v2_mc_replicate_seed = 999999ULL;
  expect_coupled_mismatch(
      bad_seed,
      "T3: restoring coupled checkpoint with mismatched mc_replicate_seed fails closed");

  SimulationConfig bad_mode = cfg_coupled;
  bad_mode.layer3.patch_table_v2_stratum_supply_mode =
      PatchTableV2StratumSupplyMode::UniformRegional;
  expect_coupled_mismatch(
      bad_mode,
      "T3: restoring coupled checkpoint with mismatched stratum_supply_mode fails closed");

  SimulationConfig bad_scale = cfg_coupled;
  bad_scale.layer3.patch_table_v2_t_unit_scale = 1.5;
  expect_coupled_mismatch(
      bad_scale,
      "T3: restoring coupled checkpoint with mismatched patch_table_v2_t_unit_scale fails closed");

  std::filesystem::remove_all(tmp);
}

}  // namespace

int main() {
  std::cout << "=== Layer-3 PR-C2 Checkpoint v4 & Stool HDF5 Tests ===\n";
  test_1_track_c_3day_daily_checkpoint_restart_parity();
  test_2_standard_v4_restart_and_v3_backward_compat();
  test_3_branch_c_patch_table_v2_coupled_checkpoint_and_mismatch();
  if (g_failures > 0) {
    std::cerr << g_failures << " checkpoint v4 check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All Layer-3 checkpoint v4 & stool tests passed.\n";
  return 0;
}
