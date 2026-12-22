/* -----------------------------------------------------------------------
   GutIBM – Stage 1 PR-C2 (C2-01, C2-02) Unit Tests:
     - 42-column kTimeseriesHeader (26 legacy + 16 trailing PR-C2 columns)
     - Optional per-strain timeseries export (layer3.strain_timeseries_file)
     - Key-order-invariant JSON & flat-key parsing for strain_timeseries_file
       and stool_window_s
     - Exact ledger identities:
         * sum(strain_mucosa) == patch_cells (and mucosa_inner + mucosa_outer == patch_cells)
         * mucosa_c + mucosa_s + mucosa_r == patch_cells
         * toxin_kill_deaths + sos_lysis_deaths + prophage_lytic_deaths == biological_deaths
         * non-degenerate mucosa_outer / mucosa_inner ratio (> 1.0, increasing axially)
     - StoolFluxCompartment window reset without altering cumulative ledger and
       |sum(stool.cum_lineage_counts) - ledger.stool_exports| <= 1e-12
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "config_json.h"
#include "input_parser.h"
#include "path_utils.h"
#include "types.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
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

std::vector<std::string> split_csv_line(const std::string& line) {
  std::vector<std::string> out;
  std::string cur;
  bool in_quotes = false;
  for (size_t i = 0; i < line.size(); ++i) {
    const char ch = line[i];
    if (ch == '"') {
      in_quotes = !in_quotes;
    } else if (ch == ',' && !in_quotes) {
      out.push_back(cur);
      cur.clear();
    } else {
      cur.push_back(ch);
    }
  }
  out.push_back(cur);
  return out;
}

SimulationConfig::InitialStrain make_csr_strain(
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

SimulationConfig make_track_c_csr_config(uint64_t seed) {
  SimulationConfig cfg;
  cfg.seed = seed;
  cfg.time.bio_dt = 3600.0;
  cfg.time.total_time = 2.0 * 86400.0;
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.colicin_enabled = true;
  cfg.layer3.eco_env_stoch_enabled = false;
  cfg.layer3.eco_host_load_log_sigma = 0.0;
  cfg.layer3.guild_partition_alpha = 0.0;
  cfg.layer3.n_patches_per_region = 64;
  cfg.layer3.lumen_seed_cells = 1.0e8;
  cfg.layer3.summary_interval_steps = 12;
  cfg.layer3.stool_window_s = 86400.0;
  // Test-local explicit fixture injection (strictly inside tests/)
  cfg.layer3.t_unit_patch_mol_m3 = 2.5e-8;
  cfg.layer3.t_unit_recalibration_status = "PENDING_POST_TRACK_D_RECALIBRATION";
  cfg.layer3.prophage_inducible_hazard_per_s = 5.0e-7;
  cfg.layer3.prophage_recalibration_status =
      "PENDING_POST_FIXPROPHAGE_RECALIBRATION";

  cfg.initial_strains = {
      make_csr_strain(0, "ColE2_Producer", "C", "BtuB", true, 0.0, true, false,
                      0, 120),
      make_csr_strain(1, "Sensitive_Lysogen", "S", "BtuB", false, 1.0, false,
                      true, 0, 120),
      make_csr_strain(2, "Resistant_Ref", "R", "BtuB", false, 0.0, false, false,
                      0, 120),
  };
  return cfg;
}

void test_1_timeseries_and_strain_census_identities() {
  std::cout << "[T1] Timeseries 42-col header, strain census, depth split & "
               "death ledger identities\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_c1_"));
  const auto ts_path = tmp / "timeseries.csv";
  const auto st_path = tmp / "strain_timeseries.csv";

  SimulationConfig cfg = make_track_c_csr_config(20261);
  cfg.layer3.timeseries_file = ts_path.string();
  cfg.layer3.strain_timeseries_file = st_path.string();

  ColonicChain chain;
  chain.init(cfg);
  const int cause = chain.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        "T1: Track C CSR run reached horizon cleanly");
  check(chain.ledger_closed(), "T1: chain ledger closed");
  check(chain.stool_ledger_consistent(),
        "T1: StoolFluxCompartment cumulative sum matches ledger.stool_exports "
        "within 1e-12");

  // Parse timeseries.csv
  std::ifstream ts_in(ts_path);
  check(ts_in.good(), "T1: timeseries.csv opened");
  std::string hdr_line;
  std::getline(ts_in, hdr_line);
  const auto cols = split_csv_line(hdr_line);
  check(cols.size() == 42, "T1: timeseries.csv has 42 columns (26 + 16)");
  check(cols[0] == "step" && cols[25] == "hapc",
        "T1: existing 26 columns preserved in exact positions 0..25");
  const std::vector<std::string> expected_trailing = {
      "mucosa_c_cells",
      "mucosa_s_cells",
      "mucosa_r_cells",
      "lumen_c_cells",
      "lumen_s_cells",
      "lumen_r_cells",
      "stool_window_c_cells",
      "stool_window_s_cells",
      "stool_window_r_cells",
      "toxin_kill_deaths_cum",
      "sos_lysis_deaths_cum",
      "prophage_lytic_deaths_cum",
      "mucosa_inner_cells",
      "mucosa_outer_cells",
      "local_occ_density_per_mm2",
      "effective_exit_scale",
  };
  bool trailing_ok = (cols.size() == 42);
  for (size_t i = 0; i < expected_trailing.size() && trailing_ok; ++i) {
    if (cols[26 + i] != expected_trailing[i]) trailing_ok = false;
  }
  check(trailing_ok, "T1: all 16 trailing columns match exact C2-01 schema");

  std::map<std::string, size_t> col_idx;
  for (size_t i = 0; i < cols.size(); ++i) col_idx[cols[i]] = i;

  struct TsSnap {
    double patch_cells = 0.0;
    double lumen_cells = 0.0;
    double muc_c = 0.0, muc_s = 0.0, muc_r = 0.0;
    double lum_c = 0.0, lum_s = 0.0, lum_r = 0.0;
    double st_c = 0.0, st_s = 0.0, st_r = 0.0;
    double tox = 0.0, sos = 0.0, pro = 0.0;
    double inner = 0.0, outer = 0.0;
    double occ_dens = 0.0, exit_scale = 0.0;
  };
  std::map<std::string, TsSnap> last_ts;
  int last_step = -1;
  std::string line;
  while (std::getline(ts_in, line)) {
    if (line.empty()) continue;
    const auto f = split_csv_line(line);
    const int step = std::stoi(f[col_idx["step"]]);
    const std::string reg = f[col_idx["region"]];
    TsSnap s;
    s.patch_cells = std::stod(f[col_idx["patch_cells"]]);
    s.lumen_cells = std::stod(f[col_idx["lumen_cells"]]);
    s.muc_c = std::stod(f[col_idx["mucosa_c_cells"]]);
    s.muc_s = std::stod(f[col_idx["mucosa_s_cells"]]);
    s.muc_r = std::stod(f[col_idx["mucosa_r_cells"]]);
    s.lum_c = std::stod(f[col_idx["lumen_c_cells"]]);
    s.lum_s = std::stod(f[col_idx["lumen_s_cells"]]);
    s.lum_r = std::stod(f[col_idx["lumen_r_cells"]]);
    s.st_c = std::stod(f[col_idx["stool_window_c_cells"]]);
    s.st_s = std::stod(f[col_idx["stool_window_s_cells"]]);
    s.st_r = std::stod(f[col_idx["stool_window_r_cells"]]);
    s.tox = std::stod(f[col_idx["toxin_kill_deaths_cum"]]);
    s.sos = std::stod(f[col_idx["sos_lysis_deaths_cum"]]);
    s.pro = std::stod(f[col_idx["prophage_lytic_deaths_cum"]]);
    s.inner = std::stod(f[col_idx["mucosa_inner_cells"]]);
    s.outer = std::stod(f[col_idx["mucosa_outer_cells"]]);
    s.occ_dens = std::stod(f[col_idx["local_occ_density_per_mm2"]]);
    s.exit_scale = std::stod(f[col_idx["effective_exit_scale"]]);
    if (step >= last_step) {
      last_step = step;
      last_ts[reg] = s;
    }
  }
  check(last_step == 48 && last_ts.size() == 3,
        "T1: timeseries captured final step (48) across all 3 regions");

  // Parse strain_timeseries.csv
  std::ifstream st_in(st_path);
  check(st_in.good(), "T1: strain_timeseries.csv opened");
  std::string st_hdr;
  std::getline(st_in, st_hdr);
  const auto st_cols = split_csv_line(st_hdr);
  const std::vector<std::string> expected_st_cols = {
      "step",
      "time_s",
      "region",
      "strain_id",
      "strain_name",
      "phenotype",
      "guild_id",
      "origin",
      "mucosa_inner_cells",
      "mucosa_outer_cells",
      "lumen_cells",
      "stool_window_cells",
      "stool_cum_cells",
      "toxin_kill_deaths",
      "sos_lysis_deaths",
      "prophage_lytic_deaths",
  };
  check(st_cols == expected_st_cols,
        "T1: strain_timeseries.csv matches exact 16-column C2-01 schema");
  std::map<std::string, size_t> sidx;
  for (size_t i = 0; i < st_cols.size(); ++i) sidx[st_cols[i]] = i;

  std::map<std::string, double> st_muc_sum, st_lum_sum, st_tox_sum, st_sos_sum,
      st_pro_sum, st_swin_sum, st_scum_sum;
  while (std::getline(st_in, line)) {
    if (line.empty()) continue;
    const auto f = split_csv_line(line);
    if (std::stoi(f[sidx["step"]]) != last_step) continue;
    const std::string reg = f[sidx["region"]];
    st_muc_sum[reg] +=
        std::stod(f[sidx["mucosa_inner_cells"]]) +
        std::stod(f[sidx["mucosa_outer_cells"]]);
    st_lum_sum[reg] += std::stod(f[sidx["lumen_cells"]]);
    st_swin_sum[reg] += std::stod(f[sidx["stool_window_cells"]]);
    st_scum_sum[reg] += std::stod(f[sidx["stool_cum_cells"]]);
    st_tox_sum[reg] += std::stod(f[sidx["toxin_kill_deaths"]]);
    st_sos_sum[reg] += std::stod(f[sidx["sos_lysis_deaths"]]);
    st_pro_sum[reg] += std::stod(f[sidx["prophage_lytic_deaths"]]);
  }

  double total_tox = 0.0, total_sos = 0.0, total_pro = 0.0;
  for (const char* reg_c : {"cecum", "transverse", "descending"}) {
    const std::string reg(reg_c);
    const auto& ts = last_ts.at(reg);
    const double csr_muc = ts.muc_c + ts.muc_s + ts.muc_r;
    const double dep_muc = ts.inner + ts.outer;
    const double csr_lum = ts.lum_c + ts.lum_s + ts.lum_r;
    check(std::abs(csr_muc - ts.patch_cells) <=
              1e-9 * std::max(1.0, ts.patch_cells),
          "T1: " + reg + " mucosa C+S+R == patch_cells");
    check(std::abs(dep_muc - ts.patch_cells) <=
              1e-9 * std::max(1.0, ts.patch_cells),
          "T1: " + reg + " mucosa_inner + mucosa_outer == patch_cells");
    check(std::abs(st_muc_sum[reg] - ts.patch_cells) <=
              1e-9 * std::max(1.0, ts.patch_cells),
          "T1: " + reg + " sum(strain_mucosa) == patch_cells");
    check(std::abs(csr_lum - ts.lumen_cells) <=
              1e-9 * std::max(1.0, ts.lumen_cells),
          "T1: " + reg + " lumen C+S+R == lumen_cells");
    check(std::abs(st_lum_sum[reg] - ts.lumen_cells) <=
              1e-9 * std::max(1.0, ts.lumen_cells),
          "T1: " + reg + " sum(strain_lumen) == lumen_cells");
    check(std::abs(st_tox_sum[reg] - ts.tox) <= 1e-9 * std::max(1.0, ts.tox) &&
              std::abs(st_sos_sum[reg] - ts.sos) <=
                  1e-9 * std::max(1.0, ts.sos) &&
              std::abs(st_pro_sum[reg] - ts.pro) <=
                  1e-9 * std::max(1.0, ts.pro),
          "T1: " + reg + " per-strain deaths sum to timeseries death columns");
    check(ts.outer > ts.inner && ts.inner > 0.0,
          "T1: " + reg + " non-degenerate outer > inner mucus split (MUC-16S-05)");
    check(ts.occ_dens > 0.0 && ts.exit_scale > 0.0,
          "T1: " + reg + " local_occ_density_per_mm2 and effective_exit_scale > 0");
    total_tox += ts.tox;
    total_sos += ts.sos;
    total_pro += ts.pro;
  }

  // Axial outer/inner enrichment gradient (human_mri_v2: cecum < transverse < descending)
  const double ratio_c = last_ts["cecum"].outer / last_ts["cecum"].inner;
  const double ratio_t =
      last_ts["transverse"].outer / last_ts["transverse"].inner;
  const double ratio_d =
      last_ts["descending"].outer / last_ts["descending"].inner;
  check(ratio_d > ratio_t && ratio_t > ratio_c && ratio_c > 1.0,
        "T1: axial outer/inner ratio increases strictly proximal->distal");

  // Exact death identity against biological deaths in Track C ledger
  const auto& L = chain.ledger();
  const double bio_deaths =
      L.mucosal_toxin_deaths + L.luminal_toxin_deaths +
      L.mucosal_sos_deaths + L.luminal_sos_deaths +
      L.mucosal_prophage_deaths + L.luminal_prophage_deaths;
  check(total_tox > 0.0 && total_sos > 0.0 && total_pro > 0.0,
        "T1: non-zero toxin, SOS, and prophage deaths all recorded");
  check(std::abs((total_tox + total_sos + total_pro) - bio_deaths) <=
            1e-9 * std::max(1.0, bio_deaths),
        "T1: toxin + sos + prophage == biological_deaths");

  // Stool window & cumulative checks on descending region
  const auto& desc = last_ts["descending"];
  const double swin_csr = desc.st_c + desc.st_s + desc.st_r;
  check(swin_csr > 0.0 &&
            std::abs(swin_csr - st_swin_sum["descending"]) <=
                1e-9 * std::max(1.0, swin_csr),
        "T1: descending stool_window C+S+R matches strain stool_window sum");
  check(std::abs(st_scum_sum["descending"] - L.stool_exports) <=
            1e-9 * std::max(1.0, L.stool_exports),
        "T1: descending sum(strain stool_cum) == ledger.stool_exports");
  check(st_swin_sum["descending"] < L.stool_exports,
        "T1: Day 2 stool window rolled over cleanly (< 2-day cumulative total)");

  std::filesystem::remove_all(tmp);
}

void test_2_stool_window_manual_reset_and_json_key_order() {
  std::cout << "[T2] Stool window reset without altering cumulative ledger & "
               "JSON key-order invariance\n";
  SimulationConfig cfg = make_track_c_csr_config(20262);
  cfg.layer3.stool_window_s = 0.0;  // manual reset mode
  ColonicChain ch;
  ch.init(cfg);
  for (int h = 0; h < 6; ++h) ch.step(3600.0);
  const double cum_before = ch.ledger().stool_exports;
  const double win_before = ch.stool().window_total();
  check(cum_before > 0.0 && std::abs(win_before - cum_before) <= 1e-12 * cum_before,
        "T2: before reset window_total == cumulative stool_exports");
  ch.reset_stool_window();
  check(ch.stool().window_total() == 0.0,
        "T2: reset_stool_window clears window counts to 0");
  check(std::abs(ch.ledger().stool_exports - cum_before) <= 1e-15 &&
            ch.stool_ledger_consistent(),
        "T2: reset_stool_window preserves cumulative ledger & <=1e-12 invariant");
  for (int h = 0; h < 6; ++h) ch.step(3600.0);
  check(ch.stool().window_total() > 0.0 &&
            ch.stool().window_total() < ch.ledger().stool_exports &&
            ch.stool_ledger_consistent(),
        "T2: post-reset accumulation tracks new window while cum matches ledger");

  // Key-order-invariant JSON parsing for strain_timeseries_file & stool_window_s
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_c2_"));
  const auto j1 = tmp / "order1.json";
  const auto j2 = tmp / "order2.json";
  {
    std::ofstream f(j1);
    f << R"({
      "layer3": {
        "enabled": true,
        "host_preset": "human_mri_v2",
        "strain_timeseries_file": "out_strains.csv",
        "stool_window_s": 43200.0
      }
    })";
  }
  {
    std::ofstream f(j2);
    f << R"({
      "layer3": {
        "stool_window_s": 43200.0,
        "strain_timeseries_file": "out_strains.csv",
        "host_preset": "human_mri_v2",
        "enabled": true
      }
    })";
  }
  const SimulationConfig c1 = InputParser::parse(j1.string());
  const SimulationConfig c2 = InputParser::parse(j2.string());
  check(c1.layer3.strain_timeseries_file == "out_strains.csv" &&
            c2.layer3.strain_timeseries_file == "out_strains.csv" &&
            c1.layer3.stool_window_s == 43200.0 &&
            c2.layer3.stool_window_s == 43200.0,
        "T2: JSON key-order invariance for strain_timeseries_file and "
        "stool_window_s");
  // Devin #6: reject non-divisible stool_window_s and verify exact rollover
  {
    SimulationConfig bad_90m = make_track_c_csr_config(20264);
    bad_90m.time.bio_dt = 3600.0;
    bad_90m.layer3.stool_window_s = 5400.0;  // 90 min not divisible by 1 h
    bool threw_90m = false;
    try {
      ColonicChain bad_ch;
      bad_ch.init(bad_90m);
    } catch (const ConfigError&) {
      threw_90m = true;
    }
    check(threw_90m,
          "T2: non-divisible stool_window_s (5400 s / 3600 s) throws ConfigError");

    SimulationConfig bad_short = make_track_c_csr_config(20265);
    bad_short.time.bio_dt = 3600.0;
    bad_short.layer3.stool_window_s = 1800.0;  // shorter than bio_dt
    bool threw_short = false;
    try {
      ColonicChain bad_ch;
      bad_ch.init(bad_short);
    } catch (const ConfigError&) {
      threw_short = true;
    }
    check(threw_short,
          "T2: stool_window_s < bio_dt throws ConfigError");

    SimulationConfig exact_2h = make_track_c_csr_config(20266);
    exact_2h.time.bio_dt = 3600.0;
    exact_2h.layer3.stool_window_s = 7200.0;  // exact 2-step window
    ColonicChain exact_ch;
    exact_ch.init(exact_2h);
    exact_ch.step(3600.0);
    exact_ch.step(3600.0);
    check(std::abs(exact_ch.stool().window_start_s - 0.0) <= 1e-9 &&
              std::abs(exact_ch.stool().window_end_s - 7200.0) <= 1e-9,
          "T2: first exact 2h stool window spans [0, 7200]");
    exact_ch.step(3600.0);
    exact_ch.step(3600.0);
    check(std::abs(exact_ch.stool().window_start_s - 7200.0) <= 1e-9 &&
              std::abs(exact_ch.stool().window_end_s - 14400.0) <= 1e-9 &&
              exact_ch.stool_ledger_consistent(),
          "T2: second exact 2h stool window spans [7200, 14400] with zero drift");
  }

  std::filesystem::remove_all(tmp);
}

void test_3_legacy_chain_stool_and_census() {
  std::cout << "[T3] Standard (non-Track-C) chain StoolFluxCompartment & "
               "42-col timeseries\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_c3_"));
  const auto ts_path = tmp / "legacy_ts.csv";
  const auto st_path = tmp / "legacy_st.csv";

  SimulationConfig cfg;
  cfg.seed = 20263;
  cfg.time.bio_dt = 300.0;
  cfg.time.total_time = 1800.0;
  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = 16;
  cfg.layer3.summary_interval_steps = 6;
  cfg.layer3.lumen_seed_cells = 1.0e5;
  cfg.layer3.timeseries_file = ts_path.string();
  cfg.layer3.strain_timeseries_file = st_path.string();
  cfg.initial_strains = {
      make_csr_strain(0, "WT_S", "S", "", false, 1.0, false, false, 0, 20),
      make_csr_strain(1, "Res_R", "R", "", false, 0.0, false, false, 0, 20),
  };

  ColonicChain chain;
  chain.init(cfg);
  const int cause = chain.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        "T3: legacy chain reached horizon");
  check(chain.stool_ledger_consistent() && chain.ledger().stool_exports > 0.0,
        "T3: legacy chain StoolFluxCompartment matches ledger.stool_exports "
        "within 1e-12");

  std::ifstream ts_in(ts_path);
  std::string hdr;
  std::getline(ts_in, hdr);
  check(split_csv_line(hdr).size() == 42,
        "T3: legacy chain timeseries emits all 42 columns");

  // Verify shared timeseries_file / strain_timeseries_file fails closed
  SimulationConfig clash_cfg = cfg;
  clash_cfg.layer3.timeseries_file = (tmp / "shared.csv").string();
  clash_cfg.layer3.strain_timeseries_file = (tmp / "shared.csv").string();
  ColonicChain clash_chain;
  clash_chain.init(clash_cfg);
  bool threw_clash = false;
  try {
    clash_chain.run();
  } catch (const ConfigError&) {
    threw_clash = true;
  }
  check(threw_clash,
        "T3: shared timeseries_file and strain_timeseries_file fails closed");

  // Also verify hard-link alias of an existing file fails closed before truncating
  const auto existing_csv = tmp / "existing.csv";
  const auto hardlink_csv = tmp / "existing_alias.csv";
  {
    std::ofstream seed(existing_csv);
    seed << "sentinel_do_not_truncate\n";
  }
  std::filesystem::create_hard_link(existing_csv, hardlink_csv);
  SimulationConfig alias_cfg = cfg;
  alias_cfg.layer3.timeseries_file = existing_csv.string();
  alias_cfg.layer3.strain_timeseries_file = hardlink_csv.string();
  ColonicChain alias_chain;
  alias_chain.init(alias_cfg);
  bool threw_alias = false;
  try {
    alias_chain.run();
  } catch (const ConfigError&) {
    threw_alias = true;
  }
  std::ifstream check_sentinel(existing_csv);
  std::string sentinel_line;
  std::getline(check_sentinel, sentinel_line);
  check(threw_alias && sentinel_line == "sentinel_do_not_truncate",
        "T3: hard-link alias fails closed without truncating existing file");

  std::filesystem::remove_all(tmp);
}

void test_4_legacy_same_type_distinct_genotypes_and_guard() {
  std::cout << "[T4] Legacy same-type distinct-genotype strain separation & "
               "indistinguishable-strain fail-closed guard\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_pr_c2_c4_"));
  const auto st_path = tmp / "same_type_strains.csv";

  SimulationConfig cfg;
  cfg.seed = 20267;
  cfg.time.bio_dt = 300.0;
  cfg.time.total_time = 600.0;
  cfg.layer3.enabled = true;
  cfg.layer3.n_patches_per_region = 24;
  cfg.layer3.summary_interval_steps = 2;
  cfg.layer3.lumen_seed_cells = 1.0e5;
  cfg.layer3.strain_timeseries_file = st_path.string();
  // All 3 strains intentionally share type = 1, distinguished by founder genotype.
  SimulationConfig::InitialStrain st_c =
      make_csr_strain(1, "SameType_C", "C", "BtuB", true, 1.0, false, false, 0, 30);
  st_c.plasmids.emplace_back("ColE2");
  st_c.receptor_expression["BtuB"] = 1.0;

  SimulationConfig::InitialStrain st_s =
      make_csr_strain(1, "SameType_S", "S", "BtuB", false, 1.0, false, false, 0, 30);
  st_s.receptor_expression["BtuB"] = 1.0;

  SimulationConfig::InitialStrain st_r =
      make_csr_strain(1, "SameType_R", "R", "BtuB", false, 0.0, false, false, 0, 30);
  st_r.receptor_expression["BtuB"] = 0.0;

  cfg.initial_strains = {st_c, st_s, st_r};

  ColonicChain chain;
  chain.init(cfg);
  const int cause = chain.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        "T4: legacy same-type distinct-genotype chain reached horizon");

  double tot_c = 0.0;
  double tot_s = 0.0;
  double tot_r = 0.0;
  double tot_patch = 0.0;
  for (Int r = 0; r < kRegionCount; ++r) {
    const RegionPhenotypeCensus c = chain.region_phenotype_census(r);
    tot_c += c.mucosa_c_cells;
    tot_s += c.mucosa_s_cells;
    tot_r += c.mucosa_r_cells;
    tot_patch += static_cast<double>(chain.region(r).segment.observables().patch_cells);
  }
  check(tot_c > 0.0 && tot_s > 0.0 && tot_r > 0.0,
        "T4: legacy same-type distinct-genotype census separates C, S, and R");
  check(std::abs((tot_c + tot_s + tot_r) - tot_patch) <= 1e-9,
        "T4: legacy same-type C+S+R equals total patch_cells");

  std::ifstream st_in(st_path);
  std::string line;
  std::getline(st_in, line);
  std::map<int, double> mucosa_by_sid;
  while (std::getline(st_in, line)) {
    if (line.empty()) continue;
    const auto f = split_csv_line(line);
    const int sid = std::stoi(f[3]);
    mucosa_by_sid[sid] += std::stod(f[8]) + std::stod(f[9]);
  }
  check(mucosa_by_sid[0] > 0.0 && mucosa_by_sid[1] > 0.0 && mucosa_by_sid[2] > 0.0,
        "T4: per-strain CSV reports positive mucosal cells for all 3 same-type strains");

  // Two strains with identical type AND identical founder genotype must fail closed.
  SimulationConfig dup_cfg = cfg;
  dup_cfg.layer3.strain_timeseries_file.clear();
  dup_cfg.initial_strains = {
      make_csr_strain(1, "Dup_A", "S", "", false, 1.0, false, false, 0, 20),
      make_csr_strain(1, "Dup_B", "S", "", false, 1.0, false, false, 0, 20),
  };
  bool threw_dup = false;
  try {
    ColonicChain dup_chain;
    dup_chain.init(dup_cfg);
  } catch (const ConfigError&) {
    threw_dup = true;
  }
  check(threw_dup,
        "T4: legacy indistinguishable same-type identical-genotype strains fail closed");

  std::filesystem::remove_all(tmp);
}

}  // namespace

int main() {
  std::cout << "=== Layer-3 PR-C2 Strain Census & Stool Flux Tests ===\n";
  test_1_timeseries_and_strain_census_identities();
  test_2_stool_window_manual_reset_and_json_key_order();
  test_3_legacy_chain_stool_and_census();
  test_4_legacy_same_type_distinct_genotypes_and_guard();
  if (g_failures > 0) {
    std::cerr << g_failures << " strain census check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All Layer-3 strain census & stool flux tests passed.\n";
  return 0;
}
