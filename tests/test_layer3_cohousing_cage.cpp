/* -----------------------------------------------------------------------
   GutIBM – Layer-3 Multi-Host Co-Housing Cage Unit & Invariant Tests
   (COL-07: Kirkup & Riley 2004, Nature 3-mouse co-housed C-S-R cage).

   Verifies the 4 required mathematical invariants + telemetry & strict JSON:
     1. Zero-rate exact equivalence: coprophagy_transfer_rate_per_day == 0.0
        across n_hosts = 3 reproduces independent single-host ColonicChain
        trajectories to <= 1e-12.
     2. Host-index permutation invariance (G3 extension): permuting host
        order {0, 1, 2} together with permuted host_seeds and initial strain
        assignments yields invariant aggregate cage strain totals, per-host
        logical trajectories, and coprophagy transfer counts.
     3. Exact cage-wide mass conservation (<= 1e-12) and non-negativity
        across active coprophagy + colicin killing + purge events.
     4. Positive transfer mechanics: an initially absent strain seeded in
        cage-mate j colonizes host i at t > 0 when rate > 0, and stays
        strictly 0.0 when rate == 0.
     5. Telemetry file outputs (per-host + aggregate + cage_timeseries.csv)
        and strict InputParser::parse() validation & error rejection.
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "cohousing_cage.h"
#include "error.h"
#include "input_parser.h"
#include "path_utils.h"
#include "types.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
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

bool rel_close(Real a, Real b, Real tol = 1.0e-12) {
  const Real scale = std::max<Real>({1.0, std::abs(a), std::abs(b)});
  return std::abs(a - b) <= tol * scale;
}

std::vector<std::string> split_csv_line(const std::string& line) {
  std::vector<std::string> out;
  std::string cur;
  for (const char ch : line) {
    if (ch == ',') {
      out.push_back(cur);
      cur.clear();
    } else if (ch != '\r') {
      cur.push_back(ch);
    }
  }
  out.push_back(cur);
  return out;
}

SimulationConfig::InitialStrain make_csr_strain(
    Int type, const std::string& name, const std::string& pheno,
    bool is_immune, Real tox_aff, bool sos_enabled, Int count) {
  SimulationConfig::InitialStrain s;
  s.type = type;
  s.name = name;
  s.count = count;
  s.mu_max = 2.0e-4;
  s.phylogroup = "A";
  s.guild_id = 0;
  s.phenotype = pheno;
  s.target_receptor = "BtuB";
  s.is_immune = is_immune;
  s.toxin_affinity = tox_aff;
  s.sos_lysis_enabled = sos_enabled;
  s.is_lysogen = false;
  return s;
}

SimulationConfig make_col07_test_config(uint64_t seed, Real coprophagy_rate,
                                        Real bolus_cells, Real total_time_s,
                                        bool with_purge = false) {
  SimulationConfig cfg;
  cfg.seed = seed;
  cfg.time.bio_dt = 60.0;
  cfg.time.total_time = total_time_s;
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, "murine_strep_spf");
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.colicin_enabled = true;
  cfg.layer3.eco_env_stoch_enabled = true;
  cfg.layer3.eco_immigration_enabled = false;
  cfg.layer3.eco_mutation_enabled = false;
  cfg.layer3.n_patches_per_region = 32;
  cfg.layer3.lumen_seed_cells = 1.0e8;
  cfg.layer3.summary_interval_steps = 30;
  cfg.layer3.stool_window_s = 3600.0;
  cfg.layer3.t_unit_patch_mol_m3 = 2.5e-8;
  cfg.layer3.t_unit_recalibration_status = "CALIBRATED_POST_WAVE_F1";
  cfg.layer3.prophage_inducible_hazard_per_s = 0.0;
  cfg.layer3.prophage_recalibration_status = "CALIBRATED_POST_WAVE_F0";
  cfg.layer3.cohousing_n_hosts = 3;
  // Mouse 0 = C (0), Mouse 1 = R (2), Mouse 2 = S (1)
  cfg.layer3.cohousing_initial_host_strains = {{0}, {2}, {1}};
  cfg.layer3.coprophagy_transfer_rate_per_day = coprophagy_rate;
  cfg.layer3.coprophagy_bolus_cells = bolus_cells;

  if (with_purge) {
    cfg.layer3.purge.enabled = true;
    cfg.layer3.purge.protocol = interfaces_v2::PurgeProtocol::CoordinatedMucosalFlush;
    cfg.layer3.purge.trigger_time_h = 0.5;
    cfg.layer3.purge.duration_h = 0.5;
    cfg.layer3.purge.lumen_wash_mult = 10.0;
    cfg.layer3.purge.mucosa_shear_mult = 6.0;
  }

  cfg.initial_strains = {
      make_csr_strain(0, "ColE2_Producer_C", "C", true, 0.0, true, 120),
      make_csr_strain(1, "ColE2_Sensitive_S", "S", false, 1.0, false, 120),
      make_csr_strain(2, "ColE2_Resistant_R", "R", false, 0.0, false, 120),
  };
  return cfg;
}

void verify_all_populations_non_negative(const MultiHostCageDriver& driver,
                                         bool& any_negative) {
  for (size_t h = 0; h < driver.n_hosts(); ++h) {
    const ColonicChain& chain = driver.host(h);
    const ColicinEcologyEngine* eco = chain.ecology_v2();
    if (eco != nullptr) {
      for (Int r = 0; r < kRegionCount; ++r) {
        for (const Real v : eco->region_mucosal_by_strain(r)) {
          if (v < 0.0 || !std::isfinite(v)) any_negative = true;
        }
        for (const Real v : eco->region_luminal_by_strain(r)) {
          if (v < 0.0 || !std::isfinite(v)) any_negative = true;
        }
      }
    }
    for (const auto& [sid, cnt] : driver.available_stool_by_strain(h)) {
      (void)sid;
      if (cnt < 0.0 || !std::isfinite(cnt)) any_negative = true;
    }
  }
}

void test_zero_rate_exact_equivalence() {
  std::cout << "[1] Zero-rate exact equivalence vs independent ColonicChain\n";
  const SimulationConfig cage_cfg =
      make_col07_test_config(830600ULL, 0.0, 1.0e5, 3600.0);

  MultiHostCageDriver cage;
  cage.init(cage_cfg);

  std::vector<SimulationConfig> solo_cfgs(3, cage_cfg);
  std::vector<std::unique_ptr<ColonicChain>> solo(3);
  const std::vector<Int> assigned = {0, 2, 1};
  for (size_t h = 0; h < 3; ++h) {
    SimulationConfig& scfg = solo_cfgs[h];
    scfg.seed = cage_cfg.seed + static_cast<uint64_t>(h);
    scfg.layer3.cohousing_n_hosts = 1;
    scfg.layer3.cohousing_initial_host_strains.clear();
    for (size_t s = 0; s < scfg.initial_strains.size(); ++s) {
      scfg.initial_strains[s].count =
          (static_cast<Int>(s) == assigned[h]) ? 120 : 0;
    }
    solo[h] = std::make_unique<ColonicChain>();
    solo[h]->init(scfg);
  }

  for (int step = 0; step < 60; ++step) {
    cage.step(60.0);
    for (size_t h = 0; h < 3; ++h) {
      solo[h]->step(60.0);
    }
  }

  check(cage.cum_coprophagy_events() == 0,
        "zero-rate cage records 0 coprophagy events");
  check(cage.ledger().coprophagy_ingested_cells == 0.0 &&
            cage.ledger().coprophagy_exported_cells == 0.0,
        "zero-rate cage records 0 ingested and 0 exported cells");
  check(cage.cage_ledger_rel_err() <= 1.0e-12,
        "zero-rate cage ledger closes within 1e-12");

  bool stocks_match = true;
  bool ledgers_match = true;
  bool zero_absent = true;
  for (size_t h = 0; h < 3; ++h) {
    if (!rel_close(cage.host(h).stocks(), solo[h]->stocks(), 1.0e-12)) {
      stocks_match = false;
    }
    const ChainLedger& cl = cage.host(h).ledger();
    const ChainLedger& sl = solo[h]->ledger();
    if (!rel_close(cl.stool_exports, sl.stool_exports, 1.0e-12) ||
        !rel_close(cl.luminal_births, sl.luminal_births, 1.0e-12) ||
        !rel_close(cl.mucosal_births, sl.mucosal_births, 1.0e-12)) {
      ledgers_match = false;
    }
    const auto totals = cage.host_strain_totals(h);
    for (Int sid = 0; sid < 3; ++sid) {
      if (sid != assigned[h]) {
        const auto it = totals.find(sid);
        if (it != totals.end() && it->second > 0.0) {
          zero_absent = false;
        }
      }
    }
  }
  check(stocks_match,
        "zero-rate cage per-host stocks match independent ColonicChain <= 1e-12");
  check(ledgers_match,
        "zero-rate cage per-host ledgers match independent ColonicChain <= 1e-12");
  check(zero_absent,
        "zero-rate cage keeps all initially absent strains strictly 0.0");
}

void test_host_permutation_invariance() {
  std::cout << "[2] Host-index permutation invariance (G3 extension)\n";
  // High coprophagy rate (48/day = 2/h) guarantees multiple events in 2 hours.
  const SimulationConfig cfg_a =
      make_col07_test_config(830610ULL, 48.0, 2.5e5, 7200.0);
  const std::vector<uint64_t> seeds_a = {830610ULL, 830611ULL, 830612ULL};

  // Permute host indices: slot 0 <- old 2 (S), slot 1 <- old 0 (C), slot 2 <- old 1 (R)
  SimulationConfig cfg_b = cfg_a;
  cfg_b.layer3.cohousing_initial_host_strains = {{1}, {0}, {2}};
  const std::vector<uint64_t> seeds_b = {830612ULL, 830610ULL, 830611ULL};

  MultiHostCageDriver cage_a;
  MultiHostCageDriver cage_b;
  cage_a.init(cfg_a, seeds_a);
  cage_b.init(cfg_b, seeds_b);

  for (int s = 0; s < 120; ++s) {
    cage_a.step(60.0);
    cage_b.step(60.0);
  }

  check(cage_a.cum_coprophagy_events() > 0,
        "permutation test fired active coprophagy events (> 0)");
  check(cage_a.cum_coprophagy_events() == cage_b.cum_coprophagy_events(),
        "permutation invariance: identical cumulative coprophagy event count");
  check(rel_close(cage_a.ledger().coprophagy_ingested_cells,
                  cage_b.ledger().coprophagy_ingested_cells, 1.0e-12) &&
            rel_close(cage_a.ledger().coprophagy_exported_cells,
                      cage_b.ledger().coprophagy_exported_cells, 1.0e-12),
        "permutation invariance: identical ingested & exported cell totals <= 1e-12");
  check(rel_close(cage_a.cage_stocks(), cage_b.cage_stocks(), 1.0e-12),
        "permutation invariance: identical aggregate cage stocks <= 1e-12");

  const auto totals_a = cage_a.cage_strain_totals();
  const auto totals_b = cage_b.cage_strain_totals();
  bool strains_match = true;
  for (Int sid = 0; sid < 3; ++sid) {
    const Real va = totals_a.contains(sid) ? totals_a.at(sid) : 0.0;
    const Real vb = totals_b.contains(sid) ? totals_b.at(sid) : 0.0;
    if (!rel_close(va, vb, 1.0e-12)) strains_match = false;
  }
  check(strains_match,
        "permutation invariance: aggregate cage strain totals invariant <= 1e-12");

  // Map logical hosts: A[0]->B[1], A[1]->B[2], A[2]->B[0]
  const size_t perm_map[3] = {1, 2, 0};
  bool per_host_match = true;
  for (size_t h = 0; h < 3; ++h) {
    if (!rel_close(cage_a.host(h).stocks(), cage_b.host(perm_map[h]).stocks(),
                   1.0e-12)) {
      per_host_match = false;
    }
  }
  check(per_host_match,
        "permutation invariance: per-logical-host stocks match across permutation <= 1e-12");
}

void test_mass_conservation_and_non_negativity_under_stress() {
  std::cout << "[3] Mass conservation & non-negativity (coprophagy + colicin + purge)\n";
  // High bolus (5e7) deliberately exercises donor stool-pool capping,
  // paired with active colicin killing and coordinated_mucosal_flush purge.
  const SimulationConfig cfg =
      make_col07_test_config(830620ULL, 72.0, 5.0e7, 10800.0, /*with_purge=*/true);

  MultiHostCageDriver cage;
  cage.init(cfg);

  Real max_rel_err = 0.0;
  Real max_transfer_imbalance = 0.0;
  bool any_negative = false;

  for (int s = 0; s < 180; ++s) {
    cage.step(60.0);
    max_rel_err = std::max(max_rel_err, cage.cage_ledger_rel_err());
    const Real ref = std::max<Real>(1.0, cage.ledger().coprophagy_ingested_cells);
    max_transfer_imbalance =
        std::max(max_transfer_imbalance, cage.ledger().transfer_imbalance() / ref);
    verify_all_populations_non_negative(cage, any_negative);
  }

  Real total_tox_deaths = 0.0;
  for (size_t h = 0; h < cage.n_hosts(); ++h) {
    total_tox_deaths += cage.host(h).ledger().mucosal_toxin_deaths +
                        cage.host(h).ledger().luminal_toxin_deaths;
  }

  check(cage.termination_cause() == TerminationCause::IncompleteUnknown,
        "stress run completed 180 steps without ClosureViolation");
  check(max_rel_err <= 1.0e-12,
        "cage-wide mass conservation residual <= 1e-12 at every step (max=" +
            std::to_string(max_rel_err) + ")");
  check(max_transfer_imbalance <= 1.0e-12,
        "sum(coprophagy_ingested) == sum(coprophagy_exported) <= 1e-12");
  check(!any_negative,
        "zero negative mucosal, luminal, or available stool strain counts");
  check(cage.ledger().coprophagy_ingested_cells > 0.0 &&
            cage.ledger().purged > 0.0,
        "both active coprophagy transfers and purge events occurred");
  check(total_tox_deaths > 0.0,
        "colicin toxin-kill deaths occurred after cross-host strain transfer");
}

void test_positive_transfer_colonization_mechanics() {
  std::cout << "[4] Positive transfer mechanics (rate > 0 vs rate == 0)\n";
  const SimulationConfig cfg_pos =
      make_col07_test_config(830630ULL, 96.0, 5.0e5, 7200.0);
  const SimulationConfig cfg_zero =
      make_col07_test_config(830630ULL, 0.0, 5.0e5, 7200.0);

  MultiHostCageDriver cage_pos;
  MultiHostCageDriver cage_zero;
  cage_pos.init(cfg_pos);
  cage_zero.init(cfg_zero);

  // At t = 0: Mouse 0 has only C (0), Mouse 1 only R (2), Mouse 2 only S (1).
  const std::vector<Int> home = {0, 2, 1};
  bool init_pure = true;
  for (size_t h = 0; h < 3; ++h) {
    const auto t0 = cage_pos.host_strain_totals(h);
    if (t0.size() != 1 || !t0.contains(home[h]) || t0.at(home[h]) <= 0.0) {
      init_pure = false;
    }
  }
  check(init_pure, "at t=0 each mouse carries exclusively its assigned initial strain");

  for (int s = 0; s < 120; ++s) {
    cage_pos.step(60.0);
    cage_zero.step(60.0);
  }

  int colonized_absent_pairs = 0;
  int leaked_zero_pairs = 0;
  for (size_t h = 0; h < 3; ++h) {
    const auto tp = cage_pos.host_strain_totals(h);
    const auto tz = cage_zero.host_strain_totals(h);
    for (Int sid = 0; sid < 3; ++sid) {
      if (sid == home[h]) continue;
      if (tp.contains(sid) && tp.at(sid) > 0.0) ++colonized_absent_pairs;
      if (tz.contains(sid) && tz.at(sid) > 0.0) ++leaked_zero_pairs;
    }
  }

  check(colonized_absent_pairs >= 3,
        "rate > 0: initially absent cage-mate strains colonize recipient hosts (" +
            std::to_string(colonized_absent_pairs) + "/6 pairs)");
  check(leaked_zero_pairs == 0,
        "rate == 0: initially absent cage-mate strains remain strictly 0.0 across all hosts");
}

void test_telemetry_and_strict_parser(const std::filesystem::path& tmp) {
  std::cout << "[5] Telemetry outputs & strict InputParser::parse() validation\n";
  const auto ts_path = tmp / "col07_timeseries.csv";
  const auto st_path = tmp / "col07_strain_timeseries.csv";
  const auto pv_path = tmp / "col07_provenance.json";
  const auto json_path = tmp / "col07_valid.json";

  {
    std::ofstream out(json_path);
    out << "{\n"
        << "  \"seed\": 830640,\n"
        << "  \"bio_dt\": 60.0,\n"
        << "  \"total_time\": 3600.0,\n"
        << "  \"closure.enforce_reaction_clip\": true,\n"
        << "  \"layer3\": {\n"
        << "    \"enabled\": true,\n"
        << "    \"host_preset\": \"murine_strep_spf\",\n"
        << "    \"ecology_v2_enabled\": true,\n"
        << "    \"colicin_enabled\": true,\n"
        << "    \"n_patches_per_region\": 32,\n"
        << "    \"lumen_seed_cells\": 1e8,\n"
        << "    \"summary_interval_steps\": 30,\n"
        << "    \"stool_window_s\": 3600.0,\n"
        << "    \"t_unit_patch_mol_m3\": 2.5e-8,\n"
        << "    \"t_unit_recalibration_status\": \"CALIBRATED_POST_WAVE_F1\",\n"
        << "    \"prophage_inducible_hazard_per_s\": 0.0,\n"
        << "    \"prophage_recalibration_status\": \"CALIBRATED_POST_WAVE_F0\",\n"
        << "    \"cohousing_n_hosts\": 3,\n"
        << "    \"cohousing_initial_host_strains\": [[0], [2], [1]],\n"
        << "    \"coprophagy_transfer_rate_per_day\": 48.0,\n"
        << "    \"coprophagy_bolus_cells\": 6e6,\n"
        << "    \"timeseries_file\": \"" << ts_path.string() << "\",\n"
        << "    \"strain_timeseries_file\": \"" << st_path.string() << "\",\n"
        << "    \"provenance_file\": \"" << pv_path.string() << "\"\n"
        << "  },\n"
        << "  \"initial_strains\": [\n"
        << "    {\"type\": 0, \"name\": \"ColE2_Producer_C\", \"phenotype\": \"C\", \"target_receptor\": \"BtuB\", \"is_immune\": true, \"toxin_affinity\": 0.0, \"sos_lysis_enabled\": true, \"guild_id\": 0, \"count\": 120},\n"
        << "    {\"type\": 1, \"name\": \"ColE2_Sensitive_S\", \"phenotype\": \"S\", \"target_receptor\": \"BtuB\", \"is_immune\": false, \"toxin_affinity\": 1.0, \"sos_lysis_enabled\": false, \"guild_id\": 0, \"count\": 120},\n"
        << "    {\"type\": 2, \"name\": \"ColE2_Resistant_R\", \"phenotype\": \"R\", \"target_receptor\": \"BtuB\", \"is_immune\": false, \"toxin_affinity\": 0.0, \"sos_lysis_enabled\": false, \"guild_id\": 0, \"count\": 120}\n"
        << "  ]\n"
        << "}\n";
  }

  const SimulationConfig parsed = InputParser::parse(json_path.string());
  check(parsed.layer3.cohousing_n_hosts == 3 &&
            parsed.layer3.cohousing_initial_host_strains.size() == 3 &&
            parsed.layer3.cohousing_initial_host_strains[0] == std::vector<Int>{0} &&
            parsed.layer3.cohousing_initial_host_strains[1] == std::vector<Int>{2} &&
            parsed.layer3.cohousing_initial_host_strains[2] == std::vector<Int>{1} &&
            rel_close(parsed.layer3.coprophagy_transfer_rate_per_day, 48.0) &&
            rel_close(parsed.layer3.coprophagy_bolus_cells, 6.0e6),
        "strict InputParser::parse() binds cohousing_n_hosts, initial_host_strains, and coprophagy params");

  MultiHostCageDriver cage;
  cage.init(parsed);
  const int cause = cage.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        "parsed COL-07 cage config runs cleanly to HorizonReached");

  const auto cage_ts_path =
      MultiHostCageDriver::derive_cage_timeseries_path(ts_path.string());
  check(std::filesystem::exists(ts_path) &&
            std::filesystem::exists(st_path) &&
            std::filesystem::exists(cage_ts_path) &&
            std::filesystem::exists(pv_path),
        "aggregate timeseries, strain_timeseries, cage_timeseries, and provenance exist");

  bool host_files_ok = true;
  for (size_t h = 0; h < 3; ++h) {
    const auto h_ts = MultiHostCageDriver::derive_host_file_path(ts_path.string(), h);
    const auto h_st = MultiHostCageDriver::derive_host_file_path(st_path.string(), h);
    if (!std::filesystem::exists(h_ts) || !std::filesystem::exists(h_st)) {
      host_files_ok = false;
    }
  }
  check(host_files_ok, "per-host timeseries_host_<h> and strain_timeseries_host_<h> files emitted");

  std::ifstream cts(cage_ts_path);
  std::string hdr;
  std::getline(cts, hdr);
  const auto cols = split_csv_line(hdr);
  check(cols.size() == 28 && cols.front() == "step" &&
            cols.back() == "cage_ledger_ok",
        "cage_timeseries.csv emits exact 28-column schema");

  std::ifstream sts(st_path);
  std::string shdr;
  std::getline(sts, shdr);
  const auto scols = split_csv_line(shdr);
  check(scols.size() == 16 && scols.front() == "step" &&
            scols.back() == "prophage_lytic_deaths",
        "aggregate strain_timeseries.csv emits exact 16-column PR-C2 schema");

  // Strict rejection of malformed cohousing configs
  auto assert_parse_rejects = [&](const std::string& fname,
                                  const std::string& l3_snippet,
                                  const std::string& label) {
    const auto p = tmp / fname;
    std::ofstream o(p);
    o << "{\"seed\": 1, \"bio_dt\": 60.0, \"total_time\": 60.0, "
      << "\"layer3\": {\"enabled\": true, " << l3_snippet << "}, "
      << "\"initial_strains\": [{\"type\": 0, \"count\": 10}]}\n";
    o.close();
    bool threw = false;
    try {
      const auto bad = InputParser::parse(p.string());
      MultiHostCageDriver d;
      d.init(bad);
    } catch (const ConfigError&) {
      threw = true;
    }
    check(threw, "strict rejection: " + label);
  };

  assert_parse_rejects("bad_nhosts.json", "\"cohousing_n_hosts\": 0",
                       "cohousing_n_hosts == 0 rejected");
  assert_parse_rejects(
      "bad_len.json",
      "\"cohousing_n_hosts\": 3, \"cohousing_initial_host_strains\": [[0], [0]]",
      "mismatched cohousing_initial_host_strains length rejected");
  assert_parse_rejects(
      "bad_idx.json",
      "\"cohousing_n_hosts\": 2, \"cohousing_initial_host_strains\": [[0], [5]]",
      "out-of-range strain index rejected");
  assert_parse_rejects(
      "bad_empty.json",
      "\"cohousing_n_hosts\": 2, \"cohousing_initial_host_strains\": [[0], []]",
      "empty inner host strain list rejected");

  // 6. Overlapping/aliased derived CSV destinations must fail closed BEFORE truncation
  {
    const auto collision_dir = tmp / "collision_check";
    std::filesystem::create_directories(collision_dir);
    auto col_cfg = make_col07_test_config(700200, 12.0, 2.0e6, 600.0);
    col_cfg.time.bio_dt = 60.0;
    col_cfg.layer3.summary_interval_steps = 5;
    col_cfg.layer3.timeseries_file =
        (collision_dir / "trial_timeseries.csv").string();
    // Collides with derived cage_timeseries path "trial_cage_timeseries.csv"
    col_cfg.layer3.strain_timeseries_file =
        (collision_dir / "trial_cage_timeseries.csv").string();
    col_cfg.layer3.provenance_file.clear();
    col_cfg.layer3.checkpoint_file.clear();

    {
      std::ofstream sentinel(col_cfg.layer3.strain_timeseries_file);
      sentinel << "SENTINEL_UNMODIFIED\n";
    }
    bool threw_collision = false;
    try {
      MultiHostCageDriver col_driver;
      col_driver.init(col_cfg);
      col_driver.run();
    } catch (const IOError&) {
      threw_collision = true;
    }
    check(threw_collision,
          "overlapping strain_timeseries and derived cage_timeseries throws IOError");
    std::ifstream check_in(col_cfg.layer3.strain_timeseries_file);
    std::string line;
    std::getline(check_in, line);
    check(line == "SENTINEL_UNMODIFIED",
          "fail-closed collision check preserves existing output file unmodified");
  }

  // 7. Off-cadence horizon (bio_dt=50s, stride=60, total_time=3600s -> 72 steps)
  // emits completed final horizon snapshot once without duplicating on-cadence runs
  {
    const auto cad_dir = tmp / "off_cadence";
    std::filesystem::create_directories(cad_dir);
    auto cad_cfg = make_col07_test_config(700300, 12.0, 2.0e6, 3600.0);
    cad_cfg.time.bio_dt = 50.0;
    cad_cfg.layer3.ecological_macro_dt_s = 300.0;
    cad_cfg.layer3.summary_interval_steps = 60;
    cad_cfg.layer3.timeseries_file = (cad_dir / "timeseries.csv").string();
    cad_cfg.layer3.strain_timeseries_file.clear();
    cad_cfg.layer3.provenance_file.clear();
    cad_cfg.layer3.checkpoint_file.clear();

    MultiHostCageDriver cad_driver;
    cad_driver.init(cad_cfg);
    const int rc_cad = cad_driver.run();
    check(rc_cad == 0, "off-cadence horizon run reaches HorizonReached");

    std::ifstream cage_in((cad_dir / "cage_timeseries.csv").string());
    std::vector<std::string> cage_lines;
    std::string row;
    while (std::getline(cage_in, row)) {
      if (!row.empty()) cage_lines.push_back(row);
    }
    // Header + 3 rows at step 60 + 3 rows at final step 72 = 7 lines
    check(cage_lines.size() == 7,
          "off-cadence horizon emits final step 72 snapshot once per host");
    check(!cage_lines.empty() && cage_lines.back().rfind("72,3600,", 0) == 0,
          "final cage_timeseries row matches completed step 72 (3600s)");
  }
}

}  // namespace

int main() {
  std::cout << "=== Layer-3 Multi-Host Co-Housing Cage Unit Tests ===\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_cohousing_test_"));
  test_zero_rate_exact_equivalence();
  test_host_permutation_invariance();
  test_mass_conservation_and_non_negativity_under_stress();
  test_positive_transfer_colonization_mechanics();
  test_telemetry_and_strict_parser(tmp);
  std::filesystem::remove_all(tmp);

  if (g_failures > 0) {
    std::cerr << g_failures << " Layer-3 cohousing test(s) FAILED.\n";
    return 1;
  }
  std::cout << "All Layer-3 cohousing cage unit tests passed.\n";
  return 0;
}
