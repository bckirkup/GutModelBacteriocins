/* -----------------------------------------------------------------------
   GutIBM – Cycle 8 Wave F3 End-to-End Layer-3 Integration Smoke Test:
     - Executes a Wave F3-shaped Layer-3 Track C mechanistic configuration
       at bio_dt = 60.0 s (<= 60.0 s campaign rule) with calibrated post-Wave
       F1 / post-Wave F0 metadata tags.
     - Verifies format_version = 4 /stool/ HDF5 checkpoint output, 42-column
       timeseries.csv, 16-column strain_timeseries.csv, and exact mass/cell
       ledger closure (ledger_rel_err <= 1e-12 & stool_ledger_consistent).
     - Executes a matched 3-parameter demographic-null baseline arm
       (colicin_enabled = false, guild_partition_alpha = 0.0, neutral OU
       demography) on the identical host preset & seed and verifies zero
       toxin-kill deaths, v4 /stool/ HDF5 output, and ledger_rel_err <= 1e-12.
     - Properly #ifdef GUTIBM_HDF5 guarded so Serial build (MPI/HDF5 off)
       stays green.
   ----------------------------------------------------------------------- */

#include <iostream>

#ifdef GUTIBM_HDF5

#include "chain.h"
#include "cohousing_cage.h"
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
#include <fstream>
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

std::vector<std::string> split_csv_header(const std::string& line) {
  std::vector<std::string> out;
  std::string cur;
  for (char ch : line) {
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

SimulationConfig::InitialStrain make_wave_f3_strain(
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

SimulationConfig make_wave_f3_smoke_config(uint64_t seed, bool demographic_null) {
  SimulationConfig cfg;
  cfg.seed = seed;
  cfg.time.bio_dt = 60.0;       // Wave F3 hard contract: bio_dt <= 60.0 s
  cfg.time.total_time = 7200.0; // 2 hours (120 steps, 2 exact 1-h stool windows)
  cfg.layer3.enabled = true;
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.layer3.ecology_v2_enabled = true;
  cfg.layer3.colicin_enabled = !demographic_null;
  cfg.layer3.eco_env_stoch_enabled = true;
  cfg.layer3.guild_partition_alpha = demographic_null ? 0.0 : 0.65;
  cfg.layer3.eco_immigration_enabled = true;
  cfg.layer3.eco_immigration_rate_per_day = 0.25;
  cfg.layer3.eco_mutation_enabled = !demographic_null;
  cfg.layer3.eco_mutation_rate_per_day = demographic_null ? 0.0 : 0.25;
  cfg.layer3.n_patches_per_region = 32;
  cfg.layer3.lumen_seed_cells = 1.0e8;
  cfg.layer3.summary_interval_steps = 30;
  cfg.layer3.stool_window_s = 3600.0;
  // Test-local explicit fixture values (not hardcoded production calibration defaults)
  cfg.layer3.t_unit_patch_mol_m3 = 2.5e-8;
  cfg.layer3.t_unit_recalibration_status = "CALIBRATED_POST_WAVE_F1";
  cfg.layer3.prophage_inducible_hazard_per_s = 0.0;
  cfg.layer3.prophage_recalibration_status = "CALIBRATED_POST_WAVE_F0";

  cfg.initial_strains = {
      make_wave_f3_strain(0, "F3_Producer_C", "C", "BtuB", true, 0.0,
                          !demographic_null, false, 0, 80),
      make_wave_f3_strain(1, "F3_Sensitive_S", "S", "BtuB", false,
                          demographic_null ? 0.0 : 1.0, false, false, 0, 80),
      make_wave_f3_strain(2, "F3_Resistant_R", "R", "BtuB", false, 0.0,
                          false, false, 1, 80),
  };
  return cfg;
}

void verify_v4_stool_hdf5(const std::filesystem::path& h5_path,
                          const std::string& tag) {
  h5::FileGuard fg{H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
  check(fg.f >= 0, tag + ": opened v4 HDF5 checkpoint");
  check(h5::read_scalar_i64(fg.f, "/format_version") == 4,
        tag + ": /format_version == 4");
  check(H5Lexists(fg.f, "/stool/n_lineages", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/lineage_ids", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/lineage_strain_ids", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/window_counts", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/cum_counts", H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/stool/total_stool_exports", H5P_DEFAULT) > 0,
        tag + ": /stool/ v4 datasets present");
  check(H5Lexists(fg.f, "/metadata/t_unit_recalibration_status", H5P_DEFAULT) >
                0 &&
            H5Lexists(fg.f, "/metadata/prophage_recalibration_status",
                      H5P_DEFAULT) > 0 &&
            H5Lexists(fg.f, "/metadata/bio_dt_s", H5P_DEFAULT) > 0,
        tag + ": /metadata/ provenance datasets present");
}

void run_wave_f3_smoke_arm(const std::filesystem::path& tmp,
                           bool demographic_null, const std::string& tag) {
  const auto ts_path = tmp / (tag + "_timeseries.csv");
  const auto st_path = tmp / (tag + "_strain_timeseries.csv");
  const auto ck_path = tmp / (tag + "_checkpoint_v4.h5");

  SimulationConfig cfg = make_wave_f3_smoke_config(830100ULL, demographic_null);
  cfg.layer3.timeseries_file = ts_path.string();
  cfg.layer3.strain_timeseries_file = st_path.string();

  ColonicChain chain;
  chain.init(cfg);
  const int cause = chain.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        tag + ": reached 2h horizon cleanly at bio_dt=60s");
  check(chain.ledger_rel_err() <= 1.0e-12,
        tag + ": ledger_rel_err <= 1e-12");
  check(chain.stool_ledger_consistent(),
        tag + ": stool cumulative exports match ledger within 1e-12");
  check(chain.stool().window_total() > 0.0 &&
            chain.ledger().stool_exports > chain.stool().window_total(),
        tag + ": 1h stool window rolled over cleanly across 2h run");

  if (demographic_null) {
    const double tox_deaths =
        chain.ledger().mucosal_toxin_deaths + chain.ledger().luminal_toxin_deaths;
    check(tox_deaths == 0.0,
          tag + ": demographic-null arm records zero toxin-kill deaths");
  }

  chain.write_checkpoint(ck_path);
  verify_v4_stool_hdf5(ck_path, tag);

  // Verify 42-column timeseries.csv and 16-column strain_timeseries.csv headers
  std::ifstream ts_in(ts_path);
  std::string ts_hdr;
  std::getline(ts_in, ts_hdr);
  const auto ts_cols = split_csv_header(ts_hdr);
  check(ts_cols.size() == 42 && ts_cols.front() == "step" &&
            ts_cols.back() == "effective_exit_scale",
        tag + ": timeseries.csv emits exact 42-column PR-C2 schema");

  std::ifstream st_in(st_path);
  std::string st_hdr;
  std::getline(st_in, st_hdr);
  const auto st_cols = split_csv_header(st_hdr);
  check(st_cols.size() == 16 && st_cols.front() == "step" &&
            st_cols.back() == "prophage_lytic_deaths",
        tag + ": strain_timeseries.csv emits exact 16-column PR-C2 schema");
}

void verify_strict_json_arm_parse(const std::filesystem::path& tmp) {
  const std::filesystem::path json_path = tmp / "wave_f3_generated_arm.json";
  const std::filesystem::path ck_path = tmp / "parsed_arm_v4.h5";
  const std::filesystem::path ts_path = tmp / "parsed_arm_ts.csv";
  const std::filesystem::path st_path = tmp / "parsed_arm_strain_ts.csv";
  const std::filesystem::path pv_path = tmp / "parsed_arm_prov.json";

  std::ofstream out(json_path);
  out << "{\n"
      << "  \"seed\": 830101,\n"
      << "  \"bio_dt\": 60.0,\n"
      << "  \"total_time\": 7200.0,\n"
      << "  \"closure.enforce_reaction_clip\": true,\n"
      << "  \"layer3\": {\n"
      << "    \"enabled\": true,\n"
      << "    \"host_preset\": \"human_mri_v2\",\n"
      << "    \"interfaces_v2_mode\": true,\n"
      << "    \"coupling_mode\": \"sparse_microcolony_occupancy\",\n"
      << "    \"mucosal_ph_mode\": \"juxtamucosal_hco3_buffered\",\n"
      << "    \"use_patch_table_v2\": true,\n"
      << "    \"patch_table_v2_path\": \"data/patch_table_v2_schema_v2.json\",\n"
      << "    \"allow_reference_patch_table_v2\": true,\n"
      << "    \"allow_deprecated_mucus_accessibility\": false,\n"
      << "    \"n_patches_per_region\": 400,\n"
      << "    \"lumen_seed_cells\": 1e8,\n"
      << "    \"ecological_macro_dt_s\": 3600.0,\n"
      << "    \"stool_window_s\": 3600.0,\n"
      << "    \"summary_interval_steps\": 60,\n"
      << "    \"checkpoint_final\": true,\n"
      << "    \"checkpoint_file\": \"" << ck_path.string() << "\",\n"
      << "    \"timeseries_file\": \"" << ts_path.string() << "\",\n"
      << "    \"strain_timeseries_file\": \"" << st_path.string() << "\",\n"
      << "    \"provenance_file\": \"" << pv_path.string() << "\",\n"
      << "    \"cecum_patch_supply_scale\": 1.05,\n"
      << "    \"transverse_patch_supply_scale\": 1.05,\n"
      << "    \"descending_patch_supply_scale\": 1.05,\n"
      << "    \"eco_patch_shed_base_per_h\": 0.042,\n"
      << "    \"ecology_v2_enabled\": true,\n"
      << "    \"per_benchmark_cost_override_prohibited\": true,\n"
      << "    \"colicin_enabled\": true,\n"
      << "    \"eco_env_stoch_enabled\": true,\n"
      << "    \"eco_env_tau_days\": 2.5,\n"
      << "    \"eco_env_sigma_shared\": 0.14,\n"
      << "    \"eco_env_sigma_guild\": 0.40,\n"
      << "    \"guild_partition_alpha\": 0.80,\n"
      << "    \"eco_host_load_log_sigma\": 0.90,\n"
      << "    \"eco_neutral_immigrant_regions\": false,\n"
      << "    \"eco_immigration_enabled\": true,\n"
      << "    \"eco_immigration_rate_per_day\": 0.026,\n"
      << "    \"eco_immigration_bolus_cells\": 1e5,\n"
      << "    \"eco_immigrant_fitness_mean\": -0.105,\n"
      << "    \"eco_immigrant_fitness_sd\": 0.060,\n"
      << "    \"eco_mutation_enabled\": true,\n"
      << "    \"eco_mutation_rate_per_day\": 0.011,\n"
      << "    \"eco_mutant_fitness_mean\": -0.045,\n"
      << "    \"eco_mutant_fitness_sd\": 0.042,\n"
      << "    \"plasmid_carriage_cost\": 0.006,\n"
      << "    \"resistance_cost\": 0.003,\n"
      << "    \"sos_basal_vivo_scale\": 0.15,\n"
      << "    \"sos_lysis_prob_div\": 0.01,\n"
      << "    \"spatial_hetero_overlap\": 0.33,\n"
      << "    \"toxin_protease_decay_s\": 2.5e-4,\n"
      << "    \"t_unit_patch_mol_m3\": 2.5e-8,\n"
      << "    \"t_unit_recalibration_status\": \"CALIBRATED_POST_WAVE_F1\",\n"
      << "    \"prophage_inducible_hazard_per_s\": 0.0,\n"
      << "    \"prophage_recalibration_status\": \"CALIBRATED_POST_WAVE_F0\",\n"
      << "    \"purge\": {\n"
      << "      \"enabled\": true,\n"
      << "      \"protocol\": \"coordinated_mucosal_flush\",\n"
      << "      \"trigger_time_h\": 1.0,\n"
      << "      \"duration_h\": 1.0,\n"
      << "      \"lumen_wash_mult\": 10.0,\n"
      << "      \"mucosa_shear_mult\": 6.0,\n"
      << "      \"f_ecoli_post_purge\": -1.0\n"
      << "    }\n"
      << "  },\n"
      << "  \"initial_strains\": [\n"
      << "    {\"type\": 0, \"name\": \"Resident_Guild0_ColE2\", \"phenotype\": \"C\", \"target_receptor\": \"BtuB\", \"is_immune\": true, \"toxin_affinity\": 0.0, \"sos_lysis_enabled\": true, \"is_lysogen\": false, \"guild_id\": 0, \"count\": 120, \"phylogroup\": \"B2\"},\n"
      << "    {\"type\": 1, \"name\": \"Resident_Guild1_Sens\", \"phenotype\": \"S\", \"target_receptor\": \"BtuB\", \"is_immune\": false, \"toxin_affinity\": 1.0, \"sos_lysis_enabled\": false, \"is_lysogen\": false, \"guild_id\": 1, \"count\": 120, \"phylogroup\": \"A\"}\n"
      << "  ]\n"
      << "}\n";
  out.close();

  const SimulationConfig parsed = InputParser::parse(json_path.string());
  check(parsed.layer3.enabled && parsed.layer3.ecology_v2_enabled &&
            parsed.layer3.per_benchmark_cost_override_prohibited &&
            parsed.closure.enforce_reaction_clip,
        "strict_json_parse: Wave F3 flat-key JSON parses cleanly under strict C++ parser");
  check(std::fabs(parsed.time.bio_dt - 60.0) < 1.0e-12 &&
            std::fabs(parsed.time.total_time - 7200.0) < 1.0e-12,
        "strict_json_parse: flat bio_dt=60s and total_time=7200s bound cleanly");
  check(std::fabs(parsed.layer3.cecum.patch_supply_scale - 1.05) < 1.0e-12 &&
            std::fabs(parsed.layer3.eco_patch_shed_base_per_h - 0.042) < 1.0e-12,
        "strict_json_parse: F3c patch_supply_scale & eco_patch_shed_base_per_h bound cleanly");
  check(parsed.layer3.purge.enabled && parsed.initial_strains.size() == 2,
        "strict_json_parse: nested layer3.purge and initial_strains bound cleanly");
}


void run_wave_f3_col07_cohousing_smoke(const std::filesystem::path& tmp,
                                       bool demographic_null,
                                       const std::string& tag) {
  const auto json_path = tmp / (tag + "_config.json");
  const auto ck_path = tmp / (tag + "_final_v4.h5");
  const auto ts_path = tmp / (tag + "_timeseries.csv");
  const auto st_path = tmp / (tag + "_strain_timeseries.csv");
  const auto pv_path = tmp / (tag + "_provenance.json");

  std::ofstream out(json_path);
  out << "{\n"
      << "  \"seed\": 830600,\n"
      << "  \"bio_dt\": 60.0,\n"
      << "  \"total_time\": 7200.0,\n"
      << "  \"closure.enforce_reaction_clip\": true,\n"
      << "  \"layer3\": {\n"
      << "    \"enabled\": true,\n"
      << "    \"host_preset\": \"murine_strep_spf\",\n"
      << "    \"interfaces_v2_mode\": true,\n"
      << "    \"coupling_mode\": \"sparse_microcolony_occupancy\",\n"
      << "    \"mucosal_ph_mode\": \"juxtamucosal_hco3_buffered\",\n"
      << "    \"n_patches_per_region\": 32,\n"
      << "    \"lumen_seed_cells\": 1e8,\n"
      << "    \"ecological_macro_dt_s\": 3600.0,\n"
      << "    \"stool_window_s\": 3600.0,\n"
      << "    \"summary_interval_steps\": 30,\n"
      << "    \"checkpoint_final\": true,\n"
      << "    \"checkpoint_file\": \"" << ck_path.string() << "\",\n"
      << "    \"timeseries_file\": \"" << ts_path.string() << "\",\n"
      << "    \"strain_timeseries_file\": \"" << st_path.string() << "\",\n"
      << "    \"provenance_file\": \"" << pv_path.string() << "\",\n"
      << "    \"ecology_v2_enabled\": true,\n"
      << "    \"per_benchmark_cost_override_prohibited\": true,\n"
      << "    \"colicin_enabled\": " << (demographic_null ? "false" : "true") << ",\n"
      << "    \"eco_env_stoch_enabled\": true,\n"
      << "    \"guild_partition_alpha\": " << (demographic_null ? "0.0" : "0.80") << ",\n"
      << "    \"eco_env_sigma_guild\": " << (demographic_null ? "0.0" : "0.40") << ",\n"
      << "    \"eco_immigration_enabled\": false,\n"
      << "    \"eco_mutation_enabled\": false,\n"
      << "    \"t_unit_patch_mol_m3\": 2.5e-8,\n"
      << "    \"t_unit_recalibration_status\": \"CALIBRATED_POST_WAVE_F1\",\n"
      << "    \"prophage_inducible_hazard_per_s\": 0.0,\n"
      << "    \"prophage_recalibration_status\": \"CALIBRATED_POST_WAVE_F0\",\n"
      << "    \"cohousing_n_hosts\": 3,\n"
      << "    \"cohousing_initial_host_strains\": [[0], [2], [1]],\n"
      << "    \"coprophagy_transfer_rate_per_day\": 0.2,\n"
      << "    \"coprophagy_bolus_cells\": 6e6\n"
      << "  },\n"
      << "  \"initial_strains\": [\n"
      << "    {\"type\": 0, \"name\": \"ColE2_Producer_C\", \"phenotype\": \"" << (demographic_null ? "S" : "C") << "\", \"target_receptor\": \"BtuB\", \"is_immune\": " << (demographic_null ? "false" : "true") << ", \"toxin_affinity\": " << (demographic_null ? "1.0" : "0.0") << ", \"sos_lysis_enabled\": " << (demographic_null ? "false" : "true") << ", \"is_lysogen\": false, \"guild_id\": 0, \"count\": 120, \"phylogroup\": \"A\"},\n"
      << "    {\"type\": 1, \"name\": \"ColE2_Sensitive_S\", \"phenotype\": \"S\", \"target_receptor\": \"BtuB\", \"is_immune\": false, \"toxin_affinity\": 1.0, \"sos_lysis_enabled\": false, \"is_lysogen\": false, \"guild_id\": 0, \"count\": 120, \"phylogroup\": \"A\"},\n"
      << "    {\"type\": 2, \"name\": \"ColE2_Resistant_R\", \"phenotype\": \"R\", \"target_receptor\": \"BtuB\", \"is_immune\": false, \"toxin_affinity\": 0.0, \"sos_lysis_enabled\": false, \"is_lysogen\": false, \"guild_id\": 0, \"count\": 120, \"phylogroup\": \"A\"}\n"
      << "  ]\n"
      << "}\n";
  out.close();

  const SimulationConfig parsed = InputParser::parse(json_path.string());
  check(parsed.layer3.cohousing_n_hosts == 3 &&
            parsed.layer3.cohousing_initial_host_strains.size() == 3 &&
            std::fabs(parsed.layer3.coprophagy_transfer_rate_per_day - 0.2) < 1.0e-12 &&
            std::fabs(parsed.layer3.coprophagy_bolus_cells - 6.0e6) < 1.0e-6,
        tag + ": coupled COL-07 JSON parses cleanly under strict InputParser");

  MultiHostCageDriver cage;
  cage.init(parsed);
  const int cause = cage.run();
  check(cause == static_cast<int>(to_underlying(TerminationCause::HorizonReached)),
        tag + ": coupled COL-07 3-mouse cage reached horizon cleanly at bio_dt=60s");
  check(cage.cage_ledger_rel_err() <= 1.0e-12,
        tag + ": coupled COL-07 cage_ledger_rel_err <= 1e-12");

  if (demographic_null) {
    double tox_deaths = 0.0;
    for (size_t h = 0; h < cage.n_hosts(); ++h) {
      tox_deaths += cage.host(h).ledger().mucosal_toxin_deaths +
                    cage.host(h).ledger().luminal_toxin_deaths;
    }
    check(tox_deaths == 0.0,
          tag + ": coupled COL-07 demographic-null cage records zero toxin deaths");
  }

  verify_v4_stool_hdf5(ck_path, tag);
  const auto cage_ts_path =
      MultiHostCageDriver::derive_cage_timeseries_path(ts_path.string());
  check(std::filesystem::exists(cage_ts_path),
        tag + ": cage_timeseries.csv emitted alongside aggregate & host CSVs");
}

}  // namespace

int main() {
  std::cout << "=== Cycle 8 Wave F3 Layer-3 E2E Integration Smoke Test ===\n";
  const std::filesystem::path tmp(secure_temp_dir("gutibm_wave_f3_smoke_"));
  verify_strict_json_arm_parse(tmp);
  run_wave_f3_smoke_arm(tmp, false, "wave_f3_mechanistic");
  run_wave_f3_smoke_arm(tmp, true, "wave_f3_demographic_null");
  run_wave_f3_col07_cohousing_smoke(tmp, false, "wave_f3_col07_cage_mech");
  run_wave_f3_col07_cohousing_smoke(tmp, true, "wave_f3_col07_cage_null");
  std::filesystem::remove_all(tmp);

  if (g_failures > 0) {
    std::cerr << g_failures << " Wave F3 E2E smoke check(s) FAILED.\n";
    return 1;
  }
  std::cout << "All Cycle 8 Wave F3 E2E smoke tests passed.\n";
  return 0;
}

#else

int main() {
  std::cout << "Wave F3 E2E HDF5 smoke test skipped (GUTIBM_HDF5 not enabled).\n";
  return 0;
}

#endif
