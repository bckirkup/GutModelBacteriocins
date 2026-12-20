/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A5):
   Unit tests for the harmonized Layer-2 -> Layer-3 interface contract
   (Tracks B & C):
     1. Layer3AreaScalingAndOuterDeposit
     2. Layer3DecoupledMucusNoKink
     3. Layer3LumenBoundaryAndOuterBarrier
     4. Layer3ConfigParsingAndValidation
   ----------------------------------------------------------------------- */

#include "chain.h"
#include "error.h"
#include "input_parser.h"
#include "layer3_config.h"
#include "path_utils.h"
#include "segment.h"
#include "types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <numeric>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

using gutibm::ColonicChain;
using gutibm::ConfigError;
using gutibm::DepositStratum;
using gutibm::InputParser;
using gutibm::Int;
using gutibm::Layer2Config;
using gutibm::Layer3Config;
using gutibm::LumenBoundaryState;
using gutibm::MucusSegment;
using gutibm::Real;
using gutibm::RegionMicroEcologyExport;
using gutibm::SimulationConfig;
using gutibm::TerminationCause;
using gutibm::apply_layer3_host_preset;

namespace {

constexpr Real kBioDt = 60.0;

void check(bool cond, std::string_view msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << '\n';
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

SimulationConfig::InitialStrain make_strain(Int type_id,
                                            Int count,
                                            bool producer) {
  SimulationConfig::InitialStrain s;
  s.type = type_id;
  s.count = count;
  s.mu_max = 3.5e-4;
  if (producer) {
    s.plasmids.emplace_back("ColE2");
  }
  s.receptor_expression["BtuB"] = 1.0;
  return s;
}

SimulationConfig make_option_b_chain_config(Int n_patches_per_region,
                                            Real total_time_s) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.hdf5.enabled = false;
  cfg.enabled_fixes = {};
  cfg.seed = 20261218;
  cfg.time.bio_dt = kBioDt;
  cfg.time.total_time = total_time_s;

  cfg.initial_strains.clear();
  cfg.initial_strains.push_back(make_strain(0, 10, true));
  cfg.initial_strains.push_back(make_strain(1, 10, false));

  Layer2Config& l2 = cfg.layer2;
  l2.enabled = true;
  l2.n_patches = n_patches_per_region;
  l2.patch_lateral_m = 60.0e-6;
  l2.patch_depth_m = 150.0e-6;
  l2.mucus_thickness_m = 150.0e-6;
  l2.crypt = {0.20, 0.10, 5.6e-6, 1.0};
  l2.exposed_proximal = {0.50, 0.50, 2.8e-5, 1.0};
  l2.exposed_distal = {0.30, 0.50, 5.6e-5, 1.0};
  l2.initial_patch_fraction = 0.25;
  l2.initial_founder_cells = 10;
  l2.bloom_factor = 0.0;
  l2.invalid_patch_fraction_stop = 1.0;

  Layer3Config& l3 = cfg.layer3;
  l3.enabled = true;
  apply_layer3_host_preset(l3, "human_mri");
  l3.n_patches_per_region = n_patches_per_region;
  l3.use_patch_table_v2 = true;
  l3.allow_reference_patch_table_v2 = true;
  l3.use_dualzone_150um_stratum = true;
  l3.deposit_stratum = DepositStratum::Outer;
  l3.guild_id_by_strain = {0, 0};

  l3.cecum.inner_penetration = 0.01;
  l3.cecum.outer_retention = 0.40;
  l3.cecum.deposit_stratum = DepositStratum::Outer;

  l3.transverse.inner_penetration = 0.005;
  l3.transverse.outer_retention = 0.45;
  l3.transverse.deposit_stratum = DepositStratum::Outer;

  l3.descending.inner_penetration = 0.0;
  l3.descending.outer_retention = 0.50;
  l3.descending.deposit_stratum = DepositStratum::Outer;
  return cfg;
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

SimulationConfig parse_json_text(std::string_view json_text) {
  const std::filesystem::path path{
      gutibm::secure_temp_file("gutibm_pr_a5_cfg_")};
  TempFileGuard guard{path};
  {
    std::ofstream ofs(path, std::ios::trunc);
    ofs << json_text;
  }
  return InputParser::parse(path.string());
}

std::string read_text_file(const std::filesystem::path& path) {
  std::ifstream in(path);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// ── Test 1: Layer3AreaScalingAndOuterDeposit ────────────────────────────────

void test_layer3_area_scaling_and_outer_deposit() {
  std::cout << "[test] Layer3AreaScalingAndOuterDeposit\n";

  constexpr Int kPatches = 40;
  constexpr Real kHorizon72h = 72.0 * 3600.0;
  SimulationConfig cfg = make_option_b_chain_config(kPatches, kHorizon72h);

  const std::filesystem::path prov_path{
      gutibm::secure_temp_file("gutibm_pr_a5_prov_")};
  TempFileGuard prov_guard{prov_path};
  cfg.layer3.provenance_file = prov_path.string();

  ColonicChain chain;
  chain.init(cfg);
  const int rc = chain.run();
  check(rc == gutibm::to_underlying(TerminationCause::HorizonReached),
        "72 h Option B Layer-3 run must reach HorizonReached");
  check(chain.ledger_closed(),
        "72 h Option B Layer-3 chain ledger must stay closed");

  const std::vector<RegionMicroEcologyExport> exports =
      chain.export_region_micro_ecology();
  check(exports.size() == 3, "must export all 3 colonic regions");

  const std::array<std::string_view, 3> expected_names = {
      "cecum", "transverse", "descending"};
  const Real expected_area_mm2 =
      static_cast<Real>(kPatches) * (cfg.layer2.patch_lateral_m * 1.0e3) *
      (cfg.layer2.patch_lateral_m * 1.0e3);

  for (size_t i = 0; i < 3; ++i) {
    const RegionMicroEcologyExport& exp = exports[i];
    const RegionMicroEcologyExport single = chain.region_micro_ecology(i);
    check(exp.region_name == expected_names[i], "region name mismatch");
    check(single.region_name == exp.region_name,
          "region_micro_ecology(i) must match export_region_micro_ecology()[i]");
    check(exp.patch_table_version == "2.0.0",
          "patch_table_version must be 2.0.0");
    check(exp.max_negative_o2_excursions == 0,
          "max_negative_o2_excursions must be 0");
    check(std::abs(exp.segment_area_mm2 - expected_area_mm2) <= 1.0e-9,
          "segment_area_mm2 must match basal area n_patches * lateral^2");
    check(exp.guild_id_by_strain == std::vector<uint8_t>({0, 0}),
          "guild_id_by_strain must be preserved");
    check(exp.cells_by_strain.size() == 2,
          "cells_by_strain length must equal initial_strains.size()");

    const Real strain_sum = std::accumulate(
        exp.cells_by_strain.begin(), exp.cells_by_strain.end(), 0.0);
    const Real stratum_sum =
        exp.strata.inner_cells + exp.strata.outer_cells + exp.strata.pool_cells;
    const Real tol = 1.0e-6 * std::max<Real>(1.0, stratum_sum);
    check(std::abs(strain_sum - stratum_sum) <= tol,
          std::format("strain/stratum conservation violated in {}: {} vs {}",
                      exp.region_name, strain_sum, stratum_sum));

    check(std::isfinite(exp.shed_to_lumen_rate_per_s) &&
              exp.shed_to_lumen_rate_per_s >= 0.0,
          "shed_to_lumen_rate_per_s must be finite and non-negative");
    check(std::isfinite(exp.pool_reseed_rate_per_s) &&
              exp.pool_reseed_rate_per_s >= 0.0,
          "pool_reseed_rate_per_s must be finite and non-negative");
    check(std::isfinite(exp.colicin_kill_rate_per_s) &&
              exp.colicin_kill_rate_per_s >= 0.0,
          "colicin_kill_rate_per_s must be finite and non-negative");
    check(std::isfinite(exp.sos_lysis_rate_per_s) &&
              exp.sos_lysis_rate_per_s >= 0.0,
          "sos_lysis_rate_per_s must be finite and non-negative");

    const Real expected_outer_dens =
        exp.strata.outer_cells / exp.segment_area_mm2;
    check(std::abs(exp.strata.outer_density_per_mm2 - expected_outer_dens) <=
              1.0e-6 * std::max<Real>(1.0, expected_outer_dens),
          "outer_density_per_mm2 must equal outer_cells / segment_area_mm2");
  }

  // Healthy physiological check: area-scaled cecum biomass must NOT saturate at
  // the legacy 8.4 log10 volume-amplified overshoot (nor pin inner occupancy at 1.0).
  const RegionMicroEcologyExport& cecum = exports[0];
  const Real cecum_total = cecum.strata.inner_cells + cecum.strata.outer_cells +
                           cecum.strata.pool_cells;
  const Real cecum_area_mm2 = cfg.layer3.cecum.mucosal_area_m2 * 1.0e6;
  const Real cecum_extrap_cells =
      (cecum_total / cecum.segment_area_mm2) * cecum_area_mm2;
  const Real cecum_extrap_log10 =
      std::log10(std::max<Real>(1.0, cecum_extrap_cells));
  check(cecum_total > 0.0 && cecum_extrap_log10 < 8.4,
        std::format("cecum area-scaled mucosal biomass must stay <8.4 log10, got {:.3f}",
                    cecum_extrap_log10));
  check(cecum.strata.inner_occupancy_frac > 0.0 &&
            cecum.strata.inner_occupancy_frac < 0.95,
        std::format("cecum inner_occupancy_frac must be in (0, 0.95), got {:.3f}",
                    cecum.strata.inner_occupancy_frac));
  check(exports[2].strata.inner_cells == 0.0,
        "descending colon with inner_penetration=0.0 must remain inner-sterile");

  // Verify additive Option B fields in provenance JSON.
  const std::string prov = read_text_file(prov_path);
  check(contains_substring(prov, R"("use_patch_table_v2": true)"),
        "provenance must record use_patch_table_v2=true");
  check(contains_substring(prov, R"("inner_penetration": 0.01)"),
        "provenance must record regional inner_penetration");
  check(contains_substring(prov, R"("outer_retention": 0.4)"),
        "provenance must record regional outer_retention");
  check(contains_substring(prov, R"("deposit_stratum": "outer")"),
        "provenance must record deposit_stratum=outer");
  check(contains_substring(prov, R"("patch_table_version": "2.0.0")"),
        "provenance must record patch_table_version=2.0.0");

  std::cout << std::format(
      "  PASS (cecum_extrap_log10={:.3f}, inner_occ={:.3f}, outer_occ={:.3f}, "
      "desc_inner={:.3f})\n",
      cecum_extrap_log10, cecum.strata.inner_occupancy_frac,
      cecum.strata.outer_occupancy_frac, exports[2].strata.inner_cells);
}

// ── Test 2: Layer3DecoupledMucusNoKink ──────────────────────────────────────

void test_layer3_decoupled_mucus_no_kink() {
  std::cout << "[test] Layer3DecoupledMucusNoKink\n";

  // Verify per-region propagation of distinct (inner_penetration, outer_retention).
  SimulationConfig prop_cfg = make_option_b_chain_config(16, 3600.0);
  prop_cfg.layer3.cecum.inner_penetration = 0.80;
  prop_cfg.layer3.cecum.outer_retention = 0.30;
  prop_cfg.layer3.transverse.inner_penetration = 0.45;
  prop_cfg.layer3.transverse.outer_retention = 0.60;
  prop_cfg.layer3.descending.inner_penetration = 0.05;
  prop_cfg.layer3.descending.outer_retention = 0.85;

  ColonicChain prop_chain;
  prop_chain.init(prop_cfg);

  const std::array<Real, 3> exp_in = {0.80, 0.45, 0.05};
  const std::array<Real, 3> exp_out = {0.30, 0.60, 0.85};
  for (Int r = 0; r < 3; ++r) {
    const MucusSegment& seg = prop_chain.region(r).segment;
    const auto idx = static_cast<size_t>(r);
    check(seg.has_decoupled_mucus(),
          "segment must activate decoupled mucus mode");
    check(std::abs(seg.effective_inner_penetration() - exp_in[idx]) <= 1.0e-12,
          "regional inner_penetration must propagate cleanly to MucusSegment");
    check(std::abs(seg.effective_outer_retention() - exp_out[idx]) <= 1.0e-12,
          "regional outer_retention must propagate cleanly to MucusSegment");
  }

  // Sweep outer_retention uniformly across 0.50 to verify zero legacy 0.50 kink.
  const std::array<Real, 5> sweep_vals = {0.30, 0.40, 0.50, 0.60, 0.70};
  std::array<Real, 5> pool_exit_scales{};
  std::array<Real, 5> outer_cells_24h{};

  for (size_t k = 0; k < sweep_vals.size(); ++k) {
    SimulationConfig cfg = make_option_b_chain_config(16, 24.0 * 3600.0);
    cfg.layer3.uniform_profile = true;
    cfg.layer3.transverse.inner_penetration = 0.25;
    cfg.layer3.transverse.outer_retention = sweep_vals[k];
    cfg.layer2.initial_patch_fraction = 1.0;
    cfg.layer2.initial_founder_cells = 10;

    ColonicChain chain;
    chain.init(cfg);
    pool_exit_scales[k] = chain.region(0).segment.pool_exit_rate_scale();
    for (Int step = 0; step < 360; ++step) {
      chain.step(kBioDt);
    }
    check(chain.ledger_closed(), "sweep chain ledger must remain closed");
    const RegionMicroEcologyExport exp = chain.region_micro_ecology(0);
    outer_cells_24h[k] = exp.strata.outer_cells + exp.strata.pool_cells;
  }

  // Exact linearity of pool_exit_rate_scale across 0.50 (second diff == 0).
  const Real d2_exit_mid =
      (pool_exit_scales[3] - pool_exit_scales[2]) -
      (pool_exit_scales[2] - pool_exit_scales[1]);
  check(std::abs(d2_exit_mid) <= 1.0e-12,
        std::format("pool_exit_rate_scale has kink at 0.50: d2={:.3e}",
                    d2_exit_mid));

  // Smooth monotone outer+pool response across 0.50 (no abrupt kink).
  for (size_t k = 1; k < sweep_vals.size(); ++k) {
    check(outer_cells_24h[k] >= outer_cells_24h[k - 1] - 1.0e-6,
          "outer+pool retention response must be non-decreasing with outer_retention");
  }
  const Real slope_lo = outer_cells_24h[2] - outer_cells_24h[1];
  const Real slope_hi = outer_cells_24h[3] - outer_cells_24h[2];
  const Real max_slope = std::max(std::abs(slope_lo), std::abs(slope_hi));
  const Real kink_ratio =
      (max_slope > 1.0e-9) ? (std::abs(slope_hi - slope_lo) / max_slope) : 0.0;
  check(kink_ratio < 0.35,
        std::format("outer_retention sweep shows excessive kink across 0.50 "
                    "(slope_lo={:.3f}, slope_hi={:.3f}, ratio={:.3f})",
                    slope_lo, slope_hi, kink_ratio));

  std::cout << std::format(
      "  PASS (d2_exit={:.2e}, slope_lo={:.2f}, slope_hi={:.2f}, "
      "kink_ratio={:.3f})\n",
      d2_exit_mid, slope_lo, slope_hi, kink_ratio);
}

// ── Test 3: Layer3LumenBoundaryAndOuterBarrier ──────────────────────────────

void test_layer3_lumen_boundary_and_outer_barrier() {
  std::cout << "[test] Layer3LumenBoundaryAndOuterBarrier\n";

  SimulationConfig cfg = make_option_b_chain_config(20, 6.0 * 3600.0);
  // Start mucosa completely sterile so all mucosal biomass must enter via
  // luminal reattachment through DepositStratum::Outer.
  cfg.layer2.initial_patch_fraction = 0.0;
  cfg.layer2.initial_founder_cells = 10;
  cfg.layer2.initial_pool_cells = 0;

  cfg.layer3.reattach_p0 = 0.5;
  cfg.layer3.lumen_seed_cells = 1.0e5;
  cfg.layer3.ligand_b12_mol_m3 = 2.5e-8;
  cfg.layer3.ligand_iron_mol_m3 = 7.5e-5;

  for (auto* rc : {&cfg.layer3.cecum, &cfg.layer3.transverse,
                   &cfg.layer3.descending}) {
    rc->inner_penetration = 0.0;
    rc->outer_retention = 0.50;
    rc->deposit_stratum = DepositStratum::Outer;
    rc->mucosal_area_m2 = 1.0e-6;  // ensure non-zero reattachment probability
    rc->ligand_b12_mol_m3 = 2.5e-8;
    rc->ligand_iron_mol_m3 = 7.5e-5;
  }

  ColonicChain chain;
  chain.init(cfg);
  Real peak_arrival_rate = 0.0;
  for (Int step = 0; step < 360; ++step) {
    chain.step(kBioDt);
    for (size_t i = 0; i < 3; ++i) {
      peak_arrival_rate = std::max(
          peak_arrival_rate, chain.lumen_boundary_state(i).external_arrival_rate_per_s);
    }
  }
  check(chain.ledger_closed(),
        "outer-barrier chain ledger must close across luminal deposits");
  check(peak_arrival_rate > 0.0,
        "lumen_boundary_state must record positive external_arrival_rate_per_s during deposition");

  Real max_arrival_rate = peak_arrival_rate;
  for (size_t i = 0; i < 3; ++i) {
    const RegionMicroEcologyExport exp = chain.region_micro_ecology(i);
    check(exp.strata.inner_cells == 0.0,
          std::format("inner_penetration=0.0 must keep inner_cells==0 in {}, got {:.3e}",
                      exp.region_name, exp.strata.inner_cells));
    check(exp.strata.inner_occupancy_frac == 0.0,
          "inner_penetration=0.0 must keep inner_occupancy_frac==0");
    check(exp.strata.outer_cells > 0.0,
          std::format("DepositStratum::Outer must populate outer_cells>0 in {}",
                      exp.region_name));
    check(exp.strata.outer_to_inner_vol_ratio == 0.0,
          "outer_to_inner_vol_ratio must safely report 0.0 when inner_cells==0");

    const LumenBoundaryState lbs = chain.lumen_boundary_state(i);
    check(std::isfinite(lbs.carbon_conc_mol_m3) &&
              lbs.carbon_conc_mol_m3 >= 0.0,
          "lumen carbon_conc_mol_m3 must be finite and non-negative");
    check(std::abs(lbs.ligand_b12_mol_m3 - 2.5e-8) <= 1.0e-18,
          "lumen_boundary_state must expose configured B12 concentration");
    check(std::abs(lbs.ligand_iron_mol_m3 - 7.5e-5) <= 1.0e-15,
          "lumen_boundary_state must expose configured iron concentration");
    check(lbs.transit_dilution_per_s > 0.0,
          "transit_dilution_per_s must be positive");
    check(lbs.external_arrival_rate_per_s >= 0.0,
          "external_arrival_rate_per_s must be non-negative");
    max_arrival_rate = std::max(max_arrival_rate, lbs.external_arrival_rate_per_s);
    check(lbs.deposit_stratum == DepositStratum::Outer,
          "lumen_boundary_state deposit_stratum must be DepositStratum::Outer");
    check(lbs.arrival_strain_weights.size() == 2,
          "arrival_strain_weights must match strain count");
    const Real weight_sum = std::accumulate(
        lbs.arrival_strain_weights.begin(), lbs.arrival_strain_weights.end(), 0.0);
    check(std::abs(weight_sum - 1.0) <= 1.0e-9,
          "arrival_strain_weights must sum to 1.0");
  }

  expect_config_error(
      [&chain]() { (void)chain.region_micro_ecology(3); },
      "region_micro_ecology(3) must throw ConfigError");
  expect_config_error(
      [&chain]() { (void)chain.lumen_boundary_state(3); },
      "lumen_boundary_state(3) must throw ConfigError");

  std::cout << std::format(
      "  PASS (cecum_inner={:.1f}, cecum_outer={:.2f}, max_arrival_rate={:.3e}/s)\n",
      chain.region_micro_ecology(0).strata.inner_cells,
      chain.region_micro_ecology(0).strata.outer_cells,
      max_arrival_rate);
}

// ── Test 4: Layer3ConfigParsingAndValidation ────────────────────────────────

void test_layer3_config_parsing_and_validation() {
  std::cout << "[test] Layer3ConfigParsingAndValidation\n";

  const std::string valid_json = R"({
    "seed": 1234,
    "layer3": {
      "enabled": true,
      "host_preset": "human_mri",
      "use_patch_table_v2": true,
      "allow_reference_patch_table_v2": true,
      "use_dualzone_150um_stratum": true,
      "deposit_stratum": "outer",
      "cecum_inner_penetration": 0.42,
      "cecum_outer_retention": 0.55,
      "transverse_inner_penetration": 0.18,
      "transverse_outer_retention": 0.62,
      "descending_inner_penetration": 0.0,
      "descending_outer_retention": 0.70,
      "guild_id_by_strain": "0,1",
      "ligand_b12_mol_m3": 3.0e-9,
      "ligand_iron_mol_m3": 4.0e-5
    }
  })";

  const SimulationConfig parsed = parse_json_text(valid_json);
  const Layer3Config& l3 = parsed.layer3;
  check(l3.enabled, "layer3.enabled must parse true");
  check(l3.use_patch_table_v2, "layer3.use_patch_table_v2 must parse true");
  check(l3.allow_reference_patch_table_v2,
        "layer3.allow_reference_patch_table_v2 must parse true");
  check(l3.use_dualzone_150um_stratum,
        "layer3.use_dualzone_150um_stratum must parse true");
  check(l3.deposit_stratum == DepositStratum::Outer,
        "layer3.deposit_stratum must parse outer");
  check(std::abs(l3.cecum.inner_penetration - 0.42) <= 1.0e-12,
        "cecum_inner_penetration mismatch");
  check(std::abs(l3.cecum.outer_retention - 0.55) <= 1.0e-12,
        "cecum_outer_retention mismatch");
  check(std::abs(l3.transverse.inner_penetration - 0.18) <= 1.0e-12,
        "transverse_inner_penetration mismatch");
  check(std::abs(l3.transverse.outer_retention - 0.62) <= 1.0e-12,
        "transverse_outer_retention mismatch");
  check(std::abs(l3.descending.inner_penetration - 0.0) <= 1.0e-12,
        "descending_inner_penetration mismatch");
  check(std::abs(l3.descending.outer_retention - 0.70) <= 1.0e-12,
        "descending_outer_retention mismatch");
  check(l3.guild_id_by_strain == std::vector<uint8_t>({0, 1}),
        "guild_id_by_strain must parse {0, 1}");
  check(std::abs(l3.ligand_b12_mol_m3 - 3.0e-9) <= 1.0e-18,
        "ligand_b12_mol_m3 mismatch");
  check(std::abs(l3.ligand_iron_mol_m3 - 4.0e-5) <= 1.0e-15,
        "ligand_iron_mol_m3 mismatch");

  // Also verify inner_direct parses cleanly for legacy/invasive mode.
  const SimulationConfig parsed_direct = parse_json_text(R"({
    "layer3": {
      "enabled": true,
      "deposit_stratum": "inner_direct"
    }
  })");
  check(parsed_direct.layer3.deposit_stratum == DepositStratum::InnerDirect,
        "deposit_stratum=inner_direct must parse");

  // Fail-closed validation checks on invalid JSON keys.
  expect_config_error(
      []() {
        (void)parse_json_text(R"({
          "layer3": { "inner_penetration": 1.5 }
        })");
      },
      "layer3.inner_penetration=1.5 must throw ConfigError");

  expect_config_error(
      []() {
        (void)parse_json_text(R"({
          "layer3": { "cecum_inner_penetration": 1.5 }
        })");
      },
      "layer3.cecum_inner_penetration=1.5 must throw ConfigError");

  expect_config_error(
      []() {
        (void)parse_json_text(R"({
          "layer3": { "outer_retention": -0.25 }
        })");
      },
      "layer3.outer_retention=-0.25 must throw ConfigError");

  expect_config_error(
      []() {
        (void)parse_json_text(R"({
          "layer3": { "deposit_stratum": "invalid_stratum" }
        })");
      },
      "unknown layer3.deposit_stratum must throw ConfigError");

  expect_config_error(
      []() {
        (void)parse_json_text(R"({
          "layer3": { "cecum_deposit_stratum": "lumen_bypass" }
        })");
      },
      "unknown layer3.cecum_deposit_stratum must throw ConfigError");

  // Fail-closed chain init checks.
  expect_config_error(
      []() {
        SimulationConfig bad = make_option_b_chain_config(8, 600.0);
        bad.layer3.allow_reference_patch_table_v2 = false;
        bad.layer3.patch_table_v2_path.clear();
        ColonicChain chain;
        chain.init(bad);
      },
      "use_patch_table_v2 without path or reference flag must fail closed");

  expect_config_error(
      []() {
        SimulationConfig bad = make_option_b_chain_config(8, 600.0);
        bad.layer3.guild_id_by_strain = {0, 1, 2};
        ColonicChain chain;
        chain.init(bad);
      },
      "guild_id_by_strain size mismatch must fail closed");

  expect_config_error(
      []() {
        SimulationConfig bad = make_option_b_chain_config(8, 600.0);
        bad.layer3.cecum.deposit_stratum = DepositStratum::InnerDirect;
        ColonicChain chain;
        chain.init(bad);
      },
      "inner_direct with PatchTableV2 mode must fail closed");

  expect_config_error(
      []() {
        SimulationConfig bad = make_option_b_chain_config(8, 600.0);
        bad.layer3.use_patch_table_v2 = false;
        bad.layer2.use_patch_table_v2 = false;
        bad.layer2.genotype_aware_tabulated = false;
        bad.layer3.cecum.deposit_stratum = DepositStratum::InnerDirect;
        ColonicChain chain;
        chain.init(bad);
      },
      "inner_direct in legacy Layer-3 mode must also fail closed");

  std::cout << "  PASS (valid keys parsed; all fail-closed checks threw ConfigError)\n";
}

// ── Test 5: ContinuousPoolExitsReachLumenAndScale ───────────────────────────

void test_continuous_pool_exits_reach_lumen_and_scale() {
  std::cout << "[test] ContinuousPoolExitsReachLumenAndScale\n";

  // Start with a sterile lumen so every luminal cell must come from
  // continuous mucosal pool exits in PatchTableV2 mode.
  SimulationConfig cfg = make_option_b_chain_config(16, 3600.0);
  cfg.layer3.lumen_seed_cells = 0.0;
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 20;
  cfg.layer2.initial_pool_cells = 50;

  ColonicChain unscaled;
  unscaled.init(cfg);
  for (Int s = 0; s < 30; ++s) {
    unscaled.step(kBioDt);
    check(unscaled.ledger_closed(),
          "unscaled PatchTableV2 chain ledger must stay closed with sterile lumen");
  }
  const Real lumen_unscaled = unscaled.region(0).lumen.total_cells() +
                              unscaled.region(1).lumen.total_cells() +
                              unscaled.region(2).lumen.total_cells();
  check(lumen_unscaled > 0.0,
        "continuous mucosal pool exits must populate the luminal compartment");
  check(unscaled.ledger().stool_exports > 0.0,
        "continuous mucosal pool exits must propagate to stool exports");

  // Also verify area-fraction upscaling routes excess cleanly into exit_upscale.
  SimulationConfig scaled_cfg = cfg;
  scaled_cfg.layer3.scale_pool_exit_by_area_fraction = true;
  ColonicChain scaled;
  scaled.init(scaled_cfg);
  for (Int s = 0; s < 30; ++s) {
    scaled.step(kBioDt);
    check(scaled.ledger_closed(),
          "area-scaled PatchTableV2 chain ledger must stay closed");
  }
  const Real lumen_scaled = scaled.region(0).lumen.total_cells() +
                            scaled.region(1).lumen.total_cells() +
                            scaled.region(2).lumen.total_cells();
  check(lumen_scaled > lumen_unscaled * 10.0,
        "scale_pool_exit_by_area_fraction must amplify continuous exits into lumen");
  check(scaled.ledger().mucosal_exit_upscale > 0.0,
        "area-scaled continuous exits must record positive mucosal_exit_upscale");

  std::cout << std::format(
      "  PASS (lumen_unscaled={:.2f}, lumen_scaled={:.2e}, upscale={:.2e})\n",
      lumen_unscaled, lumen_scaled, scaled.ledger().mucosal_exit_upscale);
}

// ── Test 6: PatchTableV2WithLiveAuditSlotClosesLedger ───────────────────────

void test_patch_table_v2_with_live_audit_slot_closes_ledger() {
  std::cout << "[test] PatchTableV2WithLiveAuditSlotClosesLedger\n";

  SimulationConfig cfg = make_option_b_chain_config(10, 1200.0);
  cfg.layer2.initial_patch_fraction = 1.0;
  cfg.layer2.initial_founder_cells = 6;
  cfg.layer2.audit.patch_index = 0;
  cfg.layer2.audit.interval_s = 600.0;
  cfg.layer2.audit.halt_on_exceed = false;
  cfg.layer3.lumen_seed_cells = 200.0;

  ColonicChain chain;
  chain.init(cfg);
  check(chain.region(0).segment.live_slot_count() == 1,
        "expected one live audit slot in cecum");
  for (Int s = 0; s < 10; ++s) {
    chain.step(kBioDt);
    check(chain.termination_cause() == TerminationCause::IncompleteUnknown,
          "live-audit PatchTableV2 chain must not halt on ClosureViolation");
    check(chain.ledger_closed(),
          "PatchTableV2 chain with live audit slot must maintain closed ledger");
  }
  std::cout << std::format(
      "  PASS (stocks={:.2f}, expected={:.2f})\n",
      chain.stocks(), chain.ledger().expected_stocks());
}

// ── Test 7: Layer3JsonGlobalVsRegionalOverridePrecedence ────────────────────

void test_layer3_json_override_precedence() {
  std::cout << "[test] Layer3JsonGlobalVsRegionalOverridePrecedence\n";

  // Regional overrides listed BEFORE global defaults, including overriding
  // cecum_ligand_b12_mol_m3 back to the built-in default 1.0e-9 while global
  // ligand_b12_mol_m3 is 3.0e-9.
  const std::string regional_first = R"({
    "seed": 4321,
    "layer3": {
      "enabled": true,
      "host_preset": "human_mri",
      "use_patch_table_v2": true,
      "allow_reference_patch_table_v2": true,
      "cecum_inner_penetration": 0.25,
      "cecum_outer_retention": 0.35,
      "cecum_ligand_b12_mol_m3": 1.0e-9,
      "cecum_ligand_iron_mol_m3": 5.0e-5,
      "inner_penetration": 0.60,
      "outer_retention": 0.70,
      "ligand_b12_mol_m3": 3.0e-9,
      "ligand_iron_mol_m3": 8.0e-5
    }
  })";

  const std::string global_first = R"({
    "seed": 4321,
    "layer3": {
      "enabled": true,
      "host_preset": "human_mri",
      "use_patch_table_v2": true,
      "allow_reference_patch_table_v2": true,
      "inner_penetration": 0.60,
      "outer_retention": 0.70,
      "ligand_b12_mol_m3": 3.0e-9,
      "ligand_iron_mol_m3": 8.0e-5,
      "cecum_inner_penetration": 0.25,
      "cecum_outer_retention": 0.35,
      "cecum_ligand_b12_mol_m3": 1.0e-9,
      "cecum_ligand_iron_mol_m3": 5.0e-5
    }
  })";

  for (const std::string_view json_text : {std::string_view{regional_first},
                                           std::string_view{global_first}}) {
    SimulationConfig cfg = parse_json_text(json_text);
    cfg.initial_strains.clear();
    cfg.initial_strains.push_back(make_strain(0, 10, true));
    cfg.layer3.n_patches_per_region = 8;

    ColonicChain chain;
    chain.init(cfg);

    const auto& cecum = chain.region(0).config;
    const auto& trans = chain.region(1).config;
    const auto& desc = chain.region(2).config;

    check(std::abs(cecum.inner_penetration - 0.25) <= 1.0e-12,
          "cecum_inner_penetration must survive global default in both key orders");
    check(std::abs(cecum.outer_retention - 0.35) <= 1.0e-12,
          "cecum_outer_retention must survive global default in both key orders");
    check(std::abs(cecum.ligand_b12_mol_m3 - 1.0e-9) <= 1.0e-18,
          "explicit cecum override back to built-in 1e-9 must beat global 3e-9");
    check(std::abs(cecum.ligand_iron_mol_m3 - 5.0e-5) <= 1.0e-15,
          "explicit cecum override back to built-in 5e-5 must beat global 8e-5");

    for (const auto* other : {&trans, &desc}) {
      check(std::abs(other->inner_penetration - 0.60) <= 1.0e-12,
            "unset region must inherit global inner_penetration");
      check(std::abs(other->outer_retention - 0.70) <= 1.0e-12,
            "unset region must inherit global outer_retention");
      check(std::abs(other->ligand_b12_mol_m3 - 3.0e-9) <= 1.0e-18,
            "unset region must inherit global ligand_b12_mol_m3");
      check(std::abs(other->ligand_iron_mol_m3 - 8.0e-5) <= 1.0e-15,
            "unset region must inherit global ligand_iron_mol_m3");
    }
  }
  SimulationConfig explicit_global_default = make_option_b_chain_config(4, 3600.0);
  explicit_global_default.layer2.colicin_ligand_conc_mol_m3 = 3.0e-9;
  explicit_global_default.layer3.ligand_b12_mol_m3 = 1.0e-9;
  explicit_global_default.layer3.has_ligand_b12 = true;
  ColonicChain default_chain;
  default_chain.init(explicit_global_default);
  for (Int i = 0; i < 3; ++i) {
    check(std::abs(default_chain.region(i).segment
                       .colicin_ligand_conc_mol_m3_for_testing() - 1.0e-9)
              <= 1.0e-18,
          "explicit global ligand override back to the built-in default must "
          "reach each region's Layer-2 ecology");
  }

  std::cout << "  PASS (regional overrides preserved in both JSON key orders)\n";
}

#ifdef GUTIBM_HDF5
// ── Test 8: PatchTableV2CheckpointRoundTripPreservesLedger ──────────────────

void test_patch_table_v2_checkpoint_roundtrip() {
  std::cout << "[test] PatchTableV2CheckpointRoundTripPreservesLedger\n";

  SimulationConfig cfg = make_option_b_chain_config(12, 3600.0);
  const std::filesystem::path ckpt_path{
      gutibm::secure_temp_file("gutibm_pr_a5_ckpt_")};
  TempFileGuard ckpt_guard{ckpt_path};

  ColonicChain orig;
  orig.init(cfg);
  for (Int s = 0; s < 15; ++s) {
    orig.step(kBioDt);
  }
  check(orig.ledger_closed(), "original PatchTableV2 chain ledger must close");
  orig.write_checkpoint(ckpt_path.string());

  ColonicChain restored;
  restored.init_from_checkpoint(cfg, ckpt_path.string());
  check(restored.ledger_closed(),
        "restored PatchTableV2 chain ledger must close immediately");
  check(std::abs(restored.ledger().mucosal_births -
                 orig.ledger().mucosal_births) <= 1.0e-9,
        "restored cont_mucosal_births must match original");
  check(std::abs(restored.ledger().mucosal_deaths -
                 orig.ledger().mucosal_deaths) <= 1.0e-9,
        "restored cont_mucosal_deaths must match original");
  check(restored.fingerprint() == orig.fingerprint(),
        "restored chain fingerprint must match original");

  for (Int s = 0; s < 10; ++s) {
    orig.step(kBioDt);
    restored.step(kBioDt);
  }
  check(restored.ledger_closed(),
        "restored PatchTableV2 chain ledger must stay closed after stepping");
  check(restored.fingerprint() == orig.fingerprint(),
        "restored PatchTableV2 trajectory must remain bit-identical");
  std::cout << "  PASS (PatchTableV2 Layer-3 checkpoint round-trip bit-identical)\n";
}
#endif

void test_interfaces_v2_preset_and_provenance_contract() {
  std::cout << "[test] InterfacesV2PresetAndProvenanceContract\n";

  SimulationConfig cfg = make_option_b_chain_config(40, 3600.0);
  apply_layer3_host_preset(cfg.layer3, "human_mri_v2");
  cfg.fixes.metabolism.acid_inhibition_enabled = false;
  cfg.layer3.use_patch_table_v2 = true;
  cfg.layer3.allow_reference_patch_table_v2 = true;

  const std::filesystem::path prov_path{
      gutibm::secure_temp_file("gutibm_pr_b2_contract_prov_")};
  TempFileGuard prov_guard{prov_path};
  cfg.layer3.provenance_file = prov_path.string();

  ColonicChain chain;
  chain.init(cfg);
  const int rc = chain.run();
  check(rc == gutibm::to_underlying(TerminationCause::HorizonReached),
        "human_mri_v2 Option B contract run must reach HorizonReached");
  check(chain.ledger_closed() && chain.ledger_rel_err() <= 1.0e-12,
        "human_mri_v2 Option B contract run must close ledger <= 1e-12");

  const std::string prov = read_text_file(prov_path);
  check(contains_substring(prov, R"("interfaces_v2_mode": true)"),
        "provenance must record interfaces_v2_mode=true");
  check(contains_substring(prov, R"("coupling_mode": "sparse_microcolony_occupancy")"),
        "provenance must record sparse_microcolony_occupancy");
  check(contains_substring(prov, R"("acid_inhibition_enabled": false)"),
        "provenance must record acid_inhibition_enabled=false");
  check(contains_substring(prov, R"("whole_mucosa_cfu_ml":)"),
        "provenance must record whole_mucosa_cfu_ml");

  // PatchTableV2 must honor explicit regional k_micro_per_mm2 overrides.
  SimulationConfig cfg_low = make_option_b_chain_config(20, 24.0 * 3600.0);
  apply_layer3_host_preset(cfg_low.layer3, "human_mri_v2");
  cfg_low.fixes.metabolism.acid_inhibition_enabled = false;
  cfg_low.layer3.use_patch_table_v2 = true;
  cfg_low.layer3.allow_reference_patch_table_v2 = true;
  cfg_low.layer3.cecum.k_micro_per_mm2 = {4.8e3, 6.5e3, 5.9e3};
  cfg_low.layer3.cecum.has_k_micro_per_mm2 = true;

  SimulationConfig cfg_high = cfg_low;
  cfg_high.layer3.cecum.k_micro_per_mm2 = {4.8e4, 6.5e4, 5.9e4};

  ColonicChain chain_low;
  ColonicChain chain_high;
  chain_low.init(cfg_low);
  chain_high.init(cfg_high);
  check(chain_low.run() == gutibm::to_underlying(TerminationCause::HorizonReached) &&
            chain_high.run() == gutibm::to_underlying(TerminationCause::HorizonReached),
        "PatchTableV2 capacity-override runs must reach horizon");
  const Real c_low = chain_low.region_coupling_observables(0).macro_mucosal_cfu_ml;
  const Real c_high = chain_high.region_coupling_observables(0).macro_mucosal_cfu_ml;
  check(c_high > c_low * 2.0,
        "PatchTableV2 cecum growth must honor explicit cecum_k_micro_per_mm2 override");
  std::cout << "  PASS\n";
}

}  // namespace

int main() {
  test_layer3_area_scaling_and_outer_deposit();
  test_layer3_decoupled_mucus_no_kink();
  test_layer3_lumen_boundary_and_outer_barrier();
  test_layer3_config_parsing_and_validation();
  test_continuous_pool_exits_reach_lumen_and_scale();
  test_patch_table_v2_with_live_audit_slot_closes_ledger();
  test_layer3_json_override_precedence();
  test_interfaces_v2_preset_and_provenance_contract();
#ifdef GUTIBM_HDF5
  test_patch_table_v2_checkpoint_roundtrip();
#endif
  std::cout << "ALL PR-A5 LAYER-3 INTERFACE CONTRACT TESTS PASSED\n";
  return 0;
}
