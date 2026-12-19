/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A2):
   Unit tests for PatchTableV2 fail-closed provenance verification,
   basal-area scaling invariance, log-linear interpolation, and
   Track C WS2A v2 receptor-competitive + Hill colicin kernel parity.
   ----------------------------------------------------------------------- */

#include "error.h"
#include "patch_table_v2.h"
#include "path_utils.h"
#include "types.h"

#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

using gutibm::ConfigError;
using gutibm::layer2::GeometryStratum;
using gutibm::layer2::OxygenRegime;
using gutibm::layer2::PatchTableEntryV2;
using gutibm::layer2::PatchTableV2;
using gutibm::layer2::ReceptorType;
using gutibm::layer2::capacity_inner_cells;
using gutibm::layer2::capacity_outer_cells;

namespace {

static_assert(std::is_base_of_v<std::runtime_error, ConfigError>,
              "ConfigError must inherit std::runtime_error");

std::string replace_once(std::string text,
                         std::string_view target,
                         std::string_view replacement) {
  const std::size_t pos = text.find(target);
  assert(pos != std::string::npos);
  text.replace(pos, target.size(), replacement);
  return text;
}

template <typename Fn>
void expect_throws_config_error(Fn&& fn, std::string_view label) {
  bool threw_config = false;
  try {
    fn();
  } catch (const ConfigError&) {
    threw_config = true;
  }
  if (!threw_config) {
    std::cerr << "FAIL: expected ConfigError for " << label << "\n";
    assert(false);
  }
}

void test_fail_closed_provenance_rejection() {
  const std::string valid_json = PatchTableV2::make_reference_json_for_tests();
  const double yield_c = PatchTableV2::kReferenceYieldCarbon;
  const bool acid_en = PatchTableV2::kReferenceAcidInhibition;
  const std::string_view o2_hash = PatchTableV2::kReferenceOxygenPresetHash;

  // Baseline valid load succeeds (in-memory and via disk file round-trip).
  const PatchTableV2 loaded =
      PatchTableV2::load_from_json_string(valid_json, yield_c, acid_en, o2_hash);
  assert(loaded.entry_count() == 30);
  assert(loaded.provenance().schema_version == "2.0.0");
  assert(loaded.provenance().max_negative_o2_excursions == 0);

  const std::string tmp_path = gutibm::secure_temp_file("gutibm_ptv2_");
  {
    std::ofstream out(tmp_path, std::ios::out | std::ios::binary);
    assert(out.is_open());
    out << valid_json;
  }
  const PatchTableV2 disk_loaded =
      PatchTableV2::load_and_verify(tmp_path, yield_c, acid_en, o2_hash);
  assert(disk_loaded.entry_count() == 30);
  std::remove(tmp_path.c_str());

  // 1. yield_carbon_mol_per_kg mismatch (3.18 -> 3.17) MUST throw.
  expect_throws_config_error(
      [&valid_json, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            valid_json, 3.17, PatchTableV2::kReferenceAcidInhibition, o2_hash);
      },
      "yield_carbon_mol_per_kg mismatch");

  // 2. acid_inhibition_enabled mismatch (false -> true) MUST throw.
  expect_throws_config_error(
      [&valid_json, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(valid_json, yield_c, true, o2_hash);
      },
      "acid_inhibition_enabled mismatch");

  // 3. oxygen_preset_hash mismatch MUST throw.
  expect_throws_config_error(
      [&valid_json, yield_c]() {
        (void)PatchTableV2::load_from_json_string(
            valid_json, yield_c, PatchTableV2::kReferenceAcidInhibition,
            "deadbeef00000000");
      },
      "oxygen_preset_hash mismatch");

  // 4. max_negative_o2_excursions > 0 (0 -> 1) MUST throw even in legacy mode.
  const std::string neg_o2_json = replace_once(
      valid_json,
      R"("max_negative_o2_excursions": 0)",
      R"("max_negative_o2_excursions": 1)");
  expect_throws_config_error(
      [&neg_o2_json, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            neg_o2_json, yield_c, PatchTableV2::kReferenceAcidInhibition,
            o2_hash, false);
      },
      "max_negative_o2_excursions == 1");
  expect_throws_config_error(
      [&neg_o2_json, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            neg_o2_json, yield_c, PatchTableV2::kReferenceAcidInhibition,
            o2_hash, true);
      },
      "max_negative_o2_excursions == 1 (legacy override)");

  // 5. schema_version mismatch ("2.0.0" -> "1.0.0") MUST throw.
  const std::string bad_ver_json = replace_once(
      valid_json,
      R"("schema_version": "2.0.0")",
      R"("schema_version": "1.0.0")");
  expect_throws_config_error(
      [&bad_ver_json, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            bad_ver_json, yield_c, PatchTableV2::kReferenceAcidInhibition,
            o2_hash);
      },
      "schema_version mismatch");

  // 6. Missing grid points (< 30) MUST throw.
  const std::size_t last_obj = valid_json.rfind(",\n    {");
  assert(last_obj != std::string::npos);
  const std::string truncated_grid =
      valid_json.substr(0, last_obj) + "\n  ]\n}\n";
  expect_throws_config_error(
      [&truncated_grid, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            truncated_grid, yield_c, PatchTableV2::kReferenceAcidInhibition,
            o2_hash);
      },
      "missing grid point (29 entries)");

  // 7. Invalid negative density value MUST throw.
  const std::string neg_k_json = replace_once(
      valid_json,
      R"("K_inner_per_mm2": )",
      R"("K_inner_per_mm2": -1.0, "_bad": )");
  expect_throws_config_error(
      [&neg_k_json, yield_c, o2_hash]() {
        (void)PatchTableV2::load_from_json_string(
            neg_k_json, yield_c, PatchTableV2::kReferenceAcidInhibition,
            o2_hash);
      },
      "negative/invalid entry field");

  // 8. Explicit allow_unverified_legacy=true permits runtime pin override only.
  const PatchTableV2 legacy_ok = PatchTableV2::load_from_json_string(
      valid_json, 2.50, true, "legacy0000000000", true);
  assert(legacy_ok.entry_count() == 30);

  std::cout << "[PASS] FailClosedProvenanceRejection\n";
}

void test_area_normalization_invariance() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests();
  const PatchTableEntryV2 entry = table.lookup(
      2.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::DistalDualZone150um);

  // Basal area strictly L_x * L_y, completely independent of L_z (60 um vs 150 um).
  const double area_b4_60um_z = PatchTableV2::patch_area_mm2_from_meters(60e-6, 60e-6);
  const double area_b4_150um_z = PatchTableV2::patch_area_mm2_from_meters(60e-6, 60e-6);
  assert(std::abs(area_b4_60um_z - 0.0036) < 1e-15);
  assert(std::abs(area_b4_150um_z - area_b4_60um_z) < 1e-15);

  // Verify L_z invariance: modifying thickness fields on a copy at fixed L_x, L_y
  // leaves capacity_inner_cells and capacity_outer_cells identical.
  PatchTableEntryV2 shallow_copy = entry;
  shallow_copy.inner_thickness_um = 30.0;
  shallow_copy.outer_thickness_um = 30.0;  // total L_z = 60 um
  PatchTableEntryV2 deep_copy = entry;
  deep_copy.inner_thickness_um = 100.0;
  deep_copy.outer_thickness_um = 50.0;  // total L_z = 150 um

  const double cap_in_60 = capacity_inner_cells(shallow_copy, area_b4_60um_z);
  const double cap_in_150 = capacity_inner_cells(deep_copy, area_b4_150um_z);
  const double cap_out_60 = capacity_outer_cells(shallow_copy, area_b4_60um_z);
  const double cap_out_150 = capacity_outer_cells(deep_copy, area_b4_150um_z);
  assert(std::abs(cap_in_60 - cap_in_150) < 1e-12);
  assert(std::abs(cap_out_60 - cap_out_150) < 1e-12);

  // Exact 25.0x scaling from B4 (60x60 um) to Layer-3 (300x300 um).
  const double area_l3 = PatchTableV2::patch_area_mm2_from_meters(300e-6, 300e-6);
  assert(std::abs(area_l3 - 0.09) < 1e-15);

  const double cap_in_l3 = capacity_inner_cells(entry, area_l3);
  const double cap_out_l3 = capacity_outer_cells(entry, area_l3);
  const double ratio_in = cap_in_l3 / cap_in_150;
  const double ratio_out = cap_out_l3 / cap_out_150;
  assert(std::abs(ratio_in - 25.0) < 1e-9);
  assert(std::abs(ratio_out - 25.0) < 1e-9);

  std::cout << "[PASS] AreaNormalizationInvariance (L3/B4 inner=" << ratio_in
            << "x, outer=" << ratio_out << "x)\n";
}

void test_log_linear_interpolation_and_bounds() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests();
  const auto o2 = OxygenRegime::TissueRobinHealthy;
  const auto geom = GeometryStratum::DistalDualZone150um;

  // Exact grid-node recovery across all 5 supply_mult nodes.
  static constexpr std::array<double, 5> kNodes = {0.25, 0.5, 1.0, 2.0, 4.0};
  std::array<PatchTableEntryV2, 5> node_entries;
  for (std::size_t i = 0; i < kNodes.size(); ++i) {
    node_entries[i] = table.lookup(kNodes[i], o2, geom);
    assert(std::abs(node_entries[i].supply_mult - kNodes[i]) < 1e-12);
    assert(node_entries[i].K_inner_per_mm2 >= 0.0);
    assert(node_entries[i].K_outer_per_mm2 >= 0.0);
    if (i > 0) {
      assert(node_entries[i].K_outer_per_mm2 > node_entries[i - 1].K_outer_per_mm2);
      assert(node_entries[i].mu_eff_outer_per_s >
             node_entries[i - 1].mu_eff_outer_per_s);
    }
  }

  // Monotonic log-linear interpolation at intermediate supply_mult (0.35, 1.5, 3.0).
  const PatchTableEntryV2 e_035 = table.lookup(0.35, o2, geom);
  const PatchTableEntryV2 e_150 = table.lookup(1.5, o2, geom);
  const PatchTableEntryV2 e_300 = table.lookup(3.0, o2, geom);

  // Verify exact log-linear interpolation weight at 0.35 in [0.25, 0.5].
  const double w_035 = (std::log(0.35) - std::log(0.25)) /
                       (std::log(0.5) - std::log(0.25));
  const double expected_k_out_035 =
      std::lerp(node_entries[0].K_outer_per_mm2, node_entries[1].K_outer_per_mm2, w_035);
  assert(std::abs(e_035.K_outer_per_mm2 - expected_k_out_035) < 1e-9);

  assert(node_entries[0].K_outer_per_mm2 < e_035.K_outer_per_mm2 &&
         e_035.K_outer_per_mm2 < node_entries[1].K_outer_per_mm2);
  assert(node_entries[2].K_outer_per_mm2 < e_150.K_outer_per_mm2 &&
         e_150.K_outer_per_mm2 < node_entries[3].K_outer_per_mm2);
  assert(node_entries[3].K_outer_per_mm2 < e_300.K_outer_per_mm2 &&
         e_300.K_outer_per_mm2 < node_entries[4].K_outer_per_mm2);

  // Safe clamping at lower and upper extremes (including zero/tiny supply_mult).
  const PatchTableEntryV2 e_low = table.lookup(0.01, o2, geom);
  const PatchTableEntryV2 e_zero = table.lookup(0.0, o2, geom);
  const PatchTableEntryV2 e_high = table.lookup(25.0, o2, geom);
  assert(std::abs(e_low.K_outer_per_mm2 - node_entries[0].K_outer_per_mm2) < 1e-12);
  assert(std::abs(e_zero.K_outer_per_mm2 - node_entries[0].K_outer_per_mm2) < 1e-12);
  assert(std::abs(e_high.K_outer_per_mm2 - node_entries[4].K_outer_per_mm2) < 1e-12);

  std::cout << "[PASS] LogLinearInterpolationAndBounds\n";
}

void test_track_c_ws2a_v2_receptor_kernel_parity() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests();
  PatchTableEntryV2 ref_entry = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::DistalDualZone150um);
  // Reference WS2A v2 parity regime: k_clear_mucus == k_clear_ref, r_out == 0.0,
  // dense crypt saturation (h_rho -> 1.0), 1:1 producer:sensitive (f_P = 0.5).
  ref_entry.k_clear_mucus_per_s = table.colicin_defaults().k_clear_ref_per_s;
  const double rho_saturated = 1.0e6 * ref_entry.rho_half_colicin_per_mm2;
  const double producer_frac = 0.5;
  const double outer_retention_ref = 0.0;

  struct CalibrationArm {
    const char* name;
    ReceptorType receptor;
    double lig_nM;
    double hetero_factor;
    double obs_per_h;
    double csv_pred_per_h;
  };

  // Verbatim arms from ws2a_v2_kernel_calibration.csv (1 nM = 1e-6 mol/m^3).
  static constexpr std::array<CalibrationArm, 6> kArms = {{
      {"ColE2_eff1pM", ReceptorType::BtuB, 0.001, 1.0, 0.101, 0.109468},
      {"ColE2_eff3nM", ReceptorType::BtuB, 3.0, 1.0, 0.0252, 0.028033},
      {"ColE2_eff44p3nM", ReceptorType::BtuB, 44.3, 1.0, 0.00299, 0.002493},
      {"ColE2_eff1pM_hetero60", ReceptorType::BtuB, 0.001, 0.33, 0.033, 0.036124},
      {"ColIa_lowFe50nM", ReceptorType::CirA, 50.0, 1.0, 0.0159, 0.018699},
      {"ColB_lowFe50nM", ReceptorType::FepA, 50.0, 1.0, 0.00114, 0.000554},
  }};

  double btub_sq_log_err = 0.0;
  for (std::size_t i = 0; i < kArms.size(); ++i) {
    const auto& arm = kArms[i];
    const double lig_mol_m3 = arm.lig_nM * 1.0e-6;
    // For hetero60 (0.33), exercise the default 6-argument call (spatial_hetero_overlap=0.33).
    const double k_kill_per_s =
        (i == 3) ? table.compute_colicin_kill_rate_per_s(
                       ref_entry, arm.receptor, producer_frac, rho_saturated,
                       lig_mol_m3, outer_retention_ref)
                 : table.compute_colicin_kill_rate_per_s(
                       ref_entry, arm.receptor, producer_frac, rho_saturated,
                       lig_mol_m3, outer_retention_ref, arm.hetero_factor);
    const double pred_per_h = k_kill_per_s * 3600.0;

    // 1. Exact match to the 6-decimal CSV figure (rounding error <= 5e-7 /h).
    const double rounded_6dp = std::round(pred_per_h * 1.0e6) / 1.0e6;
    assert(std::abs(rounded_6dp - arm.csv_pred_per_h) < 1.0e-9);
    assert(std::abs(pred_per_h - arm.csv_pred_per_h) < 5.0e-7);

    // 2. Exact match (rel_err < 1e-5) against the analytical WS2A v2 formula.
    const auto& rp = table.colicin_defaults().receptors[static_cast<std::size_t>(
        gutibm::to_underlying(arm.receptor))];
    const double t_eff = table.colicin_defaults().T_unit_patch_mol_m3 * producer_frac;
    const double l_eff = lig_mol_m3 * rp.ligand_scale;
    const double theta =
        (t_eff / rp.kd_tox_mol_m3) /
        (1.0 + t_eff / rp.kd_tox_mol_m3 + l_eff / rp.kd_lig_mol_m3);
    const double analytical_per_h = rp.kill_rate_per_s * theta * arm.hetero_factor * 3600.0;
    const double rel_err = std::abs(pred_per_h - analytical_per_h) / analytical_per_h;
    assert(rel_err < 1.0e-5);

    if (i < 3) {
      const double log_err = std::log(pred_per_h / arm.obs_per_h);
      btub_sq_log_err += log_err * log_err;
    }
  }

  const double btub_log_rmse = std::sqrt(btub_sq_log_err / 3.0);
  assert(btub_log_rmse <= 0.131);

  // Verify Hill density gate (h = 2.0): suppresses sparse killing and saturates dense.
  const double rho_half = ref_entry.rho_half_colicin_per_mm2;
  const double k_sparse = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, 0.05 * rho_half, 1.0e-9, 0.0, 1.0);
  const double k_half = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, rho_half, 1.0e-9, 0.0, 1.0);
  const double k_dense = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, 100.0 * rho_half, 1.0e-9, 0.0, 1.0);

  // At rho = 0.05 * rho_half with h = 2, h_rho = 0.0025 / 1.0025 ~= 0.002494.
  assert(k_sparse < 0.01 * k_dense);
  // At rho = rho_half, h_rho == 0.5.
  assert(std::abs((k_half / k_dense) - 0.5) < 1e-3);
  // At rho = 100 * rho_half, h_rho = 10000 / 10001 ~= 0.9999.
  assert(k_dense > 0.999 * (0.109468 / 3600.0));

  // Verify smooth outer_retention scaling (higher gel retention increases T_eff monotonically).
  const double k_r0 = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, rho_saturated, 1.0e-9, 0.0, 0.33);
  const double k_r5 = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, rho_saturated, 1.0e-9, 0.5, 0.33);
  const double k_r9 = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, rho_saturated, 1.0e-9, 0.9, 0.33);
  assert(k_r0 < k_r5 && k_r5 < k_r9);

  std::cout << "[PASS] TrackC_WS2Av2_ReceptorKernelParity (btub_log_rmse="
            << btub_log_rmse << ")\n";
}

}  // namespace

int main() {
  test_fail_closed_provenance_rejection();
  test_area_normalization_invariance();
  test_log_linear_interpolation_and_bounds();
  test_track_c_ws2a_v2_receptor_kernel_parity();
  std::cout << "All PatchTableV2 tests passed.\n";
  return 0;
}
