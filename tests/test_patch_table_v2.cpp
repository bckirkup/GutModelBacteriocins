/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B1):
   Unit tests for PatchTableV2 INTERFACES_V2 Schema v2 (format_version=4)
   loader, 4 Stage 0 DtN oxygen regimes, 3 strata, fail-closed provenance
   and quarantine verification (N1-N12), deterministic Monte Carlo knot
   sampling, basal-area scaling invariance, log-linear interpolation, and
   WS2A v2 receptor-competitive + Hill colicin kernel with unified w_wash=0.75.
   ----------------------------------------------------------------------- */

#include "error.h"
#include "interfaces_v2.h"
#include "patch_table_v2.h"
#include "path_utils.h"
#include "types.h"

#include <array>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

using gutibm::ConfigError;
using gutibm::interfaces_v2::TUnitRecalibrationStatus;
using gutibm::layer2::ColicinKernelDefaultsV2;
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
  if (pos == std::string::npos) {
    std::cerr << "FAIL: target not found in replace_once: " << target << "\n";
    assert(false);
  }
  text.replace(pos, target.size(), replacement);
  return text;
}

std::string replace_all(std::string text,
                        std::string_view target,
                        std::string_view replacement) {
  std::size_t pos = 0;
  bool found = false;
  while ((pos = text.find(target, pos)) != std::string::npos) {
    found = true;
    text.replace(pos, target.size(), replacement);
    pos += replacement.size();
  }
  if (!found) {
    std::cerr << "FAIL: target not found in replace_all: " << target << "\n";
    assert(false);
  }
  return text;
}

std::string replace_json_number_after(std::string text,
                                      std::string_view marker,
                                      std::string_view replacement) {
  const std::size_t marker_pos = text.find(marker);
  if (marker_pos == std::string::npos) {
    std::cerr << "FAIL: marker not found: " << marker << "\n";
    assert(false);
  }
  const std::size_t num_pos = marker_pos + marker.size();
  std::size_t end = num_pos;
  while (end < text.size() &&
         (std::isdigit(static_cast<unsigned char>(text[end])) != 0 ||
          text[end] == '.' || text[end] == '-' || text[end] == '+' ||
          text[end] == 'e' || text[end] == 'E')) {
    ++end;
  }
  text.replace(num_pos, end - num_pos, replacement);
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

void test_schema_v2_positive_load_and_4x3_grid() {
  const std::string valid_json = PatchTableV2::make_reference_json_for_tests();
  const double yield_c = PatchTableV2::kReferenceYieldCarbon;
  const bool acid_en = PatchTableV2::kReferenceAcidInhibition;
  const std::string_view o2_hash = PatchTableV2::kReferenceOxygenPresetHash;

  // Baseline valid Schema v2 load succeeds in-memory and via disk round-trip.
  const PatchTableV2 loaded =
      PatchTableV2::load_from_json_string(valid_json, yield_c, acid_en, o2_hash);
  assert(loaded.is_schema_v2());
  assert(!loaded.provenance().is_legacy_v1);
  assert(loaded.entry_count() == 60);  // 3 strata x 4 DtN regimes x 5 knots
  assert(loaded.provenance().schema_version == "2.0.0");
  assert(loaded.provenance().format_version == 4);
  assert(loaded.provenance().contract_id == "INTERFACES_V2");
  assert(loaded.provenance().max_negative_o2_excursions == 0);
  assert(loaded.provenance().o2_closure_semantics ==
         PatchTableV2::kAmendedO2ClosureSemantics);
  assert(loaded.provenance().max_terminal_o2_negative_cells == 0);
  assert(loaded.provenance().max_delivery_infeasible_steps == 0);
  assert(loaded.provenance().strict_zero_reaction_clip_violations == 0);
  assert(std::abs(loaded.provenance().calibration_horizon_s - 96.0 * 3600.0) <
         1.0e-9);
  assert(std::abs(loaded.provenance().evaluation_horizon_h - 92.0) < 1.0e-12);
  assert(std::abs(loaded.provenance().terminal_window_start_h - 86.0) < 1.0e-12);
  assert(loaded.provenance().mucosal_adhesion_site_density_per_m3 > 0.0);
  assert(loaded.provenance().space_limited_growth_arrest_areal_fraction > 0.0);
  assert(std::abs(loaded.provenance().motility_swim_speed_m_per_s - 0.776e-6) <
         1.0e-15);
  assert(!loaded.provenance().motility_surface_sensing_enabled);
  assert(loaded.provenance().max_all_species_clip_to_flux_ratio <= 1.0e-4);
  assert(loaded.provenance().bio_dt_s <= 60.0);
  assert(loaded.provenance().seeds_per_point >= 10);
  assert(loaded.provenance().wave_f0_signed_pass);
  assert(loaded.validation_knots().size() == 4);
  assert(loaded.colicin_defaults().has_t_unit_patch());
  assert(loaded.colicin_defaults().t_unit_recalibration_status ==
         TUnitRecalibrationStatus::PendingPostTrackDRecalibration);
  assert(std::abs(loaded.mucus_barrier_weights().w_disrupt - 0.80) < 1e-12);
  assert(std::abs(loaded.mucus_barrier_weights().w_entrainment - 0.85) < 1e-12);
  assert(std::abs(loaded.mucus_barrier_weights().w_wash - 0.75) < 1e-12);
  assert(std::abs(loaded.mucus_barrier_weights().w_pool_exit - 0.85) < 1e-12);
  assert(std::abs(loaded.mucus_barrier_weights().c_reattach_amp - 8.0) < 1e-12);
  assert(std::abs(loaded.mucus_barrier_weights().c_establish_amp - 2.0) < 1e-12);

  // Verify all 4 Stage 0 DtN oxygen regimes x 3 strata are populated and distinct.
  static constexpr std::array<OxygenRegime, 4> kRegimes = {
      OxygenRegime::Anoxic,
      OxygenRegime::TissueRobinHealthy,
      OxygenRegime::TissueRobinAntibiotic,
      OxygenRegime::TissueRobinInflamed,
  };
  static constexpr std::array<GeometryStratum, 3> kStrata = {
      GeometryStratum::Crypt,
      GeometryStratum::ExposedProximal,
      GeometryStratum::ExposedDistal,
  };
  for (const auto st : kStrata) {
    double prev_k = -1.0;
    for (const auto o2 : kRegimes) {
      assert(loaded.has_stratum_regime(st, o2));
      const PatchTableEntryV2 e = loaded.lookup(1.0, o2, st);
      assert(e.K_outer_per_mm2 >= e.K_inner_per_mm2);  // INV-A2
      assert(e.k_micro_per_mm2_stat.n >= 10);
      assert(e.mu_gross_stat.n >= 10);
      assert(e.K_outer_per_mm2 > prev_k);  // anoxic < healthy < antibiotic < inflamed
      prev_k = e.K_outer_per_mm2;
    }
  }
  // Legacy aliases map cleanly to v2 strata.
  static_assert(GeometryStratum::CecalCrypt60um == GeometryStratum::Crypt);
  static_assert(GeometryStratum::DistalDualZone150um ==
                GeometryStratum::ExposedDistal);

  // Disk load_and_verify round-trip.
  const std::string tmp_path = gutibm::secure_temp_file("gutibm_ptv2_v2_");
  {
    std::ofstream out(tmp_path, std::ios::out | std::ios::binary);
    assert(out.is_open());
    out << valid_json;
  }
  const PatchTableV2 disk_loaded =
      PatchTableV2::load_and_verify(tmp_path, yield_c, acid_en, o2_hash);
  assert(disk_loaded.entry_count() == 60);
  assert(disk_loaded.is_schema_v2());
  std::remove(tmp_path.c_str());

  std::cout << "[PASS] SchemaV2PositiveLoadAnd4x3Grid\n";
}

void test_fail_closed_negative_gates_n1_to_n12() {
  const std::string valid_json = PatchTableV2::make_reference_json_for_tests();
  const double yield_c = PatchTableV2::kReferenceYieldCarbon;
  const bool acid_en = PatchTableV2::kReferenceAcidInhibition;
  const std::string_view o2_hash = PatchTableV2::kReferenceOxygenPresetHash;

  // N1: format_version != 4 MUST throw.
  {
    const std::string bad = replace_once(
        valid_json, R"("format_version": 4)", R"("format_version": 3)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N1: format_version != 4");
  }

  // N2: contract_id != "INTERFACES_V2" MUST throw.
  {
    const std::string bad = replace_once(
        valid_json, R"("contract_id": "INTERFACES_V2")",
        R"("contract_id": "INTERFACES_V1")");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N2: contract_id != INTERFACES_V2");
  }

  // N3: bio_dt_s > 60.0 MUST throw.
  {
    const std::string bad =
        replace_once(valid_json, R"("bio_dt_s": 60.0)", R"("bio_dt_s": 61.0)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N3: bio_dt_s > 60.0");
  }

  // N4: internal negative-delivery excursions are diagnostics under the
  // amended terminal closure contract, not independent hard-fail counters.
  {
    const std::string accepted = replace_once(
        valid_json, R"("max_negative_o2_excursions": 0)",
        R"("max_negative_o2_excursions": 3)");
    const PatchTableV2 diagnostic_load = PatchTableV2::load_from_json_string(
        accepted, yield_c, acid_en, o2_hash, false);
    assert(diagnostic_load.provenance().max_negative_o2_excursions == 3);
    const PatchTableV2 diagnostic_load_legacy_override =
        PatchTableV2::load_from_json_string(accepted, yield_c, acid_en,
                                            o2_hash, true);
    assert(diagnostic_load_legacy_override.provenance()
               .max_negative_o2_excursions == 3);

    const std::string negative_count = replace_once(
        valid_json, R"("max_negative_o2_excursions": 0)",
        R"("max_negative_o2_excursions": -1)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(
              negative_count, yield_c, acid_en, o2_hash);
        },
        "N4: negative max_negative_o2_excursions");

    const std::string knot_diagnostic = replace_once(
        valid_json, R"("negative_o2_excursions": 0)",
        R"("negative_o2_excursions": 2)");
    (void)PatchTableV2::load_from_json_string(knot_diagnostic, yield_c,
                                              acid_en, o2_hash);

    for (const auto& [key, value] : std::array{
             std::pair{"max_terminal_o2_negative_cells", "1"},
             std::pair{"max_delivery_infeasible_steps", "1"},
             std::pair{"strict_zero_reaction_clip_violations", "1"},
         }) {
      const std::string marker = std::string("\"") + key + "\": ";
      const std::string bad = replace_json_number_after(valid_json, marker, value);
      expect_throws_config_error(
          [&]() {
            (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                      o2_hash);
          },
          std::string("N4: nonzero ") + key);
    }
    const std::string bad_semantics = replace_once(
        valid_json,
        R"("o2_closure_semantics": "terminal_end_of_step_positive_delivery_feasible_strict_zero_clip_mass_closed")",
        R"("o2_closure_semantics": "internal_negative_excursions_zero")");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_semantics, yield_c,
                                                    acid_en, o2_hash);
        },
        "N4: wrong o2_closure_semantics");
  }

  // N5: max_all_species_clip_to_flux_ratio > 1e-4 MUST throw.
  {
    const std::string bad = replace_once(
        valid_json, R"("max_all_species_clip_to_flux_ratio": 1.0e-6)",
        R"("max_all_species_clip_to_flux_ratio": 2.0e-4)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N5: max_all_species_clip_to_flux_ratio > 1e-4");
  }

  // N6: wave_f0_signed_pass == false MUST throw.
  {
    const std::string bad = replace_once(
        valid_json, R"("wave_f0_signed_pass": true)",
        R"("wave_f0_signed_pass": false)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N6: wave_f0_signed_pass == false");
  }

  // N7: mutable/invalid ecr_archival_tag MUST throw.
  {
    const std::string bad = replace_once(
        valid_json,
        R"("ecr_archival_tag": "campaign-stage1-prb1-2abbf8d3-20261220")",
        R"("ecr_archival_tag": "latest")");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en,
                                                    o2_hash);
        },
        "N7: mutable ecr_archival_tag");
  }

  // N8: seeds_per_point < 10 or KnotStat.n < 10 MUST throw.
  {
    const std::string bad_prov = replace_once(
        valid_json, R"("seeds_per_point": 10)", R"("seeds_per_point": 5)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_prov, yield_c, acid_en,
                                                    o2_hash);
        },
        "N8a: seeds_per_point < 10");

    const std::string bad_knot =
        replace_once(valid_json, R"("n_seeds": 10)", R"("n_seeds": 9)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_knot, yield_c, acid_en,
                                                    o2_hash);
        },
        "N8b: knot n_seeds < 10");
  }

  // N9: held-out validation midpoint error > 15% or missing midpoint MUST throw.
  {
    const std::string bad_err = replace_once(
        valid_json, R"("pass_interpolation_gate": true)",
        R"("pass_interpolation_gate": false)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_err, yield_c, acid_en,
                                                    o2_hash);
        },
        "N9a: held-out validation gate failed");

    const std::string bad_mid = replace_once(
        valid_json, R"("supply_mult": 1.41)", R"("supply_mult": 1.42)");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_mid, yield_c, acid_en,
                                                    o2_hash);
        },
        "N9b: missing required held-out midpoint 1.41");
  }

  // N10: runtime provenance pin mismatches (yield_carbon, acid_inhibition,
  // oxygen_preset_hash) MUST throw.
  expect_throws_config_error(
      [&]() {
        (void)PatchTableV2::load_from_json_string(valid_json, 3.17, acid_en,
                                                  o2_hash);
      },
      "N10a: yield_carbon_mol_per_kg mismatch");
  expect_throws_config_error(
      [&]() {
        (void)PatchTableV2::load_from_json_string(valid_json, yield_c, true,
                                                  o2_hash);
      },
      "N10b: acid_inhibition_enabled mismatch");
  expect_throws_config_error(
      [&]() {
        (void)PatchTableV2::load_from_json_string(valid_json, yield_c, acid_en,
                                                  "deadbeef00000000");
      },
      "N10c: oxygen_preset_hash mismatch");

  // N11: Quarantined T_unit_patch defaults MUST be NaN / Unset and fail closed.
  {
    PatchTableEntryV2 default_entry;
    assert(std::isnan(default_entry.T_unit_patch_mol_m3));
    ColicinKernelDefaultsV2 default_col;
    assert(std::isnan(default_col.T_unit_patch_mol_m3));
    assert(!default_col.has_t_unit_patch());

    const PatchTableV2 ref_table = PatchTableV2::make_reference_default_for_tests();
    PatchTableEntryV2 nan_entry = ref_table.lookup(
        1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::ExposedDistal);
    nan_entry.T_unit_patch_mol_m3 = std::numeric_limits<double>::quiet_NaN();
    expect_throws_config_error(
        [&]() {
          (void)ref_table.compute_colicin_kill_rate_per_s(
              nan_entry, ReceptorType::BtuB, 0.5, 1.0e5, 1.0e-9, 0.5);
        },
        "N11a: compute_colicin_kill_rate_per_s with NaN T_unit_patch");

    const std::string bad_tunit = replace_once(
        valid_json,
        R"("t_unit_recalibration_status": "PENDING_POST_TRACK_D_RECALIBRATION")",
        R"("t_unit_recalibration_status": "INVALID_STATUS")");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_tunit, yield_c, acid_en,
                                                    o2_hash);
        },
        "N11b: invalid t_unit_recalibration_status");

    const std::string bad_schema = replace_once(
        valid_json, R"("schema_version": "2.0.0")",
        R"("schema_version": "1.0.0")");
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(bad_schema, yield_c, acid_en,
                                                    o2_hash);
        },
        "N11c: schema_version != 2.0.0");
  }

  // N12: Legacy v1 30-entry JSON MUST be rejected by default, and accepted ONLY
  // with explicit allow_legacy_v1_schema=true.
  {
    const std::string v1_json = PatchTableV2::make_legacy_v1_json_for_tests();
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(
              v1_json, yield_c, acid_en, o2_hash, false, false);
        },
        "N12a: legacy v1 rejected when allow_legacy_v1_schema=false");

    const PatchTableV2 v1_loaded = PatchTableV2::load_from_json_string(
        v1_json, yield_c, acid_en, o2_hash, false, true);
    assert(v1_loaded.provenance().is_legacy_v1);
    assert(!v1_loaded.is_schema_v2());
    assert(v1_loaded.entry_count() == 30);
    assert(v1_loaded.provenance().oxygen_preset_hash ==
           PatchTableV2::kLegacyV1OxygenPresetHash);

    const std::string v1_new_hash = replace_once(
        v1_json,
        std::string(PatchTableV2::kLegacyV1OxygenPresetHash),
        std::string(PatchTableV2::kReferenceOxygenPresetHash));
    expect_throws_config_error(
        [&]() {
          (void)PatchTableV2::load_from_json_string(
              v1_new_hash, yield_c, acid_en, o2_hash, false, true);
        },
        "N12b: authentic legacy tables must keep the historical oxygen hash");

    auto strip_iqr_lines = [](std::string text) {
      std::string out;
      out.reserve(text.size());
      std::size_t start = 0;
      while (start < text.size()) {
        const std::size_t nl = text.find('\n', start);
        const std::string_view line(
            text.data() + start,
            (nl == std::string::npos ? text.size() : nl) - start);
        if (line.find("K_inner_iqr_") == std::string_view::npos &&
            line.find("K_outer_iqr_") == std::string_view::npos) {
          out.append(line);
          if (nl != std::string::npos) out.push_back('\n');
        }
        if (nl == std::string::npos) break;
        start = nl + 1;
      }
      return out;
    };
    std::string v1_optional = strip_iqr_lines(v1_json);
    v1_optional = replace_all(v1_optional, R"("outer_thickness_um": 30)",
                              R"("outer_thickness_um": 0)");
    v1_optional = replace_all(v1_optional, R"("outer_thickness_um": 50)",
                              R"("outer_thickness_um": 0)");
    const PatchTableV2 v1_compat = PatchTableV2::load_from_json_string(
        v1_optional, yield_c, acid_en, o2_hash, false, true);
    assert(v1_compat.entry_count() == 30);
    const PatchTableEntryV2 compat_entry = v1_compat.lookup(
        1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
    assert(compat_entry.outer_thickness_um == 0.0);

    // Explicit allow_unverified_legacy=true permits runtime pin override only.
    const PatchTableV2 legacy_pin_ok = PatchTableV2::load_from_json_string(
        valid_json, 2.50, true, "legacy0000000000", true, false);
    assert(legacy_pin_ok.entry_count() == 60);
  }

  std::cout << "[PASS] FailClosedNegativeGatesN1ToN12\n";
}

void test_sample_mc_replicate_determinism_and_moments() {
  const PatchTableV2 base = PatchTableV2::make_reference_default_for_tests();
  const auto o2 = OxygenRegime::TissueRobinAntibiotic;
  const auto st = GeometryStratum::ExposedProximal;

  // Deterministic reproducibility for same seed, distinct draws for different seeds.
  const PatchTableV2 rep_a = base.sample_mc_replicate(12345ULL);
  const PatchTableV2 rep_b = base.sample_mc_replicate(12345ULL);
  const PatchTableV2 rep_c = base.sample_mc_replicate(67890ULL);

  const PatchTableEntryV2 ea = rep_a.lookup(1.0, o2, st);
  const PatchTableEntryV2 eb = rep_b.lookup(1.0, o2, st);
  const PatchTableEntryV2 ec = rep_c.lookup(1.0, o2, st);
  assert(ea.K_outer_per_mm2 == eb.K_outer_per_mm2);
  assert(ea.mu_eff_outer_per_s == eb.mu_eff_outer_per_s);
  assert(ea.K_outer_per_mm2 != ec.K_outer_per_mm2);

  // Moment recovery across M = 250 independent replicates.
  const PatchTableEntryV2 base_e = base.lookup(1.0, o2, st);
  const double target_mean = base_e.k_micro_per_mm2_stat.mean;
  const double target_sd = base_e.k_micro_per_mm2_stat.sd;
  assert(target_mean > 0.0 && target_sd > 0.0);

  constexpr int kReps = 250;
  std::vector<double> draws;
  draws.reserve(kReps);
  double sum = 0.0;
  for (int i = 0; i < kReps; ++i) {
    const PatchTableV2 rep =
        base.sample_mc_replicate(20261201ULL + static_cast<uint64_t>(i) * 997ULL);
    const PatchTableEntryV2 e = rep.lookup(1.0, o2, st);
    assert(std::isfinite(e.K_outer_per_mm2) && e.K_outer_per_mm2 > 0.0);
    assert(std::isfinite(e.mu_eff_outer_per_s) && e.mu_eff_outer_per_s > 0.0);
    assert(e.K_outer_per_mm2 >= e.K_inner_per_mm2);  // INV-A2 preserved
    draws.push_back(e.K_outer_per_mm2);
    sum += e.K_outer_per_mm2;
  }
  const double emp_mean = sum / static_cast<double>(kReps);
  double ss = 0.0;
  for (const double x : draws) {
    const double d = x - emp_mean;
    ss += d * d;
  }
  const double emp_sd = std::sqrt(ss / static_cast<double>(kReps - 1));
  const double mean_rel_err = std::abs(emp_mean - target_mean) / target_mean;
  const double sd_rel_err = std::abs(emp_sd - target_sd) / target_sd;
  assert(mean_rel_err < 0.05);
  assert(sd_rel_err < 0.20);

  std::cout << "[PASS] SampleMcReplicateDeterminismAndMoments (mean_rel_err="
            << mean_rel_err << ", sd_rel_err=" << sd_rel_err << ")\n";
}

void test_area_normalization_invariance() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests();
  const PatchTableEntryV2 entry = table.lookup(
      2.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::ExposedDistal);

  const double area_b4 = PatchTableV2::patch_area_mm2_from_meters(60e-6, 60e-6);
  assert(std::abs(area_b4 - 0.0036) < 1e-15);

  PatchTableEntryV2 shallow_copy = entry;
  shallow_copy.inner_thickness_um = 30.0;
  shallow_copy.outer_thickness_um = 30.0;
  PatchTableEntryV2 deep_copy = entry;
  deep_copy.inner_thickness_um = 100.0;
  deep_copy.outer_thickness_um = 50.0;

  const double cap_in_60 = capacity_inner_cells(shallow_copy, area_b4);
  const double cap_in_150 = capacity_inner_cells(deep_copy, area_b4);
  const double cap_out_60 = capacity_outer_cells(shallow_copy, area_b4);
  const double cap_out_150 = capacity_outer_cells(deep_copy, area_b4);
  assert(std::abs(cap_in_60 - cap_in_150) < 1e-12);
  assert(std::abs(cap_out_60 - cap_out_150) < 1e-12);

  // Exact 25.0x scaling from B4 (60x60 um) to Layer-3 (300x300 um).
  const double area_l3 = PatchTableV2::patch_area_mm2_from_meters(300e-6, 300e-6);
  assert(std::abs(area_l3 - 0.09) < 1e-15);
  const double ratio_in = capacity_inner_cells(entry, area_l3) / cap_in_150;
  const double ratio_out = capacity_outer_cells(entry, area_l3) / cap_out_150;
  assert(std::abs(ratio_in - 25.0) < 1e-9);
  assert(std::abs(ratio_out - 25.0) < 1e-9);

  std::cout << "[PASS] AreaNormalizationInvariance (L3/B4 inner=" << ratio_in
            << "x, outer=" << ratio_out << "x)\n";
}

void test_log_linear_interpolation_and_bounds() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests();
  const auto o2 = OxygenRegime::TissueRobinAntibiotic;
  const auto geom = GeometryStratum::ExposedDistal;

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

  const PatchTableEntryV2 e_035 = table.lookup(0.35, o2, geom);
  const PatchTableEntryV2 e_150 = table.lookup(1.5, o2, geom);
  const PatchTableEntryV2 e_300 = table.lookup(3.0, o2, geom);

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

  const PatchTableEntryV2 e_low = table.lookup(0.01, o2, geom);
  const PatchTableEntryV2 e_zero = table.lookup(0.0, o2, geom);
  const PatchTableEntryV2 e_high = table.lookup(25.0, o2, geom);
  assert(std::abs(e_low.K_outer_per_mm2 - node_entries[0].K_outer_per_mm2) < 1e-12);
  assert(std::abs(e_zero.K_outer_per_mm2 - node_entries[0].K_outer_per_mm2) < 1e-12);
  assert(std::abs(e_high.K_outer_per_mm2 - node_entries[4].K_outer_per_mm2) < 1e-12);

  std::cout << "[PASS] LogLinearInterpolationAndBounds\n";
}

void test_ws2a_v2_receptor_kernel_and_unified_w_wash() {
  constexpr double kSyntheticTUnit = 3.0e-8;
  PatchTableV2 table =
      PatchTableV2::make_reference_default_for_tests(kSyntheticTUnit);
  // Exercise override_t_unit_patch as well.
  table.override_t_unit_patch(kSyntheticTUnit,
                              TUnitRecalibrationStatus::CalibratedPostTrackD);
  assert(table.colicin_defaults().t_unit_recalibration_status ==
         TUnitRecalibrationStatus::CalibratedPostTrackD);

  PatchTableEntryV2 ref_entry = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::ExposedDistal);
  ref_entry.k_clear_mucus_per_s = table.colicin_defaults().k_clear_ref_per_s;
  const double rho_saturated = 1.0e6 * ref_entry.rho_half_colicin_per_mm2;
  const double producer_frac = 0.5;

  struct KernelCase {
    ReceptorType receptor;
    double lig_nM;
    double hetero_factor;
    bool use_default_overlap;
  };
  static constexpr std::array<KernelCase, 6> kCases = {{
      {ReceptorType::BtuB, 0.001, 1.0, false},
      {ReceptorType::BtuB, 3.0, 1.0, false},
      {ReceptorType::BtuB, 44.3, 1.0, false},
      {ReceptorType::BtuB, 0.001, 0.33, true},
      {ReceptorType::CirA, 50.0, 1.0, false},
      {ReceptorType::FepA, 50.0, 1.0, false},
  }};

  for (const double r_out : {0.0, 0.25, 0.50, 0.75, 1.0}) {
    for (const auto& c : kCases) {
      const double lig_mol_m3 = c.lig_nM * 1.0e-6;
      const double k_kill_per_s =
          c.use_default_overlap
              ? table.compute_colicin_kill_rate_per_s(
                    ref_entry, c.receptor, producer_frac, rho_saturated,
                    lig_mol_m3, r_out)
              : table.compute_colicin_kill_rate_per_s(
                    ref_entry, c.receptor, producer_frac, rho_saturated,
                    lig_mol_m3, r_out, c.hetero_factor);

      // Exact analytical check including locked w_wash = 0.75.
      const auto& rp = table.colicin_defaults().receptors[static_cast<std::size_t>(
          gutibm::to_underlying(c.receptor))];
      const double k_clear_eff =
          ref_entry.k_clear_mucus_per_s * (1.0 - 0.75 * r_out);
      const double t_eff = kSyntheticTUnit * producer_frac *
                           (table.colicin_defaults().k_clear_ref_per_s / k_clear_eff);
      const double l_eff = lig_mol_m3 * rp.ligand_scale;
      const double theta =
          (t_eff / rp.kd_tox_mol_m3) /
          (1.0 + t_eff / rp.kd_tox_mol_m3 + l_eff / rp.kd_lig_mol_m3);
      const double h_rho =
          (rho_saturated * rho_saturated) /
          (rho_saturated * rho_saturated +
           ref_entry.rho_half_colicin_per_mm2 * ref_entry.rho_half_colicin_per_mm2);
      const double analytical = rp.kill_rate_per_s * theta * c.hetero_factor * h_rho;
      const double rel_err = std::abs(k_kill_per_s - analytical) / analytical;
      assert(rel_err < 1e-12);
    }
  }

  // Verify Hill density gate (h = 2.0): suppresses sparse, saturates dense.
  const double rho_half = ref_entry.rho_half_colicin_per_mm2;
  const double k_sparse = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, 0.05 * rho_half, 1.0e-9, 0.0, 1.0);
  const double k_half = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, rho_half, 1.0e-9, 0.0, 1.0);
  const double k_dense = table.compute_colicin_kill_rate_per_s(
      ref_entry, ReceptorType::BtuB, 0.5, 100.0 * rho_half, 1.0e-9, 0.0, 1.0);
  assert(k_sparse < 0.01 * k_dense);
  assert(std::abs((k_half / k_dense) - 0.5) < 1e-3);

  std::cout << "[PASS] WS2Av2ReceptorKernelAndUnifiedWWash\n";
}

void test_heldout_zero_mean_and_inv_a2_recompute() {
  const std::string valid_json = PatchTableV2::make_reference_json_for_tests();
  const double yield_c = PatchTableV2::kReferenceYieldCarbon;
  const bool acid_en = PatchTableV2::kReferenceAcidInhibition;
  const std::string_view o2_hash = PatchTableV2::kReferenceOxygenPresetHash;

  const std::string zero_obs = replace_json_number_after(
      valid_json, R"("observed_k_micro_per_mm2": {"mean": )", "0.0");
  expect_throws_config_error(
      [&]() {
        (void)PatchTableV2::load_from_json_string(zero_obs, yield_c, acid_en,
                                                  o2_hash);
      },
      "held-out zero observation with a positive prediction must fail");

  const std::size_t crypt_pos = valid_json.find(R"("stratum": "Crypt")");
  assert(crypt_pos != std::string::npos);
  std::string crypt_suffix = valid_json.substr(crypt_pos);
  crypt_suffix = replace_json_number_after(
      crypt_suffix, R"("k_micro_per_mm2": {"mean": )", "9.0e5");
  const std::string inverted = valid_json.substr(0, crypt_pos) + crypt_suffix;
  expect_throws_config_error(
      [&]() {
        (void)PatchTableV2::load_from_json_string(inverted, yield_c, acid_en,
                                                  o2_hash);
      },
      "INV-A2 must reject exposed K_micro below Crypt even if the summary passes");

  std::cout << "[PASS] HeldoutZeroMeanAndInvA2Recompute\n";
}

}  // namespace

void test_measured_colicin_t_unit_survives_override() {
  constexpr double kMeasuredTUnit = 7.5e-9;
  constexpr double kInjectedTUnit = 3.0e-8;
  std::string json = PatchTableV2::make_reference_json_for_tests(kInjectedTUnit);
  // Inject a validated measured colicin_t_unit knotStat into the very first
  // knot (strata iteration order: anoxic x Crypt, supply 0.25).
  static_assert(kMeasuredTUnit == 7.5e-9);
  const std::string measured_stat =
      R"(          "colicin_t_unit_mol_m3": {"mean": 7.5e-9, "sd": 1.0e-9, "n": 10},)"
      "\n"
      R"(          "negative_o2_excursions": 0)";
  json = replace_once(json, R"(          "negative_o2_excursions": 0)",
                      measured_stat);
  PatchTableV2 table = PatchTableV2::load_from_json_string(
      json, PatchTableV2::kReferenceYieldCarbon,
      PatchTableV2::kReferenceAcidInhibition,
      PatchTableV2::kReferenceOxygenPresetHash);

  // At load, the measured knot initializes T_unit from its measured stat and
  // unmeasured knots in the same (stratum, oxygen_regime) clamp monotonically
  // to the nearest measured knot.
  const PatchTableEntryV2 measured_before = table.lookup(
      0.25, OxygenRegime::Anoxic, GeometryStratum::Crypt);
  assert(std::abs(measured_before.T_unit_patch_mol_m3 - kMeasuredTUnit) <
         1e-12 * kMeasuredTUnit);
  const PatchTableEntryV2 clamped_before = table.lookup(
      1.0, OxygenRegime::Anoxic, GeometryStratum::Crypt);
  assert(std::abs(clamped_before.T_unit_patch_mol_m3 - kMeasuredTUnit) <
         1e-12 * kMeasuredTUnit);

  // The mandatory config injection must not clobber the measured knot or
  // introduce a discontinuous jump inside a regime with measured knots,
  // while regimes with zero measured knots still receive the injected global
  // scalar fallback.
  table.override_t_unit_patch(kInjectedTUnit,
                              TUnitRecalibrationStatus::CalibratedPostTrackD);
  const PatchTableEntryV2 measured_after = table.lookup(
      0.25, OxygenRegime::Anoxic, GeometryStratum::Crypt);
  assert(std::abs(measured_after.T_unit_patch_mol_m3 - kMeasuredTUnit) <
         1e-12 * kMeasuredTUnit);
  const PatchTableEntryV2 clamped_after = table.lookup(
      1.0, OxygenRegime::Anoxic, GeometryStratum::Crypt);
  assert(std::abs(clamped_after.T_unit_patch_mol_m3 - kMeasuredTUnit) <
         1e-12 * kMeasuredTUnit);
  const PatchTableEntryV2 fallback_regime_after = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
  assert(std::abs(fallback_regime_after.T_unit_patch_mol_m3 - kInjectedTUnit) <
         1e-12 * kInjectedTUnit);
  assert(table.colicin_defaults().T_unit_patch_mol_m3 == kInjectedTUnit);
  assert(table.has_measured_colicin_t_unit(GeometryStratum::Crypt,
                                           OxygenRegime::Anoxic));
  assert(!table.has_measured_colicin_t_unit(GeometryStratum::Crypt,
                                            OxygenRegime::TissueRobinHealthy));
  assert(!table.has_measured_colicin_t_unit(GeometryStratum::ExposedProximal,
                                            OxygenRegime::Anoxic));
  std::cout << "[PASS] MeasuredColicinTUnitSurvivesOverride\n";
}

void test_monotone_nearest_measured_knot_clamping_and_wave_f4_status() {
  constexpr double kFallbackTUnit = 1.4370106621732902e-8;
  constexpr double kS05 = 6.142037688e-9;
  constexpr double kS10 = 1.065262187e-8;
  constexpr double kS20 = 1.690133826e-8;
  std::string json = PatchTableV2::make_reference_json_for_tests(kFallbackTUnit);

  // Switch prophage_recalibration_status to CALIBRATED_POST_WAVE_F4 and attach
  // biosafety_scope_boundaries at root to validate Schema v2 / C++ alignment.
  json = replace_once(
      json,
      R"("prophage_recalibration_status": "PENDING_POST_FIXPROPHAGE_RECALIBRATION")",
      R"("prophage_recalibration_status": "CALIBRATED_POST_WAVE_F4")");
  const std::size_t last_brace = json.rfind('}');
  assert(last_brace != std::string::npos);
  json.insert(
      last_brace,
      R"(,
  "biosafety_scope_boundaries": {
    "conjugation_modeled": 0,
    "transduction_modeled": false,
    "orthogonal_kill_switch_required": true
  }
)");

  // Inject measured colicin_t_unit_mol_m3 knots at s in {0.5, 1.0, 2.0} inside
  // the (Crypt, tissue_robin_healthy_dtn) block only.
  const std::size_t block_pos = json.find(R"("oxygen_regime": "tissue_robin_healthy_dtn")");
  assert(block_pos != std::string::npos);
  auto inject_measured_knot = [&](double supply_mult, const char* mean_literal,
                                  const char* sd_literal) {
    std::ostringstream needle;
    needle << R"("supply_mult": )" << supply_mult;
    const std::size_t knot_pos = json.find(needle.str(), block_pos);
    assert(knot_pos != std::string::npos);
    const std::string neg_anchor = R"(          "negative_o2_excursions": 0)";
    const std::size_t neg_pos = json.find(neg_anchor, knot_pos);
    assert(neg_pos != std::string::npos);
    std::ostringstream replacement;
    replacement << R"(          "colicin_t_unit_mol_m3": {"mean": )" << mean_literal
                << R"(, "sd": )" << sd_literal << R"(, "n": 10},)" << "\n"
                << neg_anchor;
    json.replace(neg_pos, neg_anchor.size(), replacement.str());
  };
  inject_measured_knot(0.5, "6.142037688e-9", "1.081151951e-9");
  inject_measured_knot(1.0, "1.065262187e-8", "1.169498779e-9");
  inject_measured_knot(2.0, "1.690133826e-8", "2.719555176e-9");

  PatchTableV2 table = PatchTableV2::load_from_json_string(
      json, PatchTableV2::kReferenceYieldCarbon,
      PatchTableV2::kReferenceAcidInhibition,
      PatchTableV2::kReferenceOxygenPresetHash);

  assert(table.colicin_defaults().prophage_recalibration_status ==
         gutibm::interfaces_v2::ProphageRecalibrationStatus::CalibratedPostWaveF4);
  assert(table.biosafety_scope_boundaries().has_value());
  assert(table.biosafety_scope_boundaries()->conjugation_modeled == 0);
  assert(!table.biosafety_scope_boundaries()->transduction_modeled);
  assert(table.biosafety_scope_boundaries()->orthogonal_kill_switch_required);

  // Verify monotone nearest-measured-knot clamping: zero inversions over
  // s in [0.25, 4.0], no 2.34x upward jump at s = 0.25, and exact-knot stat
  // preservation at s = 0.5 while unmeasured boundary s = 0.25 keeps nullopt.
  const PatchTableEntryV2 e_025 = table.lookup(
      0.25, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
  const PatchTableEntryV2 e_050 = table.lookup(
      0.5, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
  const PatchTableEntryV2 e_100 = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
  const PatchTableEntryV2 e_200 = table.lookup(
      2.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);
  const PatchTableEntryV2 e_400 = table.lookup(
      4.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::Crypt);

  assert(std::abs(e_025.T_unit_patch_mol_m3 - kS05) < 1e-12 * kS05);
  assert(!e_025.colicin_t_unit_stat.has_value());
  assert(std::abs(e_050.T_unit_patch_mol_m3 - kS05) < 1e-12 * kS05);
  assert(e_050.colicin_t_unit_stat.has_value());
  assert(std::abs(e_100.T_unit_patch_mol_m3 - kS10) < 1e-12 * kS10);
  assert(std::abs(e_200.T_unit_patch_mol_m3 - kS20) < 1e-12 * kS20);
  assert(std::abs(e_400.T_unit_patch_mol_m3 - kS20) < 1e-12 * kS20);
  assert(!e_400.colicin_t_unit_stat.has_value());

  int inversions = 0;
  double prev_t = -1.0;
  for (int i = 0; i <= 100; ++i) {
    const double frac = static_cast<double>(i) / 100.0;
    const double s = 0.25 * std::pow(16.0, frac);  // 0.25 .. 4.0 log-spaced
    const double t = table
                         .lookup(s, OxygenRegime::TissueRobinHealthy,
                                 GeometryStratum::Crypt)
                         .T_unit_patch_mol_m3;
    if (prev_t > 0.0 && t + 1e-18 < prev_t) {
      ++inversions;
    }
    prev_t = t;
  }
  assert(inversions == 0);

  // Oxygen regimes with zero measured colicin knots retain clean scalar
  // fallback across the full supply axis.
  const double parsed_fallback = table.colicin_defaults().T_unit_patch_mol_m3;
  assert(std::abs(parsed_fallback - kFallbackTUnit) < 1e-5 * kFallbackTUnit);
  for (const OxygenRegime fallback_o2 :
       {OxygenRegime::Anoxic, OxygenRegime::TissueRobinAntibiotic,
        OxygenRegime::TissueRobinInflamed}) {
    for (const double s : {0.25, 0.5, 1.0, 2.0, 4.0}) {
      const double t =
          table.lookup(s, fallback_o2, GeometryStratum::Crypt).T_unit_patch_mol_m3;
      assert(std::abs(t - parsed_fallback) < 1e-12 * parsed_fallback);
    }
  }

  // Monte Carlo replicate preserves nearest-measured-knot boundary clamping.
  const PatchTableV2 rep = table.sample_mc_replicate(42ULL);
  const double rep_025 = rep.lookup(0.25, OxygenRegime::TissueRobinHealthy,
                                    GeometryStratum::Crypt)
                             .T_unit_patch_mol_m3;
  const double rep_050 = rep.lookup(0.5, OxygenRegime::TissueRobinHealthy,
                                    GeometryStratum::Crypt)
                             .T_unit_patch_mol_m3;
  const double rep_200 = rep.lookup(2.0, OxygenRegime::TissueRobinHealthy,
                                    GeometryStratum::Crypt)
                             .T_unit_patch_mol_m3;
  const double rep_400 = rep.lookup(4.0, OxygenRegime::TissueRobinHealthy,
                                    GeometryStratum::Crypt)
                             .T_unit_patch_mol_m3;
  assert(std::abs(rep_025 - rep_050) < 1e-12 * rep_050);
  assert(std::abs(rep_400 - rep_200) < 1e-12 * rep_200);

  // When running from the source tree, also load and verify the canonical
  // promoted data/patch_table_v2_locked.json directly.
  const std::filesystem::path locked_path =
      std::filesystem::path(__FILE__).parent_path().parent_path() / "data" /
      "patch_table_v2_locked.json";
  if (std::filesystem::exists(locked_path)) {
    const PatchTableV2 locked = PatchTableV2::load_and_verify(
        locked_path.string(), PatchTableV2::kReferenceYieldCarbon,
        /*runtime_acid_inhibition_enabled=*/false,
        PatchTableV2::kReferenceOxygenPresetHash);
    assert(locked.colicin_defaults().prophage_recalibration_status ==
           gutibm::interfaces_v2::ProphageRecalibrationStatus::CalibratedPostWaveF4);
    assert(locked.biosafety_scope_boundaries().has_value());
    assert(locked.biosafety_scope_boundaries()->conjugation_modeled == 0);
    assert(!locked.biosafety_scope_boundaries()->transduction_modeled);
    assert(locked.biosafety_scope_boundaries()->orthogonal_kill_switch_required);
    assert(locked.provenance().split_campaign_provenance.has_value());
    const auto& split = *locked.provenance().split_campaign_provenance;
    assert(split.demographic_knots.release_version == "v2.1.0");
    assert(split.colicin_kernel_knots.release_version == "v2.1.1");
    assert(split.minimum_compatible_release == "v2.1.3");
    assert(split.superseded_locked_table_sha256 ==
           "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5");
    assert(split.coupled_takeover_revalidation_status ==
           "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE");
    assert(!split.note.empty());
    for (const GeometryStratum st :
         {GeometryStratum::Crypt, GeometryStratum::ExposedProximal,
          GeometryStratum::ExposedDistal}) {
      assert(locked.has_measured_colicin_t_unit(
          st, OxygenRegime::TissueRobinHealthy));
      assert(!locked.has_measured_colicin_t_unit(st, OxygenRegime::Anoxic));
      double prev_locked_t = -1.0;
      for (int i = 0; i <= 100; ++i) {
        const double s = 0.25 * std::pow(16.0, static_cast<double>(i) / 100.0);
        const double t =
            locked.lookup(s, OxygenRegime::TissueRobinHealthy, st)
                .T_unit_patch_mol_m3;
        if (prev_locked_t > 0.0) {
          assert(t + 1e-18 >= prev_locked_t);
        }
        prev_locked_t = t;
      }
    }
  }

  std::cout << "[PASS] MonotoneNearestMeasuredKnotClampingAndWaveF4Status\n";
}

void test_split_campaign_compatibility_and_revalidation_gates() {
  const double yield_c = PatchTableV2::kReferenceYieldCarbon;
  const bool acid_en = PatchTableV2::kReferenceAcidInhibition;
  const std::string_view o2_hash = PatchTableV2::kReferenceOxygenPresetHash;
  const std::string base = PatchTableV2::make_reference_json_for_tests();

  auto with_split = [&](std::string_view split_body) {
    const std::string anchor = R"("wave_f0_signed_pass": true)";
    return replace_once(
        base, anchor,
        std::string(anchor) + ",\n    \"split_campaign_provenance\": {\n" +
            std::string(split_body) + "\n    }");
  };

  const std::string valid_split_body = R"(      "demographic_knots": {
        "release_version": "v2.1.0",
        "ecr_archival_tag": "release-v2.1.0-40da7e09",
        "gutibm_git_sha": "40da7e096649084341a703ed917a0b04020e4e3e",
        "generated_utc": "2026-12-31T11:13:11Z",
        "scope": "demographic_knots"
      },
      "colicin_kernel_knots": {
        "release_version": "v2.1.1",
        "ecr_archival_tag": "release-v2.1.1-f648ea04",
        "gutibm_git_sha": "f648ea04f547204bc5cf92feb8d85fbc8e4a1018",
        "generated_utc": "2027-01-01T04:28:58Z",
        "scope": "colicin_kernel_knots"
      },
      "minimum_compatible_release": "v2.1.3",
      "superseded_locked_table_sha256": "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5",
      "coupled_takeover_revalidation_status": "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE",
      "note": "Legacy v2.1.0/v2.1.1 replay pins superseded_locked_table_sha256; v2.1.3+ uses promoted table.")";

  const std::string valid_json = with_split(valid_split_body);
  const PatchTableV2 loaded =
      PatchTableV2::load_from_json_string(valid_json, yield_c, acid_en, o2_hash);
  assert(loaded.provenance().split_campaign_provenance.has_value());
  assert(loaded.provenance().split_campaign_provenance->minimum_compatible_release ==
         "v2.1.3");
  assert(loaded.provenance().split_campaign_provenance->superseded_locked_table_sha256 ==
         "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5");
  assert(loaded.provenance()
             .split_campaign_provenance->coupled_takeover_revalidation_status ==
         "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE");

  // Also accepts VALIDATED_FOR_PROMOTED_TABLE once revalidation completes.
  const std::string validated_json = replace_once(
      valid_json,
      R"("coupled_takeover_revalidation_status": "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE")",
      R"("coupled_takeover_revalidation_status": "VALIDATED_FOR_PROMOTED_TABLE")");
  const PatchTableV2 validated_tbl =
      PatchTableV2::load_from_json_string(validated_json, yield_c, acid_en, o2_hash);
  assert(validated_tbl.provenance()
             .split_campaign_provenance->coupled_takeover_revalidation_status ==
         "VALIDATED_FOR_PROMOTED_TABLE");

  // Malformed minimum_compatible_release MUST throw.
  expect_throws_config_error(
      [&]() {
        const std::string bad = replace_once(
            valid_json, R"("minimum_compatible_release": "v2.1.3")",
            R"("minimum_compatible_release": "2.1.3")");
        (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en, o2_hash);
      },
      "invalid minimum_compatible_release");

  // Non-64-hex superseded_locked_table_sha256 MUST throw.
  expect_throws_config_error(
      [&]() {
        const std::string bad = replace_once(
            valid_json,
            R"("superseded_locked_table_sha256": "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5")",
            R"("superseded_locked_table_sha256": "cfa61502")");
        (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en, o2_hash);
      },
      "short superseded_locked_table_sha256");

  // Invalid coupled_takeover_revalidation_status MUST throw.
  expect_throws_config_error(
      [&]() {
        const std::string bad = replace_once(
            valid_json,
            R"("coupled_takeover_revalidation_status": "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE")",
            R"("coupled_takeover_revalidation_status": "INHERITED_FROM_V2_1_0")");
        (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en, o2_hash);
      },
      "invalid coupled_takeover_revalidation_status");

  // Missing required compatibility/revalidation keys MUST throw.
  for (const std::string_view line_to_remove : {
           std::string_view{R"(      "minimum_compatible_release": "v2.1.3",)" "\n"},
           std::string_view{
               R"(      "superseded_locked_table_sha256": "cfa61502e0c49368d420007cbcb2b5f58bd4b1dbdfab4c290221362b64c71ac5",)"
               "\n"},
           std::string_view{
               R"(      "coupled_takeover_revalidation_status": "REQUIRED_FOR_V2_1_3_PROMOTED_TABLE",)"
               "\n"},
       }) {
    expect_throws_config_error(
        [&]() {
          const std::string bad = replace_once(valid_json, line_to_remove, "");
          (void)PatchTableV2::load_from_json_string(bad, yield_c, acid_en, o2_hash);
        },
        "missing required split_campaign_provenance key");
  }

  std::cout << "[PASS] SplitCampaignCompatibilityAndRevalidationGates\n";
}

int main(int argc, char** argv) {
  if (argc == 3 && std::string_view(argv[1]) == "--write-reference-json") {
    std::ofstream out(argv[2], std::ios::out | std::ios::binary);
    if (!out) {
      std::cerr << "cannot open reference JSON output: " << argv[2] << "\n";
      return 1;
    }
    out << PatchTableV2::make_reference_json_for_tests();
    return out ? 0 : 1;
  }
  test_schema_v2_positive_load_and_4x3_grid();
  test_fail_closed_negative_gates_n1_to_n12();
  test_sample_mc_replicate_determinism_and_moments();
  test_area_normalization_invariance();
  test_log_linear_interpolation_and_bounds();
  test_ws2a_v2_receptor_kernel_and_unified_w_wash();
  test_heldout_zero_mean_and_inv_a2_recompute();
  test_measured_colicin_t_unit_survives_override();
  test_monotone_nearest_measured_knot_clamping_and_wave_f4_status();
  test_split_campaign_compatibility_and_revalidation_gates();
  std::cout << "All PatchTableV2 tests passed.\n";
  return 0;
}
