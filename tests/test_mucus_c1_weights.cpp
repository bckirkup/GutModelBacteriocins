/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B1):
   Dedicated unit tests for INTERFACES_V2 locked C^1 mucus barrier weights,
   MucusSegment & PatchTableV2 cross-file weight parity, C^1 derivative
   continuity across r_out = 0.50, dual-regime FocalExitScaling, and
   quarantined NaN calibration defaults.
   ----------------------------------------------------------------------- */

#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "patch_table_v2.h"
#include "segment.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string_view>

using gutibm::ConfigError;
using gutibm::InputParser;
using gutibm::MucusSegment;
using gutibm::PatchType;
using gutibm::Real;
using gutibm::SimulationConfig;
using gutibm::interfaces_v2::FocalExitScaling;
using gutibm::interfaces_v2::MicroColonyCouplingMode;
using gutibm::interfaces_v2::MucusBarrierConfig;
using gutibm::interfaces_v2::MucosalPhMode;
using gutibm::interfaces_v2::ProphageRecalibrationStatus;
using gutibm::interfaces_v2::PurgeProtocol;
using gutibm::interfaces_v2::QuarantinedCalibrationDefaults;
using gutibm::interfaces_v2::TUnitRecalibrationStatus;
using gutibm::interfaces_v2::compute_focal_exit_scaling;
using gutibm::interfaces_v2::kLockedC1MucusWeights;
using gutibm::layer2::GeometryStratum;
using gutibm::layer2::OxygenRegime;
using gutibm::layer2::PatchTableEntryV2;
using gutibm::layer2::PatchTableV2;
using gutibm::layer2::ReceptorType;

namespace {

template <typename Fn>
void expect_config_error(Fn&& fn, std::string_view label) {
  bool caught = false;
  try {
    fn();
  } catch (const ConfigError&) {
    caught = true;
  }
  if (!caught) {
    std::cerr << "FAIL: expected ConfigError for " << label << "\n";
    assert(false);
  }
}

SimulationConfig make_mucus_test_config(Real r_out) {
  SimulationConfig cfg = InputParser::default_config();
  cfg.layer2.enabled = true;
  cfg.layer2.n_patches = 4;
  cfg.layer2.inner_penetration = 0.5;
  cfg.layer2.outer_retention = r_out;
  // Choose sub-unity bases so reattach & establish stay strictly below 1.0
  // across r_out in [0, 1] and expose the exact linear amplification slope.
  cfg.layer2.reattach_prob_per_transit = 0.05;
  cfg.layer2.establish_prob_single = 0.25;
  cfg.layer2.agent_loss_fraction = 0.40;
  cfg.layer2.exposed_proximal = {0.5, 0.50, 2.8e-5, 1.0};
  cfg.layer2.exposed_distal = {0.5, 0.60, 5.6e-5, 1.0};
  cfg.layer2.crypt = {0.0, 0.10, 5.6e-6, 1.0};
  return cfg;
}

void test_locked_c1_constants_and_dynamic_range() {
  const MucusBarrierConfig& w = kLockedC1MucusWeights;
  assert(w.is_valid());
  assert(std::abs(w.w_disrupt - 0.80) < 1e-15);
  assert(std::abs(w.w_entrainment - 0.85) < 1e-15);
  assert(std::abs(w.w_wash - 0.75) < 1e-15);
  assert(std::abs(w.w_pool_exit - 0.85) < 1e-15);
  assert(std::abs(w.pool_exit_floor - 0.15) < 1e-15);
  assert(std::abs(w.c_reattach_amp - 8.0) < 1e-15);
  assert(std::abs(w.c_establish_amp - 2.0) < 1e-15);

  // Total reseed-to-exit dynamic range at r_out=1 vs r_out=0 is (8*2)/0.15 = 106.6667x.
  const double dynamic_range =
      (w.reattach_amp_scale(1.0) * w.establish_amp_scale(1.0)) /
      w.pool_exit_scale(1.0);
  assert(std::abs(dynamic_range - (16.0 / 0.15)) < 1e-12);

  // Floor protection if custom w_pool_exit exceeds 1 - pool_exit_floor.
  MucusBarrierConfig floored = w;
  floored.w_pool_exit = 0.95;
  assert(std::abs(floored.pool_exit_scale(1.0) - 0.15) < 1e-15);

  std::cout << "[PASS] LockedC1ConstantsAndDynamicRange (dynamic_range="
            << dynamic_range << "x)\n";
}

void test_segment_six_channels_exact_and_c1_smooth() {
  static constexpr std::array<Real, 11> kGrid = {
      0.0, 0.10, 0.25, 0.45, 0.49, 0.50, 0.51, 0.55, 0.75, 0.90, 1.0};

  for (const Real r : kGrid) {
    const SimulationConfig cfg = make_mucus_test_config(r);
    MucusSegment seg;
    seg.init(cfg);
    assert(seg.has_decoupled_mucus());

    using enum PatchType;
    const Real exp_disrupt_prox =
        cfg.layer2.exposed_proximal.disruption_prob * (1.0 - 0.80 * r);
    const Real exp_disrupt_dist =
        cfg.layer2.exposed_distal.disruption_prob * (1.0 - 0.80 * r);
    const Real exp_entrain = cfg.layer2.agent_loss_fraction * (1.0 - 0.85 * r);
    const Real exp_wash_prox =
        cfg.layer2.exposed_proximal.single_cell_loss_per_s * (1.0 - 0.75 * r);
    const Real exp_wash_dist =
        cfg.layer2.exposed_distal.single_cell_loss_per_s * (1.0 - 0.75 * r);
    const Real exp_pool_exit = std::max<Real>(1.0 - 0.85 * r, 0.15);
    const Real exp_reattach =
        std::min<Real>(1.0, cfg.layer2.reattach_prob_per_transit * (1.0 + 7.0 * r));
    const Real exp_establish =
        std::min<Real>(1.0, cfg.layer2.establish_prob_single * (1.0 + 1.0 * r));

    assert(std::abs(seg.effective_disruption_prob(ExposedProximal) -
                    exp_disrupt_prox) < 1e-14);
    assert(std::abs(seg.effective_disruption_prob(ExposedDistal) -
                    exp_disrupt_dist) < 1e-14);
    assert(std::abs(seg.effective_agent_loss_fraction(ExposedProximal) -
                    exp_entrain) < 1e-14);
    assert(std::abs(seg.effective_agent_loss_fraction(ExposedDistal) -
                    exp_entrain) < 1e-14);
    assert(std::abs(seg.effective_single_cell_loss_per_s(ExposedProximal) -
                    exp_wash_prox) < 1e-14);
    assert(std::abs(seg.effective_single_cell_loss_per_s(ExposedDistal) -
                    exp_wash_dist) < 1e-14);
    assert(std::abs(seg.pool_exit_rate_scale() - exp_pool_exit) < 1e-14);
    assert(std::abs(seg.effective_reattach_prob_per_transit() - exp_reattach) < 1e-14);
    assert(std::abs(seg.effective_establish_prob_single() - exp_establish) < 1e-14);

    // Crypt stratum remains protected from exposed outer-mucus shear scaling.
    assert(std::abs(seg.effective_disruption_prob(Crypt) -
                    cfg.layer2.crypt.disruption_prob) < 1e-14);
    assert(std::abs(seg.effective_single_cell_loss_per_s(Crypt) -
                    cfg.layer2.crypt.single_cell_loss_per_s) < 1e-14);
    assert(std::abs(seg.effective_agent_loss_fraction(Crypt) -
                    cfg.layer2.agent_loss_fraction) < 1e-14);
  }

  // Verify C^1 derivative continuity across the former a = 0.50 kink.
  const Real h = 1.0e-3;
  const SimulationConfig cfg_lo = make_mucus_test_config(0.50 - h);
  const SimulationConfig cfg_mid = make_mucus_test_config(0.50);
  const SimulationConfig cfg_hi = make_mucus_test_config(0.50 + h);
  MucusSegment seg_lo;
  MucusSegment seg_mid;
  MucusSegment seg_hi;
  seg_lo.init(cfg_lo);
  seg_mid.init(cfg_mid);
  seg_hi.init(cfg_hi);

  auto check_c1 = [&](auto eval_fn, const char* name) {
    const Real d_left = (eval_fn(seg_mid) - eval_fn(seg_lo)) / h;
    const Real d_right = (eval_fn(seg_hi) - eval_fn(seg_mid)) / h;
    if (std::abs(d_right - d_left) >= 1e-10) {
      std::cerr << "FAIL: C^1 discontinuity in " << name << " (d_left="
                << d_left << ", d_right=" << d_right << ")\n";
      assert(false);
    }
  };

  using enum PatchType;
  check_c1([](const MucusSegment& s) {
    return s.effective_disruption_prob(ExposedProximal);
  }, "disrupt");
  check_c1([](const MucusSegment& s) {
    return s.effective_agent_loss_fraction(ExposedProximal);
  }, "entrainment");
  check_c1([](const MucusSegment& s) {
    return s.effective_single_cell_loss_per_s(ExposedProximal);
  }, "wash");
  check_c1([](const MucusSegment& s) { return s.pool_exit_rate_scale(); },
           "pool_exit");
  check_c1([](const MucusSegment& s) { return s.effective_reattach_prob_per_transit(); },
           "reattach");
  check_c1([](const MucusSegment& s) { return s.effective_establish_prob_single(); },
           "establish_single");

  std::cout << "[PASS] SegmentSixChannelsExactAndC1Smooth\n";
}

void test_patch_table_v2_wash_weight_parity() {
  const PatchTableV2 table = PatchTableV2::make_reference_default_for_tests(3.0e-8);
  const PatchTableEntryV2 entry = table.lookup(
      1.0, OxygenRegime::TissueRobinHealthy, GeometryStratum::ExposedProximal);
  const double rho_sat = 1.0e6 * entry.rho_half_colicin_per_mm2;

  // Compute k_kill at r_out = 0.0 and r_out = 0.8 and verify ratio matches
  // k_clear_eff(r) = k_clear * (1 - 0.75 * r) strictly (NOT legacy 0.70).
  const double r_test = 0.8;
  const double k_obs = table.compute_colicin_kill_rate_per_s(
      entry, ReceptorType::BtuB, 0.5, rho_sat, 1.0e-9, r_test, 1.0);

  const auto& rp = table.colicin_defaults().receptors[0];
  auto eval_with_w = [&](double w_wash) {
    const double k_clear_eff = entry.k_clear_mucus_per_s * (1.0 - w_wash * r_test);
    const double t_eff = entry.T_unit_patch_mol_m3 * 0.5 *
                         (table.colicin_defaults().k_clear_ref_per_s / k_clear_eff);
    const double l_eff = 1.0e-9 * rp.ligand_scale;
    const double theta =
        (t_eff / rp.kd_tox_mol_m3) /
        (1.0 + t_eff / rp.kd_tox_mol_m3 + l_eff / rp.kd_lig_mol_m3);
    const double h_rho =
        (rho_sat * rho_sat) /
        (rho_sat * rho_sat +
         entry.rho_half_colicin_per_mm2 * entry.rho_half_colicin_per_mm2);
    return rp.kill_rate_per_s * theta * h_rho;
  };

  const double k_w75 = eval_with_w(0.75);
  const double k_w70 = eval_with_w(0.70);
  assert(std::abs(k_obs - k_w75) / k_w75 < 1e-12);
  assert(std::abs(k_obs - k_w70) / k_w70 > 1e-2);

  std::cout << "[PASS] PatchTableV2WashWeightParity (w_wash=0.75 exact)\n";
}

void test_focal_exit_scaling_and_interfaces_v2_enums() {
  // Large-host regime: A_sim = 100 * 9e-8 = 9e-6 m^2 <= f_ecoli * A_region = 0.003 * 0.05 = 1.5e-4 m^2.
  const FocalExitScaling large =
      compute_focal_exit_scaling(0.003, 0.05, 9.0e-8, 100);
  assert(!large.small_host_regime);
  assert(large.n_active_patches == 100);
  const double expected_scale = (0.003 * 0.05) / (100.0 * 9.0e-8);
  assert(std::abs(large.exit_scale - expected_scale) < 1e-12);
  // Confirm zero arbitrary cap: exit_scale can exceed 100 if A_region is large.
  const FocalExitScaling uncap =
      compute_focal_exit_scaling(0.01, 0.5, 9.0e-8, 10);
  assert(!uncap.small_host_regime);
  assert(uncap.exit_scale > 5000.0);

  // Small-host regime: f_ecoli * A_region < A_sim.
  // A_region = 1e-3 m^2, f_ecoli = 0.003 -> A_focal = 3e-6 m^2; A_sim = 100 * 9e-8 = 9e-6 m^2.
  const FocalExitScaling small =
      compute_focal_exit_scaling(0.003, 1.0e-3, 9.0e-8, 100);
  assert(small.small_host_regime);
  assert(std::abs(small.exit_scale - 1.0) < 1e-15);
  assert(small.n_active_patches == 33);

  // Invalid inputs fail closed.
  expect_config_error(
      []() { (void)compute_focal_exit_scaling(0.0, 0.05, 9.0e-8, 100); },
      "f_ecoli == 0");
  expect_config_error(
      []() { (void)compute_focal_exit_scaling(1.5, 0.05, 9.0e-8, 100); },
      "f_ecoli > 1");
  expect_config_error(
      []() { (void)compute_focal_exit_scaling(0.003, 0.0, 9.0e-8, 100); },
      "region_area <= 0");
  expect_config_error(
      []() { (void)compute_focal_exit_scaling(0.003, 0.05, 9.0e-8, 0); },
      "n_patches <= 0");

  // Enum string round-trips.
  assert(gutibm::interfaces_v2::microcolony_coupling_mode_from_string(
             gutibm::interfaces_v2::to_string(
                 MicroColonyCouplingMode::SparseMicroColonyOccupancy)) ==
         MicroColonyCouplingMode::SparseMicroColonyOccupancy);
  assert(gutibm::interfaces_v2::microcolony_coupling_mode_from_string(
             gutibm::interfaces_v2::to_string(
                 MicroColonyCouplingMode::MonocultureV2)) ==
         MicroColonyCouplingMode::MonocultureV2);
  assert(gutibm::interfaces_v2::microcolony_coupling_mode_from_string(
             gutibm::interfaces_v2::to_string(
                 MicroColonyCouplingMode::UniformDilutionDiagnostic)) ==
         MicroColonyCouplingMode::UniformDilutionDiagnostic);
  assert(gutibm::interfaces_v2::mucosal_ph_mode_from_string(
             gutibm::interfaces_v2::to_string(
                 MucosalPhMode::JuxtamucosalHco3Buffered)) ==
         MucosalPhMode::JuxtamucosalHco3Buffered);
  assert(gutibm::interfaces_v2::purge_protocol_from_string(
             gutibm::interfaces_v2::to_string(
                 PurgeProtocol::CoordinatedMucosalFlush)) ==
         PurgeProtocol::CoordinatedMucosalFlush);
  assert(gutibm::interfaces_v2::t_unit_recalibration_status_from_string(
             gutibm::interfaces_v2::to_string(
                 TUnitRecalibrationStatus::CalibratedPostTrackD)) ==
         TUnitRecalibrationStatus::CalibratedPostTrackD);
  assert(gutibm::interfaces_v2::prophage_recalibration_status_from_string(
             gutibm::interfaces_v2::to_string(
                 ProphageRecalibrationStatus::CalibratedPostPrS03)) ==
         ProphageRecalibrationStatus::CalibratedPostPrS03);

  // Quarantined defaults start as NaN / Unset.
  const QuarantinedCalibrationDefaults qdef{};
  assert(std::isnan(qdef.t_unit_patch_mol_m3));
  assert(std::isnan(qdef.prophage_inducible_hazard_per_s));
  assert(!qdef.has_t_unit_patch());
  assert(!qdef.has_prophage_hazard());

  std::cout << "[PASS] FocalExitScalingAndInterfacesV2Enums\n";
}

}  // namespace

int main() {
  test_locked_c1_constants_and_dynamic_range();
  test_segment_six_channels_exact_and_c1_smooth();
  test_patch_table_v2_wash_weight_parity();
  test_focal_exit_scaling_and_interfaces_v2_enums();
  std::cout << "All mucus_c1_weights tests passed.\n";
  return 0;
}
