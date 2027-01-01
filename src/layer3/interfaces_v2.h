/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B1):
   INTERFACES_V2 shared contracts header.

   Single source of truth for:
     - Locked C^1 smooth mucus barrier weights (MucusBarrierConfig)
     - Micro-colony coupling, mucosal pH, and purge protocol enums
     - Dual-regime focal exit scaling (FocalExitScaling /
       compute_focal_exit_scaling) with zero arbitrary caps
     - Quarantined calibration status enums and NaN sentinel defaults
       (T_unit_patch and prophage_inducible_hazard must be JSON-injected)

   Existing Option B / PR-A5 types (DepositStratum, StratumObservables,
   RegionMicroEcologyExport, LumenBoundaryState) remain solely in
   src/layer3/layer3_config.h to avoid duplicate definitions.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER3_INTERFACES_V2_H
#define GUTIBM_LAYER3_INTERFACES_V2_H

#include "error.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>

namespace gutibm::interfaces_v2 {

// Locked C^1 smooth outer-mucus retention weights (INTERFACES_V2 §3.2).
// Every channel is C^1 smooth across r_out in [0, 1] with zero kink at 0.50:
//   p_disrupt(r)        = base * (1 - w_disrupt * r)
//   f_entrainment(r)    = base * (1 - w_entrainment * r)
//   k_wash(r)           = base * (1 - w_wash * r)
//   pool_exit_scale(r)  = max(1 - w_pool_exit * r, pool_exit_floor)
//   reattach_prob(r)    = min(1, base * (1 + (c_reattach_amp - 1) * r))
//   establish_single(r) = min(1, base * (1 + (c_establish_amp - 1) * r))
// Total reseed-to-exit dynamic range (r: 0 -> 1): (8 * 2) / 0.15 = 106.7x.
struct MucusBarrierConfig {
  double w_disrupt = 0.80;
  double w_entrainment = 0.85;
  double w_wash = 0.75;
  double w_pool_exit = 0.85;
  double pool_exit_floor = 0.15;
  double c_reattach_amp = 8.0;
  double c_establish_amp = 2.0;

  [[nodiscard]] static constexpr double clamp_unit(double r_out) noexcept {
    if (r_out < 0.0) return 0.0;
    if (r_out > 1.0) return 1.0;
    return r_out;
  }

  [[nodiscard]] constexpr double disrupt_scale(double r_out) const noexcept {
    return 1.0 - w_disrupt * clamp_unit(r_out);
  }

  [[nodiscard]] constexpr double entrainment_scale(double r_out) const noexcept {
    return 1.0 - w_entrainment * clamp_unit(r_out);
  }

  [[nodiscard]] constexpr double wash_scale(double r_out) const noexcept {
    return 1.0 - w_wash * clamp_unit(r_out);
  }

  [[nodiscard]] constexpr double pool_exit_scale(double r_out) const noexcept {
    const double raw = 1.0 - w_pool_exit * clamp_unit(r_out);
    return (raw > pool_exit_floor) ? raw : pool_exit_floor;
  }

  [[nodiscard]] constexpr double reattach_amp_scale(double r_out) const noexcept {
    return 1.0 + (c_reattach_amp - 1.0) * clamp_unit(r_out);
  }

  [[nodiscard]] constexpr double establish_amp_scale(double r_out) const noexcept {
    return 1.0 + (c_establish_amp - 1.0) * clamp_unit(r_out);
  }

  [[nodiscard]] bool is_valid() const noexcept {
    return std::isfinite(w_disrupt) && w_disrupt >= 0.0 && w_disrupt < 1.0 &&
           std::isfinite(w_entrainment) && w_entrainment >= 0.0 &&
           w_entrainment < 1.0 && std::isfinite(w_wash) && w_wash >= 0.0 &&
           w_wash < 1.0 && std::isfinite(w_pool_exit) && w_pool_exit >= 0.0 &&
           w_pool_exit < 1.0 && std::isfinite(pool_exit_floor) &&
           pool_exit_floor > 0.0 && pool_exit_floor <= 1.0 &&
           std::isfinite(c_reattach_amp) && c_reattach_amp >= 1.0 &&
           std::isfinite(c_establish_amp) && c_establish_amp >= 1.0;
  }
};

inline constexpr MucusBarrierConfig kLockedC1MucusWeights{};

enum class MicroColonyCouplingMode : uint8_t {
  SparseMicroColonyOccupancy = 0,
  MonocultureV2 = 1,
  UniformDilutionDiagnostic = 2,
};

[[nodiscard]] inline constexpr std::string_view to_string(
    MicroColonyCouplingMode mode) noexcept {
  switch (mode) {
    case MicroColonyCouplingMode::SparseMicroColonyOccupancy:
      return "sparse_microcolony_occupancy";
    case MicroColonyCouplingMode::MonocultureV2:
      return "monoculture_v2";
    case MicroColonyCouplingMode::UniformDilutionDiagnostic:
      return "uniform_dilution";
  }
  return "unknown";
}

[[nodiscard]] inline constexpr std::optional<MicroColonyCouplingMode>
microcolony_coupling_mode_from_string(std::string_view name) noexcept {
  if (name == "sparse_microcolony_occupancy") {
    return MicroColonyCouplingMode::SparseMicroColonyOccupancy;
  }
  if (name == "monoculture_v2") {
    return MicroColonyCouplingMode::MonocultureV2;
  }
  if (name == "uniform_dilution") {
    return MicroColonyCouplingMode::UniformDilutionDiagnostic;
  }
  return std::nullopt;
}

enum class MucosalPhMode : uint8_t {
  JuxtamucosalHco3Buffered = 0,
  BulkLuminalUnbuffered = 1,
};

[[nodiscard]] inline constexpr std::string_view to_string(
    MucosalPhMode mode) noexcept {
  switch (mode) {
    case MucosalPhMode::JuxtamucosalHco3Buffered:
      return "juxtamucosal_hco3_buffered";
    case MucosalPhMode::BulkLuminalUnbuffered:
      return "bulk_luminal_unbuffered";
  }
  return "unknown";
}

[[nodiscard]] inline constexpr std::optional<MucosalPhMode>
mucosal_ph_mode_from_string(std::string_view name) noexcept {
  if (name == "juxtamucosal_hco3_buffered") {
    return MucosalPhMode::JuxtamucosalHco3Buffered;
  }
  if (name == "bulk_luminal_unbuffered") {
    return MucosalPhMode::BulkLuminalUnbuffered;
  }
  return std::nullopt;
}

enum class PurgeProtocol : uint8_t {
  LumenOnly = 0,
  CoordinatedMucosalFlush = 1,
};

[[nodiscard]] inline constexpr std::string_view to_string(
    PurgeProtocol protocol) noexcept {
  switch (protocol) {
    case PurgeProtocol::LumenOnly:
      return "lumen_only";
    case PurgeProtocol::CoordinatedMucosalFlush:
      return "coordinated_mucosal_flush";
  }
  return "unknown";
}

[[nodiscard]] inline constexpr std::optional<PurgeProtocol>
purge_protocol_from_string(std::string_view name) noexcept {
  if (name == "lumen_only") return PurgeProtocol::LumenOnly;
  if (name == "coordinated_mucosal_flush") {
    return PurgeProtocol::CoordinatedMucosalFlush;
  }
  return std::nullopt;
}

// Dual-regime exact focal exit scaling (INTERFACES_V2 §2.3).
// Large-host regime (A_sim <= f_ecoli * A_region):
//   exit_scale = f_ecoli / (A_sim / A_region) = (f_ecoli * A_region) / A_sim,
//   n_active_patches = n_patches.
// Small-host regime (f_ecoli * A_region < A_sim):
//   exit_scale = 1.0,
//   n_active_patches = max(1, llround(f_ecoli * A_region / A_patch)).
// Arbitrary S_exit caps are strictly prohibited.
struct FocalExitScaling {
  double exit_scale = 1.0;
  int n_active_patches = 0;
  bool small_host_regime = false;
  double attach_area_fraction = 1.0;
  double macro_density_scale = 1.0;
};

[[nodiscard]] inline FocalExitScaling compute_focal_exit_scaling(
    double f_ecoli,
    double region_mucosal_area_m2,
    double patch_area_m2,
    int n_patches) {
  if (!std::isfinite(f_ecoli) || f_ecoli <= 0.0 || f_ecoli > 1.0) {
    throw ConfigError(
        "INTERFACES_V2: f_ecoli must be finite and in (0, 1]");
  }
  if (!std::isfinite(region_mucosal_area_m2) || region_mucosal_area_m2 <= 0.0) {
    throw ConfigError(
        "INTERFACES_V2: region_mucosal_area_m2 must be finite and > 0");
  }
  if (!std::isfinite(patch_area_m2) || patch_area_m2 <= 0.0) {
    throw ConfigError(
        "INTERFACES_V2: patch_area_m2 must be finite and > 0");
  }
  if (n_patches <= 0) {
    throw ConfigError("INTERFACES_V2: n_patches must be >= 1");
  }

  const double a_sim = static_cast<double>(n_patches) * patch_area_m2;
  const double a_focal = f_ecoli * region_mucosal_area_m2;
  FocalExitScaling out;
  if (a_sim <= a_focal) {
    const double area_frac = std::clamp(a_sim / region_mucosal_area_m2, 0.0, 1.0);
    out.exit_scale = a_focal / a_sim;
    out.n_active_patches = n_patches;
    out.small_host_regime = false;
    out.attach_area_fraction = area_frac;
    out.macro_density_scale = f_ecoli;
  } else {
    const auto active = static_cast<int>(std::llround(a_focal / patch_area_m2));
    out.exit_scale = 1.0;
    out.n_active_patches = std::max(1, std::min(n_patches, active));
    out.small_host_regime = true;
    out.attach_area_fraction = std::clamp(
        (static_cast<double>(out.n_active_patches) * patch_area_m2) /
            region_mucosal_area_m2,
        0.0, 1.0);
    out.macro_density_scale =
        std::clamp(a_sim / region_mucosal_area_m2, 0.0, 1.0);
  }
  return out;
}

// Quarantined upstream calibration statuses (strictly JSON-injected; never
// hardcoded in C++ or Python production sources).
enum class TUnitRecalibrationStatus : uint8_t {
  Unset = 0,
  PendingPostTrackDRecalibration = 1,
  CalibratedPostTrackD = 2,
  CalibratedPostWaveF1 = 3,
};

[[nodiscard]] inline constexpr std::string_view to_string(
    TUnitRecalibrationStatus status) noexcept {
  switch (status) {
    case TUnitRecalibrationStatus::Unset:
      return "UNSET";
    case TUnitRecalibrationStatus::PendingPostTrackDRecalibration:
      return "PENDING_POST_TRACK_D_RECALIBRATION";
    case TUnitRecalibrationStatus::CalibratedPostTrackD:
      return "CALIBRATED_POST_TRACK_D";
    case TUnitRecalibrationStatus::CalibratedPostWaveF1:
      return "CALIBRATED_POST_WAVE_F1";
  }
  return "UNSET";
}

[[nodiscard]] inline constexpr std::optional<TUnitRecalibrationStatus>
t_unit_recalibration_status_from_string(std::string_view name) noexcept {
  if (name == "PENDING_POST_TRACK_D_RECALIBRATION") {
    return TUnitRecalibrationStatus::PendingPostTrackDRecalibration;
  }
  if (name == "CALIBRATED_POST_TRACK_D") {
    return TUnitRecalibrationStatus::CalibratedPostTrackD;
  }
  if (name == "CALIBRATED_POST_WAVE_F1") {
    return TUnitRecalibrationStatus::CalibratedPostWaveF1;
  }
  return std::nullopt;
}

enum class ProphageRecalibrationStatus : uint8_t {
  Unset = 0,
  PendingPostFixProphageRecalibration = 1,
  CalibratedPostPrS03 = 2,
  CalibratedPostWaveF4 = 3,
};

[[nodiscard]] inline constexpr std::string_view to_string(
    ProphageRecalibrationStatus status) noexcept {
  switch (status) {
    case ProphageRecalibrationStatus::Unset:
      return "UNSET";
    case ProphageRecalibrationStatus::PendingPostFixProphageRecalibration:
      return "PENDING_POST_FIXPROPHAGE_RECALIBRATION";
    case ProphageRecalibrationStatus::CalibratedPostPrS03:
      return "CALIBRATED_POST_PR_S0_3";
    case ProphageRecalibrationStatus::CalibratedPostWaveF4:
      return "CALIBRATED_POST_WAVE_F4";
  }
  return "UNSET";
}

[[nodiscard]] inline constexpr std::optional<ProphageRecalibrationStatus>
prophage_recalibration_status_from_string(std::string_view name) noexcept {
  if (name == "PENDING_POST_FIXPROPHAGE_RECALIBRATION") {
    return ProphageRecalibrationStatus::PendingPostFixProphageRecalibration;
  }
  if (name == "CALIBRATED_POST_PR_S0_3") {
    return ProphageRecalibrationStatus::CalibratedPostPrS03;
  }
  if (name == "CALIBRATED_POST_WAVE_F4") {
    return ProphageRecalibrationStatus::CalibratedPostWaveF4;
  }
  return std::nullopt;
}

// Fail-closed sentinel defaults for quarantined recalibration hooks.
struct QuarantinedCalibrationDefaults {
  double t_unit_patch_mol_m3 = std::numeric_limits<double>::quiet_NaN();
  double prophage_inducible_hazard_per_s =
      std::numeric_limits<double>::quiet_NaN();
  TUnitRecalibrationStatus t_unit_status = TUnitRecalibrationStatus::Unset;
  ProphageRecalibrationStatus prophage_status =
      ProphageRecalibrationStatus::Unset;

  [[nodiscard]] bool has_t_unit_patch() const noexcept {
    return std::isfinite(t_unit_patch_mol_m3) && t_unit_patch_mol_m3 > 0.0 &&
           t_unit_status != TUnitRecalibrationStatus::Unset;
  }

  [[nodiscard]] bool has_prophage_hazard() const noexcept {
    return std::isfinite(prophage_inducible_hazard_per_s) &&
           prophage_inducible_hazard_per_s >= 0.0 &&
           prophage_status != ProphageRecalibrationStatus::Unset;
  }
};

}  // namespace gutibm::interfaces_v2

#endif  // GUTIBM_LAYER3_INTERFACES_V2_H
