/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A2):
   PatchTableV2 locked-physics 3D area-normalized surrogate & Track-C
   receptor-competitive + Hill colicin kernel.

   Replaces legacy 1D volume-scaled PatchTable (#314) for Option B without
   modifying legacy src/layer2/patch_table.{h,cpp}.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_PATCH_TABLE_V2_H
#define GUTIBM_LAYER2_PATCH_TABLE_V2_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm::layer2 {

enum class OxygenRegime : uint8_t {
  Anoxic = 0,
  TissueRobinHealthy = 1,
  TissueRobinInflamed = 2,
  Count = 3
};

enum class GeometryStratum : uint8_t {
  CecalCrypt60um = 0,
  DistalDualZone150um = 1,
  Count = 2
};

enum class ReceptorType : uint8_t {
  BtuB = 0,
  FepA = 1,
  CirA = 2,
  FhuA = 3,
  Count = 4
};

[[nodiscard]] std::optional<OxygenRegime> oxygen_regime_from_string(
    std::string_view name) noexcept;
[[nodiscard]] std::string_view to_string(OxygenRegime regime) noexcept;

[[nodiscard]] std::optional<GeometryStratum> geometry_stratum_from_string(
    std::string_view name) noexcept;
[[nodiscard]] std::string_view to_string(GeometryStratum stratum) noexcept;

[[nodiscard]] std::optional<ReceptorType> receptor_type_from_string(
    std::string_view name) noexcept;
[[nodiscard]] std::string_view to_string(ReceptorType receptor) noexcept;

struct ReceptorKernelParams {
  double kd_tox_mol_m3 = 0.0;
  double kd_lig_mol_m3 = 0.0;
  double kill_rate_per_s = 0.0;
  double ligand_scale = 1.0;
};

struct PatchTableProvenance {
  std::string schema_version;
  std::string git_sha;
  double yield_carbon_mol_per_kg = 0.0;
  bool acid_inhibition_enabled = false;
  double acid_inhibition_Ki_mM = 0.0;
  double grid_dx_m = 4.0e-6;
  double bio_dt_s = 60.0;
  double calibration_horizon_s = 86400.0;
  int seeds_per_point = 5;
  std::string oxygen_preset_hash;
  int max_negative_o2_excursions = 0;
  std::string created_utc;
};

struct PatchTableEntryV2 {
  double supply_mult = 1.0;
  OxygenRegime oxygen_regime = OxygenRegime::TissueRobinHealthy;
  GeometryStratum geometry_stratum = GeometryStratum::DistalDualZone150um;
  double patch_area_mm2_ref = 0.0036;
  double inner_thickness_um = 100.0;
  double outer_thickness_um = 50.0;
  // Intensive areal carrying capacities (cells / mm^2) — area-scaled ONLY.
  double K_inner_per_mm2 = 0.0;
  double K_outer_per_mm2 = 0.0;
  double mu_eff_inner_per_s = 0.0;
  double mu_eff_outer_per_s = 0.0;
  double f_ferment_mean = 0.0;
  double o2_apical_mmHg_mean = 0.0;
  double o2_top_mmHg_mean = 0.0;
  // Track-C-harmonized receptor-competitive + Hill colicin parameters.
  double T_unit_patch_mol_m3 = 3.139272e-8;
  double k_clear_mucus_per_s = 3.583333e-3;
  double rho_half_colicin_per_mm2 = 2.0e4;
  std::array<double, 2> K_inner_iqr_per_mm2 = {0.0, 0.0};
  std::array<double, 2> K_outer_iqr_per_mm2 = {0.0, 0.0};
  int n_seeds_verified = 5;
};

struct ColicinKernelDefaultsV2 {
  double T_unit_patch_mol_m3 = 3.139272e-8;
  double k_clear_ref_per_s = 3.583333e-3;
  double spatial_hetero_overlap = 0.33;
  double plasmid_carriage_cost_mu_frac = 0.006;
  double resistance_cost_mu_frac = 0.003;
  double hill_exponent = 2.0;
  std::array<ReceptorKernelParams, 4> receptors = {{
      {5.0e-7, 1.0e-6, 1.0e-3, 1.0},  // BtuB
      {2.0e-6, 1.0e-6, 1.0e-3, 1.0},  // FepA
      {3.0e-6, 7.3e-3, 1.0e-3, 0.3},  // CirA
      {2.5e-6, 1.0e-5, 1.0e-3, 1.0},  // FhuA
  }};
};

class PatchTableV2 {
 public:
  static constexpr std::string_view kExpectedSchemaVersion = "2.0.0";
  static constexpr double kYieldTolerance = 1.0e-9;
  static constexpr std::size_t kMinSupplyPoints = 5;
  static constexpr std::size_t kMinGridEntries = 30;
  static constexpr double kReferenceYieldCarbon = 3.18;
  static constexpr bool kReferenceAcidInhibition = false;
  // SHA-256[:16] over all 6 Robin fields (transfer_coeff, vbf_sink,
  // luminal_robin_enabled, luminal_transfer_coeff, luminal_boundary_conc,
  // robin_face_extrapolated) across PatchTableV2 OXYGEN_REGIMES.
  static constexpr std::string_view kReferenceOxygenPresetHash =
      "167a92545d662258";

  PatchTableV2() = default;

  // Loads a JSON table from disk and enforces fail-closed provenance checks
  // against active runtime physics pins. Throws ConfigError (which inherits
  // std::runtime_error) or PathError on any violation.
  [[nodiscard]] static PatchTableV2 load_and_verify(
      const std::string& json_path,
      double runtime_yield_carbon,
      bool runtime_acid_inhibition_enabled,
      std::string_view runtime_oxygen_preset_hash,
      bool allow_unverified_legacy = false);

  // Parses and verifies a JSON table from an in-memory string (working-dir
  // independent). Enforces identical fail-closed schema and provenance checks.
  [[nodiscard]] static PatchTableV2 load_from_json_string(
      std::string_view json_content,
      double runtime_yield_carbon,
      bool runtime_acid_inhibition_enabled,
      std::string_view runtime_oxygen_preset_hash,
      bool allow_unverified_legacy = false);

  // Builds a schema-valid synthetic 30-point reference table for unit tests
  // (anchored to locked physics pins and Track C WS2A v2 defaults).
  [[nodiscard]] static PatchTableV2 make_reference_default_for_tests();

  // Serializes the synthetic 30-point reference table as strict JSON for tests.
  [[nodiscard]] static std::string make_reference_json_for_tests();

  // Log-linear interpolation along supply_mult within fixed
  // (oxygen_regime, geometry_stratum), safely clamped at axis bounds.
  [[nodiscard]] PatchTableEntryV2 lookup(
      double supply_mult,
      OxygenRegime oxygen_regime,
      GeometryStratum geometry_stratum) const;

  // Strictly basal-area (L_x * L_y) carrying capacity helpers, invariant to L_z.
  [[nodiscard]] static double patch_area_mm2_from_meters(
      double lx_m,
      double ly_m);
  [[nodiscard]] static double capacity_inner_cells(
      const PatchTableEntryV2& entry,
      double patch_area_mm2);
  [[nodiscard]] static double capacity_outer_cells(
      const PatchTableEntryV2& entry,
      double patch_area_mm2);

  // Track-C-harmonized WS2A v2 competitive occupancy + Layer-2 Hill
  // sparse-crypt density gate:
  //   k_clear_eff = k_clear_mucus_per_s * (1 - 0.70 * outer_retention)
  //   T_eff       = T_unit_patch_mol_m3 * f_P * (k_clear_ref / k_clear_eff)
  //   L_eff       = ligand_conc_mol_m3 * ligand_scale
  //   theta_tox   = (T_eff / Kd_tox) / (1 + T_eff / Kd_tox + L_eff / Kd_lig)
  //   h_rho       = rho_total^h / (rho_total^h + rho_half^h)
  //   k_kill      = kill_rate_per_s * theta_tox * overlap * h_rho
  // When spatial_overlap_override < 0, defaults to colicin_defaults_.spatial_hetero_overlap.
  [[nodiscard]] double compute_colicin_kill_rate_per_s(
      const PatchTableEntryV2& entry,
      ReceptorType receptor,
      double producer_fraction,
      double rho_total_per_mm2,
      double ligand_conc_mol_m3,
      double outer_retention,
      double spatial_overlap_override = -1.0) const;

  [[nodiscard]] const PatchTableProvenance& provenance() const noexcept {
    return provenance_;
  }
  [[nodiscard]] const ColicinKernelDefaultsV2& colicin_defaults() const noexcept {
    return colicin_defaults_;
  }
  [[nodiscard]] const std::vector<double>& supply_axis() const noexcept {
    return supply_axis_;
  }
  [[nodiscard]] std::size_t entry_count() const noexcept {
    return entries_.size();
  }

 private:
  static constexpr std::size_t kNumOxygenRegimes = 3;
  static constexpr std::size_t kNumGeometryStrata = 2;

  [[nodiscard]] std::size_t flat_index(GeometryStratum geom,
                                       OxygenRegime o2,
                                       std::size_t supply_idx) const noexcept;

  PatchTableProvenance provenance_;
  ColicinKernelDefaultsV2 colicin_defaults_;
  std::vector<double> supply_axis_;
  std::vector<PatchTableEntryV2> entries_;  // indexed [geom][o2][supply]
};

// Convenience free-function wrappers matching the area-scaling contract.
[[nodiscard]] inline double capacity_inner_cells(
    const PatchTableEntryV2& entry,
    double patch_area_mm2) {
  return PatchTableV2::capacity_inner_cells(entry, patch_area_mm2);
}

[[nodiscard]] inline double capacity_outer_cells(
    const PatchTableEntryV2& entry,
    double patch_area_mm2) {
  return PatchTableV2::capacity_outer_cells(entry, patch_area_mm2);
}

}  // namespace gutibm::layer2

#endif  // GUTIBM_LAYER2_PATCH_TABLE_V2_H
