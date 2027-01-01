/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Stage 1 (PR-B1):
   PatchTableV2 INTERFACES_V2 Schema v2 (format_version=4) loader,
   4 Stage 0 DtN oxygen regimes, 3 strata, KnotStat Monte Carlo uncertainty
   propagation, unified C^1 mucus weights, and quarantined JSON-injected
   T_unit_patch.

   Replaces legacy 1D volume-scaled PatchTable (#314) for Option B without
   modifying legacy src/layer2/patch_table.{h,cpp}.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_PATCH_TABLE_V2_H
#define GUTIBM_LAYER2_PATCH_TABLE_V2_H

#include "interfaces_v2.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm::layer2 {

enum class OxygenRegime : uint8_t {
  Anoxic = 0,
  TissueRobinHealthy = 1,
  TissueRobinAntibiotic = 2,
  TissueRobinInflamed = 3,
  Count = 4
};

enum class GeometryStratum : uint8_t {
  Crypt = 0,
  ExposedProximal = 1,
  ExposedDistal = 2,
  Count = 3,
  // Legacy v1 compatibility aliases (same underlying slots).
  CecalCrypt60um = Crypt,
  DistalDualZone150um = ExposedDistal,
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

struct KnotStat {
  double mean = 0.0;
  double sd = 0.0;
  int n = 0;
  double cv = 0.0;
  double ci95_rel_half_width_pct = 0.0;
};

struct ValidationKnotV2 {
  GeometryStratum stratum = GeometryStratum::ExposedProximal;
  OxygenRegime oxygen_regime = OxygenRegime::TissueRobinHealthy;
  double supply_mult = 0.0;
  int n_seeds = 0;
  KnotStat observed_k_micro_per_mm2;
  double interpolated_k_micro_per_mm2 = 0.0;
  double k_rel_err_pct = 0.0;
  KnotStat observed_mu_gross_per_s;
  double interpolated_mu_gross_per_s = 0.0;
  double mu_rel_err_pct = 0.0;
  bool pass_interpolation_gate = false;
};

struct BiosafetyScopeBoundariesV2 {
  int conjugation_modeled = 0;
  bool transduction_modeled = false;
  bool orthogonal_kill_switch_required = true;
};

struct SplitCampaignLineageV2 {
  std::string release_version;
  std::string ecr_archival_tag;
  std::string gutibm_git_sha;
  std::string generated_utc;
  std::string scope;
};

struct SplitCampaignProvenanceV2 {
  SplitCampaignLineageV2 demographic_knots;
  SplitCampaignLineageV2 colicin_kernel_knots;
  std::string minimum_compatible_release;
  std::string superseded_locked_table_sha256;
  std::string coupled_takeover_revalidation_status;
  std::string note;
};

struct UncertaintyPropagationV2 {
  std::string mode = "layer3_monte_carlo_knot_sampling";
  std::string sampling_distribution = "lognormal_moment_matched";
  int base_seeds_per_knot = 10;
  double cv_escalation_threshold = 0.21;
  double target_ci95_rel_half_width_pct = 15.0;
  int escalated_seeds_min = 14;
  int escalated_seeds_cv25_recommended = 15;
  int min_layer3_mc_replicates = 50;
  bool require_per_knot_mean_sd_n = true;
};

struct ReceptorKernelParams {
  double kd_tox_mol_m3 = 0.0;
  double kd_lig_mol_m3 = 0.0;
  double kill_rate_per_s = 0.0;
  double ligand_scale = 1.0;
};

struct PatchTableProvenance {
  std::string schema_version;
  int format_version = 4;
  std::string contract_id;
  std::string git_sha;
  std::string binary_platform;
  std::string ecr_archival_tag;
  std::string oxygen_preset_name;
  double yield_carbon_mol_per_kg = 3.18;
  bool acid_inhibition_enabled = false;
  bool has_acid_inhibition_enabled = false;
  double acid_inhibition_Ki_mM = 2.0;
  double grid_dx_m = 4.0e-6;
  double bio_dt_s = 60.0;
  double calibration_horizon_s = 86400.0;
  double evaluation_horizon_h = 24.0;
  double terminal_window_start_h = 18.0;
  double mucosal_adhesion_site_density_per_m3 = 0.0;
  double space_limited_growth_arrest_areal_fraction = 0.0;
  double motility_swim_speed_m_per_s = 0.0;
  bool motility_surface_sensing_enabled = false;
  int seeds_per_point = 10;
  std::string oxygen_preset_hash;
  int max_negative_o2_excursions = 0;
  std::string o2_closure_semantics;
  int max_terminal_o2_negative_cells = 0;
  int max_delivery_infeasible_steps = 0;
  int strict_zero_reaction_clip_violations = 0;
  double max_all_species_clip_to_flux_ratio = 0.0;
  bool wave_f0_signed_pass = false;
  std::string created_utc;
  std::optional<SplitCampaignProvenanceV2> split_campaign_provenance;
  bool is_legacy_v1 = false;
};

struct PatchTableEntryV2 {
  double supply_mult = 1.0;
  OxygenRegime oxygen_regime = OxygenRegime::TissueRobinHealthy;
  GeometryStratum geometry_stratum = GeometryStratum::ExposedDistal;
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
  // INTERFACES_V2 Schema v2 per-knot empirical distributions (mean/sd/n>=10).
  KnotStat mu_gross_stat;
  KnotStat k_micro_per_mm2_stat;
  KnotStat k_micro_cells_stat;
  KnotStat shed_rate_per_s_stat;
  KnotStat b_peak_cells_stat;
  std::optional<KnotStat> colicin_t_unit_stat;
  std::optional<KnotStat> colicin_kills_per_sos_stat;
  // Quarantined T_unit_patch: NaN by default; must be JSON-injected.
  double T_unit_patch_mol_m3 = std::numeric_limits<double>::quiet_NaN();
  double k_clear_mucus_per_s = 3.583333e-3;
  double rho_half_colicin_per_mm2 = 2.0e4;
  std::array<double, 2> K_inner_iqr_per_mm2 = {0.0, 0.0};
  std::array<double, 2> K_outer_iqr_per_mm2 = {0.0, 0.0};
  int n_seeds_verified = 10;
};

struct ColicinKernelDefaultsV2 {
  // Quarantined T_unit_patch: NaN by default; must be JSON-injected.
  double T_unit_patch_mol_m3 = std::numeric_limits<double>::quiet_NaN();
  interfaces_v2::TUnitRecalibrationStatus t_unit_recalibration_status =
      interfaces_v2::TUnitRecalibrationStatus::Unset;
  interfaces_v2::ProphageRecalibrationStatus prophage_recalibration_status =
      interfaces_v2::ProphageRecalibrationStatus::Unset;
  double k_clear_ref_per_s = 3.583333e-3;
  double spatial_hetero_overlap = 0.33;
  double plasmid_carriage_cost_mu_frac = 0.006;
  double resistance_cost_mu_frac = 0.003;
  double hill_exponent = 2.0;
  double rho_half_colicin_per_mm2 = 2.0e4;
  double mucus_retardation_cecum = 1.5;
  double mucus_retardation_transverse = 3.5;
  double mucus_retardation_descending = 3.5;
  std::array<ReceptorKernelParams, 4> receptors = {{
      {5.0e-7, 1.0e-6, 1.0e-3, 1.0},  // BtuB
      {2.0e-6, 1.0e-6, 1.0e-3, 1.0},  // FepA
      {3.0e-6, 7.3e-3, 1.0e-3, 0.3},  // CirA
      {2.5e-6, 1.0e-5, 1.0e-3, 1.0},  // FhuA
  }};

  [[nodiscard]] bool has_t_unit_patch() const noexcept {
    return std::isfinite(T_unit_patch_mol_m3) && T_unit_patch_mol_m3 > 0.0 &&
           t_unit_recalibration_status !=
               interfaces_v2::TUnitRecalibrationStatus::Unset;
  }
};

class PatchTableV2 {
 public:
  static constexpr std::string_view kExpectedSchemaVersion = "2.0.0";
  static constexpr int kExpectedFormatVersion = 4;
  static constexpr std::string_view kExpectedContractId = "INTERFACES_V2";
  static constexpr double kYieldTolerance = 1.0e-9;
  static constexpr double kMaxBioDtS = 60.0;
  static constexpr double kMaxClipToFluxRatio = 1.0e-4;
  static constexpr double kMaxHeldoutRelErrPct = 15.0;
  static constexpr int kMinSeedsPerKnotV2 = 10;
  static constexpr std::size_t kMinSupplyPoints = 5;
  static constexpr std::size_t kMinGridEntries = 30;
  static constexpr double kReferenceYieldCarbon = 3.18;
  static constexpr bool kReferenceAcidInhibition = false;
  // SHA-256[:16] over all 4 Stage 0 DtN oxygen regimes (anoxic,
  // tissue_robin_healthy_dtn, tissue_robin_antibiotic_dtn,
  // tissue_robin_inflamed_dtn) synchronized with
  // scripts/generate_patch_table_v2_campaign.py.
  static constexpr std::string_view kReferenceOxygenPresetHash =
      "7bfe901346d98657";
  // Historical 3-regime oxygen provenance pin written by the pre-PR-B1
  // campaign generator. Legacy v1 tables verify against this hash.
  static constexpr std::string_view kLegacyV1OxygenPresetHash =
      "167a92545d662258";
  static constexpr double kHeldoutZeroAbsTol = 1.0e-12;
  static constexpr std::string_view kAmendedO2ClosureSemantics =
      "terminal_end_of_step_positive_delivery_feasible_strict_zero_clip_mass_closed";

  PatchTableV2() = default;

  // Loads a JSON table from disk and enforces fail-closed Schema v2
  // (format_version=4 / INTERFACES_V2) and provenance checks against active
  // runtime physics pins. Legacy v1 schema is rejected unless
  // allow_legacy_v1_schema == true.
  [[nodiscard]] static PatchTableV2 load_and_verify(
      const std::string& json_path,
      double runtime_yield_carbon,
      bool runtime_acid_inhibition_enabled,
      std::string_view runtime_oxygen_preset_hash,
      bool allow_unverified_legacy = false,
      bool allow_legacy_v1_schema = false);

  // Parses and verifies a JSON table from an in-memory string (working-dir
  // independent). Enforces identical fail-closed schema and provenance checks.
  [[nodiscard]] static PatchTableV2 load_from_json_string(
      std::string_view json_content,
      double runtime_yield_carbon,
      bool runtime_acid_inhibition_enabled,
      std::string_view runtime_oxygen_preset_hash,
      bool allow_unverified_legacy = false,
      bool allow_legacy_v1_schema = false);

  // Builds a Schema v2 (format_version=4 / INTERFACES_V2) synthetic 60-knot
  // (3 strata x 4 DtN regimes x 5 supply knots + 4 held-out midpoints)
  // reference table for unit tests. Uses a synthetic non-quarantined test
  // value unless caller injects an explicit JSON/test value.
  [[nodiscard]] static PatchTableV2 make_reference_default_for_tests(
      double t_unit_patch_mol_m3 = 3.0e-8);

  // Serializes the synthetic Schema v2 reference table as strict JSON.
  [[nodiscard]] static std::string make_reference_json_for_tests(
      double t_unit_patch_mol_m3 = 3.0e-8);

  // Serializes a guarded legacy v1 (30-entry) JSON table solely for testing
  // legacy-rejection and opt-in legacy-adapter paths.
  [[nodiscard]] static std::string make_legacy_v1_json_for_tests(
      double t_unit_patch_mol_m3 = 3.0e-8);

  // Deterministic Layer-3 Monte Carlo knot sampling from per-knot KnotStat
  // (mean, sd, n >= 10) using uncertainty_propagation.sampling_distribution.
  [[nodiscard]] PatchTableV2 sample_mc_replicate(uint64_t seed) const;

  // Injects an explicit runtime JSON-supplied T_unit_patch and recalibration
  // status across defaults and entries (used when layer2.t_unit_patch_mol_m3
  // overrides the loaded table value). Regimes with measured per-knot
  // colicin_t_unit_mol_m3 retain their measured knots and clamp unmeasured
  // boundary supplies monotonically to the nearest measured knot; oxygen
  // regimes with zero measured colicin knots receive the scalar fallback.
  void override_t_unit_patch(
      double t_unit_patch_mol_m3,
      interfaces_v2::TUnitRecalibrationStatus status);

  // Log-linear interpolation along supply_mult within fixed
  // (oxygen_regime, geometry_stratum), safely clamped at axis bounds.
  // Within any (stratum, oxygen_regime) containing measured
  // colicin_t_unit_mol_m3 knots, unmeasured boundary supplies clamp
  // monotonically to the nearest measured knot rather than falling back
  // discontinuously to scalar t_unit_patch_mol_m3; oxygen regimes with zero
  // measured colicin knots use clean scalar fallback transparently.
  [[nodiscard]] PatchTableEntryV2 lookup(
      double supply_mult,
      OxygenRegime oxygen_regime,
      GeometryStratum geometry_stratum) const;

  // Returns true if (geometry_stratum, oxygen_regime) is populated in this
  // loaded table.
  [[nodiscard]] bool has_stratum_regime(
      GeometryStratum geometry_stratum,
      OxygenRegime oxygen_regime) const noexcept;

  // Returns true if at least one populated supply knot for
  // (geometry_stratum, oxygen_regime) carries a positive measured
  // colicin_t_unit_mol_m3 distribution (distinguishing measured-knot
  // monotone-clamped regimes from scalar-fallback regimes).
  [[nodiscard]] bool has_measured_colicin_t_unit(
      GeometryStratum geometry_stratum,
      OxygenRegime oxygen_regime) const noexcept;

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
  // sparse-crypt density gate using locked INTERFACES_V2 C^1 mucus wash weight:
  //   k_clear_eff = k_clear_mucus_per_s * (1 - 0.75 * outer_retention)
  //   T_eff       = T_unit_patch_mol_m3 * f_P * (k_clear_ref / k_clear_eff)
  //   L_eff       = ligand_conc_mol_m3 * ligand_scale
  //   theta_tox   = (T_eff / Kd_tox) / (1 + T_eff / Kd_tox + L_eff / Kd_lig)
  //   h_rho       = rho_total^h / (rho_total^h + rho_half^h)
  //   k_kill      = kill_rate_per_s * theta_tox * overlap * h_rho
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
  [[nodiscard]] const UncertaintyPropagationV2&
  uncertainty_propagation() const noexcept {
    return uncertainty_;
  }
  [[nodiscard]] const interfaces_v2::MucusBarrierConfig&
  mucus_barrier_weights() const noexcept {
    return mucus_weights_;
  }
  [[nodiscard]] const std::optional<BiosafetyScopeBoundariesV2>&
  biosafety_scope_boundaries() const noexcept {
    return biosafety_scope_boundaries_;
  }
  [[nodiscard]] const std::vector<ValidationKnotV2>&
  validation_knots() const noexcept {
    return validation_knots_;
  }
  [[nodiscard]] const std::vector<double>& supply_axis() const noexcept {
    return supply_axis_;
  }
  [[nodiscard]] std::size_t entry_count() const noexcept {
    return populated_count_;
  }
  [[nodiscard]] bool is_schema_v2() const noexcept {
    return !provenance_.is_legacy_v1 &&
           provenance_.format_version == kExpectedFormatVersion &&
           provenance_.contract_id == kExpectedContractId;
  }

 private:
  static constexpr std::size_t kNumOxygenRegimes = 4;
  static constexpr std::size_t kNumGeometryStrata = 3;

  [[nodiscard]] std::size_t flat_index(GeometryStratum geom,
                                       OxygenRegime o2,
                                       std::size_t supply_idx) const noexcept;
  void verify_loaded_inv_a2() const;
  void clamp_unmeasured_colicin_t_unit_knots();

  PatchTableProvenance provenance_;
  ColicinKernelDefaultsV2 colicin_defaults_;
  UncertaintyPropagationV2 uncertainty_;
  interfaces_v2::MucusBarrierConfig mucus_weights_;
  std::optional<BiosafetyScopeBoundariesV2> biosafety_scope_boundaries_;
  std::vector<ValidationKnotV2> validation_knots_;
  std::vector<double> supply_axis_;
  std::vector<PatchTableEntryV2> entries_;  // indexed [geom][o2][supply]
  std::vector<bool> populated_;             // parallel occupancy bitmap
  std::size_t populated_count_ = 0;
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
