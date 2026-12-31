/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 1: Layer-2 mucus-segment configuration

   The Layer-2 segment couples many mucosal patches through a shared
   luminal pool. Parameterization comes from docs/SPEC13_MULTISCALE.md
   (Layer-2 table) and docs/CARBON_LADDER_CAMPAIGN.md (tabulated
   growth/capacity lookups). Everything is off by default
   (layer2.enabled = false) and leaves default-mode behaviour untouched.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_CONFIG_H
#define GUTIBM_LAYER2_CONFIG_H

#include "types.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace gutibm {

// Patch type is persistent per-patch host identity (review S6). Type
// fractions are anatomical inputs, not fittable parameters.
enum class PatchType : Int { Crypt = 0, ExposedProximal = 1, ExposedDistal = 2 };
constexpr Int kPatchTypeCount = 3;
const char* patch_type_name(PatchType t);

// Per-patch status is distinct from run-level TerminationCause (S5): a
// guarded patch is marked invalid locally without killing the run.
enum class PatchStatus : Int {
  Active = 0,
  BloomHalted = 1,
  SpatialHalted = 2,
};
const char* patch_status_name(PatchStatus s);

// Two loss channels feed the one luminal pool (S1).
enum class PacketKind : Int { Single = 0, Fragment = 1 };
const char* packet_kind_name(PacketKind k);

// Colicin ecological role for genotype-aware tabulated patches (PR-A3).
enum class StrainColicinRole : uint8_t {
  Neutral = 0,
  Producer = 1,
  Sensitive = 2,
  Resistant = 3,
};

struct Layer2TypeConfig {
  Real fraction = 0.0;                // anatomical fraction of all patches
  Real disruption_prob = 0.0;         // probability disrupted per contraction
  Real single_cell_loss_per_s = 0.0;  // first-order single-cell export rate
  Real supply_mult = 1.0;             // epithelial carbon amplitude vs 1x ladder arm
};

// Scheduled mucosal perturbation pulse (GAP-09 / #474).
// Fires once on the first step whose end time (time_ + dt) >= time_s.
// Empty `patch_types` targets all Active patch types.
struct Layer2Pulse {
  Real time_s = 0.0;                  // trigger simulation time (s), >= 0
  Real washout_fraction = 0.0;        // [0, 1] fraction flushed from targeted patches
  Real mortality_fraction = 0.0;      // [0, 1] fraction killed in-place
  std::vector<PatchType> patch_types; // empty = all patch types
};

struct Layer2AuditConfig {
  Int patch_index = -1;              // -1 disables the live-patch audit gate
  std::vector<Int> patch_indices;    // multi-slot live-patch indices (0..N)
  Real interval_s = 21600.0;         // discrepancy comparison cadence (6 h)
  Real tolerance = 0.25;             // |N_live - N_shadow| / max(N_shadow, 1) bound
  bool halt_on_exceed = true;        // terminate run vs record-only
  std::string lineage_file;          // CSV per-lineage live-patch census; empty off

  [[nodiscard]] bool has_live_patches() const {
    return patch_index >= 0 || !patch_indices.empty();
  }

  [[nodiscard]] std::vector<Int> resolved_patch_indices() const {
    if (!patch_indices.empty()) {
      return patch_indices;
    }
    if (patch_index >= 0) {
      return {patch_index};
    }
    return {};
  }
};

struct Layer2Config {
  bool enabled = false;

  Int n_patches = 200;
  Real patch_lateral_m = 300.0e-6;   // lateral extent of one patch
  Real patch_depth_m = 150.0e-6;     // mucus depth inside one patch
  Real mucus_thickness_m = 200.0e-6; // segment-level mucus thickness (CFU/cm^2)

  // Defaults at the midpoints of the SPEC13_MULTISCALE Layer-2 table:
  // crypt fraction 5-15%, exposed proximal 40-50%, exposed distal 35-50%;
  // crypt disruption 0.05-0.15, exposed 0.3-0.7; single-cell loss
  // 0.02-0.2 /h crypt-side of spec washout ranges.
  Layer2TypeConfig crypt{0.10, 0.10, 5.6e-6, 2.0};
  Layer2TypeConfig exposed_proximal{0.45, 0.50, 2.8e-5, 1.0};
  Layer2TypeConfig exposed_distal{0.45, 0.50, 5.6e-5, 0.5};

  Real contraction_rate_per_min = 0.5;    // segment contraction frequency
  Real agent_loss_fraction = 0.3;         // fraction of patch population per disruption
  Real transit_half_life_s = 14400.0;     // luminal transit half-life (2-8 h)
  Real reattach_prob_per_transit = 0.05;  // reattachment probability per transit
  Real establish_prob_single = 0.01;      // establishment kernel for single cells
  Real establish_ratio = 10.0;            // fragment:single establishment ratio
  // Continuous luminal inoculation of LIVE audit patches (F2b collapse
  // repair, 2026-12-31 diagnosis in
  // experiments/wave_f2/F2B_LIVE_PATCH_COLLAPSE_DIAGNOSIS.md): contraction
  // fragment harvesting drains live audit patches within hours while
  // lattice-pool re-entry is structurally inert (measured reseeds_cum=0 at
  // the lattice-calibrated rates; the pool inventory/transit clock cannot
  // carry the required flux at ANY reattach/establish probabilities). In
  // reality the mucosal surface is continuously bathed by a dense upstream
  // luminal community the reduced pool under-resolves. When > 0.0, live
  // audit patches enable the native Layer-1 immigration engine in
  // continuous mode at this rate (cells/s), injecting the patch's seeded
  // strain into the lumen-facing upper z slab (upper
  // `live_immigration_z_slab_fraction` of the patch depth). Structural
  // prior (Grade C), condition-invariant so cross-condition microscopy
  // contrasts remain interpretable; tabulated patch ecology is untouched.
  // 0.0 disables (legacy behavior, bit-identical).
  Real live_immigration_rate_per_s = 0.0;
  Real live_immigration_z_slab_fraction = 0.25;
  // Dimensionless inner-mucus accessibility in [0, 1]; 0.5 is the
  // legacy neutral point and exactly preserves the shipped uniform-patch
  // behaviour. Above 0.5, exposed patches are increasingly treated as
  // penetrated protective inner mucus: disruption and single-cell loss
  // interpolate toward the crypt row, contraction entrainment is bounded
  // to as low as 5% of baseline, local-pool export is bounded to as low
  // as 5% of baseline, per-transit reattachment is amplified by a
  // bounded 1x-15x factor, and establishment by a bounded 1x-3x factor.
  // Below 0.5, access to the protected Crypt/inner-mucus refuge is
  // attenuated by the penetration scale accessibility/0.5 (clipped to
  // [0, 1]); exposed outer-mucus patches remain accessible. This is the
  // local kernel used by the Layer-3 SPAT-10/SPAT-09 axial coupling. The
  // direction is measured (proximal murine mucus partly penetrable, distal
  // inner mucus largely bacteria-impenetrable: Ermund et al. 2013, AJP-GI,
  // DOI:10.1152/ajpgi.00046.2013; Jakobsson et al. 2014, EMBO Rep,
  // DOI:10.15252/embr.201439263), but the 0-1 mapping and bounded
  // retention coefficients are declared structural priors (Grade C), not
  // measured transfer coefficients. This is a reduced representation: the
  // simulated viable niche is outer mucus, while the SPAT-09/SPAT-10 evidence
  // is used only as an axial boundary on successful access/retention.
  Real mucus_accessibility = 0.5;

  // Decoupled C^1 smooth mucus barrier parameters (INTERFACES_V2 / PR-B1).
  // Sentinel -1.0 preserves legacy mucus_accessibility bit-identically.
  // When >= 0.0, each must be finite in [0.0, 1.0]:
  //   inner_penetration: linear steric entry probability alpha_in into inner
  //     mucus / crypts (zero piecewise kink).
  //   outer_retention: physical outer-mucus gel retention r_out governed by
  //     interfaces_v2::kLockedC1MucusWeights (w_disrupt=0.80, w_entrainment=0.85,
  //     w_wash=0.75, w_pool_exit=0.85 [floor 0.15], c_reattach_amp=8.0,
  //     c_establish_amp=2.0).
  Real inner_penetration = -1.0;
  Real outer_retention = -1.0;

  // Opt-in 2D patch lattice for spatial dispersal (PR-A3; COL-06 & SPAT-03).
  bool lattice_enabled = false;
  Int lattice_nx = 10;
  Int lattice_ny = 10;
  Real patch_spacing_um = 75.0;  // Mondragon-Palomino 2022 inter-crypt pitch
  Real lattice_p_local = 0.90;   // fraction routed to 8-neighbor Moore ring
  bool lattice_periodic_bc = true;

  // Opt-in PatchTableV2 & genotype-aware dual-stratum tabulated patches.
  bool use_patch_table_v2 = false;
  std::string patch_table_v2_path;
  bool allow_reference_patch_table_v2 = false;
  bool allow_legacy_v1_schema = false;
  bool genotype_aware_tabulated = false;
  bool colicin_enabled = false;
  // Quarantined T_unit_patch (INTERFACES_V2 / PR-B1): NaN by default; must be
  // explicitly JSON-injected with t_unit_recalibration_status whenever
  // colicin_enabled == true (unless supplied by a validated Schema v2 table).
  Real t_unit_patch_mol_m3 = std::numeric_limits<Real>::quiet_NaN();
  std::string t_unit_recalibration_status;
  std::string colicin_receptor = "BtuB";  // BtuB | FepA | CirA | FhuA
  Real colicin_ligand_conc_mol_m3 = 1.0e-9;  // 1 pM low-B12 baseline
  Real sos_basal_lysis_rate_per_s = 1.0e-5;
  bool use_dualzone_150um_stratum = false;
  std::vector<StrainColicinRole> strain_colicin_roles;

  // Spec 13 Phase 3 (Layer-3 coupling): growth-edge shedding sheds a
  // fraction of each step's tabulated births into the pool as Single
  // packets (spec mechanism 3, J = f_edge * mu * N). 0 disables and is
  // the Layer-2 default.
  Real edge_shed_fraction = 0.0;
  // High-bit prefix OR'd into the (patch_index + 1) << 32 cell-tag
  // bases so a chain of segments mints non-colliding tags. The Layer-3
  // driver sets one prefix per region; standalone Layer-2 runs leave
  // this 0.
  TagID tag_prefix = 0;

  // INTERFACES_V2 (PR-B2) Layer-3 coupling parameters (all inert by default
  // so standalone Layer-2 runs remain bit-identical).
  bool use_microcolony_kinetics = false;
  Real microcolony_lumen_carbon_mol_m3 = 5.0e-3;
  Real microcolony_c_mucin_baseline_mol_m3 = 2.0e-3;
  Real microcolony_km_carbon_mol_m3 = 5.0e-3;
  Real microcolony_mu_ref_scale = 1.0;
  std::array<Real, 3> microcolony_k_per_mm2{4.8e4, 6.5e4, 5.9e4};
  Real microcolony_k_scale = 1.0;
  bool mucosal_acid_inhibition_active = false;
  Real mucosal_background_scfa_mol_m3 = 0.0;
  Real mucosal_ph_effective = 7.05;
  // Small-host focal active patch limit (-1 or >= n_patches = all active).
  Int active_patch_limit = -1;

  Int occupancy_min_agents = 1;      // a patch counts occupied at >= this many cells

  Real initial_patch_fraction = 0.05;  // fraction of patches seeded at t=0
  Int initial_founder_cells = 10;      // founders per seeded patch
  Int initial_pool_cells = 0;          // optional extra single-cell packets at t=0

  // Patch-level guards (S4): relative bloom + spatial capacity at patch
  // level only; the absolute ladder applies to the segment mean below.
  // Raised to 100.0 so normal crypt incubation stays unhalted (<5%
  // BloomHalted); set to 0.0 to disable the relative-to-founder halt in
  // favor of spatial_capacity_cells() alone.
  Real bloom_factor = 100.0;           // halted when N > factor x baseline sustained (0 disables)
  Real bloom_sustain_s = 3600.0;       // sustained duration before halt
  Real spatial_packing_fraction = 0.6; // packing limit as fraction of close pack
  Real cell_radius_m = 0.5e-6;         // cell radius for the packing bound

  // Absolute density ladder applied to the segment mean only (S4).
  Real segment_dysbiosis_threshold = 0.0;  // cells/mL; 0 disables
  Real segment_guard_window_s = 1800.0;    // trailing window for the mean check
  Real invalid_patch_fraction_stop = 0.5;  // run stop when invalid fraction exceeds

  Layer2AuditConfig audit;

  // Live-slot physics policy (GAP-03 / #466, GAP-07 / #469):
  //   "ladder_compat" (default): preserves bit-identical legacy live-slot
  //     overrides (crypts_enabled = false, oxygen.enabled = false,
  //     k_ROS_* = 0.0) unless explicit opt-in flags below are enabled.
  //   "ladder_delivery": keeps ladder_compat crypt/oxygen overrides AND aligns
  //     live slots with the PatchTable ladder delivery regime
  //     (uptake_limit = "delivery", delivery_far_field_radius = 10 um,
  //     grid_dx = 4 um).
  //   "inherit": inherits outer chem_env.oxygen / k_ROS_* settings AND enables
  //     Layer-1 advection.crypts_enabled on PatchType::Crypt live patches.
  std::string live_physics_mode = "ladder_compat";
  // Canonical Layer-2 crypt pO2 baseline preset when live oxygen is active
  // (resolved_live_inherit_oxygen() == true):
  //   "tissue_robin_healthy_dtn" (default): 55 uM tissue reservoir,
  //     k = 6.0e-6 m/s, vbf_sink = 0.40 /s, matched DtN luminal outflow
  //     k_out = sqrt(D * vbf_sink) = 2.898275349237888e-5 m/s, face-extrapolated.
  //   "tissue_robin_antibiotic_dtn": 55 uM tissue reservoir, k = 6.0e-6 m/s,
  //     vbf_sink = 0.04 /s, matched DtN luminal outflow k_out = 9.165151389911680e-6 m/s.
  //   "tissue_robin_inflamed_dtn": 55 uM tissue reservoir, k = 3.6e-6 m/s,
  //     vbf_sink = 2.0e-4 /s, matched DtN luminal outflow k_out = 6.480740698407860e-7 m/s.
  //   "tissue_robin_healthy_legacy_neumann" / "tissue_robin_healthy": legacy
  //     regression-only Neumann top boundary (k = 1.2e-6 m/s, vbf_sink = 0.10 /s).
  //   "tissue_robin_healthy_150um": legacy 150 um Neumann preset.
  //   "tissue_robin_inflamed": legacy inflamed Neumann preset.
  //   "anoxic" / "o2_off": anoxic null (oxygen disabled).
  //   "inherit": pass through outer SimulationConfig oxygen settings unchanged.
  std::string live_oxygen_preset = "tissue_robin_healthy_dtn";
  bool live_crypt_flow_for_crypt_patches = false;
  bool live_inherit_oxygen = false;
  // Anti-double-counting control for Layer-2 PatchType::Crypt contraction
  // shelter when Layer-1 crypt flow shelter is active on a live Crypt patch:
  //   p_eff = p_crypt + (1 - scale) * max(0, p_exposed_proximal - p_crypt)
  // 0.0 (default) suppresses Layer-2 crypt contraction shelter on live Crypt
  // patches when Layer-1 crypt flow is active; 1.0 retains full Layer-2
  // crypt.disruption_prob alongside Layer-1 shelter (flagged in prov.json).
  Real live_crypt_contraction_shelter_scale = 0.0;
  // GAP-07 / #469: explicitly align live slots with PatchTable delivery mode
  // (uptake_limit = "delivery", delivery_far_field_radius = 10 um, dx = 4 um).
  bool live_align_patch_table_delivery = false;

  // GAP-09 / #474: optional scheduled washout/mortality perturbation pulses
  // (default empty = inert).
  std::vector<Layer2Pulse> pulses;

  std::string timeseries_file;        // CSV path; empty disables
  Int summary_interval_steps = 60;    // observables cadence
  std::string provenance_file;        // JSON run record; empty disables
  std::string checkpoint_file;        // HDF5 checkpoint path; empty disables
  Int checkpoint_interval_steps = 0;  // 0 = no periodic checkpoint
  bool checkpoint_final = false;      // write checkpoint at run end

  // Opt-in lean microscopy HDF5 snapshots (empty / 0 = disabled by default).
  std::string lean_snapshot_file;          // HDF5 snapshot path; empty disables
  Int lean_snapshot_interval_steps = 0;    // 0 = disabled
  Real lean_snapshot_z_barrier_um = 100.0;
  int lean_snapshot_n_z_bins = 38;
  Real lean_snapshot_patch_spacing_um = 75.0;
  int lean_snapshot_compression_level = 6;

  [[nodiscard]] bool resolved_live_crypt_flow() const {
    return live_crypt_flow_for_crypt_patches || live_physics_mode == "inherit";
  }

  [[nodiscard]] bool resolved_live_inherit_oxygen() const {
    return live_inherit_oxygen || live_physics_mode == "inherit";
  }

  [[nodiscard]] bool resolved_live_align_delivery() const {
    return live_align_patch_table_delivery ||
           live_physics_mode == "ladder_delivery";
  }

  [[nodiscard]] Real effective_live_crypt_disruption_prob() const {
    if (!resolved_live_crypt_flow()) {
      return crypt.disruption_prob;
    }
    const Real shelter = std::max<Real>(
        0.0, exposed_proximal.disruption_prob - crypt.disruption_prob);
    return std::clamp<Real>(
        crypt.disruption_prob +
            (1.0 - live_crypt_contraction_shelter_scale) * shelter,
        0.0, 1.0);
  }

  [[nodiscard]] bool live_crypt_double_counting_risk() const {
    return resolved_live_crypt_flow() &&
           live_crypt_contraction_shelter_scale > 0.0 &&
           crypt.disruption_prob < exposed_proximal.disruption_prob;
  }

  [[nodiscard]] bool has_decoupled_mucus() const {
    return inner_penetration >= 0.0 || outer_retention >= 0.0;
  }

  [[nodiscard]] Real effective_inner_penetration() const {
    if (inner_penetration >= 0.0) {
      return std::clamp<Real>(inner_penetration, 0.0, 1.0);
    }
    return std::clamp<Real>(mucus_accessibility / 0.5, 0.0, 1.0);
  }

  [[nodiscard]] Real effective_outer_retention() const {
    if (outer_retention >= 0.0) {
      return std::clamp<Real>(outer_retention, 0.0, 1.0);
    }
    return std::clamp<Real>(mucus_accessibility, 0.0, 1.0);
  }

  [[nodiscard]] bool resolved_genotype_aware_tabulated() const {
    return genotype_aware_tabulated || use_patch_table_v2 || lattice_enabled;
  }
};

// Validates live_physics_mode, live_crypt_contraction_shelter_scale, and all
// Layer2Pulse entries; throws ConfigError on invalid values.
void validate_layer2_live_physics_and_pulses(const Layer2Config& c);

// Validates decoupled mucus barrier, 2D patch lattice, PatchTableV2, and
// genotype-aware colicin fields (PR-A3); throws ConfigError on invalid values.
void validate_layer2_option_b_config(const Layer2Config& c);

}  // namespace gutibm

#endif  // GUTIBM_LAYER2_CONFIG_H
