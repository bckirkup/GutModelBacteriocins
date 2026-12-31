/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 1: Layer-2 mucus segment driver.
   See segment.h for the design contract mapping (S1/S2/S5/G2-G6).
   ----------------------------------------------------------------------- */

#include "segment.h"

#include "agent_transfer.h"
#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "metabolic_mode.h"
#include "patch_table.h"
#include "patch_table_v2.h"
#include "founder_genotype.h"
#include "mechanism_capability.h"
#include "mucin_diffusivity.h"
#include "oxygen_presets.h"
#include "plasmid.h"
#include "simulation.h"
#include "species_names.h"
#include "step_events.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>
#include <ranges>

namespace gutibm {

namespace {

constexpr uint64_t kGolden = 0x9e3779b97f4a7c15ULL;

uint64_t splitmix64(uint64_t x) {
  x += kGolden;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

uint64_t tag_hash(const char* tag) {
  uint64_t h = 0xcbf29ce484222325ULL;  // FNV-1a
  for (const char* c = tag; *c != '\0'; ++c) {
    h = (h ^ static_cast<unsigned char>(*c)) * 0x100000001b3ULL;
  }
  return h;
}

uint64_t hash_combine(uint64_t h, uint64_t v) {
  return splitmix64(h ^ v);
}

constexpr Real kLn2 = std::numbers::ln2;

// Cumulative biological kills inside a live patch: the only ledger
// channel that removes a cell without a packet (colicin/CDI/lysis
// mortalities are marked DEAD inside the embedded Simulation and reaped
// by remove_dead_agents). Outflow deaths are excluded — they reach the
// ledger as emigrants through the departure hook.
Int live_sos_lysis_deaths(const Simulation& sim) {
  // step_events holds the running (uncommitted) window; cumulative_events
  // is only advanced by commit_step_events_after_summary. Their sum is
  // invariant across summary commits, so per-step deltas stay correct.
  const StepEvents& ev = sim.step_events();
  const StepEvents& cu = sim.cumulative_events();
  return ev.mortality_lysis + cu.mortality_lysis;
}

Int live_toxin_kill_deaths(const Simulation& sim) {
  const StepEvents& ev = sim.step_events();
  const StepEvents& cu = sim.cumulative_events();
  return ev.mortality_colicin + ev.mortality_cdi +
         cu.mortality_colicin + cu.mortality_cdi;
}

Int live_prophage_lytic_deaths(const Simulation& sim) {
  const StepEvents& ev = sim.step_events();
  const StepEvents& cu = sim.cumulative_events();
  return ev.prophage_lytic_kills + cu.prophage_lytic_kills;
}

Int live_divisions(const Simulation& sim) {
  return sim.step_events().divisions + sim.cumulative_events().divisions;
}

Int live_immigrations(const Simulation& sim) {
  return sim.step_events().immigrations + sim.cumulative_events().immigrations;
}

}  // namespace

const char* patch_type_name(PatchType t) {
  using enum PatchType;
  switch (t) {
    case Crypt: return "crypt";
    case ExposedProximal: return "exposed_proximal";
    case ExposedDistal: return "exposed_distal";
  }
  return "unknown";
}

const char* patch_status_name(PatchStatus s) {
  using enum PatchStatus;
  switch (s) {
    case Active: return "active";
    case BloomHalted: return "bloom_halted";
    case SpatialHalted: return "spatial_halted";
  }
  return "unknown";
}

const char* packet_kind_name(PacketKind k) {
  switch (k) {
    case PacketKind::Single: return "single";
    case PacketKind::Fragment: return "fragment";
  }
  return "unknown";
}

// ── Seed mixing (G3) ─────────────────────────────────────────────────────

uint64_t MucusSegment::mix_seed(uint64_t seed, uint64_t a, uint64_t b) {
  return splitmix64(splitmix64(seed ^ splitmix64(a)) ^ splitmix64(b));
}

uint64_t MucusSegment::mix_seed(uint64_t seed, uint64_t a) {
  return splitmix64(seed ^ splitmix64(a));
}

uint64_t MucusSegment::mix_seed(uint64_t seed, const char* tag) {
  return splitmix64(seed ^ tag_hash(tag));
}

// ── Lifecycle ────────────────────────────────────────────────────────────

MucusSegment::MucusSegment() = default;
MucusSegment::~MucusSegment() = default;

const Layer2TypeConfig& MucusSegment::type_config(PatchType t) const {
  using enum PatchType;
  switch (t) {
    case Crypt: return cfg_->layer2.crypt;
    case ExposedProximal: return cfg_->layer2.exposed_proximal;
    case ExposedDistal: return cfg_->layer2.exposed_distal;
  }
  return cfg_->layer2.exposed_proximal;
}

bool MucusSegment::has_decoupled_mucus() const {
  return cfg_ != nullptr && cfg_->layer2.has_decoupled_mucus();
}

Real MucusSegment::effective_inner_penetration() const {
  return cfg_ != nullptr ? cfg_->layer2.effective_inner_penetration() : 1.0;
}

Real MucusSegment::effective_outer_retention() const {
  return cfg_ != nullptr ? cfg_->layer2.effective_outer_retention() : 0.5;
}

Real MucusSegment::accessibility_penetration_scale() const {
  if (has_decoupled_mucus()) {
    return effective_inner_penetration();
  }
  // The neutral legacy point is 0.5: at and above it protected
  // Crypt/inner-mucus targets are as accessible as in the shipped uniform
  // kernel. Below it, penetration into that protected niche declines
  // linearly in this reduced representation; exposed outer-mucus patches
  // remain accessible (see patch_access_weight).
  return std::clamp(cfg_->layer2.mucus_accessibility / 0.5, 0.0, 1.0);
}

Real MucusSegment::accessibility_shelter_weight() const {
  // Only penetration above the neutral legacy point confers additional
  // shelter; lower accessibility never makes exposed patches worse than
  // their anatomical baseline, it only attenuates successful penetration.
  return std::clamp((cfg_->layer2.mucus_accessibility - 0.5) / 0.5,
                    0.0, 1.0);
}

Real MucusSegment::effective_disruption_prob(PatchType type) const {
  const Real base = type_config(type).disruption_prob;
  if (type == PatchType::Crypt) {
    return base;
  }
  if (has_decoupled_mucus()) {
    const Real scale = interfaces_v2::kLockedC1MucusWeights.disrupt_scale(
        effective_outer_retention());
    return std::clamp<Real>(base * scale, 0.0, 1.0);
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return base;
  }
  const Real crypt = cfg_->layer2.crypt.disruption_prob;
  return std::lerp(base, crypt, shelter);
}

Real MucusSegment::effective_single_cell_loss_per_s(PatchType type) const {
  const Real base = type_config(type).single_cell_loss_per_s;
  if (type == PatchType::Crypt) {
    return base;
  }
  if (has_decoupled_mucus()) {
    const Real scale = interfaces_v2::kLockedC1MucusWeights.wash_scale(
        effective_outer_retention());
    return std::max<Real>(0.0, base * scale);
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return base;
  }
  const Real crypt = cfg_->layer2.crypt.single_cell_loss_per_s;
  return std::lerp(base, crypt, shelter);
}

Real MucusSegment::effective_agent_loss_fraction(PatchType type) const {
  const Real base = cfg_->layer2.agent_loss_fraction;
  if (type == PatchType::Crypt) {
    return base;
  }
  if (has_decoupled_mucus()) {
    const Real scale = interfaces_v2::kLockedC1MucusWeights.entrainment_scale(
        effective_outer_retention());
    return std::clamp<Real>(base * scale, 0.0, 1.0);
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return base;
  }
  // In this reduced representation, higher accessibility proxies stronger
  // local mucosal entrapment rather than literal occupation of the inner
  // layer. At most 95% of the entrainment is shielded even at full
  // accessibility; at the neutral legacy point the anatomical baseline is
  // recovered exactly.
  constexpr Real kMaxEntrainmentShelter = 0.95;
  const Real scale = std::max(1.0 - kMaxEntrainmentShelter * shelter, 0.05);
  return base * scale;
}

Real MucusSegment::effective_reattach_prob_per_transit() const {
  const Real base = cfg_->layer2.reattach_prob_per_transit;
  if (has_decoupled_mucus()) {
    const Real scale = interfaces_v2::kLockedC1MucusWeights.reattach_amp_scale(
        effective_outer_retention());
    return std::min<Real>(1.0, base * scale);
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return base;
  }
  // Penetrable mucus is represented as a stronger local mucosal reservoir
  // for shed cells. Use a bounded 1x-15x amplification rather than
  // interpolating toward unity. The coupling remains exact at the neutral
  // legacy point, cannot collapse the declared reattach_p0 sensitivity axis,
  // and stays probability-bounded even for exploratory large base values.
  // The 15x cap
  // is a Grade-C structural bound calibrated against the joint ADV-024
  // mixing-decoupling and ADV-015 demographic-null acceptance envelope; it
  // is not a literature-measured transfer coefficient.
  constexpr Real kMaxReattachmentAmplification = 15.0;
  const Real scale =
      1.0 + (kMaxReattachmentAmplification - 1.0) * shelter;
  return std::min(1.0, base * scale);
}

Real MucusSegment::effective_establish_prob_single() const {
  const Real base = cfg_->layer2.establish_prob_single;
  if (has_decoupled_mucus()) {
    const Real scale = interfaces_v2::kLockedC1MucusWeights.establish_amp_scale(
        effective_outer_retention());
    return std::min<Real>(1.0, base * scale);
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return base;
  }
  // Contact with penetrable mucus is not the same as successful anchoring.
  // The accessibility coupling therefore also amplifies the single-cell
  // establishment kernel, but only by a bounded 1x-3x factor
  // (neutral -> full accessibility). This is a Grade-C structural prior;
  // no mucus-penetration paper reports an establishment probability.
  constexpr Real kMaxEstablishmentAmplification = 3.0;
  const Real scale =
      1.0 + (kMaxEstablishmentAmplification - 1.0) * shelter;
  return std::min(1.0, base * scale);
}

Real MucusSegment::pool_exit_rate_scale() const {
  if (has_decoupled_mucus()) {
    return interfaces_v2::kLockedC1MucusWeights.pool_exit_scale(
        effective_outer_retention());
  }
  const Real shelter = accessibility_shelter_weight();
  if (shelter <= 0.0) {
    return 1.0;
  }
  // The same entrapment slows irreversible export of the local pool. This
  // is a bounded residence-time multiplier (at most 20x at full
  // accessibility) and is exactly 1x at the neutral legacy point.
  constexpr Real kMaxPoolExitShelter = 0.95;
  return std::max(1.0 - kMaxPoolExitShelter * shelter, 0.05);
}

Real MucusSegment::patch_access_weight(PatchType type) const {
  // The model's viable niche is outer mucus, so the distal inner-mucus
  // barrier must not sterilize every exposed outer-mucus patch. It instead
  // restricts access to the protected Crypt/inner-mucus refuge; exposed
  // patches remain anatomically accessible. High proximal accessibility is
  // represented by the retention/shelter coupling above rather than by
  // redrawing patch anatomy.
  if (type != PatchType::Crypt) {
    return 1.0;
  }
  return accessibility_penetration_scale();
}

Real MucusSegment::effective_mucosal_acid_inhibition() const {
  const Layer2Config& c = cfg_->layer2;
  if (!c.mucosal_acid_inhibition_active ||
      c.mucosal_background_scfa_mol_m3 <= 0.0) {
    return 0.0;
  }
  const auto& met = cfg_->fixes.metabolism;
  return metabolic_mode::acid_inhibition(
      c.mucosal_background_scfa_mol_m3, c.mucosal_ph_effective,
      met.acetate_pKa, met.acid_inhibition_Ki, met.acid_inhibition_max);
}

Int MucusSegment::active_focal_patch_count() const {
  Int count = 0;
  for (const Patch& patch : patches_) {
    if (patch.focal_active) {
      ++count;
    }
  }
  return count;
}

Real MucusSegment::reattachment_surface_scale() const {
  // Multiplying the attempt probability by this mean access weight and then
  // drawing a weighted target is not double-counting: the conditional target
  // draw divides by the same total weight, so the marginal attempt rate into
  // patch i is proportional to its own access weight.
  if (patches_.empty()) {
    return 1.0;
  }
  const bool all_focal =
      active_focal_patch_count() == static_cast<Int>(patches_.size());
  if (accessibility_penetration_scale() >= 1.0 && all_focal) {
    return 1.0;
  }
  Real weighted = 0.0;
  Int active_count = 0;
  for (const Patch& patch : patches_) {
    if (!patch.focal_active) continue;
    ++active_count;
    weighted += patch_access_weight(patch.type);
  }
  if (active_count <= 0) {
    return 0.0;
  }
  return std::clamp(weighted / static_cast<Real>(active_count), 0.0, 1.0);
}

Int MucusSegment::draw_target_patch(RNG& rng) const {
  const bool all_focal =
      active_focal_patch_count() == static_cast<Int>(patches_.size());
  if (all_focal && accessibility_penetration_scale() >= 1.0) {
    return rng.randint(0, static_cast<Int>(patches_.size()) - 1);
  }
  if (all_focal) {
    // Preserve exact legacy RNG draw count (randint + uniform) when all
    // patches are focal-active and penetration < 1.0.
    (void)rng.randint(0, static_cast<Int>(patches_.size()) - 1);
  }
  Real total_weight = 0.0;
  Int last_active_id = -1;
  for (const Patch& patch : patches_) {
    if (!patch.focal_active) continue;
    total_weight += patch_access_weight(patch.type);
    last_active_id = patch.id;
  }
  if (total_weight <= 0.0) {
    return -1;
  }
  Real u = rng.uniform() * total_weight;
  for (const Patch& patch : patches_) {
    if (!patch.focal_active) continue;
    const Real weight = patch_access_weight(patch.type);
    if (u < weight) {
      return patch.id;
    }
    u -= weight;
  }
  return last_active_id;
}

Real MucusSegment::patch_volume_mL() const {
  const Real v_m3 =
      cfg_->layer2.patch_lateral_m * cfg_->layer2.patch_lateral_m *
      cfg_->layer2.patch_depth_m;
  return v_m3 * 1.0e6;  // m^3 -> mL
}

Int MucusSegment::spatial_capacity_cells() const {
  const Real cell_vol =
      (4.0 / 3.0) * PI * std::pow(cfg_->layer2.cell_radius_m, 3);
  const Real patch_vol = cfg_->layer2.patch_lateral_m *
                         cfg_->layer2.patch_lateral_m *
                         cfg_->layer2.patch_depth_m;
  const Real cap = cfg_->layer2.spatial_packing_fraction * patch_vol / cell_vol;
  return static_cast<Int>(std::floor(cap));
}

void validate_layer2_live_physics_and_pulses(const Layer2Config& c) {
  if (c.live_physics_mode != "ladder_compat" &&
      c.live_physics_mode != "ladder_delivery" &&
      c.live_physics_mode != "inherit") {
    throw ConfigError(
        "layer2.live_physics_mode must be 'ladder_compat', 'ladder_delivery', "
        "or 'inherit'");
  }
  if (!oxygen_presets::lookup_robin_preset(c.live_oxygen_preset).has_value() &&
      c.live_oxygen_preset != "anoxic" &&
      c.live_oxygen_preset != "o2_off" &&
      c.live_oxygen_preset != "inherit") {
    throw ConfigError(
        "layer2.live_oxygen_preset must be 'tissue_robin_healthy_dtn', "
        "'tissue_robin_antibiotic_dtn', 'tissue_robin_inflamed_dtn', "
        "'tissue_robin_healthy_legacy_neumann', 'tissue_robin_healthy', "
        "'tissue_robin_healthy_150um', 'tissue_robin_inflamed', 'anoxic', "
        "'o2_off', or 'inherit'");
  }
  if (!std::isfinite(c.live_crypt_contraction_shelter_scale) ||
      c.live_crypt_contraction_shelter_scale < 0.0 ||
      c.live_crypt_contraction_shelter_scale > 1.0) {
    throw ConfigError(
        "layer2.live_crypt_contraction_shelter_scale must be in [0, 1]");
  }
  for (const auto& pulse : c.pulses) {
    if (!std::isfinite(pulse.time_s) || pulse.time_s < 0.0) {
      throw ConfigError("layer2.pulses[].time_s must be finite and >= 0");
    }
    if (!std::isfinite(pulse.washout_fraction) ||
        pulse.washout_fraction < 0.0 || pulse.washout_fraction > 1.0) {
      throw ConfigError(
          "layer2.pulses[].washout_fraction must be finite and in [0, 1]");
    }
    if (!std::isfinite(pulse.mortality_fraction) ||
        pulse.mortality_fraction < 0.0 || pulse.mortality_fraction > 1.0) {
      throw ConfigError(
          "layer2.pulses[].mortality_fraction must be finite and in [0, 1]");
    }
    if (pulse.washout_fraction + pulse.mortality_fraction > 1.0) {
      throw ConfigError(
          "layer2.pulses[] washout_fraction + mortality_fraction must be <= 1");
    }
  }
}

void validate_layer2_lean_snapshot_config(const Layer2Config& c) {
  if (c.lean_snapshot_interval_steps < 0) {
    throw ConfigError("layer2.lean_snapshot_interval_steps must be >= 0");
  }
  if (!std::isfinite(c.lean_snapshot_z_barrier_um) ||
      c.lean_snapshot_z_barrier_um <= 0.0) {
    throw ConfigError(
        "layer2.lean_snapshot_z_barrier_um must be finite and > 0");
  }
  if (c.lean_snapshot_n_z_bins <= 0) {
    throw ConfigError("layer2.lean_snapshot_n_z_bins must be > 0");
  }
  if (!std::isfinite(c.lean_snapshot_patch_spacing_um) ||
      c.lean_snapshot_patch_spacing_um <= 0.0) {
    throw ConfigError(
        "layer2.lean_snapshot_patch_spacing_um must be finite and > 0");
  }
  if (c.lean_snapshot_compression_level < 0 ||
      c.lean_snapshot_compression_level > 9) {
    throw ConfigError(
        "layer2.lean_snapshot_compression_level must be in [0, 9]");
  }
#ifndef GUTIBM_HDF5
  if (!c.lean_snapshot_file.empty()) {
    throw ConfigError(
        "layer2.lean_snapshot_file requires a GUTIBM_HDF5 build");
  }
#else
  if (!c.lean_snapshot_file.empty() && c.lean_snapshot_interval_steps <= 0) {
    throw ConfigError(
        "layer2.lean_snapshot_interval_steps must be > 0 when "
        "layer2.lean_snapshot_file is set");
  }
#endif
}

void MucusSegment::validate_config() const {
  const Layer2Config& c = cfg_->layer2;
  if (c.n_patches <= 0) {
    throw ConfigError("layer2.n_patches must be > 0");
  }
  if (const Real fsum = c.crypt.fraction + c.exposed_proximal.fraction +
                        c.exposed_distal.fraction;
      fsum <= 0.0) {
    throw ConfigError("layer2 patch-type fractions sum to zero");
  }
  if (c.occupancy_min_agents < 1) {
    throw ConfigError("layer2.occupancy_min_agents must be >= 1");
  }
  if (c.contraction_rate_per_min < 0.0 || c.agent_loss_fraction < 0.0 ||
      c.agent_loss_fraction > 1.0) {
    throw ConfigError("layer2 contraction/loss parameters out of range");
  }
  if (c.establish_prob_single < 0.0 || c.establish_prob_single > 1.0 ||
      c.establish_ratio < 0.0) {
    throw ConfigError("layer2 establishment parameters out of range");
  }
  if (!std::isfinite(c.mucus_accessibility) || c.mucus_accessibility < 0.0 ||
      c.mucus_accessibility > 1.0) {
    throw ConfigError("layer2.mucus_accessibility must be finite and in [0, 1]");
  }
  if (c.edge_shed_fraction < 0.0 || c.edge_shed_fraction > 1.0 ||
      c.tag_prefix < 0) {
    throw ConfigError("layer2 edge_shed_fraction/tag_prefix out of range");
  }
  if (cfg_->initial_strains.empty()) {
    throw ConfigError("layer2 requires at least one initial_strains entry");
  }
  validate_layer2_live_physics_and_pulses(c);
  validate_layer2_option_b_config(c);
  validate_layer2_lean_snapshot_config(c);
  if (c.audit.patch_index != -1 && !c.audit.patch_indices.empty()) {
    throw ConfigError(
        "layer2 cannot specify both audit.patch_index and audit.patch_indices");
  }
  if (c.audit.patch_index < -1 || c.audit.patch_index >= c.n_patches) {
    throw ConfigError("layer2.audit_patch_index out of range");
  }
  for (size_t i = 0; i < c.audit.patch_indices.size(); ++i) {
    const Int idx = c.audit.patch_indices[i];
    if (idx < 0 || idx >= c.n_patches) {
      throw ConfigError("layer2.audit.patch_indices entry out of range");
    }
    for (size_t j = 0; j < i; ++j) {
      if (c.audit.patch_indices[j] == idx) {
        throw ConfigError(
            "layer2.audit.patch_indices contains duplicate patch index");
      }
    }
  }
  // Capability limit: with no live patch the tabulated segment executes
  // no mechanism — a config sweeping mechanism parameters would produce
  // identical outputs, so report it instead of accepting the sweep.
  if (!c.audit.has_live_patches()) {
    const CapabilityContext cap_ctx =
        (cfg_->layer3.enabled &&
         (cfg_->layer3.ecology_v2_enabled || cfg_->layer3.use_patch_table_v2))
            ? CapabilityContext::TrackCEcologyLayer3
            : CapabilityContext::LegacyTabulatedLayer3;
    if (const auto dead = unexecuted_mechanism_params(*cfg_, cap_ctx);
        !dead.empty()) {
      std::string keys;
      for (const auto& k : dead) {
        keys += " " + k;
      }
      throw ConfigError(
          "layer2 executes no mechanism-dynamics parameters (no live "
          "patch):" + keys +
          ". Founder genotype state still propagates; to execute a "
          "mechanism use a live Simulation or the audit slot.");
    }
  }
}

void MucusSegment::assign_patch_types() {
  const Layer2Config& c = cfg_->layer2;
  const Real fsum = c.crypt.fraction + c.exposed_proximal.fraction +
                    c.exposed_distal.fraction;
  const Real p_crypt = c.crypt.fraction / fsum;
  const Real p_prox = p_crypt + c.exposed_proximal.fraction / fsum;
  using enum PatchType;
  for (auto& patch : patches_) {
    const Real u = patch.rng.uniform();
    if (u < p_crypt) {
      patch.type = Crypt;
    } else if (u < p_prox) {
      patch.type = ExposedProximal;
    } else {
      patch.type = ExposedDistal;
    }
    patch.focal_active = true;
  }
  apply_focal_active_mask();
}

void MucusSegment::apply_focal_active_mask() {
  const Layer2Config& c = cfg_->layer2;
  for (auto& patch : patches_) {
    patch.focal_active = true;
  }
  if (c.active_patch_limit <= 0 ||
      c.active_patch_limit >= static_cast<Int>(patches_.size())) {
    return;
  }
  const Int n_target = std::max<Int>(0, c.active_patch_limit);
  std::array<Int, kPatchTypeCount> avail{};
  for (const auto& patch : patches_) {
    ++avail[static_cast<size_t>(to_underlying(patch.type))];
  }
  std::array<Int, kPatchTypeCount> quota{};
  const Real n_tot = static_cast<Real>(patches_.size());
  Int assigned = 0;
  for (Int t = 0; t < kPatchTypeCount; ++t) {
    const auto ti = static_cast<size_t>(t);
    const Real share =
        static_cast<Real>(n_target) * static_cast<Real>(avail[ti]) / n_tot;
    quota[ti] = std::min<Int>(avail[ti], static_cast<Int>(std::floor(share)));
    assigned += quota[ti];
  }
  while (assigned < n_target) {
    size_t best_t = 0;
    Real best_rem = -1.0;
    for (Int t = 0; t < kPatchTypeCount; ++t) {
      const auto ti = static_cast<size_t>(t);
      if (quota[ti] >= avail[ti]) continue;
      const Real ideal =
          static_cast<Real>(n_target) * static_cast<Real>(avail[ti]) / n_tot;
      const Real rem = ideal - static_cast<Real>(quota[ti]);
      if (rem > best_rem) {
        best_rem = rem;
        best_t = ti;
      }
    }
    if (best_rem < 0.0) break;
    ++quota[best_t];
    ++assigned;
  }
  std::array<Int, kPatchTypeCount> kept{};
  for (auto& patch : patches_) {
    const auto ti = static_cast<size_t>(to_underlying(patch.type));
    if (kept[ti] < quota[ti]) {
      patch.focal_active = true;
      ++kept[ti];
    } else {
      patch.focal_active = false;
    }
  }
}

namespace {

// One founder cell with the full initial_strains[] declaration applied —
// same genotype the live Simulation gives founders (founder_genotype.h):
// receptor expression and RESISTANT state, configured plasmid clusters
// followed by the scoped Layer-2/3 mucin diffusivity model, CDI fields.
void make_founder(Patch& patch,
                  const SimulationConfig::InitialStrain& strain,
                  const SimulationConfig& cfg) {
  const Vec3 pos{0.5 * cfg.layer2.patch_lateral_m,
                 0.5 * cfg.layer2.patch_lateral_m,
                 0.5 * cfg.layer2.patch_depth_m};
  Agent a = Agent::create_default(patch.next_cell_tag++, strain.type, pos,
                                  strain.mu_max);
  a.genome.lineage_id = a.identity.tag;  // each founder roots a lineage
  a.genome.parent_id = 0;
  apply_founder_genotype(a, strain, cfg);
  mucin_diffusivity::apply_to_founder(a, strain.plasmids, cfg);
  patch.colonists.push_back(std::move(a));
}

// Proportional n_i ~ cells * strain.count / total_count; the last strain
// absorbs the rounding remainder.
Int proportional_share(Int cells, const SimulationConfig::InitialStrain& strain,
                       Int total_strain_count, bool is_last, Int remaining) {
  if (is_last) {
    return std::clamp<Int>(remaining, 0, cells);
  }
  const auto n = static_cast<Int>(
      std::llround(static_cast<Real>(cells) *
                   static_cast<Real>(strain.count) /
                   static_cast<Real>(total_strain_count)));
  return std::clamp<Int>(n, 0, remaining);
}

}  // namespace

void MucusSegment::seed_initial_colonists() {
  const Layer2Config& c = cfg_->layer2;
  Int total_strain_count = 0;
  for (const auto& s : cfg_->initial_strains) {
    total_strain_count += std::max<Int>(s.count, 0);
  }
  if (total_strain_count <= 0) {
    throw ConfigError("layer2 initial_strains have zero total count");
  }
  Int effective_founders = c.initial_founder_cells;
  if (c.use_microcolony_kinetics && c.microcolony_k_scale < 1.0) {
    const Real patch_area_mm2 =
        c.patch_lateral_m * c.patch_lateral_m * 1.0e6;
    const Real k_min = *std::ranges::min_element(c.microcolony_k_per_mm2) *
                       patch_area_mm2 * c.microcolony_k_scale;
    const auto half_k =
        static_cast<Int>(std::llround(std::max<Real>(1.0, 0.5 * k_min)));
    effective_founders =
        std::max<Int>(1, std::min<Int>(effective_founders, half_k));
  }
  for (auto& patch : patches_) {
    if (!patch.focal_active) continue;
    if (!patch.rng.bernoulli(c.initial_patch_fraction)) continue;
    // At low axial accessibility the initial mucosal residents are
    // weighted by the same inner-mucus access law as later reattachment.
    // The neutral/high-accessibility path consumes no extra random draw,
    // preserving the legacy stream exactly there.
    if (const Real initial_access = patch_access_weight(patch.type);
        initial_access < 1.0 && !patch.rng.bernoulli(initial_access)) {
      continue;
    }
    // Proportional founder split over the configured strains.
    Int remaining = effective_founders;
    for (size_t si = 0; si < cfg_->initial_strains.size(); ++si) {
      const auto& strain = cfg_->initial_strains[si];
      auto n = static_cast<Int>(
          std::llround(static_cast<Real>(effective_founders) *
                       static_cast<Real>(strain.count) /
                       static_cast<Real>(total_strain_count)));
      if (si + 1 == cfg_->initial_strains.size()) {
        n = remaining;  // last strain absorbs rounding remainder
      }
      n = std::clamp<Int>(n, 0, remaining);
      remaining -= n;
      for (Int i = 0; i < n; ++i) {
        make_founder(patch, strain, *cfg_);
      }
    }
  }
  for (auto& patch : patches_) {
    patch.baseline_count = static_cast<Int>(patch.colonists.size());
  }
}

void MucusSegment::seed_initial_pool() {
  const Layer2Config& c = cfg_->layer2;
  // Optional pre-seeded singles in the pool — same founder genotype as
  // patch colonists, split proportionally over the configured strains.
  Int total_strain_count = 0;
  for (const auto& s : cfg_->initial_strains) {
    total_strain_count += std::max<Int>(s.count, 0);
  }
  Int remaining = c.initial_pool_cells;
  for (size_t si = 0; si < cfg_->initial_strains.size(); ++si) {
    const auto& strain = cfg_->initial_strains[si];
    const Int n = proportional_share(c.initial_pool_cells, strain,
                                     total_strain_count,
                                     si + 1 == cfg_->initial_strains.size(),
                                     remaining);
    remaining -= n;
    for (Int i = 0; i < n; ++i) {
      Agent a = Agent::create_default(next_tag_++, strain.type,
                                      Vec3{0, 0, 0}, strain.mu_max);
      a.genome.lineage_id = a.identity.tag;
      apply_founder_genotype(a, strain, *cfg_);
      mucin_diffusivity::apply_to_founder(a, strain.plasmids, *cfg_);
      const uint64_t key =
          mix_seed(static_cast<uint64_t>(a.identity.tag),
                   tag_hash("pool_origin"));
      push_packet(PacketKind::Single, {std::move(a)}, key);
    }
  }
}

void MucusSegment::admissibility_check() const {
  const Int cap = spatial_capacity_cells();
  for (const auto& patch : patches_) {
    if (static_cast<Int>(patch.colonists.size()) > cap) {
      throw ConfigError(
          std::format("layer2 startup inadmissible: patch {} seeds {} cells "
                      "above spatial capacity {}",
                      patch.id, patch.colonists.size(), cap));
    }
  }
  const SegmentObservables obs = observables();
  if (cfg_->layer2.segment_dysbiosis_threshold > 0.0 &&
      obs.segment_mean_cfu_ml >= cfg_->layer2.segment_dysbiosis_threshold) {
    throw ConfigError(
        std::format("layer2 startup inadmissible: initial segment mean "
                    "{:.3e} cells/mL exceeds absolute ladder {}",
                    obs.segment_mean_cfu_ml,
                    cfg_->layer2.segment_dysbiosis_threshold));
  }
}

void MucusSegment::init(const SimulationConfig& cfg) {
  cfg_ = &cfg;
  validate_config();
  table_ = std::make_unique<PatchTable>();

  const Layer2Config& c = cfg.layer2;
  contraction_stream_.seed(mix_seed(cfg.seed, "contraction"));
  init_stream_.seed(mix_seed(cfg.seed, "init"));

  patches_.clear();
  patches_.resize(static_cast<size_t>(c.n_patches));
  order_.resize(static_cast<size_t>(c.n_patches));
  std::iota(order_.begin(), order_.end(), 0);
  pool_.clear();
  live_.clear();
  ledger_ = {};
  mean_window_.clear();
  audit_records_.clear();
  halted_patches_.clear();
  pulse_fired_.assign(c.pulses.size(), false);
  pulse_events_.clear();
  time_ = 0.0;
  step_count_ = 0;
  resumed_from_checkpoint_ = false;
  next_packet_id_ = 0;
  termination_cause_ = TerminationCause::IncompleteUnknown;
  termination_detail_.clear();
  genotype_tabulated_active_ = false;
  table_v2_.reset();
  patch_table_version_.clear();
  strain_roles_.clear();
  pool_by_strain_.clear();
  pool_single_by_strain_.clear();
  pool_fragment_by_strain_.clear();
  cont_ledger_ = {};
  f_producer_initial_ = 0.0;
  cum_sos_lyses_ = 0.0;
  cum_colicin_kills_ = 0.0;
  max_ledger_rel_err_ = 0.0;
  live_genotype_shadows_.clear();

  for (size_t i = 0; i < patches_.size(); ++i) {
    patches_[i].id = static_cast<Int>(i);
    patches_[i].next_cell_tag =
        c.tag_prefix |
        (static_cast<TagID>(static_cast<int64_t>(i) + 1) << 32);
    patches_[i].rng.seed(mix_seed(cfg.seed, static_cast<uint64_t>(i)));
  }
  next_tag_ =
      c.tag_prefix | ((static_cast<TagID>(c.n_patches) + 1) << 32);

  assign_patch_types();
  seed_initial_colonists();

  seed_initial_pool();

  init_live_slots();
  if (c.resolved_genotype_aware_tabulated()) {
    init_genotype_tabulated();
  }
  admissibility_check();

  Int stocks = 0;
  for (const auto& patch : patches_) {
    stocks += patch_count(patch);
  }
  for (const auto& packet : pool_) {
    stocks += static_cast<Int>(packet.cells.size());
  }
  ledger_.initial_cells = stocks;

  audit_next_time_ = c.audit.has_live_patches() ? c.audit.interval_s : -1;
}

Int MucusSegment::patch_count(const Patch& patch) const {
  if (patch.live) {
    const auto it = live_.find(patch.id);
    if (it == live_.end()) return 0;
    // Stocks are live cells only: CDI-killed agents persist as corpses
    // inside the Simulation and must not count here (their death was
    // already booked to ledger_.biological_deaths at mark time).
    Int n = 0;
    for (const auto& a : it->second.sim->agents()) {
      if (a.state != PhenoState::DEAD) ++n;
    }
    return n;
  }
  if (genotype_tabulated_active_) {
    Real total = 0.0;
    for (const Real v : patch.n_inner_by_strain) {
      total += v;
    }
    for (const Real v : patch.n_outer_by_strain) {
      total += v;
    }
    return static_cast<Int>(std::llround(total));
  }
  return static_cast<Int>(patch.colonists.size());
}

void MucusSegment::push_packet(PacketKind kind, std::vector<Agent> cells,
                               uint64_t stream_key) {
  if (cells.empty()) return;
  LuminalPacket packet;
  packet.id = next_packet_id_++;
  packet.kind = kind;
  packet.cells = std::move(cells);
  packet.entry_time = time_;
  packet.rng.seed(mix_seed(cfg_->seed, stream_key));
  pool_.push_back(std::move(packet));
}

// ── Tabulated patch mechanics ────────────────────────────────────────────

void MucusSegment::grow_tabulated(Patch& patch, Real dt, bool ledger) {
  if (!patch.focal_active) return;
  const auto n = static_cast<Int>(patch.colonists.size());
  if (n == 0) return;
  const Layer2Config& c = cfg_->layer2;
  const Real a_muc = effective_mucosal_acid_inhibition();
  Real k = 0.0;
  Real g = 0.0;
  if (c.use_microcolony_kinetics) {
    const Real c_eff =
        c.microcolony_c_mucin_baseline_mol_m3 +
        c.microcolony_lumen_carbon_mol_m3;
    const Real f_mon = c_eff / (c_eff + c.microcolony_km_carbon_mol_m3);
    constexpr Real kRefC = 0.010;
    const Real f_ref = kRefC / (kRefC + c.microcolony_km_carbon_mol_m3);
    const Real supply_factor = std::min<Real>(1.15, f_mon / f_ref);
    const Real patch_area_mm2 =
        c.patch_lateral_m * c.patch_lateral_m * 1.0e6;
    const auto t_idx = static_cast<size_t>(to_underlying(patch.type));
    k = std::max<Real>(
        1.0, c.microcolony_k_per_mm2[t_idx] * patch_area_mm2 *
                 c.microcolony_k_scale);
    Real mu_gross_h = 0.0;
    using enum PatchType;
    if (patch.type == Crypt) {
      mu_gross_h = 1.05 * std::min<Real>(1.0, 0.70 + 0.30 * supply_factor);
    } else if (patch.type == ExposedProximal) {
      mu_gross_h = 1.80 * supply_factor;
    } else {
      mu_gross_h = 1.78 * supply_factor;
    }
    mu_gross_h *= c.microcolony_mu_ref_scale;
    g = std::min<Real>(1.80 / 3600.0, (mu_gross_h / 3600.0) * (1.0 - a_muc));
  } else {
    const auto& tc = type_config(patch.type);
    k = table_->capacity_cells(tc.supply_mult, patch_volume_mL());
    g = table_->growth_rate(tc.supply_mult) * (1.0 - a_muc);
  }
  const Real mean_births =
      g * static_cast<Real>(n) *
      std::max(0.0, 1.0 - static_cast<Real>(n) / k) * dt;
  const Int births = patch.rng.poisson(mean_births);
  for (Int i = 0; i < births; ++i) {
    const Int parent_idx = patch.rng.randint(0, n - 1);
    Agent daughter = patch.colonists[static_cast<size_t>(parent_idx)];
    daughter.identity.tag = patch.next_cell_tag++;
    daughter.genome.parent_id =
        patch.colonists[static_cast<size_t>(parent_idx)].identity.tag;
    daughter.genome.generation++;
    patch.colonists.push_back(std::move(daughter));
  }
  if (ledger) {
    ledger_.births += births;
  }

  // Layer-3 growth-edge shedding: a fraction of the newborn cohort is
  // shed at the colony margin into the pool. Draws come from the
  // patch-keyed stream (G3). The shadow keeps the draw and the colonist
  // removal so its trajectory stays consistent; only the ledger and the
  // real pool are skipped.
  const Real f_edge = cfg_->layer2.edge_shed_fraction;
  if (f_edge > 0.0 && births > 0) {
    const Int n_shed = std::min<Int>(
        births,
        patch.rng.poisson(f_edge * static_cast<Real>(births)));
    std::vector<Agent> shed;
    shed.reserve(static_cast<size_t>(n_shed));
    for (Int i = 0; i < n_shed; ++i) {
      shed.push_back(std::move(patch.colonists.back()));
      patch.colonists.pop_back();
    }
    if (ledger) {
      ledger_.edge_departures += n_shed;
      push_packet(PacketKind::Single, std::move(shed),
                  mix_seed(static_cast<uint64_t>(patch.id),
                           static_cast<uint64_t>(step_count_),
                           tag_hash("edge")));
    }
  }
}

void MucusSegment::contract_tabulated(Patch& patch, bool ledger) {
  const Real f = effective_agent_loss_fraction(patch.type);
  std::vector<Agent> fragment;
  auto& cells = patch.colonists;
  const size_t before = cells.size();
  size_t write = 0;
  for (size_t i = 0; i < before; ++i) {
    if (patch.rng.bernoulli(f)) {
      fragment.push_back(std::move(cells[i]));
    } else {
      if (write != i) {
        cells[write] = std::move(cells[i]);
      }
      ++write;
    }
  }
  cells.resize(write);
  if (!ledger) return;
  ledger_.contraction_departures += static_cast<Int>(fragment.size());
  const uint64_t key = mix_seed(static_cast<uint64_t>(patch.id),
                                static_cast<uint64_t>(step_count_));
  push_packet(PacketKind::Fragment, std::move(fragment), key);
}

void MucusSegment::washout_tabulated(Patch& patch, Real dt, bool ledger) {
  const Real rate = effective_single_cell_loss_per_s(patch.type);
  if (rate <= 0.0) return;
  auto& cells = patch.colonists;
  std::vector<std::pair<uint64_t, Agent>> departed;
  size_t write = 0;
  for (size_t i = 0; i < cells.size(); ++i) {
    if (patch.rng.bernoulli(rate * dt)) {
      departed.emplace_back(
          mix_seed(static_cast<uint64_t>(cells[i].identity.tag),
                   static_cast<uint64_t>(patch.id)),
          std::move(cells[i]));
    } else {
      if (write != i) {
        cells[write] = std::move(cells[i]);
      }
      ++write;
    }
  }
  cells.resize(write);
  if (!ledger) return;
  for (auto& [tag, cell] : departed) {
    push_packet(PacketKind::Single, {std::move(cell)}, tag);
    ++ledger_.washout_departures;
  }
}

// ── Live patch (audit gate) ──────────────────────────────────────────────

namespace {

void configure_live_oxygen(SimulationConfig& live, bool inherit_oxygen,
                           std::string_view oxygen_preset) {
  auto disable_oxygen = [&]() {
    live.chem_env.oxygen.enabled = false;
    live.chem_env.oxygen.epithelial_conc = 0.0;
    live.oxygen_epithelial_transfer_coeff = 0.0;
    live.oxygen_epithelial_flux = 0.0;
    live.oxygen_z_gradient_enabled = false;
    live.chem_env.oxygen.k_ROS = 0.0;
    live.chem_env.oxygen.k_ROS_respiratory = 0.0;
    live.chem_env.oxygen.k_ROS_funded = 0.0;
    live.chem_env.oxygen.delivery_uptake_enabled = false;
    live.chem_env.oxygen.respiration_driver = "ambient";
    live.chem_env.oxygen.respiration_driver_mode = RespirationDriver::Ambient;
    live.chem_env.oxygen.ros_driver = "ambient";
    live.chem_env.oxygen.ros_driver_mode = RosDriver::Ambient;
    std::erase_if(live.chemicals, [](const ChemicalSpec& c) {
      return c.name == species::OXYGEN;
    });
  };

  if (!inherit_oxygen || oxygen_preset == "anoxic" ||
      oxygen_preset == "o2_off") {
    disable_oxygen();
    return;
  }

  if (const auto preset = oxygen_presets::lookup_robin_preset(oxygen_preset)) {
    live.chem_env.oxygen.enabled = true;
    live.oxygen_epithelial_boundary = "robin";
    live.chem_env.oxygen.epithelial_conc = oxygen_presets::tissue_conc;
    live.oxygen_epithelial_transfer_coeff = preset->transfer_coeff;
    live.oxygen_epithelial_flux = 0.0;
    live.chem_env.oxygen.vbf_sink = preset->vbf_sink;
    live.chem_env.oxygen.luminal_robin_enabled = preset->luminal_robin_enabled;
    live.chem_env.oxygen.luminal_boundary_conc = preset->luminal_boundary_conc;
    live.chem_env.oxygen.luminal_transfer_coeff =
        preset->luminal_transfer_coeff;
    live.chem_env.oxygen.luminal_transfer_coeff_explicit = false;
    live.chem_env.oxygen.luminal_dtn_auto = preset->luminal_dtn_auto;
    live.chem_env.oxygen.robin_face_extrapolated =
        preset->robin_face_extrapolated;
    live.oxygen_z_gradient_enabled = false;
    live.chem_env.oxygen.delivery_uptake_enabled = true;
    live.chem_env.oxygen.respiration_driver = "funded";
    live.chem_env.oxygen.respiration_driver_mode = RespirationDriver::Funded;
    live.chem_env.oxygen.metabolic_switch_enabled = true;
    if (live.fixes.metabolism.uptake_limit_mode != UptakeLimitMode::Delivery) {
      live.fixes.metabolism.uptake_limit = "delivery";
      live.fixes.metabolism.uptake_limit_mode = UptakeLimitMode::Delivery;
    }
    ChemicalSpec* o2_spec = nullptr;
    for (auto& c : live.chemicals) {
      if (c.name == species::CARBON) {
        c.delivery_enabled = true;
      } else if (c.name == species::OXYGEN) {
        o2_spec = &c;
      }
    }
    if (o2_spec == nullptr) {
      constexpr Real kDefaultZLambda = 30.0e-6;
      live.chemicals.emplace_back(
          species::OXYGEN, live.chem_env.oxygen.D_free, 1.0,
          0.0, live.chem_env.oxygen.epithelial_conc,
          0.0, false, kDefaultZLambda, true);
      o2_spec = &live.chemicals.back();
    }
    o2_spec->diff_coeff = live.chem_env.oxygen.D_free;
    o2_spec->initial_conc = 0.0;
    o2_spec->boundary_conc = live.chem_env.oxygen.epithelial_conc;
    o2_spec->z_gradient_enabled = false;
    o2_spec->epithelial_boundary_mode = EpithelialBoundaryMode::Robin;
    o2_spec->epithelial_transfer_coeff = preset->transfer_coeff;
    o2_spec->epithelial_flux = 0.0;
    o2_spec->luminal_robin_enabled = preset->luminal_robin_enabled;
    o2_spec->luminal_boundary_conc = preset->luminal_robin_enabled
        ? preset->luminal_boundary_conc : 0.0;
    o2_spec->luminal_transfer_coeff = preset->luminal_robin_enabled
        ? preset->luminal_transfer_coeff : 0.0;
    o2_spec->robin_face_extrapolated = preset->robin_face_extrapolated;
    o2_spec->delivery_enabled = true;
    return;
  }

  // "inherit": pass through outer SimulationConfig oxygen settings.
  if (!live.chem_env.oxygen.enabled) return;
  const bool has_o2 = std::ranges::any_of(
      live.chemicals,
      [](const ChemicalSpec& c) { return c.name == species::OXYGEN; });
  if (!has_o2) {
    constexpr Real kDefaultZLambda = 30.0e-6;
    live.chemicals.emplace_back(
        species::OXYGEN, live.chem_env.oxygen.D_free, 1.0,
        live.chem_env.oxygen.epithelial_conc,
        live.chem_env.oxygen.epithelial_conc,
        0.0, live.oxygen_z_gradient_enabled, kDefaultZLambda, true);
  }
}

void configure_live_delivery(SimulationConfig& live) {
  live.fixes.metabolism.uptake_limit = "delivery";
  live.fixes.metabolism.uptake_limit_mode = UptakeLimitMode::Delivery;
  live.fixes.metabolism.delivery_far_field_radius = 1.0e-5;
  live.domain.grid_dx = 4.0e-6;
  live.domain.chemistry_stride = {1, 1, 1};
  live.chemistry_decomposition = "replicated";
  for (auto& c : live.chemicals) {
    if (c.name == species::CARBON) {
      c.delivery_enabled = true;
    } else if (c.name == species::OXYGEN) {
      c.delivery_enabled = live.chem_env.oxygen.enabled &&
                           live.chem_env.oxygen.delivery_uptake_enabled;
    } else {
      c.delivery_enabled = false;
    }
  }
}

void configure_live_layer1_mechanisms(SimulationConfig& live,
                                      const Layer2Config& l2,
                                      PatchType patch_type) {
  if (live.space_limited_growth.enabled) {
    if (live.space_limited_growth.probe_radius_m > 0.5 * l2.patch_lateral_m) {
      throw ConfigError(
          "layer2: space_limited_growth.probe_radius_m exceeds half of "
          "layer2.patch_lateral_m");
    }
    if (!live.space_limited_growth.use_projected_2d()
        && 2.0 * live.space_limited_growth.probe_radius_m > l2.patch_depth_m) {
      throw ConfigError(
          "layer2: space_limited_growth.probe_radius_m exceeds half of "
          "layer2.patch_depth_m in volume_3d mode");
    }
    if (live.space_limited_growth.use_projected_2d()
        && live.space_limited_growth.slab_height_m > l2.patch_depth_m) {
      throw ConfigError(
          "layer2: space_limited_growth.slab_height_m exceeds "
          "layer2.patch_depth_m");
    }
  }
  if (!live.mucosal_adhesion.enabled) return;

  if (live.mucosal_adhesion.binding_zone_mode == "explicit_depth") {
    if (live.mucosal_adhesion.binding_zone_depth_m <= 0.0
        || live.mucosal_adhesion.binding_zone_depth_m > l2.patch_depth_m) {
      throw ConfigError(
          "layer2: mucosal_adhesion.binding_zone_depth_m must be in "
          "(0, layer2.patch_depth_m]");
    }
    live.mucosal_adhesion.resolved_binding_zone_depth_m =
        live.mucosal_adhesion.binding_zone_depth_m;
  } else if (live.mucus_dualzone.enabled) {
    live.mucosal_adhesion.resolved_binding_zone_depth_m =
        std::min(live.mucus_dualzone.inner_thickness_m, l2.patch_depth_m);
  } else if (patch_type == PatchType::Crypt) {
    live.mucosal_adhesion.resolved_binding_zone_depth_m =
        std::min(30.0e-6, l2.patch_depth_m);
  } else if (l2.use_dualzone_150um_stratum) {
    live.mucosal_adhesion.resolved_binding_zone_depth_m =
        std::min(100.0e-6, l2.patch_depth_m);
  } else {
    throw ConfigError(
        "layer2: mucosal_adhesion.binding_zone_mode='inner_mucus' on exposed "
        "live patches requires mucus_dualzone.enabled=true or "
        "layer2.use_dualzone_150um_stratum=true");
  }
}

}  // namespace

SimulationConfig MucusSegment::live_config_for(const Patch& patch) const {
  SimulationConfig live = *cfg_;
  const Layer2Config& l2 = cfg_->layer2;
  const auto& tc = type_config(patch.type);
  live.domain.lo = {0.0, 0.0, 0.0};
  live.domain.hi = {l2.patch_lateral_m, l2.patch_lateral_m, l2.patch_depth_m};
  live.domain.periodic = {true, true, false};
  live.seed = mix_seed(cfg_->seed, static_cast<uint64_t>(patch.id),
                       tag_hash("live"));
  live.carbon_boundary_conc = 5.0e-3 * tc.supply_mult;
  // The parser bakes the carbon spec's boundary_conc (and, when
  // carbon_z_amplitude is unset, initial_conc) from the *unscaled* boundary
  // concentration; reapply its rule to the rescaled value or the patch runs
  // with a stale carbon spec. An explicit carbon_z_amplitude override wins
  // (same precedence as the parser).
  for (auto& c : live.chemicals) {
    if (c.name == species::CARBON) {
      c.boundary_conc = live.carbon_boundary_conc;
      if (live.carbon_z_amplitude <= 0.0) {
        c.initial_conc = live.carbon_boundary_conc;
      }
      break;
    }
  }
  live.advection.mucus_thickness = l2.patch_depth_m;
  live.advection.distal_length = l2.patch_lateral_m;
  // GAP-03 (#466): default ladder_compat disables Layer-1 crypt flow and
  // oxygen/ROS on every live patch (bit-identical to legacy behavior).
  live.advection.crypts_enabled =
      l2.resolved_live_crypt_flow() && patch.type == PatchType::Crypt;
  configure_live_oxygen(live, l2.resolved_live_inherit_oxygen(),
                        l2.live_oxygen_preset);
  // GAP-07 (#469): opt-in alignment with PatchTable carbon ladder delivery
  // regime (10 um regularized delivery support on 4 um grid).
  if (l2.resolved_live_align_delivery()) {
    configure_live_delivery(live);
  }
  if (l2.mucosal_acid_inhibition_active || l2.use_microcolony_kinetics) {
    live.fixes.metabolism.acid_inhibition_enabled =
        l2.mucosal_acid_inhibition_active;
    live.fixes.bacteriocin.mucin_charge.ph = l2.mucosal_ph_effective;
  }
  configure_live_layer1_mechanisms(live, l2, patch.type);
  live.dysbiosis_threshold = 0.0;         // guards live at segment level
  live.immigration.enabled = false;
  if (l2.live_immigration_rate_per_s > 0.0) {
    // Continuous luminal inoculation pressure on the live audit patch
    // (see layer2_config.h): the reduced lattice pool cannot carry the
    // re-inoculation flux that balances contraction fragment harvesting.
    // Immigrants are the patch's own seeded strain entering the
    // lumen-facing upper z slab; strain_index 0 is the first seeded
    // initial_strains entry (single-strain commensal audit communities).
    live.immigration.enabled = true;
    live.immigration.schedule = "continuous";
    live.immigration.rate = l2.live_immigration_rate_per_s;
    live.immigration.count = 1;
    live.immigration.strain_index = 0;
    live.immigration.placement = "z_slab";
    const Real slab = std::clamp<Real>(l2.live_immigration_z_slab_fraction,
                                       0.0, 1.0) *
                      l2.patch_depth_m;
    live.immigration.z_min = l2.patch_depth_m - slab;
    live.immigration.z_max = l2.patch_depth_m;
  }
  live.gpu.enabled = false;               // audit slots are CPU-only
  live.hdf5.enabled = false;
  live.restart.enabled = false;
  live.checkpoint = {};
  live.restart = {};
  live.time.total_time = std::numeric_limits<Real>::max();
  return live;
}

void MucusSegment::init_live_slots() {
  const auto& c = cfg_->layer2;
  std::vector<Int> indices = c.audit.resolved_patch_indices();
  if (indices.empty()) return;
  std::ranges::sort(indices);

  for (const Int patch_index : indices) {
    Patch& patch = patches_[static_cast<size_t>(patch_index)];
    if (!patch.focal_active) {
      throw ConfigError(std::format(
          "layer2: live audit patch index {} is excluded by small-host "
          "active_patch_limit ({})",
          patch_index, c.active_patch_limit));
    }

    LivePatchState state;
    state.sim = std::make_unique<Simulation>();
    SimulationConfig live_cfg = live_config_for(patch);
    state.live_seed = live_cfg.seed;
    // Founders mirror the patch's seeded colonist composition.
    live_cfg.initial_strains.clear();
    for (const auto& strain : cfg_->initial_strains) {
      Int count = 0;
      for (const auto& a : patch.colonists) {
        if (a.identity.type == strain.type) {
          ++count;
        }
      }
      SimulationConfig::InitialStrain s = strain;
      s.count = count;
      live_cfg.initial_strains.push_back(s);
    }
    mucin_diffusivity::apply_to_live_config(live_cfg);
    state.fragment_rng.seed(mix_seed(cfg_->seed,
                                     static_cast<uint64_t>(patch.id),
                                     tag_hash("live_fragment")));
    state.sim->init(live_cfg);

    // Namespace cell tags and founder lineage IDs per live slot using
    // (tag_prefix | ((patch.id + 1) << 32)) when multiple live slots or a
    // regional tag_prefix are active so tags never collide across patches or
    // regions, while keeping legacy single-slot Layer-2 tags (1..N) bit-exact.
    const TagID tag_base =
        (indices.size() > 1 || c.tag_prefix != 0)
            ? (c.tag_prefix |
               (static_cast<TagID>(static_cast<int64_t>(patch.id) + 1) << 32))
            : 0;
    if (tag_base != 0) {
      TagID max_local_tag = 0;
      for (auto& a : state.sim->agents()) {
        max_local_tag = std::max(max_local_tag, a.identity.tag);
        a.identity.tag |= tag_base;
        a.genome.lineage_id = a.identity.tag;
        a.genome.parent_id = 0;
      }
      const TagID next_live_tag = tag_base | (max_local_tag + 1);
      state.sim->agents().set_next_tag(next_live_tag);
      patch.next_cell_tag = next_live_tag;
    }

    state.sim->set_departure_hook(
        [this, id = patch.id](const Agent& a) {
          live_[id].harvested_singles.push_back(a);
        });
    state.sim->set_late_step_hook([this, id = patch.id]() {
      harvest_live_fragments(live_[id]);
    });
    // Shadow: tabulated twin starting from the same population.
    state.shadow.id = patch.id;
    state.shadow.type = patch.type;
    if (tag_base != 0) {
      state.shadow.next_cell_tag = patch.next_cell_tag;
    }
    state.shadow.rng.seed(mix_seed(cfg_->seed,
                                   static_cast<uint64_t>(patch.id),
                                   tag_hash("shadow")));
    for (const auto& a : state.sim->agents()) {
      state.shadow.colonists.push_back(a);
    }
    state.shadow.baseline_count =
        static_cast<Int>(state.shadow.colonists.size());
    state.shadow_valid = true;
    state.window_start_time = time_;
    state.last_live_birth_count = live_divisions(*state.sim);
    state.last_live_sos_lysis_count = live_sos_lysis_deaths(*state.sim);
    state.last_live_toxin_kill_count = live_toxin_kill_deaths(*state.sim);
    state.last_live_prophage_lytic_count =
        live_prophage_lytic_deaths(*state.sim);
    state.last_live_death_count =
        state.last_live_sos_lysis_count + state.last_live_toxin_kill_count +
        state.last_live_prophage_lytic_count;

    patch.live = true;
    patch.colonists.clear();  // population lives inside the live sim now
    live_.try_emplace(patch.id, std::move(state));
  }
}

void MucusSegment::harvest_live_fragments(LivePatchState& st) {
  if (st.pending_fragment_fraction <= 0.0) return;
  AgentPool& agents = st.sim->agents();
  // Harvest selects among live cells only: an agent already killed by
  // biology this step is booked once via StepEvents mortality
  // (ledger_.biological_deaths) and must not also depart as a fragment.
  // Crypt shelter: when Layer-1 crypt flow is inherited on this
  // patch, cells inside the crypt are physically out of the
  // contraction-swept lumen-facing mucus and are not harvested.
  // Without this, `inherit` removes the Layer-2 shelter
  // (live_crypt_contraction_shelter_scale = 0) on the assumption
  // that Layer-1 provides it, and no layer does.
  const bool crypt_shelter = cfg_->layer2.resolved_live_crypt_flow();
  std::vector<Int> order;
  order.reserve(agents.size());
  for (Int i = 0; i < agents.size(); ++i) {
    if (agents[i].state == PhenoState::DEAD) continue;
    if (crypt_shelter && agents[i].flags.in_crypt) continue;
    order.push_back(i);
  }
  const auto n = static_cast<Int>(order.size());
  const Int take = std::min<Int>(
      n, static_cast<Int>(std::ceil(st.pending_fragment_fraction *
                                    static_cast<Real>(n))));
  // The legacy contraction envelope is a contiguous downstream chunk in
  // x. Accessibility shelter acts as a per-cell harvest probability
  // inside that envelope; without this stochastic rescue, a singleton
  // rounded up to one could never benefit from reduced entrainment.
  std::ranges::sort(order, [&agents](Int a, Int b) {
    return agents[a].x[0] > agents[b].x[0];
  });
  bool start_new_run = true;
  for (Int i = 0; i < take; ++i) {
    if (st.pending_fragment_harvest_scale < 1.0 &&
        !st.fragment_rng.bernoulli(st.pending_fragment_harvest_scale)) {
      start_new_run = true;
      continue;
    }
    if (start_new_run) {
      st.harvested_fragment_runs.emplace_back();
      start_new_run = false;
    }
    Agent& a = agents[order[static_cast<size_t>(i)]];
    st.harvested_fragment_runs.back().push_back(a);
    a.state = PhenoState::DEAD;
  }
  st.pending_fragment_fraction = 0.0;
}

void MucusSegment::step_live(Patch& patch, Real dt) {
  LivePatchState& st = live_.at(patch.id);
  const Real base_fragment_fraction = cfg_->layer2.agent_loss_fraction;
  const Real sheltered_fragment_fraction =
      effective_agent_loss_fraction(patch.type);
  st.pending_fragment_fraction =
      patch.disrupted ? base_fragment_fraction : 0.0;
  st.pending_fragment_harvest_scale =
      base_fragment_fraction > 0.0
          ? std::clamp(sheltered_fragment_fraction / base_fragment_fraction,
                       0.0, 1.0)
          : 1.0;
  const Int born_before = st.last_live_birth_count;
  const Int sos_before = st.last_live_sos_lysis_count;
  const Int kill_before = st.last_live_toxin_kill_count;
  const Int prophage_before = st.last_live_prophage_lytic_count;
  st.sim->step(dt);
  const Int divisions = live_divisions(*st.sim);
  ledger_.births += divisions - born_before;
  st.last_live_birth_count = divisions;
  const Int sos_deaths = live_sos_lysis_deaths(*st.sim);
  const Int kill_deaths = live_toxin_kill_deaths(*st.sim);
  const Int prophage_deaths = live_prophage_lytic_deaths(*st.sim);
  const Int delta_sos = sos_deaths - sos_before;
  const Int delta_kill = kill_deaths - kill_before;
  const Int delta_prophage = prophage_deaths - prophage_before;
  ledger_.sos_lysis_deaths += delta_sos;
  ledger_.toxin_kill_deaths += delta_kill;
  ledger_.prophage_lytic_deaths += delta_prophage;
  ledger_.biological_deaths += delta_sos + delta_kill + delta_prophage;
  st.last_live_sos_lysis_count = sos_deaths;
  st.last_live_toxin_kill_count = kill_deaths;
  st.last_live_prophage_lytic_count = prophage_deaths;
  st.last_live_death_count = sos_deaths + kill_deaths + prophage_deaths;

  // Continuous luminal inoculation injects cells into the embedded
  // Simulation without a division event; credit each arrival here or the
  // integer stock census (live agents count toward patch_count) outgrows
  // expected_stocks and non-lattice live audits terminate ClosureViolation.
  // external_arrivals is the honest channel: a luminal inoculum crossing
  // the patch boundary is the same ledger event as a Layer-3 try_deposit.
  const Int immigrations = live_immigrations(*st.sim);
  ledger_.external_arrivals += immigrations - st.last_live_immigration_count;
  st.last_live_immigration_count = immigrations;

  if (!st.harvested_fragment_runs.empty()) {
    Int harvested_cells = 0;
    for (const auto& run : st.harvested_fragment_runs) {
      harvested_cells += static_cast<Int>(run.size());
      for (const auto& cell : run) {
        ++st.emigrants_by_lineage[cell.genome.lineage_id];
      }
    }
    ledger_.contraction_departures += harvested_cells;
    const uint64_t key = mix_seed(static_cast<uint64_t>(patch.id),
                                  static_cast<uint64_t>(step_count_));
    // A sheltered harvest can retain cells between harvested neighbours.
    // Export each contiguous x-run separately rather than falsely merging
    // those separated cells into one gel fragment.
    uint64_t run_index = 0;
    for (auto& run : st.harvested_fragment_runs) {
      // The first (often only) run keeps the legacy packet stream key;
      // additional keys are needed only when shelter split the envelope.
      push_packet(PacketKind::Fragment, std::move(run),
                  run_index == 0 ? key : mix_seed(key, run_index));
      ++run_index;
    }
    st.harvested_fragment_runs.clear();
  }
  for (auto& cell : st.harvested_singles) {
    ++st.emigrants_by_lineage[cell.genome.lineage_id];
    push_packet(PacketKind::Single, {std::move(cell)},
                mix_seed(static_cast<uint64_t>(cell.identity.tag),
                         static_cast<uint64_t>(patch.id)));
    ++ledger_.washout_departures;
  }
  st.harvested_singles.clear();

  if (!genotype_tabulated_active_) {
    shadow_step(patch, dt);
  }
}

void MucusSegment::shadow_step(Patch& live_patch, Real dt) {
  LivePatchState& st = live_.at(live_patch.id);
  if (!st.shadow_valid) return;
  grow_tabulated(st.shadow, dt, false);
  if (live_patch.disrupted) {
    contract_tabulated(st.shadow, false);
  }
  washout_tabulated(st.shadow, dt, false);
}

namespace {

bool pulse_targets_type(const Layer2Pulse& pulse, PatchType type) {
  if (pulse.patch_types.empty()) return true;
  return std::ranges::find(pulse.patch_types, type) != pulse.patch_types.end();
}

void apply_pulse_to_colonists(std::vector<Agent>& cells,
                              const Layer2Pulse& pulse,
                              RNG& pulse_rng,
                              Real& washed,
                              Real& killed) {
  const size_t n = cells.size();
  if (n == 0) return;
  std::vector<size_t> by_tag(n);
  std::iota(by_tag.begin(), by_tag.end(), 0);
  std::ranges::sort(by_tag, [&cells](size_t a, size_t b) {
    return cells[a].identity.tag < cells[b].identity.tag;
  });
  std::vector<uint8_t> keep(n, 1);
  const Real wash_cut = pulse.washout_fraction;
  const Real total_cut = wash_cut + pulse.mortality_fraction;
  for (const size_t idx : by_tag) {
    const Real u = pulse_rng.uniform();
    if (u < wash_cut) {
      keep[idx] = 0;
      ++washed;
    } else if (u < total_cut) {
      keep[idx] = 0;
      ++killed;
    }
  }
  size_t write = 0;
  for (size_t i = 0; i < n; ++i) {
    if (keep[i] == 0) continue;
    if (write != i) {
      cells[write] = std::move(cells[i]);
    }
    ++write;
  }
  cells.resize(write);
}

void apply_pulse_to_live_agents(AgentPool& agents,
                                const Layer2Pulse& pulse,
                                RNG& pulse_rng,
                                Real& washed,
                                Real& killed) {
  std::vector<Int> live_indices;
  live_indices.reserve(static_cast<size_t>(agents.size()));
  for (Int i = 0; i < agents.size(); ++i) {
    if (agents[i].state != PhenoState::DEAD) {
      live_indices.push_back(i);
    }
  }
  if (live_indices.empty()) return;
  std::ranges::sort(live_indices, [&agents](Int a, Int b) {
    return agents[a].identity.tag < agents[b].identity.tag;
  });
  std::vector<Int> to_remove;
  const Real wash_cut = pulse.washout_fraction;
  const Real total_cut = wash_cut + pulse.mortality_fraction;
  for (const Int idx : live_indices) {
    const Real u = pulse_rng.uniform();
    if (u < wash_cut) {
      to_remove.push_back(idx);
      ++washed;
    } else if (u < total_cut) {
      to_remove.push_back(idx);
      ++killed;
    }
  }
  std::ranges::sort(to_remove, std::greater<Int>{});
  for (const Int idx : to_remove) {
    agents.remove(idx);
  }
}

}  // namespace

void MucusSegment::apply_single_pulse(size_t pulse_idx,
                                      const Layer2Pulse& pulse,
                                      Real step_end) {
  Real washed = 0.0;
  Real killed = 0.0;
  Int patches_hit = 0;
  const uint64_t pulse_salt =
      mix_seed(static_cast<uint64_t>(pulse_idx), tag_hash("pulse"));
  const uint64_t shadow_salt =
      mix_seed(static_cast<uint64_t>(pulse_idx), tag_hash("pulse_shadow"));
  for (const Int idx : order_) {
    Patch& patch = patches_[static_cast<size_t>(idx)];
    if (!patch.focal_active || patch.status != PatchStatus::Active) continue;
    if (!pulse_targets_type(pulse, patch.type)) continue;
    ++patches_hit;
    RNG pulse_rng;
    pulse_rng.seed(mix_seed(cfg_->seed, static_cast<uint64_t>(patch.id),
                            pulse_salt));
    if (!patch.live) {
      if (!genotype_tabulated_active_) {
        apply_pulse_to_colonists(patch.colonists, pulse, pulse_rng, washed,
                                 killed);
      }
      continue;
    }
    LivePatchState& st = live_.at(patch.id);
    apply_pulse_to_live_agents(st.sim->agents(), pulse, pulse_rng, washed,
                               killed);
    if (!genotype_tabulated_active_ && st.shadow_valid) {
      RNG shadow_rng;
      shadow_rng.seed(mix_seed(cfg_->seed, static_cast<uint64_t>(patch.id),
                               shadow_salt));
      Real shadow_washed = 0.0;
      Real shadow_killed = 0.0;
      apply_pulse_to_colonists(st.shadow.colonists, pulse, shadow_rng,
                               shadow_washed, shadow_killed);
    }
  }
  if (genotype_tabulated_active_) {
    apply_pulse_genotype_tabulated(pulse, washed, killed);
  }
  ledger_.pulse_washout += washed;
  ledger_.pulse_deaths += killed;
  pulse_events_.emplace_back(static_cast<Int>(pulse_idx), step_count_ + 1,
                             step_end, washed, killed, patches_hit);
}

void MucusSegment::apply_pulses(Real dt) {
  const auto& pulses = cfg_->layer2.pulses;
  if (pulses.empty()) return;
  if (pulse_fired_.size() != pulses.size()) {
    pulse_fired_.assign(pulses.size(), false);
  }
  const Real step_end = time_ + dt;
  for (size_t pi = 0; pi < pulses.size(); ++pi) {
    if (pulse_fired_[pi]) continue;
    const Layer2Pulse& pulse = pulses[pi];
    if (step_end + 1e-9 < pulse.time_s) continue;
    pulse_fired_[pi] = true;
    apply_single_pulse(pi, pulse, step_end);
  }
}

// ── Step driver ──────────────────────────────────────────────────────────

void MucusSegment::step(Real dt) {
  if (termination_cause_ != TerminationCause::IncompleteUnknown) return;

  if (genotype_tabulated_active_) {
    step_genotype_tabulated(dt);
    return;
  }

  const Real rate = contraction_rate_override_ >= 0.0
                        ? contraction_rate_override_
                        : cfg_->layer2.contraction_rate_per_min;
  const Real p_contract = rate * dt / 60.0;
  const bool fire = p_contract > 0.0 && contraction_stream_.bernoulli(p_contract);

  for (const Int idx : order_) {
    Patch& patch = patches_[static_cast<size_t>(idx)];
    const Real p_disrupt =
        (patch.live && patch.type == PatchType::Crypt)
            ? cfg_->layer2.effective_live_crypt_disruption_prob()
            : effective_disruption_prob(patch.type);
    patch.disrupted =
        fire && patch.status == PatchStatus::Active &&
        patch.rng.bernoulli(p_disrupt);
  }

  for (const Int idx : order_) {
    Patch& patch = patches_[static_cast<size_t>(idx)];
    if (!patch.focal_active || patch.status != PatchStatus::Active) continue;
    if (patch.live) {
      step_live(patch, dt);
      continue;
    }
    grow_tabulated(patch, dt, true);
    if (patch.disrupted) {
      contract_tabulated(patch, true);
    }
    washout_tabulated(patch, dt, true);
  }

  pool_phase(dt);

  apply_pulses(dt);

  for (auto& patch : patches_) {
    guard_update(patch, dt);
  }
  run_level_guards();
  audit_check();

  time_ += dt;
  ++step_count_;
}

bool MucusSegment::insert_pool_packet(Patch& dest, std::vector<Agent>& cells) {
  if (!dest.live) {
    if (genotype_tabulated_active_) {
      return insert_agents_into_genotype_patch(dest, cells);
    }
    for (auto& cell : cells) {
      cell.flags.in_crypt = false;
      dest.colonists.push_back(std::move(cell));
    }
    return true;
  }

  Simulation& sim = *live_.at(dest.id).sim;
  const Domain& domain = sim.domain();
  const auto& lo = domain.lo();
  const auto& hi = domain.hi();
  const Real surface_center = domain.cell_center(0, 0, domain.nz() - 1)[2];
  const auto landing_z = [&](Real z) {
    return std::isfinite(z) && z >= hi[2] ? surface_center : z;
  };
  // Check the whole packet before changing any cell or its ownership.
  for (const auto& cell : cells) {
    const auto& [x, y, z] = cell.x;
    const Real arrival = landing_z(z);
    if (!(lo[0] <= x && x < hi[0] && lo[1] <= y && y < hi[1] &&
          lo[2] <= arrival && arrival < hi[2])) return false;
  }
  for (auto& cell : cells) {
    cell.x[2] = landing_z(cell.x[2]);
    cell.flags.in_crypt = false;
    cell.identity.owner_rank = 0;
    cell.grid_cell = -1;
    sim.agents().push_back(std::move(cell));
  }
  return true;
}

void MucusSegment::pool_phase(Real dt) {
  const auto& c = cfg_->layer2;
  const Real k_decay = kLn2 / std::max(c.transit_half_life_s, 1e-12);
  const Real exit_scale = pool_exit_rate_scale();
  const Real p_exit = (1.0 - std::exp(-k_decay * dt)) * exit_scale;
  const Real p_attempt = (1.0 - std::exp(-k_decay * dt)) *
                         effective_reattach_prob_per_transit() *
                         reattachment_surface_scale();
  const Real p_est_single = effective_establish_prob_single();
  const Real p_frag = std::min(1.0, p_est_single * c.establish_ratio);

  size_t n_packets = pool_.size();
  for (size_t i = 0; i < n_packets; ++i) {
    LuminalPacket packet = std::move(pool_.front());
    pool_.pop_front();
    if (packet.rng.bernoulli(p_exit)) {
      ledger_.distal_losses += static_cast<Int>(packet.cells.size());
      if (pool_exit_sink_) {
        pool_exit_sink_(std::move(packet.cells));
      }
      continue;
    }
    if (packet.rng.bernoulli(p_attempt)) {
      const Int target = draw_target_patch(packet.rng);
      if (target >= 0) {
        Patch& dest = patches_[static_cast<size_t>(target)];
        const Real p_est = packet.kind == PacketKind::Fragment
                               ? p_frag
                               : p_est_single;
        if (dest.focal_active && dest.status == PatchStatus::Active &&
            packet.rng.bernoulli(p_est) &&
            insert_pool_packet(dest, packet.cells)) {
          ledger_.reseeds += static_cast<Int>(packet.cells.size());
          continue;
        }
      }
    }
    pool_.push_back(std::move(packet));
  }
}

// ── Layer-3 coupling hooks ───────────────────────────────────────────────

void MucusSegment::set_contraction_rate_per_min(Real rate_per_min) {
  contraction_rate_override_ = rate_per_min;
}

void MucusSegment::set_pool_exit_sink(
    std::function<void(std::vector<Agent>&&)> sink) {
  pool_exit_sink_ = std::move(sink);
}

bool MucusSegment::try_deposit(Agent&& a, uint64_t stream_key) {
  RNG draw;
  draw.seed(mix_seed(cfg_->seed, stream_key));
  const Int target = draw_target_patch(draw);
  if (target < 0) {
    return false;
  }
  Patch& dest = patches_[static_cast<size_t>(target)];
  if (!dest.focal_active || dest.status != PatchStatus::Active) {
    return false;
  }
  std::vector<Agent> cells;
  cells.push_back(std::move(a));
  if (!insert_pool_packet(dest, cells)) {
    return false;
  }
  ++ledger_.external_arrivals;
  return true;
}

// ── Guards (S4) ──────────────────────────────────────────────────────────

void MucusSegment::guard_update(Patch& patch, Real dt) {
  if (patch.status != PatchStatus::Active) return;
  const auto n = patch_count(patch);

  if (n > spatial_capacity_cells()) {
    patch.status = PatchStatus::SpatialHalted;
    halted_patches_.emplace_back(patch.id, patch.status, step_count_ + 1,
                                 time_ + dt);
    return;
  }
  // Compared in Real: bloom_factor x baseline can exceed the Int range,
  // and a narrowing cast used to wrap negative and halt every patch
  // immediately. bloom_factor == 0 disables the relative-to-founder halt
  // in favor of spatial_capacity_cells() alone.
  if (cfg_->layer2.bloom_factor > 0.0) {
    const Real bound = cfg_->layer2.bloom_factor *
                       static_cast<Real>(patch.baseline_count);
    if (patch.baseline_count > 0 && static_cast<Real>(n) > bound) {
      if (patch.bloom_excess_since < 0.0) {
        patch.bloom_excess_since = time_;
      }
      if (time_ - patch.bloom_excess_since >= cfg_->layer2.bloom_sustain_s) {
        patch.status = PatchStatus::BloomHalted;
        halted_patches_.emplace_back(patch.id, patch.status, step_count_ + 1,
                                     time_ + dt);
      }
    } else {
      patch.bloom_excess_since = -1.0;
    }
  } else {
    patch.bloom_excess_since = -1.0;
  }
}

void MucusSegment::run_level_guards() {
  if (termination_cause_ != TerminationCause::IncompleteUnknown) return;

  Int halted = 0;
  for (const auto& patch : patches_) {
    if (patch.status != PatchStatus::Active) ++halted;
  }
  if (const Real invalid_frac =
          static_cast<Real>(halted) / static_cast<Real>(patches_.size());
      invalid_frac > cfg_->layer2.invalid_patch_fraction_stop) {
    terminate(TerminationCause::PatchInvalidLimit,
              std::format("invalid patch fraction {:.3f} exceeds limit {:.3f}",
                          invalid_frac,
                          cfg_->layer2.invalid_patch_fraction_stop));
    return;
  }

  if (!allow_empty_survival_ && is_population_extinct()) {
    terminate(TerminationCause::PopulationStop,
              "all cells lost from patches and pool");
    return;
  }

  if (const auto& c = cfg_->layer2; c.segment_dysbiosis_threshold > 0.0) {
    const SegmentObservables obs = observables();
    mean_window_.emplace_back(time_, obs.segment_mean_cfu_ml);
    while (!mean_window_.empty() &&
           mean_window_.front().first < time_ - c.segment_guard_window_s) {
      mean_window_.pop_front();
    }
    Real sum = 0.0;
    for (const auto& [t, v] : mean_window_) {
      sum += v;
    }
    const Real trailing =
        mean_window_.empty()
            ? 0.0
            : sum / static_cast<Real>(mean_window_.size());
    if (!mean_window_.empty() &&
        time_ - mean_window_.front().first >= 0.9 * c.segment_guard_window_s &&
        trailing >= c.segment_dysbiosis_threshold) {
      terminate(TerminationCause::DysbiosisGuard,
                std::format("segment mean {:.3e} cells/mL sustained above "
                            "ladder {:.3e} over {:.0f}s window",
                            trailing, c.segment_dysbiosis_threshold,
                            c.segment_guard_window_s));
      return;
    }
  }

  if (!ledger_closed()) {
    terminate(TerminationCause::ClosureViolation,
              "population ledger does not close under the two-channel design");
  }
}

void MucusSegment::audit_check() {
  const auto& c = cfg_->layer2;
  if (audit_next_time_ < 0.0 || time_ < audit_next_time_) return;
  audit_next_time_ += c.audit.interval_s;
  if (genotype_tabulated_active_) {
    audit_check_genotype();
    return;
  }
  for (auto& [id, st] : live_) {
    // Live count excludes corpses retained by the CDI persistence
    // window; the tabulated shadow holds live cells only.
    Int n_live = 0;
    for (const auto& a : st.sim->agents()) {
      if (a.state != PhenoState::DEAD) ++n_live;
    }
    const auto n_shadow = static_cast<Int>(st.shadow.colonists.size());
    const Real denom = std::max<Real>(static_cast<Real>(n_shadow), 1.0);
    const Real rel = std::abs(n_live - n_shadow) / denom;
    audit_records_.emplace_back(time_, id, n_live, n_shadow, rel);
    if (rel > c.audit.tolerance && c.audit.halt_on_exceed) {
      terminate(TerminationCause::AuditDivergence,
                std::format("audit patch {} diverged: live={} shadow={} "
                            "(rel {:.3f} > {:.3f})",
                            id, n_live, n_shadow, rel, c.audit.tolerance));
      return;
    }
    // Reset the comparison window: shadow re-seeded from live state.
    st.shadow.colonists.clear();
    for (const auto& a : st.sim->agents()) {
      if (a.state == PhenoState::DEAD) continue;
      st.shadow.colonists.push_back(a);
    }
    st.shadow.baseline_count =
        static_cast<Int>(st.shadow.colonists.size());
  }
}

void MucusSegment::terminate(TerminationCause cause, std::string detail) {
  if (termination_cause_ != TerminationCause::IncompleteUnknown) return;
  termination_cause_ = cause;
  termination_detail_ = std::move(detail);
}

// ── Observables (G5/G6) ──────────────────────────────────────────────────

SegmentObservables MucusSegment::observables() const {
  SegmentObservables obs;
  const Real vol = patch_volume_mL();
  Real frac_sum = 0.0;
  for (Int t = 0; t < kPatchTypeCount; ++t) {
    frac_sum += type_config(static_cast<PatchType>(t)).fraction;
  }

  for (const auto& patch : patches_) {
    if (!patch.focal_active) continue;
    TypeObservables& to =
        obs.per_type[to_underlying(patch.type)];
    ++to.n_patches;
    if (patch.status != PatchStatus::Active) {
      ++to.n_halted;
    }
    const auto n = patch_count(patch);
    if (n >= cfg_->layer2.occupancy_min_agents) {
      ++to.n_occupied;
      to.mean_density_occupied += static_cast<Real>(n) / vol;
      ++obs.n_occupied_total;
    }
    obs.patch_cells += n;
  }
  for (const auto& packet : pool_) {
    obs.pool_cells += static_cast<Int>(packet.cells.size());
  }
  if (genotype_tabulated_active_) {
    Real cont_pool = 0.0;
    for (const Real v : pool_by_strain_) {
      cont_pool += v;
    }
    obs.pool_cells += static_cast<Int>(std::llround(cont_pool));
  }
  obs.pool_packets = static_cast<Int>(pool_.size());

  for (Int t = 0; t < kPatchTypeCount; ++t) {
    TypeObservables& to = obs.per_type[t];
    const auto& tc = type_config(static_cast<PatchType>(t));
    if (to.n_occupied > 0) {
      to.mean_density_occupied /= static_cast<Real>(to.n_occupied);
    }
    to.occupancy =
        to.n_patches > 0
            ? static_cast<Real>(to.n_occupied) / static_cast<Real>(to.n_patches)
            : 0.0;
    const Real f_t = frac_sum > 0.0 ? tc.fraction / frac_sum : 0.0;
    obs.segment_mean_cfu_ml += f_t * to.occupancy * to.mean_density_occupied;
  }
  // G6: cells/cm^3 * layer thickness (cm) = cells/cm^2.
  obs.segment_cfu_cm2 =
      obs.segment_mean_cfu_ml * cfg_->layer2.mucus_thickness_m * 100.0;
  return obs;
}

bool MucusSegment::ledger_closed() const {
  if (genotype_tabulated_active_) {
    return max_ledger_rel_err_ < 1.0e-9;
  }
  if (ledger_.biological_deaths !=
      ledger_.sos_lysis_deaths + ledger_.toxin_kill_deaths +
          ledger_.prophage_lytic_deaths) {
    return false;
  }
  Int stocks = 0;
  for (const auto& patch : patches_) {
    stocks += patch_count(patch);
  }
  for (const auto& packet : pool_) {
    stocks += static_cast<Int>(packet.cells.size());
  }
  return stocks == ledger_.expected_stocks();
}

uint64_t MucusSegment::fingerprint() const {
  uint64_t h = 0x9e3779b97f4a7c15ULL;
  if (genotype_tabulated_active_) {
    return hash_genotype_state(h);
  }
  for (const auto& patch : patches_) {
    h = hash_combine(h, static_cast<uint64_t>(patch.id));
    h = hash_combine(h, static_cast<uint64_t>(to_underlying(patch.type)));
    h = hash_combine(h, static_cast<uint64_t>(to_underlying(patch.status)));
    if (patch.live) {
      const auto& st = live_.at(patch.id);
      for (const auto& a : st.sim->agents()) {
        if (a.state == PhenoState::DEAD) continue;
        h = hash_combine(h, static_cast<uint64_t>(a.identity.tag));
        h = hash_combine(h, static_cast<uint64_t>(a.genome.lineage_id));
      }
    } else {
      for (const auto& a : patch.colonists) {
        h = hash_combine(h, static_cast<uint64_t>(a.identity.tag));
        h = hash_combine(h, static_cast<uint64_t>(a.genome.lineage_id));
      }
    }
  }
  // Packet identity for the fingerprint is content (kind + sorted cell
  // tags): the creation-order id label legitimately differs under patch
  // iteration permutations (G3) while the trajectory must not.
  std::vector<uint64_t> packet_keys;
  packet_keys.reserve(pool_.size());
  for (const auto& packet : pool_) {
    std::vector<uint64_t> tags;
    tags.reserve(packet.cells.size());
    for (const auto& a : packet.cells) {
      tags.push_back(static_cast<uint64_t>(a.identity.tag));
    }
    std::ranges::sort(tags);
    auto pk = static_cast<uint64_t>(to_underlying(packet.kind));
    for (const uint64_t tag : tags) {
      pk = hash_combine(pk, tag);
    }
    packet_keys.push_back(pk);
  }
  std::ranges::sort(packet_keys);
  for (const uint64_t pk : packet_keys) {
    h = hash_combine(h, pk);
  }
  h = hash_combine(h, static_cast<uint64_t>(ledger_.births));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.washout_departures));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.contraction_departures));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.edge_departures));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.reseeds));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.distal_losses));
  h = hash_combine(h, static_cast<uint64_t>(ledger_.external_arrivals));
  h = hash_combine(h, std::bit_cast<uint64_t>(ledger_.pulse_washout));
  h = hash_combine(h, std::bit_cast<uint64_t>(ledger_.pulse_deaths));
  if (ledger_.prophage_lytic_deaths != 0) {
    h = hash_combine(h, static_cast<uint64_t>(ledger_.prophage_lytic_deaths));
  }
  return h;
}

void MucusSegment::set_patch_status_for_testing(Int patch_id,
                                                PatchStatus status) {
  if (patch_id < 0 || static_cast<size_t>(patch_id) >= patches_.size()) {
    throw ConfigError("set_patch_status_for_testing patch_id out of range");
  }
  patches_[static_cast<size_t>(patch_id)].status = status;
}

Real MucusSegment::colicin_ligand_conc_mol_m3_for_testing() const {
  return cfg_->layer2.colicin_ligand_conc_mol_m3;
}

void MucusSegment::permute_patch_order_for_testing(
    const std::vector<Int>& order) {
  if (order.size() != order_.size()) {
    throw ConfigError("patch iteration order has wrong size");
  }
  order_ = order;
}

}  // namespace gutibm
