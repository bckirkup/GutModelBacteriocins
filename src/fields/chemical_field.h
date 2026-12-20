/* -----------------------------------------------------------------------
   GutIBM – Grid-based chemical concentration fields
   Stores nutrient and toxin concentrations on an Eulerian grid.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_CHEMICAL_FIELD_H
#define GUTIBM_CHEMICAL_FIELD_H

#include "types.h"
#include "delivery_support.h"
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace gutibm {

class Domain;
class ChemicalFieldGpu;

struct ChemicalFieldGpuLink {
  ChemicalFieldGpu* gpu = nullptr;
  std::mutex mutex;
  std::atomic<uint32_t> dirty_count{0};
};

struct ChemicalFieldMemoryFootprint {
  uint64_t global_cells = 0;
  uint64_t storage_cells_per_rank = 0;
  uint64_t conc_bytes_per_rank = 0;
  uint64_t reac_bytes_per_rank = 0;
  uint64_t scratch_bytes_per_rank = 0;
  uint64_t vbf_bytes_per_rank = 0;
  uint64_t delivery_bytes_per_rank = 0;
  uint64_t total_bytes_per_rank = 0;
  uint64_t total_bytes_per_node = 0;
  uint64_t slab_bytes_per_rank = 0;
  uint64_t slab_bytes_per_node = 0;
  double slab_savings_factor = 1.0;
};

struct ChemicalFieldMemoryGuardInput {
  Int nx = 0;
  Int ny = 0;
  Int nz = 0;
  Int num_species = 0;
  Int nprocs = 1;
  Int ranks_per_node = 1;
  bool slab_mode = false;
  bool delivery_any = false;
  Int halo_width = 0;
  Int required_slab_halo_width = 0;
  bool slab_feature_eligible = true;
  Real max_host_chemical_gb = 0.0;
  std::string_view replicated_oom_policy = "error";
  std::optional<uint64_t> available_host_memory_bytes = std::nullopt;
};

struct ChemicalFieldMemoryGuardDecision {
  ChemicalFieldMemoryFootprint footprint;
  uint64_t effective_budget_bytes = 0;
  bool has_budget = false;
  bool exceeds_budget = false;
  bool emit_replicated_diagnostic = false;
  bool switch_to_slab = false;
  bool should_throw = false;
  std::string diagnostic_message;
};

struct NutrientFluxAccounting {
  // *_step vectors are mid-step scratch.  The commit methods copy their
  // values to *_last_step and then clear them, so post-step readers must use
  // the *_for_step accessors rather than reading the raw vectors. For
  // delivery-enabled species, vbf_sink is a share of total_sink_realized and
  // must not be added again in a conservation sum; for non-delivery species,
  // it is an independent removal channel. finalize_delivery_realized() and
  // the add_interval() call in chemistry_pipeline.cpp establish this split.
  // negative_delivery_events_* records owned-cell excursions observed below
  // zero after a directional delivery solve and the positive inventory
  // contribution of the sink in those cells.
  std::vector<Real> boundary_interval;
  std::vector<Real> boundary_step;
  std::vector<Real> boundary_last_step;
  std::vector<Real> boundary_cumulative;
  std::vector<Real> gradient_source_interval;
  std::vector<Real> gradient_source_step;
  std::vector<Real> gradient_source_last_step;
  std::vector<Real> gradient_source_cumulative;
  std::vector<Real> vbf_source_interval;
  std::vector<Real> vbf_source_step;
  std::vector<Real> vbf_source_last_step;
  std::vector<Real> vbf_source_cumulative;
  std::vector<Real> vbf_sink_interval;
  std::vector<Real> vbf_sink_step;
  std::vector<Real> vbf_sink_last_step;
  std::vector<Real> vbf_sink_cumulative;
  std::vector<Real> agent_uptake_interval;
  std::vector<Real> agent_uptake_step;
  std::vector<Real> agent_uptake_cumulative;
  std::vector<Real> agent_uptake_last_step;
  std::vector<Real> nutrient_blocking_fraction;
  std::vector<Real> maintenance_interval;
  std::vector<Real> maintenance_step;
  std::vector<Real> maintenance_last_step;
  std::vector<Real> maintenance_shortfall_last_step;
  std::vector<Real> maintenance_cumulative;
  std::vector<Real> maintenance_shortfall_interval;
  std::vector<Real> maintenance_shortfall_step;
  std::vector<Real> maintenance_shortfall_cumulative;
  std::vector<Real> maintenance_limited_agents_interval;
  std::vector<Real> maintenance_limited_agents_step;
  std::vector<Real> maintenance_limited_agents_cumulative;
  std::vector<Real> reaction_clip_interval;
  std::vector<Real> reaction_clip_step;
  std::vector<Real> reaction_clip_last_step;
  std::vector<Real> reaction_clip_cumulative;
  // Uptake demanded by growth before the uptake-limitation cap is applied;
  // agent_uptake_* holds the realized removal after the cap.
  std::vector<Real> uptake_demand_interval;
  std::vector<Real> uptake_demand_step;
  std::vector<Real> uptake_demand_cumulative;
  std::vector<Real> uptake_demand_last_step;
  std::vector<Real> uptake_shortfall_interval;
  std::vector<Real> uptake_shortfall_step;
  std::vector<Real> uptake_shortfall_cumulative;
  // Count of owned live agents whose cap bound for that species.
  std::vector<Real> uptake_limited_interval;
  std::vector<Real> uptake_limited_step;
  std::vector<Real> uptake_limited_cumulative;
  std::vector<Real> delivery_reduction_interval;
  std::vector<Real> delivery_reduction_step;
  std::vector<Real> delivery_reduction_cumulative;
  std::vector<Real> delivery_retry_events_interval;
  std::vector<Real> delivery_retry_events_step;
  std::vector<Real> delivery_retry_events_cumulative;
  std::vector<Real> delivery_rationing_factor_interval;
  std::vector<Real> delivery_rationing_factor_step;
  std::vector<Real> delivery_rationing_factor_cumulative;
  std::vector<Real> delivery_infeasible_interval;
  std::vector<Real> delivery_infeasible_step;
  std::vector<Real> delivery_infeasible_cumulative;
  std::vector<Real> negative_delivery_events_interval;
  std::vector<Real> negative_delivery_events_step;
  std::vector<Real> negative_delivery_events_last_step;
  std::vector<Real> negative_delivery_events_cumulative;
  std::vector<Real> negative_delivery_mass_interval;
  std::vector<Real> negative_delivery_mass_step;
  std::vector<Real> negative_delivery_mass_last_step;
  std::vector<Real> negative_delivery_mass_cumulative;

  void resize_species_arrays(size_t species_count) {
    const auto resize_zero = [species_count](auto&... values) {
      (values.resize(species_count, 0.0), ...);
    };
    resize_zero(
        boundary_interval, boundary_step, boundary_last_step, boundary_cumulative,
        gradient_source_interval, gradient_source_step, gradient_source_last_step,
        gradient_source_cumulative, vbf_source_interval, vbf_source_step,
        vbf_source_last_step, vbf_source_cumulative, vbf_sink_interval,
        vbf_sink_step, vbf_sink_last_step, vbf_sink_cumulative,
        agent_uptake_interval, agent_uptake_step, agent_uptake_cumulative,
        agent_uptake_last_step, nutrient_blocking_fraction, maintenance_interval,
        maintenance_step, maintenance_last_step, maintenance_shortfall_last_step,
        maintenance_cumulative, maintenance_shortfall_interval,
        maintenance_shortfall_step, maintenance_shortfall_cumulative,
        maintenance_limited_agents_interval, maintenance_limited_agents_step,
        maintenance_limited_agents_cumulative, reaction_clip_interval,
        reaction_clip_step, reaction_clip_last_step, reaction_clip_cumulative,
        uptake_demand_interval, uptake_demand_step, uptake_demand_cumulative,
        uptake_demand_last_step, uptake_shortfall_interval, uptake_shortfall_step,
        uptake_shortfall_cumulative, uptake_limited_interval, uptake_limited_step,
        uptake_limited_cumulative, delivery_reduction_interval,
        delivery_reduction_step, delivery_reduction_cumulative,
        delivery_retry_events_interval, delivery_retry_events_step,
        delivery_retry_events_cumulative, delivery_infeasible_interval,
        delivery_infeasible_step, delivery_infeasible_cumulative,
        negative_delivery_events_interval, negative_delivery_events_step,
        negative_delivery_events_last_step, negative_delivery_events_cumulative,
        negative_delivery_mass_interval, negative_delivery_mass_step,
        negative_delivery_mass_last_step, negative_delivery_mass_cumulative);
    delivery_rationing_factor_interval.resize(species_count, 1.0);
    delivery_rationing_factor_step.resize(species_count, 1.0);
    delivery_rationing_factor_cumulative.resize(species_count, 1.0);
  }

  void reset_open_reporting_window() {
    const auto zero = [](auto&... values) {
      (std::ranges::fill(values, 0.0), ...);
    };
    zero(
        boundary_interval, boundary_step, boundary_last_step,
        gradient_source_interval, gradient_source_step, gradient_source_last_step,
        vbf_source_interval, vbf_source_step, vbf_source_last_step,
        vbf_sink_interval, vbf_sink_step, vbf_sink_last_step,
        agent_uptake_interval, agent_uptake_step, agent_uptake_last_step,
        nutrient_blocking_fraction, maintenance_interval, maintenance_step,
        maintenance_last_step, maintenance_shortfall_interval,
        maintenance_shortfall_step, maintenance_shortfall_last_step,
        maintenance_limited_agents_interval, maintenance_limited_agents_step,
        reaction_clip_interval, reaction_clip_step, reaction_clip_last_step,
        uptake_demand_interval, uptake_demand_step, uptake_demand_last_step,
        uptake_shortfall_interval, uptake_shortfall_step, uptake_limited_interval,
        uptake_limited_step, delivery_reduction_interval, delivery_reduction_step,
        delivery_retry_events_interval, delivery_retry_events_step,
        delivery_infeasible_interval, delivery_infeasible_step,
        negative_delivery_events_interval, negative_delivery_events_step,
        negative_delivery_events_last_step, negative_delivery_mass_interval,
        negative_delivery_mass_step, negative_delivery_mass_last_step);
    std::ranges::fill(delivery_rationing_factor_interval, 1.0);
    std::ranges::fill(delivery_rationing_factor_step, 1.0);
  }

  void init(size_t species_count) {
    boundary_interval.assign(species_count, 0.0);
    boundary_step.assign(species_count, 0.0);
    boundary_last_step.assign(species_count, 0.0);
    boundary_cumulative.assign(species_count, 0.0);
    gradient_source_interval.assign(species_count, 0.0);
    gradient_source_step.assign(species_count, 0.0);
    gradient_source_last_step.assign(species_count, 0.0);
    gradient_source_cumulative.assign(species_count, 0.0);
    vbf_source_interval.assign(species_count, 0.0);
    vbf_source_step.assign(species_count, 0.0);
    vbf_source_last_step.assign(species_count, 0.0);
    vbf_source_cumulative.assign(species_count, 0.0);
    vbf_sink_interval.assign(species_count, 0.0);
    vbf_sink_step.assign(species_count, 0.0);
    vbf_sink_last_step.assign(species_count, 0.0);
    vbf_sink_cumulative.assign(species_count, 0.0);
    agent_uptake_interval.assign(species_count, 0.0);
    agent_uptake_step.assign(species_count, 0.0);
    agent_uptake_cumulative.assign(species_count, 0.0);
    agent_uptake_last_step.assign(species_count, 0.0);
    nutrient_blocking_fraction.assign(species_count, 0.0);
    maintenance_interval.assign(species_count, 0.0);
    maintenance_step.assign(species_count, 0.0);
    maintenance_last_step.assign(species_count, 0.0);
    maintenance_shortfall_last_step.assign(species_count, 0.0);
    maintenance_cumulative.assign(species_count, 0.0);
    maintenance_shortfall_interval.assign(species_count, 0.0);
    maintenance_shortfall_step.assign(species_count, 0.0);
    maintenance_shortfall_cumulative.assign(species_count, 0.0);
    maintenance_limited_agents_interval.assign(species_count, 0.0);
    maintenance_limited_agents_step.assign(species_count, 0.0);
    maintenance_limited_agents_cumulative.assign(species_count, 0.0);
    reaction_clip_interval.assign(species_count, 0.0);
    reaction_clip_step.assign(species_count, 0.0);
    reaction_clip_last_step.assign(species_count, 0.0);
    reaction_clip_cumulative.assign(species_count, 0.0);
    uptake_demand_interval.assign(species_count, 0.0);
    uptake_demand_step.assign(species_count, 0.0);
    uptake_demand_cumulative.assign(species_count, 0.0);
    uptake_demand_last_step.assign(species_count, 0.0);
    uptake_shortfall_interval.assign(species_count, 0.0);
    uptake_shortfall_step.assign(species_count, 0.0);
    uptake_shortfall_cumulative.assign(species_count, 0.0);
    uptake_limited_interval.assign(species_count, 0.0);
    uptake_limited_step.assign(species_count, 0.0);
    uptake_limited_cumulative.assign(species_count, 0.0);
    delivery_reduction_interval.assign(species_count, 0.0);
    delivery_reduction_step.assign(species_count, 0.0);
    delivery_reduction_cumulative.assign(species_count, 0.0);
    delivery_retry_events_interval.assign(species_count, 0.0);
    delivery_retry_events_step.assign(species_count, 0.0);
    delivery_retry_events_cumulative.assign(species_count, 0.0);
    delivery_rationing_factor_interval.assign(species_count, 1.0);
    delivery_rationing_factor_step.assign(species_count, 1.0);
    delivery_rationing_factor_cumulative.assign(species_count, 1.0);
    delivery_infeasible_interval.assign(species_count, 0.0);
    delivery_infeasible_step.assign(species_count, 0.0);
    delivery_infeasible_cumulative.assign(species_count, 0.0);
    negative_delivery_events_interval.assign(species_count, 0.0);
    negative_delivery_events_step.assign(species_count, 0.0);
    negative_delivery_events_last_step.assign(species_count, 0.0);
    negative_delivery_events_cumulative.assign(species_count, 0.0);
    negative_delivery_mass_interval.assign(species_count, 0.0);
    negative_delivery_mass_step.assign(species_count, 0.0);
    negative_delivery_mass_last_step.assign(species_count, 0.0);
    negative_delivery_mass_cumulative.assign(species_count, 0.0);
  }

  void add_interval(Int species, Real boundary, Real source, Real sink,
                    Real uptake) {
    const auto index = static_cast<size_t>(species);
    boundary_interval[index] += boundary;
    vbf_source_interval[index] += source;
    vbf_source_step[index] += source;
    vbf_sink_interval[index] += sink;
    vbf_sink_step[index] += sink;
    agent_uptake_interval[index] += uptake;
  }

  void add_boundary(Int species, Real amount) {
    boundary_step[static_cast<size_t>(species)] += amount;
  }

  void add_gradient_source(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    gradient_source_step[static_cast<size_t>(species)] += amount;
  }

  void add_agent_uptake(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    agent_uptake_step[static_cast<size_t>(species)] += amount;
  }

  void add_maintenance(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    maintenance_step[static_cast<size_t>(species)] += amount;
  }

  // Unfunded maintenance demand, in mol.
  void add_maintenance_shortfall(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    maintenance_shortfall_step[static_cast<size_t>(species)] += amount;
  }

  // Count of owned agents whose requested maintenance draw was short-funded.
  void add_maintenance_limited_agents(Int species, Real count) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    maintenance_limited_agents_step[static_cast<size_t>(species)] += count;
  }

  void add_uptake_demand(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    uptake_demand_step[static_cast<size_t>(species)] += amount;
  }

  void add_uptake_shortfall(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    uptake_shortfall_step[static_cast<size_t>(species)] += amount;
  }

  void add_uptake_limited(Int species, Real count) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    uptake_limited_step[static_cast<size_t>(species)] += count;
  }

  void add_delivery_retry_events(Int species, Real count) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    delivery_retry_events_step[static_cast<size_t>(species)] += count;
  }

  void add_delivery_rationing_factor(Int species, Real factor) {
    if (species < 0
        || static_cast<size_t>(species)
            >= delivery_rationing_factor_step.size()) {
      return;
    }
    auto& value = delivery_rationing_factor_step[static_cast<size_t>(species)];
    value = std::min(value, std::clamp(factor, 0.0, 1.0));
  }

  void add_delivery_infeasible(Int species, Real count) {
    if (species < 0
        || static_cast<size_t>(species) >= delivery_infeasible_step.size()) {
      return;
    }
    delivery_infeasible_step[static_cast<size_t>(species)] += count;
  }

  void add_negative_delivery_excursion(
      Int species, Real event_count, Real created_mass) {
    if (species < 0
        || static_cast<size_t>(species)
            >= negative_delivery_events_step.size()) {
      return;
    }
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    negative_delivery_events_step[static_cast<size_t>(species)] += event_count;
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    negative_delivery_mass_step[static_cast<size_t>(species)] += created_mass;
  }

  void add_reaction_clip(Int species, Real amount) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    reaction_clip_step[static_cast<size_t>(species)] += amount;
  }

  void refresh_nutrient_blocking_fraction() {
    nutrient_blocking_fraction.resize(agent_uptake_interval.size(), 0.0);
    for (size_t i = 0; i < nutrient_blocking_fraction.size(); ++i) {
      const Real agent_removal =
          agent_uptake_interval[i] + maintenance_interval[i];
      const Real total = agent_removal + vbf_sink_interval[i];
      nutrient_blocking_fraction[i] =
          total > 0.0 ? agent_removal / total : 0.0;
    }
  }

  void commit_agent_uptake_step() {
    for (size_t i = 0; i < agent_uptake_step.size(); ++i) {
      agent_uptake_last_step[i] = agent_uptake_step[i];
      uptake_demand_last_step[i] = uptake_demand_step[i];
      maintenance_last_step[i] = maintenance_step[i];
      maintenance_shortfall_last_step[i] = maintenance_shortfall_step[i];
      agent_uptake_interval[i] += agent_uptake_step[i];
      maintenance_interval[i] += maintenance_step[i];
      maintenance_shortfall_interval[i] += maintenance_shortfall_step[i];
      maintenance_limited_agents_interval[i] +=
          maintenance_limited_agents_step[i];
      uptake_demand_interval[i] += uptake_demand_step[i];
      uptake_shortfall_interval[i] += uptake_shortfall_step[i];
      uptake_limited_interval[i] += uptake_limited_step[i];
      delivery_reduction_interval[i] += delivery_reduction_step[i];
      delivery_retry_events_interval[i] += delivery_retry_events_step[i];
      delivery_rationing_factor_interval[i] = std::min(
          delivery_rationing_factor_interval[i],
          delivery_rationing_factor_step[i]);
      delivery_infeasible_interval[i] += delivery_infeasible_step[i];
      agent_uptake_step[i] = 0.0;
      maintenance_step[i] = 0.0;
      maintenance_shortfall_step[i] = 0.0;
      maintenance_limited_agents_step[i] = 0.0;
      uptake_demand_step[i] = 0.0;
      uptake_shortfall_step[i] = 0.0;
      uptake_limited_step[i] = 0.0;
      delivery_reduction_step[i] = 0.0;
      delivery_retry_events_step[i] = 0.0;
      delivery_rationing_factor_step[i] = 1.0;
      delivery_infeasible_step[i] = 0.0;
    }
  }

  Real agent_uptake_for_step(Int species) const {
    return agent_uptake_last_step[static_cast<size_t>(species)];
  }

  Real boundary_for_step(Int species) const {
    return boundary_last_step[static_cast<size_t>(species)];
  }

  Real gradient_source_for_step(Int species) const {
    return gradient_source_last_step[static_cast<size_t>(species)];
  }

  Real vbf_source_for_step(Int species) const {
    return vbf_source_last_step[static_cast<size_t>(species)];
  }

  Real vbf_sink_for_step(Int species) const {
    return vbf_sink_last_step[static_cast<size_t>(species)];
  }

  Real uptake_demand_for_step(Int species) const {
    return uptake_demand_last_step[static_cast<size_t>(species)];
  }

  Real maintenance_for_step(Int species) const {
    return maintenance_last_step[static_cast<size_t>(species)];
  }

  Real reaction_clip_for_step(Int species) const {
    return reaction_clip_last_step[static_cast<size_t>(species)];
  }

  Real negative_delivery_events_for_step(Int species) const {
    return negative_delivery_events_last_step[static_cast<size_t>(species)];
  }

  Real negative_delivery_mass_for_step(Int species) const {
    return negative_delivery_mass_last_step[static_cast<size_t>(species)];
  }

  void commit_boundary_and_reaction_step() {
    for (size_t i = 0; i < boundary_step.size(); ++i) {
      boundary_last_step[i] = boundary_step[i];
      gradient_source_last_step[i] = gradient_source_step[i];
      vbf_source_last_step[i] = vbf_source_step[i];
      vbf_sink_last_step[i] = vbf_sink_step[i];
      reaction_clip_last_step[i] = reaction_clip_step[i];
      negative_delivery_events_last_step[i] =
          negative_delivery_events_step[i];
      negative_delivery_mass_last_step[i] = negative_delivery_mass_step[i];
      boundary_interval[i] += boundary_step[i];
      gradient_source_interval[i] += gradient_source_step[i];
      reaction_clip_interval[i] += reaction_clip_step[i];
      negative_delivery_events_interval[i] +=
          negative_delivery_events_step[i];
      negative_delivery_mass_interval[i] += negative_delivery_mass_step[i];
      boundary_step[i] = 0.0;
      gradient_source_step[i] = 0.0;
      vbf_source_step[i] = 0.0;
      vbf_sink_step[i] = 0.0;
      reaction_clip_step[i] = 0.0;
      negative_delivery_events_step[i] = 0.0;
      negative_delivery_mass_step[i] = 0.0;
    }
  }

  void close_interval() {
    for (size_t i = 0; i < boundary_interval.size(); ++i) {
      boundary_cumulative[i] += boundary_interval[i];
      gradient_source_cumulative[i] += gradient_source_interval[i];
      vbf_source_cumulative[i] += vbf_source_interval[i];
      vbf_sink_cumulative[i] += vbf_sink_interval[i];
      agent_uptake_cumulative[i] += agent_uptake_interval[i];
      maintenance_cumulative[i] += maintenance_interval[i];
      maintenance_shortfall_cumulative[i] += maintenance_shortfall_interval[i];
      maintenance_limited_agents_cumulative[i] +=
          maintenance_limited_agents_interval[i];
      uptake_demand_cumulative[i] += uptake_demand_interval[i];
      uptake_shortfall_cumulative[i] += uptake_shortfall_interval[i];
      uptake_limited_cumulative[i] += uptake_limited_interval[i];
      delivery_reduction_cumulative[i] += delivery_reduction_interval[i];
      delivery_retry_events_cumulative[i] +=
          delivery_retry_events_interval[i];
      delivery_rationing_factor_cumulative[i] = std::min(
          delivery_rationing_factor_cumulative[i],
          delivery_rationing_factor_interval[i]);
      delivery_infeasible_cumulative[i] += delivery_infeasible_interval[i];
      reaction_clip_cumulative[i] += reaction_clip_interval[i];
      negative_delivery_events_cumulative[i] +=
          negative_delivery_events_interval[i];
      negative_delivery_mass_cumulative[i] +=
          negative_delivery_mass_interval[i];
      boundary_interval[i] = 0.0;
      gradient_source_interval[i] = 0.0;
      vbf_source_interval[i] = 0.0;
      vbf_sink_interval[i] = 0.0;
      agent_uptake_interval[i] = 0.0;
      maintenance_interval[i] = 0.0;
      maintenance_shortfall_interval[i] = 0.0;
      maintenance_limited_agents_interval[i] = 0.0;
      uptake_demand_interval[i] = 0.0;
      uptake_shortfall_interval[i] = 0.0;
      uptake_limited_interval[i] = 0.0;
      delivery_reduction_interval[i] = 0.0;
      delivery_retry_events_interval[i] = 0.0;
      delivery_rationing_factor_interval[i] = 1.0;
      delivery_infeasible_interval[i] = 0.0;
      reaction_clip_interval[i] = 0.0;
      negative_delivery_events_interval[i] = 0.0;
      negative_delivery_mass_interval[i] = 0.0;
    }
  }
};

struct DeliveryRetryResult {
  bool negative_after_solve = false;
  Real retry_events = 0.0;
  Real delivery_reduction = 0.0;
  Real rationing_factor = 1.0;
};

enum class EpithelialBoundaryMode {
  Dirichlet,
  Robin,
  Flux,
};

struct ChemicalSpec {
  std::string name;
  Real diff_coeff = 0.0;       // diffusion coefficient in free water (m^2/s)
  Real retardation = 1.0;      // mucin retardation factor (effective D = D_free / retardation)
  Real initial_conc = 0.0;     // initial bulk concentration (mol/m^3)
  Real boundary_conc = 0.0;    // Dirichlet boundary (epithelial supply or luminal)
  Real decay_rate = 0.0;       // first-order decay (1/s)

  // z-dependent gradient: C(z) = C_max * exp(-z_rel / z_gradient_lambda)
  bool z_gradient_enabled = false;
  Real z_gradient_lambda  = 25.0e-6;  // characteristic decay length (m)

  // Stable backward-Euler directional diffusion for nutrients/small molecules.
  // Toxin fields remain false because QSSA Green's functions handle them.
  bool diffusion_enabled = false;

  EpithelialBoundaryMode epithelial_boundary_mode =
      EpithelialBoundaryMode::Dirichlet;
  Real epithelial_transfer_coeff = 0.0;  // Robin k (m/s)
  Real epithelial_flux = 0.0;             // fixed flux J (mol/m^2/s)
  bool delivery_enabled = false;         // agent delivery sink participates
  // Well-mixed bulk chemostat ODE handles this species uniformly instead of
  // 3D diffusion, epithelial boundary overwrite, and spatial delivery.
  bool bulk_chemostat_mode = false;

  // Optional luminal (z = L_z) Robin boundary (e.g., 150 um dual-zone top carbon
  // or matched DtN radiation outflow for oxygen).
  // Disabled by default (pure zero-flux Neumann at z = L_z).
  bool luminal_robin_enabled = false;
  Real luminal_boundary_conc = 0.0;      // Robin reservoir conc at z = L_z (mol/m^3)
  Real luminal_transfer_coeff = 0.0;     // Robin transfer coeff at z = L_z (m/s)
  // Second-order face-extrapolated Robin transfer coefficient:
  //   k_eff = k / (1 + 0.5 * k * dx_z / D_eff)
  // applied to both epithelial (z = 0) and luminal (z = L_z) Robin faces.
  bool robin_face_extrapolated = false;

  [[nodiscard]] Real effective_robin_transfer_coeff(Real k, Real dx_z) const {
    if (k <= 0.0 || !robin_face_extrapolated || dx_z <= 0.0) {
      return k;
    }
    const Real d_eff = diff_coeff / retardation;
    if (d_eff <= 0.0) {
      return k;
    }
    return k / (1.0 + 0.5 * k * dx_z / d_eff);
  }

  bool diffuses() const {
    return diffusion_enabled && !bulk_chemostat_mode
        && diff_coeff > 0.0 && retardation > 0.0;
  }
};

class ChemicalField {
 public:
  enum class DecompositionMode { Replicated, Slab };

  ChemicalField();
  ChemicalField(const ChemicalField& other);
  ChemicalField& operator=(const ChemicalField& other);
  ChemicalField(ChemicalField&& other) noexcept;
  ChemicalField& operator=(ChemicalField&& other) noexcept;
  ~ChemicalField();

  // Pure pre-allocation host memory estimator across concentration, reaction,
  // scratch, VBF, and delivery vectors.
  [[nodiscard]] static ChemicalFieldMemoryFootprint estimate_memory_footprint(
      Int nx, Int ny, Int nz, Int num_species, Int nprocs, Int ranks_per_node,
      bool slab_mode, bool delivery_any, Int halo_width = 0);

  [[nodiscard]] static std::optional<uint64_t>
  parse_proc_meminfo_available_bytes(std::string_view meminfo);
  [[nodiscard]] static std::optional<uint64_t>
  query_available_host_memory_bytes();
  [[nodiscard]] static Int query_ranks_per_node(Int fallback_nprocs = 1);
  [[nodiscard]] static ChemicalFieldMemoryGuardDecision evaluate_memory_guard(
      const ChemicalFieldMemoryGuardInput& input);

  void init(const Domain& domain, const std::vector<ChemicalSpec>& specs,
            std::string_view decomposition = "replicated",
            Real delivery_far_field_radius = 0.0);

  Int num_species() const { return nspec_; }
  Int ncells() const { return ncells_; }
  Int global_ncells() const { return global_ncells_; }
  Int global_nx() const { return global_nx_; }
  Int owned_ncells() const {
    return (owned_x_end_ - owned_x_begin_) * global_ny_ * global_nz_;
  }
  Int owned_storage_x_begin() const { return halo_width_; }
  Int owned_storage_x_end() const {
    return halo_width_ + owned_x_end_ - owned_x_begin_;
  }
  Int global_ny() const { return global_ny_; }
  Int global_nz() const { return global_nz_; }
  Int storage_nx() const { return storage_nx_; }
  bool delivery_storage_allocated() const {
    return delivery_storage_allocated_;
  }

  // Concentration accessors [species][storage cell].
  Real conc(Int spec, Int cell) const {
    assert(cell >= 0 && cell < ncells_);
    ensure_host_conc_current(spec);
    return host_store_->conc[spec][cell];
  }
  Real& conc(Int spec, Int cell) {
    assert(cell >= 0 && cell < ncells_);
    ensure_host_conc_current(spec);
    return host_store_->conc[spec][cell];
  }
  Real conc_global(Int spec, Int cell) const {
    const Int storage_cell = global_to_storage_cell(cell);
    assert(storage_cell >= 0);
    ensure_host_conc_current(spec);
    return host_store_->conc[spec][storage_cell];
  }
  Real& conc_global(Int spec, Int cell) {
    const Int storage_cell = global_to_storage_cell(cell);
    assert(storage_cell >= 0);
    ensure_host_conc_current(spec);
    return host_store_->conc[spec][storage_cell];
  }

  // Reaction rate [species][storage cell] (mol/m^3/s, negative = consumption)
  Real reac(Int spec, Int cell) const {
    assert(cell >= 0 && cell < ncells_);
    return reac_[spec][cell];
  }
  Real& reac(Int spec, Int cell) {
    assert(cell >= 0 && cell < ncells_);
    return reac_[spec][cell];
  }
  Real reac_global(Int spec, Int cell) const {
    const Int storage_cell = global_to_storage_cell(cell);
    assert(storage_cell >= 0);
    return reac_[spec][storage_cell];
  }
  Real& reac_global(Int spec, Int cell) {
    const Int storage_cell = global_to_storage_cell(cell);
    assert(storage_cell >= 0);
    return reac_[spec][storage_cell];
  }

  // Global cell mapping. In slab mode, only owned cells and configured halo
  // cells map to storage; an out-of-range global cell is a programming error.
  Int owned_global_x_begin() const { return owned_x_begin_; }
  Int owned_global_x_end() const { return owned_x_end_; }
  Int grid_halo_width() const { return halo_width_; }
  Int global_to_storage_cell(Int global_cell) const;
  Int storage_to_global_cell(Int storage_cell) const;
  bool owns_global_cell(Int global_cell) const;
  bool global_cell_in_halo(Int global_cell) const;
  bool slab_mode() const { return mode_ == DecompositionMode::Slab; }

  // Make slab concentration halos current after chemistry and before the next
  // biology pass. Replicated mode is intentionally a no-op.
  void exchange_concentration_halos();

  // Host concentration residency invariant:
  // the flag means the host row may hold writes not present on the device.
  // Clear it only after an actual upload or download of that species. Every
  // new host concentration writer must mark the species; set
  // GUTIBM_GPU_RESIDENCY_AUDIT=1 to catch missed marks.
  void mark_host_conc_dirty(Int spec);
  void mark_all_host_conc_dirty();
  bool host_conc_dirty(Int spec) const;
  void clear_host_conc_dirty(Int spec);

  // Device concentration residency invariant:
  // the flag means the device row holds writes not yet downloaded to host.
  // Host concentration readers lazily materialize only the requested species.
  void bind_gpu_mirror(std::shared_ptr<ChemicalFieldGpuLink> link);
  void mark_device_conc_dirty(Int spec);
  void mark_all_device_conc_dirty();
  bool device_conc_dirty(Int spec) const;
  bool any_device_conc_dirty() const;
  void clear_device_conc_dirty(Int spec);
  void materialize_species_from_device(Int spec) const;
  void materialize_all_from_device() const;

  // Reset reaction rates to zero each timestep
  void zero_reactions();
  // The flag means the host row may hold writes that are not on the device.
  // It is cleared only after an actual upload or download of that species.
  // Every new host reaction writer must mark its species dirty; the cached
  // GPU residency audit checks this invariant at device-authoritative points.
  void mark_host_reac_dirty(Int spec);
  void mark_all_host_reac_dirty();
  bool host_reac_dirty(Int spec) const;
  void clear_host_reac_dirty(Int spec);
  void add_sink_rate_global(Int spec, Int cell, Real rate);
  void add_prescribed_sink_global(Int spec, Int cell, Real amount);
  void add_prescribed_sinks(Int spec, const std::vector<Real>& amounts);
  void add_vbf_sink_rate_global(Int spec, Int cell, Real rate);
  void add_vbf_sink_rates(Int spec, const std::vector<Real>& rates);
  void split_delivery_sink_realized(Int spec);
  void add_sink_rate_global(Int cell, Real rate);
  Real sink_realized_global(Int spec, Int cell) const;
  Real sink_realized_global(Int cell) const;
  Real total_sink_realized_global(Int spec, Int cell) const;
  Real vbf_sink_realized_global(Int spec, Int cell) const;
  Real vbf_sink_realized(Int spec) const;
  Real prescribed_sink_global(Int spec, Int cell) const;
  const std::vector<Real>& prescribed_sink_storage(Int spec) const;
  bool prescribed_sink_active(Int spec) const;
  void add_delivery_reduction(Int spec, Real amount);
  bool has_sink_rate(Int spec) const;
  bool has_sink_rate() const;

  // Apply stable implicit diffusion for enabled nutrient species.
  void apply_diffusion(const Domain& domain, Real dt);
  bool apply_diffusion_gpu(ChemicalFieldGpu& gpu, const Domain& domain,
                           Real dt);
  // Apply only the periodic x-direction solve.  GPU slab chemistry uses this
  // exact host path because a global periodic line spans MPI slabs.
  void apply_periodic_x_diffusion(const Domain& domain, Real dt);
  void apply_periodic_x_diffusion(const Domain& domain, Real dt, Int spec);
  void apply_periodic_y_diffusion(const Domain& domain, Real dt, Int spec);
  void apply_bounded_z_diffusion(const Domain& domain, Real dt, Int spec);

  // Apply boundary conditions
  void apply_boundaries(const Domain& domain);

  // Optional per-step diagnostics, enabled only by
  // GUTIBM_DEBUG_NUTRIENT_LEDGER.
  void debug_report_step(const Domain& domain) const;

  // Sum rank-local agent reaction fields before spatial diffusion.
  bool reaction_reduce_is_noop() const;
  void sum_reactions_across_ranks();
  void sum_prescribed_sinks_across_ranks();
  void sum_agent_uptake_across_ranks();
  void sum_values_across_ranks(std::vector<Real>& values) const;
  void sum_accounting_across_ranks();

  // Get species index by name
  Int find(std::string_view name) const;

  const ChemicalSpec& spec(Int i) const { return specs_[i]; }
  const std::vector<ChemicalSpec>& specs() const { return specs_; }
  NutrientFluxAccounting& flux_accounting() { return flux_accounting_; }
  const NutrientFluxAccounting& flux_accounting() const {
    return flux_accounting_;
  }

  // Raw data for HDF5 output
  const std::vector<std::vector<Real>>& conc_data() const {
    ensure_all_host_conc_current();
    return host_store_->conc;
  }
  const std::vector<Real>& species_concentration(Int spec) const {
    assert(spec >= 0 && spec < nspec_);
    ensure_host_conc_current(spec);
    const auto& row = host_store_->conc[static_cast<size_t>(spec)];
    assert(static_cast<Int>(row.size()) == ncells_);
    return row;
  }
  const std::vector<Real>& species_reaction(Int spec) const {
    assert(spec >= 0 && spec < nspec_);
    const auto& row = reac_[static_cast<size_t>(spec)];
    assert(static_cast<Int>(row.size()) == ncells_);
    return row;
  }
  std::vector<Real>& mutable_species_concentration(Int spec) {
    assert(spec >= 0 && spec < nspec_);
    ensure_host_conc_current(spec);
    auto& row = host_store_->conc[static_cast<size_t>(spec)];
    assert(static_cast<Int>(row.size()) == ncells_);
    mark_host_conc_dirty(spec);
    return row;
  }
  std::vector<Real>& mutable_species_reaction(Int spec) {
    assert(spec >= 0 && spec < nspec_);
    auto& row = reac_[static_cast<size_t>(spec)];
    assert(static_cast<Int>(row.size()) == ncells_);
    mark_host_reac_dirty(spec);
    return row;
  }

  // Direct buffer access for ChemicalFieldGpu mirror transfers without
  // re-entering lazy materialization.
  const std::vector<Real>& raw_species_concentration(Int spec) const {
    assert(spec >= 0 && spec < nspec_);
    return host_store_->conc[static_cast<size_t>(spec)];
  }
  std::vector<Real>& raw_mutable_species_concentration(Int spec) const {
    assert(spec >= 0 && spec < nspec_);
    return host_store_->conc[static_cast<size_t>(spec)];
  }

  // Cumulative count of negative-O2 cell occurrences observed across diffusion
  // sweeps (strictly 0 under the stiff-sink Z-coupled implicit O2 solver).
  [[nodiscard]] uint64_t negative_o2_excursions() const {
    return negative_o2_excursions_;
  }
  void reset_negative_o2_excursions() { negative_o2_excursions_ = 0; }

 private:
  void ensure_host_conc_current(Int spec) const {
    if (gpu_link_ != nullptr && gpu_link_->dirty_count.load() != 0) {
      materialize_species_from_device(spec);
    }
  }
  void ensure_all_host_conc_current() const {
    if (gpu_link_ != nullptr && gpu_link_->dirty_count.load() != 0) {
      materialize_all_from_device();
    }
  }
  void ensure_delivery_storage();
  void invalidate_gpu_prescribed_sink(Int spec);
  void invalidate_all_gpu_prescribed_sinks();

  Int nspec_  = 0;
  Int ncells_ = 0;
  Int global_ncells_ = 0;
  Int global_nx_ = 0;
  Int global_ny_ = 0;
  Int global_nz_ = 0;
  Int owned_x_begin_ = 0;
  Int owned_x_end_ = 0;
  Real delivery_far_field_radius_ = 0.0;
  DeliverySupportStencil delivery_support_stencil_;
  bool delivery_storage_allocated_ = false;
  std::vector<char> delivery_affected_mask_;
  std::vector<Int> delivery_affected_cells_;
  Int halo_width_ = 0;
  Int storage_nx_ = 0;
  DecompositionMode mode_ = DecompositionMode::Replicated;
  const Domain* domain_ = nullptr;
  std::vector<ChemicalSpec> specs_;
  // Host concentrations and dirty flags live in a heap store so const readers
  // can lazily materialize device-resident values without mutable members.
  struct HostConcentrationStore {
    std::vector<std::vector<Real>> conc;  // [nspec][ncells]
    std::vector<bool> host_dirty;
    std::vector<uint8_t> device_dirty;
  };
  std::unique_ptr<HostConcentrationStore> host_store_;
  std::shared_ptr<ChemicalFieldGpuLink> gpu_link_;
  std::vector<std::vector<Real>> reac_;   // [nspec][ncells]
  std::vector<bool> host_reac_dirty_;
  std::vector<std::vector<Real>> sink_rate_;      // [species][ncells], 1/s
  std::vector<std::vector<Real>> vbf_sink_rate_;  // [species][ncells], 1/s
  std::vector<std::vector<Real>> sink_realized_;  // agent share, mol this step
  std::vector<std::vector<Real>> total_sink_realized_;  // total, mol this step
  std::vector<std::vector<Real>> vbf_sink_realized_;  // VBF share, mol this step
  std::vector<std::vector<Real>> prescribed_sink_;  // agent draw, mol this step
  std::vector<bool> prescribed_active_;
  NutrientFluxAccounting flux_accounting_;
  std::vector<Real> debug_initial_content_;
  uint64_t negative_o2_excursions_ = 0;

  [[nodiscard]] bool use_stiff_oxygen_z_coupled(
      const Domain& domain, Int spec, Real dt) const;
  void apply_stiff_oxygen_z_coupled(
      const Domain& domain, Int spec, Real dt, bool slab_mode);
  void record_o2_negative_excursions(Int spec, Real prior_neg_events);
  void apply_diffusion_slab(const Domain& domain, Real dt);
  void apply_diffusion_species(const Domain& domain, Real dt, Int spec);
  void apply_diffusion_slab_species(const Domain& domain, Real dt, Int spec);
  DeliveryRetryResult run_delivery_rationing_for_species(
      Int species, const Domain& domain,
      const std::vector<Real>& concentration_snapshot,
      const NutrientFluxAccounting& flux_snapshot,
      const std::vector<Real>& realized_snapshot,
      const std::vector<Real>& prescribed_snapshot,
      const std::function<void()>& solve);
  void solve_gpu_delivery_species(ChemicalFieldGpu& gpu, const Domain& domain,
                                  Int spec, Real dt,
                                  const ChemicalSpec& chemical,
                                  bool& prescribed_uploaded);
  void record_delivery_rationing(
      Int species, const ChemicalSpec& chemical,
      const DeliveryRetryResult& result);
  void apply_boundaries_slab(const Domain& domain);
  void finalize_delivery_realized(Int spec);
};

}  // namespace gutibm

#endif  // GUTIBM_CHEMICAL_FIELD_H
