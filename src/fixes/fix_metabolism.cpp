/* -----------------------------------------------------------------------
   GutIBM – Metabolism fix implementation
   ----------------------------------------------------------------------- */

#include "fix_metabolism.h"
#include "fix_motility.h"
#include "space_limited_growth.h"
#include "species_names.h"
#include "simulation.h"
#include "receptor_utils.h"
#include "carbon_maintenance.h"
#include "metabolic_mode.h"
#include "error.h"
#include "delivery_support.h"
#include "vbf_mucin_liberation.h"
#include <cassert>
#include <cmath>
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
#ifdef GUTIBM_MPI
#include <mpi.h>
#endif
#ifdef GUTIBM_OPENMP
#include <omp.h>
#include <utility>
#endif

namespace gutibm {

FixMetabolism::FixMetabolism(Simulation& sim, const MetabolismConfig& cfg)
    : Fix("metabolism", sim), cfg_(cfg) {}

void FixMetabolism::init() {
  ensure_delivery_support_stencil();
}

Real FixMetabolism::delivery_concentration(
    const Agent& agent, Int species_index) const {
  const auto& chem = sim_.chemical_field();
  if (cfg_.delivery_far_field_radius <= 0.0) {
    return chem.conc_global(species_index, agent.grid_cell);
  }

  const auto& support = delivery_support_cells(agent);
  Real concentration_sum = 0.0;
  for (const Int cell : support) {
    concentration_sum += chem.conc_global(species_index, cell);
  }
  return support.empty()
      ? 0.0
      : concentration_sum / static_cast<Real>(support.size());
}

std::vector<Int> FixMetabolism::enumerate_delivery_support_cells(
    const Agent& agent) const {
  const auto& domain = sim_.domain();
  const Real radius = cfg_.delivery_far_field_radius;
  if (radius <= 0.0) {
    return {agent.grid_cell};
  }
  std::vector<Int> support;
  if (delivery_support_stencil_.matches(domain, radius)) {
    enumerate_physical_delivery_ball(
        domain, agent.x, delivery_support_stencil_, support);
  } else {
    support = enumerate_physical_delivery_ball(domain, agent.x, radius);
  }
  if (support.empty() && agent.grid_cell >= 0) {
    support.push_back(agent.grid_cell);
  }
  return support;
}

void FixMetabolism::ensure_delivery_support_stencil() {
  if (!delivery_support_stencil_.matches(
          sim_.domain(), cfg_.delivery_far_field_radius)) {
    delivery_support_stencil_ = make_delivery_support_stencil(
        sim_.domain(), cfg_.delivery_far_field_radius);
  }
}

const std::vector<Int>& FixMetabolism::delivery_support_cells(
    const Agent& agent) const {
  if (auto cached = delivery_support_cache_.find(agent.identity.tag);
      cached != delivery_support_cache_.end()) {
    return cached->second;
  }
  // Prepared entries are read-only; an unexpected miss uses per-thread
  // scratch rather than mutating the shared cache.
  static thread_local std::vector<Int> scratch;
  scratch = enumerate_delivery_support_cells(agent);
  return scratch;
}

void FixMetabolism::prepare_delivery_support_cache() {
  ensure_delivery_support_stencil();
  delivery_support_cache_.clear();
  if (cfg_.uptake_limit_mode != UptakeLimitMode::Delivery
      || cfg_.delivery_far_field_radius <= 0.0) {
    return;
  }
  delivery_support_cache_.reserve(sim_.agents().size());
  for (const Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.grid_cell < 0) {
      continue;
    }
    delivery_support_cache_.try_emplace(
        agent.identity.tag, enumerate_delivery_support_cells(agent));
  }
}

void FixMetabolism::add_delivery_mass(
    Int species_index, const Agent& agent, Real amount) const {
  if (amount <= 0.0) return;
  auto& chem = sim_.chemical_field();
  if (cfg_.delivery_far_field_radius <= 0.0) {
    if (agent.grid_cell < 0) return;
    chem.add_prescribed_sink_global(species_index, agent.grid_cell, amount);
    return;
  }
  const auto& support = delivery_support_cells(agent);
  if (support.empty()) return;
  const Real per_cell = amount / static_cast<Real>(support.size());
  Real deposited = 0.0;
  for (size_t i = 0; i < support.size(); ++i) {
    const Real share = i + 1 == support.size()
        ? amount - deposited : per_cell;
    chem.add_prescribed_sink_global(species_index, support[i], share);
    deposited += share;
  }
}

Real FixMetabolism::delivery_field_funding(
    Int species_index, const Agent& agent, Real amount,
    const std::vector<Real>& requested_by_cell) const {
  if (amount <= 0.0) return 0.0;
  const auto& chem = sim_.chemical_field();
  const auto& support = delivery_support_cells(agent);
  if (support.empty()) return 0.0;
  const Real per_cell = amount / static_cast<Real>(support.size());
  Real deposited = 0.0;
  Real funding = 0.0;
  for (size_t i = 0; i < support.size(); ++i) {
    const Real share = i + 1 == support.size()
        ? amount - deposited : per_cell;
    const Int cell = support[i];
    if (const Real requested =
            requested_by_cell[static_cast<size_t>(cell)];
        requested > 0.0) {
      funding += chem.prescribed_sink_global(species_index, cell)
          * (share / requested);
    }
    deposited += share;
  }
  return funding;
}

namespace {

struct DeliveryFunding {
  Real maintenance_paid = 0.0;
  Real growth_funded = 0.0;
  Real growth_fraction = 0.0;
};

void apply_delivery_shrinkage(Agent& agent, Real dt) {
  agent.biomass = std::max(agent.biomass + agent.pending_biomass, 1.0e-20);
  const Real volume = agent.biomass / CELL_DENSITY_DEFAULT;
  agent.radius = std::cbrt(3.0 * volume / (4.0 * PI));
  agent.mass = agent.biomass;
  agent.timers.age += dt;
}

DeliveryFunding calculate_delivery_funding(
    Real growth_demand, Real maintenance_demand, Real funded_total) {
  const Real total_demand = growth_demand + maintenance_demand;
  const Real share = std::min(total_demand, std::max(0.0, funded_total));
  DeliveryFunding funding;
  funding.maintenance_paid = std::min(maintenance_demand, share);
  funding.growth_funded = std::min(
      growth_demand,
      std::max(0.0, share - funding.maintenance_paid));
  funding.growth_fraction = growth_demand > 0.0
      ? funding.growth_funded / growth_demand : 0.0;
  return funding;
}

void record_delivery_funding(
    ChemicalField& chem, Int species_index, Real growth_demand,
    Real maint_demand, const DeliveryFunding& funding) {
  chem.flux_accounting().add_maintenance(
      species_index, funding.maintenance_paid);
  if (uptake::delivery_funding_shortfall(
          maint_demand, funding.maintenance_paid)) {
    chem.flux_accounting().add_maintenance_shortfall(
        species_index, maint_demand - funding.maintenance_paid);
    chem.flux_accounting().add_maintenance_limited_agents(
        species_index, 1.0);
  }
  chem.flux_accounting().add_agent_uptake(
      species_index, funding.growth_funded);
  if (uptake::delivery_funding_shortfall(
          growth_demand, funding.growth_funded)) {
    chem.flux_accounting().add_uptake_shortfall(
        species_index, growth_demand - funding.growth_funded);
    chem.flux_accounting().add_uptake_limited(species_index, 1.0);
  }
}

void apply_delivery_funding(
    Agent& agent, const DeliveryFunding& funding, Real dt) {
  if (agent.mu_realized > 0.0) {
    agent.mu_realized *= funding.growth_fraction;
  }
  agent.biomass += agent.pending_biomass * funding.growth_fraction;
  const Real volume = std::max(agent.biomass, 1.0e-20)
      / CELL_DENSITY_DEFAULT;
  agent.biomass = std::max(agent.biomass, 1.0e-20);
  agent.radius = std::cbrt(3.0 * volume / (4.0 * PI));
  agent.mass = agent.biomass;
  agent.timers.age += dt;
}

Real implicit_ferric_enterobactin_reimport(
    Real ferric_after_production, Real vmax, Real km, Real dt) {
  if (ferric_after_production <= 0.0 || vmax <= 0.0 || dt <= 0.0) {
    return 0.0;
  }
  const Real linear_term = km + dt * vmax - ferric_after_production;
  const Real discriminant = linear_term * linear_term
      + 4.0 * ferric_after_production * km;
  const Real root = std::sqrt(discriminant);
  const Real ferric_after_reimport = linear_term >= 0.0
      ? 2.0 * ferric_after_production * km / (linear_term + root)
      : 0.5 * (-linear_term + root);
  return (ferric_after_production - ferric_after_reimport) / dt;
}

template <typename SupportLookup>
GpuDeliverySupportCsr build_delivery_support_csr(
    const AgentPool& agents, const ChemicalField& chem, Real radius,
    const SupportLookup& support_lookup) {
  GpuDeliverySupportCsr csr;
  if (radius <= 0.0 || agents.size() <= 0) return csr;
  csr.offsets.resize(static_cast<size_t>(agents.size()) + 1, 0);
  for (Int i = 0; i < agents.size(); ++i) {
    if (const Agent& agent = agents[i];
        agent.state != PhenoState::DEAD && !agent.flags.is_ghost
        && agent.grid_cell >= 0) {
      const auto& support = support_lookup(agent);
      for (const Int global_cell : support) {
        const Int storage_cell = chem.global_to_storage_cell(global_cell);
        if (storage_cell >= 0) {
          csr.cells.push_back(static_cast<int>(storage_cell));
        }
      }
    }
    csr.offsets[static_cast<size_t>(i) + 1] =
        static_cast<int>(csr.cells.size());
  }
  return csr;
}

template <typename SupportLookup>
bool try_gpu_metabolism(Simulation& sim, const MetabolismConfig& cfg, Real dt,
                        const SupportLookup& support_lookup) {
  if (!sim.gpu_active() || sim.config().carbon_bulk_chemostat_mode
      || sim.config().carbon2.enabled) {
    return false;
  }

  auto& agents = sim.agents();
  Int local_agent_count = 0;
  bool ghost_seen = false;
  for (const Agent& agent : agents) {
    if (agent.flags.is_ghost) {
      ghost_seen = true;
    } else {
      if (ghost_seen) return false;
      ++local_agent_count;
    }
  }
  if (local_agent_count <= 0) return false;
  auto& ag = sim.agents_gpu();
  auto& cg = sim.chem_gpu();
  cg.reset_agent_uptake();
  cg.reset_uptake_limit_totals();
  ag.sync_from_host(agents);
  const auto& chem = sim.chemical_field();
  Int i_carbon = chem.find(species::CARBON);
  if (cfg.carbon_maintenance_rate > 0.0
      && cfg.uptake_limit_mode == UptakeLimitMode::Voxel) {
    cg.prepare_maintenance(chem, i_carbon, sim.domain().cell_volume());
  }
  Int i_iron = chem.find(species::IRON);
  Int i_b12 = chem.find(species::B12);
  Int i_acetate = chem.find(species::ACETATE);
  Int i_eut = chem.find(species::ETHANOLAMINE);
  Int i_o2 = chem.find(species::OXYGEN);
  const auto& o2cfg = sim.config().chem_env.oxygen;
  const auto& fur_cfg = sim.config().cell_bio.fur;
  const auto& acetate_cfg = sim.config().chem_env.acetate;
  GpuMetabolismBuffers buffers;
  buffers.d_conc_carbon = i_carbon >= 0 ? cg.conc_device(i_carbon) : nullptr;
  buffers.d_conc_iron = i_iron >= 0 ? cg.conc_device(i_iron) : nullptr;
  buffers.d_conc_b12 = i_b12 >= 0 ? cg.conc_device(i_b12) : nullptr;
  buffers.d_conc_acetate =
      i_acetate >= 0 ? cg.conc_device(i_acetate) : nullptr;
  buffers.d_conc_eut = i_eut >= 0 ? cg.conc_device(i_eut) : nullptr;
  buffers.d_conc_oxygen =
      o2cfg.enabled && i_o2 >= 0 ? cg.conc_device(i_o2) : nullptr;
  buffers.d_reac_carbon = i_carbon >= 0 ? cg.reac_device(i_carbon) : nullptr;
  buffers.d_reac_iron = i_iron >= 0 ? cg.reac_device(i_iron) : nullptr;
  buffers.d_reac_b12 = i_b12 >= 0 ? cg.reac_device(i_b12) : nullptr;
  buffers.d_reac_acetate =
      i_acetate >= 0 ? cg.reac_device(i_acetate) : nullptr;
  buffers.iron_uptake_enabled = cfg.iron_uptake_enabled ? 1 : 0;
  buffers.b12_uptake_enabled =
      (cfg.b12_uptake_enabled && cfg.b12_growth_essential) ? 1 : 0;
  buffers.eut_enabled = cfg.eut_enabled ? 1 : 0;
  buffers.fur_enabled = fur_cfg.enabled ? 1 : 0;
  buffers.fur_Km = fur_cfg.Km;
  buffers.fur_upregulation_max = fur_cfg.upregulation_max;
  buffers.fur_receptor_max = fur_cfg.receptor_max;
  buffers.plasmid_cost_per_locus = cfg.plasmid_cost_per_locus;
  buffers.plasmid_cost_cap = cfg.plasmid_cost_cap;
  buffers.acetate_enabled = acetate_cfg.enabled ? 1 : 0;
  buffers.acetate_overflow_threshold = acetate_cfg.overflow_threshold;
  buffers.acetate_overflow_rate = acetate_cfg.overflow_rate;
  buffers.acetate_scavenge_rate = acetate_cfg.scavenge_rate;
  buffers.acetate_scavenge_Km = acetate_cfg.scavenge_Km;
  buffers.o2_enabled = o2cfg.enabled ? 1 : 0;
  buffers.o2_boost_max = o2cfg.boost_max;
  buffers.o2_Km = o2cfg.Km;
  buffers.metabolic_switch_enabled = o2cfg.metabolic_switch_enabled ? 1 : 0;
  buffers.respiration_driver_mode =
      o2cfg.respiration_driver_mode == RespirationDriver::Funded ? 1 : 0;
  buffers.o2_delivery_enabled =
      (o2cfg.enabled && o2cfg.delivery_uptake_enabled && i_o2 >= 0) ? 1 : 0;
  buffers.o2_q_consumption = o2cfg.q_consumption;
  buffers.o2_q_maintenance = o2cfg.q_maintenance;
  buffers.mu_crit = o2cfg.mu_crit;
  buffers.aerobic_mu_factor = o2cfg.aerobic_mu_factor;
  buffers.anaerobic_mu_factor = o2cfg.anaerobic_mu_factor;
  buffers.aerobic_carbon_cost_factor =
      o2cfg.aerobic_carbon_cost_factor;
  buffers.anaerobic_carbon_cost_factor =
      o2cfg.anaerobic_carbon_cost_factor;
  buffers.tau_metabolic_switch = o2cfg.tau_metabolic_switch;
  buffers.ferm_acid_yield = o2cfg.ferm_acid_yield;
  buffers.anaerobic_maintenance_factor =
      o2cfg.anaerobic_maintenance_factor;
  buffers.acid_inhibition_enabled =
      cfg.acid_inhibition_enabled ? 1 : 0;
  buffers.acid_inhibition_max = cfg.acid_inhibition_max;
  buffers.acid_inhibition_Ki = cfg.acid_inhibition_Ki;
  buffers.acetate_pKa = cfg.acetate_pKa;
  buffers.environment_pH =
      sim.config().fixes.bacteriocin.mucin_charge.ph;
  buffers.global_nx = sim.domain().nx();
  buffers.global_ny = sim.domain().ny();
  buffers.storage_nx = cg.storage_nx();
  buffers.owned_global_x_begin =
      cg.slab_mode() ? cg.owned_x_begin() : 0;
  buffers.owned_global_x_end =
      cg.slab_mode() ? cg.owned_x_end() : sim.domain().nx();
  buffers.owned_storage_x_begin = cg.owned_storage_x_begin();
  buffers.receptor_count = NUM_RECEPTORS;
  if (i_carbon >= 0) {
    const ChemicalSpec& carbon_spec = chem.spec(i_carbon);
    buffers.effective_diffusivity_carbon = uptake::effective_diffusivity(
        carbon_spec.diff_coeff, carbon_spec.retardation);
  }
  if (i_iron >= 0) {
    const ChemicalSpec& iron_spec = chem.spec(i_iron);
    buffers.effective_diffusivity_iron = uptake::effective_diffusivity(
        iron_spec.diff_coeff, iron_spec.retardation);
  }
  if (i_o2 >= 0) {
    const ChemicalSpec& oxygen_spec = chem.spec(i_o2);
    buffers.effective_diffusivity_oxygen = uptake::effective_diffusivity(
        oxygen_spec.diff_coeff, oxygen_spec.retardation);
  }
  buffers.d_uptake_limit_totals = cg.uptake_limit_totals_device();
  buffers.d_maintenance_available = cg.maintenance_available_device();

  if (cfg.uptake_limit_mode == UptakeLimitMode::Delivery) {
    const bool carbon_prior_host_prescribed =
        i_carbon >= 0 && chem.prescribed_sink_active(i_carbon);
    const bool o2_prior_host_prescribed =
        buffers.o2_delivery_enabled != 0 && i_o2 >= 0
        && chem.prescribed_sink_active(i_o2);
    buffers.d_prescribed_carbon =
        i_carbon >= 0 ? cg.prepare_prescribed_sink_device(i_carbon) : nullptr;
    buffers.d_prescribed_oxygen =
        (buffers.o2_delivery_enabled != 0 && i_o2 >= 0)
            ? cg.prepare_prescribed_sink_device(i_o2)
            : nullptr;
    const GpuDeliverySupportCsr support = build_delivery_support_csr(
        agents, chem, cfg.delivery_far_field_radius, support_lookup);
    GpuDeliveryPrepareOutput output;
    if (!ag.run_delivery_prepare(
            sim.domain(), cfg, buffers, support, chem.ncells(), dt,
            local_agent_count, output)) {
      return false;
    }
    if (buffers.d_prescribed_carbon != nullptr) {
      cg.download_prescribed_sink_device(i_carbon, output.prescribed_carbon);
    }
    if (buffers.d_prescribed_oxygen != nullptr) {
      cg.download_prescribed_sink_device(i_o2, output.prescribed_oxygen);
    }
    ag.sync_to_host(agents);
    ag.sync_delivery_to_host(agents);
    ag.sync_receptor_expression_to_host(agents);
    cg.accumulate_reactions_to_host(sim.chemical_field());
    auto& chem_mut = sim.chemical_field();
    if (i_carbon >= 0) {
      chem_mut.add_prescribed_sinks(i_carbon, output.prescribed_carbon);
      if (!carbon_prior_host_prescribed && sim.domain().nprocs() == 1) {
        cg.mark_prescribed_pre_diffusion_device_valid(i_carbon, true);
      }
      chem_mut.flux_accounting().add_uptake_demand(
          i_carbon, output.carbon_demand);
    }
    if (buffers.o2_delivery_enabled != 0 && i_o2 >= 0) {
      chem_mut.add_prescribed_sinks(i_o2, output.prescribed_oxygen);
      if (!o2_prior_host_prescribed && sim.domain().nprocs() == 1) {
        cg.mark_prescribed_pre_diffusion_device_valid(i_o2, true);
      }
      chem_mut.flux_accounting().add_uptake_demand(i_o2, output.oxygen_demand);
    }
    if (i_iron >= 0 && output.iron_uptake > 0.0) {
      chem_mut.flux_accounting().add_agent_uptake(i_iron, output.iron_uptake);
    }
    return true;
  }

  if (!ag.run_metabolism(
          sim.domain(), cfg, buffers, cg.agent_uptake_device(), dt,
          local_agent_count)) {
    return false;
  }
  ag.sync_to_host(agents);
  ag.sync_receptor_expression_to_host(agents);
  cg.accumulate_reactions_to_host(sim.chemical_field());
  cg.download_agent_uptake(sim.chemical_field());
  cg.download_uptake_limit_totals(sim.chemical_field());
  return true;
}

}  // namespace

namespace {

using BulkGroupKey = std::tuple<Real, Real, Real>;  // (km_carbon, g_factor, u2)

struct MonodEval {
  Real val = 0.0;
  Real deriv = 0.0;
};

MonodEval eval_monod(Real c, Real km) {
  if (km > 0.0) {
    const Real denom = km + c;
    return {c / denom, km / (denom * denom)};
  }
  return {c > 0.0 ? 1.0 : 0.0, 0.0};
}

// Safeguarded 1D Newton-bisection on [0, c_hi] for non-decreasing f(c) with f(0) <= 0.
template <typename EvalFn>
Real solve_monotone_1d_root(Real c_init, Real c_hi, Real f_tol, EvalFn&& eval) {
  if (c_hi <= 0.0) return 0.0;
  if (eval(c_hi).first <= 0.0) return c_hi;

  Real lo = 0.0;
  Real hi = c_hi;
  Real c = std::clamp(c_init, lo, hi);
  if (c <= lo || c >= hi) {
    c = 0.5 * (lo + hi);
  }
  for (int iter = 0; iter < 64; ++iter) {
    const auto [f, df] = eval(c);
    if (std::abs(f) <= f_tol) return c;
    if (f < 0.0) {
      lo = c;
    } else {
      hi = c;
    }
    if (hi - lo <= 1.0e-14 * std::max(1.0, hi)) {
      return 0.5 * (lo + hi);
    }
    Real next = (df > 0.0) ? (c - f / df) : (0.5 * (lo + hi));
    if (!std::isfinite(next) || next <= lo || next >= hi) {
      next = 0.5 * (lo + hi);
    }
    c = next;
  }
  return 0.5 * (lo + hi);
}

struct BulkCarbonGroup {
  Real km_carbon = 0.0;
  Real g_factor = 0.0;
  Real yield_biomass_per_vol = 0.0;  // sum_i (y_i * m_i) / V  [mol / m^3]
};

struct BulkTwoCarbonGroup {
  Real km_carbon = 0.0;
  Real g_factor = 0.0;
  Real u2 = 0.0;
  Real yield_biomass_per_vol = 0.0;  // sum_i (y_i * m_i) / V  [mol / m^3]
};

struct BulkSubstepParams {
  Real dilution_rate = 0.0;
  Real sub_dt = 0.0;
  Real maintenance_rate = 0.0;
  Real vbf_vmax = 0.0;
  Real vbf_km = 0.0;
  Real km_c2 = 0.0;
};

struct BulkCarbonSubstepResult {
  Real concentration = 0.0;
  Real vbf_sink_rate = 0.0;
};

struct BulkTwoCarbonSubstepResult {
  Real c1 = 0.0;
  Real c2 = 0.0;
  Real vbf_sink_rate = 0.0;
};

Real vbf_bulk_carbon_sink_rate(Real c, Real vmax, Real km) {
  if (vmax <= 0.0 || c <= 0.0) return 0.0;
  if (km <= 0.0) return vmax;
  return vmax * c / (km + c);
}

void add_vbf_sink_term(Real c, const BulkSubstepParams& p,
                       Real& f, Real& df) {
  if (p.vbf_vmax <= 0.0) return;
  const MonodEval m = eval_monod(c, p.vbf_km);
  f += p.sub_dt * p.vbf_vmax * m.val;
  df += p.sub_dt * p.vbf_vmax * m.deriv;
}

std::pair<Real, Real> eval_bulk_single_carbon(
    Real c, Real r_prime, const BulkSubstepParams& p,
    const std::vector<BulkCarbonGroup>& groups) {
  const Real linear_coeff = 1.0 + p.dilution_rate * p.sub_dt;
  Real f = linear_coeff * c - r_prime;
  Real df = linear_coeff;
  add_vbf_sink_term(c, p, f, df);
  for (const auto& grp : groups) {
    const MonodEval m = eval_monod(c, grp.km_carbon);
    const Real mu = grp.g_factor * m.val - p.maintenance_rate;
    if (mu > 0.0) {
      f += p.sub_dt * grp.yield_biomass_per_vol * mu;
      df += p.sub_dt * grp.yield_biomass_per_vol * grp.g_factor * m.deriv;
    }
  }
  return {f, df};
}

BulkCarbonSubstepResult solve_bulk_carbon_substep(
    Real c_prev, Real r_prime, const BulkSubstepParams& p,
    const std::vector<BulkCarbonGroup>& groups) {
  if (r_prime <= 0.0) return {};
  const Real linear_coeff = 1.0 + p.dilution_rate * p.sub_dt;
  const Real c_hi = r_prime / linear_coeff;
  if (groups.empty() && p.vbf_vmax <= 0.0) {
    return {c_hi, 0.0};
  }
  if (p.vbf_vmax > 0.0 && p.vbf_km <= 0.0
      && p.sub_dt * p.vbf_vmax >= r_prime) {
    return {0.0, r_prime / p.sub_dt};
  }
  const Real f_tol = 1.0e-14 * std::max(1.0, r_prime);
  const Real c = solve_monotone_1d_root(
      c_prev, c_hi, f_tol,
      [r_prime, &p, &groups](Real cand) {
        return eval_bulk_single_carbon(cand, r_prime, p, groups);
      });
  return {c, vbf_bulk_carbon_sink_rate(c, p.vbf_vmax, p.vbf_km)};
}

Real bulk_owned_mean_concentration(
    const ChemicalField& chem, const Domain& domain, Int species_index) {
  if (chem.global_ncells() <= 0) return 0.0;

  Real local_sum = 0.0;
  if (chem.slab_mode()) {
    for (Int iz = 0; iz < chem.global_nz(); ++iz) {
      for (Int iy = 0; iy < chem.global_ny(); ++iy) {
        for (Int ix = chem.owned_storage_x_begin();
             ix < chem.owned_storage_x_end(); ++ix) {
          const Int cell = (iz * chem.global_ny() + iy) * chem.storage_nx() + ix;
          local_sum += chem.conc(species_index, cell);
        }
      }
    }
#ifdef GUTIBM_MPI
    int mpi_initialized = 0;
    int mpi_finalized = 0;
    MPI_Initialized(&mpi_initialized);
    MPI_Finalized(&mpi_finalized);
    if (mpi_initialized && !mpi_finalized && domain.nprocs() > 1) {
      MPI_Allreduce(MPI_IN_PLACE, &local_sum, 1, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#else
    (void)domain;
#endif
  } else {
    for (Int cell = 0; cell < chem.ncells(); ++cell) {
      local_sum += chem.conc(species_index, cell);
    }
  }
  return std::max(
      0.0, local_sum / static_cast<Real>(chem.global_ncells()));
}

struct CarbonSplit {
  Real f_c1 = 0.0;
  Real f_c2 = 0.0;
  Real f_tot = 0.0;
  Real alpha1 = 0.0;
  Real alpha2 = 0.0;
};

CarbonSplit compute_carbon_split(Real s_c1, Real km_c1,
                                 bool c2_enabled, Real u2,
                                 Real s_c2, Real km_c2) {
  CarbonSplit out;
  if (s_c1 > 0.0) {
    out.f_c1 = eval_monod(s_c1, km_c1).val;
  }
  if (c2_enabled && u2 > 0.0 && s_c2 > 0.0) {
    out.f_c2 = u2 * eval_monod(s_c2, km_c2).val;
  }
  const Real sum = out.f_c1 + out.f_c2;
  out.f_tot = std::min(1.0, sum);
  if (sum > 0.0) {
    out.alpha1 = out.f_c1 / sum;
    out.alpha2 = out.f_c2 / sum;
  }
  return out;
}

struct TwoCarbonPoint {
  Real c1 = 0.0;
  Real c2 = 0.0;
};

struct TwoCarbonBounds {
  Real c1_hi = 0.0;
  Real c2_hi = 0.0;
  Real r1_prime = 0.0;
  Real r2_prime = 0.0;
};

struct TwoCarbonSystemEval {
  Real f1 = 0.0;
  Real f2 = 0.0;
  Real j11 = 0.0;
  Real j12 = 0.0;
  Real j21 = 0.0;
  Real j22 = 0.0;
};

void accumulate_two_carbon_group(
    TwoCarbonPoint pt, const BulkSubstepParams& p,
    const BulkTwoCarbonGroup& grp, TwoCarbonSystemEval& out) {
  const MonodEval m1 = eval_monod(pt.c1, grp.km_carbon);
  MonodEval m2;
  if (grp.u2 > 0.0) {
    const MonodEval raw2 = eval_monod(pt.c2, p.km_c2);
    m2 = {grp.u2 * raw2.val, grp.u2 * raw2.deriv};
  }
  const Real sum = m1.val + m2.val;
  if (sum <= 0.0) return;
  const Real f_tot = std::min(1.0, sum);
  const Real mu = grp.g_factor * f_tot - p.maintenance_rate;
  if (mu <= 0.0) return;

  const Real inv_sum = 1.0 / sum;
  const Real inv_sum2 = inv_sum * inv_sum;
  const Real coeff = p.sub_dt * grp.yield_biomass_per_vol;
  out.f1 += coeff * (m1.val * inv_sum) * mu;
  out.f2 += coeff * (m2.val * inv_sum) * mu;

  if (sum < 1.0) {
    out.j11 += coeff * m1.deriv * (grp.g_factor - p.maintenance_rate * m2.val * inv_sum2);
    out.j12 += coeff * m2.deriv * (p.maintenance_rate * m1.val * inv_sum2);
    out.j21 += coeff * m1.deriv * (p.maintenance_rate * m2.val * inv_sum2);
    out.j22 += coeff * m2.deriv * (grp.g_factor - p.maintenance_rate * m1.val * inv_sum2);
  } else {
    out.j11 += coeff * m1.deriv * (m2.val * inv_sum2) * mu;
    out.j12 -= coeff * m2.deriv * (m1.val * inv_sum2) * mu;
    out.j21 -= coeff * m1.deriv * (m2.val * inv_sum2) * mu;
    out.j22 += coeff * m2.deriv * (m1.val * inv_sum2) * mu;
  }
}

TwoCarbonSystemEval eval_two_carbon_system(
    TwoCarbonPoint pt, const TwoCarbonBounds& bounds,
    const BulkSubstepParams& p,
    const std::vector<BulkTwoCarbonGroup>& groups) {
  const Real linear_coeff = 1.0 + p.dilution_rate * p.sub_dt;
  TwoCarbonSystemEval out;
  out.f1 = linear_coeff * pt.c1 - bounds.r1_prime;
  out.f2 = linear_coeff * pt.c2 - bounds.r2_prime;
  out.j11 = linear_coeff;
  out.j22 = linear_coeff;
  add_vbf_sink_term(pt.c1, p, out.f1, out.j11);
  for (const auto& grp : groups) {
    accumulate_two_carbon_group(pt, p, grp, out);
  }
  return out;
}

Real solve_c1_given_c2(Real c1_init, Real c2, const TwoCarbonBounds& bounds,
                       const BulkSubstepParams& p,
                       const std::vector<BulkTwoCarbonGroup>& groups) {
  const Real f_tol = 1.0e-14 * std::max(1.0, bounds.r1_prime);
  return solve_monotone_1d_root(
      c1_init, bounds.c1_hi, f_tol,
      [c2, &bounds, &p, &groups](Real cand) -> std::pair<Real, Real> {
        const auto sys = eval_two_carbon_system({cand, c2}, bounds, p, groups);
        return {sys.f1, sys.j11};
      });
}

Real solve_c2_given_c1(Real c1, Real c2_init, const TwoCarbonBounds& bounds,
                       const BulkSubstepParams& p,
                       const std::vector<BulkTwoCarbonGroup>& groups) {
  const Real f_tol = 1.0e-14 * std::max(1.0, bounds.r2_prime);
  return solve_monotone_1d_root(
      c2_init, bounds.c2_hi, f_tol,
      [c1, &bounds, &p, &groups](Real cand) -> std::pair<Real, Real> {
        const auto sys = eval_two_carbon_system({c1, cand}, bounds, p, groups);
        return {sys.f2, sys.j22};
      });
}

bool line_search_two_carbon_step(
    TwoCarbonPoint& pt, TwoCarbonPoint delta, Real norm0,
    const TwoCarbonBounds& bounds, const BulkSubstepParams& p,
    const std::vector<BulkTwoCarbonGroup>& groups) {
  Real step = 1.0;
  for (int ls = 0; ls < 12; ++ls) {
    const TwoCarbonPoint trial{
        std::clamp(pt.c1 + step * delta.c1, 0.0, bounds.c1_hi),
        std::clamp(pt.c2 + step * delta.c2, 0.0, bounds.c2_hi)};
    if (const auto sys = eval_two_carbon_system(trial, bounds, p, groups);
        std::abs(sys.f1) + std::abs(sys.f2) < norm0) {
      pt = trial;
      return true;
    }
    step *= 0.5;
  }
  return false;
}

bool try_damped_2d_newton(
    TwoCarbonPoint& pt, const TwoCarbonBounds& bounds,
    const BulkSubstepParams& p,
    const std::vector<BulkTwoCarbonGroup>& groups) {
  const Real tol1 = 1.0e-14 * std::max(1.0, bounds.r1_prime);
  const Real tol2 = 1.0e-14 * std::max(1.0, bounds.r2_prime);
  for (int iter = 0; iter < 24; ++iter) {
    const auto sys = eval_two_carbon_system(pt, bounds, p, groups);
    if (std::abs(sys.f1) <= tol1 && std::abs(sys.f2) <= tol2) {
      return true;
    }
    const Real det = sys.j11 * sys.j22 - sys.j12 * sys.j21;
    if (!std::isfinite(det) || std::abs(det) <= 1.0e-30) {
      return false;
    }
    const TwoCarbonPoint delta{
        -(sys.j22 * sys.f1 - sys.j12 * sys.f2) / det,
        -(-sys.j21 * sys.f1 + sys.j11 * sys.f2) / det};
    if (!std::isfinite(delta.c1) || !std::isfinite(delta.c2)) {
      return false;
    }
    const Real norm0 = std::abs(sys.f1) + std::abs(sys.f2);
    if (!line_search_two_carbon_step(pt, delta, norm0, bounds, p, groups)) {
      return false;
    }
  }
  return false;
}

TwoCarbonPoint solve_nested_two_carbon(
    TwoCarbonPoint init_pt, const TwoCarbonBounds& bounds,
    const BulkSubstepParams& p,
    const std::vector<BulkTwoCarbonGroup>& groups) {
  Real c2_star = init_pt.c2;
  if (const Real c2_at_hi = solve_c2_given_c1(
          bounds.c1_hi, c2_star, bounds, p, groups);
      eval_two_carbon_system({bounds.c1_hi, c2_at_hi}, bounds, p, groups).f1
          <= 0.0) {
    return {bounds.c1_hi, c2_at_hi};
  }
  const Real tol1 = 1.0e-14 * std::max(1.0, bounds.r1_prime);
  const Real c1_sol = solve_monotone_1d_root(
      init_pt.c1, bounds.c1_hi, tol1,
      [&c2_star, &bounds, &p, &groups](Real cand_c1) -> std::pair<Real, Real> {
        c2_star = solve_c2_given_c1(cand_c1, c2_star, bounds, p, groups);
        const auto sys = eval_two_carbon_system(
            {cand_c1, c2_star}, bounds, p, groups);
        return {sys.f1, sys.j11};
      });
  c2_star = solve_c2_given_c1(c1_sol, c2_star, bounds, p, groups);
  return {c1_sol, c2_star};
}

BulkTwoCarbonSubstepResult solve_bulk_two_carbon_substep(
    TwoCarbonPoint prev_pt, Real r1_prime, Real r2_prime,
    const BulkSubstepParams& p,
    const std::vector<BulkTwoCarbonGroup>& groups) {
  const Real linear_coeff = 1.0 + p.dilution_rate * p.sub_dt;
  const TwoCarbonBounds bounds{
      .c1_hi = (r1_prime > 0.0) ? (r1_prime / linear_coeff) : 0.0,
      .c2_hi = (r2_prime > 0.0) ? (r2_prime / linear_coeff) : 0.0,
      .r1_prime = r1_prime,
      .r2_prime = r2_prime,
  };
  if (groups.empty() && p.vbf_vmax <= 0.0) {
    return {bounds.c1_hi, bounds.c2_hi, 0.0};
  }
  if (p.vbf_vmax > 0.0 && p.vbf_km <= 0.0
      && p.sub_dt * p.vbf_vmax >= r1_prime) {
    const Real c2 = solve_c2_given_c1(0.0, prev_pt.c2, bounds, p, groups);
    return {0.0, c2, r1_prime / p.sub_dt};
  }
  if (bounds.c1_hi <= 0.0) {
    return {0.0, solve_c2_given_c1(0.0, prev_pt.c2, bounds, p, groups), 0.0};
  }
  if (bounds.c2_hi <= 0.0) {
    const Real c1 = solve_c1_given_c2(prev_pt.c1, 0.0, bounds, p, groups);
    return {c1, 0.0, vbf_bulk_carbon_sink_rate(c1, p.vbf_vmax, p.vbf_km)};
  }

  TwoCarbonPoint pt{
      std::clamp(prev_pt.c1, 0.0, bounds.c1_hi),
      std::clamp(prev_pt.c2, 0.0, bounds.c2_hi)};
  if (!try_damped_2d_newton(pt, bounds, p, groups)) {
    pt = solve_nested_two_carbon(pt, bounds, p, groups);
  }
  return {pt.c1, pt.c2, vbf_bulk_carbon_sink_rate(pt.c1, p.vbf_vmax, p.vbf_km)};
}

void reset_agent_pending_delivery(Agent& agent) {
  agent.pending_growth_carbon = 0.0;
  agent.pending_maintenance_carbon = 0.0;
  agent.pending_carbon_ceiling = 0.0;
  agent.pending_carbon_funding = 0.0;
  agent.pending_growth_carbon2 = 0.0;
  agent.pending_carbon2_ceiling = 0.0;
  agent.pending_carbon2_funding = 0.0;
  agent.pending_biomass = 0.0;
  agent.pending_oxygen_growth = 0.0;
  agent.pending_oxygen_maintenance = 0.0;
  agent.pending_oxygen_ceiling = 0.0;
  agent.pending_oxygen_funding = 0.0;
}

struct BulkReducedScalars {
  Real global_maint_rate_mol_s = 0.0;
  Real global_live_count = 0.0;
};

std::map<BulkGroupKey, Real> reduce_bulk_groups_and_scalars(
    const Domain& domain,
    const std::map<BulkGroupKey, Real>& local_groups,
    Real local_maint_rate_mol_s,
    Int local_live_count,
    BulkReducedScalars& scalars_out) {
  scalars_out.global_maint_rate_mol_s = local_maint_rate_mol_s;
  scalars_out.global_live_count = static_cast<Real>(local_live_count);
#ifdef GUTIBM_MPI
  int mpi_initialized = 0;
  int mpi_finalized = 0;
  MPI_Initialized(&mpi_initialized);
  MPI_Finalized(&mpi_finalized);
  if (mpi_initialized != 0 && mpi_finalized == 0 && domain.nprocs() > 1) {
    std::array<Real, 2> scalar_totals{
        local_maint_rate_mol_s, scalars_out.global_live_count};
    MPI_Allreduce(MPI_IN_PLACE, scalar_totals.data(), 2, MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
    scalars_out.global_maint_rate_mol_s = scalar_totals[0];
    scalars_out.global_live_count = scalar_totals[1];

    std::vector<Real> send_buf;
    send_buf.reserve(local_groups.size() * 4);
    for (const auto& [key, ym] : local_groups) {
      send_buf.push_back(std::get<0>(key));
      send_buf.push_back(std::get<1>(key));
      send_buf.push_back(std::get<2>(key));
      send_buf.push_back(ym);
    }
    const auto local_doubles = static_cast<int>(send_buf.size());
    const auto nprocs = static_cast<size_t>(domain.nprocs());
    std::vector recv_counts(nprocs, 0);
    MPI_Allgather(&local_doubles, 1, MPI_INT, recv_counts.data(), 1, MPI_INT,
                  MPI_COMM_WORLD);
    std::vector displs(nprocs, 0);
    int total_doubles = 0;
    for (size_t r = 0; r < nprocs; ++r) {
      displs[r] = total_doubles;
      total_doubles += recv_counts[r];
    }
    std::vector recv_buf(static_cast<size_t>(total_doubles), 0.0);
    if (total_doubles > 0) {
      MPI_Allgatherv(send_buf.data(), local_doubles, MPI_DOUBLE,
                     recv_buf.data(), recv_counts.data(), displs.data(),
                     MPI_DOUBLE, MPI_COMM_WORLD);
    }
    std::map<BulkGroupKey, Real> global_groups;
    for (int i = 0; i + 3 < total_doubles; i += 4) {
      const auto base = static_cast<size_t>(i);
      global_groups[{recv_buf[base], recv_buf[base + 1], recv_buf[base + 2]}]
          += recv_buf[base + 3];
    }
    return global_groups;
  }
#else
  (void)domain;
#endif
  return local_groups;
}

Real compute_dynamic_mucin_liberation_rate(
    const Simulation& sim, Int i_mucin, Real dt, Real total_volume) {
  const auto& chem = sim.chemical_field();
  const auto& domain = sim.domain();
  const auto& vbf_cfg = sim.vbf().config();
  const auto& mucin_cfg = sim.config().chem_env.mucin;
  Real local_liberation_mol_s = 0.0;
  const Real cell_vol = domain.cell_volume();
  const Int x_begin = chem.slab_mode() ? chem.owned_storage_x_begin() : 0;
  const Int x_end = chem.slab_mode() ? chem.owned_storage_x_end() : domain.nx();
  const Int storage_nx = chem.slab_mode() ? chem.storage_nx() : domain.nx();
  for (Int iz = 0; iz < domain.nz(); ++iz) {
    const Real z_rel = (iz + 0.5) * domain.dx_z();
    const Real z_weight = vbf_cfg.mucin_z_gradient_enabled
        ? std::exp(-z_rel / vbf_cfg.mucin_z_gradient_lambda) : 1.0;
    for (Int iy = 0; iy < domain.ny(); ++iy) {
      for (Int ix = x_begin; ix < x_end; ++ix) {
        const Int cell = (iz * domain.ny() + iy) * storage_nx + ix;
        const Real lib = vbf::implicit_mucin_liberation(
            chem.conc(i_mucin, cell), mucin_cfg.k_liberation,
            vbf_cfg.density, z_weight, mucin_cfg.Km_degradation, dt);
        local_liberation_mol_s += lib * cell_vol;
      }
    }
  }
#ifdef GUTIBM_MPI
  int mpi_initialized = 0;
  int mpi_finalized = 0;
  MPI_Initialized(&mpi_initialized);
  MPI_Finalized(&mpi_finalized);
  if (mpi_initialized != 0 && mpi_finalized == 0 && chem.slab_mode()
      && domain.nprocs() > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &local_liberation_mol_s, 1, MPI_DOUBLE,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  return local_liberation_mol_s / total_volume;
}

Real compute_bulk_vbf_source_rate(const Simulation& sim, Real dt,
                                  Real total_volume) {
  const auto& chem = sim.chemical_field();
  const auto& domain = sim.domain();
  const auto& vbf_cfg = sim.vbf().config();
  const auto& mucin_cfg = sim.config().chem_env.mucin;
  if (const Int i_mucin = chem.find(species::MUCIN);
      vbf_cfg.use_dynamic_mucin && mucin_cfg.enabled && i_mucin >= 0) {
    return compute_dynamic_mucin_liberation_rate(sim, i_mucin, dt, total_volume);
  }
  if (vbf_cfg.mucin_liberation > 0.0 && domain.nz() > 0) {
    Real sum_rate = 0.0;
    for (Int iz = 0; iz < domain.nz(); ++iz) {
      const Real z_rel = (iz + 0.5) * domain.dx_z();
      sum_rate += sim.vbf().mucin_rate(z_rel);
    }
    return sum_rate / static_cast<Real>(domain.nz());
  }
  return 0.0;
}

struct BulkSubstepSchedule {
  Int n_sub = 1;
  Real vbf_source_rate = 0.0;
  BulkSubstepParams params;
};

BulkSubstepSchedule make_bulk_substep_schedule(
    const Simulation& sim, const MetabolismConfig& cfg,
    Real dt, Real total_volume, Real global_live_count, Real km_c2) {
  const auto& vbf_cfg = sim.vbf().config();
  const Real vbf_source_rate = compute_bulk_vbf_source_rate(sim, dt, total_volume);
  const Real vbf_vmax = std::max(
      0.0, vbf_cfg.carbon_sink_vmax
               + vbf_cfg.agent_carbon_coupling
                     * (global_live_count / total_volume));
  const Real dilution_rate = std::max(0.0, sim.config().culture_dilution_rate);
  const Real target_sub = std::max(dt / 1.0, dilution_rate * dt / 0.05);
  const Int n_sub = std::clamp(
      static_cast<Int>(std::ceil(target_sub)), Int{1}, Int{600});
  const Real sub_dt = dt / static_cast<Real>(n_sub);
  return BulkSubstepSchedule{
      .n_sub = n_sub,
      .vbf_source_rate = vbf_source_rate,
      .params = BulkSubstepParams{
          .dilution_rate = dilution_rate,
          .sub_dt = sub_dt,
          .maintenance_rate = cfg.maintenance_rate,
          .vbf_vmax = vbf_vmax,
          .vbf_km = vbf_cfg.carbon_sink_km,
          .km_c2 = km_c2,
      },
  };
}

Real deduct_bulk_maintenance(Real r_k, Real maint_req_conc,
                             Real& maint_paid_frac_sum) {
  if (maint_req_conc <= 0.0) return std::max(0.0, r_k);
  if (maint_req_conc >= r_k) {
    maint_paid_frac_sum += r_k / maint_req_conc;
    return 0.0;
  }
  maint_paid_frac_sum += 1.0;
  return std::max(0.0, r_k - maint_req_conc);
}

void record_bulk_boundary_and_vbf_flux(
    ChemicalField& chem, const Domain& domain, Int i_carbon,
    Real boundary_conc, Real vbf_source_conc, Real vbf_sink_conc,
    Real total_volume) {
  const Real boundary_volume = chem.slab_mode()
      ? static_cast<Real>(chem.owned_ncells()) * domain.cell_volume()
      : total_volume;
  chem.flux_accounting().add_boundary(i_carbon, boundary_volume * boundary_conc);
  if (vbf_source_conc != 0.0 || vbf_sink_conc != 0.0) {
    chem.flux_accounting().add_interval(
        i_carbon, 0.0, total_volume * vbf_source_conc,
        total_volume * vbf_sink_conc, 0.0);
  }
}

struct MonodStats {
  Real integral = 0.0;
  Real min_val = 1.0;
  Real max_val = 0.0;
};

const MonodStats& get_or_compute_monod_stats(
    Real km_c, const std::vector<Real>& c_traj, Real sub_dt,
    std::map<Real, MonodStats>& cache) {
  if (const auto it = cache.find(km_c); it != cache.end()) {
    return it->second;
  }
  MonodStats stats;
  for (const Real c_k : c_traj) {
    const Real m = eval_monod(c_k, km_c).val;
    stats.integral += m * sub_dt;
    stats.min_val = std::min(stats.min_val, m);
    stats.max_val = std::max(stats.max_val, m);
  }
  return cache.try_emplace(km_c, stats).first->second;
}

Real integrate_positive_monod_mu(
    Real km_c, Real g, Real maintenance_rate,
    const std::vector<Real>& c_traj, Real sub_dt,
    const MonodStats& mstats, Real mu_int) {
  if (maintenance_rate <= 0.0 || g * mstats.min_val >= maintenance_rate) {
    return std::max(0.0, mu_int);
  }
  if (g * mstats.max_val <= maintenance_rate) {
    return 0.0;
  }
  Real mu_pos_int = 0.0;
  for (const Real c_k : c_traj) {
    const Real mu_k = g * eval_monod(c_k, km_c).val - maintenance_rate;
    if (mu_k > 0.0) {
      mu_pos_int += mu_k * sub_dt;
    }
  }
  return mu_pos_int;
}

struct TwoSubIntegrals {
  Real mu_int = 0.0;
  Real mu_pos_int = 0.0;
  Real alpha1_mu_pos_int = 0.0;
  Real alpha2_mu_pos_int = 0.0;
};

const TwoSubIntegrals& get_or_compute_two_sub_integrals(
    const BulkGroupKey& key, Real km_c2, Real maintenance_rate,
    const std::vector<TwoCarbonPoint>& traj, Real sub_dt,
    std::map<BulkGroupKey, TwoSubIntegrals>& cache) {
  if (const auto it = cache.find(key); it != cache.end()) {
    return it->second;
  }
  const auto& [km_c1, g, u2] = key;
  TwoSubIntegrals out;
  for (const auto& pt : traj) {
    const CarbonSplit sp = compute_carbon_split(
        pt.c1, km_c1, true, u2, pt.c2, km_c2);
    const Real mu_k = g * sp.f_tot - maintenance_rate;
    out.mu_int += mu_k * sub_dt;
    if (mu_k > 0.0) {
      const Real pos = mu_k * sub_dt;
      out.mu_pos_int += pos;
      out.alpha1_mu_pos_int += sp.alpha1 * pos;
      out.alpha2_mu_pos_int += sp.alpha2 * pos;
    }
  }
  return cache.try_emplace(key, out).first->second;
}

}  // namespace

struct FixMetabolism::BulkPreparedAgents {
  std::vector<Real> g_factors;
  std::vector<Real> carbon_yields;
  std::vector<Real> maint_rates;
  std::vector<uint8_t> is_live_owned;
  std::map<BulkGroupKey, Real> local_groups;
  Real local_maint_rate_mol_s = 0.0;
  Int local_live_count = 0;
};

void FixMetabolism::prepare_bulk_agents(
    Real dt, Real c1_bulk, Real c2_bulk, bool two_substrate,
    BulkPreparedAgents& out) {
  auto& agents = sim_.agents();
  const auto n_agents = static_cast<size_t>(agents.size());
  out.g_factors.assign(n_agents, 0.0);
  out.carbon_yields.assign(n_agents, 0.0);
  out.maint_rates.assign(n_agents, 0.0);
  out.is_live_owned.assign(n_agents, 0);
  out.local_groups.clear();
  out.local_maint_rate_mol_s = 0.0;
  out.local_live_count = 0;

  const Real km_c2 = sim_.config().carbon2.Km;
  const auto& oxygen_cfg = sim_.config().chem_env.oxygen;
  for (size_t idx = 0; idx < n_agents; ++idx) {
    Agent& agent = agents[static_cast<Int>(idx)];
    if (agent.state == PhenoState::DEAD) continue;
    if (agent.grid_cell < 0) {
      agent.mu_realized = 0.0;
      continue;
    }

    Real g = 0.0;
    if (two_substrate) {
      const CarbonSplit init_split = compute_carbon_split(
          c1_bulk, agent.km.km_carbon, true, agent.can_utilize_carbon2,
          c2_bulk, km_c2);
      g = compute_non_carbon_growth_factor(agent, dt, c1_bulk, init_split.f_tot);
    } else {
      g = compute_non_carbon_growth_factor(agent, dt, c1_bulk);
    }
    out.g_factors[idx] = g;

    if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery
        && !agent.flags.is_ghost
        && agent.pending_growth_chemistry_biomass > 0.0) {
      apply_growth_chemistry(agent, agent.pending_growth_chemistry_biomass, dt);
      agent.pending_growth_chemistry_biomass = 0.0;
    }
    reset_agent_pending_delivery(agent);

    if (agent.flags.is_ghost) continue;

    out.is_live_owned[idx] = 1;
    ++out.local_live_count;
    const Real y_c = realized_carbon_cost(agent);
    out.carbon_yields[idx] = y_c;
    if (const Real ym = y_c * agent.biomass; g > 0.0 && ym > 0.0) {
      const Real u2_key = two_substrate ? agent.can_utilize_carbon2 : 0.0;
      out.local_groups[{agent.km.km_carbon, g, u2_key}] += ym;
    }
    if (cfg_.carbon_maintenance_rate > 0.0) {
      const Real maintenance_factor = oxygen_cfg.metabolic_switch_enabled
          ? metabolic_mode::interpolate(
                1.0, oxygen_cfg.anaerobic_maintenance_factor,
                agent.realized_fermentation_fraction)
          : 1.0;
      const Real rate = cfg_.carbon_maintenance_rate
          * maintenance_factor * agent.biomass;
      out.maint_rates[idx] = rate;
      out.local_maint_rate_mol_s += rate;
    }
  }
}

void FixMetabolism::apply_bulk_agent_growth_step(
    Agent& agent, Real dt, Real d_biomass, Real d_biomass_pos,
    Real maint_rate, Real maint_funded_frac) {
  auto& chem = sim_.chemical_field();
  const Int i_carbon = chem.find(species::CARBON);
  agent.biomass = std::max(agent.biomass + d_biomass, 1.0e-20);
  const Real vol = agent.biomass / CELL_DENSITY_DEFAULT;
  agent.radius = std::cbrt(3.0 * vol / (4.0 * PI));
  agent.mass = agent.biomass;
  agent.timers.age += dt;

  if (maint_rate > 0.0 && i_carbon >= 0) {
    const Real maint_req = maint_rate * dt;
    const Real maint_paid = maint_req * maint_funded_frac;
    chem.flux_accounting().add_maintenance(i_carbon, maint_paid);
    if (maint_req > maint_paid + 1.0e-30) {
      chem.flux_accounting().add_maintenance_shortfall(
          i_carbon, maint_req - maint_paid);
      chem.flux_accounting().add_maintenance_limited_agents(i_carbon, 1.0);
    }
  }
  if (d_biomass_pos > 0.0) {
    apply_growth_chemistry(agent, d_biomass_pos, dt);
  }
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery
      && sim_.config().chem_env.oxygen.delivery_uptake_enabled) {
    prepare_delivery_oxygen(agent, dt);
  }
}

void FixMetabolism::compute_bulk_chemostat(Real dt) {
  auto& chem = sim_.chemical_field();
  if (sim_.config().carbon2.enabled && chem.find(species::CARBON2) >= 0) {
    compute_bulk_chemostat_two_substrate(dt);
    return;
  }
  const auto& domain = sim_.domain();
  const Int i_carbon = chem.find(species::CARBON);
  const Real total_volume =
      domain.cell_volume() * static_cast<Real>(domain.ncells());
  if (i_carbon < 0 || dt <= 0.0 || total_volume <= 0.0) {
    return;
  }

  Real c_bulk = bulk_owned_mean_concentration(chem, domain, i_carbon);
  BulkPreparedAgents prepared;
  prepare_bulk_agents(dt, c_bulk, 0.0, false, prepared);

  BulkReducedScalars scalars;
  const auto global_groups = reduce_bulk_groups_and_scalars(
      domain, prepared.local_groups, prepared.local_maint_rate_mol_s,
      prepared.local_live_count, scalars);
  std::vector<BulkCarbonGroup> groups;
  groups.reserve(global_groups.size());
  for (const auto& [key, ym] : global_groups) {
    groups.emplace_back(
        std::get<0>(key), std::get<1>(key), ym / total_volume);
  }

  const BulkSubstepSchedule sched = make_bulk_substep_schedule(
      sim_, cfg_, dt, total_volume, scalars.global_live_count, 0.0);
  const Int n_sub = sched.n_sub;
  const Real sub_dt = sched.params.sub_dt;
  const Real dilution_rate = sched.params.dilution_rate;
  const Real vbf_source_rate = sched.vbf_source_rate;
  const Real c_feed = std::max(0.0, chem.spec(i_carbon).boundary_conc);
  const BulkSubstepParams& step_params = sched.params;

  std::vector c_traj(static_cast<size_t>(n_sub), 0.0);
  const Real maint_vol_rate = scalars.global_maint_rate_mol_s / total_volume;
  Real chemostat_boundary_conc = 0.0;
  Real vbf_source_conc = 0.0;
  Real vbf_sink_conc = 0.0;
  Real maint_paid_frac_sum = 0.0;

  for (Int k = 0; k < n_sub; ++k) {
    const Real r_k = c_bulk + sub_dt * (dilution_rate * c_feed + vbf_source_rate);
    const Real r_prime = deduct_bulk_maintenance(
        r_k, maint_vol_rate * sub_dt, maint_paid_frac_sum);
    const BulkCarbonSubstepResult substep = solve_bulk_carbon_substep(
        c_bulk, r_prime, step_params, groups);
    c_traj[static_cast<size_t>(k)] = substep.concentration;
    chemostat_boundary_conc +=
        dilution_rate * (c_feed - substep.concentration) * sub_dt;
    vbf_source_conc += vbf_source_rate * sub_dt;
    vbf_sink_conc += substep.vbf_sink_rate * sub_dt;
    c_bulk = substep.concentration;
  }

  const Real maint_funded_frac = scalars.global_maint_rate_mol_s > 0.0
      ? std::clamp(maint_paid_frac_sum / static_cast<Real>(n_sub), 0.0, 1.0)
      : 1.0;

  std::ranges::fill(chem.mutable_species_concentration(i_carbon), c_bulk);

  std::map<Real, MonodStats> monod_cache;
  auto& agents = sim_.agents();
  const auto n_agents = static_cast<size_t>(agents.size());
  for (size_t idx = 0; idx < n_agents; ++idx) {
    Agent& agent = agents[static_cast<Int>(idx)];
    if (agent.state == PhenoState::DEAD || agent.grid_cell < 0) continue;
    const Real g = prepared.g_factors[idx];
    const Real km_c = agent.km.km_carbon;
    const MonodStats& mstats =
        get_or_compute_monod_stats(km_c, c_traj, sub_dt, monod_cache);
    const Real mu_int = g * mstats.integral - cfg_.maintenance_rate * dt;
    const Real mu_pos_int = integrate_positive_monod_mu(
        km_c, g, cfg_.maintenance_rate, c_traj, sub_dt, mstats, mu_int);

    agent.mu_realized = mu_int / dt;
    if (!prepared.is_live_owned[idx]) continue;

    const Real d_biomass = agent.biomass * mu_int;
    const Real d_biomass_pos = agent.biomass * mu_pos_int;
    const Real growth_carbon_mol = d_biomass_pos * prepared.carbon_yields[idx];
    chem.flux_accounting().add_uptake_demand(i_carbon, growth_carbon_mol);
    chem.flux_accounting().add_agent_uptake(i_carbon, growth_carbon_mol);
    apply_bulk_agent_growth_step(
        agent, dt, d_biomass, d_biomass_pos,
        prepared.maint_rates[idx], maint_funded_frac);
  }

  record_bulk_boundary_and_vbf_flux(
      chem, domain, i_carbon, chemostat_boundary_conc,
      vbf_source_conc, vbf_sink_conc, total_volume);
}

void FixMetabolism::compute_bulk_chemostat_two_substrate(Real dt) {
  auto& chem = sim_.chemical_field();
  const auto& domain = sim_.domain();
  const Int i_carbon = chem.find(species::CARBON);
  const Int i_carbon2 = chem.find(species::CARBON2);
  const Real total_volume =
      domain.cell_volume() * static_cast<Real>(domain.ncells());
  if (i_carbon < 0 || i_carbon2 < 0 || dt <= 0.0 || total_volume <= 0.0) {
    return;
  }

  Real c1_bulk = bulk_owned_mean_concentration(chem, domain, i_carbon);
  Real c2_bulk = bulk_owned_mean_concentration(chem, domain, i_carbon2);
  const Real km_c2 = sim_.config().carbon2.Km;

  BulkPreparedAgents prepared;
  prepare_bulk_agents(dt, c1_bulk, c2_bulk, true, prepared);

  BulkReducedScalars scalars;
  const auto global_groups = reduce_bulk_groups_and_scalars(
      domain, prepared.local_groups, prepared.local_maint_rate_mol_s,
      prepared.local_live_count, scalars);
  std::vector<BulkTwoCarbonGroup> groups;
  groups.reserve(global_groups.size());
  for (const auto& [key, ym] : global_groups) {
    groups.emplace_back(
        std::get<0>(key), std::get<1>(key), std::get<2>(key),
        ym / total_volume);
  }

  const BulkSubstepSchedule sched = make_bulk_substep_schedule(
      sim_, cfg_, dt, total_volume, scalars.global_live_count, km_c2);
  const Int n_sub = sched.n_sub;
  const Real sub_dt = sched.params.sub_dt;
  const Real dilution_rate = sched.params.dilution_rate;
  const Real vbf_source_rate = sched.vbf_source_rate;
  const Real c1_feed = std::max(0.0, chem.spec(i_carbon).boundary_conc);
  const Real c2_feed = std::max(0.0, chem.spec(i_carbon2).boundary_conc);
  const BulkSubstepParams& step_params = sched.params;

  std::vector traj(static_cast<size_t>(n_sub), TwoCarbonPoint{});
  const Real maint_vol_rate = scalars.global_maint_rate_mol_s / total_volume;
  Real c1_boundary_conc = 0.0;
  Real c2_boundary_conc = 0.0;
  Real vbf_source_conc = 0.0;
  Real vbf_sink_conc = 0.0;
  Real maint_paid_frac_sum = 0.0;

  for (Int k = 0; k < n_sub; ++k) {
    const Real r1_k =
        c1_bulk + sub_dt * (dilution_rate * c1_feed + vbf_source_rate);
    const Real r2_k = c2_bulk + sub_dt * (dilution_rate * c2_feed);
    const Real r1_prime = deduct_bulk_maintenance(
        r1_k, maint_vol_rate * sub_dt, maint_paid_frac_sum);
    const BulkTwoCarbonSubstepResult substep = solve_bulk_two_carbon_substep(
        {c1_bulk, c2_bulk}, r1_prime, r2_k, step_params, groups);
    traj[static_cast<size_t>(k)] = {substep.c1, substep.c2};
    c1_boundary_conc += dilution_rate * (c1_feed - substep.c1) * sub_dt;
    c2_boundary_conc += dilution_rate * (c2_feed - substep.c2) * sub_dt;
    vbf_source_conc += vbf_source_rate * sub_dt;
    vbf_sink_conc += substep.vbf_sink_rate * sub_dt;
    c1_bulk = substep.c1;
    c2_bulk = substep.c2;
  }

  const Real maint_funded_frac = scalars.global_maint_rate_mol_s > 0.0
      ? std::clamp(maint_paid_frac_sum / static_cast<Real>(n_sub), 0.0, 1.0)
      : 1.0;

  std::ranges::fill(chem.mutable_species_concentration(i_carbon), c1_bulk);
  std::ranges::fill(chem.mutable_species_concentration(i_carbon2), c2_bulk);

  std::map<BulkGroupKey, TwoSubIntegrals> integral_cache;
  auto& agents = sim_.agents();
  const auto n_agents = static_cast<size_t>(agents.size());
  for (size_t idx = 0; idx < n_agents; ++idx) {
    Agent& agent = agents[static_cast<Int>(idx)];
    if (agent.state == PhenoState::DEAD || agent.grid_cell < 0) continue;
    const BulkGroupKey key{
        agent.km.km_carbon, prepared.g_factors[idx], agent.can_utilize_carbon2};
    const TwoSubIntegrals& integ = get_or_compute_two_sub_integrals(
        key, km_c2, cfg_.maintenance_rate, traj, sub_dt, integral_cache);

    agent.mu_realized = integ.mu_int / dt;
    if (!prepared.is_live_owned[idx]) continue;

    const Real d_biomass = agent.biomass * integ.mu_int;
    const Real d_biomass_pos = agent.biomass * integ.mu_pos_int;
    const Real growth_c1_mol =
        agent.biomass * prepared.carbon_yields[idx] * integ.alpha1_mu_pos_int;
    const Real growth_c2_mol =
        agent.biomass * prepared.carbon_yields[idx] * integ.alpha2_mu_pos_int;
    chem.flux_accounting().add_uptake_demand(i_carbon, growth_c1_mol);
    chem.flux_accounting().add_agent_uptake(i_carbon, growth_c1_mol);
    chem.flux_accounting().add_uptake_demand(i_carbon2, growth_c2_mol);
    chem.flux_accounting().add_agent_uptake(i_carbon2, growth_c2_mol);
    apply_bulk_agent_growth_step(
        agent, dt, d_biomass, d_biomass_pos,
        prepared.maint_rates[idx], maint_funded_frac);
  }

  record_bulk_boundary_and_vbf_flux(
      chem, domain, i_carbon, c1_boundary_conc,
      vbf_source_conc, vbf_sink_conc, total_volume);
  record_bulk_boundary_and_vbf_flux(
      chem, domain, i_carbon2, c2_boundary_conc, 0.0, 0.0, total_volume);
}

namespace {
void apply_daughter_dualzone_barrier(const Agent& parent, Agent& daughter,
                                     const Simulation& sim, RNG& rng) {
  const auto& dz = sim.config().mucus_dualzone;
  if (!dz.enabled || parent.flags.in_crypt) return;
  const Real z_barrier = sim.domain().lo()[2] + dz.inner_thickness_m;
  if (parent.x[2] < z_barrier || daughter.x[2] >= z_barrier) return;
  if (rng.bernoulli(dz.inner_penetration)) return;
  const Real reflected = z_barrier + (z_barrier - daughter.x[2]);
  const Real z_cap = std::max(z_barrier, sim.domain().hi()[2] - 1.0e-12);
  daughter.x[2] = std::min(reflected, z_cap);
}

Real crypt_exit_z(const Simulation& sim) {
  const auto& advection = sim.config().advection;
  const Real boundary = sim.domain().lo()[2] + advection.crypt_depth;
  return boundary + advection.crypt_depth * 0.01;
}

void confine_daughter_to_crypt(Agent& daughter, const Simulation& sim) {
  const auto& advection = sim.config().advection;
  const Real z_min = sim.domain().lo()[2];
  const Real boundary = z_min + advection.crypt_depth;
  const Real epsilon = advection.crypt_depth * 0.01;
  const Real z_upper = std::max(z_min, boundary - epsilon);
  daughter.x[2] = std::clamp(daughter.x[2], z_min, z_upper);
}

struct CryptDivisionCapacity {
  int64_t slots_remaining = 0;
};

void apply_crypt_division_capacity(Agent& daughter, const Agent& parent,
                                   const Simulation& sim,
                                   CryptDivisionCapacity& capacity) {
  if (!parent.flags.in_crypt) return;
  if (capacity.slots_remaining > 0) {
    --capacity.slots_remaining;
    daughter.flags.in_crypt = true;
    confine_daughter_to_crypt(daughter, sim);
    return;
  }
  daughter.flags.in_crypt = false;
  daughter.x[2] = crypt_exit_z(sim);
}

CryptDivisionCapacity prepare_crypt_division_capacity(
    const Simulation& sim, Real division_biomass) {
  const auto& agents = sim.agents();
  int64_t local_residents = 0;
  int64_t local_dividing_residents = 0;
  for (const Agent& agent : agents) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || !agent.flags.in_crypt) {
      continue;
    }
    ++local_residents;
    if (!agent.flags.prophage_induced && agent.biomass >= division_biomass) {
      ++local_dividing_residents;
    }
  }

  int64_t global_residents = local_residents;
  int64_t inclusive_dividing_residents = local_dividing_residents;
#ifdef GUTIBM_MPI
  int mpi_initialized = 0;
  int mpi_finalized = 0;
  MPI_Initialized(&mpi_initialized);
  MPI_Finalized(&mpi_finalized);
  if (mpi_initialized != 0 && mpi_finalized == 0 && sim.domain().nprocs() > 1) {
    MPI_Allreduce(&local_residents, &global_residents, 1, MPI_INT64_T,
                  MPI_SUM, MPI_COMM_WORLD);
    MPI_Scan(&local_dividing_residents, &inclusive_dividing_residents, 1,
             MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  const int64_t exclusive_dividing_residents =
      inclusive_dividing_residents - local_dividing_residents;
  const int64_t capacity = static_cast<int64_t>(
      sim.config().advection.crypt_carrying_capacity);
  const int64_t globally_available =
      std::max<int64_t>(0, capacity - global_residents);
  return {
      std::max<int64_t>(
          0, globally_available - exclusive_dividing_residents),
  };
}
}  // namespace

void FixMetabolism::compute(Real dt) {
  prepare_space_limited_biomass_snapshot();
  if (sim_.config().carbon_bulk_chemostat_mode) {
    prepare_delivery_support_cache();
    compute_bulk_chemostat(dt);
    apply_siderophore_secretion();
    perform_divisions();
    return;
  }

  prepare_delivery_support_cache();
  if (try_gpu_metabolism(sim_, cfg_, dt, [this](const Agent& agent) -> const std::vector<Int>& {
        return delivery_support_cells(agent);
      })) {
    // Division stays in compute (same as CPU path) so fix_bacteriocin in this
    // biology pass can observe just_divided during the division timestep.
    apply_siderophore_secretion();
    perform_divisions();
    return;
  }

  auto& agents = sim_.agents();
  prepare_carbon_maintenance();
  #ifdef GUTIBM_OPENMP
  #pragma omp parallel for schedule(static)
  #endif
  for (Agent& agent : agents) compute_agent(agent, dt);
  apply_siderophore_secretion();

  // Division must run in compute (not post_step) so fix_bacteriocin in the same
  // biology pass can observe just_divided during the division timestep.
  perform_divisions();
}

void FixMetabolism::compute_agent(Agent& agent, Real dt) {
  if (agent.state == PhenoState::DEAD) return;
  compute_growth_rate(agent, dt);
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery
      && !agent.flags.is_ghost
      && agent.pending_growth_chemistry_biomass > 0.0) {
    apply_growth_chemistry(agent, agent.pending_growth_chemistry_biomass, dt);
    agent.pending_growth_chemistry_biomass = 0.0;
  }
  reset_agent_pending_delivery(agent);
  if (agent.flags.is_ghost) {
    const Real demanded_biomass = agent.mu_realized * agent.biomass * dt;
    agent.mu_realized *= uptake_limit_fraction(
        agent, demanded_biomass, dt, false);
    return;
  }
  charge_carbon_maintenance(agent, dt);
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery) {
    prepare_delivery_uptake(agent, dt);
    if (sim_.config().chem_env.oxygen.delivery_uptake_enabled) {
      prepare_delivery_oxygen(agent, dt);
    }
    return;
  }
  grow_agent(agent, dt);
}

Real FixMetabolism::compute_delivery_carbon_ceiling(
    const Agent& agent, Int species_index, Real demand_total, Real dt) const {
  if (demand_total <= 0.0) return 0.0;
  const auto& chem = sim_.chemical_field();
  const Real concentration = delivery_concentration(agent, species_index);
  const ChemicalSpec& spec = chem.spec(species_index);
  const Real effective_diffusivity = uptake::effective_diffusivity(
      spec.diff_coeff, spec.retardation);
  return std::min(
      demand_total,
      uptake::allowed_uptake_mol(
          to_underlying(UptakeLimitMode::Sherwood), concentration,
          effective_diffusivity, agent.radius,
          sim_.domain().cell_volume(), dt));
}

void FixMetabolism::prepare_delivery_uptake(Agent& agent, Real dt) {
  const Real d_biomass = agent.mu_realized * agent.biomass * dt;
  const Real growth_demand = std::max(d_biomass, 0.0)
      * realized_carbon_cost(agent);
  auto& chem = sim_.chemical_field();
  const Int carbon = chem.find(species::CARBON);
  if (carbon < 0 || agent.grid_cell < 0) return;

  Real growth_demand_c1 = growth_demand;
  Real growth_demand_c2 = 0.0;
  const Int carbon2 = sim_.config().carbon2.enabled
      ? chem.find(species::CARBON2) : -1;
  if (carbon2 >= 0) {
    const Real s_c1 = chem.conc_global(carbon, agent.grid_cell);
    const Real s_c2 = chem.conc_global(carbon2, agent.grid_cell);
    const CarbonSplit split = compute_carbon_split(
        s_c1, agent.km.km_carbon, true, agent.can_utilize_carbon2,
        s_c2, sim_.config().carbon2.Km);
    growth_demand_c1 = growth_demand * split.alpha1;
    growth_demand_c2 = growth_demand * split.alpha2;
  }

  const Real ceiling_c1 = compute_delivery_carbon_ceiling(
      agent, carbon, growth_demand_c1 + agent.pending_maintenance_carbon, dt);
  agent.pending_growth_carbon = growth_demand_c1;
  agent.pending_carbon_funding = std::max(0.0, ceiling_c1);
  agent.pending_carbon_ceiling = std::max(0.0, ceiling_c1);
  agent.pending_biomass = d_biomass;
  chem.flux_accounting().add_uptake_demand(carbon, growth_demand_c1);
  // Zero-order prescribed-mass sink inside implicit diffusion capped at
  // analytic diffusive delivery over the agent support neighborhood.
  add_delivery_mass(carbon, agent, ceiling_c1);

  if (carbon2 >= 0) {
    const Real ceiling_c2 = compute_delivery_carbon_ceiling(
        agent, carbon2, growth_demand_c2, dt);
    agent.pending_growth_carbon2 = growth_demand_c2;
    agent.pending_carbon2_funding = std::max(0.0, ceiling_c2);
    agent.pending_carbon2_ceiling = std::max(0.0, ceiling_c2);
    chem.flux_accounting().add_uptake_demand(carbon2, growth_demand_c2);
    add_delivery_mass(carbon2, agent, ceiling_c2);
  }
}

void FixMetabolism::prepare_delivery_oxygen(Agent& agent, Real dt) {
  auto& chem = sim_.chemical_field();
  const Int oxygen = chem.find(species::OXYGEN);
  if (oxygen < 0 || agent.grid_cell < 0 || dt <= 0.0) return;
  const auto& oxygen_cfg = sim_.config().chem_env.oxygen;
  const Real respiratory_fraction = oxygen_cfg.metabolic_switch_enabled
      ? 1.0 - agent.realized_fermentation_fraction : 1.0;
  const Real growth_demand = oxygen_cfg.q_consumption
      * std::max(agent.mu_realized, 0.0)
      * std::clamp(respiratory_fraction, 0.0, 1.0) * dt;
  const Real maintenance_demand = oxygen_cfg.q_maintenance * dt;
  const Real demand_total = growth_demand + maintenance_demand;
  const Real cell_volume = sim_.domain().cell_volume();
  const Real concentration = delivery_concentration(agent, oxygen);
  const ChemicalSpec& oxygen_spec = chem.spec(oxygen);
  const Real effective_diffusivity = uptake::effective_diffusivity(
      oxygen_spec.diff_coeff, oxygen_spec.retardation);
  const Real ceiling = std::min(
      demand_total,
      uptake::allowed_uptake_mol(
          to_underlying(UptakeLimitMode::Sherwood), concentration,
          effective_diffusivity, agent.radius, cell_volume, dt));
  agent.pending_oxygen_growth = growth_demand;
  agent.pending_oxygen_maintenance = maintenance_demand;
  agent.pending_oxygen_funding = std::max(0.0, ceiling);
  agent.pending_oxygen_ceiling = std::max(0.0, ceiling);
  chem.flux_accounting().add_uptake_demand(oxygen, growth_demand);
  // This zero-order prescribed-mass sink is not the retired legacy sink:
  // it is inside implicit diffusion, not clipped to one voxel, and is capped
  // at analytic diffusive delivery rather than unbounded demand. It has no
  // conductance or k/3 splitting bias; the solve supplies the neighbourhood.
  add_delivery_mass(oxygen, agent, ceiling);
}

void FixMetabolism::commit_delivery_uptake(Real dt) {
  if (cfg_.uptake_limit_mode != UptakeLimitMode::Delivery || dt <= 0.0) {
    return;
  }
  const auto& chem = sim_.chemical_field();
  if (const Int carbon = chem.find(species::CARBON);
      !(carbon >= 0 && chem.spec(carbon).bulk_chemostat_mode)) {
    commit_delivery_carbon(dt, carbon);
  }
  const Int oxygen = chem.find(species::OXYGEN);
  if (oxygen >= 0
      && sim_.config().chem_env.oxygen.delivery_uptake_enabled) {
    commit_delivery_oxygen(dt, oxygen);
  }
}

void FixMetabolism::accumulate_delivery_demand(
    const Agent& agent, Real pending, std::vector<Real>& demand_by_cell) const {
  if (pending <= 0.0) return;
  if (cfg_.delivery_far_field_radius <= 0.0) {
    demand_by_cell[static_cast<size_t>(agent.grid_cell)] += pending;
    return;
  }
  const auto& support = delivery_support_cells(agent);
  const Real per_cell = support.empty() ? 0.0
      : pending / static_cast<Real>(support.size());
  Real deposited = 0.0;
  for (size_t i = 0; i < support.size(); ++i) {
    const Real share = i + 1 == support.size() ? pending - deposited : per_cell;
    demand_by_cell[static_cast<size_t>(support[i])] += share;
    deposited += share;
  }
}

Real FixMetabolism::resolve_delivery_funding(
    Int species_index, const Agent& agent, Real pending,
    const std::vector<Real>& demand_by_cell) const {
  if (species_index < 0 || pending <= 0.0) return 0.0;
  if (cfg_.delivery_far_field_radius <= 0.0) {
    const Real cell_requested = agent.grid_cell >= 0
        ? demand_by_cell[static_cast<size_t>(agent.grid_cell)] : 0.0;
    return cell_requested > 0.0
        ? sim_.chemical_field().prescribed_sink_global(
              species_index, agent.grid_cell) * (pending / cell_requested)
        : 0.0;
  }
  return delivery_field_funding(species_index, agent, pending, demand_by_cell);
}

void FixMetabolism::commit_delivery_carbon(Real dt, Int carbon) {
  auto& chem = sim_.chemical_field();
  const Int carbon2 = sim_.config().carbon2.enabled
      ? chem.find(species::CARBON2) : -1;
  std::vector carbon_demand_by_cell(
      static_cast<size_t>(chem.global_ncells()), 0.0);
  std::vector<Real> carbon2_demand_by_cell;
  if (carbon2 >= 0) {
    carbon2_demand_by_cell.assign(
        static_cast<size_t>(chem.global_ncells()), 0.0);
  }
  for (const Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.grid_cell < 0) continue;
    accumulate_delivery_demand(agent, agent.pending_carbon_funding,
                               carbon_demand_by_cell);
    if (carbon2 >= 0) {
      accumulate_delivery_demand(agent, agent.pending_carbon2_funding,
                                 carbon2_demand_by_cell);
    }
  }
  if (!chem.slab_mode()) {
    chem.sum_values_across_ranks(carbon_demand_by_cell);
    if (carbon2 >= 0) {
      chem.sum_values_across_ranks(carbon2_demand_by_cell);
    }
  }
  for (Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.grid_cell < 0) {
      agent.pending_carbon_funding = 0.0;
      agent.pending_carbon2_funding = 0.0;
      continue;
    }
    const Real total_growth_demand = agent.pending_growth_carbon
        + (carbon2 >= 0 ? agent.pending_growth_carbon2 : 0.0);
    const Real total_demand = total_growth_demand
        + agent.pending_maintenance_carbon;
    if (agent.pending_biomass < 0.0 && total_demand <= 0.0) {
      apply_delivery_shrinkage(agent, dt);
      continue;
    }
    if (total_demand <= 0.0) {
      agent.timers.age += dt;
      continue;
    }
    const Real field_funding = resolve_delivery_funding(
        carbon, agent, agent.pending_carbon_funding, carbon_demand_by_cell);
    agent.pending_carbon_funding = field_funding;
    const DeliveryFunding funding_c1 = calculate_delivery_funding(
        agent.pending_growth_carbon, agent.pending_maintenance_carbon,
        field_funding);
    record_delivery_funding(
        chem, carbon, agent.pending_growth_carbon,
        agent.pending_maintenance_carbon, funding_c1);

    DeliveryFunding combined = funding_c1;
    if (carbon2 >= 0) {
      const Real field_funding2 = resolve_delivery_funding(
          carbon2, agent, agent.pending_carbon2_funding, carbon2_demand_by_cell);
      agent.pending_carbon2_funding = field_funding2;
      const DeliveryFunding funding_c2 = calculate_delivery_funding(
          agent.pending_growth_carbon2, 0.0, field_funding2);
      record_delivery_funding(
          chem, carbon2, agent.pending_growth_carbon2, 0.0, funding_c2);
      combined.growth_funded =
          funding_c1.growth_funded + funding_c2.growth_funded;
      combined.growth_fraction = total_growth_demand > 0.0
          ? std::min(1.0, combined.growth_funded / total_growth_demand) : 0.0;
    }
    if (agent.pending_biomass < 0.0) {
      apply_delivery_shrinkage(agent, dt);
    } else {
      apply_delivery_funding(agent, combined, dt);
    }
    if (agent.pending_biomass > 0.0) {
      agent.pending_growth_chemistry_biomass +=
          agent.pending_biomass * combined.growth_fraction;
    }
  }
}

void FixMetabolism::commit_delivery_oxygen(Real dt, Int oxygen) {
  auto& chem = sim_.chemical_field();
  std::vector oxygen_demand_by_cell(
      static_cast<size_t>(chem.global_ncells()), 0.0);
  for (const Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.grid_cell < 0) continue;
    if (agent.pending_oxygen_funding <= 0.0) continue;
    if (cfg_.delivery_far_field_radius <= 0.0) {
      oxygen_demand_by_cell[static_cast<size_t>(agent.grid_cell)] +=
          agent.pending_oxygen_funding;
      continue;
    }
    const auto& support = delivery_support_cells(agent);
    const Real per_cell = support.empty() ? 0.0
        : agent.pending_oxygen_funding / static_cast<Real>(support.size());
    Real deposited = 0.0;
    for (size_t i = 0; i < support.size(); ++i) {
      const Real share = i + 1 == support.size()
          ? agent.pending_oxygen_funding - deposited : per_cell;
      const Int cell = support[i];
      oxygen_demand_by_cell[static_cast<size_t>(cell)] += share;
      deposited += share;
    }
  }
  if (!chem.slab_mode()) {
    // Replicated fields reduce prescribed draws globally, so pro-rata
    // denominators must include every rank's non-ghost agents. Slab fields
    // retain rank-local denominators because each rank owns its agent cells.
    chem.sum_values_across_ranks(oxygen_demand_by_cell);
  }
  for (Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost
        || agent.grid_cell < 0) {
      agent.pending_oxygen_funding = 0.0;
      agent.respired_oxygen_rate = 0.0;
      continue;
    }
    const Real growth_demand = agent.pending_oxygen_growth;
    const Real maintenance_demand = agent.pending_oxygen_maintenance;
    if (const Real total_demand =
            growth_demand + maintenance_demand; total_demand <= 0.0) {
      agent.respired_oxygen_rate = 0.0;
      continue;
    }
    Real field_funding = 0.0;
    if (cfg_.delivery_far_field_radius <= 0.0) {
      const Real cell_requested = agent.grid_cell >= 0
          ? oxygen_demand_by_cell[static_cast<size_t>(agent.grid_cell)] : 0.0;
      field_funding = cell_requested > 0.0
          ? chem.prescribed_sink_global(oxygen, agent.grid_cell)
              * (agent.pending_oxygen_funding / cell_requested)
          : 0.0;
    } else {
      field_funding = delivery_field_funding(
          oxygen, agent, agent.pending_oxygen_funding,
          oxygen_demand_by_cell);
    }
    agent.pending_oxygen_funding = field_funding;
    const DeliveryFunding funding = calculate_delivery_funding(
        growth_demand, maintenance_demand,
        field_funding);
    record_delivery_funding(
        chem, oxygen, growth_demand, maintenance_demand, funding);
    if (const auto& oxygen_cfg = sim_.config().chem_env.oxygen;
        oxygen_cfg.respiration_driver_mode == RespirationDriver::Funded
        && oxygen_cfg.metabolic_switch_enabled && growth_demand > 0.0) {
      const Real instantaneous = 1.0 - funding.growth_fraction;
      agent.realized_fermentation_fraction = metabolic_mode::relax(
          agent.realized_fermentation_fraction, instantaneous,
          dt, oxygen_cfg.tau_metabolic_switch);
    }
    agent.respired_oxygen_rate =
        (funding.growth_funded + funding.maintenance_paid) / dt;
  }
}

void FixMetabolism::post_chemistry(Real dt) {
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery) {
    auto& chem = sim_.chemical_field();
    bool committed_on_gpu = false;
    if (sim_.gpu_active() && !sim_.config().carbon_bulk_chemostat_mode
        && !sim_.config().carbon2.enabled
        && dt > 0.0 && sim_.agents().size() > 0) {
      auto& ag = sim_.agents_gpu();
      const auto& cg = sim_.chem_gpu();
      ag.sync_from_host(sim_.agents());
      const GpuDeliverySupportCsr support = build_delivery_support_csr(
          sim_.agents(), chem, cfg_.delivery_far_field_radius,
          [this](const Agent& agent) -> const std::vector<Int>& {
            return delivery_support_cells(agent);
          });
      const GpuDeliveryCommitContext ctx{
          .domain = sim_.domain(),
          .chem = chem,
          .chem_gpu = &cg,
          .oxygen = sim_.config().chem_env.oxygen,
          .support = support,
          .dt = dt,
          .storage_nx = cg.storage_nx(),
          .owned_global_x_begin = cg.slab_mode() ? cg.owned_x_begin() : 0,
          .owned_global_x_end =
              cg.slab_mode() ? cg.owned_x_end() : sim_.domain().nx(),
          .owned_storage_x_begin = cg.owned_storage_x_begin(),
      };
      if (ag.run_delivery_commit(ctx)) {
        ag.sync_to_host(sim_.agents());
        ag.sync_delivery_to_host(sim_.agents());
        committed_on_gpu = true;
      }
    }
    if (!committed_on_gpu) {
      commit_delivery_uptake(dt);
    }
    chem.sum_agent_uptake_across_ranks();
    chem.flux_accounting().commit_agent_uptake_step();
  }
  apply_siderophore_local_chemistry(dt);
}

void FixMetabolism::charge_carbon_maintenance(Agent& agent, Real dt) {
  if (cfg_.carbon_maintenance_rate <= 0.0 || dt <= 0.0) return;
  const Int cell = agent.grid_cell;
  if (cell < 0) return;
  auto& chem = sim_.chemical_field();
  const Int carbon = chem.find(species::CARBON);
  const Real cell_volume = sim_.domain().cell_volume();
  if (carbon < 0 || cell_volume <= 0.0) return;
  const auto& oxygen = sim_.config().chem_env.oxygen;
  const Real maintenance_factor = oxygen.metabolic_switch_enabled
      ? metabolic_mode::interpolate(1.0, oxygen.anaerobic_maintenance_factor,
                                    agent.realized_fermentation_fraction)
      : 1.0;
  const Real requested_amount = carbon_maintenance::requested(
      cfg_.carbon_maintenance_rate * maintenance_factor, agent.biomass, dt);
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Delivery) {
    agent.pending_maintenance_carbon = requested_amount;
    return;
  }
  Real draw = 0.0;
  if (cfg_.uptake_limit_mode == UptakeLimitMode::Voxel) {
    const Int storage_cell = chem.global_to_storage_cell(cell);
    if (storage_cell >= 0
        && static_cast<size_t>(storage_cell)
               < carbon_maintenance_available_.size()) {
      #ifdef GUTIBM_OPENMP
      #pragma omp critical(gutibm_carbon_maintenance)
      #endif
      {
        Real& available = carbon_maintenance_available_[
            static_cast<size_t>(storage_cell)];
        draw = std::min(requested_amount, available);
        available -= draw;
      }
    }
  } else {
    const ChemicalSpec& spec = chem.spec(carbon);
    const Real allowed = uptake::allowed_uptake_mol(
        to_underlying(cfg_.uptake_limit_mode), chem.conc_global(carbon, cell),
        uptake::effective_diffusivity(spec.diff_coeff, spec.retardation),
        agent.radius, cell_volume, dt);
    draw = allowed < 0.0
        ? requested_amount : std::min(requested_amount, allowed);
  }
  chem.flux_accounting().add_maintenance(carbon, draw);
  if (requested_amount > draw) {
    chem.flux_accounting().add_maintenance_shortfall(
        carbon, requested_amount - draw);
    chem.flux_accounting().add_maintenance_limited_agents(carbon, 1.0);
  }
  #ifdef GUTIBM_OPENMP
  #pragma omp atomic
  #endif
  chem.reac_global(carbon, cell) -= draw / (cell_volume * dt);
}

void FixMetabolism::prepare_carbon_maintenance() {
  carbon_maintenance_available_.clear();
  if (cfg_.carbon_maintenance_rate <= 0.0
      || cfg_.uptake_limit_mode != UptakeLimitMode::Voxel) return;
  const auto& chem = sim_.chemical_field();
  const Int carbon = chem.find(species::CARBON);
  const Real cell_volume = sim_.domain().cell_volume();
  if (carbon < 0 || cell_volume <= 0.0) return;
  carbon_maintenance_available_.resize(
      static_cast<size_t>(chem.ncells()), 0.0);
  for (Int cell = 0; cell < chem.ncells(); ++cell) {
    carbon_maintenance_available_[static_cast<size_t>(cell)] =
        carbon_maintenance::available(chem.conc(carbon, cell), cell_volume);
  }
}

void FixMetabolism::prepare_space_limited_biomass_snapshot() {
  space_limited_biomass_snapshot_.clear();
  if (!sim_.config().space_limited_growth.enabled) return;
  const auto& agents = sim_.agents();
  space_limited_biomass_snapshot_.reserve(agents.size());
  for (const Agent& agent : agents) {
    space_limited_biomass_snapshot_.push_back(agent.biomass);
  }
}

Real coupled_siderophore_chelation_delta(
    Real s0, Real fe0, Real chelation_rate, Real dt) {
  if (s0 <= 0.0 || fe0 <= 0.0 || chelation_rate <= 0.0 || dt <= 0.0) {
    return 0.0;
  }
  const Real k_dt = chelation_rate * dt;
  const Real d = s0 - fe0;
  const Real b = 1.0 - k_dt * d;
  const Real root = std::sqrt(b * b + 4.0 * k_dt * s0);
  const Real s_new = b >= 0.0
      ? (2.0 * s0) / (b + root)
      : 0.5 * (-b + root) / k_dt;
  return std::clamp(s0 - s_new, Real{0.0}, std::min(s0, fe0));
}

void FixMetabolism::apply_siderophore_secretion() {
  const auto& sid_cfg = sim_.config().chem_env.siderophore;
  if (!sid_cfg.enabled) return;

  auto& chem = sim_.chemical_field();
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_iron = chem.find(species::IRON);
  const Int i_ferric_enterobactin =
      chem.find(species::FERRIC_ENTEROBACTIN);
  if (i_sid < 0 || i_ferric_enterobactin < 0) return;

  const Real cell_volume = sim_.domain().cell_volume();
  if (cell_volume <= 0.0) return;

  const Int num_cells = chem.ncells();
  if (biomass_by_cell_.size() != static_cast<size_t>(num_cells)) {
    biomass_by_cell_.assign(static_cast<size_t>(num_cells), 0.0);
    occupancy_by_cell_.assign(static_cast<size_t>(num_cells), 0);
    touched_cells_.clear();
  } else {
    for (const Int cell : touched_cells_) {
      const auto index = static_cast<size_t>(cell);
      biomass_by_cell_[index] = 0.0;
      occupancy_by_cell_[index] = 0;
    }
    touched_cells_.clear();
  }
  for (const Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    const Int global_cell = agent.grid_cell;
    if (global_cell < 0) continue;
    const Int cell = chem.global_to_storage_cell(global_cell);
    if (cell < 0 || cell >= num_cells) continue;
    const auto index = static_cast<size_t>(cell);
    if (occupancy_by_cell_[index] == 0) touched_cells_.push_back(cell);
    biomass_by_cell_[index] += agent.biomass;
    occupancy_by_cell_[index] += 1;
  }

  const Real fur_Km = sim_.config().cell_bio.fur.enabled
      ? sim_.config().cell_bio.fur.Km : 1.0e-6;
  const Int x_begin = chem.slab_mode()
      ? chem.owned_storage_x_begin() : sim_.domain().local_grid_x_begin();
  const Int x_end = chem.slab_mode()
      ? chem.owned_storage_x_end() : sim_.domain().local_grid_x_end();
  const Int storage_nx = chem.slab_mode()
      ? chem.storage_nx() : sim_.domain().nx();
  for (const Int cell : touched_cells_) {
    const Int ix = cell % storage_nx;
    if (ix < x_begin || ix >= x_end) continue;
    const auto index = static_cast<size_t>(cell);
    const Real s_iron = (i_iron >= 0) ? chem.conc(i_iron, cell) : 0.0;
    const Real fur_activity = 1.0 - s_iron / (fur_Km + s_iron);
    const Real biomass_density = biomass_by_cell_[index] / cell_volume;
    const Real sid_rate = sid_cfg.secretion_rate
        * std::max(0.0, fur_activity) * biomass_density;
    chem.reac(i_sid, cell) += sid_rate;
  }
  chem.mark_host_reac_dirty(i_sid);
}

void FixMetabolism::apply_siderophore_local_chemistry(Real dt) {
  const auto& sid_cfg = sim_.config().chem_env.siderophore;
  if (!sid_cfg.enabled || dt <= 0.0) return;

  auto& chem = sim_.chemical_field();
  const Int i_sid = chem.find(species::SIDEROPHORE);
  const Int i_iron = chem.find(species::IRON);
  const Int i_ferric_enterobactin =
      chem.find(species::FERRIC_ENTEROBACTIN);
  if (i_sid < 0 || i_iron < 0 || i_ferric_enterobactin < 0) return;

  const Real cell_volume = sim_.domain().cell_volume();
  if (cell_volume <= 0.0) return;

  const Int num_cells = chem.ncells();
  fepA_biomass_by_cell_.assign(static_cast<size_t>(num_cells), 0.0);
  for (const Agent& agent : sim_.agents()) {
    if (agent.state == PhenoState::DEAD || agent.flags.is_ghost) continue;
    const Int global_cell = agent.grid_cell;
    if (global_cell < 0) continue;
    const Int cell = chem.global_to_storage_cell(global_cell);
    if (cell < 0 || cell >= num_cells) continue;
    fepA_biomass_by_cell_[static_cast<size_t>(cell)] +=
        agent.receptor_expr[to_underlying(ReceptorType::FepA)]
        * agent.biomass;
  }
  if (!chem.slab_mode()) {
    chem.sum_values_across_ranks(fepA_biomass_by_cell_);
  }

  auto& sid_conc = chem.mutable_species_concentration(i_sid);
  auto& iron_conc = chem.mutable_species_concentration(i_iron);
  auto& feent_conc = chem.mutable_species_concentration(
      i_ferric_enterobactin);

  const Int x_begin = chem.slab_mode() ? chem.owned_storage_x_begin() : 0;
  const Int x_end = chem.slab_mode()
      ? chem.owned_storage_x_end() : sim_.domain().nx();
  const Int storage_nx = chem.slab_mode()
      ? chem.storage_nx() : sim_.domain().nx();
  const Int ny = chem.global_ny();
  const Int nz = chem.global_nz();

  for (Int iz = 0; iz < nz; ++iz) {
    for (Int iy = 0; iy < ny; ++iy) {
      const Int row_base = (iz * ny + iy) * storage_nx;
      for (Int ix = x_begin; ix < x_end; ++ix) {
        const Int cell = row_base + ix;
        if (cell < 0 || cell >= num_cells) continue;
        const auto idx = static_cast<size_t>(cell);
        const Real s0 = std::max(sid_conc[idx], Real{0.0});
        const Real fe0 = std::max(iron_conc[idx], Real{0.0});
        const Real feent0 = std::max(feent_conc[idx], Real{0.0});

        const Real delta = coupled_siderophore_chelation_delta(
            s0, fe0, sid_cfg.chelation_rate, dt);
        const Real s_after_chel = s0 - delta;
        const Real fe_after_chel = fe0 - delta;
        const Real feent_after_chel = feent0 + delta;

        const Real fepA_bio = fepA_biomass_by_cell_[idx];
        Real reimport_conc = 0.0;
        if (fepA_bio > 0.0 && feent_after_chel > 0.0) {
          const Real vmax = sid_cfg.Vmax_reimport * fepA_bio / cell_volume;
          const Real reimport_rate = implicit_ferric_enterobactin_reimport(
              feent_after_chel, vmax, sid_cfg.Km_reimport, dt);
          reimport_conc = std::clamp(
              reimport_rate * dt, Real{0.0}, feent_after_chel);
        }

        sid_conc[idx] = s_after_chel;
        iron_conc[idx] = fe_after_chel + reimport_conc;
        feent_conc[idx] = feent_after_chel - reimport_conc;
      }
    }
  }

  if (sim_.gpu_active()) {
    auto& chem_gpu = sim_.chem_gpu();
    chem_gpu.sync_species_concentrations_to_device(chem, i_sid);
    chem_gpu.sync_species_concentrations_to_device(chem, i_iron);
    chem_gpu.sync_species_concentrations_to_device(chem, i_ferric_enterobactin);
  }
}

void FixMetabolism::perform_divisions() {
  auto& agents = sim_.agents();
  std::vector<Agent> new_agents;
  const Real initial_mass = sphere_mass(CELL_RADIUS_DEFAULT, CELL_DENSITY_DEFAULT);
  const bool enforce_crypt_capacity = sim_.config().advection.crypts_enabled;
  CryptDivisionCapacity crypt_capacity;
  if (enforce_crypt_capacity) {
    crypt_capacity = prepare_crypt_division_capacity(
        sim_, cfg_.division_threshold * initial_mass);
  }

  for (Agent& a : agents) {
    if (a.state == PhenoState::DEAD || a.flags.is_ghost
        || a.flags.prophage_induced) {
      continue;
    }

    if (a.biomass >= cfg_.division_threshold * initial_mass) {
      // Create daughter cell
      Agent daughter = a;
      daughter.flags.mucosal_attached = false;
      if (sim_.config().carbon_bulk_chemostat_mode) {
        // The parent's delivery oxygen request was deposited once before
        // division; the daughter cannot also claim a share of that request.
        daughter.pending_oxygen_growth = 0.0;
        daughter.pending_oxygen_maintenance = 0.0;
        daughter.pending_oxygen_ceiling = 0.0;
        daughter.pending_oxygen_funding = 0.0;
      }
      // Delivery carbon requests are deposited once, at the parent's
      // pre-division support. A daughter may move into another voxel before
      // commit, so inheriting those requests would dilute a neighbor's funding.
      daughter.pending_growth_carbon = 0.0;
      daughter.pending_maintenance_carbon = 0.0;
      daughter.pending_carbon_ceiling = 0.0;
      daughter.pending_carbon_funding = 0.0;
      daughter.pending_growth_carbon2 = 0.0;
      daughter.pending_carbon2_ceiling = 0.0;
      daughter.pending_carbon2_funding = 0.0;
      daughter.identity.tag = agents.next_tag();
      daughter.genome.parent_id = a.identity.tag;
      daughter.genome.generation = a.genome.generation + 1;
      daughter.genome.lineage_id = a.genome.lineage_id;

      // Split biomass equally
      a.biomass *= 0.5;
      daughter.biomass = a.biomass;

      // Update radii from biomass
      Real vol = a.biomass / CELL_DENSITY_DEFAULT;
      a.radius = std::cbrt(3.0 * vol / (4.0 * PI));
      a.mass   = a.biomass;
      daughter.radius = a.radius;
      daughter.mass   = a.biomass;

      // Offset daughter position by one cell diameter
      auto& rng = sim_.rng();
      Real theta = rng.uniform(0.0, 2.0 * PI);
      Real phi   = rng.uniform(0.0, PI);
      Real offset = 2.0 * a.radius;
      daughter.x[0] = a.x[0] + offset * std::sin(phi) * std::cos(theta);
      daughter.x[1] = a.x[1] + offset * std::sin(phi) * std::sin(theta);
      daughter.x[2] = a.x[2] + offset * std::cos(phi);

      sim_.domain().apply_pbc(daughter.x);

      if (enforce_crypt_capacity) {
        apply_crypt_division_capacity(daughter, a, sim_, crypt_capacity);
      }

      apply_daughter_dualzone_barrier(a, daughter, sim_, rng);

      daughter.timers.age = 0.0;
      a.timers.age = 0.0;
      daughter.receptor_expr_base = a.receptor_expr_base;
      daughter.genome.receptor_expression = a.genome.receptor_expression;
      daughter.motility = a.motility;
      const auto& enabled_fixes = sim_.config().enabled_fixes;
      const bool motility_fix_enabled =
          enabled_fixes.empty()
          || std::ranges::find(enabled_fixes, "motility") != enabled_fixes.end();
      if (sim_.config().cell_bio.motility.enabled && motility_fix_enabled) {
        // Both division products are new daughter cells even though the parent
        // agent object carries one lineage forward in the implementation.
        FixMotility::randomize_swim_direction(a, rng);
        FixMotility::randomize_swim_direction(daughter, rng);
      }

      a.flags.just_divided = true;
      daughter.flags.just_divided = true;

      sim_.step_events().record_division(a.identity.type);
      new_agents.push_back(std::move(daughter));
    }
  }

  for (auto& na : new_agents) {
    agents.push_back(std::move(na));
  }
}

Real FixMetabolism::realized_carbon_cost(const Agent& agent) const {
  const auto& oxygen = sim_.config().chem_env.oxygen;
  if (!oxygen.metabolic_switch_enabled) return cfg_.yield_carbon;
  return cfg_.yield_carbon * metabolic_mode::interpolate(
      oxygen.aerobic_carbon_cost_factor,
      oxygen.anaerobic_carbon_cost_factor,
      agent.realized_fermentation_fraction);
}

Real FixMetabolism::compute_non_carbon_growth_factor(
    Agent& agent, Real dt, Real s_carbon, Real monod_carbon_override) {
  auto& chem = sim_.chemical_field();
  const Int cell = agent.grid_cell;
  if (cell < 0) return 0.0;

  const Int i_iron = chem.find(species::IRON);
  const Int i_b12  = chem.find(species::B12);

  const bool b12_growth_limited =
      cfg_.b12_uptake_enabled && cfg_.b12_growth_essential;
  const Real S_iron = (cfg_.iron_uptake_enabled && i_iron >= 0)
      ? chem.conc_global(i_iron, cell) : 1.0;
  const Real S_b12  = (b12_growth_limited && i_b12 >= 0)
      ? chem.conc_global(i_b12, cell) : 1.0;

  if (const auto& fur_cfg = sim_.config().cell_bio.fur;
      fur_cfg.enabled && cfg_.iron_uptake_enabled) {
    const Real fur_factor = 1.0 + fur_cfg.upregulation_max * fur_cfg.Km
        / (fur_cfg.Km + S_iron);
    for (int r = 0; r < NUM_RECEPTORS; ++r) {
      if (!is_iron_receptor(r)) {
        agent.receptor_expr[r] = agent.receptor_expr_base[r];
        continue;
      }
      agent.receptor_expr[r] = std::min(
          agent.receptor_expr_base[r] * fur_factor, fur_cfg.receptor_max);
    }
  }

  const int ri_fepA = to_underlying(ReceptorType::FepA);
  const int ri_btuB = to_underlying(ReceptorType::BtuB);
  const int ri_iroN = to_underlying(ReceptorType::IroN);
  const int ri_iutA = to_underlying(ReceptorType::IutA);
  const int ri_fiu  = to_underlying(ReceptorType::Fiu);
  const Real expr_fepA = agent.receptor_expr[ri_fepA];
  const Real expr_iroN = agent.receptor_expr[ri_iroN];
  const Real expr_iutA = agent.receptor_expr[ri_iutA];
  const Real expr_fiu  = agent.receptor_expr[ri_fiu];
  const Real expr_btuB = std::max(agent.receptor_expr[ri_btuB], 0.01);

  const Real lig_aff_fepA = std::max(agent.genome.ligand_affinity[ri_fepA], 0.01);
  const Real lig_aff_btuB = std::max(agent.genome.ligand_affinity[ri_btuB], 0.01);
  const Real lig_aff_iroN = std::max(agent.genome.ligand_affinity[ri_iroN], 0.01);
  const Real lig_aff_iutA = std::max(agent.genome.ligand_affinity[ri_iutA], 0.01);
  const Real lig_aff_fiu  = std::max(agent.genome.ligand_affinity[ri_fiu],  0.01);

  Real monod_iron = 1.0;
  if (cfg_.iron_uptake_enabled) {
    Real iron_uptake = 0.0;
    iron_uptake += expr_fepA * lig_aff_fepA * S_iron
        / (cfg_.km_iron_primary + S_iron);
    iron_uptake += expr_iroN * lig_aff_iroN * S_iron
        / (cfg_.km_iron_iroN + S_iron);
    iron_uptake += expr_iutA * lig_aff_iutA * S_iron
        / (cfg_.km_iron_iutA + S_iron);
    iron_uptake += expr_fiu * lig_aff_fiu * S_iron
        / (cfg_.km_iron_fiu + S_iron);
    monod_iron = iron_uptake / (1.0 + expr_iroN + expr_iutA + expr_fiu);
  }

  const Real Km_b12 = agent.km.km_b12 / (expr_btuB * lig_aff_btuB);
  const Real monod_b12 = b12_growth_limited
      ? S_b12 / (Km_b12 + S_b12) : 1.0;

  Real g = agent.mu_max * monod_iron * monod_b12;

  if (const auto& o2cfg = sim_.config().chem_env.oxygen; o2cfg.enabled) {
    if (const Int i_o2 = chem.find(species::OXYGEN); i_o2 >= 0) {
      const Real s_o2 = chem.conc_global(i_o2, cell);
      if (o2cfg.metabolic_switch_enabled) {
        const Real availability =
            metabolic_mode::oxygen_availability(s_o2, o2cfg.Km);
        if (o2cfg.respiration_driver_mode == RespirationDriver::Ambient) {
          const Real km_carb = agent.km.km_carbon;
          Real monod_c = monod_carbon_override;
          if (monod_c < 0.0) {
            monod_c = (km_carb + s_carbon > 0.0)
                ? (s_carbon / (km_carb + s_carbon)) : 0.0;
          }
          const Real instantaneous = metabolic_mode::fermentation_fraction(
              availability, g * monod_c, o2cfg.mu_crit);
          agent.realized_fermentation_fraction = metabolic_mode::relax(
              agent.realized_fermentation_fraction, instantaneous,
              dt, o2cfg.tau_metabolic_switch);
        }
        g *= metabolic_mode::interpolate(o2cfg.aerobic_mu_factor,
                                         o2cfg.anaerobic_mu_factor,
                                         agent.realized_fermentation_fraction);
      } else {
        const Real availability =
            metabolic_mode::oxygen_availability(s_o2, o2cfg.Km);
        const Real monod_o2_boost =
            1.0 + o2cfg.boost_max * availability;
        g *= monod_o2_boost;
      }
    }
  }

  if (cfg_.acid_inhibition_enabled) {
    const Int i_acetate = chem.find(species::ACETATE);
    if (i_acetate >= 0) {
      const Real acetate = chem.conc_global(i_acetate, cell);
      const Real inhibition = metabolic_mode::acid_inhibition(
          acetate, sim_.config().fixes.bacteriocin.mucin_charge.ph,
          cfg_.acetate_pKa, cfg_.acid_inhibition_Ki,
          cfg_.acid_inhibition_max);
      g *= 1.0 - inhibition;
    }
  }

  if (expr_btuB < 0.5) {
    Real metE_eff = cfg_.metE_penalty;
    if (const Int i_acetate = chem.find(species::ACETATE); i_acetate >= 0) {
      const Real acetate_conc = chem.conc_global(i_acetate, cell);
      const Real acetate_factor = 1.0
          + (cfg_.metE_acetate_max_factor - 1.0)
            * acetate_conc / (cfg_.metE_acetate_km + acetate_conc);
      metE_eff *= acetate_factor;
    }
    Real eut_conc = 0.0;
    if (cfg_.eut_enabled) {
      if (const Int i_eut = chem.find(species::ETHANOLAMINE); i_eut >= 0) {
        eut_conc = chem.conc_global(i_eut, cell);
      }
    }
    const Real eut_effect = cfg_.eut_enabled
        ? cfg_.eut_max_penalty * eut_conc / (cfg_.eut_km + eut_conc) : 0.0;
    g *= (1.0 - metE_eff - eut_effect);
  }

  if (!agent.genome.bi_loci.empty()) {
    const Real per_locus = std::max(
        0.0, cfg_.plasmid_cost_per_locus
        - agent.genome.plasmid_cost_amelioration);
    Real plasmid_cost = per_locus * agent.genome.bi_loci.size();
    plasmid_cost = std::min(plasmid_cost, cfg_.plasmid_cost_cap);
    g *= (1.0 - plasmid_cost);
  }

  if (g > 0.0 && sim_.config().space_limited_growth.enabled) {
    const auto& slg = sim_.config().space_limited_growth;
    if (slg.use_projected_2d()) {
      const Real occupied =
          space_limited_growth::projected_areal_occupancy_fraction(
              agent, sim_.agents(), sim_.domain().spatial_hash(), sim_.domain(),
              slg.probe_radius_m, slg.slab_height_m,
              &space_limited_biomass_snapshot_);
      g *= space_limited_growth::free_volume_factor(
          occupied, slg.arrest_areal_fraction);
    } else {
      const Real occupied = space_limited_growth::occupied_volume_fraction(
          agent, sim_.agents(), sim_.domain().spatial_hash(), sim_.domain(),
          slg.probe_radius_m, &space_limited_biomass_snapshot_);
      g *= space_limited_growth::free_volume_factor(
          occupied, slg.arrest_volume_fraction);
    }
  }

  return g;
}

void FixMetabolism::compute_growth_rate(Agent& agent, Real dt) {
  auto& chem = sim_.chemical_field();
  const Int cell = agent.grid_cell;
  if (cell < 0) {
    agent.mu_realized = 0.0;
    return;
  }
  const Int i_carbon = chem.find(species::CARBON);
  const Real S_carbon = (i_carbon >= 0)
      ? chem.conc_global(i_carbon, cell) : 1.0;
  if (const Int i_carbon2 = sim_.config().carbon2.enabled
          ? chem.find(species::CARBON2) : -1;
      i_carbon2 >= 0) {
    const Real S_carbon2 = chem.conc_global(i_carbon2, cell);
    const CarbonSplit split = compute_carbon_split(
        S_carbon, agent.km.km_carbon, true, agent.can_utilize_carbon2,
        S_carbon2, sim_.config().carbon2.Km);
    const Real g = compute_non_carbon_growth_factor(
        agent, dt, S_carbon, split.f_tot);
    agent.mu_realized = g * split.f_tot - cfg_.maintenance_rate;
    return;
  }
  const Real g = compute_non_carbon_growth_factor(agent, dt, S_carbon);
  const Real Km_carb = agent.km.km_carbon;
  const Real monod_carbon = (Km_carb + S_carbon > 0.0)
      ? (S_carbon / (Km_carb + S_carbon)) : 0.0;
  agent.mu_realized = g * monod_carbon - cfg_.maintenance_rate;
}

Real FixMetabolism::uptake_limit_fraction(
    const Agent& agent, Real d_biomass, Real dt, bool record_diagnostics) {
  const Int cell = agent.grid_cell;
  if (cell < 0 || d_biomass <= 0.0 || dt <= 0.0) return 1.0;

  auto& chem = sim_.chemical_field();
  const Real cell_vol = sim_.domain().cell_volume();
  const int mode = to_underlying(cfg_.uptake_limit_mode);
  Real fraction = 1.0;

  const auto limit_species = [&](Int index, Real yield) {
    if (index < 0) return;
    const Real demanded = d_biomass * yield;
    if (demanded <= 0.0) return;
    if (record_diagnostics) {
      chem.flux_accounting().add_uptake_demand(index, demanded);
    }
    const ChemicalSpec& spec = chem.spec(index);
    const Real allowed = uptake::allowed_uptake_mol(
        mode, chem.conc_global(index, cell),
        uptake::effective_diffusivity(spec.diff_coeff, spec.retardation),
        agent.radius, cell_vol, dt);
    const Real species_fraction = uptake::limit_fraction(allowed, demanded);
    if (species_fraction < 1.0) {
      if (record_diagnostics) {
        chem.flux_accounting().add_uptake_limited(index, 1.0);
      }
      fraction = std::min(fraction, species_fraction);
    }
  };

  const Int i_carbon = chem.find(species::CARBON);
  if (const Int i_carbon2 = sim_.config().carbon2.enabled
          ? chem.find(species::CARBON2) : -1;
      i_carbon2 < 0) {
    limit_species(i_carbon, realized_carbon_cost(agent));
  } else {
    const Real s_c1 = (i_carbon >= 0) ? chem.conc_global(i_carbon, cell) : 0.0;
    const Real s_c2 = chem.conc_global(i_carbon2, cell);
    const CarbonSplit split = compute_carbon_split(
        s_c1, agent.km.km_carbon, true, agent.can_utilize_carbon2,
        s_c2, sim_.config().carbon2.Km);
    const Real carbon_yield = realized_carbon_cost(agent);
    if (split.alpha1 > 0.0) {
      limit_species(i_carbon, carbon_yield * split.alpha1);
    }
    if (split.alpha2 > 0.0) {
      limit_species(i_carbon2, carbon_yield * split.alpha2);
    }
  }
  if (cfg_.iron_uptake_enabled) {
    limit_species(chem.find(species::IRON), cfg_.yield_iron);
  }
  return fraction;
}

void FixMetabolism::grow_agent(Agent& agent, Real dt) {
  // Biomass increase, funded by the uptake the agent can actually acquire
  Real d_biomass = agent.mu_realized * agent.biomass * dt;
  if (const Real funded = uptake_limit_fraction(
          agent, d_biomass, dt, true);
      funded < 1.0) {
    d_biomass *= funded;
    agent.mu_realized *= funded;
  }
  agent.biomass += d_biomass;
  agent.biomass = std::max(agent.biomass, 1.0e-20);

  // Update radius from biomass
  Real vol = agent.biomass / CELL_DENSITY_DEFAULT;
  agent.radius = std::cbrt(3.0 * vol / (4.0 * PI));
  agent.mass   = agent.biomass;
  agent.timers.age   += dt;
  apply_growth_chemistry(agent, d_biomass, dt);
}

void FixMetabolism::apply_carbon_growth_uptake(
    const Agent& agent, Real d_biomass, Real dt, Real cell_vol, Int i_carbon) {
  if (cell_vol <= 0.0 || cfg_.uptake_limit_mode == UptakeLimitMode::Delivery) {
    return;
  }
  auto& chem = sim_.chemical_field();
  const Int cell = agent.grid_cell;
  const Real carbon_yield = realized_carbon_cost(agent);

  const auto apply_sink = [&chem, cell, cell_vol, dt](Int spec_idx, Real mol) {
    if (spec_idx < 0 || mol <= 0.0 || chem.spec(spec_idx).bulk_chemostat_mode) {
      return;
    }
    chem.flux_accounting().add_agent_uptake(spec_idx, mol);
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    chem.reac_global(spec_idx, cell) -= mol / (cell_vol * dt);
  };

  if (const Int i_carbon2 = sim_.config().carbon2.enabled
          ? chem.find(species::CARBON2) : -1;
      i_carbon2 >= 0) {
    const Real s_c1 = (i_carbon >= 0) ? chem.conc_global(i_carbon, cell) : 0.0;
    const Real s_c2 = chem.conc_global(i_carbon2, cell);
    const CarbonSplit split = compute_carbon_split(
        s_c1, agent.km.km_carbon, true, agent.can_utilize_carbon2,
        s_c2, sim_.config().carbon2.Km);
    apply_sink(i_carbon, d_biomass * carbon_yield * split.alpha1);
    apply_sink(i_carbon2, d_biomass * carbon_yield * split.alpha2);
    return;
  }
  apply_sink(i_carbon, d_biomass * carbon_yield);
}

void FixMetabolism::apply_acetate_growth_chemistry(
    const Agent& agent, Real d_biomass, Real dt, Real cell_vol, Int i_acetate) {
  const auto& acfg = sim_.config().chem_env.acetate;
  if (!acfg.enabled || i_acetate < 0 || cell_vol <= 0.0) return;

  auto& chem = sim_.chemical_field();
  const Int cell = agent.grid_cell;
  const Real acetate_conc = chem.conc_global(i_acetate, cell);
  const auto& o2_cfg = sim_.config().chem_env.oxygen;
  if (!o2_cfg.metabolic_switch_enabled
      && agent.mu_realized > acfg.overflow_threshold) {
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    chem.reac_global(i_acetate, cell) +=
        acfg.overflow_rate * agent.biomass / cell_vol;
  }
  if (o2_cfg.metabolic_switch_enabled) {
    if (const Real acid = o2_cfg.ferm_acid_yield
            * agent.realized_fermentation_fraction * d_biomass
            * realized_carbon_cost(agent);
        acid > 0.0) {
      #ifdef GUTIBM_OPENMP
      #pragma omp atomic
      #endif
      chem.reac_global(i_acetate, cell) += acid / (cell_vol * dt);
    }
  }
  const Real scavenge = acfg.scavenge_rate * acetate_conc
      / (acfg.scavenge_Km + acetate_conc) * agent.biomass / cell_vol;
  #ifdef GUTIBM_OPENMP
  #pragma omp atomic
  #endif
  chem.reac_global(i_acetate, cell) -= scavenge;
}

void FixMetabolism::apply_growth_chemistry(
    const Agent& agent, Real d_biomass, Real dt) {
  auto& chem = sim_.chemical_field();
  const Int cell = agent.grid_cell;
  if (cell < 0 || d_biomass <= 0.0 || dt <= 0.0) return;

  const Real cell_vol = sim_.domain().cell_volume();
  apply_carbon_growth_uptake(
      agent, d_biomass, dt, cell_vol, chem.find(species::CARBON));

  if (const Int i_iron = chem.find(species::IRON);
      cfg_.iron_uptake_enabled && i_iron >= 0 && cell_vol > 0.0) {
    const Real delta_fe = d_biomass * cfg_.yield_iron / (cell_vol * dt);
    chem.flux_accounting().add_agent_uptake(i_iron, d_biomass * cfg_.yield_iron);
    #ifdef GUTIBM_OPENMP
    #pragma omp atomic
    #endif
    chem.reac_global(i_iron, cell) -= delta_fe;
  }
  // Spec 6 §3 — B12/corrinoid pool is not depleted by modeled cells.

  apply_acetate_growth_chemistry(
      agent, d_biomass, dt, cell_vol, chem.find(species::ACETATE));
}

}  // namespace gutibm
