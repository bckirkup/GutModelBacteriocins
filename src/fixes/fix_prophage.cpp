/* -----------------------------------------------------------------------
   GutIBM – Temperate prophage Fix implementation (Spec 14, GAP-10)
   ----------------------------------------------------------------------- */

#include "fix_prophage.h"
#include "fix_bacteriocin.h"
#include "fix_receptor.h"
#include "prophage_gpu.h"
#include "simulation.h"
#include "species_names.h"

#include <algorithm>
#include <cmath>
#include <vector>

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif
#ifdef GUTIBM_OPENMP
#include <omp.h>
#endif

namespace gutibm {

namespace {

Int map_agent_cell_to_storage(const ChemicalField& chem, const Domain& domain,
                              Int global_cell) {
  if (global_cell < 0) return -1;
  if (chem.slab_mode()) {
    return chem.global_to_storage_cell(global_cell);
  }
  const Int global_plane = domain.nx() * domain.ny();
  const Int rem = global_cell % global_plane;
  if (const Int ix = rem % domain.nx();
      ix < domain.local_grid_x_begin() || ix >= domain.local_grid_x_end()) {
    return -1;
  }
  return global_cell < chem.ncells() ? global_cell : -1;
}

Real agent_adsorption_expression(const Agent& agent, Int receptor_idx) {
  if (receptor_idx < 0 || receptor_idx >= NUM_RECEPTORS) return 1.0;
  return std::max(agent.receptor_expr[static_cast<size_t>(receptor_idx)], 0.0);
}

bool agent_participates_in_adsorption(const Agent& agent) {
  return !agent.flags.is_ghost
      && agent.state != PhenoState::DEAD
      && agent.state != PhenoState::SOS_INDUCED;
}

bool agent_eligible_for_induction(const Agent& agent) {
  return !agent.flags.is_ghost
      && agent.state != PhenoState::DEAD
      && agent.state != PhenoState::SOS_INDUCED
      && agent.flags.has_inducible_prophage
      && !agent.flags.prophage_induced;
}

Real hill_hazard_channel(Real x, Real k_half, Real k_max, Real hill_n) {
  if (x <= 0.0 || k_max <= 0.0 || hill_n <= 0.0) return 0.0;
  if (k_half <= 0.0) return k_max;
  const Real ratio = k_half / x;
  const Real denom = 1.0 + std::pow(ratio, hill_n);
  return (std::isfinite(denom) && denom > 0.0) ? (k_max / denom) : 0.0;
}

}  // namespace

ProphageHazardBreakdown evaluate_prophage_hazard_breakdown(
    Real theta_nuc, Real ros_rate_per_s, Real d_exo,
    const ProphageConfig& cfg) {
  ProphageHazardBreakdown out;
  const Real clamped_theta = std::max(theta_nuc, 0.0);
  const Real clamped_ros = std::max(ros_rate_per_s, 0.0);
  const Real clamped_exo = std::max(d_exo, 0.0);
  out.theta_nuc = clamped_theta;
  out.h_spontaneous = std::max(cfg.k_spont, 0.0);
  out.h_nuclease = hill_hazard_channel(
      clamped_theta, cfg.K_occ_nuclease, cfg.k_max_damage, cfg.hill_n);
  out.h_ros = std::max(cfg.ros_hazard_scale, 0.0) * clamped_ros;
  out.h_exogenous = hill_hazard_channel(
      clamped_exo, cfg.K_damage, cfg.k_max_damage, cfg.hill_n);
  return out;
}

Real prophage_hill_induction_hazard(Real damage_signal,
                                    const ProphageConfig& cfg) {
  return evaluate_prophage_hazard_breakdown(0.0, 0.0, damage_signal, cfg).total();
}

Int prophage_adsorption_receptor_index(const ProphageConfig& cfg) {
  if (cfg.adsorption_receptor.empty() || cfg.adsorption_receptor == "none") {
    return -1;
  }
  const auto receptor = receptor_type_from_name(cfg.adsorption_receptor);
  if (!receptor.has_value()) return -1;
  return static_cast<Int>(to_underlying(*receptor));
}

FixProphage::FixProphage(Simulation& sim, const ProphageConfig& cfg)
    : Fix("prophage", sim), cfg_(cfg) {}

void FixProphage::init() { /* no-op: configuration is read at construction */ }

ProphageHazardBreakdown FixProphage::compute_hazard_breakdown(
    const Agent& agent, Int agent_index) const {
  Real theta_nuc = 0.0;
  if (cfg_.nuclease_damage_weight > 0.0) {
    const auto& rcfg = sim_.config().fixes.receptor;
    for (const ReceptorType target : species::BACTERIOCIN_RECEPTOR_TARGETS) {
      const Real conc = sim_.qssa().sampled_nuclease_conc(agent_index, target);
      if (conc <= 0.0) continue;
      const ReceptorOccupancyResult occ = compute_competitive_receptor_occupancy(
          sim_, rcfg, agent, target, conc, true);
      theta_nuc += occ.shielded_occupancy;
    }
    theta_nuc *= cfg_.nuclease_damage_weight;
  }

  const Real ros_rate = std::max(sim_.ros_induction_rate(agent), 0.0);
  const Real d_exo = std::max(cfg_.damage_stimulus, 0.0);
  return evaluate_prophage_hazard_breakdown(theta_nuc, ros_rate, d_exo, cfg_);
}

void FixProphage::compute(Real dt) {
  if (!cfg_.enabled || dt <= 0.0) return;

  auto& chem = sim_.chemical_field();
  const Int i_virion = chem.find(species::VIRION);
  if (i_virion < 0) return;

  const Real cell_vol = sim_.domain().cell_volume();
  if (cell_vol <= 0.0) return;

  Int live_owned = 0;
  Int inducible_at_risk_owned = 0;
  for (Agent& a : sim_.agents()) {
    if (a.state != PhenoState::DEAD && !a.flags.is_ghost) {
      Int ix = 0;
      Int iy = 0;
      Int iz = 0;
      sim_.domain().pos_to_grid(a.x, ix, iy, iz);
      a.grid_cell = sim_.domain().cell_index(ix, iy, iz);
      ++live_owned;
      if (agent_eligible_for_induction(a)) {
        ++inducible_at_risk_owned;
      }
    }
  }
  sim_.step_events().prophage_bacterium_seconds +=
      static_cast<Real>(live_owned) * dt;
  sim_.step_events().prophage_inducible_bacterium_seconds +=
      static_cast<Real>(inducible_at_risk_owned) * dt;

  // Phase 1: Complete pending latent lysis for previously induced lysogens.
  resolve_latent_lysis(i_virion, cell_vol, dt);

  // Phase 2: Spontaneous + DNA-damage Hill prophage induction.
  run_hill_induction(i_virion, cell_vol, dt);

  // Phase 3: Virion decay/washout, receptor-mediated adsorption, superinfection
  // immunity, lysogenic conversion, and lytic infection.
  run_virion_adsorption_and_decay(i_virion, cell_vol, dt);

  chem.mark_host_reac_dirty(i_virion);
  sim_.step_events().refresh_prophage_daily_rate();
}

void FixProphage::resolve_latent_lysis(Int i_virion, Real cell_vol, Real dt) {
  for (Agent& a : sim_.agents()) {
    if (a.flags.is_ghost || a.state == PhenoState::DEAD) continue;
    if (!a.flags.prophage_induced) continue;

    a.timers.prophage_lysis_timer -= dt;
    if (a.timers.prophage_lysis_timer <= 0.0) {
      lyse_induced_agent(a, i_virion, cell_vol, dt);
    }
  }
}

void FixProphage::run_hill_induction(Int i_virion, Real cell_vol, Real dt) {
  auto& agents = sim_.agents();
  const Int n = agents.size();
  if (n <= 0) return;

  std::vector<ProphageHazardBreakdown> breakdowns(static_cast<size_t>(n));
  std::vector theta_nuc(static_cast<size_t>(n), 0.0);
  std::vector h_ros(static_cast<size_t>(n), 0.0);
  std::vector h_exo(static_cast<size_t>(n), 0.0);
  #ifdef GUTIBM_OPENMP
  #pragma omp parallel for schedule(static)
  #endif
  for (Int i = 0; i < n; ++i) {
    const Agent& a = agents[i];
    if (!agent_eligible_for_induction(a)) continue;
    const ProphageHazardBreakdown bd = compute_hazard_breakdown(a, i);
    const auto idx = static_cast<size_t>(i);
    breakdowns[idx] = bd;
    theta_nuc[idx] = bd.theta_nuc;
    h_ros[idx] = bd.h_ros;
    h_exo[idx] = bd.h_exogenous;
  }

  std::vector induction_probs(static_cast<size_t>(n), 0.0);
  bool gpu_ok = false;
  if (sim_.gpu_active()) {
    sim_.agents_gpu().sync_from_host(agents);
    gpu_ok = gpu_compute_prophage_induction_probs(
        sim_.agents_gpu(), theta_nuc, h_ros, h_exo, cfg_, dt, induction_probs);
  }

  if (!gpu_ok) {
    #ifdef GUTIBM_OPENMP
    #pragma omp parallel for schedule(static)
    #endif
    for (Int i = 0; i < n; ++i) {
      if (const Agent& a = agents[i]; !agent_eligible_for_induction(a)) continue;
      const Real h = breakdowns[static_cast<size_t>(i)].total();
      const Real p = h > 0.0 ? -std::expm1(-h * dt) : 0.0;
      induction_probs[static_cast<size_t>(i)] = std::clamp(p, 0.0, 1.0);
    }
  }

  auto& rng = sim_.rng();
  auto& ev = sim_.step_events();
  for (Int i = 0; i < n; ++i) {
    Agent& a = agents[i];
    if (!agent_eligible_for_induction(a)) continue;
    const auto idx = static_cast<size_t>(i);
    const ProphageHazardBreakdown& bd = breakdowns[idx];
    ev.prophage_spontaneous_expected_events += bd.h_spontaneous * dt;
    ev.prophage_nuclease_expected_events += bd.h_nuclease * dt;
    ev.prophage_ros_expected_events += bd.h_ros * dt;
    ev.prophage_exogenous_expected_events += bd.h_exogenous * dt;

    const Real p_ind = induction_probs[idx];
    if (p_ind > 0.0 && rng.bernoulli(p_ind)) {
      ev.prophage_inductions++;
      if (cfg_.lysis_delay_s <= 0.0) {
        lyse_induced_agent(a, i_virion, cell_vol, dt);
      } else {
        a.flags.prophage_induced = true;
        a.timers.prophage_lysis_timer = cfg_.lysis_delay_s;
      }
    }
  }
}

void FixProphage::run_virion_adsorption_and_decay(Int i_virion, Real cell_vol,
                                                  Real dt) {
  auto& agents = sim_.agents();
  auto& chem = sim_.chemical_field();
  const auto& domain = sim_.domain();
  const auto& advection = sim_.advection();
  const Int n = agents.size();
  const Int ncells = chem.ncells();

  std::vector infect_probs(static_cast<size_t>(n), 0.0);
  double total_decayed = 0.0;
  double total_adsorbed = 0.0;

  bool gpu_ok = false;
  if (sim_.gpu_active()) {
    sim_.agents_gpu().sync_from_host(agents);
    gpu_ok = gpu_compute_prophage_adsorption(
        sim_.agents_gpu(), agents, sim_.chem_gpu(), chem, domain, advection,
        cfg_, i_virion, dt, infect_probs, total_decayed, total_adsorbed);
  }

  if (!gpu_ok) {
    const Int receptor_idx = prophage_adsorption_receptor_index(cfg_);
    std::vector cell_adsorption_rate(static_cast<size_t>(ncells), Real{0.0});
    std::vector cell_adsorb_factor(static_cast<size_t>(ncells), Real{0.0});

    if (cfg_.k_adsorb > 0.0) {
      for (Int i = 0; i < n; ++i) {
        const Agent& a = agents[i];
        if (!agent_participates_in_adsorption(a)) continue;
        const Int cell = map_agent_cell_to_storage(chem, domain, a.grid_cell);
        if (cell < 0) continue;
        const Real expr = agent_adsorption_expression(a, receptor_idx);
        cell_adsorption_rate[static_cast<size_t>(cell)] +=
            cfg_.k_adsorb * expr / cell_vol;
      }
      if (!chem.slab_mode() && domain.nprocs() > 1) {
        chem.sum_values_across_ranks(cell_adsorption_rate);
      }
    }

    const Int owned_x_begin = chem.slab_mode()
        ? chem.owned_storage_x_begin() : domain.local_grid_x_begin();
    const Int owned_x_end = chem.slab_mode()
        ? chem.owned_storage_x_end() : domain.local_grid_x_end();
    const Int loop_x_begin = chem.slab_mode() ? owned_x_begin : 0;
    const Int loop_x_end = chem.slab_mode() ? owned_x_end : domain.nx();
    const Int storage_nx = chem.slab_mode() ? chem.storage_nx() : domain.nx();
    const Int ny = chem.global_ny();
    const Int nz = chem.global_nz();
    auto& virion_conc = chem.mutable_species_concentration(i_virion);

    for (Int iz = 0; iz < nz; ++iz) {
      const Real z_center =
          domain.lo()[2] + (static_cast<Real>(iz) + 0.5) * domain.dx_z();
      const Real washout = cfg_.virion_washout_scale > 0.0
          ? cfg_.virion_washout_scale * advection.washout_rate(z_center)
          : 0.0;
      const Real k_decay = std::max(cfg_.k_virion_decay, 0.0) + washout;

      for (Int iy = 0; iy < ny; ++iy) {
        const Int row_base = iz * (storage_nx * ny) + iy * storage_nx;
        for (Int ix = loop_x_begin; ix < loop_x_end; ++ix) {
          const Int cell = row_base + ix;
          const auto idx = static_cast<size_t>(cell);
          const Real conc_old = std::max(virion_conc[idx], Real{0.0});
          if (conc_old <= 0.0) {
            virion_conc[idx] = 0.0;
            continue;
          }

          const Real a_total = cell_adsorption_rate[idx];
          const Real lambda = k_decay + a_total;
          if (lambda <= 0.0) continue;

          const Real conc_new = conc_old * std::exp(-lambda * dt);
          const Real removed_conc = std::max(conc_old - conc_new, Real{0.0});
          const Real removed_virions = removed_conc * cell_vol;
          const Real decayed = removed_virions * (k_decay / lambda);
          const Real adsorbed = removed_virions * (a_total / lambda);

          virion_conc[idx] = conc_new;
          cell_adsorb_factor[idx] = removed_virions / lambda;
          if (ix >= owned_x_begin && ix < owned_x_end) {
            total_decayed += decayed;
            total_adsorbed += adsorbed;
          }
        }
      }
    }

    if (sim_.gpu_active()) {
      sim_.chem_gpu().sync_species_concentrations_to_device(chem, i_virion);
    }

    if (cfg_.k_adsorb > 0.0) {
      #ifdef GUTIBM_OPENMP
      #pragma omp parallel for schedule(static)
      #endif
      for (Int i = 0; i < n; ++i) {
        const Agent& a = agents[i];
        if (!agent_participates_in_adsorption(a)
            || a.flags.has_prophage_immunity) {
          continue;
        }
        const Int cell = map_agent_cell_to_storage(chem, domain, a.grid_cell);
        if (cell < 0) continue;
        const Real factor = cell_adsorb_factor[static_cast<size_t>(cell)];
        if (factor <= 0.0) continue;
        const Real expr = agent_adsorption_expression(a, receptor_idx);
        const Real v_adsorbed = (cfg_.k_adsorb * expr / cell_vol) * factor;
        const Real p = v_adsorbed > 0.0 ? -std::expm1(-v_adsorbed) : 0.0;
        infect_probs[static_cast<size_t>(i)] = std::clamp(p, 0.0, 1.0);
      }
    }
  }

  sim_.step_events().virions_decayed += total_decayed;
  sim_.step_events().virions_adsorbed += total_adsorbed;

  auto& rng = sim_.rng();
  for (Int i = 0; i < n; ++i) {
    Agent& a = agents[i];
    if (!agent_participates_in_adsorption(a) || a.flags.has_prophage_immunity) {
      continue;
    }
    const Real p_inf = infect_probs[static_cast<size_t>(i)];
    if (p_inf > 0.0 && rng.bernoulli(p_inf)) {
      const bool lysogenize = cfg_.p_lysogeny > 0.0
          && (cfg_.p_lysogeny >= 1.0 || rng.bernoulli(cfg_.p_lysogeny));
      if (lysogenize) {
        a.flags.has_prophage_immunity = true;
        a.flags.has_inducible_prophage = true;
        sim_.step_events().prophage_lysogen_conversions++;
      } else {
        record_lytic_kill(a, i_virion, cell_vol, dt);
      }
    }
  }
}

void FixProphage::lyse_induced_agent(Agent& agent, Int i_virion, Real cell_vol,
                                     Real dt) {
  auto& chem = sim_.chemical_field();
  release_phage_lysis_toxin_bursts(sim_, agent);
  if (cfg_.virion_burst_size > 0.0) {
    const Int cell =
        map_agent_cell_to_storage(chem, sim_.domain(), agent.grid_cell);
    if (cell >= 0) {
      chem.reac(i_virion, cell) += cfg_.virion_burst_size / (cell_vol * dt);
      sim_.step_events().virions_released += cfg_.virion_burst_size;
    }
  }

  agent.state = PhenoState::DEAD;
  agent.flags.prophage_induced = false;
  agent.timers.prophage_lysis_timer = -1.0;
  sim_.step_events().mortality_lysis++;

  if (sim_.provenance_enabled()) {
    KillProvenanceEvent event;
    event.victim_id = agent.identity.tag;
    event.position = agent.x;
    event.strain = agent.identity.type;
    event.cause = ProvenanceCause::LYSIS;
    sim_.record_kill_provenance(event);
  }
  sim_.lineage_tracker().record_lysis(agent.identity.tag, agent.x,
                                      agent.genome.lineage_id);
}

void FixProphage::record_lytic_kill(Agent& agent, Int i_virion, Real cell_vol,
                                    Real dt) {
  auto& chem = sim_.chemical_field();
  release_phage_lysis_toxin_bursts(sim_, agent);
  if (cfg_.virion_burst_size > 0.0) {
    const Int cell =
        map_agent_cell_to_storage(chem, sim_.domain(), agent.grid_cell);
    if (cell >= 0) {
      chem.reac(i_virion, cell) += cfg_.virion_burst_size / (cell_vol * dt);
      sim_.step_events().virions_released += cfg_.virion_burst_size;
    }
  }

  agent.state = PhenoState::DEAD;
  sim_.step_events().prophage_lytic_kills++;

  if (sim_.provenance_enabled()) {
    KillProvenanceEvent event;
    event.victim_id = agent.identity.tag;
    event.position = agent.x;
    event.strain = agent.identity.type;
    event.cause = ProvenanceCause::PROPHAGE_LYTIC;
    sim_.record_kill_provenance(event);
  }
}

Real FixProphage::total_virions_in_field(const Simulation& sim) {
  const auto& chem = sim.chemical_field();
  const Int i_virion = chem.find(species::VIRION);
  if (i_virion < 0) return 0.0;

  const auto& domain = sim.domain();
  const Real cell_vol = domain.cell_volume();
  const Int x_begin = chem.slab_mode()
      ? chem.owned_storage_x_begin() : domain.local_grid_x_begin();
  const Int x_end = chem.slab_mode()
      ? chem.owned_storage_x_end() : domain.local_grid_x_end();
  const Int storage_nx = chem.slab_mode() ? chem.storage_nx() : domain.nx();
  const Int ny = chem.global_ny();
  const Int nz = chem.global_nz();

  Real local_sum = 0.0;
  for (Int iz = 0; iz < nz; ++iz) {
    for (Int iy = 0; iy < ny; ++iy) {
      for (Int ix = x_begin; ix < x_end; ++ix) {
        const Int cell = iz * (storage_nx * ny) + iy * storage_nx + ix;
        local_sum += chem.conc(i_virion, cell) * cell_vol;
      }
    }
  }

  Real global_sum = local_sum;
#ifdef GUTIBM_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (initialized != 0 && finalized == 0 && domain.nprocs() > 1) {
    MPI_Allreduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  return global_sum;
}

}  // namespace gutibm
