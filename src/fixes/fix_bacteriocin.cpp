/* -----------------------------------------------------------------------
   GutIBM – Bacteriocin fix implementation
   ----------------------------------------------------------------------- */

#include "fix_bacteriocin.h"
#include "fix_receptor.h"
#include "simulation.h"
#include "species_names.h"
#include "qssa_solver.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <string_view>

namespace gutibm {

namespace {

constexpr Real k_ln2 = std::numbers::ln2;
constexpr Real k_phage_lysis_delay_s = 60.0;

bool fix_active(const SimulationConfig& cfg, std::string_view name) {
  if (std::ranges::find(cfg.disabled_fixes, name)
      != cfg.disabled_fixes.end()) {
    return false;
  }
  return cfg.enabled_fixes.empty()
      || std::ranges::find(cfg.enabled_fixes, name)
             != cfg.enabled_fixes.end();
}

bool explicit_prophage_fix_active(const SimulationConfig& cfg) {
  return cfg.prophage.enabled && fix_active(cfg, "prophage");
}

void append_lysis_toxin_bursts(Simulation& sim, const Agent& agent,
                               Real creation_time, bool phage_only,
                               const BacteriocinConfig& cfg) {
  const bool use_global_colicin_d =
      (cfg.D_free_colicin_explicit
       || cfg.D_free_colicin != kDefaultColicinFreeDiffCoeff)
      && sim.config().plasmid_overrides.empty();

  for (const auto& bi : agent.genome.bi_loci) {
    if (bi.release_mode == ReleaseMode::CONTINUOUS) continue;
    if (phage_only && bi.release_mode != ReleaseMode::PHAGE_LYSIS) continue;
    if (bi.molecular_weight < 10000.0) continue;

    ToxinBurstSource burst;
    burst.pos = agent.x;
    burst.params.diff_coeff =
        use_global_colicin_d ? cfg.D_free_colicin : bi.diff_coeff;
    burst.params.retardation = bi.retardation;
    burst.params.pI = bi.pI;
    const Real inventory = bi.burst_size / AVOGADRO;
    // Keep release_tau and source_rate = inventory / release_tau unchanged even
    // when dilution coupling is enabled: QSSA evaluates C(x, t) from the
    // screened steady-state Green's function with Q(t) = (M0/tau) exp(-age/tau),
    // so the domain- and time-integrated bulk dose equals
    //   int_0^inf int_V C dV dt = (int_0^inf Q(t) dt) / k_eff = M0 / (k_prot + D),
    // matching the exact well-mixed chemostat mass balance without discarding
    // unreleased burst inventory or breaking burst_release_tau invariance.
    burst.params.source_rate = inventory / cfg.burst_release_tau;
    burst.creation_time = creation_time;
    burst.release_tau = cfg.burst_release_tau;
    burst.is_nuclease = bi.is_nuclease;
    burst.target = bi.target;
    Real decay_rate = (sim.config().chem_env.protease.enabled
                       && bi.protease_half_life > 0.0)
        ? k_ln2 / bi.protease_half_life
        : 0.0;
    if (cfg.couple_dilution_washout
        && sim.config().culture_dilution_rate > 0.0) {
      decay_rate += sim.config().culture_dilution_rate;
    }
    burst.params.decay_rate = decay_rate;
    sim.add_toxin_burst(burst);
  }
}

}  // namespace

ExogenousToxinBackground evaluate_exogenous_bacteriocin_background(
    const BacteriocinConfig& cfg,
    Real current_time,
    Real culture_dilution_rate) {
  ExogenousToxinBackground bg;
  if (cfg.exogenous_conc.empty()) {
    return bg;
  }

  Real k_exo_eff = std::max(0.0, cfg.exogenous_decay_rate);
  if (cfg.couple_dilution_washout && culture_dilution_rate > 0.0) {
    k_exo_eff += culture_dilution_rate;
  }
  const Real decay_factor = (k_exo_eff > 0.0 && current_time > 0.0)
      ? std::exp(-k_exo_eff * current_time)
      : 1.0;

  for (const auto& [name, conc0] : cfg.exogenous_conc) {
    if (conc0 <= 0.0) continue;
    const PlasmidEntry* entry = PlasmidLibrary::find(name);
    if (entry == nullptr) continue;

    const Real conc = conc0 * decay_factor;
    if (conc <= 0.0) continue;

    const Int slot = exogenous_receptor_slot(entry->cluster.target);
    if (slot < 0 || slot >= 4) continue;
    const auto slot_idx = static_cast<size_t>(slot);
    bg.per_receptor[slot_idx] += conc;
    if (entry->cluster.is_nuclease) {
      bg.per_receptor_nuclease[slot_idx] += conc;
    }
    bg.total_lumped += conc;
    bg.any_nonzero = true;
    if (entry->cluster.target == ReceptorType::CirA) {
      if (entry->cluster.molecular_weight < 10000.0) {
        bg.cira_has_microcin = true;
      } else {
        bg.cira_has_colicin = true;
      }
    }
  }
  return bg;
}

void release_phage_lysis_toxin_bursts(Simulation& sim, const Agent& agent) {
  if (!fix_active(sim.config(), "bacteriocin")) return;
  append_lysis_toxin_bursts(sim, agent, sim.time(), true,
                            sim.config().fixes.bacteriocin);
}

FixBacteriocin::FixBacteriocin(Simulation& sim, const BacteriocinConfig& cfg)
    : Fix("bacteriocin", sim), cfg_(cfg) {}

void FixBacteriocin::init() { /* no-op: configuration is read at construction */ }

bool FixBacteriocin::has_release_mode(const Agent& agent, ReleaseMode mode) const {
  return std::ranges::any_of(agent.genome.bi_loci,
                             [mode](const BICluster& bi) { return bi.release_mode == mode; });
}

void FixBacteriocin::compute(Real dt) {
  auto& agents = sim_.agents();

  for (Int agent_index = 0; agent_index < agents.size(); ++agent_index) {
    Agent& a = agents[agent_index];
    // Ghosts participate in neighbor reads but biological state transitions
    // and event counters belong only to the owning rank.
    if (a.state == PhenoState::DEAD || a.flags.is_ghost) continue;
    if (a.genome.bi_loci.empty()) continue;

    if (has_release_mode(a, ReleaseMode::SOS_LYSIS)) {
      check_sos_induction(a, dt, agent_index);
    }

    bool has_continuous = false;
    for (const auto& bi : a.genome.bi_loci) {
      if (bi.release_mode == ReleaseMode::PHAGE_LYSIS) {
        check_phage_induction(a, bi, dt);
      } else if (bi.release_mode == ReleaseMode::CONTINUOUS) {
        has_continuous = true;
      }
    }
    if (has_continuous) {
      apply_microcin_secretion(a, dt);
    }
  }
}

void FixBacteriocin::post_step(Real dt) { // NOLINT(readability-make-member-function-const)
  auto& agents = sim_.agents();

  for (Agent& a : agents) {
    if (a.state == PhenoState::SOS_INDUCED && !a.flags.is_ghost) {
      a.timers.sos_timer -= dt;
      if (a.timers.sos_timer <= 0.0) {
        lyse_agent(a);
      }
    }
  }
}

void FixBacteriocin::apply_microcin_secretion(Agent& agent, Real /*dt*/) const {
  if (agent.state != PhenoState::NORMAL) return;
  if (agent.flags.microcin_penalty_applied) return;

  agent.mu_max *= (1.0 - cfg_.microcin_mu_penalty);
  agent.flags.microcin_penalty_applied = true;
}

void FixBacteriocin::check_sos_induction(Agent& agent, Real dt,
                                         Int agent_index) {
  if (agent.state == PhenoState::SOS_INDUCED) return;

  const Real bio_dt = sim_.config().time.bio_dt;
  const Real basal_rate = cfg_.sos_basal_rate;
  Real post_division_rate = 0.0;
  const bool forced_division_induction =
      agent.flags.just_divided && bio_dt > 0.0 && cfg_.sos_lysis_prob >= 1.0;
  if (agent.flags.just_divided && bio_dt > 0.0 && cfg_.sos_lysis_prob > 0.0) {
    if (cfg_.sos_lysis_prob < 1.0) {
      // Both post-division cells carry just_divided = true. Symmetric daughter
      // hazard -0.5 * log1p(-p) / bio_dt gives per-daughter probability
      // 1 - sqrt(1 - p) over dt = bio_dt, so P(>= 1 event in pair) == p.
      post_division_rate = -0.5 * std::log1p(-cfg_.sos_lysis_prob) / bio_dt;
    } else {
      constexpr Real kSaturatedComplement = 1.0e-16;
      post_division_rate = -0.5 * std::log(kSaturatedComplement) / bio_dt;
    }
  }
  const Real nuclease_rate = nuclease_cross_induction_rate(agent, agent_index);
  // Funded metabolism commits respiratory oxygen in post_chemistry, while
  // this fix runs during biology; funded ROS therefore intentionally uses the
  // previous step's committed rate.
  const Real ros_rate = std::max(sim_.ros_induction_rate(agent), 0.0);
  auto& ev = sim_.step_events();
  ev.sos_basal_rate += basal_rate;
  ev.sos_post_division_rate += post_division_rate;
  ev.sos_nuclease_cross_induction_rate += nuclease_rate;
  ev.sos_ros_rate += ros_rate;

  Real growth_gate = 1.0;
  if (cfg_.sos_growth_gate_exponent > 0.0) {
    const Real growth_fraction = std::clamp(
        agent.mu_realized / std::max(agent.mu_max, 1.0e-12), 0.0, 1.0);
    growth_gate = std::pow(growth_fraction, cfg_.sos_growth_gate_exponent);
  }

  const Real gated_basal = basal_rate * growth_gate;
  const Real gated_post_div = post_division_rate * growth_gate;
  const Real gated_nuclease = nuclease_rate * growth_gate;
  const Real gated_ros = ros_rate * growth_gate;
  const Real rate_total =
      gated_basal + gated_post_div + gated_nuclease + gated_ros;

  ev.sos_eligible_bacterium_seconds += dt;
  ev.sos_basal_expected_events += gated_basal * dt;
  ev.sos_post_division_expected_events += gated_post_div * dt;
  ev.sos_nuclease_cross_expected_events += gated_nuclease * dt;
  ev.sos_ros_expected_events += gated_ros * dt;

  const Real p_sos = forced_division_induction
      ? 1.0
      : 1.0 - std::exp(-rate_total * dt);

  if (sim_.rng().bernoulli(p_sos)) {
    agent.state     = PhenoState::SOS_INDUCED;
    Real delay = cfg_.sos_lysis_delay_mean_s;
    if (cfg_.sos_lysis_delay_cv > 0.0) {
      const Real cv2 = cfg_.sos_lysis_delay_cv * cfg_.sos_lysis_delay_cv;
      const Real sigma2 = std::log1p(cv2);
      const Real sigma = std::sqrt(sigma2);
      const Real median = cfg_.sos_lysis_delay_mean_s * std::exp(-0.5 * sigma2);
      delay = median * std::exp(sigma * sim_.rng().gaussian(0.0, 1.0));
    }
    agent.timers.sos_timer = delay;
    sim_.step_events().sos_inductions++;
  }
}

Real FixBacteriocin::nuclease_cross_induction_rate(
    const Agent& agent, Int agent_index) const {
  if (cfg_.sos_cross_induction_rate_per_occ <= 0.0) return 0.0;
  Real rate = 0.0;
  const auto& rcfg = sim_.config().fixes.receptor;
  for (const ReceptorType target :
       species::BACTERIOCIN_RECEPTOR_TARGETS) {
    const Real conc = sim_.qssa().sampled_nuclease_conc(agent_index, target);
    if (conc <= 0.0) continue;
    const ReceptorOccupancyResult occ = compute_competitive_receptor_occupancy(
        sim_, rcfg, agent, target, conc, false);
    rate += cfg_.sos_cross_induction_rate_per_occ * occ.shielded_occupancy;
  }
  return rate;
}

void FixBacteriocin::check_phage_induction(Agent& agent, const BICluster& bi, Real dt) {
  if (agent.state == PhenoState::SOS_INDUCED) return;
  if (bi.phage_induction_rate <= 0.0) return;
  // When the explicit temperate-prophage module is active, lysogeny is
  // represented explicitly and only active inducible lysogens can release
  // through that pathway.  Suppress the independent plasmid-local hazard for
  // every carrier in that configuration; it remains the fallback for
  // non-explicit-prophage setups.
  if (explicit_prophage_fix_active(sim_.config())) {
    return;
  }

  const Real gen_time = (agent.mu_realized > 0.0)
      ? k_ln2 / agent.mu_realized : 1.0e6;
  const Real rate_per_s = bi.phage_induction_rate / gen_time;
  const Real p_induction = 1.0 - std::exp(-rate_per_s * dt);

  if (sim_.rng().bernoulli(p_induction)) {
    agent.state     = PhenoState::SOS_INDUCED;
    agent.timers.sos_timer = k_phage_lysis_delay_s;
    sim_.step_events().phage_inductions++;
  }
}

void FixBacteriocin::lyse_agent(Agent& agent) {
  append_lysis_toxin_bursts(sim_, agent, sim_.time(), false, cfg_);

  agent.state = PhenoState::DEAD;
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

}  // namespace gutibm
