/* -----------------------------------------------------------------------
   GutIBM – Receptor competitive binding implementation
   ----------------------------------------------------------------------- */

#include "fix_receptor.h"
#include "fix_bacteriocin.h"
#include "species_names.h"
#include "simulation.h"
#include "receptor_gpu.h"
#include <cmath>

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif
#include <algorithm>
#include <vector>
#ifdef GUTIBM_OPENMP
#include <omp.h>
#endif

namespace gutibm {

FixReceptor::FixReceptor(Simulation& sim, const ReceptorConfig& cfg)
    : Fix("receptor", sim), cfg_(cfg),
      active_cira_kill_rate_(cfg.kill_rate_microcin) {}

FixReceptor::CirAExposureClass FixReceptor::cira_exposure_class() const {
  bool colicin_source = false;
  bool microcin_source = false;
  for (const Agent& agent : sim_.agents()) {
    // Continuous secretion sources are excluded by QSSA as soon as the cell
    // is dead or SOS-induced; mirror that activity filter rather than letting
    // a dead microcin producer force the conservative mixed-exposure class.
    if (agent.state == PhenoState::DEAD || agent.state == PhenoState::SOS_INDUCED) {
      continue;
    }
    for (const auto& bi : agent.genome.bi_loci) {
      if (bi.target != ReceptorType::CirA) continue;
      // fix_bacteriocin uses the same 10 kDa threshold to exclude continuous
      // microcins from lysis-burst toxin handling.
      if (bi.molecular_weight < 10000.0) {
        microcin_source = true;
      } else {
        colicin_source = true;
      }
    }
  }
  for (const ToxinBurstSource& burst : sim_.toxin_bursts()) {
    if (burst.target == ReceptorType::CirA) {
      colicin_source = true;
    }
  }
  const ExogenousToxinBackground exo_bg =
      evaluate_exogenous_bacteriocin_background(
          sim_.config().fixes.bacteriocin, sim_.time(),
          sim_.config().culture_dilution_rate);
  colicin_source = colicin_source || exo_bg.cira_has_colicin;
  microcin_source = microcin_source || exo_bg.cira_has_microcin;
#ifdef GUTIBM_MPI
  int initialized = 0;
  int finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  if (initialized != 0 && finalized == 0 && sim_.domain().nprocs() > 1) {
    const int local_flags = (colicin_source ? 1 : 0) | (microcin_source ? 2 : 0);
    int global_flags = local_flags;
    MPI_Allreduce(&local_flags, &global_flags, 1, MPI_INT, MPI_BOR,
                  MPI_COMM_WORLD);
    colicin_source = (global_flags & 1) != 0;
    microcin_source = (global_flags & 2) != 0;
  }
#endif

  if (colicin_source && microcin_source) return CirAExposureClass::Mixed;
  if (colicin_source) return CirAExposureClass::Colicin;
  if (microcin_source) return CirAExposureClass::Microcin;
  return CirAExposureClass::None;
}

void FixReceptor::compute(Real dt) {
  using enum PhenoState;
  auto& agents = sim_.agents();
  auto& rng    = sim_.rng();
  Int n = agents.size();

  std::vector kill_probs(n, 0.0);

  const CirAExposureClass cira_exposure = cira_exposure_class();
  active_cira_kill_rate_ = cira_exposure == CirAExposureClass::Colicin
      ? cfg_.kill_rate_colicin
      : cfg_.kill_rate_microcin;
  // The GPU kernel hard-wires the microcin coefficient slot to CirA.  For a
  // compositionally pure ColIa exposure that slot is nevertheless the correct
  // place to inject the colicin coefficient: no MccV contribution exists in
  // the pooled CirA field, so remapping the slot is exact rather than a mixed
  // exposure approximation.  Mixed/microcin exposures keep cfg_ unchanged.
  ReceptorConfig gpu_cfg = cfg_;
  if (cira_exposure == CirAExposureClass::Colicin) {
    gpu_cfg.kill_rate_microcin = cfg_.kill_rate_colicin;
  }

  const bool has_exogenous_bacteriocin =
      evaluate_exogenous_bacteriocin_background(
          sim_.config().fixes.bacteriocin, sim_.time(),
          sim_.config().culture_dilution_rate).any_nonzero;
  bool gpu_ok = false;
  if (sim_.gpu_active() && !has_exogenous_bacteriocin) {
    auto& ag = sim_.agents_gpu();
    ag.sync_from_host(agents);
    std::vector<double> gpu_probs;
    const ToxinLumping toxin_lumping = sim_.qssa().toxin_lumping()
        ? ToxinLumping::Lumped
        : ToxinLumping::PerReceptor;
    if (gpu_compute_receptor_kill_probs_host_packed(
            ag, agents, sim_.chem_gpu(), sim_.chemical_field(), gpu_cfg,
            toxin_lumping, dt,
            gpu_probs)) {
      for (Int i = 0; i < n; ++i) {
        kill_probs[i] = gpu_probs[static_cast<size_t>(i)];
      }
      gpu_ok = true;
    }
  }

  if (!gpu_ok) {
    #ifdef GUTIBM_OPENMP
    #pragma omp parallel for schedule(static)
    #endif
    for (Int i = 0; i < n; ++i) {
      const Agent& a = agents[i];
      if (a.state == DEAD || a.state == SOS_INDUCED)
        continue;
      kill_probs[i] = compute_kill_prob(a, i, dt);
    }
  }

  // Apply kills serially (RNG is not thread-safe)
  for (Int i = 0; i < n; ++i) {
    Agent& a = agents[i];
    if (a.state == DEAD || a.state == SOS_INDUCED)
      continue;

    if (kill_probs[i] > 0.0 && rng.bernoulli(kill_probs[i])) {
      const KillAssessment assessment = assess_kill(a, i, dt);
      a.state = DEAD;
      sim_.step_events().mortality_colicin++;
      if (sim_.provenance_enabled()) {
        KillProvenanceEvent event;
        event.victim_id = a.identity.tag;
        event.position = a.x;
        event.strain = a.identity.type;
        event.cause = ProvenanceCause::COLICIN;
        event.toxin_concentration = assessment.concentration;
        event.toxin_occupancy = assessment.occupancy;
        event.toxin_hazard = assessment.hazard;
        sim_.record_kill_provenance(event);
      }
    }
  }
}

Real FixReceptor::local_toxin_conc(const Agent& agent, Int agent_index,
                                    const char* species_name) const {
  const auto& chem = sim_.chemical_field();
  Int idx = chem.find(species_name);
  if (idx < 0 || agent.grid_cell < 0) return 0.0;
  if (sim_.qssa().agent_sampling()) {
    return sim_.qssa().sampled_toxin_conc(agent_index, idx);
  }
  return chem.conc_global(idx, agent.grid_cell);
}

Real FixReceptor::compute_kill_prob(const Agent& agent, Int agent_index,
                                    Real dt) const {
  return compute_kill_prob(agent, agent_index, dt, nullptr);
}

FixReceptor::KillAssessment FixReceptor::assess_kill(
    const Agent& agent, Int agent_index, Real dt) const {
  KillAssessment assessment;
  assessment.probability = compute_kill_prob(
      agent, agent_index, dt, &assessment);
  return assessment;
}

Real FixReceptor::compute_kill_prob(const Agent& agent, Int agent_index, Real dt,
                                    KillAssessment* diagnostics) const {
  if (agent.grid_cell < 0) return 0.0;

  const std::array<ReceptorDescriptor, 4> descriptors = {{
      {ReceptorType::BtuB,
       species::bacteriocin_species_for(ReceptorType::BtuB,
                                        sim_.qssa().toxin_lumping()),
       species::B12,
       &ReceptorConfig::kd_colicinE_btuB, &ReceptorConfig::kd_b12_btuB,
       &ReceptorConfig::kill_rate_colicin,
       cfg_.b12_free_fraction / cfg_.corrinoid_analog_kd_ratio, 0},
      {ReceptorType::FepA,
       species::bacteriocin_species_for(ReceptorType::FepA,
                                        sim_.qssa().toxin_lumping()),
       species::FERRIC_ENTEROBACTIN, &ReceptorConfig::kd_colicinB_fepA,
       &ReceptorConfig::kd_enterobactin, &ReceptorConfig::kill_rate_colicin,
       1.0, 1},
      {ReceptorType::CirA,
       species::bacteriocin_species_for(ReceptorType::CirA,
                                        sim_.qssa().toxin_lumping()),
       species::FERRIC_ENTEROBACTIN, &ReceptorConfig::kd_colicinIa_cirA,
       &ReceptorConfig::kd_lin_enterobactin, &ReceptorConfig::kill_rate_microcin,
       cfg_.cirA_linearized_fraction, 2},
      {ReceptorType::FhuA,
       species::bacteriocin_species_for(ReceptorType::FhuA,
                                        sim_.qssa().toxin_lumping()),
       species::FERRICHROME,
       &ReceptorConfig::kd_colicinM_fhuA, &ReceptorConfig::kd_ferrichrome,
       &ReceptorConfig::kill_rate_colicin, 1.0, 3},
  }};

  Real total_kill = 0.0;
  bool any_toxin = false;
  for (const auto& descriptor : descriptors) {
    const Real toxin_concentration =
        local_toxin_conc(agent, agent_index, descriptor.toxin_species);
    if (diagnostics != nullptr) {
      diagnostics->concentration[descriptor.diagnostic_index] =
          toxin_concentration;
    }
    if (toxin_concentration <= 0.0) continue;
    any_toxin = true;
    total_kill += compute_receptor_hazard(
        agent, dt, descriptor, toxin_concentration, diagnostics);
  }
  if (!any_toxin) {
    return 0.0;
  }

  return std::min(1.0 - std::exp(-total_kill), 1.0);
}

Real FixReceptor::compute_receptor_hazard(
    const Agent& agent, Real dt, const ReceptorDescriptor& descriptor,
    Real toxin_concentration, KillAssessment* diagnostics) const {
  const Int receptor_index = to_underlying(descriptor.receptor);
  Real ligand_concentration = 0.0;
  if (descriptor.receptor == ReceptorType::BtuB
      && cfg_.btuB_competitor_conc >= 0.0) {
    ligand_concentration = cfg_.btuB_competitor_conc;
  } else if (const Int ligand_index =
                 sim_.chemical_field().find(descriptor.ligand_species);
             ligand_index >= 0) {
    ligand_concentration =
        sim_.chemical_field().conc_global(ligand_index, agent.grid_cell)
        * descriptor.ligand_scale;
  }
  const Real occupancy = toxin_occupancy(
      toxin_concentration, ligand_concentration, cfg_.*descriptor.kd_toxin,
      cfg_.*descriptor.kd_ligand, agent.receptor_expr[receptor_index],
      agent.genome.toxin_affinity[receptor_index],
      agent.genome.ligand_affinity[receptor_index]);
  Real immunity_factor = 1.0;
  for (const auto& bi : agent.genome.bi_loci) {
    if (bi.target == descriptor.receptor) {
      const Real candidate =
          cfg_.immunity_factor * bi.immunity_binding_affinity;
      immunity_factor = std::min(immunity_factor, candidate);
    }
  }
  const Real kill_rate = descriptor.receptor == ReceptorType::CirA
      ? active_cira_kill_rate_
      : cfg_.*descriptor.kill_rate;
  const Real hazard = kill_rate * occupancy * immunity_factor * dt;
  if (diagnostics != nullptr) {
    diagnostics->occupancy[descriptor.diagnostic_index] = occupancy;
    diagnostics->hazard[descriptor.diagnostic_index] = hazard;
  }
  return hazard;
}

Real FixReceptor::toxin_occupancy(Real tox_conc, Real ligand_conc,
                                   Real kd_tox, Real kd_ligand,
                                   Real receptor_expr,
                                   Real toxin_aff,
                                   Real ligand_aff) const {
  // Partial resistance scales the effective Kd values:
  //   - Low toxin_aff  → higher effective Kd_tox (toxin binds worse)
  //   - Low ligand_aff → higher effective Kd_ligand (ligand binds worse)
  Real eff_kd_tox    = kd_tox    / std::max(toxin_aff,  1.0e-6);
  Real eff_kd_ligand = kd_ligand / std::max(ligand_aff, 1.0e-6);

  // Competitive binding: Michaelis-Menten with competitive inhibition
  Real competitive_factor = 1.0 + ligand_conc / eff_kd_ligand;
  Real apparent_kd = eff_kd_tox * competitive_factor;

  // Occupancy = receptor_expr * [Tox] / (Kd_app + [Tox])
  return receptor_expr * tox_conc / (apparent_kd + tox_conc);
}

}  // namespace gutibm
