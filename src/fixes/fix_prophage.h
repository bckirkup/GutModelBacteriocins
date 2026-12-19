/* -----------------------------------------------------------------------
   GutIBM – Temperate prophage dynamics (Spec 14, GAP-10)

   Implements:
     - Separate genomic prophage carriage (superinfection immunity, including
       cryptic/defective remnants) vs active inducibility
       (docs/SPEC14_PRIOR_REVIEW.md §3).
     - Spontaneous + DNA-damage Hill induction hazard:
         h_ind(D) = k_spont + k_max_damage * (D^hill_n / (K_damage^hill_n + D^hill_n))
       driven by local nuclease colicin exposure (e.g., ColE2 DNase),
       ROS induction signal, and explicit exogenous damage_stimulus.
     - Explicit free virion field (species::VIRION) with implicit diffusion,
       mucus advective washout + decay, receptor-mediated adsorption,
       repressor-mediated superinfection immunity, and lysogenic conversion
       vs lytic infection with exact cell and virion conservation closure.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_FIX_PROPHAGE_H
#define GUTIBM_FIX_PROPHAGE_H

#include "agent.h"
#include "fix.h"
#include "types.h"
#include <string>

namespace gutibm {

struct ProphageConfig {
  bool enabled = false;  // default-off for bitwise backward parity

  // Separate genomic prophage carriage vs active inducible subset
  // (docs/SPEC14_PRIOR_REVIEW.md §3):
  //   P(has_prophage_immunity)  = lysogen_prevalence_init
  //   P(has_inducible_prophage) = lysogen_prevalence_init * active_inducible_fraction
  Real lysogen_prevalence_init = 0.8;
  Real active_inducible_fraction = 0.375;

  // Spontaneous + DNA-damage / SOS induction hazard per active lysogen (all 4
  // channels strictly in 1/s):
  //   h_spontaneous = k_spont
  //   h_nuclease    = k_max_damage * Hill(theta_nuc; K_occ_nuclease, hill_n)
  //   h_ros         = ros_hazard_scale * max(ros_induction_rate, 0)
  //   h_exogenous   = k_max_damage * Hill(damage_stimulus; K_damage, hill_n)
  Real k_spont = 1.2e-7;         // spontaneous induction hazard (1/s)
  Real k_max_damage = 1.0e-3;    // max Hill DNA-damage induction hazard (1/s)
  Real K_damage = 1.0e-6;        // dimensionless Hill half-saturation for exogenous damage_stimulus
  Real K_occ_nuclease = 0.50;    // dimensionless Hill half-saturation for nuclease occupancy theta_nuc
  Real hill_n = 2.0;             // Hill cooperativity exponent

  // Channel weights / scales:
  Real damage_stimulus = 0.0;         // dimensionless exogenous stress test driver
  Real nuclease_damage_weight = 1.0;  // dimensionless multiplier on summed shielded nuclease occupancy
  Real ros_hazard_scale = 1.0;        // dimensionless multiplier on ROS linear hazard (1/s)

  // Latent lysis delay after induction (s); 0.0 = immediate lysis in step
  Real lysis_delay_s = 0.0;

  // Virion burst, transport, decay/washout, and receptor-mediated adsorption
  Real virion_burst_size = 12.1;      // De Paepe et al. (2016) gut burst size
  Real D_virion = 4.0e-12;            // ~50-100 nm phage Stokes-Einstein in mucus (m^2/s)
  Real virion_retardation = 1.0;      // mucin retardation factor (>= 1.0)
  Real k_virion_decay = 1.0e-4;       // first-order virion decay (1/s)
  Real virion_washout_scale = 1.0;    // coupling to AdvectionField::washout_rate(z)
  Real k_adsorb = 1.0e-15;            // adsorption constant (m^3/s per cell at expr=1)
  Real p_lysogeny = 0.19;             // De Paepe et al. (2016) lysogenization probability
  std::string adsorption_receptor = "none";  // "none" (constitutive) or ReceptorType name
};

// Dimensionally homogeneous four-channel prophage induction hazard breakdown (1/s).
struct ProphageHazardBreakdown {
  Real theta_nuc = 0.0;      // dimensionless weighted shielded nuclease occupancy
  Real h_spontaneous = 0.0;  // 1/s
  Real h_nuclease = 0.0;     // 1/s
  Real h_ros = 0.0;          // 1/s
  Real h_exogenous = 0.0;    // 1/s

  [[nodiscard]] Real total() const {
    return h_spontaneous + h_nuclease + h_ros + h_exogenous;
  }
};

// Pure four-channel induction hazard evaluation (1/s) for unit tests and CPU/GPU parity.
[[nodiscard]] ProphageHazardBreakdown evaluate_prophage_hazard_breakdown(
    Real theta_nuc, Real ros_rate_per_s, Real d_exo,
    const ProphageConfig& cfg);

// Pure exogenous Hill induction hazard evaluation (1/s) for unit tests.
[[nodiscard]] Real prophage_hill_induction_hazard(Real damage_signal,
                                                  const ProphageConfig& cfg);

// Resolve configured adsorption receptor index (-1 for constitutive "none").
[[nodiscard]] Int prophage_adsorption_receptor_index(
    const ProphageConfig& cfg);

class FixProphage : public Fix {
 public:
  FixProphage(Simulation& sim, const ProphageConfig& cfg);

  void init() override;
  void compute(Real dt) override;

  // Compute dimensionally homogeneous four-channel induction hazard breakdown (1/s).
  [[nodiscard]] ProphageHazardBreakdown compute_hazard_breakdown(
      const Agent& agent, Int agent_index) const;

  // Total free virions currently stored across owned voxels of species::VIRION.
  [[nodiscard]] static Real total_virions_in_field(const Simulation& sim);

 private:
  void resolve_latent_lysis(Int i_virion, Real cell_vol, Real dt);
  void run_hill_induction(Int i_virion, Real cell_vol, Real dt);
  void run_virion_adsorption_and_decay(Int i_virion, Real cell_vol, Real dt);
  void lyse_induced_agent(Agent& agent, Int i_virion, Real cell_vol, Real dt);
  void record_lytic_kill(Agent& agent, Int i_virion, Real cell_vol, Real dt);

  ProphageConfig cfg_;
};

}  // namespace gutibm

#endif  // GUTIBM_FIX_PROPHAGE_H
