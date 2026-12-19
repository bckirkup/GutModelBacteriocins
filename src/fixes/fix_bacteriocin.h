/* -----------------------------------------------------------------------
   GutIBM – Stochastic SOS-mediated lysis and bacteriocin release
   
   Colicin release:
     - SOS-mediated suicide: 1% probability per division event
     - Upon lysis, cell releases a burst of toxin
     - Modeled as an instantaneous point source for QSSA
   
   Microcin secretion:
     - Continuous secretion with a static mu_max penalty (2–5%)
     - No cell lysis required
   
   pI-dependent diffusion:
     - Basic toxins (pI > 8.5): high retardation → Lethal Core
     - Acidic toxins (pI < 6.0): low retardation → Lethal Halo
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_FIX_BACTERIOCIN_H
#define GUTIBM_FIX_BACTERIOCIN_H

#include "fix.h"
#include "agent.h"
#include "plasmid.h"
#include "qssa_solver.h"

#include <functional>
#include <map>
#include <string>

namespace gutibm {

struct BacteriocinConfig {
  // Per-division probability p in [0, 1] that >= 1 SOS induction event occurs
  // across the post-division daughter pair when non-division hazards are zero
  // (each daughter uses hazard -0.5 * log1p(-p) / bio_dt, giving p_daughter = 1 - sqrt(1 - p)).
  Real sos_lysis_prob       = 0.01;    // 1% per division pair
  Real sos_basal_rate       = 1.0e-6;  // spontaneous SOS induction (1/s)

  // Free diffusion coefficient for ~50kDa colicin (m^2/s); serves as the
  // fallback diffusivity for colicin plasmids and bacteriocin fields when
  // explicitly configured and not overridden via plasmid_overrides.<name>.diff_coeff.
  Real D_free_colicin       = kDefaultColicinFreeDiffCoeff;
  bool D_free_colicin_explicit = false;

  // Exponential release timescale for finite lysis inventory
  Real burst_release_tau    = 300.0;

  // Microcin continuous secretion penalty on mu_max
  Real microcin_mu_penalty  = 0.03;    // 3%

  // Nuclease colicin cross-induction (provoker mechanism, occupancy-coupled):
  //   rate += sos_cross_induction_rate_per_occ * shielded_occupancy (1/s)
  // Default 5.0e-4 s^-1 matches the legacy B12-free small-signal ColE2 slope
  // (1.0e3 s^-1/(mol/m^3) * Kd_ColE 5.0e-7 mol/m^3) while saturating smoothly.
  Real sos_cross_induction_rate_per_occ = 5.0e-4;  // 1/s per occupied receptor

  // Opt-in single-cell lysis-gating sensitivity controls. The shipped values
  // preserve the legacy synchronous five-minute SOS lysis timer exactly.
  Real sos_lysis_delay_mean_s = 300.0;
  Real sos_lysis_delay_cv = 0.0;       // lognormal coefficient of variation
  Real sos_growth_gate_exponent = 0.0; // 0 disables growth/nutrient gating

  // Opt-in coupling of chemostat culture.dilution_rate (D, 1/s) into soluble
  // bacteriocin clearance (k_eff = k_prot + D for lysis bursts; replaces the
  // protease.dilution_rate fallback with D for continuous microcins when D > 0).
  // Defaults to false for exact backward compatibility with legacy configs.
  bool couple_dilution_washout = false;

  // Opt-in uniform exogenous cell-free bacteriocin filtrate background (COL-05,
  // mol/m^3 at t = 0), keyed by canonical PlasmidLibrary name (e.g. ColE2).
  // Empty by default for exact backward compatibility.
  std::map<std::string, Real, std::less<>> exogenous_conc;

  // Optional first-order decay rate (1/s) for exogenous filtrate concentration.
  // When couple_dilution_washout is true and culture.dilution_rate > 0, the
  // effective decay rate is k_exo_eff = exogenous_decay_rate + culture.dilution_rate.
  Real exogenous_decay_rate = 0.0;

  MucinChargeConfig mucin_charge;
};

// Evaluate the uniform exogenous bacteriocin background at simulation time t:
// C_exo,b(t) = C_exo,b,0 * exp(-k_exo_eff * t).
[[nodiscard]] ExogenousToxinBackground evaluate_exogenous_bacteriocin_background(
    const BacteriocinConfig& cfg,
    Real current_time,
    Real culture_dilution_rate);

// Add finite-inventory bursts for ReleaseMode::PHAGE_LYSIS clusters carried by
// a cell lysed by the explicit temperate-prophage module. This helper only
// appends toxin sources; state transitions and mortality/provenance counters
// remain owned by the invoking lysis pathway.
void release_phage_lysis_toxin_bursts(Simulation& sim, const Agent& agent);

class FixBacteriocin : public Fix {
 public:
  FixBacteriocin(Simulation& sim, const BacteriocinConfig& cfg);

  void init() override;
  void compute(Real dt) override;
  void post_step(Real dt) override;
  Real nuclease_cross_induction_rate(const Agent& agent,
                                     Int agent_index) const;

 private:
  void check_sos_induction(Agent& agent, Real dt, Int agent_index);
  void check_phage_induction(Agent& agent, const BICluster& bi, Real dt);
  void apply_microcin_secretion(Agent& agent, Real dt) const;
  void lyse_agent(Agent& agent);
  bool has_release_mode(const Agent& agent, ReleaseMode mode) const;

  BacteriocinConfig cfg_;
};

}  // namespace gutibm

#endif  // GUTIBM_FIX_BACTERIOCIN_H
