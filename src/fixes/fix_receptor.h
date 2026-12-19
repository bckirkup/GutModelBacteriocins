/* -----------------------------------------------------------------------
   GutIBM – Dual-function TBDT receptor competitive binding
   
   Models the "Double-Bind" at TonB-dependent transporters:
     - BtuB: B12 uptake vs. colicin E entry
     - FepA: enterobactin-Fe uptake vs. colicin B/D entry
     - CirA: linearized enterobactin vs. colicin Ia
   
   Competitive occupancy:
     P(kill) = k_tox * [Tox] * receptor_expr / (Kd_tox + [Tox])
                / (1 + [Ligand]/Kd_ligand)
   
   When nutrients are scarce, receptors are unoccupied and
   "unlocked" → maximum toxin sensitivity.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_FIX_RECEPTOR_H
#define GUTIBM_FIX_RECEPTOR_H

#include "fix.h"
#include "agent.h"
#include "chemical_field.h"
#include <array>

namespace gutibm {

struct ReceptorConfig {
  // Binding affinities (Kd, mol/m^3)
  // Spec 6 / Receptor Ligand Parameterization: kd_b12_btuB is the BtuB affinity
  // for the dominant corrinoid analog (aka kd_corrinoid_btuB), the key unknown
  // governing colicin-E competition against the ~1 uM corrinoid pool.
  Real kd_b12_btuB        = 1.0e-6;   // corrinoid affinity for BtuB (1 nM)
  Real kd_colicinE_btuB   = 5.0e-7;   // Colicin E affinity for BtuB (0.5 nM)
  // Spec 6 §4.1 — FepA affinity for ferric enterobactin tightened 10 nM -> 1 nM
  // to match measured high-affinity siderophore uptake.
  Real kd_enterobactin    = 1.0e-6;   // enterobactin affinity for FepA (1 nM)
  Real kd_colicinB_fepA   = 2.0e-6;   // Colicin B affinity for FepA (2 nM)
  // Linearized enterobactin FeEnt* competition at CirA. Yang et al. 2024,
  // Frontiers in Microbiology (PMC11005823), Table 2: EcoCir KD 7.3 ± 0.4 µM.
  Real kd_lin_enterobactin = 7.3e-3;  // mol/m^3 (7.3 µM)
  Real kd_colicinIa_cirA  = 3.0e-6;   // Colicin Ia affinity for CirA (3 nM)
  Real kd_colicinM_fhuA   = 2.5e-6;   // Colicin M affinity for FhuA (2.5 nM)
  Real kd_ferrichrome     = 1.0e-5;   // ferrichrome affinity for FhuA (10 nM)

  // CirA ligand: fraction of siderophore pool that is linearized enterobactin
  Real cirA_linearized_fraction = 0.3;

  // Kill rate constants (1/s per occupied receptor)
  Real kill_rate_colicin  = 1.0e-3;   // single-hit kill rate
  Real kill_rate_microcin = 5.0e-4;   // slower for microcins

  // Immunity protection factor
  Real immunity_factor    = 0.001;    // 1000x protection

  // Spec 14 §8 V1 (GAP-01): Decouple BtuB competitive corrinoid/analogue
  // shielding from growth-limiting species::B12.
  // When btuB_competitor_conc >= 0.0, it overrides the local B12 field at BtuB.
  // When < 0.0 (default -1.0), BtuB competition reads b12_free_fraction * [B12].
  Real btuB_competitor_conc = -1.0;
  Real b12_free_fraction    = 1.0;
  // Kd(analog corrinoid) / Kd(cobalamin) for the pooled BtuB competitor.
  // The competitive term is therefore free_fraction * [corrinoid] / ratio.
  Real corrinoid_analog_kd_ratio = 1.0;
};

struct ReceptorOccupancyResult {
  Real ligand_conc = 0.0;
  Real occupancy = 0.0;
  Real immunity_factor = 1.0;
  Real shielded_occupancy = 0.0;
};

// Shared competitive TBDT receptor occupancy helper used by FixReceptor,
// FixProphage, and FixBacteriocin.
[[nodiscard]] ReceptorOccupancyResult compute_competitive_receptor_occupancy(
    const Simulation& sim,
    const ReceptorConfig& rcfg,
    const Agent& agent,
    ReceptorType target,
    Real toxin_conc,
    bool nuclease_only_immunity = false);

class FixReceptor : public Fix {
 public:
  FixReceptor(Simulation& sim, const ReceptorConfig& cfg);

  void compute(Real dt) override;

 private:
  struct KillAssessment {
    Real probability = 0.0;
    std::array<Real, 4> concentration{};
    std::array<Real, 4> occupancy{};
    std::array<Real, 4> hazard{};
  };
  struct ReceptorDescriptor {
    ReceptorType receptor;
    const char* toxin_species;
    const char* ligand_species;
    Real ReceptorConfig::*kd_toxin;
    Real ReceptorConfig::*kd_ligand;
    Real ReceptorConfig::*kill_rate;
    Real ligand_scale;
    size_t diagnostic_index;
  };

  enum class CirAExposureClass {
    None,
    Colicin,
    Microcin,
    Mixed,
  };

  // Evaluate kill probability for one agent from local toxin field
  Real compute_kill_prob(const Agent& agent, Int agent_index, Real dt) const;
  Real compute_kill_prob(const Agent& agent, Int agent_index, Real dt,
                         KillAssessment* diagnostics) const;
  Real compute_receptor_hazard(const Agent& agent, Real dt,
                               const ReceptorDescriptor& descriptor,
                               Real toxin_concentration,
                               KillAssessment* diagnostics) const;
  KillAssessment assess_kill(const Agent& agent, Int agent_index, Real dt) const;

  Real local_toxin_conc(const Agent& agent, Int agent_index,
                        const char* species_name) const;

  // bacteriocin_CirA is a receptor-targeted pooled scalar field.  Within this
  // layer we can therefore dispatch the CirA kill coefficient only when the
  // source population is compositionally pure; mixed ColIa/MccV exposure keeps
  // the conservative microcin coefficient because source decomposition is not
  // representable without additional toxin fields.
  CirAExposureClass cira_exposure_class() const;

  // Competitive binding fraction: toxin occupancy given ligand competition
  // toxin_aff / ligand_aff scale the respective Kd values for partial resistance
  Real toxin_occupancy(Real tox_conc, Real ligand_conc,
                        Real kd_tox, Real kd_ligand,
                        Real receptor_expr,
                        Real toxin_aff = 1.0,
                        Real ligand_aff = 1.0) const;

  ReceptorConfig cfg_;
  Real active_cira_kill_rate_ = 0.0;
};

}  // namespace gutibm

#endif  // GUTIBM_FIX_RECEPTOR_H
