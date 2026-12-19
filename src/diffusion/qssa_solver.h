/* -----------------------------------------------------------------------
   GutIBM – Quasi-Steady-State Approximation (QSSA) diffusion solver
   
   Because small-molecule diffusion (microseconds) is orders of
   magnitude faster than cell division and advection (minutes–hours),
   we decouple these timescales:
   
   1. At each biological timestep, collect all active toxin sources
   2. Compute steady-state concentration field via superposition
      of Green's function kernels
   3. Apply the resulting field to agent receptor-binding kinetics
   
   This avoids the CFL stability limitation of explicit FTCS solvers
   that would require sub-millisecond timesteps at 1 um resolution.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_QSSA_SOLVER_H
#define GUTIBM_QSSA_SOLVER_H

#include "types.h"
#include "greens_function.h"
#include "robin_correction_table.h"
#include "fmm.h"
#include "chem_environment_config.h"
#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace gutibm {

struct RuntimeDriftEnvelopeBasis {
  std::string label;
  Real d_eff = 0.0;
};

class Domain;
class AdvectionField;
class ChemicalField;
class ChemicalFieldGpu;
class AgentPool;
struct ChemicalSpec;

struct QSSAConfig {
  // Cutoff radius for Green's function evaluation (m)
  // Beyond this, contribution is negligible
  Real toxin_cutoff     = 200.0e-6;   // 200 um for lethal halos
  // Lumen unstirred-layer transfer length; infinity disables the Robin
  // correction and preserves the sealed boundary result.
  Real lumen_transfer_length = robin::kZeroTransferLength;
  // effective uses k_c = D_eff / length; free uses D_free / length.
  std::string lumen_transfer_basis = "effective";
  Real image_series_relative_tolerance = 1.0e-10;
  // In legacy mode, the unchanged corrected-mode default is interpreted as
  // the historical three-shell reference rather than 512 wrong shells.
  int image_series_max_shells = kDefaultImageSeriesMaxShells;
  bool image_series_max_shells_explicit = false;
  std::string image_series_mode = "corrected";
  std::string low_screening_policy = "warn";
  std::string drift_envelope_policy = "warn";
  bool drift_correction = false;
  Real peclet_z_threshold = neumann::kDriftEnvelopePeZ;
  Real nutrient_cutoff  = 50.0e-6;    // 50 um for nutrient depletion zones

  // Bacteriocin source parameters
  Real colicin_release_rate = 1.0e-18; // mol/s per lysed cell (burst)
  Real microcin_secretion   = 1.0e-20; // mol/s continuous secretion

  // FMM / Barnes-Hut acceleration (far-field aggregation)
  bool use_fmm  = false;   // enable octree far-field acceleration
  std::string toxin_evaluation = "grid";
  std::string toxin_lumping = "per_receptor";
  Real fmm_theta = 0.5;    // opening angle (0→exact, 1→fast/approximate)
  int  fmm_expansion_order = 2;  // 1=monopole, 2=dipole+quadrupole, 3=octupole
  // Exact near/far partition used only when use_fmm is true.  Unset preserves
  // the legacy coupling to toxin_cutoff; setting it does not change the
  // physical toxin evaluation cutoff used by the direct non-FMM path.
  std::optional<Real> fmm_near_cutoff;

  Real effective_fmm_near_cutoff() const {
    return fmm_near_cutoff.value_or(toxin_cutoff);
  }

  // Spec 6 — per-agent carbon/iron/B12 depletion is now owned solely by the
  // metabolism Fix (yield-based uptake). The former iron/b12/carbon
  // stoichiometry knobs, which drove the removed QSSA nutrient terms, no longer
  // exist. solve_nutrient_depletion applies only agent O2 respiration.

  // Fallback averaged Green's function params used when there are toxin
  // sources but their total weighted strength is zero (degenerate case).
  Real fallback_diff_coeff  = 4.0e-11;
  Real fallback_pI          = 7.0;
  Real fallback_retardation = 5.0;
};

// Persistent burst from SOS lysis with finite inventory and release timescale.
struct ToxinBurstSource {
  Vec3 pos;
  GreensFunctionParams params;
  Real creation_time = 0.0;
  Real release_tau = 300.0;  // exponential release timescale (s)
  bool is_nuclease = false;
  ReceptorType target = ReceptorType::BtuB;
};

// Uniform exogenous cell-free bacteriocin filtrate background (COL-05)
// evaluated at current simulation time t, aggregated by receptor slot
// (BtuB=0, FepA=1, CirA=2, FhuA=3) and lumped total.
constexpr Int exogenous_receptor_slot(ReceptorType target) noexcept {
  using enum ReceptorType;
  switch (target) {
    case BtuB: return 0;
    case FepA: return 1;
    case CirA: return 2;
    case FhuA: return 3;
    default: return -1;
  }
}

struct ExogenousToxinBackground {
  std::array<Real, 4> per_receptor{};
  std::array<Real, 4> per_receptor_nuclease{};
  Real total_lumped = 0.0;
  bool any_nonzero = false;
  bool cira_has_colicin = false;
  bool cira_has_microcin = false;
};

class QSSASolver {
 public:
  QSSASolver() = default;

  void init(const QSSAConfig& cfg, const Domain& domain,
            const AdvectionField& adv, bool profile_steps = false,
            const std::vector<ChemicalSpec>* chemicals = nullptr,
            const RuntimeDriftEnvelopeBasis* runtime_basis = nullptr);

  // Compute steady-state bacteriocin field from current toxin sources
  // and deposit onto chemical field grid
  void solve_bacteriocin_field(
      const AgentPool& agents,
      const std::vector<ToxinBurstSource>& bursts,
      Real current_time,
      const ProteaseConfig& protease,
      const AdvectionField& adv,
      ChemicalField& chem,
      Int toxin_species_idx,
      ReceptorType target,
      ChemicalFieldGpu* chem_gpu = nullptr,
      bool materialize_grid = true,
      Real culture_dilution_rate = 0.0,
      const ExogenousToxinBackground& exogenous_bg = {});

  // Solve all four per-receptor bacteriocin fields.
  void solve_all_bacteriocin_fields(
      const AgentPool& agents,
      const std::vector<ToxinBurstSource>& bursts,
      Real current_time,
      const ProteaseConfig& protease,
      const AdvectionField& adv,
      ChemicalField& chem,
      ChemicalFieldGpu* chem_gpu = nullptr,
      bool materialize_grid = true,
      Real culture_dilution_rate = 0.0,
      const ExogenousToxinBackground& exogenous_bg = {});

  // Compute nutrient depletion zones around colonies
  void solve_nutrient_depletion(
      const AgentPool& agents,
      ChemicalField& chem,
      const OxygenConfig& oxygen) const;

  // Concentration at a specific point from all nearby sources
  Real point_concentration(
      const Vec3& target,
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors) const;

  Real sampled_toxin_conc(Int agent_index, Int species_idx) const;
  Int sampled_toxin_sample_count(Int species_idx) const;
  Real sampled_nuclease_conc(Int agent_index) const;
  Real sampled_nuclease_conc(Int agent_index, ReceptorType target) const;
  void restore_sampled_nuclease_conc(const AgentPool& agents,
                                     const std::vector<Real>& flat_values);
  Real sampled_toxin_max(Int species_idx) const;
  bool agent_sampling() const { return cfg_.toxin_evaluation == "agents"; }
  bool toxin_lumping() const { return cfg_.toxin_lumping == "lumped"; }

  struct SampledToxinField {
    std::vector<Vec3> sources;
    std::vector<GreensFunctionParams> params;
    std::vector<Real> strength_factors;
    std::vector<Real> samples;
    Real uniform_background = 0.0;
    GreensFunctionParams avg_params;
    FMM fmm;
    bool fmm_ready = false;
  };

  struct SampledFieldSnapshot {
    const AgentPool* sampled_agents = nullptr;
    std::array<SampledToxinField, 4> sampled_fields;
    std::array<SampledToxinField, 4> sampled_nuclease_fields;
    bool sampled_nuclease_sources = false;
    std::array<Int, 4> sampled_species_indices{{-1, -1, -1, -1}};
  };

  [[nodiscard]] SampledFieldSnapshot snapshot_sampled_fields() const {
    return SampledFieldSnapshot{
        sampled_agents_,
        sampled_fields_,
        sampled_nuclease_fields_,
        sampled_nuclease_sources_,
        sampled_species_indices_,
    };
  }

  void restore_sampled_fields(const SampledFieldSnapshot& snap) {
    sampled_agents_ = snap.sampled_agents;
    sampled_fields_ = snap.sampled_fields;
    sampled_nuclease_fields_ = snap.sampled_nuclease_fields;
    sampled_nuclease_sources_ = snap.sampled_nuclease_sources;
    sampled_species_indices_ = snap.sampled_species_indices;
  }

  void restore_sampled_fields(SampledFieldSnapshot&& snap) {
    sampled_agents_ = snap.sampled_agents;
    sampled_fields_ = std::move(snap.sampled_fields);
    sampled_nuclease_fields_ = std::move(snap.sampled_nuclease_fields);
    sampled_nuclease_sources_ = snap.sampled_nuclease_sources;
    sampled_species_indices_ = snap.sampled_species_indices;
  }

  const GreensFunction& gf() const { return gf_; }

 private:

  void solve_bacteriocin_field_fmm(
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AdvectionField& adv,
      ChemicalField& chem,
      Int toxin_species_idx,
      ChemicalFieldGpu* chem_gpu = nullptr) const;

  void sample_bacteriocin_field(
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AgentPool& agents,
      ReceptorType target,
      ChemicalFieldGpu* chem_gpu = nullptr,
      Real uniform_background = 0.0);
  void sample_nuclease_field(
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AgentPool& agents,
      ReceptorType target,
      ChemicalFieldGpu* chem_gpu = nullptr,
      Real uniform_background = 0.0);
  void prepare_sampled_field(
      SampledToxinField& field,
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AgentPool& agents,
      ChemicalFieldGpu* chem_gpu,
      Real uniform_background = 0.0);
  void sample_nuclease_sources(
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const std::vector<bool>& is_nuclease,
      const std::vector<ReceptorType>& targets,
      const AgentPool& agents,
      ChemicalFieldGpu* chem_gpu = nullptr,
      const ExogenousToxinBackground& exogenous_bg = {});

  // Lumped mode has one field over all sources, so both entry points do the
  // same work regardless of which receptor target was requested.
  void solve_lumped_bacteriocin_fields(
      const AgentPool& agents,
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AdvectionField& adv,
      ChemicalField& chem,
      ChemicalFieldGpu* chem_gpu,
      bool materialize_grid,
      const ExogenousToxinBackground& exogenous_bg);

  Int sampled_slot_for_species(Int species_idx) const;
  bool try_sample_field_gpu(SampledToxinField& field,
                            const AgentPool& agents,
                            ChemicalFieldGpu* chem_gpu) const;
  Real evaluate_sample(const SampledToxinField& field,
                       const Vec3& position) const;

  void solve_bacteriocin_field_from_sources(
      const std::vector<Vec3>& sources,
      const std::vector<GreensFunctionParams>& params,
      const std::vector<Real>& strength_factors,
      const AdvectionField& adv,
      ChemicalField& chem,
      Int toxin_species_idx,
      ChemicalFieldGpu* chem_gpu = nullptr) const;

  QSSAConfig cfg_;
  GreensFunction gf_;
  const Domain* domain_ = nullptr;
  const AdvectionField* adv_ = nullptr;
  const AgentPool* sampled_agents_ = nullptr;
  std::array<SampledToxinField, 4> sampled_fields_;
  std::array<SampledToxinField, 4> sampled_nuclease_fields_;
  bool sampled_nuclease_sources_ = false;
  std::array<Int, 4> sampled_species_indices_{{-1, -1, -1, -1}};
};

}  // namespace gutibm

#endif  // GUTIBM_QSSA_SOLVER_H
