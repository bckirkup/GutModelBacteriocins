/* -----------------------------------------------------------------------
   GutIBM – Monod kinetics, growth, division, and death
   
   Growth rate:
     mu = mu_max * [S_carbon/(Km_carbon + S_carbon)]
                  * monod_iron
                  * [S_b12/(Km_b12 + S_b12)]
                  - maintenance
   
   Iron uptake uses graded fallback across multiple receptor systems:
     FepA (primary, Km ~10 nM), IroN (salmochelin, 50 nM),
     IutA (aerobactin, 100 nM), Fiu (catecholate, 200 nM).
   When FepA is downregulated, cells switch to secondary receptors
   rather than complete iron starvation.
   
   B12-dependent Km modification:
     Km_b12 = Km_base / receptor_expr[BtuB]
   
   Division: when biomass exceeds 2x initial, cell divides.
   Death: natural decay or if mu_realized < 0 for extended period.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_FIX_METABOLISM_H
#define GUTIBM_FIX_METABOLISM_H

#include "fix.h"
#include "agent.h"
#include "delivery_support.h"
#include "uptake_limit.h"
#include <string>
#include <unordered_map>
#include <vector>

namespace gutibm {

struct MetabolismConfig {
  // Derived from chemistry.species_subset; these are not parser keys.
  // They disable optional uptake terms in carbon_only mode.
  bool iron_uptake_enabled = true;
  bool b12_uptake_enabled = true;
  // Spec 14 §8 V1 (GAP-01): When true (legacy default), exogenous B12 limits
  // growth via monod_b12 = [B12] / (Km_b12 + [B12]). When false (cobalamin-
  // independent MetE prototroph), monod_b12 = 1.0 while BtuB-downregulated
  // cells (expr_btuB < 0.5) retain their configured MetE + eut penalty.
  bool b12_growth_essential = true;
  bool eut_enabled = true;
  Real division_threshold = 2.0;      // divide at 2x initial biomass
  Real bacteriostasis_threshold = 1.0e-6; // classify viable non-growing cells
  Real maintenance_rate   = 1.0e-5;   // maintenance (1/s)
  Real carbon_maintenance_rate = 0.0; // non-growth carbon use (mol/(s kg wet mass))
  // Carbon yield in mol hexose-equivalent (C6) substrate per kg wet cell mass
  // (shared with LumenPhysio::yield_carbon via ColonicChain::resolve_common_config).
  // Agent::biomass = volume * 1,100 kg/m^3 wet mass; at 30% dry fraction and
  // 180.16 g/mol glucose, Varma & Palsson 1993 (0.524 gDW/g) implies 3.18
  // mol hexose/kg wet (3.33 at 0.50 gDW/g; 4.68 at Varma 1994 0.356 gDW/g).
  // C1 (C-mol) basis multiplies this by 6x (~19.1-20.0 C-mol/kg) and requires
  // rescaling [carbon], Km_carbon, carbon_maintenance_rate by 6x and
  // ferm_acid_yield by 1/6x.
  Real yield_carbon       = 3.18;
  // Plasmid/BI-locus carriage cost as a fractional growth-rate penalty per
  // locus. Defaults preserve the legacy 2% cost and 10% cap exactly.
  Real plasmid_cost_per_locus = 0.02;
  Real plasmid_cost_cap = 0.10;
  bool acid_inhibition_enabled = false;
  Real acid_inhibition_max = 0.8;
  Real acid_inhibition_Ki = 2.0;        // mol/m^3 (= mM) undissociated SCFA (configurable 1.0-2.5 mM)
  Real acetate_pKa = 4.76;
  Real yield_iron         = 1.0e-6;   // iron yield (mol Fe / kg wet cell mass)
  Real yield_b12          = 1.0e-9;   // B12 yield (mol B12 / kg wet cell mass)

  // Iron uptake Km values per receptor system
  Real km_iron_primary    = 10.0e-6;  // FepA: 10 nM in mol/m^3
  Real km_iron_iroN       = 50.0e-6;  // IroN: 50 nM (salmochelin)
  Real km_iron_iutA       = 100.0e-6; // IutA: 100 nM (aerobactin)
  Real km_iron_fiu        = 200.0e-6; // Fiu: 200 nM (catecholate)

  // MetE penalty: 5% proteome cost when BtuB downregulated
  Real metE_penalty       = 0.05;
  // Acetate inhibition of MetE: half-saturation constant (mol/m³)
  Real metE_acetate_km    = 40.0;
  // At saturating acetate, penalty = metE_penalty * metE_acetate_max_factor
  Real metE_acetate_max_factor = 2.5;
  // Ethanolamine utilization: concentration-dependent penalty (Monod)
  Real eut_km             = 0.1e-3;   // half-saturation for eut utilization (mol/m³)
  Real eut_max_penalty    = 0.10;     // max penalty when ethanolamine abundant

  // Agent-side uptake limitation model.
  std::string uptake_limit = "none";
  // Radius shared by the delivery concentration read and prescribed sink.
  // Zero preserves the historical agent-voxel behavior.
  Real delivery_far_field_radius = 1.0e-5;
  // Resolved from uptake_limit by InputParser::finalize_config.
  UptakeLimitMode uptake_limit_mode = UptakeLimitMode::None;
};

class FixMetabolism : public Fix {
 public:
  FixMetabolism(Simulation& sim, const MetabolismConfig& cfg);

  void init() override;
  void compute(Real dt) override;
  void post_chemistry(Real dt) override;

 private:
  void compute_agent(Agent& agent, Real dt);
  Real delivery_concentration(const Agent& agent, Int species_index) const;
  std::vector<Int> enumerate_delivery_support_cells(const Agent& agent) const;
  void ensure_delivery_support_stencil();
  const std::vector<Int>& delivery_support_cells(const Agent& agent) const;
  void prepare_delivery_support_cache();
  void add_delivery_mass(
      Int species_index, const Agent& agent, Real amount) const;
  Real delivery_field_funding(
      Int species_index, const Agent& agent, Real amount,
      const std::vector<Real>& requested_by_cell) const;
  struct BulkPreparedAgents;
  Real compute_delivery_carbon_ceiling(
      const Agent& agent, Int species_index, Real demand_total, Real dt) const;
  void accumulate_delivery_demand(
      const Agent& agent, Real pending, std::vector<Real>& demand_by_cell) const;
  Real resolve_delivery_funding(
      Int species_index, const Agent& agent, Real pending,
      const std::vector<Real>& demand_by_cell) const;
  void prepare_delivery_uptake(Agent& agent, Real dt);
  void prepare_delivery_oxygen(Agent& agent, Real dt);
  void commit_delivery_uptake(Real dt);
  void commit_delivery_carbon(Real dt, Int carbon);
  void commit_delivery_oxygen(Real dt, Int oxygen);
  void prepare_bulk_agents(Real dt, Real c1_bulk, Real c2_bulk,
                           bool two_substrate, BulkPreparedAgents& out);
  void apply_bulk_agent_growth_step(Agent& agent, Real dt,
                                    Real d_biomass, Real d_biomass_pos,
                                    Real maint_rate, Real maint_funded_frac);
  void compute_bulk_chemostat(Real dt);
  void compute_bulk_chemostat_two_substrate(Real dt);
  Real compute_non_carbon_growth_factor(Agent& agent, Real dt,
                                        Real s_carbon,
                                        Real monod_carbon_override = -1.0);
  void compute_growth_rate(Agent& agent, Real dt);
  Real uptake_limit_fraction(const Agent& agent, Real d_biomass, Real dt,
                             bool record_diagnostics);
  void charge_carbon_maintenance(Agent& agent, Real dt);
  void prepare_carbon_maintenance();
  void prepare_space_limited_biomass_snapshot();
  void grow_agent(Agent& agent, Real dt);
  void apply_carbon_growth_uptake(const Agent& agent, Real d_biomass,
                                  Real dt, Real cell_vol, Int i_carbon);
  void apply_acetate_growth_chemistry(const Agent& agent, Real d_biomass,
                                      Real dt, Real cell_vol, Int i_acetate);
  void apply_growth_chemistry(const Agent& agent, Real d_biomass, Real dt);
  Real realized_carbon_cost(const Agent& agent) const;
  void apply_siderophore_secretion();
  void apply_siderophore_local_chemistry(Real dt);
  void perform_divisions();

  MetabolismConfig cfg_;
  std::vector<Real> biomass_by_cell_;
  std::vector<Real> carbon_maintenance_available_;
  std::vector<Real> fepA_biomass_by_cell_;
  std::vector<Int> occupancy_by_cell_;
  std::vector<Int> touched_cells_;
  // Read-only beginning-of-step biomass state for synchronous occupied-volume
  // attenuation while agents are grown one by one in the biology pass.
  std::vector<Real> space_limited_biomass_snapshot_;
  // Both are rebuilt serially (init / prepare_delivery_support_cache) and
  // only read from the parallel biology pass.
  std::unordered_map<TagID, std::vector<Int>> delivery_support_cache_;
  DeliverySupportStencil delivery_support_stencil_;
};

[[nodiscard]] Real coupled_siderophore_chelation_delta(
    Real s0, Real fe0, Real chelation_rate, Real dt);

}  // namespace gutibm

#endif  // GUTIBM_FIX_METABOLISM_H
