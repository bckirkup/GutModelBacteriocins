/* -----------------------------------------------------------------------
   GutIBM – Layer-2/3 mucin molecular-weight and charge diffusivity.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H
#define GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H

#include "agent.h"
#include "input_parser.h"
#include "plasmid.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace gutibm::layer2_mucin {

// Reference molecular weight for bacteriocin.D_free_colicin (~50 kDa).
inline constexpr Real kReferenceMolecularWeight = 50000.0;
// ADV-018/B2-B3: cationic binding in negatively charged mucin retards a
// bacteriocin at most ~3x relative to the same-size neutral/anionic solute.
inline constexpr Real kMaxCationicRetardationRatio = 3.0;

// Stokes-Einstein scaling for approximately globular proteins/peptides:
// radius scales as MW^(1/3), so free diffusivity scales as MW^(-1/3).
inline Real molecular_weight_scaled_diff_coeff(Real reference_diff_coeff,
                                               Real molecular_weight) {
  if (molecular_weight <= 0.0) {
    return reference_diff_coeff;
  }
  return reference_diff_coeff *
         std::cbrt(kReferenceMolecularWeight / molecular_weight);
}

// Reuse the shipped pI sigmoid location/width, but cap its additive amplitude
// so the asymptotic cationic/neutral retardation ratio is ~3 rather than the
// legacy order-60 mucin-binding penalty. This cap is Layer-2/3-scoped: full
// Layer-1 simulations retain their explicitly configured global behavior.
inline MucinChargeConfig layer23_charge_config(const MucinChargeConfig& cfg) {
  MucinChargeConfig out = cfg;
  const Real max_additive =
      (kMaxCationicRetardationRatio - 1.0) * std::max(cfg.r_min, 0.0);
  out.amplitude = std::min(cfg.amplitude, max_additive);
  return out;
}

inline void apply_to_cluster(BICluster& cluster, const PlasmidEntry& entry,
                             const SimulationConfig& cfg) {
  const auto override_it = cfg.plasmid_overrides.find(entry.name);
  const bool has_diff_override =
      override_it != cfg.plasmid_overrides.end() &&
      override_it->second.diff_coeff.has_value();
  const bool has_ret_override =
      override_it != cfg.plasmid_overrides.end() &&
      override_it->second.retardation.has_value();
  if (has_diff_override) {
    cluster.diff_coeff = *override_it->second.diff_coeff;
  } else {
    cluster.diff_coeff = molecular_weight_scaled_diff_coeff(
        cfg.fixes.bacteriocin.D_free_colicin, cluster.molecular_weight);
  }
  if (has_ret_override) {
    cluster.retardation = *override_it->second.retardation;
  } else {
    cluster.retardation = retardation_from_pI(
        cluster.pI, layer23_charge_config(cfg.fixes.bacteriocin.mucin_charge));
  }
}

// apply_founder_genotype appends one BI locus per resolved plasmid in input
// order. Mirror that traversal so explicit per-plasmid overrides remain
// authoritative while Layer-2/3 founders carry the mucin-adjusted transport.
inline void apply_to_agent(Agent& agent, const std::vector<std::string>& plasmids,
                           const SimulationConfig& cfg) {
  size_t locus = 0;
  for (const std::string& name : plasmids) {
    const PlasmidEntry* entry = PlasmidLibrary::find(name);
    if (entry == nullptr) {
      continue;
    }
    if (locus < agent.genome.bi_loci.size()) {
      apply_to_cluster(agent.genome.bi_loci[locus], *entry, cfg);
    }
    ++locus;
  }
}

// Live audit patches construct founders inside their nested Simulation. Inject
// the same values as explicit plasmid overrides there unless the user already
// supplied an authoritative override for that field.
inline void apply_to_live_config(SimulationConfig& live) {
  live.fixes.bacteriocin.mucin_charge =
      layer23_charge_config(live.fixes.bacteriocin.mucin_charge);
  for (const auto& strain : live.initial_strains) {
    for (const std::string& name : strain.plasmids) {
      const PlasmidEntry* entry = PlasmidLibrary::find(name);
      if (entry == nullptr) {
        continue;
      }
      BICluster cluster = entry->cluster;
      apply_to_cluster(cluster, *entry, live);
      auto& values = live.plasmid_overrides[entry->name];
      if (!values.diff_coeff.has_value()) {
        values.diff_coeff = cluster.diff_coeff;
      }
      if (!values.retardation.has_value()) {
        values.retardation = cluster.retardation;
      }
    }
  }
}

}  // namespace gutibm::layer2_mucin

#endif  // GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H
