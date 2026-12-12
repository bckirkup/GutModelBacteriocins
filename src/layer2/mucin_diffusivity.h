/* -----------------------------------------------------------------------
   GutIBM – Layer-2/3 mucin diffusivity model wiring

   Scoped multiscale wiring for ADV-018. The core plasmid library keeps its
   legacy pI-only retardation law; Layer-2/3 founders use a bounded
   molecular-weight + charge model at construction time. Explicit
   plasmid_overrides remain authoritative.
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H
#define GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H

#include "agent.h"
#include "input_parser.h"
#include "plasmid.h"
#include "types.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace gutibm::mucin_diffusivity {

// Globular-protein hydrodynamic radius scales approximately as MW^0.35
// (Whitehead et al. 2022, Protein Science, DOI:10.1002/pro.4321), so
// diffusivity scales as MW^-0.35 under Stokes-Einstein. Anchor at the
// shipped 50 kDa colicin reference diffusivity. Olmsted et al. 2001
// (Biophysical Journal, DOI:10.1016/s0006-3495(01)75844-4) found that
// most 15-650 kDa globular proteins diffuse as rapidly in human cervical
// mucus as in saline, so molecular weight enters primarily through the
// free-solution coefficient here rather than an additional steric
// retardation factor. Grade B (analogous mucus/protein preparation).
inline constexpr Real kReferenceMolecularWeightDa = 50000.0;
inline constexpr Real kMolecularWeightExponent = 0.35;

[[nodiscard]] inline Real free_diff_coeff_from_molecular_weight(
    Real molecular_weight_da) {
  if (!std::isfinite(molecular_weight_da) || molecular_weight_da <= 0.0) {
    return kDefaultColicinFreeDiffCoeff;
  }
  return kDefaultColicinFreeDiffCoeff *
         std::pow(kReferenceMolecularWeightDa / molecular_weight_da,
                  kMolecularWeightExponent);
}

// Bounded mucin charge interaction. At pH < pI a protein carries positive
// net charge and binds negatively charged mucin glycans; Elballa et al.
// 2025 (AAPS Open, DOI:10.1186/s41120-025-00123-5) measured slower mucin
// diffusion for Lys-containing/cationic peptides than Ala or acidic
// analogues. The exact maximum is a declared ADV-018 bound: fully
// cationic species are at most ~3x retarded relative to neutral/acidic
// species, replacing the unbounded legacy 60x mucin-charge amplitude at
// the Layer-2/3 boundary. Grade C for the numerical cap; direction and
// ordering are Grade B measurements.
inline constexpr Real kMaxCationicRetardation = 3.0;

[[nodiscard]] inline Real charge_retardation(Real pI, Real ph) {
  if (!std::isfinite(pI) || !std::isfinite(ph)) {
    return 1.0;
  }
  const Real positive_fraction = 1.0 / (1.0 + std::pow(10.0, ph - pI));
  return 1.0 + (kMaxCationicRetardation - 1.0) * positive_fraction;
}

[[nodiscard]] inline bool uses_global_colicin_diff_coeff(
    const SimulationConfig& cfg, ReleaseMode release_mode) {
  // Preserve the legacy global-diffusivity contract: it applies to lysis-burst
  // colicins, while continuously secreted microcins keep their plasmid-specific
  // transport coefficient unless a per-plasmid override is explicit.
  return release_mode != ReleaseMode::CONTINUOUS &&
         (cfg.fixes.bacteriocin.D_free_colicin_explicit ||
          cfg.fixes.bacteriocin.D_free_colicin != kDefaultColicinFreeDiffCoeff);
}

inline void apply_to_cluster(BICluster& cluster, const PlasmidEntry& entry,
                             const SimulationConfig& cfg) {
  const auto override_it = cfg.plasmid_overrides.find(entry.name);
  const bool has_override = override_it != cfg.plasmid_overrides.end();
  const bool retardation_overridden =
      has_override && override_it->second.retardation.has_value();
  const bool diff_overridden =
      has_override && override_it->second.diff_coeff.has_value();
  if (!retardation_overridden) {
    cluster.retardation = charge_retardation(
        cluster.pI, cfg.fixes.bacteriocin.mucin_charge.ph);
  }
  if (!diff_overridden) {
    cluster.diff_coeff =
        uses_global_colicin_diff_coeff(cfg, cluster.release_mode)
            ? cfg.fixes.bacteriocin.D_free_colicin
            : free_diff_coeff_from_molecular_weight(cluster.molecular_weight);
  }
}

// Post-process a founder whose plasmids were attached by
// apply_founder_genotype. Explicit plasmid_overrides remain authoritative;
// otherwise the effective release mode decides whether the legacy global
// burst-colicin coefficient or the MW-scaled coefficient applies. Copying the
// global coefficient here also covers a continuous library plasmid whose
// experiment-scoped release override is applied after the legacy construction
// hook in configured_plasmid_cluster().
inline void apply_to_founder(Agent& agent,
                             const std::vector<std::string>& plasmids,
                             const SimulationConfig& cfg) {
  for (const std::string& plasmid_name : plasmids) {
    const PlasmidEntry* entry = PlasmidLibrary::find(plasmid_name);
    if (entry == nullptr) {
      continue;
    }
    for (BICluster& cluster : agent.genome.bi_loci) {
      if (cluster.toxin_id == entry->cluster.toxin_id) {
        apply_to_cluster(cluster, *entry, cfg);
      }
    }
  }
}

// Live audit patches construct founders inside the embedded Simulation,
// so there is no post-construction hook. Populate equivalent per-plasmid
// overrides in the copied live config for only the plasmids actually used;
// explicit user overrides (including a release-mode override, when that
// experiment-scoped field is available) are never overwritten.
inline void apply_to_live_config(SimulationConfig& live) {
  for (const auto& strain : live.initial_strains) {
    for (const std::string& plasmid_name : strain.plasmids) {
      const PlasmidEntry* entry = PlasmidLibrary::find(plasmid_name);
      if (entry == nullptr) {
        continue;
      }
      auto& values = live.plasmid_overrides[entry->name];
      if (!values.retardation.has_value()) {
        values.retardation = charge_retardation(
            entry->cluster.pI, live.fixes.bacteriocin.mucin_charge.ph);
      }
      const ReleaseMode effective_release_mode =
          values.release_mode.value_or(entry->cluster.release_mode);
      if (!values.diff_coeff.has_value()) {
        values.diff_coeff =
            uses_global_colicin_diff_coeff(live, effective_release_mode)
                ? live.fixes.bacteriocin.D_free_colicin
                : free_diff_coeff_from_molecular_weight(
                      entry->cluster.molecular_weight);
      }
    }
  }
}

}  // namespace gutibm::mucin_diffusivity

#endif  // GUTIBM_LAYER2_MUCIN_DIFFUSIVITY_H
