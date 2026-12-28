/* -----------------------------------------------------------------------
   GutIBM – Local occupied-volume growth attenuation helpers
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_SPACE_LIMITED_GROWTH_H
#define GUTIBM_SPACE_LIMITED_GROWTH_H

#include "types.h"

#include <vector>

namespace gutibm {

struct Agent;
class AgentPool;
class Domain;
class SpatialHash;

namespace space_limited_growth {

// Volume of a radius-`probe_radius` sphere intersected with the nonperiodic
// z interval [z_lo, z_hi]. Periodic lateral directions are unbounded in the
// minimum-image convention and therefore do not clip the probe.
[[nodiscard]] Real accessible_probe_volume(
    Real center_z, Real probe_radius, Real z_lo, Real z_hi);

// Occupied cell-volume fraction around `focal`, including the focal agent
// when present in the mechanics hash and counting each tag at most once.
[[nodiscard]] Real occupied_volume_fraction(
    const Agent& focal, const AgentPool& agents, const SpatialHash& hash,
    const Domain& domain, Real probe_radius,
    const std::vector<Real>* biomass_snapshot = nullptr);

// Projected 2D cross-sectional area pi * R^2 from cell wet biomass.
[[nodiscard]] Real projected_cell_area(Real biomass);

// Neighbor-only (j != focal) projected 2D areal occupancy fraction inside a
// periodic-XY cylinder of radius `probe_radius` and z half-height
// `slab_height_m` (`0.0` = full patch column), deduplicated by agent tag.
[[nodiscard]] Real projected_areal_occupancy_fraction(
    const Agent& focal, const AgentPool& agents, const SpatialHash& hash,
    const Domain& domain, Real probe_radius, Real slab_height_m,
    const std::vector<Real>* biomass_snapshot = nullptr);

[[nodiscard]] Real free_volume_factor(Real occupied_fraction,
                                      Real arrest_volume_fraction);

}  // namespace space_limited_growth
}  // namespace gutibm

#endif  // GUTIBM_SPACE_LIMITED_GROWTH_H
