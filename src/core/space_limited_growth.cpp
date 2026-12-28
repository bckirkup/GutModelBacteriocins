/* -----------------------------------------------------------------------
   GutIBM – Local occupied-volume growth attenuation helpers
   ----------------------------------------------------------------------- */

#include "space_limited_growth.h"

#include "agent.h"
#include "domain.h"
#include "spatial_hash.h"

#include <algorithm>
#include <cmath>
#include <unordered_set>

namespace gutibm::space_limited_growth {

namespace {

Real spherical_cap_volume(Real cap_height, Real sphere_radius) {
  if (cap_height <= 0.0) return 0.0;
  const Real h = std::min(cap_height, 2.0 * sphere_radius);
  return PI * h * h * (sphere_radius - h / 3.0);
}

}  // namespace

Real accessible_probe_volume(
    Real center_z, Real probe_radius, Real z_lo, Real z_hi) {
  if (probe_radius <= 0.0 || z_hi <= z_lo) return 0.0;
  const Real full = 4.0 * PI * probe_radius * probe_radius * probe_radius / 3.0;
  const Real below = z_lo - (center_z - probe_radius);
  const Real above = (center_z + probe_radius) - z_hi;
  const Real clipped = full
      - spherical_cap_volume(below, probe_radius)
      - spherical_cap_volume(above, probe_radius);
  return std::max(0.0, clipped);
}

Real occupied_volume_fraction(
    const Agent& focal, const AgentPool& agents, const SpatialHash& hash,
    const Domain& domain, Real probe_radius,
    const std::vector<Real>* biomass_snapshot) {
  if (probe_radius <= 0.0) return 0.0;
  const Real accessible = accessible_probe_volume(
      focal.x[2], probe_radius, domain.lo()[2], domain.hi()[2]);
  if (accessible <= 0.0) return 0.0;

  const auto candidates = hash.query_radius_periodic_xy(
      focal.x, probe_radius, domain.config().periodic[0],
      domain.config().periodic[1]);
  const Real r2 = probe_radius * probe_radius;
  Real occupied = 0.0;
  std::unordered_set<TagID> seen;
  for (const Int idx : candidates) {
    if (idx < 0 || idx >= agents.size()) continue;
    const Agent& other = agents[idx];
    if (!seen.insert(other.identity.tag).second) continue;
    if (domain.min_image_dist_sq(focal.x, other.x) > r2) continue;
    const Real biomass = (
        biomass_snapshot != nullptr
        && idx < static_cast<Int>(biomass_snapshot->size()))
        ? (*biomass_snapshot)[static_cast<size_t>(idx)]
        : other.biomass;
    occupied += biomass / CELL_DENSITY_DEFAULT;
  }
  return occupied / accessible;
}

Real projected_cell_area(Real biomass) {
  if (biomass <= 0.0) return 0.0;
  const Real volume = biomass / CELL_DENSITY_DEFAULT;
  const Real radius = std::cbrt(3.0 * volume / (4.0 * PI));
  return PI * radius * radius;
}

Real projected_areal_occupancy_fraction(
    const Agent& focal, const AgentPool& agents, const SpatialHash& hash,
    const Domain& domain, Real probe_radius, Real slab_height_m,
    const std::vector<Real>* biomass_snapshot) {
  if (probe_radius <= 0.0) return 0.0;
  const Real probe_area = PI * probe_radius * probe_radius;
  const auto candidates = hash.query_cylinder_periodic_xy(
      focal.x, probe_radius, slab_height_m, domain.config().periodic[0],
      domain.config().periodic[1]);
  const Real r2 = probe_radius * probe_radius;
  const Real half_slab = 0.5 * slab_height_m;
  Real occupied_area = 0.0;
  std::unordered_set<TagID> seen;
  seen.insert(focal.identity.tag);
  for (const Int idx : candidates) {
    if (idx < 0 || idx >= agents.size()) continue;
    const Agent& other = agents[idx];
    if (!seen.insert(other.identity.tag).second) continue;
    const Vec3 delta = domain.min_image_delta(focal.x, other.x);
    if (delta[0] * delta[0] + delta[1] * delta[1] > r2) continue;
    if (slab_height_m > 0.0 && std::abs(delta[2]) > half_slab) continue;
    const Real biomass = (
        biomass_snapshot != nullptr
        && idx < static_cast<Int>(biomass_snapshot->size()))
        ? (*biomass_snapshot)[static_cast<size_t>(idx)]
        : other.biomass;
    occupied_area += projected_cell_area(biomass);
  }
  return occupied_area / probe_area;
}

Real free_volume_factor(Real occupied_fraction,
                        Real arrest_volume_fraction) {
  if (arrest_volume_fraction <= 0.0) return 0.0;
  return std::max(0.0, 1.0 - occupied_fraction / arrest_volume_fraction);
}

}  // namespace gutibm::space_limited_growth
