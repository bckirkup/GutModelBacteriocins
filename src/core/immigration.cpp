#include "immigration.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>

#ifdef GUTIBM_MPI
#include <mpi.h>
#endif

namespace gutibm {

void ImmigrationEngine::validate(const ImmigrationConfig& immigration,
                                 Int initial_strain_count, const Vec3& lo,
                                 const Vec3& hi) const {
  if (!immigration.enabled) return;
  if (immigration.count < 0) {
    throw ConfigError("immigration.count must be non-negative");
  }
  if (immigration.strain_index < 0 ||
      immigration.strain_index >= initial_strain_count) {
    throw ConfigError("immigration.strain_index is outside initial_strains");
  }
  if (immigration.placement == "at_distance" &&
      immigration.distance <= 0.0) {
    throw ConfigError("immigration.distance must be positive for at_distance");
  }
  if (immigration.placement == "z_slab" &&
      immigration.z_min >= immigration.z_max) {
    throw ConfigError("immigration.z_min must be less than z_max");
  }
  if (immigration.placement == "z_slab" &&
      (immigration.z_min < lo[2] || immigration.z_max > hi[2])) {
    throw ConfigError(std::format(
        "immigration z_slab band [{}, {}] lies outside domain z [{}, {}]",
        immigration.z_min, immigration.z_max, lo[2], hi[2]));
  }
  if (immigration.distance_tolerance < 0.0 ||
      immigration.rate < 0.0) {
    throw ConfigError("immigration tolerance and rate must be non-negative");
  }
}

std::vector<Vec3> ImmigrationEngine::anchors(
    const ImmigrationConfig& immigration, const AgentPool& agents,
    const Domain& domain, Int global_live_count) const {
  if (global_live_count <= 0) return {};
  if (immigration.distance_reference == "centroid") {
    return {centroid_anchor(agents, domain, global_live_count)};
  }
  return support_anchors(agents, domain);
}

Vec3 ImmigrationEngine::centroid_anchor(const AgentPool& agents,
                                         const Domain& domain,
                                         Int global_live_count) const {
#ifndef GUTIBM_MPI
  (void)domain;
#endif
  Vec3 local_sum = {0.0, 0.0, 0.0};
  for (const Agent& agent : agents) {
    if (agent.state == PhenoState::DEAD) continue;
    for (Int axis = 0; axis < 3; ++axis) local_sum[axis] += agent.x[axis];
  }
  Vec3 global_sum = local_sum;
#ifdef GUTIBM_MPI
  if (domain.nprocs() > 1) {
    MPI_Allreduce(local_sum.data(), global_sum.data(), 3, MPI_DOUBLE,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  for (Real& value : global_sum) {
    value /= static_cast<Real>(global_live_count);
  }
  return global_sum;
}

std::vector<Vec3> ImmigrationEngine::support_anchors(
    const AgentPool& agents, const Domain& domain) const {
#ifndef GUTIBM_MPI
  (void)domain;
#endif
  constexpr std::array<Vec3, 6> directions = {
      Vec3{1.0, 0.0, 0.0}, Vec3{-1.0, 0.0, 0.0},
      Vec3{0.0, 1.0, 0.0}, Vec3{0.0, -1.0, 0.0},
      Vec3{0.0, 0.0, 1.0}, Vec3{0.0, 0.0, -1.0}};
  std::array<Vec3, directions.size()> local_support{};
  std::array<Real, directions.size()> local_best;
  local_best.fill(-std::numeric_limits<Real>::max());
  for (const Agent& agent : agents) {
    if (agent.state == PhenoState::DEAD) continue;
    for (size_t i = 0; i < directions.size(); ++i) {
      const Real projection = agent.x[0] * directions[i][0]
                            + agent.x[1] * directions[i][1]
                            + agent.x[2] * directions[i][2];
      if (projection > local_best[i]) {
        local_best[i] = projection;
        local_support[i] = agent.x;
      }
    }
  }
  std::vector<Vec3> sampled(local_support.begin(), local_support.end());
#ifdef GUTIBM_MPI
  if (const Int nprocs = domain.nprocs(); nprocs > 1) {
    const auto local_values = static_cast<Int>(sampled.size() * 3);
    std::vector<Int> counts(static_cast<size_t>(nprocs));
    MPI_Allgather(&local_values, 1, MPI_INT, counts.data(), 1, MPI_INT,
                  MPI_COMM_WORLD);
    std::vector displacements(static_cast<size_t>(nprocs), Int{0});
    Int total_values = 0;
    for (Int rank = 0; rank < nprocs; ++rank) {
      displacements[static_cast<size_t>(rank)] = total_values;
      total_values += counts[static_cast<size_t>(rank)];
    }
    std::vector<Real> gathered_values(static_cast<size_t>(total_values));
    MPI_Allgatherv(sampled.empty() ? nullptr : sampled.front().data(),
                   local_values, MPI_DOUBLE, gathered_values.data(),
                   counts.data(), displacements.data(), MPI_DOUBLE,
                   MPI_COMM_WORLD);
    std::vector<Vec3> anchors;
    anchors.reserve(static_cast<size_t>(total_values / 3));
    for (Int i = 0; i < total_values; i += 3) {
      anchors.emplace_back(Vec3{
          {gathered_values[static_cast<size_t>(i)],
           gathered_values[static_cast<size_t>(i + 1)],
           gathered_values[static_cast<size_t>(i + 2)]}});
    }
    return anchors;
  }
#endif
  return sampled;
}

void ImmigrationEngine::reduce_distances(
    const ImmigrationConfig& immigration,
    const std::vector<Vec3>& candidates, std::vector<Real>& distances_sq,
    const AgentPool& agents, const Domain& domain) const {
  if (immigration.distance_reference == "centroid") {
    Vec3 centroid = {0.0, 0.0, 0.0};
    Int local_count = 0;
    for (const Agent& agent : agents) {
      if (agent.state == PhenoState::DEAD) continue;
      for (Int axis = 0; axis < 3; ++axis) centroid[axis] += agent.x[axis];
      ++local_count;
    }
#ifdef GUTIBM_MPI
    if (domain.nprocs() > 1) {
      Vec3 global_sum = {0.0, 0.0, 0.0};
      Int global_count = 0;
      MPI_Allreduce(centroid.data(), global_sum.data(), 3, MPI_DOUBLE,
                    MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(&local_count, &global_count, 1, MPI_INT, MPI_SUM,
                    MPI_COMM_WORLD);
      centroid = global_sum;
      local_count = global_count;
    }
#endif
    if (local_count > 0) {
      for (Real& value : centroid) value /= static_cast<Real>(local_count);
      for (size_t i = 0; i < candidates.size(); ++i) {
        distances_sq[i] = domain.min_image_dist_sq(candidates[i], centroid);
      }
    }
  } else {
    for (size_t i = 0; i < candidates.size(); ++i) {
      Real nearest = std::numeric_limits<Real>::max();
      for (const Agent& agent : agents) {
        if (agent.state == PhenoState::DEAD) continue;
        nearest = std::min(
            nearest, domain.min_image_dist_sq(candidates[i], agent.x));
      }
      distances_sq[i] = nearest;
    }
  }
#ifdef GUTIBM_MPI
  if (domain.nprocs() > 1) {
    MPI_Allreduce(MPI_IN_PLACE, distances_sq.data(),
                  static_cast<int>(distances_sq.size()), MPI_DOUBLE, MPI_MIN,
                  MPI_COMM_WORLD);
  }
#endif
}

// MPI contract: rng_ is replicated and never observes rank-local state, so
// every rank agrees on event counts and candidates. When an event fires, every
// rank also participates in the replicated anchor Allgatherv before the
// distance reduction. Both collectives are unconditional for that event. Only
// the owning rank constructs a cell; AgentPool::next_tag() supplies that rank's
// stride stream, making IDs globally unique without migration duplicates.

Int immigration_event_count(const ImmigrationConfig& cfg, Int relative_step,
                            Real dt, RNG& rng) {
  if (!cfg.enabled) return 0;
  if (cfg.schedule == "pulse") return relative_step == cfg.step ? 1 : 0;
  return rng.poisson(std::max<Real>(0.0, cfg.rate * dt));
}

}  // namespace gutibm
