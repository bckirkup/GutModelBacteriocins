/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A3):
   Decoupled mucus barrier validation, 2D patch lattice, genotype-aware
   dual-stratum PatchTableV2 stepping, G3 order-invariant reduction, and
   read-only PR-A4b / PR-A5 ecology/snapshot contracts.
   ----------------------------------------------------------------------- */

#include "segment.h"

#include "error.h"
#include "input_parser.h"
#include "interfaces_v2.h"
#include "patch_table_v2.h"
#include "simulation.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <ranges>
#include <string_view>

namespace gutibm {

namespace {

constexpr Real kStratumExchangeRatePerS = 5.0e-5;
constexpr Real kLatticeEmigHalfCells = 10.0;
constexpr Real kMinCapacityCells = 1.0;

constexpr std::array<std::pair<Int, Int>, 8> kMooreOffsets = {{
    {-1, -1}, {0, -1}, {1, -1},
    {-1, 0},           {1, 0},
    {-1, 1},  {0, 1},  {1, 1},
}};

uint64_t splitmix64_local(uint64_t x) noexcept {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

uint64_t combine_u64(uint64_t h, uint64_t v) noexcept {
  return splitmix64_local(h ^ v);
}

uint64_t combine_real(uint64_t h, Real v) noexcept {
  const auto canonical = (v == 0.0) ? 0.0 : static_cast<double>(v);
  return combine_u64(h, std::bit_cast<uint64_t>(canonical));
}

[[nodiscard]] bool is_valid_sentinel_or_unit(Real v) noexcept {
  if (!std::isfinite(v)) return false;
  if (v == -1.0) return true;
  return v >= 0.0 && v <= 1.0;
}

void scale_stratum_pair(
    std::pair<std::vector<Real>, std::vector<Real>>& counts, Real factor) {
  for (Real& value : counts.first) value *= factor;
  for (Real& value : counts.second) value *= factor;
}

[[nodiscard]] layer2::OxygenRegime resolve_oxygen_regime(
    std::string_view preset) noexcept {
  using enum layer2::OxygenRegime;
  if (preset == "anoxic" || preset == "o2_off") {
    return Anoxic;
  }
  if (preset == "tissue_robin_antibiotic_dtn" ||
      preset == "tissue_robin_antibiotic") {
    return TissueRobinAntibiotic;
  }
  if (preset == "tissue_robin_inflamed" ||
      preset == "tissue_robin_inflamed_dtn") {
    return TissueRobinInflamed;
  }
  return TissueRobinHealthy;
}

[[nodiscard]] layer2::GeometryStratum resolve_representative_stratum(
    const Layer2Config& c) noexcept {
  using enum layer2::GeometryStratum;
  return c.use_dualzone_150um_stratum ? ExposedDistal : Crypt;
}

[[nodiscard]] layer2::GeometryStratum resolve_patch_geometry_stratum(
    const Layer2Config& c,
    PatchType patch_type,
    const layer2::PatchTableV2* table) noexcept {
  using enum layer2::GeometryStratum;
  if (table != nullptr && table->is_schema_v2()) {
    switch (patch_type) {
      case PatchType::Crypt:
        return Crypt;
      case PatchType::ExposedProximal:
        return ExposedProximal;
      case PatchType::ExposedDistal:
        return ExposedDistal;
    }
  }
  return resolve_representative_stratum(c);
}

[[nodiscard]] Real reference_inner_depth_m(
    const Layer2Config& c, const layer2::PatchTableV2* table) {
  if (table == nullptr) {
    return c.patch_depth_m;
  }
  return table->lookup(1.0, resolve_oxygen_regime(c.live_oxygen_preset),
                       resolve_representative_stratum(c))
             .inner_thickness_um *
         1.0e-6;
}

[[nodiscard]] Real role_growth_multiplier(
    StrainColicinRole role,
    const layer2::ColicinKernelDefaultsV2& defaults) noexcept {
  using enum StrainColicinRole;
  switch (role) {
    case Producer:
      return std::max<Real>(0.0, 1.0 - defaults.plasmid_carriage_cost_mu_frac);
    case Resistant:
      return std::max<Real>(0.0, 1.0 - defaults.resistance_cost_mu_frac);
    case Neutral:
    case Sensitive:
      return 1.0;
  }
  return 1.0;
}

[[nodiscard]] StrainColicinRole infer_strain_role(
    const SimulationConfig::InitialStrain& strain,
    std::string_view active_receptor) noexcept {
  using enum StrainColicinRole;
  if (!strain.plasmids.empty()) {
    return Producer;
  }
  const auto target = receptor_type_from_name(active_receptor);
  if (!target.has_value()) {
    return Sensitive;
  }
  for (const auto& [name, expr] : strain.receptor_expression) {
    if (const auto rec = receptor_type_from_name(name);
        rec.has_value() && *rec == *target) {
      return receptor_expression_is_resistant(expr) ? Resistant : Sensitive;
    }
  }
  // Unspecified receptors default to expression 1.0 (sensitive), matching
  // src/genome/founder_genotype.cpp.
  return Sensitive;
}

[[nodiscard]] uint16_t clamp_u16_count(Real count) noexcept {
  if (!std::isfinite(count) || count <= 0.0) return 0;
  const Real rounded = std::round(count);
  if (constexpr auto kMaxU16 =
          static_cast<Real>(std::numeric_limits<uint16_t>::max());
      rounded >= kMaxU16) {
    return std::numeric_limits<uint16_t>::max();
  }
  return static_cast<uint16_t>(rounded);
}

[[nodiscard]] Real sum_vector(const std::vector<Real>& values) noexcept {
  Real total = 0.0;
  for (const Real v : values) {
    total += v;
  }
  return total;
}

[[nodiscard]] std::vector<Real> proportional_strain_split(
    Real total_cells,
    const std::vector<SimulationConfig::InitialStrain>& strains) {
  std::vector out(strains.size(), Real{0.0});
  if (total_cells <= 0.0 || strains.empty()) {
    return out;
  }
  Real weight_sum = 0.0;
  for (const auto& s : strains) {
    weight_sum += static_cast<Real>(std::max<Int>(s.count, 0));
  }
  if (weight_sum <= 0.0) {
    out[0] = total_cells;
    return out;
  }
  Real assigned = 0.0;
  const size_t last = strains.size() - 1;
  for (size_t i = 0; i < last; ++i) {
    const auto w = static_cast<Real>(std::max<Int>(strains[i].count, 0));
    out[i] = total_cells * (w / weight_sum);
    assigned += out[i];
  }
  out[last] = std::max<Real>(0.0, total_cells - assigned);
  return out;
}

struct PatchStepContext {
  Real dt = 0.0;
  Real patch_area_mm2 = 0.0;
  Real alpha_in = 0.0;
  Real r_out = 0.0;
  Real contraction_rate_per_s = 0.0;
  Real edge_shed_fraction = 0.0;
  Real ligand_conc_mol_m3 = 0.0;
  Real sos_rate_per_s = 0.0;
  Real p_local = 0.0;
  Real mucosal_acid_growth_scale = 1.0;
  bool use_microcolony_kinetics = false;
  std::array<Real, kPatchTypeCount> microcolony_k_per_mm2 = {4.8e4, 6.5e4,
                                                             5.9e4};
  Real microcolony_k_scale = 1.0;
  bool lattice_enabled = false;
  bool colicin_enabled = false;
  layer2::ReceptorType receptor = layer2::ReceptorType::BtuB;
  layer2::OxygenRegime o2_regime = layer2::OxygenRegime::TissueRobinHealthy;
  layer2::GeometryStratum geom_stratum =
      layer2::GeometryStratum::CecalCrypt60um;
};

struct PatchStepResult {
  std::vector<Real> d_inner;
  std::vector<Real> d_outer;
  std::vector<Real> emig_each_neighbor;
  std::vector<Real> emig_to_pool_single;
  std::vector<Real> emig_to_pool_fragment;
  Real emig_single_fraction = 1.0;
  Real births = 0.0;
  Real sos_lyses = 0.0;
  Real colicin_kills = 0.0;
  Real washout = 0.0;
};

struct RemovalRates {
  Real sos = 0.0;
  Real kill = 0.0;
  Real transfer = 0.0;
  Real emig = 0.0;
};

struct StratumRemoval {
  Real removed = 0.0;
  Real sos = 0.0;
  Real kill = 0.0;
  Real transfer = 0.0;
  Real emig = 0.0;
};

struct StratumRoleCounts {
  Real in_c = 0.0;
  Real in_s = 0.0;
  Real in_r = 0.0;
  Real out_c = 0.0;
  Real out_s = 0.0;
  Real out_r = 0.0;
};

struct SheddingRates {
  Real wash_single = 0.0;
  Real contract_fragment = 0.0;
};

[[nodiscard]] StratumRemoval compute_stratum_removal(Real n_cells,
                                                     const RemovalRates& rates,
                                                     Real dt) noexcept {
  StratumRemoval out;
  const Real r_tot = rates.sos + rates.kill + rates.transfer + rates.emig;
  if (n_cells <= 0.0 || r_tot <= 0.0 || dt <= 0.0) {
    return out;
  }
  out.removed = n_cells * (1.0 - std::exp(-r_tot * dt));
  const Real inv_tot = 1.0 / r_tot;
  out.sos = out.removed * (rates.sos * inv_tot);
  out.kill = out.removed * (rates.kill * inv_tot);
  out.transfer = out.removed * (rates.transfer * inv_tot);
  out.emig = out.removed * (rates.emig * inv_tot);
  return out;
}

[[nodiscard]] Real producer_total_in_patch(
    const Patch& patch,
    const std::vector<StrainColicinRole>& roles) noexcept {
  Real n_prod = 0.0;
  for (size_t s = 0; s < roles.size(); ++s) {
    if (roles[s] == StrainColicinRole::Producer) {
      n_prod += patch.n_inner_by_strain[s] + patch.n_outer_by_strain[s];
    }
  }
  return n_prod;
}

[[nodiscard]] Real gated_outer_emigration_rate(Real r_shed_base,
                                               Real n_out,
                                               bool lattice_enabled) noexcept {
  if (!lattice_enabled || n_out <= 0.0) {
    return r_shed_base;
  }
  const Real n_sq = n_out * n_out;
  constexpr Real kHalfSq = kLatticeEmigHalfCells * kLatticeEmigHalfCells;
  return r_shed_base * (n_sq / (n_sq + kHalfSq));
}

[[nodiscard]] PatchStepResult evaluate_patch_step(
    const Patch& patch,
    const layer2::PatchTableV2& table,
    const layer2::PatchTableEntryV2& entry,
    const std::vector<StrainColicinRole>& roles,
    const PatchStepContext& ctx,
    const SheddingRates& shed) {
  const size_t n_strains = roles.size();
  PatchStepResult res;
  res.d_inner.assign(n_strains, 0.0);
  res.d_outer.assign(n_strains, 0.0);
  res.emig_each_neighbor.assign(n_strains, 0.0);
  res.emig_to_pool_single.assign(n_strains, 0.0);
  res.emig_to_pool_fragment.assign(n_strains, 0.0);

  const Real n_in_tot = sum_vector(patch.n_inner_by_strain);
  const Real n_out_tot = sum_vector(patch.n_outer_by_strain);
  const Real n_tot = n_in_tot + n_out_tot;
  if (n_tot <= 0.0) {
    return res;
  }

  const Real f_producer = producer_total_in_patch(patch, roles) / n_tot;
  const Real rho_total =
      (ctx.patch_area_mm2 > 0.0) ? (n_tot / ctx.patch_area_mm2) : 0.0;
  const Real k_kill =
      ctx.colicin_enabled
          ? table.compute_colicin_kill_rate_per_s(
                entry, ctx.receptor, f_producer, rho_total,
                ctx.ligand_conc_mol_m3, ctx.r_out)
          : 0.0;

  Real k_in = std::max<Real>(
      kMinCapacityCells,
      layer2::PatchTableV2::capacity_inner_cells(entry, ctx.patch_area_mm2));
  Real k_out = std::max<Real>(
      kMinCapacityCells,
      layer2::PatchTableV2::capacity_outer_cells(entry, ctx.patch_area_mm2));
  if (ctx.use_microcolony_kinetics) {
    const Real k_table_tot = k_in + k_out;
    const Real inner_share =
        (k_table_tot > 0.0) ? (k_in / k_table_tot) : 0.25;
    const auto t_idx = static_cast<size_t>(to_underlying(patch.type));
    const Real k_target_tot = std::max<Real>(
        2.0 * kMinCapacityCells,
        ctx.microcolony_k_per_mm2[t_idx] * ctx.patch_area_mm2 *
            ctx.microcolony_k_scale);
    k_in = std::max<Real>(kMinCapacityCells, k_target_tot * inner_share);
    k_out = std::max<Real>(kMinCapacityCells,
                           k_target_tot * (1.0 - inner_share));
  }
  const Real g_in = std::max<Real>(0.0, 1.0 - n_in_tot / k_in);
  const Real g_out = std::max<Real>(0.0, 1.0 - n_out_tot / k_out);
  const Real r_out_to_in = ctx.alpha_in * kStratumExchangeRatePerS;
  const Real local_frac = ctx.lattice_enabled ? ctx.p_local : 0.0;
  const Real r_shed_base = shed.wash_single + shed.contract_fragment;
  const Real single_share =
      (r_shed_base > 0.0) ? (shed.wash_single / r_shed_base) : 1.0;
  res.emig_single_fraction = single_share;

  using enum StrainColicinRole;
  for (size_t s = 0; s < n_strains; ++s) {
    const StrainColicinRole role = roles[s];
    const Real n_in = patch.n_inner_by_strain[s];
    const Real n_out = patch.n_outer_by_strain[s];
    const Real mu_mult =
        role_growth_multiplier(role, table.colicin_defaults());
    const Real birth_in =
        n_in * entry.mu_eff_inner_per_s * mu_mult *
        ctx.mucosal_acid_growth_scale * g_in * ctx.dt;
    const Real birth_out =
        n_out * entry.mu_eff_outer_per_s * mu_mult *
        ctx.mucosal_acid_growth_scale * g_out * ctx.dt;

    const Real r_sos = (role == Producer) ? ctx.sos_rate_per_s : 0.0;
    const Real r_kill = (role == Sensitive) ? k_kill : 0.0;

    const StratumRemoval rem_in = compute_stratum_removal(
        n_in, {r_sos, r_kill, kStratumExchangeRatePerS, 0.0}, ctx.dt);
    const Real r_emig =
        gated_outer_emigration_rate(r_shed_base, n_out, ctx.lattice_enabled);
    const StratumRemoval rem_out = compute_stratum_removal(
        n_out, {r_sos, r_kill, r_out_to_in, r_emig}, ctx.dt);

    const Real edge_births =
        ctx.edge_shed_fraction * (birth_in + birth_out);
    res.d_inner[s] = birth_in * (1.0 - ctx.edge_shed_fraction) -
                     rem_in.removed + rem_out.transfer;
    res.d_outer[s] = birth_out * (1.0 - ctx.edge_shed_fraction) -
                     rem_out.removed + rem_in.transfer;
    res.emig_each_neighbor[s] = (rem_out.emig * local_frac) / 8.0;
    const Real to_pool = rem_out.emig * (1.0 - local_frac);
    res.emig_to_pool_single[s] =
        to_pool * single_share + edge_births;
    res.emig_to_pool_fragment[s] = to_pool * (1.0 - single_share);
    res.births += birth_in + birth_out;
    res.sos_lyses += rem_in.sos + rem_out.sos;
    res.colicin_kills += rem_in.kill + rem_out.kill;
  }
  return res;
}

[[nodiscard]] Int neighbor_patch_index(Int ix,
                                       Int iy,
                                       Int dx,
                                       Int dy,
                                       const Layer2Config& c) noexcept {
  Int nx_i = ix + dx;
  Int ny_i = iy + dy;
  if (c.lattice_periodic_bc) {
    nx_i = ((nx_i % c.lattice_nx) + c.lattice_nx) % c.lattice_nx;
    ny_i = ((ny_i % c.lattice_ny) + c.lattice_ny) % c.lattice_ny;
  } else {
    nx_i = std::clamp<Int>(nx_i, 0, c.lattice_nx - 1);
    ny_i = std::clamp<Int>(ny_i, 0, c.lattice_ny - 1);
  }
  return ny_i * c.lattice_nx + nx_i;
}

void add_vector_scaled(std::vector<Real>& dst,
                       const std::vector<Real>& src,
                       Real scale) noexcept {
  for (size_t s = 0; s < dst.size(); ++s) {
    dst[s] += src[s] * scale;
  }
}

void scatter_moore_neighbors(const Patch& source,
                             const std::vector<Real>& emig_each,
                             Real single_fraction,
                             const Layer2Config& c,
                             std::vector<Patch>& patches,
                             std::vector<Real>& d_pool_single,
                             std::vector<Real>& d_pool_fragment) noexcept {
  for (const auto& [dx, dy] : kMooreOffsets) {
    const Int nb_idx = neighbor_patch_index(source.ix, source.iy, dx, dy, c);
    if (Patch& nb = patches[static_cast<size_t>(nb_idx)];
        !nb.live && nb.focal_active && nb.status == PatchStatus::Active) {
      add_vector_scaled(nb.n_outer_by_strain, emig_each, 1.0);
      continue;
    }
    add_vector_scaled(d_pool_single, emig_each, single_fraction);
    add_vector_scaled(d_pool_fragment, emig_each, 1.0 - single_fraction);
  }
}

void accumulate_role_count(StrainColicinRole role,
                           Real value,
                           Real& c_out,
                           Real& s_out,
                           Real& r_out) noexcept {
  using enum StrainColicinRole;
  switch (role) {
    case Producer:
      c_out += value;
      break;
    case Resistant:
      r_out += value;
      break;
    case Neutral:
    case Sensitive:
      s_out += value;
      break;
  }
}

void add_agent_to_role_counts(const Agent& agent,
                              Real inner_depth_m,
                              std::optional<ReceptorType> active_receptor,
                              StratumRoleCounts& counts) noexcept {
  using enum StrainColicinRole;
  const bool is_inner = agent.flags.in_crypt || agent.x[2] < inner_depth_m;
  StrainColicinRole role = Sensitive;
  if (!agent.genome.bi_loci.empty()) {
    role = Producer;
  } else if (active_receptor.has_value()) {
    if (const auto rec_idx = static_cast<size_t>(to_underlying(*active_receptor));
        rec_idx < agent.genome.receptor_expression.size() &&
        receptor_expression_is_resistant(
            agent.genome.receptor_expression[rec_idx])) {
      role = Resistant;
    }
  } else if (agent.state == PhenoState::RESISTANT) {
    role = Resistant;
  }
  if (is_inner) {
    accumulate_role_count(role, 1.0, counts.in_c, counts.in_s, counts.in_r);
  } else {
    accumulate_role_count(role, 1.0, counts.out_c, counts.out_s, counts.out_r);
  }
}

template <typename Range>
void accumulate_agents(const Range& agents,
                       Real inner_depth_m,
                       std::optional<ReceptorType> active_receptor,
                       StratumRoleCounts& counts) noexcept {
  for (const auto& agent : agents) {
    if (agent.state != PhenoState::DEAD) {
      add_agent_to_role_counts(agent, inner_depth_m, active_receptor, counts);
    }
  }
}

template <typename Lookup>
void accumulate_live_census(const AgentPool& agents,
                            Real inner_depth_m,
                            const Lookup& strain_index,
                            Real occupancy_threshold,
                            SegmentEcologySummary& summary,
                            Int& inner_occupied,
                            Int& outer_occupied) {
  Real inner = 0.0;
  Real outer = 0.0;
  for (const auto& agent : agents) {
    if (agent.state == PhenoState::DEAD) continue;
    const auto idx = strain_index(agent.identity.type);
    if (!idx.has_value()) continue;
    if (agent.flags.in_crypt || agent.x[2] < inner_depth_m) {
      inner += 1.0;
    } else {
      outer += 1.0;
    }
    summary.cells_by_strain[*idx] += 1.0;
  }
  summary.inner_cells += inner;
  summary.outer_cells += outer;
  if (inner >= occupancy_threshold) ++inner_occupied;
  if (outer >= occupancy_threshold) ++outer_occupied;
}

struct GenotypeCensusState {
  SegmentEcologySummary& summary;
  Int& inner_occupied;
  Int& outer_occupied;
  Real occupancy_threshold;
};

void accumulate_continuous_patch_census(const Patch& patch,
                                        GenotypeCensusState& census) {
  const Real pin = sum_vector(patch.n_inner_by_strain);
  const Real pout = sum_vector(patch.n_outer_by_strain);
  census.summary.inner_cells += pin;
  census.summary.outer_cells += pout;
  if (pin >= census.occupancy_threshold) ++census.inner_occupied;
  if (pout >= census.occupancy_threshold) ++census.outer_occupied;
  add_vector_scaled(census.summary.cells_by_strain, patch.n_inner_by_strain,
                    1.0);
  add_vector_scaled(census.summary.cells_by_strain, patch.n_outer_by_strain,
                    1.0);
}

template <typename Lookup>
void accumulate_genotype_census(
    const std::vector<Patch>& patches,
    const std::map<Int, LivePatchState>& live,
    Real inner_depth_m,
    const Lookup& strain_index,
    GenotypeCensusState& census) {
  for (const auto& patch : patches) {
    if (!patch.live) {
      accumulate_continuous_patch_census(patch, census);
      continue;
    }
    const auto it = live.find(patch.id);
    if (it == live.end()) continue;
    accumulate_live_census(it->second.sim->agents(), inner_depth_m,
                           strain_index, census.occupancy_threshold,
                           census.summary, census.inner_occupied,
                           census.outer_occupied);
  }
}

[[nodiscard]] PatchStepContext build_patch_step_context(
    const Layer2Config& c,
    Real dt,
    Real alpha_in,
    Real r_out,
    Real contraction_rate_per_s,
    bool lattice_enabled,
    Real mucosal_acid_growth_scale) {
  PatchStepContext ctx;
  ctx.dt = dt;
  ctx.mucosal_acid_growth_scale =
      std::clamp<Real>(mucosal_acid_growth_scale, 0.0, 1.0);
  ctx.use_microcolony_kinetics = c.use_microcolony_kinetics;
  ctx.microcolony_k_per_mm2 = c.microcolony_k_per_mm2;
  ctx.microcolony_k_scale = c.microcolony_k_scale;
  ctx.patch_area_mm2 = layer2::PatchTableV2::patch_area_mm2_from_meters(
      c.patch_lateral_m, c.patch_lateral_m);
  ctx.alpha_in = alpha_in;
  ctx.r_out = r_out;
  ctx.contraction_rate_per_s = std::max<Real>(0.0, contraction_rate_per_s);
  ctx.edge_shed_fraction = c.edge_shed_fraction;
  ctx.ligand_conc_mol_m3 = c.colicin_ligand_conc_mol_m3;
  ctx.sos_rate_per_s = c.sos_basal_lysis_rate_per_s;
  ctx.p_local = c.lattice_p_local;
  ctx.lattice_enabled = lattice_enabled;
  ctx.colicin_enabled = c.colicin_enabled;
  ctx.receptor = layer2::receptor_type_from_string(c.colicin_receptor).value();
  ctx.o2_regime = resolve_oxygen_regime(c.live_oxygen_preset);
  ctx.geom_stratum = resolve_representative_stratum(c);
  return ctx;
}

[[nodiscard]] Int count_living_agents(const AgentPool& agents) noexcept {
  Int count = 0;
  for (const auto& a : agents) {
    if (a.state != PhenoState::DEAD) ++count;
  }
  return count;
}

}  // namespace

// ── PR-A3 Option B Config Validation ─────────────────────────────────────────

void validate_layer2_option_b_config(const Layer2Config& c) {
  if (!is_valid_sentinel_or_unit(c.inner_penetration)) {
    throw ConfigError(
        "layer2.inner_penetration must be -1 (legacy) or finite in [0, 1]");
  }
  if (!is_valid_sentinel_or_unit(c.outer_retention)) {
    throw ConfigError(
        "layer2.outer_retention must be -1 (legacy) or finite in [0, 1]");
  }
  if (c.lattice_nx <= 0 || c.lattice_ny <= 0) {
    throw ConfigError("layer2.lattice_nx and lattice_ny must be > 0");
  }
  if (c.lattice_enabled &&
      static_cast<int64_t>(c.lattice_nx) * static_cast<int64_t>(c.lattice_ny) !=
          static_cast<int64_t>(c.n_patches)) {
    throw ConfigError(std::format(
        "layer2.lattice_nx * lattice_ny ({} * {}) must equal n_patches ({})",
        c.lattice_nx, c.lattice_ny, c.n_patches));
  }
  if (!std::isfinite(c.patch_spacing_um) || c.patch_spacing_um <= 0.0) {
    throw ConfigError("layer2.patch_spacing_um must be finite and > 0");
  }
  if (!std::isfinite(c.lattice_p_local) || c.lattice_p_local < 0.0 ||
      c.lattice_p_local > 1.0) {
    throw ConfigError("layer2.lattice_p_local must be finite and in [0, 1]");
  }
  if (c.use_patch_table_v2 && c.patch_table_v2_path.empty() &&
      !c.allow_reference_patch_table_v2) {
    throw ConfigError(
        "layer2.use_patch_table_v2 requires layer2.patch_table_v2_path "
        "(or explicit allow_reference_patch_table_v2=true for unit tests)");
  }
  if (!layer2::receptor_type_from_string(c.colicin_receptor).has_value()) {
    throw ConfigError(std::format(
        "unknown layer2.colicin_receptor '{}': expected BtuB, FepA, CirA, or "
        "FhuA",
        c.colicin_receptor));
  }
  if (!std::isfinite(c.colicin_ligand_conc_mol_m3) ||
      c.colicin_ligand_conc_mol_m3 < 0.0) {
    throw ConfigError(
        "layer2.colicin_ligand_conc_mol_m3 must be finite and >= 0");
  }
  if (!std::isfinite(c.sos_basal_lysis_rate_per_s) ||
      c.sos_basal_lysis_rate_per_s < 0.0) {
    throw ConfigError(
        "layer2.sos_basal_lysis_rate_per_s must be finite and >= 0");
  }
  const bool has_explicit_t_unit = !std::isnan(c.t_unit_patch_mol_m3);
  if (has_explicit_t_unit &&
      (!std::isfinite(c.t_unit_patch_mol_m3) || c.t_unit_patch_mol_m3 <= 0.0)) {
    throw ConfigError(
        "layer2.t_unit_patch_mol_m3 must be finite and > 0 when specified");
  }
  if (!c.t_unit_recalibration_status.empty() &&
      !interfaces_v2::t_unit_recalibration_status_from_string(
           c.t_unit_recalibration_status)
           .has_value()) {
    throw ConfigError(std::format(
        "unknown layer2.t_unit_recalibration_status '{}': expected "
        "PENDING_POST_TRACK_D_RECALIBRATION or CALIBRATED_POST_TRACK_D",
        c.t_unit_recalibration_status));
  }
  if (has_explicit_t_unit && c.t_unit_recalibration_status.empty()) {
    throw ConfigError(
        "layer2.t_unit_patch_mol_m3 requires explicit "
        "layer2.t_unit_recalibration_status");
  }
  if (c.colicin_enabled) {
    const bool has_table_file =
        c.use_patch_table_v2 && !c.patch_table_v2_path.empty();
    if (!has_explicit_t_unit && !has_table_file) {
      throw ConfigError(
          "T_unit_patch_mol_m3 and t_unit_recalibration_status must be "
          "explicitly JSON-injected when layer2.colicin_enabled=true");
    }
  }
}

// ── Strain Mapping, Reseed Routing, Extinction & V2 Live Audit Helpers ───────

std::optional<size_t> MucusSegment::strain_index_for_type(
    Int strain_type) const noexcept {
  if (cfg_ == nullptr) return std::nullopt;
  const auto& strains = cfg_->initial_strains;
  for (size_t s = 0; s < strains.size(); ++s) {
    if (strains[s].type == strain_type) {
      return s;
    }
  }
  return std::nullopt;
}

bool MucusSegment::insert_agents_into_genotype_patch(
    Patch& dest,
    const std::vector<Agent>& cells) {
  std::vector arrival_counts(strain_roles_.size(), Real{0.0});
  for (const auto& cell : cells) {
    const auto idx = strain_index_for_type(cell.identity.type);
    if (!idx.has_value()) {
      return false;
    }
    arrival_counts[*idx] += 1.0;
  }
  add_vector_scaled(dest.n_outer_by_strain, arrival_counts, 1.0);
  cont_ledger_.external_arrivals += static_cast<Real>(cells.size());
  return true;
}

void MucusSegment::set_continuous_pool_exit_sink(
    std::function<void(const std::vector<Real>&)> sink) {
  continuous_pool_exit_sink_ = std::move(sink);
}

Real MucusSegment::total_exact_mucosal_cells() const {
  if (!genotype_tabulated_active_) {
    const SegmentObservables stocks = observables();
    return static_cast<Real>(stocks.patch_cells + stocks.pool_cells);
  }
  Real exact_total = total_continuous_cells();
  for (const auto& [patch_id, st] : live_) {
    (void)patch_id;
    exact_total += static_cast<Real>(count_living_agents(st.sim->agents()));
  }
  for (const auto& pkt : pool_) {
    exact_total += static_cast<Real>(pkt.cells.size());
  }
  return exact_total;
}

bool MucusSegment::is_population_extinct() const {
  return total_exact_mucosal_cells() <= 0.0;
}

void MucusSegment::reset_live_genotype_shadow_from_live(Int patch_id) {
  const auto it = live_.find(patch_id);
  if (it == live_.end()) return;
  const Layer2Config& c = cfg_->layer2;
  const Real inner_depth_m = reference_inner_depth_m(c, table_v2_.get());
  const size_t n_strains = strain_roles_.size();
  std::vector in_v(n_strains, Real{0.0});
  std::vector out_v(n_strains, Real{0.0});
  for (const auto& agent : it->second.sim->agents()) {
    if (agent.state == PhenoState::DEAD) continue;
    const auto idx = strain_index_for_type(agent.identity.type);
    if (!idx.has_value()) continue;
    if (agent.flags.in_crypt || agent.x[2] < inner_depth_m) {
      in_v[*idx] += 1.0;
    } else {
      out_v[*idx] += 1.0;
    }
  }
  live_genotype_shadows_.insert_or_assign(
      patch_id, std::make_pair(std::move(in_v), std::move(out_v)));
}

void MucusSegment::audit_check_genotype() {
  const auto& c = cfg_->layer2;
  for (const auto& [id, st] : live_) {
    const Int n_live = count_living_agents(st.sim->agents());
    Real n_shadow_real = 0.0;
    if (const auto it = live_genotype_shadows_.find(id);
        it != live_genotype_shadows_.end()) {
      n_shadow_real =
          sum_vector(it->second.first) + sum_vector(it->second.second);
    }
    const auto n_shadow = static_cast<Int>(std::llround(n_shadow_real));
    const Real denom = std::max<Real>(n_shadow_real, 1.0);
    const Real rel = std::abs(static_cast<Real>(n_live) - n_shadow_real) / denom;
    audit_records_.emplace_back(time_, id, n_live, n_shadow, rel);
    if (rel > c.audit.tolerance && c.audit.halt_on_exceed) {
      terminate(TerminationCause::AuditDivergence,
                std::format("audit patch {} diverged: live={} shadow={} "
                            "(rel {:.3f} > {:.3f})",
                            id, n_live, n_shadow, rel, c.audit.tolerance));
      return;
    }
    reset_live_genotype_shadow_from_live(id);
  }
}

// ── Genotype-Aware Dual-Stratum & 2D Lattice Initialization ──────────────────

void MucusSegment::seed_continuous_pool_from_packets(size_t n_strains) {
  pool_single_by_strain_.assign(n_strains, 0.0);
  pool_fragment_by_strain_.assign(n_strains, 0.0);
  for (const auto& pkt : pool_) {
    std::vector<Real>& bucket = (pkt.kind == PacketKind::Fragment)
                                    ? pool_fragment_by_strain_
                                    : pool_single_by_strain_;
    for (const auto& cell : pkt.cells) {
      if (const auto idx = strain_index_for_type(cell.identity.type);
          idx.has_value()) {
        bucket[*idx] += 1.0;
      }
    }
  }
  pool_by_strain_.assign(n_strains, 0.0);
  for (size_t s = 0; s < n_strains; ++s) {
    pool_by_strain_[s] =
        pool_single_by_strain_[s] + pool_fragment_by_strain_[s];
  }
  pool_.clear();
}

void MucusSegment::init_genotype_tabulated() {
  const Layer2Config& c = cfg_->layer2;
  genotype_tabulated_active_ = true;

  if (c.use_patch_table_v2 && !c.patch_table_v2_path.empty()) {
    table_v2_ = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::load_and_verify(
            c.patch_table_v2_path, cfg_->fixes.metabolism.yield_carbon,
            cfg_->fixes.metabolism.acid_inhibition_enabled,
            layer2::PatchTableV2::kReferenceOxygenPresetHash, false,
            c.allow_legacy_v1_schema));
  } else {
    table_v2_ = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::make_reference_default_for_tests());
  }
  if (!std::isnan(c.t_unit_patch_mol_m3)) {
    const auto status = interfaces_v2::t_unit_recalibration_status_from_string(
        c.t_unit_recalibration_status);
    if (!status.has_value()) {
      throw ConfigError(
          "layer2.t_unit_patch_mol_m3 requires valid "
          "layer2.t_unit_recalibration_status");
    }
    table_v2_->override_t_unit_patch(c.t_unit_patch_mol_m3, *status);
  }
  if (c.colicin_enabled && !table_v2_->colicin_defaults().has_t_unit_patch()) {
    throw ConfigError(
        "T_unit_patch_mol_m3 and t_unit_recalibration_status must be "
        "explicitly JSON-injected when layer2.colicin_enabled=true");
  }
  patch_table_version_ = table_v2_->provenance().schema_version;

  const size_t n_strains = cfg_->initial_strains.size();
  strain_roles_.clear();
  if (!c.strain_colicin_roles.empty()) {
    if (c.strain_colicin_roles.size() != n_strains) {
      throw ConfigError(std::format(
          "layer2.strain_colicin_roles size ({}) must match initial_strains "
          "size ({})",
          c.strain_colicin_roles.size(), n_strains));
    }
    strain_roles_ = c.strain_colicin_roles;
  } else {
    strain_roles_.reserve(n_strains);
    for (const auto& strain : cfg_->initial_strains) {
      strain_roles_.push_back(infer_strain_role(strain, c.colicin_receptor));
    }
  }

  const Real alpha_in = effective_inner_penetration();
  for (size_t i = 0; i < patches_.size(); ++i) {
    Patch& patch = patches_[i];
    patch.ix = c.lattice_enabled ? (static_cast<Int>(i) % c.lattice_nx)
                                 : static_cast<Int>(i);
    patch.iy = c.lattice_enabled ? (static_cast<Int>(i) / c.lattice_nx) : 0;
    patch.n_inner_by_strain.assign(n_strains, 0.0);
    patch.n_outer_by_strain.assign(n_strains, 0.0);
    if (patch.live || patch.colonists.empty()) continue;

    const auto shares = proportional_strain_split(
        static_cast<Real>(patch.colonists.size()), cfg_->initial_strains);
    const Real inner_frac =
        (patch.type == PatchType::Crypt) ? alpha_in : (0.5 * alpha_in);
    add_vector_scaled(patch.n_inner_by_strain, shares, inner_frac);
    add_vector_scaled(patch.n_outer_by_strain, shares, 1.0 - inner_frac);
    patch.colonists.clear();
  }

  seed_continuous_pool_from_packets(n_strains);

  live_genotype_shadows_.clear();
  for (const auto& [patch_id, st] : live_) {
    (void)st;
    reset_live_genotype_shadow_from_live(patch_id);
  }

  reset_ecology_baseline();
}

void MucusSegment::reset_ecology_baseline() {
  cont_ledger_ = {};
  cont_ledger_.initial_cells = total_continuous_cells();
  cum_sos_lyses_ = 0.0;
  cum_colicin_kills_ = 0.0;
  max_ledger_rel_err_ = 0.0;
  f_producer_initial_ = f_producer();
}

void MucusSegment::set_patch_strain_counts(Int patch_id,
                                           const std::vector<Real>& n_inner,
                                           const std::vector<Real>& n_outer) {
  if (!genotype_tabulated_active_) {
    throw ConfigError(
        "set_patch_strain_counts requires genotype_aware_tabulated mode");
  }
  if (patch_id < 0 || static_cast<size_t>(patch_id) >= patches_.size()) {
    throw ConfigError(
        std::format("set_patch_strain_counts patch_id {} out of range",
                    patch_id));
  }
  const size_t n_strains = strain_roles_.size();
  if (n_inner.size() != n_strains || n_outer.size() != n_strains) {
    throw ConfigError(
        "set_patch_strain_counts strain vector length mismatch");
  }
  for (size_t s = 0; s < n_strains; ++s) {
    if (!std::isfinite(n_inner[s]) || n_inner[s] < 0.0 ||
        !std::isfinite(n_outer[s]) || n_outer[s] < 0.0) {
      throw ConfigError(
          "set_patch_strain_counts requires finite non-negative counts");
    }
  }
  Patch& patch = patches_[static_cast<size_t>(patch_id)];
  patch.n_inner_by_strain = n_inner;
  patch.n_outer_by_strain = n_outer;
  patch.baseline_count = patch_count(patch);
  if (step_count_ == 0) {
    reset_ecology_baseline();
  }
}

void MucusSegment::deposit_to_outer_stratum(
    const std::vector<Real>& cells_by_strain) {
  if (!genotype_tabulated_active_) {
    throw ConfigError(
        "deposit_to_outer_stratum requires genotype_aware_tabulated mode");
  }
  if (const size_t n_strains = strain_roles_.size();
      cells_by_strain.size() != n_strains) {
    throw ConfigError(
        "deposit_to_outer_stratum strain vector length mismatch");
  }
  Real added_total = 0.0;
  for (const Real v : cells_by_strain) {
    if (!std::isfinite(v) || v < 0.0) {
      throw ConfigError(
          "deposit_to_outer_stratum requires finite non-negative counts");
    }
    added_total += v;
  }
  if (added_total <= 0.0) return;

  Int active_tabulated = 0;
  for (const auto& patch : patches_) {
    if (!patch.live && patch.focal_active &&
        patch.status == PatchStatus::Active) {
      ++active_tabulated;
    }
  }
  if (active_tabulated == 0) {
    add_vector_scaled(pool_single_by_strain_, cells_by_strain, 1.0);
    add_vector_scaled(pool_by_strain_, cells_by_strain, 1.0);
  } else {
    const Real inv_n = 1.0 / static_cast<Real>(active_tabulated);
    for (auto& patch : patches_) {
      if (patch.live || !patch.focal_active ||
          patch.status != PatchStatus::Active) {
        continue;
      }
      add_vector_scaled(patch.n_outer_by_strain, cells_by_strain, inv_n);
    }
  }
  cont_ledger_.external_arrivals += added_total;
}

// ── Genotype-Aware Dual-Stratum & 2D Lattice Stepping (G3 Order-Invariant) ──

void MucusSegment::update_live_shadow_genotype(Int patch_id, Real dt) {
  const auto it = live_genotype_shadows_.find(patch_id);
  if (it == live_genotype_shadows_.end()) return;
  const Layer2Config& c = cfg_->layer2;
  const Patch& real_patch = patches_[static_cast<size_t>(patch_id)];
  Patch shadow_patch;
  shadow_patch.id = patch_id;
  shadow_patch.type = real_patch.type;
  shadow_patch.n_inner_by_strain = it->second.first;
  shadow_patch.n_outer_by_strain = it->second.second;

  const Real acid_scale =
      (table_v2_ != nullptr && !table_v2_->provenance().acid_inhibition_enabled)
          ? (1.0 - effective_mucosal_acid_inhibition())
          : 1.0;
  const PatchStepContext ctx = build_patch_step_context(
      c, dt, effective_inner_penetration(), effective_outer_retention(), 0.0,
      false, acid_scale);
  const auto entry = table_v2_->lookup(
      type_config(real_patch.type).supply_mult, ctx.o2_regime,
      resolve_patch_geometry_stratum(c, real_patch.type, table_v2_.get()));
  const SheddingRates shed{effective_single_cell_loss_per_s(real_patch.type),
                           0.0};
  const PatchStepResult res = evaluate_patch_step(
      shadow_patch, *table_v2_, entry, strain_roles_, ctx, shed);
  const Real f_keep = real_patch.disrupted
                          ? std::clamp<Real>(
                                1.0 - effective_agent_loss_fraction(
                                          real_patch.type),
                                0.0, 1.0)
                          : 1.0;
  const Real f_keep_inner =
      (real_patch.disrupted && !c.resolved_live_crypt_flow()) ? f_keep : 1.0;
  for (size_t s = 0; s < strain_roles_.size(); ++s) {
    it->second.first[s] =
        std::max<Real>(0.0, it->second.first[s] + res.d_inner[s]) *
        f_keep_inner;
    it->second.second[s] =
        std::max<Real>(0.0, it->second.second[s] + res.d_outer[s]) * f_keep;
  }
}

Real MucusSegment::apply_genotype_pool_phase(
    Real dt,
    const std::vector<Real>& d_pool_single,
    const std::vector<Real>& d_pool_fragment,
    Int active_tabulated) {
  const Layer2Config& c = cfg_->layer2;
  const size_t n_strains = strain_roles_.size();
  const Real k_decay =
      std::numbers::ln2 / std::max<Real>(c.transit_half_life_s, 1e-12);
  const Real r_pool_exit = k_decay * pool_exit_rate_scale();
  const Real reattach_base = k_decay * effective_reattach_prob_per_transit();
  const Real p_est_single = effective_establish_prob_single();
  const Real p_est_frag = std::min<Real>(
      1.0, p_est_single * std::max<Real>(1.0, c.establish_ratio));
  const Real r_reattach_single =
      (active_tabulated > 0) ? (reattach_base * p_est_single) : 0.0;
  const Real r_reattach_frag =
      (active_tabulated > 0) ? (reattach_base * p_est_frag) : 0.0;

  Real step_pool_exit = 0.0;
  std::vector reattach_by_strain(n_strains, Real{0.0});
  std::vector exited_by_strain(n_strains, Real{0.0});
  for (size_t s = 0; s < n_strains; ++s) {
    const StratumRemoval rem_s = compute_stratum_removal(
        pool_single_by_strain_[s], {0.0, 0.0, r_reattach_single, r_pool_exit},
        dt);
    const StratumRemoval rem_f = compute_stratum_removal(
        pool_fragment_by_strain_[s], {0.0, 0.0, r_reattach_frag, r_pool_exit},
        dt);
    pool_single_by_strain_[s] = std::max<Real>(
        0.0, pool_single_by_strain_[s] - rem_s.removed + d_pool_single[s]);
    pool_fragment_by_strain_[s] = std::max<Real>(
        0.0, pool_fragment_by_strain_[s] - rem_f.removed + d_pool_fragment[s]);
    pool_by_strain_[s] =
        pool_single_by_strain_[s] + pool_fragment_by_strain_[s];
    reattach_by_strain[s] = rem_s.transfer + rem_f.transfer;
    const Real exited_s = rem_s.emig + rem_f.emig;
    exited_by_strain[s] = exited_s;
    step_pool_exit += exited_s;
  }
  if (continuous_pool_exit_sink_ && step_pool_exit > 0.0) {
    continuous_pool_exit_sink_(exited_by_strain);
  }
  if (active_tabulated <= 0) {
    return step_pool_exit;
  }
  const Real inv_n = 1.0 / static_cast<Real>(active_tabulated);
  for (auto& patch : patches_) {
    if (patch.live || !patch.focal_active ||
        patch.status != PatchStatus::Active) {
      continue;
    }
    add_vector_scaled(patch.n_outer_by_strain, reattach_by_strain, inv_n);
  }
  return step_pool_exit;
}

void MucusSegment::step_live_slots_genotype(Real dt,
                                            Real contraction_rate_per_s) {
  if (live_.empty()) return;
  const Layer2Config& c = cfg_->layer2;
  const Real p_contract = contraction_rate_per_s * dt;
  const bool fire =
      p_contract > 0.0 && contraction_stream_.bernoulli(p_contract);
  for (const auto& [patch_id, st] : live_) {
    (void)st;
    Patch& patch = patches_[static_cast<size_t>(patch_id)];
    if (patch.status != PatchStatus::Active) continue;
    const Real p_disrupt =
        (patch.type == PatchType::Crypt)
            ? c.effective_live_crypt_disruption_prob()
            : effective_disruption_prob(patch.type);
    patch.disrupted = fire && patch.rng.bernoulli(p_disrupt);
    step_live(patch, dt);
    update_live_shadow_genotype(patch_id, dt);
  }
  pool_phase(dt);
}

void MucusSegment::step_genotype_tabulated(Real dt) {
  const Layer2Config& c = cfg_->layer2;
  const size_t n_patches = patches_.size();
  const size_t n_strains = strain_roles_.size();
  const Real total_t0 = total_continuous_cells();
  const Real rate_per_min = contraction_rate_override_ >= 0.0
                                ? contraction_rate_override_
                                : c.contraction_rate_per_min;

  const Real acid_scale =
      (table_v2_ != nullptr && !table_v2_->provenance().acid_inhibition_enabled)
          ? (1.0 - effective_mucosal_acid_inhibition())
          : 1.0;
  const PatchStepContext ctx = build_patch_step_context(
      c, dt, effective_inner_penetration(), effective_outer_retention(),
      rate_per_min / 60.0, c.lattice_enabled, acid_scale);

  // Pass 1: evaluate every patch strictly from its frozen beginning-of-step
  // snapshot in `order_` order (writing only to its own slot `results[idx]`).
  std::vector<PatchStepResult> results(n_patches);
  for (const Int idx : order_) {
    const auto u_idx = static_cast<size_t>(idx);
    const Patch& patch = patches_[u_idx];
    if (!patch.focal_active || patch.status != PatchStatus::Active ||
        patch.live) {
      continue;
    }

    const auto entry = table_v2_->lookup(
        type_config(patch.type).supply_mult, ctx.o2_regime,
        resolve_patch_geometry_stratum(c, patch.type, table_v2_.get()));
    const SheddingRates shed{
        effective_single_cell_loss_per_s(patch.type),
        ctx.contraction_rate_per_s * effective_disruption_prob(patch.type) *
            effective_agent_loss_fraction(patch.type),
    };
    results[u_idx] = evaluate_patch_step(patch, *table_v2_, entry,
                                         strain_roles_, ctx, shed);
  }

  // Pass 2: reduce in canonical patch.id order (0..N-1) so floating-point
  // accumulation is bit-exact invariant to any permutation of `order_` (G3).
  std::vector d_pool_single(n_strains, Real{0.0});
  std::vector d_pool_fragment(n_strains, Real{0.0});
  Real step_births = 0.0;
  Real step_sos = 0.0;
  Real step_kills = 0.0;
  Real step_washout = 0.0;
  Int active_tabulated = 0;

  for (size_t i = 0; i < n_patches; ++i) {
    Patch& patch = patches_[i];
    if (!patch.focal_active || patch.status != PatchStatus::Active ||
        patch.live) {
      continue;
    }
    ++active_tabulated;
    const PatchStepResult& r = results[i];
    for (size_t s = 0; s < n_strains; ++s) {
      patch.n_inner_by_strain[s] =
          std::max<Real>(0.0, patch.n_inner_by_strain[s] + r.d_inner[s]);
      patch.n_outer_by_strain[s] =
          std::max<Real>(0.0, patch.n_outer_by_strain[s] + r.d_outer[s]);
      d_pool_single[s] += r.emig_to_pool_single[s];
      d_pool_fragment[s] += r.emig_to_pool_fragment[s];
    }
    if (c.lattice_enabled) {
      scatter_moore_neighbors(patch, r.emig_each_neighbor,
                              r.emig_single_fraction, c, patches_,
                              d_pool_single, d_pool_fragment);
    }
    step_births += r.births;
    step_sos += r.sos_lyses;
    step_kills += r.colicin_kills;
    step_washout += r.washout;
  }

  const Real step_pool_exit = apply_genotype_pool_phase(
      dt, d_pool_single, d_pool_fragment, active_tabulated);

  cont_ledger_.births += step_births;
  cont_ledger_.sos_lyses += step_sos;
  cont_ledger_.colicin_kills += step_kills;
  cont_ledger_.washout += step_washout;
  cont_ledger_.pool_exit += step_pool_exit;
  cum_sos_lyses_ += step_sos;
  cum_colicin_kills_ += step_kills;

  const Real total_t1 = total_continuous_cells();
  const Real expected_t1 = total_t0 + step_births - step_washout - step_sos -
                           step_kills - step_pool_exit;
  const Real step_err =
      std::abs(total_t1 - expected_t1) / std::max<Real>(1.0, total_t0);
  const Real cum_expected = cont_ledger_.initial_cells + cont_ledger_.births +
                            cont_ledger_.external_arrivals -
                            cont_ledger_.washout - cont_ledger_.sos_lyses -
                            cont_ledger_.colicin_kills - cont_ledger_.pool_exit;
  const Real cum_err =
      std::abs(total_t1 - cum_expected) /
      std::max<Real>(1.0, cont_ledger_.initial_cells +
                              cont_ledger_.external_arrivals);
  max_ledger_rel_err_ =
      std::max<Real>(max_ledger_rel_err_, std::max<Real>(step_err, cum_err));

  step_live_slots_genotype(dt, ctx.contraction_rate_per_s);
  apply_pulses(dt);
  for (auto& patch : patches_) {
    guard_update(patch, dt);
  }
  run_level_guards();
  audit_check();

  time_ += dt;
  ++step_count_;
}

void MucusSegment::apply_pulse_genotype_tabulated(const Layer2Pulse& pulse,
                                                  Real& washed,
                                                  Real& killed) {
  const Real f_wash = pulse.washout_fraction;
  const Real f_kill = pulse.mortality_fraction;
  const Real f_keep = std::max<Real>(0.0, 1.0 - f_wash - f_kill);
  Real cont_wash = 0.0;
  Real cont_kill = 0.0;
  for (auto& patch : patches_) {
    if (!patch.focal_active || patch.status != PatchStatus::Active) continue;
    if (const bool targeted =
            pulse.patch_types.empty() ||
            std::ranges::find(pulse.patch_types, patch.type) !=
                pulse.patch_types.end();
        !targeted) {
      continue;
    }
    if (patch.live) {
      if (const auto it = live_genotype_shadows_.find(patch.id);
          it != live_genotype_shadows_.end()) {
        scale_stratum_pair(it->second, f_keep);
      }
      continue;
    }
    for (size_t s = 0; s < strain_roles_.size(); ++s) {
      const Real tot =
          patch.n_inner_by_strain[s] + patch.n_outer_by_strain[s];
      cont_wash += tot * f_wash;
      cont_kill += tot * f_kill;
      patch.n_inner_by_strain[s] *= f_keep;
      patch.n_outer_by_strain[s] *= f_keep;
    }
  }
  cont_ledger_.washout += cont_wash;
  cont_ledger_.colicin_kills += cont_kill;
  washed += cont_wash;
  killed += cont_kill;
}

// ── Read-Only Ecology, Snapshot, Parity & G3 Fingerprint Helpers ───────────

Real MucusSegment::total_continuous_cells() const {
  Real total = sum_vector(pool_by_strain_);
  for (const auto& patch : patches_) {
    if (patch.live) continue;
    total += sum_vector(patch.n_inner_by_strain);
    total += sum_vector(patch.n_outer_by_strain);
  }
  return total;
}

Real MucusSegment::f_producer() const {
  if (!genotype_tabulated_active_) {
    return 0.0;
  }
  const size_t n_strains = strain_roles_.size();
  Real prod = 0.0;
  Real total = 0.0;
  for (size_t s = 0; s < n_strains; ++s) {
    Real s_tot = pool_by_strain_[s];
    for (const auto& patch : patches_) {
      if (patch.live) continue;
      s_tot += patch.n_inner_by_strain[s] + patch.n_outer_by_strain[s];
    }
    total += s_tot;
    if (strain_roles_[s] == StrainColicinRole::Producer) {
      prod += s_tot;
    }
  }
  return (total > 0.0) ? (prod / total) : 0.0;
}

Real MucusSegment::live_shadow_parity_ratio() const {
  if (live_.empty()) {
    return 1.0;
  }
  Real ratio_sum = 0.0;
  size_t count = 0;
  for (const auto& [patch_id, st] : live_) {
    const Int n_live = count_living_agents(st.sim->agents());
    auto n_shadow = static_cast<Real>(st.shadow.colonists.size());
    if (const auto it = live_genotype_shadows_.find(patch_id);
        genotype_tabulated_active_ && it != live_genotype_shadows_.end()) {
      n_shadow = sum_vector(it->second.first) + sum_vector(it->second.second);
    }
    ratio_sum += static_cast<Real>(n_live) / std::max<Real>(1.0, n_shadow);
    ++count;
  }
  return count > 0 ? (ratio_sum / static_cast<Real>(count)) : 1.0;
}

size_t MucusSegment::live_slot_count() const {
  return live_.size();
}

const Simulation* MucusSegment::live_slot_simulation(size_t slot_idx) const {
  size_t i = 0;
  for (const auto& [patch_id, st] : live_) {
    (void)patch_id;
    if (i == slot_idx) {
      return st.sim.get();
    }
    ++i;
  }
  return nullptr;
}

Int MucusSegment::live_slot_patch_id(size_t slot_idx) const {
  size_t i = 0;
  for (const auto& [patch_id, st] : live_) {
    (void)st;
    if (i == slot_idx) {
      return patch_id;
    }
    ++i;
  }
  return -1;
}

std::vector<LatticePatchSnapshot> MucusSegment::lattice_patch_snapshots()
    const {
  std::vector<LatticePatchSnapshot> out;
  out.reserve(patches_.size());
  const Layer2Config& c = cfg_->layer2;
  const Real inner_depth_m = reference_inner_depth_m(c, table_v2_.get());
  const auto active_receptor = receptor_type_from_name(c.colicin_receptor);

  for (const auto& patch : patches_) {
    LatticePatchSnapshot snap;
    snap.patch_id = static_cast<uint16_t>(patch.id);
    snap.ix = static_cast<uint8_t>(patch.ix);
    snap.iy = static_cast<uint8_t>(patch.iy);
    snap.patch_type = static_cast<uint8_t>(to_underlying(patch.type));

    StratumRoleCounts counts;
    if (patch.live) {
      if (const auto it = live_.find(patch.id); it != live_.end()) {
        accumulate_agents(it->second.sim->agents(), inner_depth_m,
                             active_receptor, counts);
      }
    } else if (genotype_tabulated_active_) {
      for (size_t s = 0; s < strain_roles_.size(); ++s) {
        accumulate_role_count(strain_roles_[s], patch.n_inner_by_strain[s],
                              counts.in_c, counts.in_s, counts.in_r);
        accumulate_role_count(strain_roles_[s], patch.n_outer_by_strain[s],
                              counts.out_c, counts.out_s, counts.out_r);
      }
    } else {
      accumulate_agents(patch.colonists, inner_depth_m, active_receptor,
                             counts);
    }

    snap.n_inner_c = clamp_u16_count(counts.in_c);
    snap.n_inner_s = clamp_u16_count(counts.in_s);
    snap.n_inner_r = clamp_u16_count(counts.in_r);
    snap.n_outer_c = clamp_u16_count(counts.out_c);
    snap.n_outer_s = clamp_u16_count(counts.out_s);
    snap.n_outer_r = clamp_u16_count(counts.out_r);
    out.push_back(snap);
  }
  return out;
}

SegmentEcologySummary MucusSegment::ecology_summary() const {
  SegmentEcologySummary summary;
  const Layer2Config& c = cfg_->layer2;
  const Real patch_area_mm2 = layer2::PatchTableV2::patch_area_mm2_from_meters(
      c.patch_lateral_m, c.patch_lateral_m);
  summary.segment_area_mm2 =
      patch_area_mm2 * static_cast<Real>(patches_.size());

  if (table_v2_ != nullptr) {
    const auto rep_entry = table_v2_->lookup(
        1.0, resolve_oxygen_regime(c.live_oxygen_preset),
        resolve_representative_stratum(c));
    summary.inner_thickness_um = rep_entry.inner_thickness_um;
    summary.outer_thickness_um = rep_entry.outer_thickness_um;
    summary.max_negative_o2_excursions = static_cast<uint64_t>(
        std::max(0, table_v2_->provenance().max_negative_o2_excursions));
    summary.patch_table_version = patch_table_version_;
  } else {
    summary.inner_thickness_um = c.patch_depth_m * 1.0e6;
    summary.outer_thickness_um = c.mucus_thickness_m * 1.0e6;
    summary.patch_table_version = "1.0.0-legacy";
  }

  summary.outer_to_inner_vol_ratio =
      (summary.inner_thickness_um > 0.0)
          ? (summary.outer_thickness_um / summary.inner_thickness_um)
          : 0.0;

  const size_t n_strains =
      genotype_tabulated_active_ ? strain_roles_.size()
                                 : cfg_->initial_strains.size();
  summary.cells_by_strain.assign(n_strains, 0.0);
  const Real inner_depth_m = reference_inner_depth_m(c, table_v2_.get());

  Int inner_occ = 0;
  Int outer_occ = 0;
  const auto occ_thresh = static_cast<Real>(c.occupancy_min_agents);

  if (genotype_tabulated_active_) {
    summary.pool_cells = sum_vector(pool_by_strain_);
    add_vector_scaled(summary.cells_by_strain, pool_by_strain_, 1.0);
    const auto strain_index = [this](Int strain_type) {
      return strain_index_for_type(strain_type);
    };
    GenotypeCensusState census{summary, inner_occ, outer_occ, occ_thresh};
    accumulate_genotype_census(patches_, live_, inner_depth_m, strain_index,
                               census);
  } else {
    const SegmentObservables obs = observables();
    summary.outer_cells = static_cast<Real>(obs.patch_cells);
    summary.pool_cells = static_cast<Real>(obs.pool_cells);
    outer_occ = obs.n_occupied_total;
    if (n_strains > 0) {
      summary.cells_by_strain[0] = summary.outer_cells + summary.pool_cells;
    }
  }

  const auto n_p =
      static_cast<Real>(std::max<Int>(1, active_focal_patch_count()));
  summary.inner_occupancy_frac = static_cast<Real>(inner_occ) / n_p;
  summary.outer_occupancy_frac = static_cast<Real>(outer_occ) / n_p;
  if (summary.segment_area_mm2 > 0.0) {
    summary.inner_density_per_mm2 =
        summary.inner_cells / summary.segment_area_mm2;
    summary.outer_density_per_mm2 =
        summary.outer_cells / summary.segment_area_mm2;
  }
  summary.cum_sos_lyses = cum_sos_lyses_;
  summary.cum_colicin_kills = cum_colicin_kills_;
  summary.delta_f_producer = delta_f_producer();
  summary.max_ledger_rel_err = max_ledger_rel_err_;
  return summary;
}

uint64_t MucusSegment::hash_genotype_state(uint64_t h) const {
  for (const auto& patch : patches_) {
    h = combine_u64(h, static_cast<uint64_t>(patch.id));
    h = combine_u64(h, static_cast<uint64_t>(patch.ix));
    h = combine_u64(h, static_cast<uint64_t>(patch.iy));
    h = combine_u64(h, static_cast<uint64_t>(to_underlying(patch.type)));
    h = combine_u64(h, static_cast<uint64_t>(to_underlying(patch.status)));
    for (const Real v : patch.n_inner_by_strain) {
      h = combine_real(h, v);
    }
    for (const Real v : patch.n_outer_by_strain) {
      h = combine_real(h, v);
    }
  }
  for (const Real v : pool_single_by_strain_) {
    h = combine_real(h, v);
  }
  for (const Real v : pool_fragment_by_strain_) {
    h = combine_real(h, v);
  }
  for (const Real v : pool_by_strain_) {
    h = combine_real(h, v);
  }
  h = combine_real(h, cum_sos_lyses_);
  h = combine_real(h, cum_colicin_kills_);
  return h;
}

}  // namespace gutibm
