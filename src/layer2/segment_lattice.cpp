/* -----------------------------------------------------------------------
   GutIBM – Multiscale Redesign Track A (Option B, PR-A3):
   Decoupled mucus barrier validation, 2D patch lattice, genotype-aware
   dual-stratum PatchTableV2 stepping, G3 order-invariant reduction, and
   read-only PR-A4b / PR-A5 ecology/snapshot contracts.
   ----------------------------------------------------------------------- */

#include "segment.h"

#include "error.h"
#include "input_parser.h"
#include "patch_table_v2.h"
#include "simulation.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numeric>
#include <string_view>

namespace gutibm {

namespace {

constexpr Real kLn2 = 0.6931471805599453;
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
  const double canonical = (v == 0.0) ? 0.0 : static_cast<double>(v);
  return combine_u64(h, std::bit_cast<uint64_t>(canonical));
}

[[nodiscard]] bool is_valid_sentinel_or_unit(Real v) noexcept {
  if (!std::isfinite(v)) return false;
  if (v == -1.0) return true;
  return v >= 0.0 && v <= 1.0;
}

[[nodiscard]] layer2::OxygenRegime resolve_oxygen_regime(
    std::string_view preset) noexcept {
  if (preset == "anoxic" || preset == "o2_off") {
    return layer2::OxygenRegime::Anoxic;
  }
  if (preset == "tissue_robin_inflamed") {
    return layer2::OxygenRegime::TissueRobinInflamed;
  }
  return layer2::OxygenRegime::TissueRobinHealthy;
}

[[nodiscard]] layer2::GeometryStratum resolve_geometry_stratum(
    const Layer2Config& c) noexcept {
  return c.use_dualzone_150um_stratum
             ? layer2::GeometryStratum::DistalDualZone150um
             : layer2::GeometryStratum::CecalCrypt60um;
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
  if (!strain.plasmids.empty()) {
    return StrainColicinRole::Producer;
  }
  if (const auto it = strain.receptor_expression.find(active_receptor);
      it != strain.receptor_expression.end()) {
    return receptor_expression_is_resistant(it->second)
               ? StrainColicinRole::Resistant
               : StrainColicinRole::Sensitive;
  }
  const bool any_resistant = std::any_of(
      strain.receptor_expression.begin(), strain.receptor_expression.end(),
      [](const auto& kv) {
        return receptor_expression_is_resistant(kv.second);
      });
  return any_resistant ? StrainColicinRole::Resistant
                       : StrainColicinRole::Sensitive;
}

[[nodiscard]] uint16_t clamp_u16_count(Real count) noexcept {
  if (!std::isfinite(count) || count <= 0.0) return 0;
  const Real rounded = std::round(count);
  constexpr Real kMaxU16 =
      static_cast<Real>(std::numeric_limits<uint16_t>::max());
  if (rounded >= kMaxU16) {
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
  std::vector<Real> out(strains.size(), 0.0);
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
    const Real w = static_cast<Real>(std::max<Int>(strains[i].count, 0));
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
  Real ligand_conc_mol_m3 = 0.0;
  Real sos_rate_per_s = 0.0;
  Real p_local = 0.0;
  bool lattice_enabled = false;
  layer2::ReceptorType receptor = layer2::ReceptorType::BtuB;
  layer2::OxygenRegime o2_regime = layer2::OxygenRegime::TissueRobinHealthy;
  layer2::GeometryStratum geom_stratum =
      layer2::GeometryStratum::CecalCrypt60um;
};

struct PatchStepResult {
  std::vector<Real> d_inner;
  std::vector<Real> d_outer;
  std::vector<Real> emig_each_neighbor;
  std::vector<Real> emig_to_pool;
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
    Real r_shed_base) {
  const size_t n_strains = roles.size();
  PatchStepResult res;
  res.d_inner.assign(n_strains, 0.0);
  res.d_outer.assign(n_strains, 0.0);
  res.emig_each_neighbor.assign(n_strains, 0.0);
  res.emig_to_pool.assign(n_strains, 0.0);

  const Real n_in_tot = sum_vector(patch.n_inner_by_strain);
  const Real n_out_tot = sum_vector(patch.n_outer_by_strain);
  const Real n_tot = n_in_tot + n_out_tot;
  if (n_tot <= 0.0) {
    return res;
  }

  const Real f_producer = producer_total_in_patch(patch, roles) / n_tot;
  const Real rho_total =
      (ctx.patch_area_mm2 > 0.0) ? (n_tot / ctx.patch_area_mm2) : 0.0;
  const Real k_kill = table.compute_colicin_kill_rate_per_s(
      entry, ctx.receptor, f_producer, rho_total, ctx.ligand_conc_mol_m3,
      ctx.r_out);

  const Real k_in = std::max<Real>(
      kMinCapacityCells,
      layer2::PatchTableV2::capacity_inner_cells(entry, ctx.patch_area_mm2));
  const Real k_out = std::max<Real>(
      kMinCapacityCells,
      layer2::PatchTableV2::capacity_outer_cells(entry, ctx.patch_area_mm2));
  const Real g_in = std::max<Real>(0.0, 1.0 - n_in_tot / k_in);
  const Real g_out = std::max<Real>(0.0, 1.0 - n_out_tot / k_out);
  const Real r_out_to_in = ctx.alpha_in * kStratumExchangeRatePerS;
  const Real local_frac = ctx.lattice_enabled ? ctx.p_local : 0.0;

  for (size_t s = 0; s < n_strains; ++s) {
    const StrainColicinRole role = roles[s];
    const Real n_in = patch.n_inner_by_strain[s];
    const Real n_out = patch.n_outer_by_strain[s];
    const Real mu_mult =
        role_growth_multiplier(role, table.colicin_defaults());
    const Real birth_in =
        n_in * entry.mu_eff_inner_per_s * mu_mult * g_in * ctx.dt;
    const Real birth_out =
        n_out * entry.mu_eff_outer_per_s * mu_mult * g_out * ctx.dt;

    const Real r_sos =
        (role == StrainColicinRole::Producer) ? ctx.sos_rate_per_s : 0.0;
    const Real r_kill =
        (role == StrainColicinRole::Sensitive) ? k_kill : 0.0;

    const StratumRemoval rem_in = compute_stratum_removal(
        n_in, {r_sos, r_kill, kStratumExchangeRatePerS, 0.0}, ctx.dt);
    const Real r_emig =
        gated_outer_emigration_rate(r_shed_base, n_out, ctx.lattice_enabled);
    const StratumRemoval rem_out = compute_stratum_removal(
        n_out, {r_sos, r_kill, r_out_to_in, r_emig}, ctx.dt);

    res.d_inner[s] = birth_in - rem_in.removed + rem_out.transfer;
    res.d_outer[s] = birth_out - rem_out.removed + rem_in.transfer;
    res.emig_each_neighbor[s] = (rem_out.emig * local_frac) / 8.0;
    res.emig_to_pool[s] = rem_out.emig * (1.0 - local_frac);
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
                             const Layer2Config& c,
                             std::vector<Patch>& patches,
                             std::vector<Real>& d_pool) noexcept {
  for (const auto& [dx, dy] : kMooreOffsets) {
    const Int nb_idx = neighbor_patch_index(source.ix, source.iy, dx, dy, c);
    Patch& nb = patches[static_cast<size_t>(nb_idx)];
    const bool nb_receives = !nb.live && nb.status == PatchStatus::Active;
    std::vector<Real>& target = nb_receives ? nb.n_outer_by_strain : d_pool;
    add_vector_scaled(target, emig_each, 1.0);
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
                              StratumRoleCounts& counts) noexcept {
  const bool is_inner = agent.flags.in_crypt || agent.x[2] < inner_depth_m;
  StrainColicinRole role = StrainColicinRole::Sensitive;
  if (!agent.genome.bi_loci.empty()) {
    role = StrainColicinRole::Producer;
  } else if (agent.state == PhenoState::RESISTANT ||
             std::any_of(agent.genome.receptor_expression.begin(),
                         agent.genome.receptor_expression.end(),
                         receptor_expression_is_resistant)) {
    role = StrainColicinRole::Resistant;
  }
  if (is_inner) {
    accumulate_role_count(role, 1.0, counts.in_c, counts.in_s, counts.in_r);
  } else {
    accumulate_role_count(role, 1.0, counts.out_c, counts.out_s, counts.out_r);
  }
}

void accumulate_agent_range(const std::vector<Agent>& agents,
                            Real inner_depth_m,
                            StratumRoleCounts& counts) noexcept {
  for (const auto& agent : agents) {
    if (agent.state != PhenoState::DEAD) {
      add_agent_to_role_counts(agent, inner_depth_m, counts);
    }
  }
}

void accumulate_live_pool(const AgentPool& agents,
                          Real inner_depth_m,
                          StratumRoleCounts& counts) noexcept {
  for (const auto& agent : agents) {
    if (agent.state != PhenoState::DEAD) {
      add_agent_to_role_counts(agent, inner_depth_m, counts);
    }
  }
}

[[nodiscard]] PatchStepContext build_patch_step_context(
    const Layer2Config& c, Real dt, Real alpha_in, Real r_out,
    Real contraction_rate_per_s, bool lattice_enabled) {
  PatchStepContext ctx;
  ctx.dt = dt;
  ctx.patch_area_mm2 = layer2::PatchTableV2::patch_area_mm2_from_meters(
      c.patch_lateral_m, c.patch_lateral_m);
  ctx.alpha_in = alpha_in;
  ctx.r_out = r_out;
  ctx.contraction_rate_per_s = std::max<Real>(0.0, contraction_rate_per_s);
  ctx.ligand_conc_mol_m3 = c.colicin_ligand_conc_mol_m3;
  ctx.sos_rate_per_s = c.sos_basal_lysis_rate_per_s;
  ctx.p_local = c.lattice_p_local;
  ctx.lattice_enabled = lattice_enabled;
  ctx.receptor = layer2::receptor_type_from_string(c.colicin_receptor).value();
  ctx.o2_regime = resolve_oxygen_regime(c.live_oxygen_preset);
  ctx.geom_stratum = resolve_geometry_stratum(c);
  return ctx;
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
    throw ConfigError("layer2.lattice_nx and layer2.lattice_ny must be > 0");
  }
  if (c.lattice_enabled) {
    const int64_t expected =
        static_cast<int64_t>(c.lattice_nx) * static_cast<int64_t>(c.lattice_ny);
    if (expected != static_cast<int64_t>(c.n_patches)) {
      throw ConfigError(std::format(
          "layer2 lattice dimensions {}x{}={} must equal n_patches ({})",
          c.lattice_nx, c.lattice_ny, expected, c.n_patches));
    }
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
        "(fail-closed unless layer2.allow_reference_patch_table_v2 = true)");
  }
  if (!layer2::receptor_type_from_string(c.colicin_receptor).has_value()) {
    throw ConfigError(std::format(
        "layer2.colicin_receptor '{}' must be BtuB, FepA, CirA, or FhuA",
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
}

// ── Genotype-Aware Dual-Stratum & 2D Lattice Initialization ──────────────────

void MucusSegment::init_genotype_tabulated() {
  const Layer2Config& c = cfg_->layer2;
  genotype_tabulated_active_ = true;

  if (c.use_patch_table_v2 && !c.patch_table_v2_path.empty()) {
    table_v2_ = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::load_and_verify(
            c.patch_table_v2_path, cfg_->fixes.metabolism.yield_carbon,
            cfg_->fixes.metabolism.acid_inhibition_enabled,
            layer2::PatchTableV2::kReferenceOxygenPresetHash, false));
  } else {
    table_v2_ = std::make_unique<layer2::PatchTableV2>(
        layer2::PatchTableV2::make_reference_default_for_tests());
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

  Real initial_pool = 0.0;
  for (const auto& pkt : pool_) {
    initial_pool += static_cast<Real>(pkt.cells.size());
  }
  pool_by_strain_ =
      proportional_strain_split(initial_pool, cfg_->initial_strains);
  pool_.clear();

  live_genotype_shadows_.clear();
  for (const auto& [patch_id, st] : live_) {
    const auto shares = proportional_strain_split(
        static_cast<Real>(st.shadow.colonists.size()), cfg_->initial_strains);
    std::vector<Real> in_v(n_strains, 0.0);
    std::vector<Real> out_v(n_strains, 0.0);
    const Real inner_frac =
        (patches_[static_cast<size_t>(patch_id)].type == PatchType::Crypt)
            ? alpha_in
            : (0.5 * alpha_in);
    add_vector_scaled(in_v, shares, inner_frac);
    add_vector_scaled(out_v, shares, 1.0 - inner_frac);
    live_genotype_shadows_.emplace(
        patch_id, std::make_pair(std::move(in_v), std::move(out_v)));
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
  const size_t n_strains = strain_roles_.size();
  if (cells_by_strain.size() != n_strains) {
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
    if (!patch.live && patch.status == PatchStatus::Active) {
      ++active_tabulated;
    }
  }
  if (active_tabulated > 0) {
    const Real inv_n = 1.0 / static_cast<Real>(active_tabulated);
    for (auto& patch : patches_) {
      if (patch.live || patch.status != PatchStatus::Active) continue;
      add_vector_scaled(patch.n_outer_by_strain, cells_by_strain, inv_n);
    }
  } else {
    add_vector_scaled(pool_by_strain_, cells_by_strain, 1.0);
  }
  cont_ledger_.external_arrivals += added_total;
}

// ── Per-Step G3 Order-Invariant Dual-Stratum & 2D Lattice Driver ───────────

void MucusSegment::update_live_shadow_genotype(Int patch_id, Real dt) {
  auto it = live_genotype_shadows_.find(patch_id);
  if (it == live_genotype_shadows_.end()) return;
  const Layer2Config& c = cfg_->layer2;
  const Patch& real_patch = patches_[static_cast<size_t>(patch_id)];
  Patch shadow_patch;
  shadow_patch.id = patch_id;
  shadow_patch.type = real_patch.type;
  shadow_patch.n_inner_by_strain = it->second.first;
  shadow_patch.n_outer_by_strain = it->second.second;

  const PatchStepContext ctx = build_patch_step_context(
      c, dt, effective_inner_penetration(), effective_outer_retention(), 0.0,
      false);
  const auto entry = table_v2_->lookup(
      type_config(real_patch.type).supply_mult, ctx.o2_regime,
      ctx.geom_stratum);
  const Real r_shed = effective_single_cell_loss_per_s(real_patch.type);
  const PatchStepResult res = evaluate_patch_step(
      shadow_patch, *table_v2_, entry, strain_roles_, ctx, r_shed);
  for (size_t s = 0; s < strain_roles_.size(); ++s) {
    it->second.first[s] =
        std::max<Real>(0.0, it->second.first[s] + res.d_inner[s]);
    it->second.second[s] =
        std::max<Real>(0.0, it->second.second[s] + res.d_outer[s]);
  }
}

Real MucusSegment::apply_genotype_pool_phase(Real dt,
                                             const std::vector<Real>& d_pool,
                                             Int active_tabulated) {
  const Layer2Config& c = cfg_->layer2;
  const size_t n_strains = strain_roles_.size();
  const Real k_decay = kLn2 / std::max<Real>(c.transit_half_life_s, 1e-12);
  const Real r_pool_exit = k_decay * pool_exit_rate_scale();
  const Real p_est_eff = std::min<Real>(
      1.0, effective_establish_prob_single() *
               std::max<Real>(1.0, c.establish_ratio));
  const Real r_pool_reattach =
      (active_tabulated > 0)
          ? (k_decay * effective_reattach_prob_per_transit() * p_est_eff)
          : 0.0;

  Real step_pool_exit = 0.0;
  std::vector<Real> reattach_by_strain(n_strains, 0.0);
  for (size_t s = 0; s < n_strains; ++s) {
    const StratumRemoval rem_pool = compute_stratum_removal(
        pool_by_strain_[s], {0.0, 0.0, r_pool_reattach, r_pool_exit}, dt);
    pool_by_strain_[s] =
        std::max<Real>(0.0, pool_by_strain_[s] - rem_pool.removed + d_pool[s]);
    reattach_by_strain[s] = rem_pool.transfer;
    step_pool_exit += rem_pool.emig;
  }
  if (active_tabulated <= 0) {
    return step_pool_exit;
  }
  const Real inv_n = 1.0 / static_cast<Real>(active_tabulated);
  for (auto& patch : patches_) {
    if (patch.live || patch.status != PatchStatus::Active) continue;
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
  for (auto& [patch_id, st] : live_) {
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

  const PatchStepContext ctx = build_patch_step_context(
      c, dt, effective_inner_penetration(), effective_outer_retention(),
      rate_per_min / 60.0, c.lattice_enabled);

  // Pass 1: evaluate every patch strictly from its frozen beginning-of-step
  // snapshot in `order_` order (writing only to its own slot `results[idx]`).
  std::vector<PatchStepResult> results(n_patches);
  for (const Int idx : order_) {
    const auto u_idx = static_cast<size_t>(idx);
    const Patch& patch = patches_[u_idx];
    if (patch.status != PatchStatus::Active || patch.live) continue;

    const auto entry = table_v2_->lookup(
        type_config(patch.type).supply_mult, ctx.o2_regime, ctx.geom_stratum);
    const Real r_contract = ctx.contraction_rate_per_s *
                            effective_disruption_prob(patch.type) *
                            effective_agent_loss_fraction(patch.type);
    const Real r_shed =
        effective_single_cell_loss_per_s(patch.type) + r_contract;
    results[u_idx] = evaluate_patch_step(patch, *table_v2_, entry,
                                         strain_roles_, ctx, r_shed);
  }

  // Pass 2: reduce in canonical patch.id order (0..N-1) so floating-point
  // accumulation is bit-exact invariant to any permutation of `order_` (G3).
  std::vector<Real> d_pool(n_strains, 0.0);
  Real step_births = 0.0;
  Real step_sos = 0.0;
  Real step_kills = 0.0;
  Real step_washout = 0.0;
  Int active_tabulated = 0;

  for (size_t i = 0; i < n_patches; ++i) {
    Patch& patch = patches_[i];
    if (patch.status != PatchStatus::Active || patch.live) continue;
    ++active_tabulated;
    const PatchStepResult& r = results[i];
    for (size_t s = 0; s < n_strains; ++s) {
      patch.n_inner_by_strain[s] =
          std::max<Real>(0.0, patch.n_inner_by_strain[s] + r.d_inner[s]);
      patch.n_outer_by_strain[s] =
          std::max<Real>(0.0, patch.n_outer_by_strain[s] + r.d_outer[s]);
      d_pool[s] += r.emig_to_pool[s];
    }
    if (c.lattice_enabled) {
      scatter_moore_neighbors(patch, r.emig_each_neighbor, c, patches_, d_pool);
    }
    step_births += r.births;
    step_sos += r.sos_lyses;
    step_kills += r.colicin_kills;
    step_washout += r.washout;
  }

  const Real step_pool_exit =
      apply_genotype_pool_phase(dt, d_pool, active_tabulated);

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
                                                  Int& washed,
                                                  Int& killed) {
  const Real f_wash = pulse.washout_fraction;
  const Real f_kill = pulse.mortality_fraction;
  const Real f_keep = std::max<Real>(0.0, 1.0 - f_wash - f_kill);
  Real cont_wash = 0.0;
  Real cont_kill = 0.0;
  for (auto& patch : patches_) {
    if (patch.live || patch.status != PatchStatus::Active) continue;
    const bool targeted =
        pulse.patch_types.empty() ||
        std::find(pulse.patch_types.begin(), pulse.patch_types.end(),
                  patch.type) != pulse.patch_types.end();
    if (!targeted) continue;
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
  washed += static_cast<Int>(std::llround(cont_wash));
  killed += static_cast<Int>(std::llround(cont_kill));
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
    Int n_live = 0;
    for (const auto& a : st.sim->agents()) {
      if (a.state != PhenoState::DEAD) ++n_live;
    }
    Real n_shadow = static_cast<Real>(st.shadow.colonists.size());
    const auto it = live_genotype_shadows_.find(patch_id);
    if (genotype_tabulated_active_ && it != live_genotype_shadows_.end()) {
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
  const Real inner_depth_m =
      c.use_dualzone_150um_stratum ? 100.0e-6 : c.patch_depth_m;

  for (const auto& patch : patches_) {
    LatticePatchSnapshot snap;
    snap.patch_id = static_cast<uint16_t>(patch.id);
    snap.ix = static_cast<uint8_t>(patch.ix);
    snap.iy = static_cast<uint8_t>(patch.iy);
    snap.patch_type = static_cast<uint8_t>(to_underlying(patch.type));

    StratumRoleCounts counts;
    if (patch.live) {
      const auto it = live_.find(patch.id);
      if (it != live_.end()) {
        accumulate_live_pool(it->second.sim->agents(), inner_depth_m, counts);
      }
    } else if (genotype_tabulated_active_) {
      for (size_t s = 0; s < strain_roles_.size(); ++s) {
        accumulate_role_count(strain_roles_[s], patch.n_inner_by_strain[s],
                              counts.in_c, counts.in_s, counts.in_r);
        accumulate_role_count(strain_roles_[s], patch.n_outer_by_strain[s],
                              counts.out_c, counts.out_s, counts.out_r);
      }
    } else {
      accumulate_agent_range(patch.colonists, inner_depth_m, counts);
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
        resolve_geometry_stratum(c));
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

  Int inner_occ = 0;
  Int outer_occ = 0;
  const Real occ_thresh = static_cast<Real>(c.occupancy_min_agents);

  if (genotype_tabulated_active_) {
    summary.pool_cells = sum_vector(pool_by_strain_);
    add_vector_scaled(summary.cells_by_strain, pool_by_strain_, 1.0);
    for (const auto& patch : patches_) {
      if (patch.live) continue;
      const Real pin = sum_vector(patch.n_inner_by_strain);
      const Real pout = sum_vector(patch.n_outer_by_strain);
      summary.inner_cells += pin;
      summary.outer_cells += pout;
      if (pin >= occ_thresh) ++inner_occ;
      if (pout >= occ_thresh) ++outer_occ;
      add_vector_scaled(summary.cells_by_strain, patch.n_inner_by_strain, 1.0);
      add_vector_scaled(summary.cells_by_strain, patch.n_outer_by_strain, 1.0);
    }
  } else {
    const SegmentObservables obs = observables();
    summary.outer_cells = static_cast<Real>(obs.patch_cells);
    summary.pool_cells = static_cast<Real>(obs.pool_cells);
    outer_occ = obs.n_occupied_total;
    if (n_strains > 0) {
      summary.cells_by_strain[0] = summary.outer_cells + summary.pool_cells;
    }
  }

  const Real n_p = static_cast<Real>(std::max<size_t>(1, patches_.size()));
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
  for (const Real v : pool_by_strain_) {
    h = combine_real(h, v);
  }
  h = combine_real(h, cum_sos_lyses_);
  h = combine_real(h, cum_colicin_kills_);
  return h;
}

}  // namespace gutibm
