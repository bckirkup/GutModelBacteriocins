/* -----------------------------------------------------------------------
   GutIBM – Spec 13 Phase 3: per-region luminal population compartment.
   ----------------------------------------------------------------------- */

#include "lumen.h"

#include "colicin_ecology.h"
#include "input_parser.h"
#include "metabolic_mode.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace gutibm {

namespace {

uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

uint64_t hash_combine(uint64_t h, uint64_t v) {
  return splitmix64(h ^ v);
}

// Order-stable draw seed: identical for a given (step, region, lineage)
// regardless of processing order (G3).
uint64_t draw_seed(uint64_t seed, Int step_index, int region_index,
                   TagID lineage_id, uint64_t salt) {
  uint64_t h = seed;
  h = hash_combine(h, static_cast<uint64_t>(step_index));
  h = hash_combine(h, static_cast<uint64_t>(region_index));
  h = hash_combine(h, static_cast<uint64_t>(lineage_id));
  return hash_combine(h, salt);
}

}  // namespace

void LumenCompartment::init(const Layer3RegionConfig& rc,
                            const std::vector<Agent>& seed_exemplars,
                            Real seed_cells) {
  lineages_.clear();
  scalars_.carbon_mol_m3 = rc.lumen_carbon_mol_m3;
  scalars_.acetate_mol_m3 = 0.0;
  scalars_.lumen_toxin_mol_m3 = {0.0, 0.0, 0.0, 0.0};
  if (seed_cells <= 0.0 || seed_exemplars.empty()) return;
  const Real per_strain = seed_cells /
                          static_cast<Real>(seed_exemplars.size());
  for (const Agent& a : seed_exemplars) {
    LuminalLineage lin;
    lin.exemplar = a;
    lin.count = per_strain;
    lineages_[a.genome.lineage_id] = std::move(lin);
  }
}

void LumenCompartment::add_cells(const std::vector<Agent>& cells, Real scale) {
  if (scale <= 0.0 || cells.empty()) return;
  // Aggregate by lineage_id before multiplying by scale so high-exit-scale /
  // large-lumen regimes avoid per-cell ULP accumulation against ledger_.
  std::map<TagID, std::pair<Int, const Agent*>> batch;
  for (const Agent& a : cells) {
    auto& slot = batch[a.genome.lineage_id];
    if (slot.first == 0) {
      slot.second = &a;
    }
    ++slot.first;
  }
  for (const auto& [id, entry] : batch) {
    auto& lin = lineages_[id];
    if (lin.count <= 0.0) {
      lin.exemplar = *entry.second;  // new lineage: carry the genotype forward
    }
    lin.count += static_cast<Real>(entry.first) * scale;
  }
}

void LumenCompartment::add_strain_cells(const Agent& exemplar, Real count) {
  if (count <= 0.0) return;
  auto& lin = lineages_[exemplar.genome.lineage_id];
  if (lin.count <= 0.0) {
    lin.exemplar = exemplar;
  }
  lin.count += count;
}

LumenStepPlan LumenCompartment::compute(
    Real dt, const Layer3RegionConfig& rc, const Layer3Config& global,
    const LumenPhysio& physio, const LuminalScalars& upstream_scalars,
    Real occupancy_fraction, Real attach_area_fraction, Int step_index,
    int region_index, uint64_t seed) const {
  LumenStepPlan plan;
  const Real tau = std::max(rc.transit_h, 1e-6) * 3600.0;
  const Real washout = 1.0 - std::exp(-dt / tau);
  const Real volume_m3 = std::max(rc.lumen_volume_L, 1e-9) * 1.0e-3;
  const Real effective_k_scale =
      (rc.lumen_k_scale > 0.0) ? rc.lumen_k_scale : global.lumen_k_scale;
  const Real eff_volume_m3 =
      std::max(volume_m3 * std::max<Real>(effective_k_scale, 1e-12), 1e-18);
  const Real carbon_cost = physio.yield_carbon * physio.carbon_cost_factor;
  const Real total_scfa =
      scalars_.acetate_mol_m3 + std::max<Real>(0.0, rc.background_scfa_mol_m3);
  const Real acid_block =
      physio.acid_inhibition_enabled
          ? metabolic_mode::acid_inhibition(total_scfa, rc.ph,
                                            physio.acetate_pka,
                                            physio.acid_inhibition_ki,
                                            physio.acid_inhibition_max)
          : 0.0;
  // SPEC13's viable niche is outer mucus, so the distal inner-mucus
  // accessibility barrier does not suppress the first luminal attachment
  // attempt itself. It acts downstream on protected-target access and
  // retention inside MucusSegment.
  const Real p_attach_cell =
      global.reattach_p0 * std::max(0.0, 1.0 - occupancy_fraction) *
      std::clamp(attach_area_fraction, 0.0, 1.0) * (dt / tau);

  // Scalar transport: each region mixes toward its upstream inflow at
  // the configured scalar mixing rate (or the transit washout rate when
  // scalar_mix_h == 0), then maintenance + growth draw from c_mix.
  const Real mix =
      rc.scalar_mix_h > 0.0
          ? (1.0 - std::exp(-dt / (std::max(rc.scalar_mix_h, 1e-6) * 3600.0)))
          : washout;
  const Real c_mix = upstream_scalars.carbon_mol_m3 +
                     (scalars_.carbon_mol_m3 - upstream_scalars.carbon_mol_m3) *
                         (1.0 - mix);

  struct PlannedLineage {
    TagID id;
    const LuminalLineage* lin;
    Real mu;
    Real births;
  };
  std::vector<PlannedLineage> planned;
  planned.reserve(lineages_.size());
  Real growth_carbon_mol = 0.0;
  Real maint_carbon_mol = 0.0;
  for (const auto& [id, lin] : lineages_) {
    if (lin.count <= 0.0) continue;
    const Real mu = lin.exemplar.mu_max * physio.anaerobic_mu_factor *
                    metabolic_mode::monod(scalars_.carbon_mol_m3,
                                          lin.exemplar.km.km_carbon) *
                    (1.0 - acid_block);
    const Real births = lin.count * (std::exp(mu * dt) - 1.0);
    planned.emplace_back(id, &lin, mu, births);
    growth_carbon_mol += births * lin.exemplar.biomass * carbon_cost;
    if (physio.carbon_maintenance_rate > 0.0 &&
        physio.anaerobic_maintenance_factor > 0.0) {
      maint_carbon_mol += lin.count * lin.exemplar.biomass *
                          physio.carbon_maintenance_rate *
                          physio.anaerobic_maintenance_factor * dt;
    }
  }

  // Cap planned births to the carbon budget remaining after maintenance so
  // luminal growth never exceeds available carbon.
  const Real avail_carbon_mol = std::max<Real>(0.0, c_mix * eff_volume_m3);
  const Real maint_actual_mol = std::min(avail_carbon_mol, maint_carbon_mol);
  const Real avail_for_growth_mol =
      std::max<Real>(0.0, avail_carbon_mol - maint_actual_mol);
  const Real growth_scale =
      (growth_carbon_mol > avail_for_growth_mol && growth_carbon_mol > 0.0)
          ? (avail_for_growth_mol / growth_carbon_mol)
          : 1.0;

  Real mu_weighted = 0.0;
  for (const auto& item : planned) {
    const auto& lin = *item.lin;
    const Real births = item.births * growth_scale;
    const Real grown = lin.count + births;
    const Real out = grown * washout;
    const Real resident = grown - out;
    plan.resident[item.id] = resident;
    if (out > 0.0) {
      plan.outflow.try_emplace(item.id, out, lin.exemplar);
    }
    plan.births += births;
    plan.outflow_cells += out;
    mu_weighted += (item.mu * growth_scale) * grown;

    if (p_attach_cell > 0.0 && resident >= 1.0) {
      RNG draw;
      draw.seed(draw_seed(seed, step_index, region_index, item.id,
                          0xA77AC4ULL));
      // Clamp to INT32_MAX before converting to Int: realistic cecal luminal
      // lineages routinely exceed 2.15e9 cells, where static_cast<Int>(resident)
      // overflows to INT32_MIN and silently zeroes out reattachment.
      const Real max_attempts_real = std::min<Real>(
          std::floor(resident),
          static_cast<Real>(std::numeric_limits<Int>::max()));
      const auto max_attempts = static_cast<Int>(max_attempts_real);
      const Real mean_attempts =
          std::min<Real>(p_attach_cell * resident, max_attempts_real);
      const Int attempts =
          std::min<Int>(draw.poisson(mean_attempts), max_attempts);
      if (attempts > 0) {
        plan.reattach_events.emplace_back(item.id, attempts);
      }
    }
  }
  Real grown_total = plan.outflow_cells;
  for (const auto& [id, c] : plan.resident) {
    grown_total += c;
  }
  plan.mean_mu_per_s = grown_total > 0.0 ? mu_weighted / grown_total : 0.0;

  const Real c_actual_mol_m3 = std::min(
      c_mix, (maint_actual_mol + growth_carbon_mol * growth_scale) / eff_volume_m3);
  plan.scalars.carbon_mol_m3 = c_mix - c_actual_mol_m3;
  const Real a_mix =
      upstream_scalars.acetate_mol_m3 +
      (scalars_.acetate_mol_m3 - upstream_scalars.acetate_mol_m3) *
          (1.0 - mix);
  plan.scalars.acetate_mol_m3 =
      a_mix + c_actual_mol_m3 * physio.ferm_acid_yield;
  for (size_t k = 0; k < scalars_.lumen_toxin_mol_m3.size(); ++k) {
    if (scalars_.lumen_toxin_mol_m3[k] > 0.0 ||
        upstream_scalars.lumen_toxin_mol_m3[k] > 0.0) {
      plan.scalars.lumen_toxin_mol_m3[k] = advect_and_decay_toxin(
          scalars_.lumen_toxin_mol_m3[k],
          upstream_scalars.lumen_toxin_mol_m3[k], 0.0, dt, tau,
          global.toxin_protease_decay_s);
    } else {
      plan.scalars.lumen_toxin_mol_m3[k] = 0.0;
    }
  }
  return plan;
}

void LumenCompartment::apply(const LumenStepPlan& plan,
                             const LumenStepPlan* upstream,
                             Real upstream_survival,
                             const std::map<TagID, Int>& deposited) {
  // Resident exemplars come from the pre-step state; upstream arrivals
  // carry their own. Map iteration is key-sorted in both passes, so
  // the result is permutation-invariant by construction (G3).
  std::map<TagID, LuminalLineage> next;
  for (const auto& [id, resident] : plan.resident) {
    Real count = resident;
    if (auto it = deposited.find(id); it != deposited.end()) {
      count -= static_cast<Real>(it->second);
    }
    if (count <= 0.0) continue;
    auto it = lineages_.find(id);
    LuminalLineage lin;
    lin.exemplar = it->second.exemplar;
    lin.count = count;
    next[id] = std::move(lin);
  }
  if (upstream != nullptr) {
    for (const auto& [id, pair] : upstream->outflow) {
      const Real arriving = pair.first * upstream_survival;
      if (arriving <= 0.0) continue;
      auto& lin = next[id];
      if (lin.count <= 0.0) {
        lin.exemplar = pair.second;
      }
      lin.count += arriving;
    }
  }
  lineages_ = std::move(next);
  scalars_ = plan.scalars;
}

Real LumenCompartment::guild_effective_load(
    Real own_guild_cells, Real total_cells,
    Real guild_partition_alpha) noexcept {
  const Real alpha = std::clamp(guild_partition_alpha, 0.0, 1.0);
  return (1.0 - alpha) * std::max<Real>(0.0, total_cells) +
         alpha * std::max<Real>(0.0, own_guild_cells);
}

Real LumenCompartment::advect_and_decay_toxin(
    Real current_conc, Real upstream_conc, Real added_conc, Real dt,
    Real transit_s, Real protease_decay_s) noexcept {
  const Real k_wash = 1.0 / std::max<Real>(transit_s, 1.0e-6);
  const Real k_decay = std::max<Real>(0.0, protease_decay_s);
  const Real k_tot = std::max<Real>(k_wash + k_decay, 1.0e-12);
  const Real inflow_rate = k_wash * std::max<Real>(0.0, upstream_conc);
  const Real steady = inflow_rate / k_tot;
  const Real dec = std::exp(-k_tot * std::max<Real>(0.0, dt));
  const Real next =
      std::max<Real>(0.0, current_conc) * dec + steady * (1.0 - dec) +
      std::max<Real>(0.0, added_conc);
  return std::max<Real>(0.0, next);
}

Real LumenCompartment::stochastic_low_count_round(RNG& rng, Real count,
                                                  Real discrete_threshold) {
  if (count <= 0.0) return 0.0;
  if (count >= discrete_threshold) return count;
  const Real fl = std::floor(count);
  const Real frac = count - fl;
  if (frac <= 0.0) return fl;
  return fl + (rng.bernoulli(frac) ? 1.0 : 0.0);
}

void LumenCompartment::sync_from_ecology(
    const std::vector<StrainSpecV2>& strains, const std::vector<Real>& counts,
    const std::array<Real, 4>& lumen_toxin, const Agent& base_exemplar) {
  lineages_.clear();
  const size_t n = std::min(strains.size(), counts.size());
  for (size_t i = 0; i < n; ++i) {
    if (counts[i] <= 0.0) continue;
    LuminalLineage lin;
    lin.exemplar = base_exemplar;
    lin.exemplar.identity.type = strains[i].strain_id;
    lin.exemplar.genome.lineage_id =
        (static_cast<TagID>(0xFD) << 48) |
        static_cast<TagID>(strains[i].strain_id + 1);
    lin.count = counts[i];
    lineages_[lin.exemplar.genome.lineage_id] = std::move(lin);
  }
  scalars_.lumen_toxin_mol_m3 = lumen_toxin;
}

Real LumenCompartment::purge(Real fraction) {
  Real removed = 0.0;
  for (auto& [id, lin] : lineages_) {
    removed += lin.count * fraction;
    lin.count *= (1.0 - fraction);
  }
  return removed;
}

Real LumenCompartment::total_cells() const {
  Real total = 0.0;
  for (const auto& [id, lin] : lineages_) {
    total += lin.count;
  }
  return total;
}

uint64_t LumenCompartment::fingerprint() const {
  uint64_t h = 0x9e3779b97f4a7c15ULL;
  for (const auto& [id, lin] : lineages_) {
    h = hash_combine(h, static_cast<uint64_t>(id));
    h = hash_combine(h, static_cast<uint64_t>(lin.count * 1e6));
    h = hash_combine(h, static_cast<uint64_t>(
                            lin.exemplar.genome.lineage_id));
  }
  h = hash_combine(h, static_cast<uint64_t>(scalars_.carbon_mol_m3 * 1e12));
  h = hash_combine(h,
                   static_cast<uint64_t>(scalars_.acetate_mol_m3 * 1e12));
  bool any_toxin = false;
  for (Real t : scalars_.lumen_toxin_mol_m3) {
    if (t > 0.0) {
      any_toxin = true;
      break;
    }
  }
  if (any_toxin) {
    for (Real t : scalars_.lumen_toxin_mol_m3) {
      h = hash_combine(h, static_cast<uint64_t>(t * 1e15));
    }
  }
  return h;
}

}  // namespace gutibm
