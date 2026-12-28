/* -----------------------------------------------------------------------
   GutIBM – MPI agent serialization implementation
   ----------------------------------------------------------------------- */

#include "agent_transfer.h"
#include "types.h"
#include <cstddef>
#include <algorithm>
#include <cstring>
#include <span>
#include <vector>

namespace gutibm {

namespace {

struct AgentIdentityXfer {
  int64_t tag;
  int32_t type;
  int32_t owner_rank;
};

struct AgentSpatialXfer {
  std::array<double, 3> x;
  std::array<double, 3> v;
  double radius;
  double mass;
  double outer_radius;
};

struct LegacyAgentMetabolismXfer {
  double mu_max;
  double mu_realized;
  double biomass;
  double maintenance;
  double realized_fermentation_fraction;
  double pending_growth_chemistry_biomass;
  double respired_oxygen_rate;
  std::array<double, NUM_RECEPTORS> receptor_expr;
  std::array<double, NUM_RECEPTORS> receptor_expr_base;
  double km_iron;
  double km_b12;
  double km_carbon;
};

struct AgentMetabolismXfer {
  LegacyAgentMetabolismXfer base;
  double can_utilize_carbon2;
};

struct AgentLifecycleXferV3 {
  int32_t state;
  double age;
  double sos_timer;
  double prophage_lysis_timer;
  double death_time;
  int32_t grid_cell;
  int32_t in_crypt;
  int32_t microcin_penalty_applied;
  int32_t has_prophage_immunity;
  int32_t has_inducible_prophage;
  int32_t prophage_induced;
};

struct AgentLifecycleXfer {
  int32_t state;
  double age;
  double sos_timer;
  double prophage_lysis_timer;
  double death_time;
  int32_t grid_cell;
  int32_t in_crypt;
  int32_t microcin_penalty_applied;
  int32_t has_prophage_immunity;
  int32_t has_inducible_prophage;
  int32_t prophage_induced;
  int32_t mucosal_attached;
};

struct AgentMotilityXfer {
  std::array<double, 3> swim_direction;
  double swim_speed;
  double run_timer;
  int32_t is_stopped;
  double stop_timer;
  double prev_carbon;
  double prev_oxygen;
  double prev_ai2;
};

struct AgentGenomeXfer {
  int64_t lineage_id;
  int64_t parent_id;
  uint32_t generation;
  uint32_t mutations;
  int32_t has_conjugative_plasmid;
  double plasmid_cost_amelioration;
  uint16_t cdi_type;
  uint16_t cdi_immunity;
  std::array<double, NUM_RECEPTORS> genome_receptor_expr;
  std::array<double, NUM_RECEPTORS> toxin_affinity;
  std::array<double, NUM_RECEPTORS> ligand_affinity;
  int32_t num_bi_loci;
};

constexpr int32_t kAgentTransferV2Magic = -2;
constexpr int32_t kAgentTransferV3Magic = -3;
constexpr int32_t kAgentTransferV4Magic = -4;

struct LegacyAgentLifecycleXfer {
  int32_t state;
  double age;
  double sos_timer;
  double death_time;
  int32_t grid_cell;
  int32_t in_crypt;
  int32_t microcin_penalty_applied;
};

struct LegacyAgentTransferData {
  AgentIdentityXfer identity;
  AgentSpatialXfer spatial;
  LegacyAgentMetabolismXfer metabolism;
  LegacyAgentLifecycleXfer lifecycle;
  AgentMotilityXfer motility;
  AgentGenomeXfer genome;
};

struct AgentTransferDataV2 {
  AgentIdentityXfer identity;
  AgentSpatialXfer spatial;
  LegacyAgentMetabolismXfer metabolism;
  AgentLifecycleXferV3 lifecycle;
  AgentMotilityXfer motility;
  AgentGenomeXfer genome;
};

struct AgentTransferDataV3 {
  AgentIdentityXfer identity;
  AgentSpatialXfer spatial;
  AgentMetabolismXfer metabolism;
  AgentLifecycleXferV3 lifecycle;
  AgentMotilityXfer motility;
  AgentGenomeXfer genome;
};

struct AgentTransferData {
  AgentIdentityXfer identity;
  AgentSpatialXfer spatial;
  AgentMetabolismXfer metabolism;
  AgentLifecycleXfer lifecycle;
  AgentMotilityXfer motility;
  AgentGenomeXfer genome;
};

void copy_legacy_metabolism(
    AgentMetabolismXfer& out, const LegacyAgentMetabolismXfer& in) {
  out.base = in;
}

void copy_v3_lifecycle(
    AgentLifecycleXfer& out, const AgentLifecycleXferV3& in) {
  out.state = in.state;
  out.age = in.age;
  out.sos_timer = in.sos_timer;
  out.prophage_lysis_timer = in.prophage_lysis_timer;
  out.death_time = in.death_time;
  out.grid_cell = in.grid_cell;
  out.in_crypt = in.in_crypt;
  out.microcin_penalty_applied = in.microcin_penalty_applied;
  out.has_prophage_immunity = in.has_prophage_immunity;
  out.has_inducible_prophage = in.has_inducible_prophage;
  out.prophage_induced = in.prophage_induced;
  out.mucosal_attached = 0;
}

AgentTransferData upgrade_legacy_transfer(const LegacyAgentTransferData& leg) {
  AgentTransferData d{};
  d.identity = leg.identity;
  d.spatial = leg.spatial;
  copy_legacy_metabolism(d.metabolism, leg.metabolism);
  d.metabolism.can_utilize_carbon2 = 0.0;
  d.lifecycle.state = leg.lifecycle.state;
  d.lifecycle.age = leg.lifecycle.age;
  d.lifecycle.sos_timer = leg.lifecycle.sos_timer;
  d.lifecycle.prophage_lysis_timer = -1.0;
  d.lifecycle.death_time = leg.lifecycle.death_time;
  d.lifecycle.grid_cell = leg.lifecycle.grid_cell;
  d.lifecycle.in_crypt = leg.lifecycle.in_crypt;
  d.lifecycle.microcin_penalty_applied = leg.lifecycle.microcin_penalty_applied;
  d.lifecycle.has_prophage_immunity = 0;
  d.lifecycle.has_inducible_prophage = 0;
  d.lifecycle.prophage_induced = 0;
  d.lifecycle.mucosal_attached = 0;
  d.motility = leg.motility;
  d.genome = leg.genome;
  return d;
}

AgentTransferData upgrade_v2_transfer(const AgentTransferDataV2& old) {
  AgentTransferData d{};
  d.identity = old.identity;
  d.spatial = old.spatial;
  copy_legacy_metabolism(d.metabolism, old.metabolism);
  d.metabolism.can_utilize_carbon2 = 0.0;
  copy_v3_lifecycle(d.lifecycle, old.lifecycle);
  d.motility = old.motility;
  d.genome = old.genome;
  return d;
}

AgentTransferData upgrade_v3_transfer(const AgentTransferDataV3& old) {
  AgentTransferData d{};
  d.identity = old.identity;
  d.spatial = old.spatial;
  d.metabolism = old.metabolism;
  copy_v3_lifecycle(d.lifecycle, old.lifecycle);
  d.motility = old.motility;
  d.genome = old.genome;
  return d;
}

struct BIClusterTransferData {
  uint16_t toxin_id;
  uint16_t immunity_id;
  int32_t  target;
  int32_t  bclass;
  double   pI;
  double   diff_coeff;
  double   retardation;
  double   molecular_weight;
  double   immunity_binding_affinity;
  double   protease_half_life;
  int32_t  release_mode;
  int32_t  is_nuclease;
  double   burst_size;
  double   phage_induction_rate;
  double   phage_burst_size;
  double   phage_lysogeny_rate;
};

void pack_agent(const Agent& a, AgentTransferData& d) {
  d.identity.tag = a.identity.tag;
  d.identity.type = a.identity.type;
  d.identity.owner_rank = a.identity.owner_rank;
  for (int k = 0; k < 3; ++k) {
    d.spatial.x[k] = a.x[k];
    d.spatial.v[k] = a.v[k];
  }
  d.spatial.radius = a.radius;
  d.spatial.mass = a.mass;
  d.spatial.outer_radius = a.outer_radius;
  d.metabolism.base.mu_max = a.mu_max;
  d.metabolism.base.mu_realized = a.mu_realized;
  d.metabolism.base.biomass = a.biomass;
  d.metabolism.base.maintenance = a.maintenance;
  d.metabolism.base.realized_fermentation_fraction =
      a.realized_fermentation_fraction;
  d.metabolism.base.pending_growth_chemistry_biomass =
      a.pending_growth_chemistry_biomass;
  d.metabolism.base.respired_oxygen_rate = a.respired_oxygen_rate;
  for (int k = 0; k < NUM_RECEPTORS; ++k)
    d.metabolism.base.receptor_expr[k] = a.receptor_expr[k];
  for (int k = 0; k < NUM_RECEPTORS; ++k)
    d.metabolism.base.receptor_expr_base[k] = a.receptor_expr_base[k];
  d.metabolism.base.km_iron = a.km.km_iron;
  d.metabolism.base.km_b12 = a.km.km_b12;
  d.metabolism.base.km_carbon = a.km.km_carbon;
  d.metabolism.can_utilize_carbon2 = a.can_utilize_carbon2;
  d.lifecycle.state = static_cast<int32_t>(to_underlying(a.state));
  d.lifecycle.age = a.timers.age;
  d.lifecycle.sos_timer = a.timers.sos_timer;
  d.lifecycle.prophage_lysis_timer = a.timers.prophage_lysis_timer;
  d.lifecycle.death_time = a.timers.death_time;
  d.lifecycle.grid_cell = a.grid_cell;
  d.lifecycle.in_crypt = a.flags.in_crypt ? 1 : 0;
  d.lifecycle.microcin_penalty_applied =
      a.flags.microcin_penalty_applied ? 1 : 0;
  d.lifecycle.has_prophage_immunity = a.flags.has_prophage_immunity ? 1 : 0;
  d.lifecycle.has_inducible_prophage = a.flags.has_inducible_prophage ? 1 : 0;
  d.lifecycle.prophage_induced = a.flags.prophage_induced ? 1 : 0;
  d.lifecycle.mucosal_attached = a.flags.mucosal_attached ? 1 : 0;
  for (int k = 0; k < 3; ++k)
    d.motility.swim_direction[k] = a.motility.swim_direction[k];
  d.motility.swim_speed = a.motility.swim_speed;
  d.motility.run_timer = a.motility.run_timer;
  d.motility.is_stopped = a.motility.is_stopped ? 1 : 0;
  d.motility.stop_timer = a.motility.stop_timer;
  d.motility.prev_carbon = a.motility.prev_carbon;
  d.motility.prev_oxygen = a.motility.prev_oxygen;
  d.motility.prev_ai2 = a.motility.prev_ai2;
  d.genome.lineage_id = a.genome.lineage_id;
  d.genome.parent_id = a.genome.parent_id;
  d.genome.generation = a.genome.generation;
  d.genome.mutations = a.genome.mutations;
  d.genome.has_conjugative_plasmid = a.genome.has_conjugative_plasmid ? 1 : 0;
  d.genome.plasmid_cost_amelioration = a.genome.plasmid_cost_amelioration;
  d.genome.cdi_type = a.genome.cdi_type;
  d.genome.cdi_immunity = a.genome.cdi_immunity;
  for (int k = 0; k < NUM_RECEPTORS; ++k) {
    d.genome.genome_receptor_expr[k] = a.genome.receptor_expression[k];
    d.genome.toxin_affinity[k] = a.genome.toxin_affinity[k];
    d.genome.ligand_affinity[k] = a.genome.ligand_affinity[k];
  }
  d.genome.num_bi_loci = static_cast<int32_t>(a.genome.bi_loci.size());
}

void pack_bi_cluster(const BICluster& c, BIClusterTransferData& d) {
  d.toxin_id = c.toxin_id;
  d.immunity_id = c.immunity_id;
  d.target = static_cast<int32_t>(to_underlying(c.target));
  d.bclass = static_cast<int32_t>(to_underlying(c.bclass));
  d.pI = c.pI;
  d.diff_coeff = c.diff_coeff;
  d.retardation = c.retardation;
  d.molecular_weight = c.molecular_weight;
  d.immunity_binding_affinity = c.immunity_binding_affinity;
  d.protease_half_life = c.protease_half_life;
  d.release_mode = static_cast<int32_t>(to_underlying(c.release_mode));
  d.is_nuclease = c.is_nuclease ? 1 : 0;
  d.burst_size = c.burst_size;
  d.phage_induction_rate = c.phage_induction_rate;
  d.phage_burst_size = c.phage_burst_size;
  d.phage_lysogeny_rate = c.phage_lysogeny_rate;
}

Agent unpack_agent(const AgentTransferData& d, const BIClusterTransferData* bi_data) {
  Agent a = Agent::create_default(d.identity.tag, d.identity.type,
                                  {d.spatial.x[0], d.spatial.x[1], d.spatial.x[2]},
                                  d.metabolism.base.mu_max);
  a.identity.owner_rank = d.identity.owner_rank;
  for (int k = 0; k < 3; ++k) a.v[k] = d.spatial.v[k];
  a.radius = d.spatial.radius;
  a.mass = d.spatial.mass;
  a.outer_radius = d.spatial.outer_radius;
  a.mu_realized = d.metabolism.base.mu_realized;
  a.biomass = d.metabolism.base.biomass;
  a.maintenance = d.metabolism.base.maintenance;
  a.realized_fermentation_fraction =
      d.metabolism.base.realized_fermentation_fraction;
  a.pending_growth_chemistry_biomass =
      d.metabolism.base.pending_growth_chemistry_biomass;
  a.respired_oxygen_rate = d.metabolism.base.respired_oxygen_rate;
  for (int k = 0; k < NUM_RECEPTORS; ++k)
    a.receptor_expr[k] = d.metabolism.base.receptor_expr[k];
  for (int k = 0; k < NUM_RECEPTORS; ++k)
    a.receptor_expr_base[k] = d.metabolism.base.receptor_expr_base[k];
  a.km.km_iron = d.metabolism.base.km_iron;
  a.km.km_b12 = d.metabolism.base.km_b12;
  a.km.km_carbon = d.metabolism.base.km_carbon;
  a.can_utilize_carbon2 = d.metabolism.can_utilize_carbon2;
  a.state = static_cast<PhenoState>(d.lifecycle.state);
  a.timers.age = d.lifecycle.age;
  a.timers.sos_timer = d.lifecycle.sos_timer;
  a.timers.prophage_lysis_timer = d.lifecycle.prophage_lysis_timer;
  a.timers.death_time = d.lifecycle.death_time;
  a.grid_cell = d.lifecycle.grid_cell;
  a.flags.in_crypt = (d.lifecycle.in_crypt != 0);
  a.flags.microcin_penalty_applied =
      (d.lifecycle.microcin_penalty_applied != 0);
  a.flags.has_prophage_immunity = (d.lifecycle.has_prophage_immunity != 0);
  a.flags.has_inducible_prophage = (d.lifecycle.has_inducible_prophage != 0);
  a.flags.prophage_induced = (d.lifecycle.prophage_induced != 0);
  a.flags.mucosal_attached = (d.lifecycle.mucosal_attached != 0);
  a.flags.is_ghost = false;
  for (int k = 0; k < 3; ++k)
    a.motility.swim_direction[k] = d.motility.swim_direction[k];
  a.motility.swim_speed = d.motility.swim_speed;
  a.motility.run_timer = d.motility.run_timer;
  a.motility.is_stopped = (d.motility.is_stopped != 0);
  a.motility.stop_timer = d.motility.stop_timer;
  a.motility.prev_carbon = d.motility.prev_carbon;
  a.motility.prev_oxygen = d.motility.prev_oxygen;
  a.motility.prev_ai2 = d.motility.prev_ai2;
  a.genome.lineage_id = d.genome.lineage_id;
  a.genome.parent_id = d.genome.parent_id;
  a.genome.generation = d.genome.generation;
  a.genome.mutations = d.genome.mutations;
  a.genome.has_conjugative_plasmid = (d.genome.has_conjugative_plasmid != 0);
  a.genome.plasmid_cost_amelioration = d.genome.plasmid_cost_amelioration;
  a.genome.cdi_type = d.genome.cdi_type;
  a.genome.cdi_immunity = d.genome.cdi_immunity;
  for (int k = 0; k < NUM_RECEPTORS; ++k) {
    a.genome.receptor_expression[k] = d.genome.genome_receptor_expr[k];
    a.genome.toxin_affinity[k] = d.genome.toxin_affinity[k];
    a.genome.ligand_affinity[k] = d.genome.ligand_affinity[k];
  }

  a.genome.bi_loci.resize(d.genome.num_bi_loci);
  for (int k = 0; k < d.genome.num_bi_loci; ++k) {
    const auto& bd = bi_data[k];
    a.genome.bi_loci[k].toxin_id = bd.toxin_id;
    a.genome.bi_loci[k].immunity_id = bd.immunity_id;
    a.genome.bi_loci[k].target = static_cast<ReceptorType>(bd.target);
    a.genome.bi_loci[k].bclass = static_cast<BacteriocinClass>(bd.bclass);
    a.genome.bi_loci[k].pI = bd.pI;
    a.genome.bi_loci[k].diff_coeff = bd.diff_coeff;
    a.genome.bi_loci[k].retardation = bd.retardation;
    a.genome.bi_loci[k].molecular_weight = bd.molecular_weight;
    a.genome.bi_loci[k].immunity_binding_affinity = bd.immunity_binding_affinity;
    a.genome.bi_loci[k].protease_half_life = bd.protease_half_life;
    a.genome.bi_loci[k].release_mode =
        static_cast<ReleaseMode>(bd.release_mode);
    a.genome.bi_loci[k].is_nuclease = (bd.is_nuclease != 0);
    a.genome.bi_loci[k].burst_size = bd.burst_size;
    a.genome.bi_loci[k].phage_induction_rate = bd.phage_induction_rate;
    a.genome.bi_loci[k].phage_burst_size = bd.phage_burst_size;
    a.genome.bi_loci[k].phage_lysogeny_rate = bd.phage_lysogeny_rate;
  }
  return a;
}

}  // namespace

namespace {

template <typename T>
void append_bytes(std::vector<char>& buf, const T& value) {
  const auto bytes = std::as_bytes(std::span<const T, 1>(&value, 1));
  for (const std::byte b : bytes) {
    buf.push_back(static_cast<char>(to_underlying(b)));
  }
}

enum class TransferFormat : uint8_t {
  LegacyV1,
  PreCarbon2V2,
  PreAdhesionV3,
  CurrentV4,
};

struct TransferHeader {
  TransferFormat format = TransferFormat::LegacyV1;
  int32_t count = 0;
};

TransferHeader read_transfer_header(const std::vector<char>& buf,
                                    size_t& offset) {
  TransferHeader header;
  if (buf.size() < sizeof(int32_t)) return header;
  int32_t first = 0;
  std::memcpy(&first, buf.data() + offset, sizeof(first));
  offset += sizeof(first);
  header.count = first;
  if (first != kAgentTransferV2Magic && first != kAgentTransferV3Magic
      && first != kAgentTransferV4Magic) {
    return header;
  }
  if (offset + sizeof(int32_t) > buf.size()) {
    header.count = 0;
    return header;
  }
  if (first == kAgentTransferV2Magic) {
    header.format = TransferFormat::PreCarbon2V2;
  } else if (first == kAgentTransferV3Magic) {
    header.format = TransferFormat::PreAdhesionV3;
  } else {
    header.format = TransferFormat::CurrentV4;
  }
  std::memcpy(&header.count, buf.data() + offset, sizeof(header.count));
  offset += sizeof(header.count);
  return header;
}

bool read_transfer_data(const std::vector<char>& buf, size_t& offset,
                        TransferFormat format, AgentTransferData& out) {
  if (format == TransferFormat::CurrentV4) {
    if (offset + sizeof(AgentTransferData) > buf.size()) return false;
    std::memcpy(&out, buf.data() + offset, sizeof(out));
    offset += sizeof(out);
    return true;
  }
  if (format == TransferFormat::PreAdhesionV3) {
    if (offset + sizeof(AgentTransferDataV3) > buf.size()) return false;
    AgentTransferDataV3 old{};
    std::memcpy(&old, buf.data() + offset, sizeof(old));
    offset += sizeof(old);
    out = upgrade_v3_transfer(old);
    return true;
  }
  if (format == TransferFormat::PreCarbon2V2) {
    if (offset + sizeof(AgentTransferDataV2) > buf.size()) return false;
    AgentTransferDataV2 old{};
    std::memcpy(&old, buf.data() + offset, sizeof(old));
    offset += sizeof(old);
    out = upgrade_v2_transfer(old);
    return true;
  }
  if (offset + sizeof(LegacyAgentTransferData) > buf.size()) return false;
  LegacyAgentTransferData legacy{};
  std::memcpy(&legacy, buf.data() + offset, sizeof(legacy));
  offset += sizeof(legacy);
  out = upgrade_legacy_transfer(legacy);
  return true;
}

bool read_bi_transfer_data(const std::vector<char>& buf, size_t& offset,
                           int32_t count,
                           std::vector<BIClusterTransferData>& out) {
  if (count < 0) return false;
  out.resize(static_cast<size_t>(count));
  for (int32_t k = 0; k < count; ++k) {
    if (offset + sizeof(BIClusterTransferData) > buf.size()) return false;
    std::memcpy(&out[static_cast<size_t>(k)], buf.data() + offset,
                sizeof(BIClusterTransferData));
    offset += sizeof(BIClusterTransferData);
  }
  return true;
}

bool read_transfer_agent(const std::vector<char>& buf, size_t& offset,
                         TransferFormat format, Agent& out) {
  AgentTransferData data{};
  if (!read_transfer_data(buf, offset, format, data)) return false;
  std::vector<BIClusterTransferData> bi_data;
  if (!read_bi_transfer_data(
          buf, offset, data.genome.num_bi_loci, bi_data)) {
    return false;
  }
  out = unpack_agent(data, bi_data.data());
  return true;
}

AgentTransferDataV3 downgrade_v4_to_v3(const AgentTransferData& v4) {
  AgentTransferDataV3 v3{};
  v3.identity = v4.identity;
  v3.spatial = v4.spatial;
  v3.metabolism = v4.metabolism;
  v3.lifecycle.state = v4.lifecycle.state;
  v3.lifecycle.age = v4.lifecycle.age;
  v3.lifecycle.sos_timer = v4.lifecycle.sos_timer;
  v3.lifecycle.prophage_lysis_timer = v4.lifecycle.prophage_lysis_timer;
  v3.lifecycle.death_time = v4.lifecycle.death_time;
  v3.lifecycle.grid_cell = v4.lifecycle.grid_cell;
  v3.lifecycle.in_crypt = v4.lifecycle.in_crypt;
  v3.lifecycle.microcin_penalty_applied = v4.lifecycle.microcin_penalty_applied;
  v3.lifecycle.has_prophage_immunity = v4.lifecycle.has_prophage_immunity;
  v3.lifecycle.has_inducible_prophage = v4.lifecycle.has_inducible_prophage;
  v3.lifecycle.prophage_induced = v4.lifecycle.prophage_induced;
  v3.motility = v4.motility;
  v3.genome = v4.genome;
  return v3;
}

}  // namespace

void agent_transfer_serialize(const std::vector<Agent>& agents,
                              std::vector<char>& buf) {
  buf.clear();
  const bool any_attached = std::any_of(
      agents.begin(), agents.end(),
      [](const Agent& a) { return a.flags.mucosal_attached; });
  append_bytes(buf, any_attached ? kAgentTransferV4Magic : kAgentTransferV3Magic);
  auto count = static_cast<int32_t>(agents.size());
  append_bytes(buf, count);
  for (const auto& a : agents) {
    AgentTransferData d{};
    pack_agent(a, d);
    if (any_attached) {
      append_bytes(buf, d);
    } else {
      const AgentTransferDataV3 d3 = downgrade_v4_to_v3(d);
      append_bytes(buf, d3);
    }
    for (const auto& c : a.genome.bi_loci) {
      BIClusterTransferData bd{};
      pack_bi_cluster(c, bd);
      append_bytes(buf, bd);
    }
  }
}

std::vector<Agent> agent_transfer_deserialize(const std::vector<char>& buf) {
  std::vector<Agent> result;
  size_t offset = 0;
  const TransferHeader header = read_transfer_header(buf, offset);
  if (header.count <= 0) return result;

  result.reserve(static_cast<size_t>(header.count));
  for (int32_t i = 0; i < header.count; ++i) {
    Agent agent;
    if (!read_transfer_agent(buf, offset, header.format, agent)) break;
    result.push_back(std::move(agent));
  }
  return result;
}

}  // namespace gutibm
