/* -----------------------------------------------------------------------
   GutIBM – MPI agent transfer round-trip tests
   ----------------------------------------------------------------------- */

#include "agent_transfer.h"
#include "plasmid.h"
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>

using namespace gutibm;


namespace {

struct AgentIdentityXferMirror {
  int64_t tag;
  int32_t type;
  int32_t owner_rank;
};

struct AgentSpatialXferMirror {
  std::array<double, 3> x;
  std::array<double, 3> v;
  double radius;
  double mass;
  double outer_radius;
};

struct LegacyAgentMetabolismXferMirror {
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

struct AgentMetabolismXferMirror {
  LegacyAgentMetabolismXferMirror base;
  double can_utilize_carbon2;
};

struct AgentLifecycleXferV3Mirror {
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

struct AgentLifecycleXferV4Mirror {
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

}  // namespace

void test_round_trip_preserves_state() {
  Agent a = Agent::create_default(42, 3, {10e-6, 20e-6, 30e-6}, 4e-4);
  a.flags.in_crypt = true;
  a.flags.microcin_penalty_applied = true;
  a.flags.mucosal_attached = true;
  a.mu_realized = 1.2e-5;
  a.can_utilize_carbon2 = 0.75;
  a.respired_oxygen_rate = 2.5e-19;
  a.motility.prev_ai2 = 3.5e-8;
  a.genome.toxin_affinity[to_underlying(ReceptorType::BtuB)] = 0.05;
  a.genome.ligand_affinity[to_underlying(ReceptorType::FepA)] = 0.75;
  a.genome.has_conjugative_plasmid = true;

  BICluster bi = PlasmidLibrary::colicin_E1();
  bi.immunity_binding_affinity = 0.12;
  a.genome.bi_loci.push_back(bi);

  BICluster bi2 = PlasmidLibrary::colicin_B();
  bi2.immunity_binding_affinity = 1.0;
  a.genome.bi_loci.push_back(bi2);

  std::vector<Agent> in = {a};
  std::vector<char> buf;
  agent_transfer_serialize(in, buf);
  std::vector<Agent> out = agent_transfer_deserialize(buf);

  assert(out.size() == 1);
  const Agent& b = out[0];

  assert(b.identity.tag == a.identity.tag);
  assert(b.flags.in_crypt == true);
  assert(b.flags.microcin_penalty_applied == true);
  assert(b.flags.mucosal_attached == true);
  assert(std::abs(b.mu_realized - a.mu_realized) < 1e-20);
  assert(std::abs(b.can_utilize_carbon2 - a.can_utilize_carbon2) < 1e-15);
  assert(std::abs(b.respired_oxygen_rate - a.respired_oxygen_rate) < 1e-30);
  assert(std::abs(b.motility.prev_ai2 - a.motility.prev_ai2) < 1e-20);
  assert(b.genome.has_conjugative_plasmid == true);
  assert(std::abs(b.genome.toxin_affinity[to_underlying(ReceptorType::BtuB)] - 0.05) < 1e-12);
  assert(std::abs(b.genome.ligand_affinity[to_underlying(ReceptorType::FepA)] - 0.75) < 1e-12);
  assert(b.genome.bi_loci.size() == 2);
  assert(std::abs(b.genome.bi_loci[0].immunity_binding_affinity - 0.12) < 1e-12);
  assert(std::abs(b.genome.bi_loci[1].immunity_binding_affinity - 1.0) < 1e-12);

  std::cout << "  test_round_trip_preserves_state: PASSED\n";
}


void test_checkpoint_v2_blob_decodes_with_zero_carbon2() {
  Agent a = Agent::create_default(77, 2, {1e-6, 2e-6, 3e-6}, 4e-4);
  a.flags.has_prophage_immunity = true;
  a.flags.has_inducible_prophage = true;
  a.flags.prophage_induced = true;
  a.timers.prophage_lysis_timer = 12.5;
  a.mu_realized = 2.0e-5;
  a.can_utilize_carbon2 = 0.75;
  a.genome.bi_loci.push_back(PlasmidLibrary::colicin_E1());

  std::vector<char> buf;
  agent_transfer_serialize({a}, buf);

  // Reconstruct V3 blob (removing V4 mucosal_attached field + padding delta)
  // and V2 blob (also removing carbon2).
  constexpr size_t lifecycle_offset_v4 =
      2 * sizeof(int32_t) + sizeof(AgentIdentityXferMirror)
      + sizeof(AgentSpatialXferMirror) + sizeof(AgentMetabolismXferMirror);
  constexpr size_t lifecycle_extra =
      sizeof(AgentLifecycleXferV4Mirror) - sizeof(AgentLifecycleXferV3Mirror);

  {
    std::vector<char> v3_buf = buf;
    const int32_t v3_magic = -3;
    std::memcpy(v3_buf.data(), &v3_magic, sizeof(v3_magic));
    const size_t erase_pos =
        lifecycle_offset_v4 + sizeof(AgentLifecycleXferV3Mirror);
    v3_buf.erase(v3_buf.begin() + static_cast<std::ptrdiff_t>(erase_pos),
                 v3_buf.begin() + static_cast<std::ptrdiff_t>(
                     erase_pos + lifecycle_extra));
    const std::vector<Agent> out_v3 = agent_transfer_deserialize(v3_buf);
    assert(out_v3.size() == 1);
    assert(out_v3[0].identity.tag == a.identity.tag);
    assert(std::abs(out_v3[0].can_utilize_carbon2 - 0.75) < 1e-15);
    assert(!out_v3[0].flags.mucosal_attached);
    assert(out_v3[0].genome.bi_loci.size() == 1);
  }

  const int32_t v2_magic = -2;
  std::memcpy(buf.data(), &v2_magic, sizeof(v2_magic));
  const size_t erase_v4_pos =
      lifecycle_offset_v4 + sizeof(AgentLifecycleXferV3Mirror);
  buf.erase(buf.begin() + static_cast<std::ptrdiff_t>(erase_v4_pos),
            buf.begin() + static_cast<std::ptrdiff_t>(
                erase_v4_pos + lifecycle_extra));
  constexpr size_t carbon2_offset =
      2 * sizeof(int32_t) + sizeof(AgentIdentityXferMirror)
      + sizeof(AgentSpatialXferMirror)
      + sizeof(LegacyAgentMetabolismXferMirror);
  buf.erase(buf.begin() + static_cast<std::ptrdiff_t>(carbon2_offset),
            buf.begin() + static_cast<std::ptrdiff_t>(
                carbon2_offset + sizeof(double)));

  const std::vector<Agent> out = agent_transfer_deserialize(buf);
  assert(out.size() == 1);
  const Agent& b = out[0];
  assert(b.identity.tag == a.identity.tag);
  assert(std::abs(b.mu_realized - a.mu_realized) < 1e-20);
  assert(b.can_utilize_carbon2 == 0.0);
  assert(!b.flags.mucosal_attached);
  assert(b.flags.has_prophage_immunity);
  assert(b.flags.has_inducible_prophage);
  assert(b.flags.prophage_induced);
  assert(std::abs(b.timers.prophage_lysis_timer - 12.5) < 1e-12);
  assert(b.genome.bi_loci.size() == 1);
  assert(b.genome.bi_loci[0].toxin_id == a.genome.bi_loci[0].toxin_id);

  std::cout << "  test_checkpoint_v2_blob_decodes_with_zero_carbon2: PASSED\n";
}

void test_round_trip_multiple_agents() {
  std::vector<Agent> in;
  for (int i = 0; i < 5; ++i) {
    Agent a = Agent::create_default(i + 1, 1, {i * 5e-6, 0, 10e-6}, 5e-4);
    a.flags.in_crypt = (i % 2 == 0);
    in.push_back(a);
  }

  std::vector<char> buf;
  agent_transfer_serialize(in, buf);
  auto out = agent_transfer_deserialize(buf);
  assert(out.size() == in.size());
  for (size_t i = 0; i < in.size(); ++i) {
    assert(out[i].identity.tag == in[i].identity.tag);
    assert(out[i].flags.in_crypt == in[i].flags.in_crypt);
  }

  std::cout << "  test_round_trip_multiple_agents: PASSED\n";
}

int main() {
  std::cout << "=== Agent Transfer Tests ===\n";
  test_round_trip_preserves_state();
  test_checkpoint_v2_blob_decodes_with_zero_carbon2();
  test_round_trip_multiple_agents();
  std::cout << "All agent transfer tests passed.\n";
  return 0;
}
