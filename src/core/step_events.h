/* -----------------------------------------------------------------------
   GutIBM – Per-step event counters for HDF5 summary layer (Spec 4)
   ----------------------------------------------------------------------- */

#ifndef GUTIBM_STEP_EVENTS_H
#define GUTIBM_STEP_EVENTS_H

#include "types.h"
#include <array>

namespace gutibm {

enum class ProvenanceCause : Int {
  COLICIN = 0,
  CDI = 1,
  WASHOUT = 2,
  BOUNDARY = 3,
  LYSIS = 5,
  PROPHAGE_LYTIC = 6,
  DILUTION = 7,
  // Value 4 was STARVATION and is retired.
};

struct KillProvenanceEvent {
  TagID victim_id = 0;
  // Simulation clock at the kill, stamped by Simulation::record_kill_provenance.
  // Same clock as ToxinBurstSource::creation_time, so a LYSIS event's
  // event_time_s is the release-window origin of the burst it spawned.
  Int event_step = 0;
  Real event_time_s = 0.0;
  Vec3 position{};
  Int strain = 0;
  ProvenanceCause cause = ProvenanceCause::COLICIN;
  TagID cdi_attacker_id = 0;
  bool cdi_attacker_known = false;
  std::array<Real, 4> toxin_concentration{};
  std::array<Real, 4> toxin_occupancy{};
  std::array<Real, 4> toxin_hazard{};
};

// Matches summary n_by_type width in hdf5_writer.cpp.
static constexpr Int MAX_AGENT_TYPES = 8;

struct StepEvents {
  Int sos_inductions = 0;
  Int phage_inductions = 0;
  Int mortality_colicin = 0;
  Int mortality_cdi = 0;
  Int outflow_washout = 0;
  Int outflow_boundary = 0;
  Int outflow_dilution = 0;
  Int mortality_lysis = 0;
  Int divisions = 0;
  // Per-identity-type mother divisions; divisions == sum(divisions_by_type)
  // when all increments go through record_division().
  std::array<Int, MAX_AGENT_TYPES> divisions_by_type{};
  Int conjugation_transfers = 0;
  Int mutations = 0;
  Int immigrations = 0;
  // Spec 14 temperate prophage counters and virion conservation ledger
  Int prophage_inductions = 0;
  Int prophage_lytic_kills = 0;
  Int prophage_lysogen_conversions = 0;
  Real virions_released = 0.0;
  Real virions_adsorbed = 0.0;
  Real virions_decayed = 0.0;
  Real prophage_bacterium_seconds = 0.0;
  Real prophage_inducible_bacterium_seconds = 0.0;
  Real prophage_induction_rate_per_bacterium_day = 0.0;
  Real prophage_induction_rate_per_inducible_bacterium_day = 0.0;
  Real sos_basal_rate = 0.0;
  Real sos_post_division_rate = 0.0;
  Real sos_nuclease_cross_induction_rate = 0.0;
  Real sos_ros_rate = 0.0;
  // Post-gate, dt-weighted expected-event accumulators and explicit exposure denominator
  Real sos_eligible_bacterium_seconds = 0.0;
  Real sos_basal_expected_events = 0.0;
  Real sos_post_division_expected_events = 0.0;
  Real sos_nuclease_cross_expected_events = 0.0;
  Real sos_ros_expected_events = 0.0;
  Real prophage_spontaneous_expected_events = 0.0;
  Real prophage_nuclease_expected_events = 0.0;
  Real prophage_ros_expected_events = 0.0;
  Real prophage_exogenous_expected_events = 0.0;

  void record_division(Int agent_type) {
    ++divisions;
    if (agent_type >= 0 && agent_type < MAX_AGENT_TYPES) {
      ++divisions_by_type[static_cast<size_t>(agent_type)];
    }
  }

  void refresh_prophage_daily_rate() {
    prophage_induction_rate_per_bacterium_day =
        prophage_bacterium_seconds > 0.0
            ? (static_cast<Real>(prophage_inductions)
               / prophage_bacterium_seconds) * 86400.0
            : 0.0;
    prophage_induction_rate_per_inducible_bacterium_day =
        prophage_inducible_bacterium_seconds > 0.0
            ? (static_cast<Real>(prophage_inductions)
               / prophage_inducible_bacterium_seconds) * 86400.0
            : 0.0;
  }

  void add(const StepEvents& other) {
    sos_inductions += other.sos_inductions;
    phage_inductions += other.phage_inductions;
    mortality_colicin += other.mortality_colicin;
    mortality_cdi += other.mortality_cdi;
    outflow_washout += other.outflow_washout;
    outflow_boundary += other.outflow_boundary;
    outflow_dilution += other.outflow_dilution;
    mortality_lysis += other.mortality_lysis;
    divisions += other.divisions;
    for (Int i = 0; i < MAX_AGENT_TYPES; ++i) {
      divisions_by_type[static_cast<size_t>(i)] +=
          other.divisions_by_type[static_cast<size_t>(i)];
    }
    conjugation_transfers += other.conjugation_transfers;
    mutations += other.mutations;
    immigrations += other.immigrations;
    prophage_inductions += other.prophage_inductions;
    prophage_lytic_kills += other.prophage_lytic_kills;
    prophage_lysogen_conversions += other.prophage_lysogen_conversions;
    virions_released += other.virions_released;
    virions_adsorbed += other.virions_adsorbed;
    virions_decayed += other.virions_decayed;
    prophage_bacterium_seconds += other.prophage_bacterium_seconds;
    prophage_inducible_bacterium_seconds +=
        other.prophage_inducible_bacterium_seconds;
    refresh_prophage_daily_rate();
    sos_basal_rate += other.sos_basal_rate;
    sos_post_division_rate += other.sos_post_division_rate;
    sos_nuclease_cross_induction_rate += other.sos_nuclease_cross_induction_rate;
    sos_ros_rate += other.sos_ros_rate;
    sos_eligible_bacterium_seconds += other.sos_eligible_bacterium_seconds;
    sos_basal_expected_events += other.sos_basal_expected_events;
    sos_post_division_expected_events += other.sos_post_division_expected_events;
    sos_nuclease_cross_expected_events += other.sos_nuclease_cross_expected_events;
    sos_ros_expected_events += other.sos_ros_expected_events;
    prophage_spontaneous_expected_events += other.prophage_spontaneous_expected_events;
    prophage_nuclease_expected_events += other.prophage_nuclease_expected_events;
    prophage_ros_expected_events += other.prophage_ros_expected_events;
    prophage_exogenous_expected_events += other.prophage_exogenous_expected_events;
  }

  void reset() { *this = StepEvents{}; }
};

struct MechanicsStats {
  Int displacement_clamps = 0;

  void add(const MechanicsStats& other) {
    displacement_clamps += other.displacement_clamps;
  }

  void reset() { *this = MechanicsStats{}; }
};

}  // namespace gutibm

#endif  // GUTIBM_STEP_EVENTS_H
