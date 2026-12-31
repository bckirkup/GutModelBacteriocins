// Regression: continuous luminal inoculation of a live audit patch must be
// credited to the segment ledger (external_arrivals).  Before the fix the
// integer stock census outgrew expected_stocks and non-lattice live audits
// terminated ClosureViolation at the first immigrant arrival.
#include "input_parser.h"
#include "segment.h"

#include <cassert>
#include <iostream>

using namespace gutibm;

int main() {
  auto cfg = InputParser::default_config();
  cfg.seed = 1234;
  cfg.initial_strains = {SimulationConfig::InitialStrain{}};
  cfg.initial_strains.front().count = 1;
  cfg.enabled_fixes = {"motility"};
  cfg.cell_bio.motility.enabled = false;
  auto& l = cfg.layer2;
  l.enabled = true;
  l.n_patches = 1;
  l.audit.patch_index = 0;
  l.patch_lateral_m = 200e-6;
  l.patch_depth_m = 150e-6;
  l.initial_founder_cells = 20;
  l.initial_patch_fraction = 1.0;
  l.initial_pool_cells = 0;
  l.transit_half_life_s = 1e12;
  l.reattach_prob_per_transit = 0.0;
  l.contraction_rate_per_min = 0.0;
  l.agent_loss_fraction = 0.0;
  l.live_immigration_rate_per_s = 0.5;  // ~30 arrivals per 60 s step

  MucusSegment seg;
  seg.init(cfg);
  assert(seg.termination_cause() == TerminationCause::IncompleteUnknown);
  for (int s = 0; s < 5; ++s) {
    seg.step(cfg.time.bio_dt);
    assert(seg.termination_cause() == TerminationCause::IncompleteUnknown);
    assert(seg.ledger_closed());
  }
  assert(seg.ledger().external_arrivals > 0);
  // Counterpart control: with inoculation disabled nothing arrives and the
  // ledger trivially closes (legacy behavior bit-identical).
  auto ctrl = cfg;
  ctrl.layer2.live_immigration_rate_per_s = 0.0;
  MucusSegment seg0;
  seg0.init(ctrl);
  for (int s = 0; s < 5; ++s) {
    seg0.step(ctrl.time.bio_dt);
    assert(seg0.ledger_closed());
  }
  assert(seg0.ledger().external_arrivals == 0);
  std::cout << "live immigration ledger closure test passed\n";
  return 0;
}
