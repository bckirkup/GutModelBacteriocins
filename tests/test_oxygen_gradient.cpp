/* -----------------------------------------------------------------------
   GutIBM – Oxygen gradient tests (Spec 1)
   ----------------------------------------------------------------------- */

#include "chemical_field.h"
#include "domain.h"
#include "input_parser.h"
#include "oxygen_presets.h"
#include <cassert>
#include <cmath>
#include <iostream>

using namespace gutibm;

void test_oxygen_species_registered() {
  SimulationConfig cfg = InputParser::default_config();
  cfg.chem_env.oxygen.enabled = true;
  InputParser::finalize_config(cfg);

  bool found = false;
  for (const auto& spec : cfg.chemicals) {
    if (spec.name == "oxygen") {
      found = true;
      assert(spec.z_gradient_enabled);
      assert(std::abs(spec.boundary_conc - cfg.chem_env.oxygen.epithelial_conc) < 1e-15);
    }
  }
  assert(found);
  std::cout << "  test_oxygen_species_registered: PASSED\n";
}

void test_oxygen_z_gradient_init() {
  DomainConfig dcfg;
  dcfg.lo = {0, 0, 0};
  dcfg.hi = {20e-6, 20e-6, 100e-6};
  dcfg.grid_dx = 5e-6;

  Domain domain;
  domain.init(dcfg);

  const Real lambda = 25.0e-6;
  const Real c0 = 55.0e-6;

  ChemicalSpec oxygen;
  oxygen.name = "oxygen";
  oxygen.diff_coeff = 2.1e-9;
  oxygen.retardation = 1.0;
  oxygen.initial_conc = c0;
  oxygen.boundary_conc = c0;
  oxygen.z_gradient_enabled = true;
  oxygen.z_gradient_lambda = lambda;

  ChemicalField chem;
  chem.init(domain, {oxygen});

  for (Int iz = 0; iz < domain.nz(); ++iz) {
    Real z_rel = (iz + 0.5) * domain.dx_z();
    Real expected = c0 * std::exp(-z_rel / lambda);
    Int cell = domain.cell_index(0, 0, iz);
    Real actual = chem.conc(0, cell);
    assert(std::abs(actual - expected) / expected < 1e-12);
  }

  std::cout << "  test_oxygen_z_gradient_init: PASSED\n";
}

void test_oxygen_boundary_initialization() {
  constexpr Real reservoir = 5.0e-2;
  DomainConfig dcfg;
  dcfg.lo = {0, 0, 0};
  dcfg.hi = {5e-6, 5e-6, 20e-6};
  dcfg.grid_dx = 5e-6;
  Domain domain;
  domain.init(dcfg);

  SimulationConfig robin_cfg = InputParser::default_config();
  robin_cfg.chem_env.oxygen.enabled = true;
  robin_cfg.chem_env.oxygen.epithelial_conc = reservoir;
  robin_cfg.oxygen_epithelial_boundary = "robin";
  robin_cfg.oxygen_epithelial_transfer_coeff = 1.2e-6;
  robin_cfg.oxygen_z_gradient_enabled = false;
  InputParser::finalize_config(robin_cfg);

  ChemicalField robin_field;
  robin_field.init(domain, robin_cfg.chemicals);
  const Int robin_oxygen = robin_field.find("oxygen");
  assert(robin_oxygen >= 0);
  for (Int cell = 0; cell < robin_field.ncells(); ++cell) {
    assert(robin_field.conc(robin_oxygen, cell) == 0.0);
    assert(robin_field.conc(robin_oxygen, cell) != reservoir);
  }

  SimulationConfig dirichlet_cfg = InputParser::default_config();
  dirichlet_cfg.chem_env.oxygen.enabled = true;
  dirichlet_cfg.chem_env.oxygen.epithelial_conc = reservoir;
  InputParser::finalize_config(dirichlet_cfg);

  ChemicalField dirichlet_field;
  dirichlet_field.init(domain, dirichlet_cfg.chemicals);
  const Int dirichlet_oxygen = dirichlet_field.find("oxygen");
  assert(dirichlet_oxygen >= 0);
  const Real expected = reservoir
      * std::exp(-0.5 * domain.dx_z() / 25.0e-6);
  assert(std::abs(dirichlet_field.conc(
      dirichlet_oxygen, domain.cell_index(0, 0, 0)) - expected)
         / expected < 1.0e-12);

  std::cout << "  test_oxygen_boundary_initialization: PASSED\n";
}

void test_oxygen_config_sensitivity() {
  SimulationConfig cfg_off = InputParser::default_config();
  cfg_off.chem_env.oxygen.enabled = false;
  InputParser::finalize_config(cfg_off);

  SimulationConfig cfg_on = InputParser::default_config();
  cfg_on.chem_env.oxygen.enabled = true;
  InputParser::finalize_config(cfg_on);

  Int count_off = 0;
  Int count_on = 0;
  for (const auto& s : cfg_off.chemicals) if (s.name == "oxygen") count_off++;
  for (const auto& s : cfg_on.chemicals) if (s.name == "oxygen") count_on++;
  assert(count_off == 0);
  assert(count_on == 1);

  std::cout << "  test_oxygen_config_sensitivity: PASSED\n";
}


namespace {

Real robin_profile(Real depth, Real z, Real diffusivity, Real sink_rate,
                   Real transfer_coeff, Real tissue_conc) {
  const Real attenuation = std::sqrt(diffusivity / sink_rate);
  const Real x = depth / attenuation;
  const Real scale = transfer_coeff
      / (transfer_coeff * std::cosh(x)
         + (diffusivity / attenuation) * std::sinh(x));
  return tissue_conc * scale * std::cosh((depth - z) / attenuation);
}

Real robin_patch_mean(Real depth, Real diffusivity, Real sink_rate,
                      Real transfer_coeff, Real tissue_conc) {
  const Real attenuation = std::sqrt(diffusivity / sink_rate);
  const Real x = depth / attenuation;
  const Real scale = transfer_coeff
      / (transfer_coeff * std::cosh(x)
         + (diffusivity / attenuation) * std::sinh(x));
  return tissue_conc * scale * std::sinh(x) * attenuation / depth;
}

}  // namespace

void test_tissue_robin_healthy_radial_attenuation_regression() {
  constexpr Real mmHg_per_mol_m3 = 1.0 / 1.3095e-3;
  SimulationConfig cfg = InputParser::default_config();
  assert(InputParser::apply_flat_key(cfg, "oxygen.preset",
                                     "tissue_robin_healthy"));
  InputParser::finalize_config(cfg);

  const auto& oxygen = cfg.chem_env.oxygen;
  assert(oxygen.enabled);
  assert(cfg.oxygen_epithelial_boundary == "robin");
  assert(std::abs(oxygen.epithelial_conc - oxygen_presets::tissue_conc) < 1e-15);
  assert(std::abs(cfg.oxygen_epithelial_transfer_coeff
                  - oxygen_presets::healthy_transfer_coeff) < 1e-15);
  assert(std::abs(oxygen.vbf_sink - oxygen_presets::healthy_vbf_sink) < 1e-15);

  const Real attenuation_um = std::sqrt(oxygen.D_free / oxygen.vbf_sink) * 1.0e6;
  const Real depth = 500.0e-6;
  const Real p200 = robin_profile(depth, 200.0e-6, oxygen.D_free,
                                  oxygen.vbf_sink,
                                  cfg.oxygen_epithelial_transfer_coeff,
                                  oxygen.epithelial_conc) * mmHg_per_mol_m3;
  const Real p500 = robin_profile(depth, 500.0e-6, oxygen.D_free,
                                  oxygen.vbf_sink,
                                  cfg.oxygen_epithelial_transfer_coeff,
                                  oxygen.epithelial_conc) * mmHg_per_mol_m3;
  const Real patch_mean = robin_patch_mean(100.0e-6, oxygen.D_free,
                                           oxygen.vbf_sink,
                                           cfg.oxygen_epithelial_transfer_coeff,
                                           oxygen.epithelial_conc) * mmHg_per_mol_m3;
  assert(p200 < 1.0);
  assert(p500 < 1.0);
  assert(patch_mean > 1.0);
  assert(patch_mean < 15.0);
  std::cout << "  tissue_robin_healthy attenuation_um=" << attenuation_um
            << " p200_mmHg=" << p200
            << " p500_mmHg=" << p500
            << " patch_mean_mmHg=" << patch_mean << "\n";
  std::cout << "  test_tissue_robin_healthy_radial_attenuation_regression: PASSED\n";
}

void test_oxygen_delivery_non_gradient_clip_accounting() {
  DomainConfig dcfg;
  dcfg.lo = {0, 0, 0};
  dcfg.hi = {20e-6, 20e-6, 20e-6};
  dcfg.grid_dx = 5e-6;
  Domain domain;
  domain.init(dcfg);

  ChemicalSpec oxygen;
  oxygen.name = "oxygen";
  oxygen.diff_coeff = 2.1e-9;
  oxygen.initial_conc = 1.0e-3;
  oxygen.boundary_conc = 1.0e-3;
  oxygen.diffusion_enabled = true;
  oxygen.delivery_enabled = true;

  ChemicalField chem;
  chem.init(domain, {oxygen});
  const Int cell = domain.cell_index(1, 1, 1);
  chem.add_sink_rate_global(0, cell, 0.2);
  chem.apply_diffusion(domain, 60.0);

  assert(chem.sink_realized_global(0, cell) > 0.0);
  const auto& flux = chem.flux_accounting();
  assert(flux.reaction_clip_interval[0] == 0.0);
  std::cout << "  test_oxygen_delivery_non_gradient_clip_accounting: PASSED\n";
}

void test_oxygen_delivery_gradient_accounting() {
  DomainConfig dcfg;
  dcfg.lo = {0, 0, 0};
  dcfg.hi = {20e-6, 20e-6, 100e-6};
  dcfg.grid_dx = 5e-6;
  Domain domain;
  domain.init(dcfg);

  ChemicalSpec oxygen;
  oxygen.name = "oxygen";
  oxygen.diff_coeff = 2.1e-9;
  oxygen.initial_conc = 55.0e-6;
  oxygen.boundary_conc = 55.0e-6;
  oxygen.z_gradient_enabled = true;
  oxygen.z_gradient_lambda = 25.0e-6;
  oxygen.diffusion_enabled = true;
  oxygen.delivery_enabled = true;

  ChemicalField chem;
  chem.init(domain, {oxygen});
  const Int cell = domain.cell_index(1, 1, 1);
  chem.add_sink_rate_global(0, cell, 0.2);
  chem.apply_diffusion(domain, 60.0);

  assert(chem.sink_realized_global(0, cell) > 0.0);
  assert(chem.flux_accounting().reaction_clip_interval[0] == 0.0);
  std::cout << "  test_oxygen_delivery_gradient_accounting: PASSED\n";
}

int main() {
  std::cout << "=== Oxygen Gradient Tests ===\n";
  test_oxygen_species_registered();
  test_oxygen_z_gradient_init();
  test_oxygen_boundary_initialization();
  test_tissue_robin_healthy_radial_attenuation_regression();
  test_oxygen_config_sensitivity();
  test_oxygen_delivery_non_gradient_clip_accounting();
  test_oxygen_delivery_gradient_accounting();
  std::cout << "All oxygen gradient tests passed.\n";
  return 0;
}
