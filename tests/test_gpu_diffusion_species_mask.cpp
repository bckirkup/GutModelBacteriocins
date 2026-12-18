#include "chemical_field.h"
#include "chemical_field_gpu.h"
#include "diffusion_gpu.h"
#include "domain.h"

#include <cassert>
#include <iostream>
#include <vector>

using namespace gutibm;

namespace {

Domain make_domain(Int nx, Int ny, Int nz, Int grid_halo_width = 1) {
  DomainConfig cfg;
  cfg.lo = {0.0, 0.0, 0.0};
  cfg.hi = {nx * 5.0e-6, ny * 5.0e-6, nz * 5.0e-6};
  cfg.grid_dx = 5.0e-6;
  cfg.hash_cell_size = 10.0e-6;
  cfg.grid_halo_width = grid_halo_width;
  Domain domain;
  domain.init(cfg);
  return domain;
}

Domain make_domain(Int nz) {
  return make_domain(1, 1, nz);
}

ChemicalSpec diffusing_species(const char* name,
                               EpithelialBoundaryMode mode) {
  ChemicalSpec spec;
  spec.name = name;
  spec.diff_coeff = 1.0e-9;
  spec.retardation = 1.0;
  spec.diffusion_enabled = true;
  spec.epithelial_boundary_mode = mode;
  return spec;
}

ChemicalSpec delivery_species(const char* name,
                               EpithelialBoundaryMode mode) {
  ChemicalSpec spec = diffusing_species(name, mode);
  spec.delivery_enabled = true;
  spec.epithelial_transfer_coeff =
      mode == EpithelialBoundaryMode::Robin ? 1.0e-5 : 0.0;
  return spec;
}

ChemicalSpec delivery_species(EpithelialBoundaryMode mode) {
  return delivery_species("delivery", mode);
}

}  // namespace

int main() {
  const Domain tall_domain = make_domain(1025);
  assert(tall_domain.nz() == 1025);
  assert(diffusion_line_lengths_within(
      tall_domain, EpithelialBoundaryMode::Dirichlet, 1024));
  assert(!diffusion_line_lengths_within(
      tall_domain, EpithelialBoundaryMode::Robin, 1024));

  ChemicalField mixed;
  mixed.init(tall_domain, {
      diffusing_species("dirichlet", EpithelialBoundaryMode::Dirichlet),
      diffusing_species("robin", EpithelialBoundaryMode::Robin),
  });
  assert(!diffusion_all_species_within(tall_domain, mixed, 1024));

  const Domain supported_domain = make_domain(1024);
  assert(supported_domain.nz() == 1024);
  ChemicalField supported;
  supported.init(supported_domain, {
      diffusing_species("dirichlet", EpithelialBoundaryMode::Dirichlet),
      diffusing_species("robin", EpithelialBoundaryMode::Robin),
  });
  assert(diffusion_all_species_within(supported_domain, supported, 1024));

  const Domain route_domain = make_domain(4, 5, 6);
  ChemicalField route_field;
  route_field.init(
      route_domain, {delivery_species(EpithelialBoundaryMode::Robin)});
  assert(delivery_route_b_eligible(route_domain, route_field));
  assert(!delivery_route_b_eligible(route_domain, route_field, 4));

  const Domain exact_cap = make_domain(1, 1, 512);
  ChemicalField exact_cap_field;
  exact_cap_field.init(
      exact_cap, {delivery_species(EpithelialBoundaryMode::Robin)});
  assert(delivery_route_b_eligible(exact_cap, exact_cap_field));

  const Domain over_cap = make_domain(1, 1, 513);
  ChemicalField over_cap_field;
  over_cap_field.init(
      over_cap, {delivery_species(EpithelialBoundaryMode::Robin)});
  assert(!delivery_route_b_eligible(over_cap, over_cap_field));

  ChemicalField slab_field;
  const Domain slab_domain = make_domain(4, 5, 6, 2);
  slab_field.init(
      slab_domain, {delivery_species(EpithelialBoundaryMode::Robin)},
      "slab");
  assert(!delivery_route_b_eligible(slab_domain, slab_field));

  ChemicalSpec disabled_robin =
      diffusing_species("disabled_robin", EpithelialBoundaryMode::Robin);
  disabled_robin.diffusion_enabled = false;
  ChemicalField mixed_disabled;
  mixed_disabled.init(tall_domain, {
      diffusing_species("dirichlet", EpithelialBoundaryMode::Dirichlet),
      disabled_robin,
  });
  assert(diffusion_all_species_within(tall_domain, mixed_disabled, 1024));

  const Domain mixed_delivery_domain = make_domain(1, 1, 513);
  assert(diffusion_line_lengths_within(
      mixed_delivery_domain, EpithelialBoundaryMode::Dirichlet, 512));
  assert(!diffusion_line_lengths_within(
      mixed_delivery_domain, EpithelialBoundaryMode::Robin, 512));
  const std::vector mixed_delivery_specs{
      delivery_species("eligible_delivery", EpithelialBoundaryMode::Dirichlet),
      delivery_species("ineligible_delivery", EpithelialBoundaryMode::Robin),
      diffusing_species("ordinary", EpithelialBoundaryMode::Robin)};
  ChemicalField expected_host;
  expected_host.init(mixed_delivery_domain, mixed_delivery_specs);
  ChemicalField fallback_field;
  fallback_field.init(mixed_delivery_domain, mixed_delivery_specs);
  const Int seed_cell = mixed_delivery_domain.cell_index(0, 0, 256);
  for (Int s = 0; s < fallback_field.num_species(); ++s) {
    const Real seed = 0.25 * static_cast<Real>(s + 1);
    expected_host.conc(s, seed_cell) = seed;
    fallback_field.conc(s, seed_cell) = seed;
  }
  expected_host.apply_diffusion(mixed_delivery_domain, 1.0);
  const auto before_fallback = fallback_field.conc_data();
  ChemicalFieldGpu gpu;
  gpu.init(fallback_field);
  assert(!delivery_route_b_eligible(
      mixed_delivery_domain, fallback_field));
  assert(!fallback_field.apply_diffusion_gpu(
      gpu, mixed_delivery_domain, 1.0));
  assert(fallback_field.conc_data() == before_fallback);
  fallback_field.apply_diffusion(mixed_delivery_domain, 1.0);
  assert(fallback_field.conc_data() == expected_host.conc_data());

  ChemicalSpec luminal_carbon =
      diffusing_species("luminal_carbon", EpithelialBoundaryMode::Dirichlet);
  luminal_carbon.luminal_robin_enabled = true;
  luminal_carbon.luminal_boundary_conc = 1.0;
  luminal_carbon.luminal_transfer_coeff = 1.0e-5;
  ChemicalSpec gpu_eligible =
      diffusing_species("gpu_eligible", EpithelialBoundaryMode::Dirichlet);
  const std::vector luminal_mix{luminal_carbon, gpu_eligible};
  ChemicalField luminal_expected;
  luminal_expected.init(route_domain, luminal_mix);
  ChemicalField luminal_fallback;
  luminal_fallback.init(route_domain, luminal_mix);
  const Int perturb_cell = route_domain.cell_index(2, 2, 3);
  luminal_expected.conc(1, perturb_cell) = 1.0;
  luminal_fallback.conc(1, perturb_cell) = 1.0;
  const Int luminal_top = route_domain.cell_index(2, 2, 5);
  const Real luminal_top_before =
      luminal_expected.conc(0, luminal_top);
  const auto luminal_before = luminal_fallback.conc_data();
  ChemicalFieldGpu facade_gpu;
  facade_gpu.init(luminal_fallback);
  assert(!facade_gpu.apply_diffusion(route_domain, luminal_fallback, 1.0));
  assert(luminal_fallback.conc_data() == luminal_before);
  luminal_expected.apply_diffusion(route_domain, 1.0);
  luminal_fallback.apply_diffusion(route_domain, 1.0);
  luminal_expected.flux_accounting().commit_boundary_and_reaction_step();
  assert(luminal_fallback.conc_data() == luminal_expected.conc_data());
  assert(luminal_expected.conc(0, luminal_top) != luminal_top_before);
  assert(luminal_expected.flux_accounting().boundary_last_step[0] != 0.0);

  std::cout << "GPU diffusion species-mask predicates passed.\n";
  return 0;
}
