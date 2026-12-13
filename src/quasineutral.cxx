
#include <bout/mesh.hxx>

#include "../include/quasineutral.hxx"

#include <numeric> // for accumulate
#include <string>
using bout::globals::mesh;
Quasineutral::Quasineutral(std::string name, Options& alloptions, Solver* UNUSED(solver))
    : NamedComponent(name,
                     {readWrite("species:{name}:{outputs}"),
                      // FIXME: These are only read if BOTH are set
                      readIfSet("species:{all_species}:charge"),
                      readIfSet("species:{all_species}:density", Regions::Interior)}),
      name(name) {
  Options& options = alloptions[name];

  // Need to have a charge and mass
  charge = options["charge"].doc("Particle charge. electrons = -1");
  AA = options["AA"].doc("Particle atomic mass. Proton = 1");

  ASSERT0(charge != 0.0);
  substitutePermissions("name", {name});
  substitutePermissions("outputs", {"AA", "charge", "density"});
}

void Quasineutral::transform_impl(GuardedOptions& state) {
  // Iterate through all subsections
  GuardedOptions allspecies = state["species"];
  std::map<std::string, GuardedOptions> children = allspecies.getChildren();
  Field3DParallel rho{0.0};

  for (auto& kv : children) {

    GuardedOptions donorspecies = allspecies[kv.first]; // Note: Need non-const
    if (!(donorspecies.isSet("charge") and donorspecies.isSet("density"))) {
      continue; // Skip, go to next species
    }

    auto q = get<BoutReal>(donorspecies["charge"]);

    Field3D N = GET_NOBOUNDARY(Field3D, donorspecies["density"]);

    rho = rho + N * q;
  }
  // Apparently needed downstream
  // Otherwise assertion failed.
  // Yet the evolved density does not havea a regionID either.
  rho.setRegion("RGN_ALL");
  // Set quantites for this species
  GuardedOptions species = allspecies[name];

  // Calculate density required. Floor so that density is >= 0
  density = floor(rho / (-charge), 0.0);
  set(species["density"], density);

  set(species["charge"], charge);

  set(species["AA"], AA);
}

void Quasineutral::finally(const Options& state) {
  // Density may have had boundary conditions applied
  density = get<Field3D>(state["species"][name]["density"]);
}

void Quasineutral::outputVars(Options& state) {
  auto Nnorm = get<BoutReal>(state["Nnorm"]);

  // Save the density
  set_with_attrs(state[std::string("N") + name], density,
                 {{"time_dimension", "t"},
                  {"units", "m^-3"},
                  {"conversion", Nnorm},
                  {"long_name", name + " number density"},
                  {"standard_name", "density"},
                  {"species", name},
                  {"source", "quasineutral"}});
}
