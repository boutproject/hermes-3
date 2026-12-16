#include "../include/adhoc_potential.hxx"

#include "../include/component.hxx"
#include "../include/guarded_options.hxx"
#include "../include/permissions.hxx"

#include <bout/bout_types.hxx>
#include <bout/constants.hxx>
#include <bout/field3d.hxx>
#include <bout/invert_laplace.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>

#include <string>

using bout::globals::mesh;

AdhocPotential::AdhocPotential(std::string name, Options& alloptions,
                               Solver* UNUSED(solver))
    : NamedComponent(name, {readWrite("fields:phi")}) {

  Options& units = alloptions["units"];
  const BoutReal Tnorm = units["eV"];
  auto& options = alloptions[name];

  lambda_sheath = options["lambda_sheath"]
                      .doc("Sheath potential prefactor: phi = lambda_sheath * Te")
                      .withDefault<BoutReal>(3.0);

  use_sheath_potential = options["use_sheath_potential"]
                             .doc("Use phi = lambda_sheath * Te ?")
                             .withDefault<bool>(true);

  phi = 0.0;

  if (options.isSet("phi")) {

    Field3D load_phi = options["phi"]
                           .doc("Electrostatic potential from the input file!")
                           .withDefault<Field3D>(0.0)
                       / Tnorm;
    phi = 1.0 * load_phi;
    mesh->communicate(phi);
    phi.applyParallelBoundary("parallel_neumann_o1");

    input_phi = true;

  } else {
    input_phi = false;
    setPermissions(readOnly("species:e:temperature"));
  }

  if (use_sheath_potential && input_phi) {
    throw BoutException(
        "Adhoc potential uses both the sheath potential and has phi in the input file");
  }
}

void AdhocPotential::transform_impl(GuardedOptions& state) {

  auto fields = state["fields"];

  if (input_phi) {

    set(fields["phi"], phi);

  } else {

    GuardedOptions species = state["species"]["e"];

    if (!species.isSet("temperature")) {
      throw BoutException("No electron temperature for adhoc potential");
    }

    Field3DParallel T = GET_NOBOUNDARY(Field3D, species["temperature"]);

    phi = lambda_sheath * T;
    mesh->communicate(phi);
    phi.applyParallelBoundary("parallel_neumann_o1");

    set(fields["phi"], phi);
  }
}

void AdhocPotential::outputVars(Options& state) {
  // Normalisations
  auto Tnorm = get<BoutReal>(state["Tnorm"]);

  set_with_attrs(state["phi"], phi,
                 {{"time_dimension", "t"},
                  {"units", "eV"},
                  {"conversion", Tnorm},
                  {"standard_name", "phi"},
                  {"long_name", "Electrostatic potential"},
                  {"source", "adhoc_potential"}});
}
