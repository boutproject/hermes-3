// Braginskii electron viscosity

#include <cmath>
#include <string>

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/difops.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/solver.hxx>

#include "../include/braginskii_electron_viscosity.hxx"
#include "../include/component.hxx"

using bout::globals::mesh;

BraginskiiElectronViscosity::BraginskiiElectronViscosity(const std::string& name,
                                                         Options& alloptions, Solver*)
    : NamedComponent(name,
                     {readIfSet("species:e:pressure"), readIfSet("species:e:velocity"),
                      readOnly("species:e:collision_frequency"),
                      readWrite("species:e:momentum_source")}) {
  auto& options = alloptions[name];

  eta_limit_alpha = options["eta_limit_alpha"]
                        .doc("Viscosity flux limiter coefficient. <0 = turned off")
                        .withDefault(-1.0);

  diagnose = options["diagnose"].doc("Output diagnostics?").withDefault<bool>(false);

  bndry_viscosity_flux = options["bndry_viscosity_flux"]
                             .doc("Allow viscosity to act at the sheath??")
                             .withDefault<bool>(true);

  // Read from the electrons
  use_log_interpolation =
      alloptions["e"]["use_log_interpolation"]
          .doc("Use interpolation (Fci-only) in log space to preserve positivity?")
          .withDefault<bool>(false);

  precondition = options["precondition"]
                     .doc("Apply parallel viscosity preconditioner")
                     .withDefault<bool>(false);
  if (precondition) {
    setPermissions(readWrite("species:e:eta_par"));
  }
}

void BraginskiiElectronViscosity::transform_impl(GuardedOptions& state) {
  GuardedOptions species = state["species"]["e"];

  if (!isSetFinal(species["pressure"], "electron_viscosity")) {
    throw BoutException("No electron pressure => Can't calculate electron viscosity");
  }

  if (!isSetFinal(species["velocity"], "electron_viscosity")) {
    throw BoutException("No electron velocity => Can't calculate electron viscosity");
  }

  const Field3D tau = 1. / get<Field3D>(species["collision_frequency"]);
  const Field3D P = get<Field3D>(species["pressure"]);
  const Field3D V = get<Field3D>(species["velocity"]);

  Coordinates* coord = P.getCoordinates();

  const bout::FieldMetricParallel Bxy = coord->Bxy();

  // If not allocated calculate, otherwise skip as already done
  if (!sqrtB.isAllocated()) {
    sqrtB = sqrt(Bxy);
  }

  // Parallel electron viscosity
  Field3D eta = (4. / 3) * 0.73 * P * tau;

  if (eta_limit_alpha > 0.) {
    // SOLPS-style flux limiter
    // Values of alpha ~ 0.5 typically

    const Field3D q_cl = eta * Grad_par(V);   // Collisional value
    const Field3D q_fl = eta_limit_alpha * P; // Flux limit

    eta = eta / (1. + abs(q_cl / q_fl));
  }

  eta.applyBoundary("neumann");
  if (mesh->isFci() && use_log_interpolation) {

    // Dont communicate with slices, so not interpolated yet
    mesh->communicate_no_slices(eta);

    constexpr BoutReal eta_min = 1e-10; // Floored because log(0) is undefined
    Field3D log_eta = log(softFloor(eta, eta_min));

    log_eta.calcParallelSlices(); // Interpolate log_eta

    log_eta.applyParallelBoundary(
        "parallel_neumann_o2"); // linear in log = exponential in eta

    eta.splitParallelSlices();
    eta.yup() = exp(log_eta.yup());
    eta.ydown() = exp(log_eta.ydown());

  } else if (mesh->isFci() || eta_limit_alpha > 0.0) {
    mesh->communicate(eta);
    eta.applyParallelBoundary("parallel_neumann_o2");
  }

  // Log interpolation is safe against positivity
  // Standard interpolation can create negative eta
  if (mesh->isFci() && !use_log_interpolation) {
    eta.yup() = floor(eta.yup(), 0.0);
    eta.ydown() = floor(eta.ydown(), 0.0);
  }

  // Save term for output diagnostic
  if (eta.isFci()) {
    Field3D dummy;
    viscosity =
        sqrtB * Div_par_K_Grad_par_mod(eta / Bxy, sqrtB * V, dummy, bndry_viscosity_flux);

  } else {
    viscosity = sqrtB * FV::Div_par_K_Grad_par(eta / Bxy, sqrtB * V);
  }

  add(species["momentum_source"], viscosity);
  if (precondition) {
    // Coefficient for EvolveMomentum::precon (same field-line form as the ions)
    set(species["eta_par"], eta);
  }
}

void BraginskiiElectronViscosity::outputVars(Options& state) {
  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto Cs0 = get<BoutReal>(state["Cs0"]);

  if (diagnose) {
    set_with_attrs(state["SNVe_viscosity"], viscosity,
                   {{"time_dimension", "t"},
                    {"units", "kg m^-2 s^-2"},
                    {"conversion", SI::Mp * Nnorm * Cs0 * Omega_ci},
                    {"standard_name", "momentum source"},
                    {"long_name", "electron parallel viscosity"},
                    {"species", "e"},
                    {"source", "electron_viscosity"}});
  }
}
