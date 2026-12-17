// Ion viscosity model

#include <cmath>
#include <string>

#include <bout/assert.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/difops.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/mesh.hxx>
#include <bout/msg_stack.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/output_bout_types.hxx> // NOLINT
#include <bout/region.hxx>
#include <bout/sys/range.hxx>
#include <bout/utils.hxx>
#include <bout/vecops.hxx>
#include <bout/vectormetric.hxx>

#include "../include/braginskii_ion_viscosity.hxx"
#include "../include/component.hxx"
#include "../include/div_ops.hxx"
#include "../include/hermes_utils.hxx"

using bout::globals::mesh;

BraginskiiIonViscosity::BraginskiiIonViscosity(const std::string& name,
                                               Options& alloptions, Solver*)
    : NamedComponent(
          name,
          {
              readIfSet("species:{non_electrons}:pressure"),
              readIfSet("species:{non_electrons}:temperature"),
              readIfSet("species:{non_electrons}:density"),
              readIfSet("species:{non_electrons}:velocity"),
              readIfSet("species:{non_electrons}:charge"),
              readIfSet("species:{non_electrons}:collision_frequencies:{coll_type}"),
              readWrite("species:{non_electrons}:momentum_source"),
              readWrite("species:{non_electrons}:energy_source"),
              readWrite("fields:DivJextra"),
          }) {

  for (const auto& kv : alloptions.getChildren()) {
    auto& options = alloptions[kv.first];

    if (options.isValue() || !options.isSet("type")
        || (options["type"].as<std::string>().find("evolve_momentum")
            == std::string::npos)) {
      continue;
    }

    const std::string& species_name = kv.first;
    all_use_log_interpolation[species_name] =
        options["use_log_interpolation"]
            .doc("Use interpolation (Fci-only) in log space to preserve positivity?")
            .withDefault<bool>(false);
  }

  auto& options = alloptions[name];

  auto coord = mesh->getCoordinates();

  eta_limit_alpha = options["eta_limit_alpha"]
                        .doc("Viscosity flux limiter coefficient. <0 = turned off")
                        .withDefault(-1.0);

  diagnose =
      options["diagnose"].doc("Output additional diagnostics?").withDefault<bool>(false);

  parallel = options["parallel"]
                 .doc("Include parallel viscosity (requires parallel velocity)")
                 .withDefault<bool>(true);

  perpendicular = options["perpendicular"]
                      .doc("Include perpendicular flow? (Requires phi)")
                      .withDefault<bool>(false);

  viscosity_collisions_mode =
      options["viscosity_collisions_mode"]
          .doc("Can be multispecies: all collisions, or braginskii: self collisions")
          .withDefault<std::string>("multispecies");

  bounce_frequency = options["bounce_frequency"]
                         .doc("Include neoclassical modification of the collision time?")
                         .withDefault<bool>(false);

  bounce_frequency_q95 = options["bounce_frequency_q95"]
                             .doc("Include input for q95 when using bounce frequency "
                                  "modification to viscosity")
                             .withDefault(4.0);

  bndry_viscosity_flux = options["bndry_viscosity_flux"]
                             .doc("Allow viscosity to act at the sheath??")
                             .withDefault<bool>(true);

  precondition = options["precondition"]
                     .doc("Apply parallel viscosity preconditioner")
                     .withDefault<bool>(false);

  bounce_frequency_epsilon =
      options["bounce_frequency_epsilon"]
          .doc("Include input for inverse aspect ratio epsilon when using bounce "
               "frequency modification to viscosity")
          .withDefault(0.3);

  bounce_frequency_R = options["bounce_frequency_R"]
                           .doc("Include input for major radius R when using bounce "
                                "frequency modification to viscosity")
                           .withDefault(2.0);

  viscous_heating = options["viscous_heating"]
                        .doc("Include viscous heating? Can be turned off to make start "
                             "of simulations (possibly) less violent.")
                        .withDefault<bool>(true);

  density_floor = options["density_floor"].doc("Minimum density floor").withDefault(1e-7);

  if (perpendicular) {
    // Read curvature vector
    try {
      Curlb_B.covariant = false; // Contravariant
      mesh->get(Curlb_B, "bxcv");
    } catch (BoutException& e) {
      // May be 2D, reading as 3D
      VectorMetric curv2d;
      curv2d.covariant = false;
      mesh->get(curv2d, "bxcv");
      Curlb_B = curv2d;
    }

    if (Options::root()["mesh"]["paralleltransform"]["type"].as<std::string>()
        == "shifted") {
      Field2D I;
      mesh->get(I, "sinty");
      Curlb_B.z += I * Curlb_B.x;
    }

    // Normalisations
    const Options& units = alloptions["units"];
    const BoutReal Bnorm = units["Tesla"];
    const BoutReal Lnorm = units["meters"];

    Curlb_B.x /= Bnorm;
    Curlb_B.y *= SQ(Lnorm);
    Curlb_B.z *= SQ(Lnorm);

    Curlb_B *= 2. / coord->Bxy();
  }
  if (bounce_frequency) {
    const Options& units = alloptions["units"];
    const BoutReal Lnorm = units["meters"];
    bounce_frequency_R /= Lnorm;
  }

  std::vector<std::string> coll_types;
  if (viscosity_collisions_mode == "braginskii") {
    coll_types.push_back("{non_electrons}_{non_electrons}_coll");
  } else if (viscosity_collisions_mode == "multispecies") {
    coll_types.push_back("{non_electrons}_{all_species}_coll");
    coll_types.push_back("{non_electrons}_{all_species}_cx");
  }
  if (perpendicular) {
    setPermissions(readOnly("fields:phi"));
  }
  if (precondition) {
    setPermissions(readWrite("species:{non_electrons}:eta_par"));
  }
  substitutePermissions("coll_type", coll_types);

  Bxy = coord->Bxy();
  sqrtB = sqrt(Bxy);
  Grad_par_logB = Grad_par(log(Bxy));
}

void BraginskiiIonViscosity::transform_impl(GuardedOptions& state) {

  GuardedOptions allspecies = state["species"];

  // Loop through all species
  for (auto& kv : allspecies.getChildren()) {
    if (kv.first == "e") {
      continue; // Skip electrons -> only ions
    }
    const auto& species_name = kv.first;
    GuardedOptions species = allspecies[species_name];

    if (!(isSetFinal(species["pressure"], "ion_viscosity")
          and isSetFinal(species["charge"], "ion_viscosity"))) {
      // Species doesn't have a pressure and charge => Skip
      continue;
    }

    if (std::fabs(get<BoutReal>(species["charge"])) < 1e-3) {
      // No charge
      continue;
    }

    // Initialise collision_names for each species if not already done
    if (collision_names.find(species_name) == collision_names.end()) {
      collision_names[species_name] = {}; // Initialise with empty vector
    }

    if (collision_names[species_name].empty()) { // Calculate only once - at the beginning

      if (viscosity_collisions_mode == "braginskii") {
        for (const auto& collision : species["collision_frequencies"].getChildren()) {

          const std::string collision_name = collision.first;

          if ( // Self-collisions
              (collisionSpeciesMatch(collision_name, species_name, species_name, "coll",
                                     "exact"))) {
            collision_names[species_name].push_back(collision_name);
          }
        }
        // Multispecies mode: all collisions and CX are included
      } else if (viscosity_collisions_mode == "multispecies") {
        for (const auto& collision : species["collision_frequencies"].getChildren()) {

          const std::string collision_name = collision.first;

          if ( // Charge exchange
              (collisionSpeciesMatch(collision_name, species_name, "", "cx", "partial"))
              or
              // Any collision (en, in, ee, ii, nn)
              (collisionSpeciesMatch(collision_name, species_name, "", "coll",
                                     "partial"))) {

            collision_names[species_name].push_back(collision_name);
          }
        }
      } else {
        throw BoutException("\tviscosity_collisions_mode for {:s} must be either "
                            "multispecies or braginskii",
                            species_name);
      }

      if (collision_names[species_name].empty()) {
        throw BoutException("\tNo collisions found for {:s} in ion_viscosity for "
                            "selected collisions mode",
                            species_name);
      }

      // Write chosen collisions to log file
      output_info.write("\t{:s} viscosity collisionality mode: '{:s}' using ",
                        species_name, viscosity_collisions_mode);
      for (const auto& collision : collision_names[species_name]) {
        output_info.write("{:s} ", collision);
      }

      output_info.write("\n");
    }

    // Collect the collisionalities based on list of names
    nu = 0;
    for (const auto& collision_name : collision_names[species_name]) {
      nu += GET_VALUE(Field3D, species["collision_frequencies"][collision_name]);
    }

    const Field3D tau = 1. / nu;
    const Field3D P = get<Field3D>(species["pressure"]);
    const Field3D T = get<Field3D>(species["temperature"]);
    const Field3D N = get<Field3D>(species["density"]);

    // Parallel ion viscosity (4/3 * 0.96 coefficient)
    Field3D eta = 1.28 * P * tau;

    const auto tau_av = DC(tau);

    Field2D bounce_factor =
        1.0; // if bounce_frequency = false, this factor does nothing to anything
    Field2D nu_star = 1.0;

    if (bounce_frequency) {
      // Need to collect the DC density and temperature, ion collision time and thermal
      // velocity to calculate the bounce frequency, with the equation taken as in
      // Rozhansky 2009.

      // calculating ion thermal velocity
      const BoutReal mass = get<BoutReal>(species["AA"]);
      const Field2D T_av = DC(T);

      const Field2D v_thermal = sqrt(2.0 * T_av / mass);

      nu_star = (bounce_frequency_R * bounce_frequency_q95)
                / (tau_av * pow(bounce_frequency_epsilon, 1.5) * v_thermal);

      bounce_factor *=
          (1 / (1 + (1. / nu_star)))
          * (1 / (1 + (1. / pow(bounce_frequency_epsilon, 1.5)) * (1. / nu_star)));
      eta *= bounce_factor;
    }

    Field3D Pi_cipar = zeroFrom(P);
    if (parallel and isSetFinal(species["velocity"], "ion_viscosity")) {

      const Field3DParallel V = get<Field3D>(species["velocity"]);

      if (eta_limit_alpha > 0.) {
        // SOLPS-style flux limiter
        // Values of alpha ~ 0.5 typically

        const Field3D q_cl = eta * Grad_par(V);   // Collisional value
        const Field3D q_fl = eta_limit_alpha * P; // Flux limit

        eta = eta / (1. + abs(q_cl / q_fl));
      }

      eta.applyBoundary("neumann");
      const bool use_log_interpolation = all_use_log_interpolation[species_name];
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

      } else {
        mesh->communicate(eta);
        eta.applyParallelBoundary("parallel_neumann_o2");
      }

      // Log interpolation is safe against positivity
      // Standard interpolation can create negative eta
      if (mesh->isFci() && !use_log_interpolation) {
        eta.yup() = floor(eta.yup(), 0.0);
        eta.ydown() = floor(eta.ydown(), 0.0);
      }

      // This term is the parallel flow part of
      // -(2/3) B^(3/2) Grad_par(Pi_ci / B^(3/2))

      Field3D div_Pi_cipar;
      if (mesh->isFci()) {
        Field3D dummy;
        div_Pi_cipar =
            sqrtB
            * Div_par_K_Grad_par_mod(eta / Bxy, sqrtB * V, dummy, bndry_viscosity_flux);
      } else {
        div_Pi_cipar = sqrtB * FV::Div_par_K_Grad_par(eta / Bxy, sqrtB * V);
      }

      add(species["momentum_source"], div_Pi_cipar);
      if (precondition) {
        // Coefficient for EvolveMomentum::precon
        set(species["eta_par"], eta);
      }

      if (viscous_heating) {
        subtract(species["energy_source"], V * div_Pi_cipar); // Internal energy
      }

      // Parallel ion stress tensor component
      Pi_cipar = -0.96 * P * tau * bounce_factor * (2. * Grad_par(V) + V * Grad_par_logB);
      // Could also be written as:
      // Pi_cipar = -0.96*Pi*tau*2.*Grad_par(sqrt(Bxy)*Vi)/sqrt(Bxy);

      if (diagnose and !perpendicular) {
        const Field3D Pi_ciperp = 0.0;
        const Field3D DivJ = 0.0;
        diagnostics[species_name] =
            Diagnostics{Pi_ciperp, Pi_cipar, DivJ, bounce_factor, nu_star};
      }
    }

    if (!perpendicular) {
      continue; // Skip perpendicular flow parts below
    }

    // The following calculation is performed on the axisymmetric components

    // Need electrostatic potential for ExB flow
    const Field3D phi = get<Field3D>(state["fields"]["phi"]);

    Field3D Nlim = softFloor(N, density_floor);

    // Perpendicular ion stress tensor
    // 0.96 P tau kappa * (V_E + V_di + 1.61 b x Grad(T)/B )
    // Note: Heat flux terms are neglected for now
    Field3D Pi_ciperp = -0.5 * 0.96 * P * tau * bounce_factor
                        * (Curlb_B * Grad(phi + 1.61 * T) - Curlb_B * Grad(P) / Nlim);

    // Limit size of stress tensor components
    // If the off-diagonal components of the pressure tensor are large compared
    // to the scalar pressure, then the model is probably breaking down.
    // This can happen in very low density regions
    BOUT_FOR(i, Pi_ciperp.getRegion("RGN_NOBNDRY")) {
      if (fabs(Pi_ciperp[i]) > P[i]) {
        Pi_ciperp[i] = SIGN(Pi_ciperp[i]) * P[i];
      }
      if (fabs(Pi_cipar[i]) > P[i]) {
        Pi_cipar[i] = SIGN(Pi_cipar[i]) * P[i];
      }
    }

    // Apply parallel boundary conditions
    Pi_ciperp.applyParallelBoundary("neumann");
    Pi_cipar.applyParallelBoundary("neumann");

    mesh->communicate(Pi_ciperp, Pi_cipar);

    if (parallel) {
      const Field3D V = get<Field3D>(species["velocity"]);

      const Field3D div_Pi_ciperp =
          -(2. / 3) * Grad_par(Pi_ciperp) + Pi_ciperp * Grad_par_logB;
      // const Field3D div_Pi_ciperp = - (2. / 3) * B32 * Grad_par(Pi_ciperp / B32);

      add(species["momentum_source"], div_Pi_ciperp);

      if (viscous_heating) {
        subtract(species["energy_source"], V * div_Pi_ciperp);
      }
    }

    // Total scalar ion viscous pressure
    Field3D Pi_ci = Pi_cipar + Pi_ciperp;
    Pi_ci.applyBoundary("neumann");

#if CHECKLEVEL >= 1
    for (auto& i : Pi_cipar.getRegion("RGN_NOBNDRY")) {
      if (!std::isfinite(Pi_cipar[i])) {
        throw BoutException("{} Pi_cipar non-finite at {}.\n", species_name, i);
      }
      if (!std::isfinite(Pi_ciperp[i])) {
        throw BoutException("{} Pi_ciperp non-finite at {}.\n", species_name, i);
      }
    }
#endif

    // Divergence of current in vorticity equation
    const Field3D DivJ =
        Div(0.5 * Pi_ci * Curlb_B) - Div_n_bxGrad_f_B_XPPM(1. / 3, Pi_ci, true, true);

    add(state["fields"]["DivJextra"], DivJ);

    // Transfer of energy between ion internal energy and ExB flow
    subtract(species["energy_source"],
             0.5 * Pi_ci * Curlb_B * Grad(phi + P)
                 - (1. / 3.) * bracket(Pi_ci, phi + P, BRACKET_STD));

    if (diagnose) {
      diagnostics[species_name] =
          Diagnostics{Pi_ciperp, Pi_cipar, DivJ, bounce_factor, nu_star};
    }
  }
}

void BraginskiiIonViscosity::outputVars(Options& state) {

  if (diagnose) {
    // Normalisations
    auto Nnorm = get<BoutReal>(state["Nnorm"]);
    auto Tnorm = get<BoutReal>(state["Tnorm"]);
    auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
    BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

    for (const auto& it : diagnostics) {
      const std::string& species_name = it.first;
      const auto& d = it.second;

      set_with_attrs(
          state[std::string("P") + species_name + std::string("_ciperp")], d.Pi_ciperp,
          {{"time_dimension", "t"},
           {"units", "Pa"},
           {"conversion", Pnorm},
           {"standard_name", "Viscous pressure"},
           {"long_name", species_name + " perpendicular collisional viscous pressure"},
           {"species", species_name},
           {"source", "ion_viscosity"}});

      set_with_attrs(
          state[std::string("P") + species_name + std::string("_cipar")], d.Pi_cipar,
          {{"time_dimension", "t"},
           {"units", "Pa"},
           {"conversion", Pnorm},
           {"standard_name", "Viscous pressure"},
           {"long_name", species_name + " parallel collisional viscous pressure"},
           {"species", species_name},
           {"source", "ion_viscosity"}});

      set_with_attrs(
          state[std::string("DivJvis_") + species_name], d.DivJ,
          {{"time_dimension", "t"},
           {"units", "A m^-3"},
           {"conversion", SI::qe * Nnorm * Omega_ci},
           {"long_name",
            std::string("Divergence of viscous current due to species") + species_name},
           {"species", species_name},
           {"source", "ion_viscosity"}});

      set_with_attrs(state[std::string("bounce_factor_") + species_name], d.bounce_factor,
                     {{"time_dimension", "t"},
                      {"units", "none"},
                      {"conversion", 1},
                      {"long_name", std::string("Bounce factor for viscosity calculation")
                                        + species_name},
                      {"species", species_name},
                      {"source", "ion_viscosity"}});

      set_with_attrs(state[std::string("nu_star_") + species_name], d.nu_star,
                     {{"time_dimension", "t"},
                      {"units", "none"},
                      {"conversion", 1},
                      {"long_name", std::string("nu star") + species_name},
                      {"species", species_name},
                      {"source", "ion_viscosity"}});
    }
  }
}
