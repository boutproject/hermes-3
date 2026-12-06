
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/field.hxx>
#include <bout/field3d.hxx>
#include <bout/field_factory.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/initialprofiles.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/output_bout_types.hxx>
#include <bout/solver.hxx>

#include "../include/component.hxx"
#include "../include/div_ops.hxx"
#include "../include/evolve_density.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_build_config.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <string>
#include <vector>

using bout::globals::mesh;

EvolveDensity::EvolveDensity(std::string name, Options& alloptions, Solver* solver)
    : NamedComponent(name, {readWrite("species:{name}:{outputs}")}), name(name),
      floor_recovery(alloptions) {

  auto& options = alloptions[name];

  bndry_flux = options["bndry_flux"]
                   .doc("Allow flows through radial boundaries")
                   .withDefault<bool>(true);

  poloidal_flows =
      options["poloidal_flows"].doc("Include poloidal ExB flow").withDefault<bool>(true);

  density_floor = options["density_floor"].doc("Minimum density floor").withDefault(1e-7);

  const BoutReal temperature_floor =
      options["temperature_floor"]
          .doc("Low temperature scale for low_T_diffuse_perp")
          .withDefault<BoutReal>(0.1)
      / get<BoutReal>(alloptions["units"]["eV"]);

  low_n_diffuse = options["low_n_diffuse"]
                      .doc("Parallel diffusion at low density")
                      .withDefault<bool>(false);

  low_n_diffuse_perp = options["low_n_diffuse_perp"]
                           .doc("Perpendicular diffusion at low density")
                           .withDefault<bool>(false);

  pressure_floor = density_floor * temperature_floor;

  low_p_diffuse_perp = options["low_p_diffuse_perp"]
                           .doc("Perpendicular diffusion at low pressure")
                           .withDefault<bool>(false);

  hyper_z = options["hyper_z"].doc("Hyper-diffusion in Z").withDefault(-1.0);

  evolve_log = options["evolve_log"]
                   .doc("Evolve the logarithm of density?")
                   .withDefault<bool>(false);
  if (floor_recovery.enabled && evolve_log) {
    throw BoutException("Floor recovery requires direct density evolution");
  }

  dissipative = options["dissipative"]
                    .doc("Lax flux in the parallel advection in Fci?")
                    .withDefault<bool>(mesh->isFci());

  if (evolve_log) {
    // Evolve logarithm of density
    solver->add(logN, std::string("logN") + name);
    // Save the density to the restart file
    // so the simulation can be restarted evolving density
    // get_restart_datafile()->addOnce(N, std::string("N") + name);

    if (!alloptions["hermes"]["restarting"]) {
      // Set logN from N input options
      initial_profile(std::string("N") + name, N);
      logN = log(N);
    } else {
      // Ignore these settings
      Options::root()[std::string("N") + name].setConditionallyUsed();
    }
  } else {
    // Evolve the density in time
    solver->add(N, std::string("N") + name);
  }

  // Charge and mass
  charge = options["charge"].doc("Particle charge. electrons = -1");
  AA = options["AA"].doc("Particle atomic mass. Proton = 1");

  diagnose =
      options["diagnose"].doc("Output additional diagnostics?").withDefault<bool>(false);

  const Options& units = alloptions["units"];
  const BoutReal Nnorm = units["inv_meters_cubed"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();

  auto& n_options = alloptions[std::string("N") + name];
  source_time_dependent = n_options["source_time_dependent"]
                              .doc("Use a time-dependent source?")
                              .withDefault<bool>(false);

  source_only_in_core = n_options["source_only_in_core"]
                            .doc("Zero the source outside the closed field-line region?")
                            .withDefault<bool>(false);

  source_normalisation = Nnorm * Omega_ci;
  time_normalisation = 1. / Omega_ci;

  // Try to read the density source from the mesh
  // Units of particles per cubic meter per second
  source = 0.0;
  // In MMS mode Solver::run_rhs adds this option as a normalised forcing
  // after the model RHS. Do not also interpret it as a prescribed SI source
  // or expose it to other components' energy-source conversion.
  if (!alloptions["solver"]["mms"].withDefault<bool>(false)) {
    mesh->get(source, std::string("N") + name + "_src");
    // Allow the user to override the source from input file
    source = n_options["source"]
                 .doc("Source term in ddt(N" + name + std::string("). Units [m^-3/s]"))
                 .withDefault(source)
             / source_normalisation;
  }

  // If time dependent, parse the function with respect to time from the input file
  if (source_time_dependent) {
    auto str = n_options["source_prefactor"]
                   .doc("Time-dependent function of multiplier on ddt(N" + name
                        + std::string(") source."))
                   .as<std::string>();
    source_prefactor_function = FieldFactory::get()->parse(str, &n_options);
  }

  // Putting source at first X index would put it in both PFR in core, this ensures only core
  if (source_only_in_core) {
    for (int x = mesh->xstart; x <= mesh->xend; x++) {
      if (!mesh->periodicY(x)) {
        // Not periodic, so not in core
        for (int y = mesh->ystart; y <= mesh->yend; y++) {
          for (int z = mesh->zstart; z <= mesh->zend; z++) {
            source(x, y, z) = 0.0;
          }
        }
      }
    }
  }

  final_source = source;

  neumann_boundary_average_z =
      alloptions[std::string("N") + name]["neumann_boundary_average_z"]
          .doc("Apply neumann boundary with Z average?")
          .withDefault<bool>(false);

  std::vector<std::string> outputs = {"AA", "density", "density_source"};
  if (floor_recovery.enabled) {
    outputs.push_back("floor_density_source");
  }
  if (charge != 0.) {
    outputs.push_back("charge");
  }
  if (low_n_diffuse) {
    outputs.push_back("low_n_coeff");
  }

  if (source_time_dependent) {
    setPermissions(readOnly("time"));
  }
  substitutePermissions("name", {name});
  substitutePermissions("outputs", outputs);
}

void EvolveDensity::transform_impl(GuardedOptions& state) {

  if (evolve_log) {
    // Evolving logN, but most calculations use N
    N = exp(logN);
  }

  mesh->communicate(N);

  if (N.isFci()) {
    N.applyParallelBoundary();
  }

  if (neumann_boundary_average_z) {
    // Take Z (usually toroidal) average and apply as X (radial) boundary condition
    if (mesh->firstX()) {
      for (int j = mesh->ystart; j <= mesh->yend; j++) {
        BoutReal Navg = 0.0; // Average N in Z
        for (int k = 0; k < mesh->LocalNz; k++) {
          Navg += N(mesh->xstart, j, k);
        }
        Navg /= mesh->LocalNz;

        // Apply boundary condition
        for (int k = 0; k < mesh->LocalNz; k++) {
          N(mesh->xstart - 1, j, k) = 2. * Navg - N(mesh->xstart, j, k);
          N(mesh->xstart - 2, j, k) = N(mesh->xstart - 1, j, k);
        }
      }
    }

    if (mesh->lastX()) {
      for (int j = mesh->ystart; j <= mesh->yend; j++) {
        BoutReal Navg = 0.0; // Average N in Z
        for (int k = 0; k < mesh->LocalNz; k++) {
          Navg += N(mesh->xend, j, k);
        }
        Navg /= mesh->LocalNz;

        for (int k = 0; k < mesh->LocalNz; k++) {
          N(mesh->xend + 1, j, k) = 2. * Navg - N(mesh->xend, j, k);
          N(mesh->xend + 2, j, k) = N(mesh->xend + 1, j, k);
        }
      }
    }
  }
  if (N.isFci()) {
    ASSERT2(N.hasParallelSlices());
  }
  auto species = state["species"][name];
  if (floor_recovery.enabled) {
    N_unfloored = copy(N);
    floor_density_source = floor_recovery.rate(N_unfloored, density_floor);
    set(species["floor_density_source"], floor_density_source);
  }
  Field3DParallel floored_N = floor(N, 0.0);
  set(species["density"], floored_N); // Density in state always >= 0
  set(species["AA"], AA);             // Atomic mass
  if (charge != 0.0) {                // Don't set charge for neutral species
    set(species["charge"], charge);
  }

  if (low_n_diffuse) {
    // Calculate a diffusion coefficient which can be used in N, P and NV equations

    auto* coord = mesh->getCoordinates();

    Field3D low_n_coeff =
        SQ(coord->dy()) * coord->g_22()
        * log(density_floor / clamp(N, 1e-3 * density_floor, density_floor));
    low_n_coeff.applyBoundary("neumann");
    set(species["low_n_coeff"], low_n_coeff);
  }

  // The particle source needs to be known in other components
  // (e.g when electromagnetic terms are enabled)
  // So evaluate them here rather than in finally()
  if (source_time_dependent) {
    // Evaluate the source_prefactor function at the current time in seconds and scale source with it
    const BoutReal time = get<BoutReal>(state["time"]);
    const BoutReal source_prefactor =
        source_prefactor_function->generate(bout::generator::Context().set(
            "x", 0, "y", 0, "z", 0, "t", time * time_normalisation));
    final_source = source * source_prefactor;
  } else {
    final_source = source;
  }
  final_source.allocate(); // Ensure unique memory storage.
  add(species["density_source"], final_source);
  if (floor_recovery.enabled) {
    // These particles carry no momentum or total energy.
    add(species["density_source"], floor_density_source);
  }
}

void EvolveDensity::finally(const Options& state) {
  balance.clear();
  const auto quantity = "particles_" + name;

  const auto& species = state["species"][name];
  N = get<Field3D>(species["density"]);

  if ((fabs(charge) > 1e-5) and state.isSection("fields")
      and state["fields"].isSet("phi")) {
    // Electrostatic potential set and species is charged -> include ExB flow

    const Field3D phi = get<Field3D>(state["fields"]["phi"]);

    ddt(N) = -Div_n_bxGrad_f_B_XPPM(N, phi, bndry_flux, poloidal_flows,
                                    true); // ExB drift
  } else {
    ddt(N) = 0.0;
  }

  balance.set(quantity, "out_exb", -ddt(N));
  BoutReal parallel_integral = 0.0;
  if (species.isSet("velocity")) {
    // Parallel velocity set
    const Field3D V = get<Field3D>(species["velocity"]);

    // Wave speed used for numerical diffusion
    // Note: For simulations where ion density is evolved rather than electron density,
    // the fast electron dynamics still determine the stability.
    Field3DParallel fastest_wave;
    if (state.isSet("fastest_wave")) {
      fastest_wave = get<Field3D>(state["fastest_wave"]);
    } else {
      const Field3D T = get<Field3D>(species["temperature"]);
      const BoutReal AA = get<BoutReal>(species["AA"]);
      fastest_wave = sqrt(T / AA);
    }

    const auto parallel = FV::Div_par_mod<hermes::Limiter>(N, V, fastest_wave, flow_ylow,
                                                           true, dissipative);
    ddt(N) -= parallel;
    parallel_integral = DomainBalance::integral(parallel);
    balance.addTargets(quantity, "target", flow_ylow);

    if (state.isSection("fields") and state["fields"].isSet("Apar_flutter")) {
      // Magnetic flutter term
      const Field3D Apar_flutter = get<Field3D>(state["fields"]["Apar_flutter"]);
      // Note: Using -Apar_flutter rather than reversing sign in front,
      //       so that upwinding is handled correctly
      ddt(N) -= Div_n_g_bxGrad_f_B_XZ(N, V, -Apar_flutter);
    }
  }

  if (low_n_diffuse) {
    // Diffusion which kicks in at very low density, in order to
    // help prevent negative density regions

    const Field3D low_n_coeff = get<Field3D>(species["low_n_coeff"]);
    ddt(N) += FV::Div_par_K_Grad_par(low_n_coeff, N);
  }

  if (low_n_diffuse_perp) {
    ddt(N) += Div_Perp_Lap_FV_Index(density_floor / floor(N, 1e-3 * density_floor), N);
  }

  if (low_p_diffuse_perp) {
    const Field3D Plim = floor(get<Field3D>(species["pressure"]), 1e-3 * pressure_floor);
    ddt(N) += Div_Perp_Lap_FV_Index(pressure_floor / Plim, N);
  }

  if (hyper_z > 0.) {
    auto* coord = N.getCoordinates();
    ddt(N) -= hyper_z * SQ(SQ(coord->dz())) * D4DZ4(N);
  }

  // Collect the external source from above with all the sources from
  // elsewhere (collisions, reactions, etc) for diagnostics
  Sn = get<Field3D>(species["density_source"]);
  balance.add(quantity, "out_parallel", parallel_integral);
  balance.add(quantity, "out_other",
              -DomainBalance::integral(ddt(N)) - parallel_integral
                  - balance.local.at({quantity, "out_exb"}));
  balance.set(quantity, "input", final_source);
  balance.set(quantity, "sources", Sn - final_source);
  if (floor_recovery.enabled) {
    balance.set(quantity, "floor_recovery", floor_density_source);
  }
  ddt(N) += Sn;

  // Scale time derivatives
  if (state.isSet("scale_timederivs")) {
    ddt(N) *= get<Field3D>(state["scale_timederivs"]);
  }

  if (evolve_log) {
    ddt(logN) = ddt(N) / N;
  }
  balance.set(quantity, "rhs", ddt(N));
  if (charge != 0.0 && state["species"].isSection("e")) {
    const auto& e = state["species"]["e"];
    if (e.isSet("velocity") && e.isSet("AA") && e.isSet("charge")) {
      // Quasineutral electrons inherit the charge-weighted ion density rate.
      const BoutReal fraction = name == "e" ? 1.0 : -charge / get<BoutReal>(e["charge"]);
      balance.set("kinetic_e", "density_work",
                  -0.5 * get<BoutReal>(e["AA"]) * SQ(get<Field3D>(e["velocity"]))
                      * fraction * ddt(N));
      if (diagnose) {
        const Field3D weight =
            -0.5 * get<BoutReal>(e["AA"]) * SQ(get<Field3D>(e["velocity"])) * fraction;
        balance.set("kinetic_e", "sources_density_work", weight * Sn);
        balance.set("kinetic_e", "input_density_work", weight * final_source);
        if (species.isSet("polarisation_density_source")) {
          balance.set("kinetic_e", "polarisation_density_work",
                      weight * get<Field3D>(species["polarisation_density_source"]));
        }
      }
    }
  }

#if CHECKLEVEL >= 1
  for (const auto& i : N.getRegion("RGN_NOBNDRY")) {
    if (!std::isfinite(ddt(N)[i])) {
      throw BoutException("ddt(N{}) non-finite at {}. Sn={}\n", name, i, Sn[i]);
    }
  }
#endif

  if (diagnose) {
    // Save flows if they are set

    if (species.isSet("particle_flow_xlow")) {
      flow_xlow = GET_VALUE(Field3D, species["particle_flow_xlow"]);
    }
    if (species.isSet("particle_flow_ylow")) {
      if (species.isSet("velocity")) {
        flow_ylow += GET_VALUE(Field3D, species["particle_flow_ylow"]);
      } else {
        flow_ylow = GET_VALUE(Field3D, species["particle_flow_ylow"]);
      }
    }
  }
  if (floor_recovery.enabled) {
    N_unfloored.setBoundaryTo(N);
    N = N_unfloored;
  }
}

void EvolveDensity::outputVars(Options& state) {
  balance.output(state, "density_" + name, diagnose);
  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);

  if (evolve_log) {
    // Save density to output files
    state[std::string("N") + name].force(N);
  }
  state[std::string("N") + name].setAttributes({{"time_dimension", "t"},
                                                {"units", "m^-3"},
                                                {"conversion", Nnorm},
                                                {"standard_name", "density"},
                                                {"long_name", name + " number density"},
                                                {"species", name},
                                                {"source", "evolve_density"}});

  if (diagnose) {
    set_with_attrs(
        state[std::string("ddt(N") + name + std::string(")")], ddt(N),
        {{"time_dimension", "t"},
         {"units", "m^-3 s^-1"},
         {"conversion", Nnorm * Omega_ci},
         {"long_name", std::string("Rate of change of ") + name + " number density"},
         {"species", name},
         {"source", "evolve_density"}});

    set_with_attrs(state[std::string("SN") + name], Sn,
                   {{"time_dimension", "t"},
                    {"units", "m^-3 s^-1"},
                    {"conversion", Nnorm * Omega_ci},
                    {"standard_name", "total density source"},
                    {"long_name", name + " total number density source"},
                    {"species", name},
                    {"source", "evolve_density"}});

    set_with_attrs(state[std::string("S") + name + std::string("_src")], final_source,
                   {{"time_dimension", "t"},
                    {"units", "m^-3 s^-1"},
                    {"conversion", Nnorm * Omega_ci},
                    {"standard_name", "external density source"},
                    {"long_name", name + " external number density source"},
                    {"species", name},
                    {"source", "evolve_density"}});

    // If fluxes have been set then add them to the output
    auto rho_s0 = get<BoutReal>(state["rho_s0"]);

    if (flow_xlow.isAllocated()) {
      set_with_attrs(
          state[fmt::format("pf{}_tot_xlow", name)], flow_xlow,
          {{"time_dimension", "t"},
           {"units", "s^-1"},
           {"conversion", rho_s0 * SQ(rho_s0) * Nnorm * Omega_ci},
           {"standard_name", "particle flow"},
           {"long_name", name + " particle flow in X. Note: May be incomplete."},
           {"species", name},
           {"source", "evolve_density"}});
    }
    if (flow_ylow.isAllocated()) {
      set_with_attrs(
          state[fmt::format("pf{}_tot_ylow", name)], flow_ylow,
          {{"time_dimension", "t"},
           {"units", "s^-1"},
           {"conversion", rho_s0 * SQ(rho_s0) * Nnorm * Omega_ci},
           {"standard_name", "particle flow"},
           {"long_name", name + " particle flow in Y. Note: May be incomplete."},
           {"species", name},
           {"source", "evolve_density"}});
    }
  }
}
