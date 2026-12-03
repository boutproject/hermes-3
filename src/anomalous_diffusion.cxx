#include "../include/anomalous_diffusion.hxx"

#include "../include/div_ops.hxx"

#include <bout/constants.hxx>
#include <bout/fv_ops.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/output_bout_types.hxx>

using bout::globals::mesh;

AnomalousDiffusion::AnomalousDiffusion(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name, {readOnly("species:{name}:density", Regions::Interior),
                            readIfSet("species:{name}:{optional}", Regions::Interior),
                            readWrite("species:{name}:{output}")}) {
  // Normalisations
  const Options& units = alloptions["units"];
  const BoutReal rho_s0 = units["meters"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();

  const BoutReal diffusion_norm = rho_s0 * rho_s0 * Omega_ci; // m^2/s

  Options& options = alloptions[name];

  // Set in the mesh or options (or both)
  anomalous_D = 0.0;
  include_D = (mesh->get(anomalous_D, std::string("D_") + name) == 0)
              || options.isSet("anomalous_D");
  // Option overrides mesh value
  anomalous_D = options["anomalous_D"]
                    .doc("Anomalous particle diffusion coefficient [m^2/s]")
                    .withDefault(anomalous_D)
                / diffusion_norm;

  anomalous_chi = 0.0;
  include_chi = (mesh->get(anomalous_chi, std::string("chi_") + name) == 0)
                || options.isSet("anomalous_chi");
  anomalous_chi = options["anomalous_chi"]
                      .doc("Anomalous thermal diffusion coefficient [m^2/s]")
                      .withDefault(anomalous_chi)
                  / diffusion_norm;

  anomalous_nu = 0.0;
  include_nu = (mesh->get(anomalous_nu, std::string("nu_") + name) == 0)
               || options.isSet("anomalous_nu");
  anomalous_nu = options["anomalous_nu"]
                     .doc("Anomalous momentum diffusion coefficient [m^2/s]")
                     .withDefault(anomalous_nu)
                 / diffusion_norm;

  // Set anomalous_sheath_flux manually to false so it does not appear in the log files
  // anomalous_sheath_flux has no effect when using Fci
  if (anomalous_D.isFci()) {
    anomalous_sheath_flux = false;
  } else {
    anomalous_sheath_flux = options["anomalous_sheath_flux"]
                                .doc("Allow anomalous diffusion into sheath?")
                                .withDefault<bool>(false);
  }

  diagnose = alloptions[name]["diagnose"]
                 .doc("Output additional diagnostics?")
                 .withDefault<bool>(false);

  viscous_heating =
      options["anomalous_viscous_heating"]
          .doc("Turn the parallel kinetic energy that the anomalous momentum terms (D "
               "flux upwind mixing, nu viscosity) remove into heat of this species?")
          .withDefault<bool>(false);
  if (viscous_heating and anomalous_D.isFci()) {
    throw BoutException("anomalous_viscous_heating is not implemented for FCI");
  }
  // Only create the operator when Fci, otherwise other operators are used
  if (anomalous_nu.isFci()) {
    dagp_op = FCI::getDagp_fv(mesh, rho_s0);
  }

  substitutePermissions("name", {name});
  substitutePermissions("optional", {"temperature", "velocity"});
  std::vector<std::string> output_vars;
  if (include_D) {
    output_vars.push_back("density_source");
    output_vars.push_back("particle_flow_xlow");
    output_vars.push_back("particle_flow_ylow");
  }
  if (include_D or include_chi or (viscous_heating and include_nu)) {
    output_vars.push_back("energy_source");
    output_vars.push_back("energy_flow_xlow");
    output_vars.push_back("energy_flow_ylow");
  }
  if (include_D or include_nu) {
    setPermissions(readOnly(fmt::format("species:{}:AA", name)));
    output_vars.push_back("momentum_source");
    output_vars.push_back("momentum_flow_xlow");
    output_vars.push_back("momentum_flow_ylow");
  }
  substitutePermissions("output", output_vars);
}

void AnomalousDiffusion::transform_impl(GuardedOptions& state) {

  GuardedOptions species = state["species"][objectName()];

  // Diffusion operates on 2D (axisymmetric) profiles
  // Note: Includes diffusion in Y, so set boundary fluxes
  // to zero by imposing neumann boundary conditions.
  const Field3D N = GET_NOBOUNDARY(Field3D, species["density"]);

  // Not averaging when in Fci
  Field2D N2D = N.isFci() ? Field2D{} : DC(N);

  const Field3D T = species.isSet("temperature")
                        ? GET_NOBOUNDARY(Field3D, species["temperature"])
                        : 0.0;

  Field2D T2D = N.isFci() ? Field2D{} : DC(T);

  const Field3D V =
      species.isSet("velocity") ? GET_NOBOUNDARY(Field3D, species["velocity"]) : 0.0;

  Field2D V2D = N.isFci() ? Field2D{} : DC(V);

  // This boundary operator does not work for Fci, so skip if Fci
  if (!anomalous_sheath_flux && !N.isFci()) {
    // Apply Neumann Y boundary condition, so no additional flux into boundary
    // Note: Not setting radial (X) boundaries since those set radial fluxes
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      N2D(r.ind, mesh->ystart - 1) = N2D(r.ind, mesh->ystart);
      T2D(r.ind, mesh->ystart - 1) = T2D(r.ind, mesh->ystart);
      V2D(r.ind, mesh->ystart - 1) = V2D(r.ind, mesh->ystart);
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      N2D(r.ind, mesh->yend + 1) = N2D(r.ind, mesh->yend);
      T2D(r.ind, mesh->yend + 1) = T2D(r.ind, mesh->yend);
      V2D(r.ind, mesh->yend + 1) = V2D(r.ind, mesh->yend);
    }
  }

  Field3D flow_xlow, flow_ylow; // Flows through cell faces
  // particle and momentum sources, kept for the viscous heating (not on FCI)
  Field3D S_D, M_D, M_nu;

  if (include_D) {
    // Particle diffusion. Gradients of density drive flows of particles,
    // momentum and energy. The implementation here is equivalent to an
    // advection velocity when field aligned
    //
    //  v_D = - D Grad_perp(N) / N
    //
    // When run in Fci the operator (dagp_op) is used, which is a
    // diffusion operator for curvilinear coordinates that needs special
    // variables in the grid.

    if (N.isFci()) {
      add(species["density_source"],
          (*dagp_op)(anomalous_D, N, flow_xlow, flow_ylow, false));
    } else {
      S_D = Div_a_Grad_perp_upwind_flows(anomalous_D, N2D, flow_xlow, flow_ylow);
      add(species["density_source"], S_D);
    }
    add(species["particle_flow_xlow"], flow_xlow);
    add(species["particle_flow_ylow"], flow_ylow);

    // Note: Upwind operators used, or unphysical increases
    // in temperature and flow can be produced
    auto AA = get<BoutReal>(species["AA"]);

    if (N.isFci()) {
      add(species["momentum_source"],
          (*dagp_op)(AA * V * anomalous_D, N, flow_xlow, flow_ylow, false));
    } else {
      M_D = Div_a_Grad_perp_upwind_flows(AA * V2D * anomalous_D, N2D, flow_xlow,
                                         flow_ylow);
      add(species["momentum_source"], M_D);
    }
    add(species["momentum_flow_xlow"], flow_xlow);
    add(species["momentum_flow_ylow"], flow_ylow);

    Field3D energy_D;
    if (N.isFci()) {
      energy_D = (*dagp_op)((3. / 2) * T * anomalous_D, N, flow_xlow, flow_ylow, false);
    } else {
      energy_D = Div_a_Grad_perp_upwind_flows((3. / 2) * T2D * anomalous_D, N2D,
                                              flow_xlow, flow_ylow);
    }
    add(species["energy_source"], energy_D);
    if (diagnose) {
      // a copy, since energy_source can share this data and get added to in place
      E_anomalous_D = copy(energy_D);
    }
    add(species["energy_flow_xlow"], flow_xlow);
    add(species["energy_flow_ylow"], flow_ylow);
  }

  if (include_chi) {
    // Gradients in temperature that drive energy flows
    Field3D energy_chi;
    if (N.isFci()) {
      energy_chi = (*dagp_op)(anomalous_chi * N, T, flow_xlow, flow_ylow, false);
    } else {
      energy_chi =
          Div_a_Grad_perp_upwind_flows(anomalous_chi * N2D, T2D, flow_xlow, flow_ylow);
    }
    add(species["energy_source"], energy_chi);
    if (diagnose) {
      E_anomalous_chi = copy(energy_chi); // copy for the same reason as above
    }
    add(species["energy_flow_xlow"], flow_xlow);
    add(species["energy_flow_ylow"], flow_ylow);
  }

  if (include_nu) {
    // Gradients in flow speed that drive momentum flows
    auto AA = get<BoutReal>(species["AA"]);
    if (N.isFci()) {
      add(species["momentum_source"],
          (*dagp_op)(anomalous_nu * AA * N, V, flow_xlow, flow_ylow, false));
    } else {
      M_nu = Div_a_Grad_perp_upwind_flows(anomalous_nu * AA * N2D, V2D, flow_xlow,
                                          flow_ylow);
      add(species["momentum_source"], M_nu);
    }
    add(species["momentum_flow_xlow"], flow_xlow);
    add(species["momentum_flow_ylow"], flow_ylow);
  }

  if (viscous_heating and (include_D or include_nu)) {
    // The momentum terms change K = 1/2 m N V^2 by V M - 1/2 m V^2 S (S the particle
    // source of the D term). Put that change, minus the kinetic energy carried through
    // the faces, into heat: Q = Div(KE flux) - V M + 1/2 m V^2 S. The KE flux uses the
    // same operator and the same upwind choice as M, so the sum of Q over the domain is
    // exactly the KE flowing through the boundary (added to energy_flow_*), and on
    // x faces Q >= 0 in the receiving cell: (1/2 m Gamma dV^2) for D, nu m N |grad V|^2
    // for nu. y faces (g23 terms) average the coefficient, so a cell can go slightly
    // negative there, but the sum stays exact. V is the axisymmetric V2D used in M; it is
    // the evolved V when nz = 1.
    auto AA = get<BoutReal>(species["AA"]);
    Field3D heating = zeroFrom(N);
    if (include_D) {
      heating += Div_a_Grad_perp_upwind_flows(0.5 * AA * SQ(V2D) * anomalous_D, N2D,
                                              flow_xlow, flow_ylow)
                 - V2D * M_D + 0.5 * AA * SQ(V2D) * S_D;
      add(species["energy_flow_xlow"], flow_xlow);
      add(species["energy_flow_ylow"], flow_ylow);
    }
    if (include_nu) {
      heating += Div_a_Grad_perp_upwind_flows(anomalous_nu * AA * N2D * V2D, V2D,
                                              flow_xlow, flow_ylow)
                 - V2D * M_nu;
      add(species["energy_flow_xlow"], flow_xlow);
      add(species["energy_flow_ylow"], flow_ylow);
    }
    add(species["energy_source"], heating);
    if (diagnose) {
      E_anomalous_visc = copy(heating); // copy, see E_anomalous_D
    }
  }
}

void AnomalousDiffusion::outputVars(Options& state) {
  // Normalisations
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto rho_s0 = get<BoutReal>(state["rho_s0"]);
  const std::string& name = objectName();

  if (diagnose) {

    // Save particle, momentum and energy channels

    set_with_attrs(state[{std::string("anomalous_D_") + name}], anomalous_D,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous density diffusion"},
                    {"long_name", std::string("Anomalous density diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});

    set_with_attrs(state[{std::string("anomalous_Chi_") + name}], anomalous_chi,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous thermal diffusion"},
                    {"long_name", std::string("Anomalous thermal diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});

    set_with_attrs(state[{std::string("anomalous_nu_") + name}], anomalous_nu,
                   {{"time_dimension", "t"},
                    {"units", "m^2 s^-1"},
                    {"conversion", rho_s0 * rho_s0 * Omega_ci},
                    {"standard_name", "anomalous momentum diffusion"},
                    {"long_name", std::string("Anomalous momentum diffusion of ") + name},
                    {"source", "anomalous_diffusion"}});

    const auto Nnorm = get<BoutReal>(state["Nnorm"]);
    const auto Tnorm = get<BoutReal>(state["Tnorm"]);
    const BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

    // only when the term is on, otherwise nothing went into energy_source
    if (include_D) {
      set_with_attrs(state["E" + name + "_anomalous_D"], E_anomalous_D,
                     {{"time_dimension", "t"},
                      {"units", "W / m^3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"standard_name", "energy source"},
                      {"long_name",
                       name + " energy source from anomalous particle diffusion"},
                      {"species", name},
                      {"source", "anomalous_diffusion"}});
    }
    if (viscous_heating and (include_D or include_nu)) {
      set_with_attrs(state["E" + name + "_anomalous_visc"], E_anomalous_visc,
                     {{"time_dimension", "t"},
                      {"units", "W / m^3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"standard_name", "energy source"},
                      {"long_name", name
                                        + " heating by the anomalous momentum terms "
                                          "(anomalous_viscous_heating)"},
                      {"species", name},
                      {"source", "anomalous_diffusion"}});
    }
    if (include_chi) {
      set_with_attrs(state["E" + name + "_anomalous_chi"], E_anomalous_chi,
                     {{"time_dimension", "t"},
                      {"units", "W / m^3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"standard_name", "energy source"},
                      {"long_name",
                       name + " energy source from anomalous thermal diffusion"},
                      {"species", name},
                      {"source", "anomalous_diffusion"}});
    }
  }
}
