#include <cmath>
#include <string>
#include <vector>

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/difops.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/field_factory.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/solver.hxx>
#include <bout/sys/range.hxx>
#include <bout/utils.hxx>
#include <bout/yboundary_regions.hxx>
#include <fmt/format.h>

#include "../include/braginskii_conduction.hxx"
#include "../include/component.hxx"
#include "../include/div_ops.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

using bout::globals::mesh;

namespace {

/// Conservative parallel divergence of the magnetic-flutter conductive heat flux
/// along b0, omitting flux across physical target faces to match
/// Div_par_K_Grad_par_mod(..., /*bndry_flux=*/false).
Field3D centred_flutter_parallel_conduction(const Field3DParallel& flutter_flux) {
  const auto* local_mesh = flutter_flux.getMesh();
  const auto* coord = flutter_flux.getCoordinates();
  const auto& area_yhigh = coord->cell_area_yhigh();
  const auto& area_ylow = coord->cell_area_ylow();
  const auto& volume = coord->cell_volume();

  if (flutter_flux.isFci()) {
    ASSERT1(flutter_flux.hasParallelSlices());
    const auto& flux_up_slice = flutter_flux.yup();
    const auto& flux_down_slice = flutter_flux.ydown();
    Field3D result{zeroFrom(flutter_flux)};
    const auto yboundary = coord->getYBoundary();

    BOUT_FOR(i, result.getRegion("RGN_NOBNDRY")) {
      BoutReal flux_up = 0.0;
      if (!yboundary.contains<+1>(i)) {
        flux_up = 0.5 * (flutter_flux[i] + flux_up_slice[i.yp()]) * area_yhigh[i];
      }
      BoutReal flux_down = 0.0;
      if (!yboundary.contains<-1>(i)) {
        flux_down = 0.5 * (flutter_flux[i] + flux_down_slice[i.ym()]) * area_ylow[i];
      }
      result[i] = (flux_up - flux_down) / volume[i];
    }
    return result;
  }

  const bool align = (flutter_flux.getDirectionY() == YDirectionType::Standard);
  Field3D aligned_flux;
  if (align) {
    aligned_flux = toFieldAligned(flutter_flux, "RGN_NOX");
  }
  const Field3D& flux_fa = align ? aligned_flux : flutter_flux.asField3D();
  Field3D result_fa{zeroFrom(flux_fa)};

  BOUT_FOR(i, result_fa.getRegion("RGN_NOBNDRY")) {
    BoutReal flux_up = 0.0;
    if (local_mesh->periodicY(i.x()) || !local_mesh->lastY(i.x())
        || (i.y() != local_mesh->yend)) {
      flux_up = 0.5 * (flux_fa[i] + flux_fa[i.yp()]) * area_yhigh[i];
    }
    BoutReal flux_down = 0.0;
    if (local_mesh->periodicY(i.x()) || !local_mesh->firstY(i.x())
        || (i.y() != local_mesh->ystart)) {
      flux_down = 0.5 * (flux_fa[i] + flux_fa[i.ym()]) * area_ylow[i];
    }
    result_fa[i] = (flux_up - flux_down) / volume[i];
  }

  return align ? fromFieldAligned(result_fa, "RGN_NOBNDRY") : result_fa;
}

} // namespace

BraginskiiConduction::BraginskiiConduction(const std::string& name, Options& alloptions,
                                           Solver*)
    : NamedComponent(name, {readOnly("species:{sp}:{input_vars}"),
                            readIfSet("fields:Apar_flutter"),
                            readWrite("species:{sp}:{output_vars}")}) {

  // Get settings for each species
  for (const auto& kv : alloptions.getChildren()) {
    auto& options = alloptions[kv.first];
    // Check if the component is a species which undergoes energy/pressure evolution
    if (options.isValue() || !options.isSet("type")
        || (options["type"].as<std::string>().find("evolve_pressure") == std::string::npos
            && options["type"].as<std::string>().find("evolve_energy")
                   == std::string::npos)) {
      continue;
    }
    if (!options["thermal_conduction"]
             .doc("Include parallel heat conduction?")
             .withDefault<bool>(true)) {
      continue;
    }
    const std::string name = kv.first;

    all_diagnose[name] = options["diagnose"]
                             .doc("Save additional output diagnostics")
                             .withDefault<bool>(false);

    BoutReal default_kappa; // default conductivity, changes depending on species
    switch (identifySpeciesType(name)) {
    case SpeciesType::ion:
      default_kappa = 3.9;
      break;
    case SpeciesType::electron:
      // Hermes-3 electron collision time is in Fitzpatrick form (3.187 in
      // https://farside.ph.utexas.edu/teaching/plasma/Plasma/node41.html) This means that
      // the Braginskii prefactor of 3.16 needs to be divided by sqrt(2) to be consistent.
      default_kappa = 3.16 / sqrt(2);
      break;
    case SpeciesType::neutral:
      default_kappa = 2.5;
      break;
    default:
      throw BoutException("Unhandled species type in default_kappa switch");
    }

    all_kappa_coefficient[name] =
        options["kappa_coefficient"]
            .doc("Numerical coefficient in parallel heat conduction. Default is "
                 "3.16/sqrt(2) for electrons, 2.5 for neutrals and 3.9 otherwise")
            .withDefault(default_kappa);

    all_kappa_limit_alpha[name] =
        options["kappa_limit_alpha"]
            .doc("Flux limiter factor. < 0 means no limit. Typical is 0.2 "
                 "for electrons, 1 for ions.")
            .withDefault(-1.0);
    // Normalised by the time unit, so the option is in seconds
    all_kappa_timescale_limit[name] =
        options["kappa_timescale_limit"]
            .doc("Limit conduction timescale for parallel heat conduction (seconds). "
                 "Helps prevent unphysically fast conduction causing numerical "
                 "'flashes' in the core, especially in small cells. "
                 "<= 0 means off (default). 1e-8s (10ns) was found to work well "
                 "for electrons in testing.")
            .withDefault(-1.0)
        / alloptions["units"]["seconds"].as<BoutReal>();
    all_timescale_limit_closed_only[name] =
        options["timescale_limit_closed_only"]
            .doc("Apply the conduction timescale limiter only on closed field lines?"
                 " Default true in FV, false with FCI.")
            .withDefault<bool>(!mesh->isFci());
    all_conduction_collisions_mode[name] =
        options["conduction_collisions_mode"]
            .doc("Can be multispecies: all collisions, or "
                 "braginskii: self collisions and ie")
            .withDefault<std::string>("multispecies");
    all_conduction_magnetic_flutter[name] =
        options["conduction_magnetic_flutter"]
            .doc("Include magnetic-flutter parallel and X-Z heat conduction when "
                 "Apar_flutter is set?")
            .withDefault<bool>(true);
  }

  std::vector<std::string> coll_types;

  substitutePermissions("input_vars", {"AA", "density", "pressure", "temperature"});
  substitutePermissions("output_vars",
                        {"energy_source", "kappa_par", "energy_flow_ylow"});
  std::vector<std::string> species;
  for (const auto& [sp, mode] : all_conduction_collisions_mode) {
    species.push_back(sp);
    if (mode == "braginskii" and identifySpeciesType(sp) != SpeciesType::neutral) {
      setPermissions(readIfSet(
          fmt::format("species:{}:collision_frequencies:{}_{}_coll", sp, sp, sp)));
    } else if (mode == "multispecies") {
      setPermissions(readIfSet(fmt::format("species:{}:collision_frequencies:{}_{}_coll",
                                           sp, sp, "{all_species}")));
      setPermissions(readIfSet(fmt::format("species:{}:collision_frequencies:{}_{}_cx",
                                           sp, sp, "{all_species}")));
    } else if (mode == "AFN" and identifySpeciesType(sp) == SpeciesType::neutral) {
      setPermissions(readIfSet(fmt::format("species:{}:collision_frequencies:{}_{}_cx",
                                           sp, sp, "{positive_ions}")));
      setPermissions(readIfSet(fmt::format("species:{}:collision_frequencies:{}_{}_iz",
                                           sp, sp, "{positive_ions}")));
    }
  }
  substitutePermissions("sp", species);

  conduction_method = alloptions["conduction_method"].withDefault(conduction_method);

  use_petsc_operator =
      alloptions["use_petsc_operator"]
          .doc("Use Petsc for parallel heat conduction. Grids need the weights.")
          .withDefault<bool>(false);

  if (use_petsc_operator) {

    if (!mesh->isFci()) {
      throw BoutException("Used Petsc operator for Braginskii conduction without Fci!");
    }
#if BOUT_HAS_PETSC
    PetscOperators ops(mesh);
    petsc_parallel = ops.getParallel();
#else
    throw BoutException("petsc_operator requires PETSc");
#endif
  }
}

void BraginskiiConduction::transform_impl(GuardedOptions& state) {

  for (auto& kv : state["species"].getChildren()) {
    const std::string& name = kv.first;
    // Skip any species for which energy is not being evolved
    if (all_conduction_collisions_mode.count(name) == 0) {
      continue;
    }
    /// Get the section containing this species
    auto species = state["species"][name];
    const std::string conduction_collisions_mode = all_conduction_collisions_mode[name];

    // Braginskii mode: plasma - self collisions and ei, neutrals - CX, IZ
    if (all_collision_names.count(name) == 0) { /// Calculate only once - at the beginning
      std::vector<std::string> collision_names;
      const auto species_type = identifySpeciesType(species.name());

      if (conduction_collisions_mode == "braginskii") {
        for (const auto& collision : species["collision_frequencies"].getChildren()) {

          std::string collision_name = collision.second.name();

          if (species_type == SpeciesType::neutral) {
            throw BoutException("\tBraginskii conduction collisions mode not available "
                                "for neutrals, choose multispecies or afn");
          } else if (species_type == SpeciesType::electron) {
            if ( /// Electron-electron collisions
                (collisionSpeciesMatch(collision_name, species.name(), "e", "coll",
                                       "exact"))) {
              collision_names.push_back(collision_name);
            }

          } else if (species_type == SpeciesType::ion) {
            if ( /// Self-collisions
                (collisionSpeciesMatch(collision_name, species.name(), species.name(),
                                       "coll", "exact"))) {
              collision_names.push_back(collision_name);
            }
          }
        }

        // Multispecies mode: all collisions and CX are included
      } else if (conduction_collisions_mode == "multispecies") {
        for (const auto& collision : species["collision_frequencies"].getChildren()) {

          const std::string collision_name = collision.second.name();

          if ( /// Charge exchange
              (collisionSpeciesMatch(collision_name, species.name(), "", "cx", "partial"))
              or
              /// Any collision (en, in, ee, ii, nn)
              (collisionSpeciesMatch(collision_name, species.name(), "", "coll",
                                     "partial"))) {
            collision_names.push_back(collision_name);
          }
        }

      } else if (conduction_collisions_mode == "afn") {
        for (const auto& collision : species["collision_frequencies"].getChildren()) {

          const std::string collision_name = collision.second.name();

          if (species_type != SpeciesType::neutral) {
            throw BoutException("\tAFN conduction collisions mode not available for ions "
                                "or electrons, choose braginskii or multispecies");
          }
          if ( /// Charge exchange
              (collisionSpeciesMatch(collision_name, species.name(), "+", "cx",
                                     "partial"))
              or
              /// Ionisation
              (collisionSpeciesMatch(collision_name, species.name(), "+", "iz",
                                     "partial"))) {
            collision_names.push_back(collision_name);
          }
        }

      } else {
        throw BoutException("\tConduction_collisions_mode incorrect", species.name());
      }

      if (collision_names.empty()) {
        throw BoutException("\tNo collisions found for {:s} in evolve_pressure for "
                            "selected collisions mode",
                            species.name());
      }

      /// Write chosen collisions to log file
      output_info.write("\t{:s} conduction collisionality mode: '{:s}' using ",
                        species.name(), conduction_collisions_mode);
      for (const auto& collision : collision_names) {
        output_info.write("{:s} ", collision);
      }

      output_info.write("\n");
      all_collision_names[name] = collision_names;
    }

    const auto& collision_names = all_collision_names[name];
    Field3D& nu = all_nu[name];
    Field3D& kappa_par = all_kappa_par[name];
    Field3D& flow_ylow_conduction = all_flow_ylow_conduction[name];
    const BoutReal kappa_coefficient = all_kappa_coefficient[name];
    const BoutReal kappa_limit_alpha = all_kappa_limit_alpha[name];

    /// Collect the collisionalities based on list of names
    nu = 0;
    for (const auto& collision_name : collision_names) {
      nu += GET_VALUE(Field3D, species["collision_frequencies"][collision_name]);
    }

    // Get updated pressure and temperature with boundary conditions
    // Note: Retain pressures which fall below zero
    // FIXME: Can I be sure this is the same as the value used in EvolvePressure::finally?
    // FIXME: We end up applying these operations twice: here and in
    // EvolvePressure::finally

    Field3D P = GET_VALUE(Field3D, species["pressure"]);
    // Only clear parallel slices when not Fci
    if (!P.isFci()) {
      P.clearParallelSlices();
    }
    const Field3D Pfloor = floor(P, 0.0); // Restricted to never go below zero
    const Field3D T = get<Field3D>(species["temperature"]);
    const Field3D N = get<Field3D>(species["density"]);

    // Calculate ion collision times
    const Field3D tau = 1. / softFloor(nu, 1e-10);
    const BoutReal AA = get<BoutReal>(species["AA"]); // Atomic mass

    // Parallel heat conduction
    // Braginskii expression for parallel conduction
    // kappa ~ n * v_th^2 * tau
    //
    // Note: Coefficient is slightly different for electrons (3.16) and ions (3.9)
    kappa_par = kappa_coefficient * Pfloor * tau / AA;
    if (all_diagnose[name]) {
      all_kappa_par_unlimited[name] = copy(kappa_par);
    }

    if (kappa_limit_alpha > 0.0) {
      /*
       * Flux limiter, as used in SOLPS.
       *
       * Calculate the heat flux from Spitzer-Harm and flux limit
       *
       * Typical value of alpha ~ 0.2 for electrons
       *
       * R.Schneider et al. Contrib. Plasma Phys. 46, No. 1-2, 3 – 191 (2006)
       * DOI 10.1002/ctpp.200610001
       */

      // Spitzer-Harm heat flux
      const Field3D q_SH = kappa_par * Grad_par(T);
      // Free-streaming flux
      const Field3D q_fl = kappa_limit_alpha * N * T * sqrt(T / AA);

      // This results in a harmonic average of the heat fluxes
      kappa_par /= (1. + abs(q_SH / softFloor(q_fl, 1e-10)));

      if (all_diagnose[name]) {
        // Max kappa due to free-streaming flux limiter
        all_kappa_par_fluxlim_max[name] =
            softFloor(q_fl, 1e-10) / softFloor(Field3D(abs(Grad_par(T))), 1e-10);
      }
    }

    const BoutReal kappa_timescale_limit = all_kappa_timescale_limit[name];
    if (kappa_timescale_limit > 0.0) {
      // Limit conduction timescale, by default on closed field lines only.
      // This prevents "core flashes", oscillations due to
      // tiny corrugations in core Te due to solver tolerance
      // resulting in an extremely rapid conductive relaxation, which
      // then activates slope limiters and causes significant
      // nonlinearity and solver slowdowns.
      // 10ns for electrons should be below any physical conduction timescale.
      const bool timescale_limit_closed_only = all_timescale_limit_closed_only[name];
      const Coordinates* coord = mesh->getCoordinates();
      Field3D kappa_max{emptyFrom(kappa_par)};
      kappa_max = BoutNaN;
      BOUT_FOR(i, kappa_par.getRegion("RGN_NOBNDRY")) {
        if (timescale_limit_closed_only && !mesh->periodicY(i.x())) {
          continue;
        }
        const BoutReal dl = coord->dy()[i] * sqrt(coord->g_22()[i]);
        const BoutReal n = softFloor(N[i], 1e-10);
        kappa_max[i] = n * SQ(dl) / kappa_timescale_limit;
        kappa_par[i] /= 1. + kappa_par[i] / kappa_max[i];
      }
      if (all_diagnose[name]) {
        // Max kappa due to timescale flux limiter
        all_kappa_par_timelim_max[name] = kappa_max;
      }
    }

    // Values of kappa on cell boundaries are needed for fluxes. Not all collision
    // frequencies are valid in the guard cells (those set by reactions are only
    // calculated in the domain), so take the guard cells from the neighbouring
    // processors rather than from nu.
    mesh->communicate(kappa_par);

    // Fci does not work with mesh->iterateBndryLowerY(), so set the boundaries differently
    if (P.isFci()) {

      kappa_par.applyParallelBoundary("parallel_neumann_o1");

    } else {
      for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(kappa_par, r.ind, mesh->ystart, jz);
          auto im = i.ym();
          kappa_par[im] = kappa_par[i];
          if (mesh->ystart >= 2) {
            kappa_par[im.ym()] = kappa_par[i];
          }
        }
      }
      for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(kappa_par, r.ind, mesh->yend, jz);
          auto ip = i.yp();
          kappa_par[ip] = kappa_par[i];
          if (mesh->yend + 2 < mesh->LocalNy) {
            kappa_par[ip.yp()] = kappa_par[i];
          }
        }
      }
    }

    // Note: Flux through boundary turned off, because sheath heat flux
    // is calculated and removed separately
    set(species["kappa_par"], kappa_par);

    // Petsc can be used to calculate the divergence of the heat flux
    if (use_petsc_operator) {
#if BOUT_HAS_PETSC
      add(species["energy_source"], petsc_parallel.Div_par_K_Grad_par(kappa_par, T));
#endif
    } else {
      add(species["energy_source"],
          Div_par_K_Grad_par_mod(kappa_par, T, flow_ylow_conduction, false,
                                 conduction_method));
      add(species["energy_flow_ylow"], flow_ylow_conduction);
    }
    if (all_conduction_magnetic_flutter.at(name) and state.isSection("fields")
        and IS_SET(state["fields:Apar_flutter"])) {
      // Magnetic flutter term. The operator splits into 4 pieces:
      // Div(k b b.Grad(T)) = Div(k b0 b0.Grad(T)) + Div(k b0 db.Grad(T))
      //                    + Div(k db b0.Grad(T)) + Div(k db db.Grad(T))
      // The first term is already calculated above.
      // Here we add the terms containing db, omitting parallel flux through
      // physical target faces because sheath heat flux is removed separately.
      const Field3D Apar_flutter = get<Field3D>(state["fields"]["Apar_flutter"]);
      Field3D db_dot_T = bracket(T, Apar_flutter, BRACKET_ARAKAWA);
      Field3D b0_dot_T = Grad_par(T);
      mesh->communicate(db_dot_T, b0_dot_T);
      db_dot_T.applyBoundary("neumann");
      b0_dot_T.applyBoundary("neumann");
      add(species["energy_source"],
          centred_flutter_parallel_conduction(kappa_par * db_dot_T)
              - Div_n_g_bxGrad_f_B_XZ(kappa_par, db_dot_T + b0_dot_T, Apar_flutter));
    }
  }
}

void BraginskiiConduction::outputVars(Options& state) {
  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Tnorm = get<BoutReal>(state["Tnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto rho_s0 = get<BoutReal>(state["rho_s0"]);

  const BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

  for (const auto& [name, diagnose] : all_diagnose) {
    if (!diagnose) {
      continue;
    }
    const Field3D& kappa_par = all_kappa_par[name];
    const Field3D& nu = all_nu[name];
    const Field3D& flow_ylow_conduction = all_flow_ylow_conduction[name];
    set_with_attrs(state[std::string("kappa_par_") + name], kappa_par,
                   {{"time_dimension", "t"},
                    {"units", "W / m / eV"},
                    {"conversion", (Pnorm * Omega_ci * SQ(rho_s0)) / Tnorm},
                    {"long_name", name + " heat conduction coefficient"},
                    {"species", name},
                    {"source", "braginskii_conduction"}});

    set_with_attrs(state[std::string("K") + name + std::string("_cond")], nu,
                   {{"time_dimension", "t"},
                    {"units", "s^-1"},
                    {"conversion", Omega_ci},
                    {"long_name", "collision frequency for conduction"},
                    {"species", name},
                    {"source", "braginskii_conduction"}});

    set_with_attrs(state[fmt::format("ef{}_cond_ylow", name)], flow_ylow_conduction,
                   {{"time_dimension", "t"},
                    {"units", "W"},
                    {"conversion", rho_s0 * SQ(rho_s0) * Pnorm * Omega_ci},
                    {"standard_name", "power"},
                    {"long_name", name + " conduction through Y cell face."},
                    {"species", name},
                    {"source", "braginskii_conduction"}});

    set_with_attrs(state[fmt::format("kappa_par_{}_unlimited", name)],
                   all_kappa_par_unlimited[name],
                   {{"time_dimension", "t"},
                    {"units", "W / m / eV"},
                    {"conversion", (Pnorm * Omega_ci * SQ(rho_s0)) / Tnorm},
                    {"long_name", name + " heat conduction coefficient before limiters"},
                    {"species", name},
                    {"source", "braginskii_conduction"}});

    if (all_kappa_limit_alpha[name] > 0.0) {
      set_with_attrs(state[fmt::format("kappa_par_{}_fluxlim_max", name)],
                     all_kappa_par_fluxlim_max[name],
                     {{"time_dimension", "t"},
                      {"units", "W / m / eV"},
                      {"conversion", (Pnorm * Omega_ci * SQ(rho_s0)) / Tnorm},
                      {"long_name", name + " maximum kappa due to flux limitation"},
                      {"species", name},
                      {"source", "braginskii_conduction"}});
    }

    if (all_kappa_timescale_limit[name] > 0.0) {
      set_with_attrs(state[fmt::format("kappa_par_{}_timelim_max", name)],
                     all_kappa_par_timelim_max[name],
                     {{"time_dimension", "t"},
                      {"units", "W / m / eV"},
                      {"conversion", (Pnorm * Omega_ci * SQ(rho_s0)) / Tnorm},
                      {"long_name", name + " maximum kappa due to timescale limitation"},
                      {"species", name},
                      {"source", "braginskii_conduction"}});
    }
  }
}
