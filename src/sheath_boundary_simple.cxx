#include "../include/sheath_boundary_simple.hxx"
#include "../include/hermes_utils.hxx"
#include "component.hxx"
#include "guarded_options.hxx"
#include "permissions.hxx"

#include <bout/assert.hxx>
#include <bout/boundary_region.hxx>
#include <bout/boundary_region_iter.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/field.hxx>
#include <bout/field3d.hxx>
#include <bout/globals.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/sys/range.hxx>
#include <bout/utils.hxx>
#include <bout/yboundary_regions.hxx>

#include <algorithm>
#include <cmath>
#include <string>

#include <fmt/format.h>

using bout::globals::mesh;

namespace {
/// Limited free gradient of log of a quantity
/// This ensures that the guard cell values remain positive
/// while also ensuring that the quantity never increases
///
///  fm  fc | fp
///         ^ boundary
///
/// exp( 2*log(fc) - log(fm) )
BoutReal limitFree(BoutReal fm, BoutReal fc, hermes::SheathLimitMode mode) {
  if ((fm < fc) && (mode == hermes::SheathLimitMode::limit)) {
    return fc; // Neumann rather than increasing into boundary
  }
  if (fm < 1e-10) {
    return fc; // Low / no density condition
  }

  BoutReal fp = 0;
  switch (mode) {
  case hermes::SheathLimitMode::limit:
  case hermes::SheathLimitMode::exponential:
    fp = SQ(fc) / fm;
    break;
  case hermes::SheathLimitMode::linear:
    fp = (2.0 * fc) - fm;
    break;
  }

#if CHECKLEVEL >= 2
  if (!std::isfinite(fp)) {
    throw BoutException("SheathBoundary limitFree: {}, {} -> {}", fm, fc, fp);
  }
#endif

  return fp;
}

template <class T>
BoutReal limitFree(T point, const Field3D& f, hermes::SheathLimitMode mode) {
  if (point.valid() < 1) {
    return limitFree(point.current(f), point.current(f), mode);
  }
  return limitFree(point.prev(f), point.current(f), mode);
}

/// Calculate potential phi assuming zero current
Field3D calculate_phi(GuardedOptions& allspecies, const bout::boundary::YBoundary& ybndry,
                      const Field3D& Ne, const Field3D& Te, BoutReal Me, BoutReal Ge,
                      const Field3D& wall_potential,
                      hermes::SheathLimitMode density_boundary_mode,
                      hermes::SheathLimitMode temperature_boundary_mode,
                      BoutReal sheath_ion_polytropic) {

  // Need to sum  n_i Z_i C_i over all ion species
  //
  // To avoid looking up species for every grid point, this
  // loops over the boundaries once per species.
  Field3D ion_sum = 0.0;

  // Iterate through charged ion species
  for (auto& kv : allspecies.getChildren()) {
    const GuardedOptions species = kv.second;

    if ((kv.first == "e") or !species.isSet("charge")
        or (get<BoutReal>(species["charge"]) == 0.0)) {
      continue; // Skip electrons and non-charged ions
    }

    const Field3D Ni = getNoBoundary<Field3D>(species["density"]);
    const Field3D Ti = getNoBoundary<Field3D>(species["temperature"]);
    const BoutReal Mi = getNoBoundary<BoutReal>(species["AA"]);
    const BoutReal Zi = getNoBoundary<BoutReal>(species["charge"]);
    Field3D Vi = species.isSet("velocity")
                     ? toFieldAligned(getNoBoundary<Field3D>(species["velocity"]))
                     : zeroFrom(Ni);

    ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
      if (std::abs(point.offset()) == 1) {
        //const auto i = point.ind();

        // Free gradient of log density and temperature
        // This ensures that the guard cell values remain positive
        // exp( 2*log(N[i]) - log(N[ip]) )

        const BoutReal Ni_im = limitFree(point, Ni, density_boundary_mode);
        const BoutReal Ti_im = limitFree(point, Ti, temperature_boundary_mode);
        const BoutReal Te_im = limitFree(point, Te, temperature_boundary_mode);

        // Calculate sheath values at half-way points (cell edge)
        const BoutReal nisheath = 0.5 * (Ni_im + point.current(Ni));
        // electron temperature
        const BoutReal tesheath = floor(0.5 * (Te_im + point.current(Te)), 1e-5);
        // ion temperature
        const BoutReal tisheath = floor(0.5 * (Ti_im + point.current(Ti)), 1e-5);

        // Sound speed
        BoutReal C_i = sqrt((sheath_ion_polytropic * tisheath + Zi * tesheath) / Mi);
        BoutReal visheath = point.is_lower() ? std::min(point.current(Vi), -C_i)
                                             : std::max(point.current(Vi), C_i);

        point.current(ion_sum) += point.dir() * Zi * nisheath * visheath;
      }
    });
  }

  Field3D phi = emptyFrom(Ne);

  // ion_sum now contains the ion current, sum Z_i n_i C_i over all ion species
  // at mesh->ystart and mesh->yend indices
  ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
    const BoutReal Ne_im = limitFree(point, Ne, density_boundary_mode);
    const BoutReal Te_im = limitFree(point, Te, temperature_boundary_mode);

    // Calculate sheath values at half-way points (cell edge)
    const BoutReal nesheath = 0.5 * (Ne_im + point.current(Ne));
    const BoutReal tesheath = floor(0.5 * (Te_im + point.current(Te)), 1e-5);

    // Note: Floor on nesheath is the same as on ion_sum so that the ratio is
    // 1 when both go to zero (implying a flow velocity of 1).
    point.current(phi) =
        tesheath
        * log(sqrt(tesheath / (Me * TWOPI)) * (1. - Ge) * floor(nesheath, 1e-5)
              / floor(point.current(ion_sum), 1e-5));

    // Add bias potential
    point.current(phi) += point.current(wall_potential);
    // Constant into sheath
    point.prev(phi) = point.next(phi) = point.current(phi);
  });

  return phi;
}

} // namespace

SheathBoundarySimple::SheathBoundarySimple(const std::string& name, Options& alloptions,
                                           [[maybe_unused]] Solver* solver)
    : NamedComponent(name,
                     {
                         readIfSet("species:e:AA"),
                         writeBoundaryFinal("species:e:{e_boundary}"),
                         readWrite("species:e:energy_source"),
                         readWrite("species:e:energy_flow_ylow"),
                         writeBoundaryFinalIfSet("species:e:{e_optional}"),
                         writeBoundaryReadInteriorIfSet("species:e:pressure"),
                         readIfSet("species:{all_species}:charge"),
                         readOnly("species:{ions}:AA"),
                         readWrite("species:{ions}:energy_source"),
                         readWrite("species:{ions}:energy_flow_ylow"),
                         writeBoundaryFinal("species:{ions}:{ion_boundary}"),
                         writeBoundaryReadInteriorIfSet("species:{ions}:pressure"),
                         writeBoundaryFinalIfSet("species:{ions}:{ion_optional}"),
                     }),
      ybndry(bout::globals::mesh->getCoordinates()->getYBoundary(&alloptions[name])) {

  Options& options = alloptions[name];

  Ge = options["secondary_electron_coef"]
           .doc("Effective secondary electron emission coefficient")
           .withDefault(0.0);

  if ((Ge < 0.0) or (Ge > 1.0)) {
    throw BoutException("Secondary electron emission must be between 0 and 1 ({:e})", Ge);
  }

  sin_alpha = options["sin_alpha"]
                  .doc("Sin of the angle between magnetic field line and wall surface. "
                       "Should be between 0 and 1")
                  .withDefault(1.0);

  if ((sin_alpha < 0.0) or (sin_alpha > 1.0)) {
    throw BoutException("Range of sin_alpha must be between 0 and 1");
  }

  gamma_e = options["gamma_e"]
                .doc("Electron sheath heat transmission coefficient")
                .withDefault(3.5);

  gamma_i =
      options["gamma_i"].doc("Ion sheath heat transmission coefficient").withDefault(3.5);

  sheath_ion_polytropic = options["sheath_ion_polytropic"]
                              .doc("Ion polytropic coefficient in Bohm sound speed")
                              .withDefault(1.0);

  always_set_phi =
      options["always_set_phi"]
          .doc("Always set phi field? Default is to only modify if already set")
          .withDefault<bool>(false);

  const Options& units = alloptions["units"];
  const BoutReal Tnorm = units["eV"];

  // Read wall voltage, convert to normalised units
  wall_potential = options["wall_potential"]
                       .doc("Voltage of the wall [Volts]")
                       .withDefault(Field3D(0.0))
                   / Tnorm;
  // Convert to field aligned coordinates
  wall_potential = toFieldAligned(wall_potential);

  no_flow = options["no_flow"]
                .doc("Set zero particle flow, keeping energy flow")
                .withDefault<bool>(false);

  density_boundary_mode =
      options["density_boundary_mode"]
          .doc("BC mode: limit, exponential, linear")
          .withDefault<hermes::SheathLimitMode>(hermes::SheathLimitMode::exponential);

  pressure_boundary_mode =
      options["pressure_boundary_mode"]
          .doc("BC mode: limit, exponential, linear")
          .withDefault<hermes::SheathLimitMode>(hermes::SheathLimitMode::exponential);

  temperature_boundary_mode =
      options["temperature_boundary_mode"]
          .doc("BC mode: limit, exponential, linear")
          .withDefault<hermes::SheathLimitMode>(hermes::SheathLimitMode::exponential);

  diagnose = options["diagnose"]
                 .doc("Save additional output diagnostics")
                 .withDefault<bool>(false);

  substitutePermissions("e_boundary", {"density", "temperature"});
  substitutePermissions("e_optional", {"velocity", "momentum"});
  substitutePermissions("ion_boundary", {"density", "temperature"});
  substitutePermissions("ion_optional", {"velocity", "momentum"});
  setPermissions(always_set_phi ? writeBoundaryReadInteriorIfSet("fields:phi")
                                : writeBoundaryIfSet("fields:phi"));
}

void SheathBoundarySimple::transform_impl(GuardedOptions& state) {

  GuardedOptions allspecies = state["species"];
  const GuardedOptions electrons = allspecies["e"];

  // Need electron properties
  // Not const because boundary conditions will be set
  Field3D Ne =
      toFieldAligned(Field3D(floor(GET_NOBOUNDARY(Field3D, electrons["density"]), 0.0)));
  Field3D Te = toFieldAligned(GET_NOBOUNDARY(Field3D, electrons["temperature"]));
  Field3D Pe = IS_SET_NOBOUNDARY(electrons["pressure"])
                   ? toFieldAligned(getNoBoundary<Field3D>(electrons["pressure"]))
                   : Te * Ne;

  // Mass, normalised to proton mass
  const BoutReal Me =
      IS_SET(electrons["AA"]) ? get<BoutReal>(electrons["AA"]) : SI::Me / SI::Mp;

  // This is for applying boundary conditions
  Field3D Ve = IS_SET_NOBOUNDARY(electrons["velocity"])
                   ? toFieldAligned(getNoBoundary<Field3D>(electrons["velocity"]))
                   : zeroFrom(Ne);

  Field3D NVe = IS_SET_NOBOUNDARY(electrons["momentum"])
                    ? toFieldAligned(getNoBoundary<Field3D>(electrons["momentum"]))
                    : zeroFrom(Ne);

  Coordinates* coord = mesh->getCoordinates();

  //////////////////////////////////////////////////////////////////
  // Electrostatic potential
  // If phi is set, use free boundary condition
  // If phi not set, calculate assuming zero current
  Field3D phi = IS_SET_NOBOUNDARY(state["fields"]["phi"])
                    ? toFieldAligned(getNoBoundary<Field3D>(state["fields"]["phi"]))
                    : calculate_phi(allspecies, ybndry, Ne, Te, Me, Ge, wall_potential,
                                    density_boundary_mode, temperature_boundary_mode,
                                    sheath_ion_polytropic);

  // Field to capture total sheath heat flux for diagnostics
  Field3D electron_sheath_power_ylow = zeroFrom(Ne);

  //////////////////////////////////////////////////////////////////
  // Electrons

  Field3D electron_energy_source =
      electrons.isSet("energy_source")
          ? toFieldAligned(getNonFinal<Field3D>(electrons["energy_source"]))
          : zeroFrom(Ne);

  hflux_e = zeroFrom(electron_energy_source); // sheath heat flux for diagnostics

  // Cross-sectional area in XZ plane and cell volume.
  // Would be nice to cache these
  auto da_dv_m = emptyFrom(coord->J()); // [m^-1]
  auto da_dv_p = emptyFrom(coord->J()); // [m^-1]
  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      auto i = indexAt(Ne, r.ind, mesh->ystart, jz);
      da_dv_m[i] = coord->cell_area_ylow()[i] / coord->cell_volume()[i];
    }
  }

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      auto i = indexAt(Ne, r.ind, mesh->yend, jz);
      da_dv_p[i] = coord->cell_area_yhigh()[i] / coord->cell_volume()[i];
    }
  }

  ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
    // Free gradient of log electron density and temperature
    // Limited so that the values don't increase into the sheath
    // This ensures that the guard cell values remain positive
    // exp( 2*log(N[i]) - log(N[ip]) )

    point.next(Ne) = limitFree(point, Ne, density_boundary_mode);
    point.next(Te) = limitFree(point, Te, temperature_boundary_mode);
    point.next(Pe) = limitFree(point, Pe, pressure_boundary_mode);

    // Free boundary potential linearly extrapolated
    point.next(phi) = limitFree(point, phi, hermes::SheathLimitMode::linear);

    const BoutReal nesheath = 0.5 * (point.next(Ne) + point.current(Ne));
    const BoutReal tesheath =
        0.5 * (point.next(Te) + point.current(Te)); // electron temperature
    const BoutReal phi_wall = point.current(wall_potential);
    // Electron saturation at phi = phi_wall
    const BoutReal phisheath =
        floor(0.5 * (point.next(phi) + point.current(phi)), phi_wall);

    // Electron velocity into sheath (< 0)
    // Equal to Bohm for single ions and no currents
    const BoutReal vesheath = point.dir() * sqrt(tesheath / (TWOPI * Me)) * (1. - Ge)
                              * exp(-(phisheath - phi_wall) / floor(tesheath, 1e-5));

    const BoutReal vesheath_flow = no_flow ? 0.0 : vesheath;

    // Heat flux. Note: Here this is negative because vesheath < 0
    const BoutReal q = (gamma_e * tesheath * nesheath * vesheath)
                       // Take into account the flow of energy due to fluid flow
                       // This is additional energy flux through the sheath
                       - (((2.5 * tesheath) + (0.5 * Me * SQ(vesheath_flow))) * nesheath
                          * vesheath_flow);

    point.next(Ve) = 2 * vesheath_flow - point.current(Ve);
    point.next(NVe) = 2 * Me * nesheath * vesheath_flow - point.current(NVe);

    // Cross-sectional area in XZ plane and cell volume
    const auto& da = point.current(point.is_lower() ? coord->cell_area_ylow()
                                                    : coord->cell_area_yhigh());
    const auto& da_dv = point.current(point.is_lower() ? da_dv_m : da_dv_p);

    // Get power and energy source
    const BoutReal heatflow = q * da;                                      // [W]
    const BoutReal power = heatflow / point.current(coord->cell_volume()); // [Wm^-3]
    point.current(electron_energy_source) -= point.dir() * power;

    // Total heat flux for diagnostic purposes
    const BoutReal q_no_flow = gamma_e * tesheath * nesheath * vesheath_flow; // [Wm^-2]
    point.current(hflux_e) -= point.dir() * q_no_flow * da_dv;                // [Wm^-3]
    // lower Y: sheath boundary power placed in final domain cell
    // upper Y: sheath boundary power placed in ylow side of inner guard cell
    const auto i_power = point.is_lower() ? 1 : 0;
    point.at(electron_sheath_power_ylow, i_power) += heatflow; // [W]
  });

  set(diagnostics["e"]["energy_source"], hflux_e);

  // Set electron density and temperature, now with boundary conditions
  // Note: Clear parallel slices because they do not contain boundary conditions.
  Ne.clearParallelSlices();
  Te.clearParallelSlices();
  Pe.clearParallelSlices();
  setBoundary(electrons["density"], fromFieldAligned(Ne));
  setBoundary(electrons["temperature"], fromFieldAligned(Te));
  setBoundary(electrons["pressure"], fromFieldAligned(Pe));

  // Set energy source (negative in cell next to sheath)
  // Note: electron_energy_source includes any sources previously set in other components
  set(electrons["energy_source"], fromFieldAligned(electron_energy_source));

  // Add the total sheath power flux to the tracker of y power flows
  // WARNING: this is only the additional source and is missing advection
  add(electrons["energy_flow_ylow"], fromFieldAligned(electron_sheath_power_ylow));

  if (IS_SET_NOBOUNDARY(electrons["velocity"])) {
    Ve.clearParallelSlices();
    setBoundary(electrons["velocity"], fromFieldAligned(Ve));
  }
  if (IS_SET_NOBOUNDARY(electrons["momentum"])) {
    NVe.clearParallelSlices();
    setBoundary(electrons["momentum"], fromFieldAligned(NVe));
  }

  if (always_set_phi or (state.isSection("fields") and state["fields"].isSet("phi"))) {
    // Set the potential, including boundary conditions
    phi.clearParallelSlices();
    setBoundary(state["fields"]["phi"], fromFieldAligned(phi));
  }

  //////////////////////////////////////////////////////////////////
  // Iterate through all ions
  for (auto& kv : allspecies.getChildren()) {
    if (kv.first == "e") {
      continue; // Skip electrons
    }

    const GuardedOptions species = allspecies[kv.first]; // Note: Need non-const

    // Ion charge
    const BoutReal Zi = species.isSet("charge") ? get<BoutReal>(species["charge"]) : 0.0;

    if (Zi == 0.0) {
      continue; // Neutral -> skip
    }

    // Characteristics of this species
    const BoutReal Mi = get<BoutReal>(species["AA"]);

    // Density and temperature boundary conditions will be imposed (free)
    Field3D Ni =
        toFieldAligned(Field3D(floor(getNoBoundary<Field3D>(species["density"]), 0.0)));
    Field3D Ti = toFieldAligned(getNoBoundary<Field3D>(species["temperature"]));
    Field3D Pi = species.isSet("pressure")
                     ? toFieldAligned(getNoBoundary<Field3D>(species["pressure"]))
                     : Ni * Ti;

    // Get the velocity and momentum
    // These will be modified at the boundaries
    // and then put back into the state
    Field3D Vi = species.isSet("velocity")
                     ? toFieldAligned(getNoBoundary<Field3D>(species["velocity"]))
                     : zeroFrom(Ni);
    Field3D NVi = species.isSet("momentum")
                      ? toFieldAligned(getNoBoundary<Field3D>(species["momentum"]))
                      : Mi * Ni * Vi;

    // Energy source will be modified in the domain
    Field3D energy_source =
        species.isSet("energy_source")
            ? toFieldAligned(getNonFinal<Field3D>(species["energy_source"]))
            : zeroFrom(Ni);

    // Initialise sheath ion heat flux. This will be created for each species
    // saved in diagnostics struct and then destroyed and re-created for next species
    Field3D hflux_i = zeroFrom(energy_source);
    Field3D particle_source = zeroFrom(energy_source);
    // Field to capture total sheath heat flux for diagnostics
    Field3D ion_sheath_power_ylow = zeroFrom(Ne);

    ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
      // Free gradient of log electron density and temperature
      // This ensures that the guard cell values remain positive
      // exp( 2*log(N[i]) - log(N[ip]) )
      point.next(Ni) = limitFree(point, Ni, density_boundary_mode);
      point.next(Ti) = limitFree(point, Ti, temperature_boundary_mode);
      point.next(Pi) = limitFree(point, Pi, pressure_boundary_mode);

      // Calculate sheath values at half-way points (cell edge)
      const BoutReal nisheath = 0.5 * (point.next(Ni) + point.current(Ni));
      // electron temperature
      const BoutReal tesheath = floor(0.5 * (point.next(Te) + point.current(Te)), 1e-5);
      // ion temperature
      const BoutReal tisheath = floor(0.5 * (point.next(Ti) + point.current(Ti)), 1e-5);

      // Ion speed into sheath
      const BoutReal C_i =
          sqrt(((sheath_ion_polytropic * tisheath) + (Zi * tesheath)) / Mi);

      // Negative -> into sheath
      const BoutReal visheath = point.is_lower() ? std::min(point.current(Vi), -C_i)
                                                 : std::max(point.current(Vi), C_i);
      const BoutReal visheath_flow = no_flow ? 0.0 : visheath;

      // Note: Here this is negative because visheath < 0
      const BoutReal q = (gamma_i * tisheath * nisheath * visheath)
                         // Take into account the flow of energy due to fluid flow
                         // This is additional energy flux through the sheath
                         - (((2.5 * tisheath) + (0.5 * Mi * SQ(visheath_flow))) * nisheath
                            * visheath_flow);

      // Set boundary conditions on flows
      point.next(Vi) = 2. * visheath_flow - point.current(Vi);
      point.next(NVi) = 2. * Mi * nisheath * visheath_flow - point.current(NVi);

      // Cross-sectional area in XZ plane and cell volume
      const auto& da = point.current(point.is_lower() ? coord->cell_area_ylow()
                                                      : coord->cell_area_yhigh());
      const auto& da_dv = point.current(point.is_lower() ? da_dv_m : da_dv_p);

      // Get power and energy source
      const BoutReal heatflow = q * da;                                      // [W]
      const BoutReal power = heatflow / point.current(coord->cell_volume()); // [Wm^-3]
      ASSERT2(std::isfinite(power));
      point.current(energy_source) -= point.dir() * power;
      // Diagnostics only
      point.current(particle_source) -=
          point.dir() * nisheath * visheath_flow * da_dv; // [m^-3s^-1]

      // Total heat flux for diagnostic purposes
      const BoutReal q_no_flow = gamma_i * tisheath * nisheath * visheath_flow; // [Wm^-2]
      point.current(hflux_i) -= point.dir() * q_no_flow * da_dv;                // [Wm^-3]
      // lower Y: sheath boundary power placed in final domain cell
      // upper Y: sheath boundary power placed in ylow side of inner guard cell
      const auto i_power = point.is_lower() ? 1 : 0;
      point.at(ion_sheath_power_ylow, i_power) += heatflow;
    });

    // Finished boundary conditions for this species
    // Put the modified fields back into the state.

    Ni.clearParallelSlices();
    Ti.clearParallelSlices();
    Pi.clearParallelSlices();
    setBoundary(species["density"], fromFieldAligned(Ni));
    setBoundary(species["temperature"], fromFieldAligned(Ti));
    setBoundary(species["pressure"], fromFieldAligned(Pi));

    if (species.isSet("velocity")) {
      Vi.clearParallelSlices();
      setBoundary(species["velocity"], fromFieldAligned(Vi));
    }

    if (species.isSet("momentum")) {
      NVi.clearParallelSlices();
      setBoundary(species["momentum"], fromFieldAligned(NVi));
    }

    // Additional loss of energy through sheath
    // Note: energy_source already includes previously set values
    set(species["energy_source"], fromFieldAligned(energy_source));

    // Add the total sheath power flux to the tracker of y power flows
    add(species["energy_flow_ylow"], fromFieldAligned(ion_sheath_power_ylow));

    set(diagnostics[kv.first]["energy_source"], hflux_i);
    set(diagnostics[kv.first]["particle_source"], particle_source);
  }
}

void SheathBoundarySimple::outputVars(Options& state) {
  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto Tnorm = get<BoutReal>(state["Tnorm"]);
  const BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

  if (diagnose) {
    /// Iterate through the first species in each collision pair
    for (const auto& [species_name, section] : diagnostics.getChildren()) {
      set_with_attrs(state[fmt::format("E{}_sheath", species_name)],
                     getNonFinal<Field3D>(section["energy_source"]),
                     {{"time_dimension", "t"},
                      {"units", "W / m^3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"standard_name", "energy source"},
                      {"long_name", species_name + " sheath energy source"},
                      {"source", "sheath_boundary_simple"}});

      if (species_name != "e") {
        set_with_attrs(state[fmt::format("S{}_sheath", species_name)],
                       getNonFinal<Field3D>(section["particle_source"]),
                       {{"time_dimension", "t"},
                        {"units", "m^-3 s^-1"},
                        {"conversion", Nnorm * Omega_ci},
                        {"standard_name", "particle source"},
                        {"long_name", species_name + " sheath particle source"},
                        {"source", "sheath_boundary_simple"}});
      }
    }
  }
}
