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
#include <vector>

#if __cpp_lib_unreachable >= 202202L
// C++23
#include <utility>
#define HERMES_UNREACHABLE std::unreachable()
#else
#include <stdexcept>
#define HERMES_UNREACHABLE throw std::logic_error("unreachable")
#endif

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

/// Smooth maximum of the sound speed C_i and the end-cell speed u towards the wall,
/// (C_i + u + sqrt((C_i - u)^2 + w^2)) / 2 with w = smoothing C_i; never below max(C_i, u)
BoutReal bohmSpeed(BoutReal C_i, BoutReal u, BoutReal smoothing) {
  const BoutReal w = smoothing * C_i;
  return 0.5 * (C_i + u + std::sqrt(SQ(C_i - u) + SQ(w)));
}

/// d(guard velocity)/d(end-cell velocity) for V_guard = 2 v_sheath - V at frozen C_i:
/// -1 well below the sound speed, +1 well above
BoutReal bohmClosure(BoutReal C_i, BoutReal u, BoutReal smoothing) {
  const BoutReal d = std::sqrt(SQ(C_i - u) + SQ(smoothing * C_i));
  return d > 0.0 ? (u - C_i) / d : 0.0;
}
} // namespace

Field3D SheathBoundaryBase::calculate_phi_simple(GuardedOptions& allspecies,
                                                 const Field3D& Ne, const Field3D& Te,
                                                 BoutReal Me) const {

  // Need to sum  n_i Z_i C_i over all ion species
  //
  // To avoid looking up species for every grid point, this
  // loops over the boundaries once per species.
  Field3D ion_sum = 0.0;

  // Iterate through charged ion species
  for (const auto& [name, species] : allspecies.getChildren()) {
    if ((name == "e") or !species.isSet("charge")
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

Field3D SheathBoundaryBase::calculate_phi_Tskhakaya(GuardedOptions& allspecies,
                                                    const Field3D& Ne, const Field3D& Te,
                                                    BoutReal Me) const {

  struct IonBoundaryInfo {
    Field3D density;
    Field3D temperature;
    Field3D velocity;
    BoutReal mass;
    BoutReal charge;
    BoutReal adiabatic;
  };

  std::vector<IonBoundaryInfo> ion_species;

  // Sum the positive outgoing ion charge flux divided by electron density:
  // s_i * Z_i * sin(alpha) * |V_i,sheath|
  //
  // To avoid looking up species for every grid point, this
  // loops over the boundaries once per species.
  Field3D ion_sum{zeroFrom(Ne)};

  // Iterate through charged ion species
  for (const auto& [name, species] : allspecies.getChildren()) {
    if ((name == "e") or !IS_SET(species["charge"])
        or (get<BoutReal>(species["charge"]) == 0.0)) {
      continue; // Skip electrons and non-charged ions
    }

    const Field3D Ni =
        toFieldAligned(Field3D(floor(GET_NOBOUNDARY(Field3D, species["density"]), 0.0)));
    const Field3D Ti = toFieldAligned(GET_NOBOUNDARY(Field3D, species["temperature"]));
    const Field3D Vi = species.isSet("velocity")
                           ? toFieldAligned(getNoBoundary<Field3D>(species["velocity"]))
                           : zeroFrom(Ni);
    const BoutReal Mi = GET_NOBOUNDARY(BoutReal, species["AA"]);
    const BoutReal Zi = GET_NOBOUNDARY(BoutReal, species["charge"]);

    const BoutReal adiabatic = IS_SET(species["adiabatic"])
                                   ? get<BoutReal>(species["adiabatic"])
                                   : 5. / 3; // Ratio of specific heats (ideal gas)

    if (ion_ee_gamma_max > 0.0) {
      ion_species.push_back({Ni, Ti, Vi, Mi, Zi, adiabatic});
    }

    ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
      const BoutReal Ne_c = point.current(Ne);
      const BoutReal Ni_c = point.current(Ni);
      const BoutReal Ne_m = point.prev(Ne);
      const BoutReal Ni_m = point.prev(Ni);

      // Free boundary extrapolate ion concentration
      // Limit range to [0,1]
      BoutReal s_i = std::clamp(0.5 * ((3. * Ni_c / Ne_c) - (Ni_m / Ne_m)), 0.0, 1.0);

      if (!std::isfinite(s_i)) {
        s_i = 1.0;
      }
      const BoutReal te = point.current(Te);
      const BoutReal ti = point.current(Ti);

      // Equation (9) in Tskhakaya 2005
      BoutReal grad_ne = -point.dir() * (Ne_m - Ne_c);
      BoutReal grad_ni = -point.dir() * (Ni_m - Ni_c);

      // Note: Needed to get past initial conditions, perhaps transients
      // but this shouldn't happen in steady state
      // Note: Factor of 2 to be consistent with later calculation
      if (std::abs(grad_ni) < 2e-3) {
        grad_ni = grad_ne = 2e-3; // Remove kinetic correction term
      }

      // Limit for e.g. Ni zero gradient
      const BoutReal C_i_sq = std::clamp(
          ((adiabatic * ti) + (Zi * s_i * te * grad_ne / grad_ni)) / Mi, 0., 100.);

      // Note: Vzi = C_i * sin(α)
      point.current(ion_sum) += s_i * Zi * point.prev(sin_alpha) * sqrt(C_i_sq);
    });
  }

  Field3D phi = emptyFrom(Ne); // So phi is field aligned

  // ion_sum now contains  sum  s_i Z_i C_i over all ion species
  // at mesh->ystart and mesh->yend indices
  ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
    if (point.current(Te) <= 0.0) {
      point.current(phi) = 0.0;
    } else {
      const BoutReal v_te = sqrt(point.current(Te) / (Me * TWOPI));
      const BoutReal prefactor = v_te * (1. - Ge);

      // Solve for sheath drop Δφ = φ - φ_wall, with optional ion-induced SEE:
      //   (1-Ge) v_te exp(-Δφ/Te) = ion_sum + Σ_i [γ_i(E_i(Δφ)) Γ_i/n_e]
      BoutReal delta_phi = point.current(Te) * log(prefactor / point.current(ion_sum));

      if (ion_ee_gamma_max > 0.0) {
        BoutReal delta_phi_guess = delta_phi;
        constexpr int max_iter = 20;
        constexpr BoutReal relax = 0.5;

        for (int iter = 0; iter < max_iter; ++iter) {
          BoutReal ion_emission_sum = 0.0;

          for (const auto& ion : ion_species) {
            const BoutReal te = point.current(Te);
            const BoutReal ti = point.current(ion.temperature);
            const BoutReal mi = ion.mass;
            const BoutReal zi = ion.charge;
            const BoutReal ad = ion.adiabatic;

            BoutReal s_i =
                std::clamp(0.5
                               * (3. * point.current(ion.density) / point.current(Ne)
                                  - point.prev(ion.density) / point.prev(Ne)),
                           0.0, 1.0);
            if (!std::isfinite(s_i)) {
              s_i = 1.0;
            }

            BoutReal grad_ne = point.prev(Ne) - point.current(Ne);
            BoutReal grad_ni = point.prev(ion.density) - point.current(ion.density);

            // Keep consistent with the ion_sum construction above
            if (fabs(grad_ni) < 2e-3) {
              grad_ni = grad_ne = 2e-3;
            }

            const BoutReal C_i_sq = std::clamp(
                ((ad * ti) + (zi * s_i * te * grad_ne / grad_ni)) / mi, 0., 100.);

            // Negative velocity is outward through the lower-Y sheath
            const BoutReal visheath =
                lowerSheathVelocity(sqrt(C_i_sq), point.current(ion.velocity));

            // Positive magnitude of the outgoing ion particle flux divided by ne
            const BoutReal ion_flux_over_ne = -s_i * point.prev(sin_alpha) * visheath;

            const BoutReal ion_energy =
                (0.5 * (ti + (mi * SQ(visheath)))) + (zi * delta_phi_guess);

            ion_emission_sum +=
                ionSecondaryElectronEmissionGamma(ion_energy) * ion_flux_over_ne;
          }

          const BoutReal denom = point.current(ion_sum) + ion_emission_sum;
          if (!(denom > 0.0) || !std::isfinite(denom)) {
            break;
          }

          const BoutReal delta_phi_new = point.current(Te) * log(prefactor / denom);
          if (!std::isfinite(delta_phi_new)) {
            break;
          }

          const BoutReal err = fabs(delta_phi_new - delta_phi_guess);
          const BoutReal scale = 1.0 + fabs(delta_phi_guess);
          delta_phi_guess = ((1. - relax) * delta_phi_guess) + (relax * delta_phi_new);

          if (err < 1e-10 * scale) {
            break;
          }
        }

        delta_phi = delta_phi_guess;
      }

      point.current(phi) = delta_phi;
    }

    // Add bias potential
    point.current(phi) += point.current(wall_potential);
    // Constant into sheath
    point.prev(phi) = point.next(phi) = point.current(phi);
  });

  return phi;
}

/// If phi is set, use free boundary condition;
/// If phi not set, calculate assuming zero current, according to sheath kind
Field3D SheathBoundaryBase::init_phi(GuardedOptions& state, GuardedOptions& allspecies,
                                     const Field3D& Ne, const Field3D& Te,
                                     BoutReal Me) const {

  if (IS_SET_NOBOUNDARY(state["fields"]["phi"])) {
    return toFieldAligned(getNoBoundary<Field3D>(state["fields"]["phi"]));
  }

  switch (kind) {
  case hermes::SheathKind::normal:
    return calculate_phi_Tskhakaya(allspecies, Ne, Te, Me);
  case hermes::SheathKind::simple:
    return calculate_phi_simple(allspecies, Ne, Te, Me);
  case hermes::SheathKind::insulating:
    // No model for potential for this case, but return something to
    // avoid duplicated checks later
    return 0.0;
  };

  // Shouldn't reach here!
  HERMES_UNREACHABLE;
}

BoutReal SheathBoundaryBase::lowerSheathVelocity(BoutReal C_i, BoutReal V) const {
  if (bohm_smoothing > 0.0) {
    return -bohmSpeed(C_i, -V, bohm_smoothing);
  }
  return std::min(-C_i, V);
}

BoutReal SheathBoundaryBase::upperSheathVelocity(BoutReal C_i, BoutReal V) const {
  if (bohm_smoothing > 0.0) {
    return bohmSpeed(C_i, V, bohm_smoothing);
  }
  return std::max(C_i, V);
}

BoutReal
SheathBoundaryBase::ionSecondaryElectronEmissionGamma(BoutReal ion_energy) const {
  if (ion_ee_gamma_max < 0.0) {
    return 0.0;
  }
  if (ion_energy <= 0.0) {
    return 0.0;
  }

  return 0.5 * (1. + tanh((ion_energy - ion_ee_E_th) / (0.3 * ion_ee_E_th)))
         * ion_ee_gamma_max * std::pow(ion_energy / ion_ee_E_max, ion_ee_p)
         * std::exp(ion_ee_p * (1. - (ion_energy / ion_ee_E_max)));
}
SheathBoundaryBase::SheathBoundaryBase(const std::string& name, Options& alloptions,
                                       hermes::SheathKind kind)
    : NamedComponent(name,
                     {
                         readIfSet("species:e:AA"),
                         readIfSet("species:e:{e_whole_domain}"),
                         readIfSet("species:{all_species}:charge"),
                         readIfSet("species:{ions}:adiabatic"),
                         readOnly("species:{ions}:AA"),
                         readWrite("species:e:energy_flow_ylow"),
                         readWrite("species:e:energy_source"),
                         readWrite("species:{ions}:energy_flow_ylow"),
                         readWrite("species:{ions}:energy_source"),
                         writeBoundaryFinal("species:e:{e_boundary}"),
                         writeBoundaryFinal("species:{ions}:{ion_boundary}"),
                         writeBoundaryFinalIfSet("species:e:{e_optional}"),
                         writeBoundaryFinalIfSet("species:{ions}:{ion_optional}"),
                         writeBoundaryReadInteriorIfSet("species:e:pressure"),
                         writeBoundaryReadInteriorIfSet("species:{ions}:pressure"),
                     }),
      kind(kind),
      ybndry(bout::globals::mesh->getCoordinates()->getYBoundary(&alloptions[name])) {

  Options& options = alloptions[name];
  const Options& units = alloptions["units"];
  const BoutReal Tnorm = units["eV"];

  Ge = options["secondary_electron_coef"]
           .doc("Effective secondary electron emission coefficient")
           .withDefault(0.0);

  if ((Ge < 0.0) or (Ge > 1.0)) {
    throw BoutException("Secondary electron emission must be between 0 and 1 ({:e})", Ge);
  }

  ion_ee_gamma_max = options["ion_ee_gamma_max"]
                         .doc("Maximum ion induced secondary electron emission "
                              "coefficient. < 0 means off")
                         .withDefault(-1.0);
  ion_ee_E_th =
      options["ion_ee_E_th"]
          .doc("Energy threshold [eV] for ion induced secondary electron emission")
          .withDefault(50.0)
      / Tnorm;
  ion_ee_E_max =
      options["ion_ee_E_max"]
          .doc("Energy of maximum ion induced secondary electron emission [eV]")
          .withDefault(5e3)
      / Tnorm;

  ion_ee_p = options["ion_ee_p"]
                 .doc("Shape factor for ion induced secondary electron emission")
                 .withDefault(1.0);

  sin_alpha = options["sin_alpha"]
                  .doc("Sin of the angle between magnetic field line and wall surface. "
                       "Should be between 0 and 1")
                  .withDefault(Field3D(1.0));

  if ((min(sin_alpha) < 0.0) or (max(sin_alpha) > 1.0)) {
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

  bohm_smoothing = options["bohm_smoothing"]
                       .doc("Smooth the Bohm condition |V_i| >= C_i over a width "
                            "bohm_smoothing * C_i (0 = sharp)")
                       .withDefault(0.0);
  if (bohm_smoothing < 0.0) {
    throw BoutException("sheath_boundary:bohm_smoothing must not be negative");
  }
  if (bohm_smoothing > 0.0) {
    // d(guard velocity) / d(end-cell velocity), for the viscosity preconditioner
    setPermissions(readWrite("species:{ions}:sheath_velocity_closure"));
  }

  // Read wall voltage, convert to normalised units
  wall_potential = options["wall_potential"]
                       .doc("Voltage of the wall [Volts]")
                       .withDefault(Field3D(0.0))
                   / Tnorm;
  // Convert to field aligned coordinates
  wall_potential = toFieldAligned(wall_potential);
  // Note: wall potential at the last cell before the boundary is used,
  // not the value at the boundary half-way between cells. This is due
  // to how twist-shift boundary conditions and non-aligned inputs are
  // treated; using the cell boundary gives incorrect results.

  floor_potential = options["floor_potential"]
                        .doc("Apply a floor to wall potential when calculating Ve?")
                        .withDefault<bool>(true);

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

  substitutePermissions("e_whole_domain", {"AA", "adiabatic"});
  substitutePermissions("e_boundary", {"density", "temperature"});
  substitutePermissions("e_optional", {"velocity", "momentum"});
  substitutePermissions("ion_boundary", {"density", "temperature"});
  substitutePermissions("ion_optional", {"velocity", "momentum"});
  setPermissions(always_set_phi ? writeBoundaryReadInteriorIfSet("fields:phi")
                                : writeBoundaryIfSet("fields:phi"));
}

void SheathBoundaryBase::transform_impl(GuardedOptions& state) {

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

  // Ratio of specific heats
  const BoutReal electron_adiabatic =
      (kind == hermes::SheathKind::normal and IS_SET(electrons["adiabatic"]))
          ? get<BoutReal>(electrons["adiabatic"])
          : 5. / 3;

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
  Field3D phi = init_phi(state, allspecies, Ne, Te, Me);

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

    if (kind == hermes::SheathKind::insulating) {
      // Set zero flow through boundary
      // This will be modified when iterating over the ions
      point.next(Ve) = -point.current(Ve);
      point.next(NVe) = -point.current(NVe);
      return;
    }

    const BoutReal nesheath = 0.5 * (point.next(Ne) + point.current(Ne));
    const BoutReal tesheath =
        0.5 * (point.next(Te) + point.current(Te)); // electron temperature
    const BoutReal phi_wall = point.current(wall_potential);
    // Electron saturation at phi = phi_wall
    const BoutReal _potential = 0.5 * (point.next(phi) + point.current(phi));
    const BoutReal phisheath = floor_potential ? floor(_potential, phi_wall) : _potential;

    // Electron velocity into sheath (< 0)
    // Equal to Bohm for single ions and no currents
    // ***********************************************
    // FIXME: simple boundary has floor(tesheath, 1e-5)
    //        normal boundary has (tesheath < 1e-10) ? 0.0 : ...
    // which to use here?
    const BoutReal vesheath =
        (tesheath < 1e-10) ? 0.0
                           : point.dir() * sqrt(tesheath / (TWOPI * Me)) * (1. - Ge)
                                 * exp(-(phisheath - phi_wall) / floor(tesheath, 1e-5));

    const BoutReal vesheath_flow = no_flow ? 0.0 : vesheath;

    // Electron sheath heat transmission: either user-set or from model
    const BoutReal _gamma_e = [&]() {
      switch (kind) {
      case hermes::SheathKind::simple:
        return gamma_e;
      case hermes::SheathKind::normal:
        return floor((2 / (1. - Ge)) + ((phisheath - phi_wall) / floor(tesheath, 1e-5)),
                     0.0);
      case hermes::SheathKind::insulating:
        HERMES_UNREACHABLE;
      }
      HERMES_UNREACHABLE;
    }();

    const BoutReal adiabatic = -1 - (1 / (electron_adiabatic - 1));

    // Heat flux. Note: Here this is negative because vesheath < 0
    const BoutReal _q = (_gamma_e * tesheath * nesheath * vesheath)
                        // Take into account the flow of energy due to fluid flow
                        // This is additional energy flux through the sheath
                        + (((adiabatic * tesheath) - (0.5 * Me * SQ(vesheath_flow)))
                           * nesheath * vesheath_flow);

    const BoutReal q = point.is_lower() ? std::min(_q, 0.0) : std::max(_q, 0.0);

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
    const BoutReal q_no_flow = _gamma_e * tesheath * nesheath * vesheath_flow; // [Wm^-2]
    point.current(hflux_e) -= point.dir() * q_no_flow * da_dv;                 // [Wm^-3]
    // lower Y: sheath boundary power placed in final domain cell
    // upper Y: sheath boundary power placed in ylow side of inner guard cell
    const auto i_power = point.is_lower() ? 1 : 0;
    point.at(electron_sheath_power_ylow, i_power) += heatflow; // [W]
  });

  // Set electron density and temperature, now with boundary conditions
  // Note: Clear parallel slices because they do not contain boundary conditions.
  Ne.clearParallelSlices();
  Te.clearParallelSlices();
  Pe.clearParallelSlices();
  setBoundary(electrons["density"], fromFieldAligned(Ne));
  setBoundary(electrons["temperature"], fromFieldAligned(Te));
  setBoundary(electrons["pressure"], fromFieldAligned(Pe));

  // Insulating BCs set these _after_ calculating ion flows
  if (kind != hermes::SheathKind::insulating) {
    set(diagnostics["e"]["energy_source"], hflux_e);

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

    GuardedOptions species = allspecies[kv.first]; // Note: Need non-const

    // Ion charge
    const BoutReal Zi = species.isSet("charge") ? get<BoutReal>(species["charge"]) : 0.0;

    if (Zi == 0.0) {
      continue; // Neutral -> skip
    }

    // Characteristics of this species
    const BoutReal Mi = get<BoutReal>(species["AA"]);
    // Ratio of specific heats (ideal gas)
    const BoutReal adiabatic =
        IS_SET(species["adiabatic"]) ? get<BoutReal>(species["adiabatic"]) : 5. / 3;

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

    // Smooth Bohm condition: d(guard velocity)/d(end-cell velocity) in the guard cells,
    // for the viscosity preconditioner (field-aligned) Note that this is not applicable
    // when used with noflow_boundary, but will just result in a slightly less accurate
    // preconditioner in the last cell rather than throw an error.
    Field3D bohm_closure = bohm_smoothing > 0.0 ? zeroFrom(Ni) : Field3D{};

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
      const BoutReal nesheath = 0.5 * (point.next(Ne) + point.current(Ne));
      const BoutReal nisheath = 0.5 * (point.next(Ni) + point.current(Ni));
      // electron temperature
      const BoutReal tesheath = floor(0.5 * (point.next(Te) + point.current(Te)), 1e-5);
      // ion temperature
      const BoutReal tisheath = floor(0.5 * (point.next(Ti) + point.current(Ti)), 1e-5);

      // Ion sheath heat transmission coefficient
      // Equation (22) in Tskhakaya 2005
      // with
      //
      // 1 / (1 + ∂_{ln n_e} ln s_i = s_i ∂_z n_e / ∂_z n_i
      // (from comparing C_i^2 in eq. 9 with eq. 20
      // Concentration
      const BoutReal s_i = std::clamp(nisheath / floor(nesheath, 1e-10), 0., 1.);
      BoutReal grad_ne = point.current(Ne) - nesheath;
      BoutReal grad_ni = point.current(Ni) - nisheath;

      if (std::abs(grad_ni) < 1.e-3) {
        grad_ni = grad_ne = 1e-3; // Remove kinetic correction term
      }

      // Ion speed into sheath
      const BoutReal C_i_sq = [&]() {
        switch (kind) {
        case hermes::SheathKind::normal:
        case hermes::SheathKind::insulating:
          return ((adiabatic * tisheath) + ((Zi * s_i * tesheath) * (grad_ne / grad_ni)))
                 / Mi;
        case hermes::SheathKind::simple:
          return ((sheath_ion_polytropic * tisheath) + (Zi * tesheath)) / Mi;
        }
        // Shouldn't reach here!
        HERMES_UNREACHABLE;
      }();
      const BoutReal C_i = sqrt(C_i_sq);

      // Negative -> into sheath
      const BoutReal visheath = point.is_lower() ? std::min(point.current(Vi), -C_i)
                                                 : std::max(point.current(Vi), C_i);
      const BoutReal visheath_flow = no_flow ? 0.0 : visheath;

      if (bohm_smoothing > 0.0) {
        point.next(bohm_closure) =
            bohmClosure(C_i, point.dir() * point.current(Vi), bohm_smoothing);
      }

      // Note: Here this is negative because visheath < 0
      const BoutReal q = [&]() {
        switch (kind) {
        case hermes::SheathKind::normal:
        case hermes::SheathKind::insulating: {
          // Ion sheath heat transmission coefficient
          // TODO(peter): Should this 2.5 be `-1 - 1/(adiabatic - 1)`?
          const BoutReal _gamma_i = 2.5 + (0.5 * Mi * C_i_sq / tisheath);

          const auto _q =
              (((_gamma_i - 1 - (1 / (adiabatic - 1))) * tisheath) - (0.5 * Mi * C_i_sq))
              * nisheath * visheath;
          return point.is_lower() ? std::min(_q, 0.0) : std::max(_q, 0.0);
        }
        case hermes::SheathKind::simple:
          return (gamma_i * tisheath * nisheath * visheath)
                 // Take into account the flow of energy due to fluid flow
                 // This is additional energy flux through the sheath
                 - (((2.5 * tisheath) + (0.5 * Mi * SQ(visheath_flow))) * nisheath
                    * visheath_flow);
        };
        HERMES_UNREACHABLE;
      }();

      // Set boundary conditions on flows
      point.next(Vi) = 2. * visheath_flow - point.current(Vi);
      point.next(NVi) = 2. * Mi * nisheath * visheath_flow - point.current(NVi);

      if (kind == hermes::SheathKind::insulating) {
        // Add electron flow to balance current
        point.next(Ve) += 2. * visheath * Zi;
        point.next(NVe) += 2. * Me * nisheath * visheath;
      }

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

      if (ion_ee_gamma_max > 0.0) {
        // Ion-induced secondary electron emission

        const BoutReal phi_wall = point.current(wall_potential);
        const BoutReal phisheath =
            floor_potential
                ? floor(0.5 * (point.next(phi) + point.current(phi)), phi_wall)
                : 0.5 * (point.next(phi) + point.current(phi));

        // Ion energy at the wall
        const BoutReal Ei =
            (0.5 * (tisheath + (Mi * SQ(visheath)))) + (Zi * (phisheath - phi_wall));

        const BoutReal ion_ee_gamma = ionSecondaryElectronEmissionGamma(Ei);

        // Add flow of cold electrons into plasma
        BoutReal vesheath = 0.5 * (point.next(Ve) + point.current(Ve));
        const BoutReal nvesheath =
            (nesheath * vesheath) - (ion_ee_gamma * nisheath * visheath);
        vesheath = nvesheath / nesheath;

        point.next(Ve) = 2 * vesheath - point.current(Ve);
        point.next(NVe) = 2. * Me * nvesheath - point.current(NVe);
      }
    });

    if (bohm_smoothing > 0.0) {
      set(species["sheath_velocity_closure"], bohm_closure);
    }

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

  if (kind == hermes::SheathKind::insulating) {
    //////////////////////////////////////////////////////////////////
    // Electrons
    // This time adding energy sink, having calculated flow

    ybndry.iter([&](const bout::boundary::BoundaryIterator auto& point) {
      const BoutReal nesheath = 0.5 * (point.next(Ne) + point.current(Ne));
      const BoutReal tesheath =
          0.5 * (point.next(Te) + point.current(Te)); // electron temperature
      // Electron velocity into sheath (< 0). Calculated from ion flow
      const BoutReal vesheath = 0.5 * (point.next(Ve) + point.current(Ve));
      const BoutReal vesheath_flow = no_flow ? 0.0 : vesheath;

      // Take into account the flow of energy due to fluid flow
      // This is additional energy flux through the sheath
      // Note: Here this is negative because vesheath < 0
      const BoutReal q = (((gamma_e - 1 - (1 / (electron_adiabatic - 1))) * tesheath)
                          - (0.5 * Me * SQ(vesheath)))
                         * nesheath * vesheath;

      // Cross-sectional area in XZ plane and cell volume
      const auto& da = point.current(point.is_lower() ? coord->cell_area_ylow()
                                                      : coord->cell_area_yhigh());
      const auto& da_dv = point.current(point.is_lower() ? da_dv_m : da_dv_p);

      // Get power and energy source
      // Multiply by cell area to get power
      const BoutReal heatflow = q * da; // [W]
      // Divide by cell volume to get energy loss rate
      const BoutReal power = heatflow / point.current(coord->cell_volume()); // [Wm^-3]

#if CHECKLEVEL >= 1
      if (!std::isfinite(power)) {
        throw BoutException("Non-finite power at {} : Te {} Ne {} Ve {}", point.ind(),
                            tesheath, nesheath, vesheath);
      }
#endif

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

    // Set energy source (negative in cell next to sheath)
    // Note: electron_energy_source includes any sources previously set in other
    // components
    set(electrons["energy_source"], fromFieldAligned(electron_energy_source));

    // Add the total sheath power flux to the tracker of y power flows
    add(electrons["energy_flow_ylow"], fromFieldAligned(electron_sheath_power_ylow));

    if (IS_SET_NOBOUNDARY(electrons["velocity"])) {
      Ve.clearParallelSlices();
      setBoundary(electrons["velocity"], fromFieldAligned(Ve));
    }
    if (IS_SET_NOBOUNDARY(electrons["momentum"])) {
      NVe.clearParallelSlices();
      setBoundary(electrons["momentum"], fromFieldAligned(NVe));
    }
  }
}

void SheathBoundaryBase::outputVars(Options& state) {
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
