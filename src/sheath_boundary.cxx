#include "../include/sheath_boundary.hxx"
#include "../include/component.hxx"
#include "../include/guarded_options.hxx"
#include "../include/permissions.hxx"

#include <bout/assert.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/field.hxx>
#include <bout/field3d.hxx>
#include <bout/mesh.hxx>
#include <bout/output_bout_types.hxx>
#include <bout/region.hxx>
#include <bout/sys/range.hxx>
#include <bout/utils.hxx>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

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
///
BoutReal limitFree(BoutReal fm, BoutReal fc) {
  if (fm < fc) {
    return fc; // Neumann rather than increasing into boundary
  }
  if (fm < 1e-10) {
    return fc; // Low / no density condition
  }
  BoutReal fp = SQ(fc) / fm;
#if CHECKLEVEL >= 2
  if (!std::isfinite(fp)) {
    throw BoutException("SheathBoundary limitFree: {}, {} -> {}", fm, fc, fp);
  }
#endif

  return fp;
}

/// Smooth maximum of the sound speed C_i and the end-cell speed u towards the wall,
/// (C_i + u + sqrt((C_i - u)^2 + w^2)) / 2 with w = smoothing C_i; never below max(C_i, u)
BoutReal bohmSpeed(BoutReal C_i, BoutReal u, BoutReal smoothing) {
  const BoutReal w = smoothing * C_i;
  return 0.5 * (C_i + u + std::sqrt(SQ(C_i - u) + SQ(w)));
}

/// Invert the monotone rollover for the floating-current calculation.
BoutReal inverseDrop(BoutReal value, BoutReal width, BoutReal slope) {
  if (slope == 0.0) {
    // Negative effective drops are unattainable with zero residual slope.
    value = std::max(value, 1e-14 * width);
    return value + width * std::log(-std::expm1(-value / width));
  }
  BoutReal low = std::min(value / slope, 0.0) - width;
  BoutReal high = std::max(value, 0.0) + width;
  while (bout::sheath::effectiveDrop(low, width, slope) > value) {
    low = 2 * low - width;
  }
  for (int n = 0; n < 80; ++n) {
    const BoutReal middle = 0.5 * (low + high);
    if (bout::sheath::effectiveDrop(middle, width, slope) < value) {
      low = middle;
    } else {
      high = middle;
    }
  }
  return 0.5 * (low + high);
}

} // namespace

BoutReal bout::sheath::effectiveDrop(BoutReal x, BoutReal width, BoutReal slope) {
  if (width == 0.0) {
    return std::max(x, 0.0);
  }
  // This form avoids overflowing width * (x / width).
  return slope * x
         + (1 - slope)
               * (std::max(x, 0.0) + width * std::log1p(std::exp(-std::abs(x) / width)));
}

BoutReal SheathBoundary::lowerSheathVelocity(BoutReal C_i, BoutReal V) const {
  if (bohm_smoothing > 0.0) {
    return -bohmSpeed(C_i, -V, bohm_smoothing);
  }
  return std::min(-C_i, V);
}

BoutReal SheathBoundary::upperSheathVelocity(BoutReal C_i, BoutReal V) const {
  if (bohm_smoothing > 0.0) {
    return bohmSpeed(C_i, V, bohm_smoothing);
  }
  return std::max(C_i, V);
}

BoutReal SheathBoundary::ionSecondaryElectronEmissionGamma(BoutReal ion_energy) const {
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

SheathBoundary::SheathBoundary(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name,
                     {
                         readIfSet("species:{all_species}:charge"),
                         readIfSet("species:e:{e_whole_domain}"),
                         writeBoundaryFinal("species:e:{e_boundary}"),
                         readWrite("species:e:energy_source"),
                         writeBoundaryFinalIfSet("species:e:{e_optional}"),
                         writeBoundaryReadInteriorIfSet("species:e:pressure"),
                         readIfSet("species:{ions}:adiabatic"),
                         readOnly("species:{ions}:AA"),
                         readWrite("species:{ions}:energy_source"),
                         writeBoundaryFinal("species:{ions}:{ion_boundary}"),
                         writeBoundaryReadInteriorIfSet("species:{ions}:pressure"),
                         writeBoundaryFinalIfSet("species:{ions}:{ion_optional}"),
                     }),
      component_name(name) {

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

  lower_y = options["lower_y"].doc("Boundary on lower y?").withDefault<bool>(true);
  upper_y = options["upper_y"].doc("Boundary on upper y?").withDefault<bool>(true);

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

  potential_rollover_width = options["potential_rollover_width"]
                                 .doc("Smooth saturation rollover width in units of "
                                      "sheath Te; zero uses hard floor")
                                 .withDefault(0.0);
  potential_rollover_slope = options["potential_rollover_slope"]
                                 .doc("Residual slope below saturation, in [0,1)")
                                 .withDefault(0.0);
  if (!std::isfinite(potential_rollover_width) || potential_rollover_width < 0.0) {
    throw BoutException("potential_rollover_width must be finite and nonnegative");
  }
  if (!std::isfinite(potential_rollover_slope) || potential_rollover_slope < 0.0
      || potential_rollover_slope >= 1.0) {
    throw BoutException("potential_rollover_slope must be finite and in [0,1)");
  }
  if (!floor_potential && potential_rollover_width > 0.0) {
    throw BoutException("potential_rollover_width > 0 requires floor_potential=true");
  }
  diagnose = options["diagnose"]
                 .doc("Save target sheath drop and area fields")
                 .withDefault(false);

  substitutePermissions("e_whole_domain", {"AA", "adiabatic"});
  substitutePermissions("e_boundary", {"density", "temperature"});
  substitutePermissions("e_optional", {"velocity", "momentum"});
  substitutePermissions("ion_boundary", {"density", "temperature"});
  substitutePermissions("ion_optional", {"velocity", "momentum"});
  setPermissions(always_set_phi ? writeBoundaryReadInteriorIfSet("fields:phi")
                                : writeBoundaryIfSet("fields:phi"));
}

void SheathBoundary::transform_impl(GuardedOptions& state) {
  balance.clear();

  GuardedOptions allspecies = state["species"];
  GuardedOptions electrons = allspecies["e"];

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
      IS_SET(electrons["adiabatic"]) ? get<BoutReal>(electrons["adiabatic"]) : 5. / 3;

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
  target_x = zeroFrom(Ne);
  target_x_eff = zeroFrom(Ne);
  target_area = zeroFrom(Ne);
  target_electron_current = zeroFrom(Ne);
  target_ion_current = zeroFrom(Ne);
  target_electron_power = zeroFrom(Ne);
  Field3D target_heat_correction = zeroFrom(Ne);
  const auto smooth_drop = [&](BoutReal raw, BoutReal wall, BoutReal te) {
    return bout::sheath::effectiveDrop((raw - wall) / floor(te, 1e-5),
                                       potential_rollover_width,
                                       potential_rollover_slope);
  };

  //////////////////////////////////////////////////////////////////
  // Electrostatic potential
  // If phi is set, use free boundary condition
  // If phi not set, calculate assuming zero current
  Field3D phi;
  if (IS_SET_NOBOUNDARY(state["fields"]["phi"])) {
    phi = toFieldAligned(getNoBoundary<Field3D>(state["fields"]["phi"]));
  } else {
    // Calculate potential phi assuming zero current
    // Note: This is equation (22) in Tskhakaya 2005, with I = 0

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
    phi = emptyFrom(Ne); // So phi is field aligned

    // Iterate through charged ion species
    for (auto& kv : allspecies.getChildren()) {
      GuardedOptions species = allspecies[kv.first];

      if ((kv.first == "e") or !IS_SET(species["charge"])
          or (get<BoutReal>(species["charge"]) == 0.0)) {
        continue; // Skip electrons and non-charged ions
      }

      const Field3D Ni = toFieldAligned(
          Field3D(floor(GET_NOBOUNDARY(Field3D, species["density"]), 0.0)));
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

      if (lower_y) {
        // Sum values, put result in mesh->ystart

        for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
          for (int jz = 0; jz < mesh->LocalNz; jz++) {
            auto i = indexAt(Ni, r.ind, mesh->ystart, jz);
            auto ip = i.yp();

            // Free boundary extrapolate ion concentration
            // Limit range to [0,1]
            BoutReal s_i =
                std::clamp(0.5 * (3. * Ni[i] / Ne[i] - Ni[ip] / Ne[ip]), 0.0, 1.0);

            if (!std::isfinite(s_i)) {
              s_i = 1.0;
            }
            const BoutReal te = Te[i];
            const BoutReal ti = Ti[i];

            // Equation (9) in Tskhakaya 2005

            BoutReal grad_ne = Ne[ip] - Ne[i];
            BoutReal grad_ni = Ni[ip] - Ni[i];

            // Note: Needed to get past initial conditions, perhaps transients
            // but this shouldn't happen in steady state
            // Note: Factor of 2 to be consistent with later calculation
            if (fabs(grad_ni) < 2e-3) {
              grad_ni = grad_ne = 2e-3; // Remove kinetic correction term
            }

            // Limit for e.g. Ni zero gradient
            const BoutReal C_i_sq = std::clamp(
                (adiabatic * ti + Zi * s_i * te * grad_ne / grad_ni) / Mi, 0., 100.);

            // Enable supersonic flow
            const BoutReal visheath =
                lowerSheathVelocity(sqrt(C_i_sq), Vi[i]); // Negative into lower sheath

            // Note: Vzi = |visheath| * sin(α)
            ion_sum[i] += s_i * Zi * sin_alpha[ip] * (-visheath);
          }
        }
      }

      if (upper_y) {
        // Sum values, put results in mesh->yend

        for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
          for (int jz = 0; jz < mesh->LocalNz; jz++) {
            auto i = indexAt(Ni, r.ind, mesh->yend, jz);
            auto im = i.ym();

            BoutReal s_i =
                std::clamp(0.5 * (3. * Ni[i] / Ne[i] - Ni[im] / Ne[im]), 0.0, 1.0);

            if (!std::isfinite(s_i)) {
              s_i = 1.0;
            }

            const BoutReal te = Te[i];
            const BoutReal ti = Ti[i];

            // Equation (9) in Tskhakaya 2005

            BoutReal grad_ne = Ne[i] - Ne[im];
            BoutReal grad_ni = Ni[i] - Ni[im];

            if (fabs(grad_ni) < 2e-3) {
              grad_ni = grad_ne = 2e-3; // Remove kinetic correction term
            }

            // Limit for e.g. Ni zero gradient
            const BoutReal C_i_sq = std::clamp(
                (adiabatic * ti + Zi * s_i * te * grad_ne / grad_ni) / Mi, 0., 100.);

            // Enable supersonic flow
            const BoutReal visheath =
                upperSheathVelocity(sqrt(C_i_sq), Vi[i]); // Positive into upper sheath

            ion_sum[i] += s_i * Zi * sin_alpha[im] * visheath;
          }
        }
      }
    }

    phi.allocate();

    // ion_sum now contains  sum  s_i Z_i |V_i,sheath| over all ion species
    // at mesh->ystart and mesh->yend indices
    if (lower_y) {
      for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(phi, r.ind, mesh->ystart, jz);
          auto ip = i.yp();

          if (Te[i] <= 0.0) {
            phi[i] = 0.0;
          } else {
            const BoutReal v_te = sqrt(Te[i] / (Me * TWOPI));
            const BoutReal prefactor = v_te * (1. - Ge);

            // Solve for sheath drop Δφ = φ - φ_wall, with optional ion-induced SEE:
            //   (1-Ge) v_te exp(-Δφ/Te) = ion_sum + Σ_i [γ_i(E_i(Δφ)) Γ_i/n_e]
            BoutReal delta_phi = Te[i] * log(prefactor / ion_sum[i]);

            if (ion_ee_gamma_max > 0.0) {
              BoutReal delta_phi_guess = delta_phi;
              constexpr int max_iter = 20;
              constexpr BoutReal relax = 0.5;

              for (int iter = 0; iter < max_iter; ++iter) {
                BoutReal ion_emission_sum = 0.0;

                for (const auto& ion : ion_species) {
                  const BoutReal te = Te[i];
                  const BoutReal ti = ion.temperature[i];
                  const BoutReal mi = ion.mass;
                  const BoutReal zi = ion.charge;
                  const BoutReal ad = ion.adiabatic;

                  BoutReal s_i = std::clamp(
                      0.5 * (3. * ion.density[i] / Ne[i] - ion.density[ip] / Ne[ip]), 0.0,
                      1.0);
                  if (!std::isfinite(s_i)) {
                    s_i = 1.0;
                  }

                  BoutReal grad_ne = Ne[ip] - Ne[i];
                  BoutReal grad_ni = ion.density[ip] - ion.density[i];

                  // Keep consistent with the ion_sum construction above
                  if (fabs(grad_ni) < 2e-3) {
                    grad_ni = grad_ne = 2e-3;
                  }

                  const BoutReal C_i_sq = std::clamp(
                      (ad * ti + zi * s_i * te * grad_ne / grad_ni) / mi, 0., 100.);

                  // Negative velocity is outward through the lower-Y sheath
                  const BoutReal visheath =
                      lowerSheathVelocity(sqrt(C_i_sq), ion.velocity[i]);

                  // Positive magnitude of the outgoing ion particle flux divided by ne
                  const BoutReal ion_flux_over_ne = -s_i * sin_alpha[ip] * visheath;

                  const BoutReal ion_energy =
                      0.5 * (ti + mi * SQ(visheath)) + zi * delta_phi_guess;

                  ion_emission_sum +=
                      ionSecondaryElectronEmissionGamma(ion_energy) * ion_flux_over_ne;
                }

                const BoutReal denom = ion_sum[i] + ion_emission_sum;
                if (!(denom > 0.0) || !std::isfinite(denom)) {
                  break;
                }

                const BoutReal delta_phi_new = Te[i] * log(prefactor / denom);
                if (!std::isfinite(delta_phi_new)) {
                  break;
                }

                const BoutReal err = fabs(delta_phi_new - delta_phi_guess);
                const BoutReal scale = 1.0 + fabs(delta_phi_guess);
                delta_phi_guess = (1. - relax) * delta_phi_guess + relax * delta_phi_new;

                if (err < 1e-10 * scale) {
                  break;
                }
              }

              delta_phi = delta_phi_guess;
            }

            phi[i] = potential_rollover_width > 0.0
                         ? floor(Te[i], 1e-5)
                               * inverseDrop(delta_phi / Te[i], potential_rollover_width,
                                             potential_rollover_slope)
                         : delta_phi;
          }

          const BoutReal phi_wall = wall_potential[i];
          phi[i] += phi_wall; // Add bias potential

          phi[i.yp()] = phi[i.ym()] = phi[i]; // Constant into sheath
        }
      }
    }

    if (upper_y) {
      for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(phi, r.ind, mesh->yend, jz);
          auto im = i.ym();

          if (Te[i] <= 0.0) {
            phi[i] = 0.0;
          } else {
            const BoutReal v_te = sqrt(Te[i] / (Me * TWOPI));
            const BoutReal prefactor = v_te * (1. - Ge);

            BoutReal delta_phi = Te[i] * log(prefactor / ion_sum[i]);

            if (ion_ee_gamma_max > 0.0) {
              BoutReal delta_phi_guess = delta_phi;
              constexpr int max_iter = 20;
              constexpr BoutReal relax = 0.5;

              for (int iter = 0; iter < max_iter; ++iter) {
                BoutReal ion_emission_sum = 0.0;

                for (const auto& ion : ion_species) {
                  const BoutReal te = Te[i];
                  const BoutReal ti = ion.temperature[i];
                  const BoutReal mi = ion.mass;
                  const BoutReal zi = ion.charge;
                  const BoutReal ad = ion.adiabatic;

                  BoutReal s_i = std::clamp(
                      0.5 * (3. * ion.density[i] / Ne[i] - ion.density[im] / Ne[im]), 0.0,
                      1.0);
                  if (!std::isfinite(s_i)) {
                    s_i = 1.0;
                  }

                  BoutReal grad_ne = Ne[i] - Ne[im];
                  BoutReal grad_ni = ion.density[i] - ion.density[im];

                  if (fabs(grad_ni) < 2e-3) {
                    grad_ni = grad_ne = 2e-3;
                  }

                  const BoutReal C_i_sq = std::clamp(
                      (ad * ti + zi * s_i * te * grad_ne / grad_ni) / mi, 0., 100.);

                  // Positive velocity is outward through the upper-Y sheath
                  const BoutReal visheath =
                      upperSheathVelocity(sqrt(C_i_sq), ion.velocity[i]);

                  // Positive magnitude of the outgoing ion particle flux divided by ne
                  const BoutReal ion_flux_over_ne = s_i * sin_alpha[im] * visheath;

                  const BoutReal ion_energy =
                      0.5 * (ti + mi * SQ(visheath)) + zi * delta_phi_guess;

                  ion_emission_sum +=
                      ionSecondaryElectronEmissionGamma(ion_energy) * ion_flux_over_ne;
                }

                const BoutReal denom = ion_sum[i] + ion_emission_sum;
                if (!(denom > 0.0) || !std::isfinite(denom)) {
                  break;
                }

                const BoutReal delta_phi_new = Te[i] * log(prefactor / denom);
                if (!std::isfinite(delta_phi_new)) {
                  break;
                }

                const BoutReal err = fabs(delta_phi_new - delta_phi_guess);
                const BoutReal scale = 1.0 + fabs(delta_phi_guess);
                delta_phi_guess = (1. - relax) * delta_phi_guess + relax * delta_phi_new;

                if (err < 1e-10 * scale) {
                  break;
                }
              }

              delta_phi = delta_phi_guess;
            }

            phi[i] = potential_rollover_width > 0.0
                         ? floor(Te[i], 1e-5)
                               * inverseDrop(delta_phi / Te[i], potential_rollover_width,
                                             potential_rollover_slope)
                         : delta_phi;
          }

          const BoutReal phi_wall = wall_potential[i];
          phi[i] += phi_wall; // Add bias potential

          phi[i.yp()] = phi[i.ym()] = phi[i];
        }
      }
    }
  }

  //////////////////////////////////////////////////////////////////
  // Electrons

  Field3D electron_energy_source =
      electrons.isSet("energy_source")
          ? toFieldAligned(getNonFinal<Field3D>(electrons["energy_source"]))
          : zeroFrom(Ne);

  balance.initTargets("thermal_e", "heat");
  if (lower_y) {
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        auto i = indexAt(Ne, r.ind, mesh->ystart, jz);
        auto ip = i.yp();
        auto im = i.ym();

        // Free gradient of log electron density and temperature
        // Limited so that the values don't increase into the sheath
        // This ensures that the guard cell values remain positive
        // exp( 2*log(N[i]) - log(N[ip]) )

        Ne[im] = limitFree(Ne[ip], Ne[i]);
        Te[im] = limitFree(Te[ip], Te[i]);
        Pe[im] = limitFree(Pe[ip], Pe[i]);

        // Free boundary potential linearly extrapolated
        phi[im] = 2 * phi[i] - phi[ip];

        const BoutReal nesheath = 0.5 * (Ne[im] + Ne[i]);
        const BoutReal tesheath = 0.5 * (Te[im] + Te[i]); // electron temperature
        const BoutReal phi_wall = wall_potential[i];

        const BoutReal phisheath =
            floor_potential ? floor(0.5 * (phi[im] + phi[i]),
                                    phi_wall) // Electron saturation at phi = phi_wall
                            : 0.5 * (phi[im] + phi[i]);

        const BoutReal raw_drop =
            (0.5 * (phi[im] + phi[i]) - phi_wall) / floor(tesheath, 1e-5);
        const BoutReal effective_drop =
            potential_rollover_width > 0.0
                ? smooth_drop(0.5 * (phi[im] + phi[i]), phi_wall, tesheath)
                : (phisheath - phi_wall) / floor(tesheath, 1e-5);
        target_x[i] = raw_drop;
        target_x_eff[i] = effective_drop;
        target_area[i] = (coord->J()[i] + coord->J()[im])
                         / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[im]))
                         * coord->dx()[i] * coord->dz()[i];

        // Keep the legacy arithmetic when the rollover is disabled.
        const BoutReal gamma_e = floor((2 / (1. - Ge)) + effective_drop, 0.0);

        // Electron velocity into sheath (< 0)
        const BoutReal vesheath =
            (tesheath < 1e-10) ? 0.0
                               : -sqrt(tesheath / (TWOPI * Me)) * (1. - Ge)
                                     * (potential_rollover_width > 0.0
                                            ? exp(-effective_drop)
                                            : exp(-(phisheath - phi_wall) / tesheath));

        Ve[im] = 2 * vesheath - Ve[i];
        NVe[im] = 2. * Me * nesheath * vesheath - NVe[i];

        // Take into account the flow of energy due to fluid flow
        // This is additional energy flux through the sheath
        // Note: Here this is negative because vesheath < 0
        BoutReal q = ((gamma_e - 1 - 1 / (electron_adiabatic - 1)) * tesheath
                      - 0.5 * Me * SQ(vesheath))
                     * nesheath * vesheath;
        q = std::min(q, 0.0);
        target_heat_correction[i] = -q;

        // Multiply by cell area to get power
        const BoutReal flux = q * (coord->J()[i] + coord->J()[im])
                              / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[im]));

        // Divide by volume of cell to get energy loss rate (< 0)
        const BoutReal power = flux / (coord->dy()[i] * coord->J()[i]);

#if CHECKLEVEL >= 1
        if (!std::isfinite(power)) {
          throw BoutException("Non-finite power at {} : Te {} Ne {} Ve {} phi {}, {}", i,
                              tesheath, nesheath, vesheath, phi[i], phi[ip]);
        }
#endif

        electron_energy_source[i] += power;
        balance.add("thermal_e", "heat_" + DomainBalance::target(mesh, true),
                    -flux * coord->dx()[i] * coord->dz()[i]);
      }
    }
  }
  if (upper_y) {
    // This is essentially the same as at the lower y boundary
    // except ystart -> yend, ip <-> im
    //
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        auto i = indexAt(Ne, r.ind, mesh->yend, jz);
        auto ip = i.yp();
        auto im = i.ym();

        // Free gradient of log electron density and temperature
        // This ensures that the guard cell values remain positive
        // exp( 2*log(N[i]) - log(N[ip]) )

        Ne[ip] = limitFree(Ne[im], Ne[i]);
        Te[ip] = limitFree(Te[im], Te[i]);
        Pe[ip] = limitFree(Pe[im], Pe[i]);

        // Free boundary potential linearly extrapolated
        phi[ip] = 2 * phi[i] - phi[im];

        const BoutReal nesheath = 0.5 * (Ne[ip] + Ne[i]);
        const BoutReal tesheath = 0.5 * (Te[ip] + Te[i]); // electron temperature
        const BoutReal phi_wall = wall_potential[i];
        const BoutReal phisheath =
            floor_potential ? floor(0.5 * (phi[ip] + phi[i]),
                                    phi_wall) // Electron saturation at phi = phi_wall
                            : 0.5 * (phi[ip] + phi[i]);

        const BoutReal raw_drop =
            (0.5 * (phi[ip] + phi[i]) - phi_wall) / floor(tesheath, 1e-5);
        const BoutReal effective_drop =
            potential_rollover_width > 0.0
                ? smooth_drop(0.5 * (phi[ip] + phi[i]), phi_wall, tesheath)
                : (phisheath - phi_wall) / floor(tesheath, 1e-5);
        target_x[i] = raw_drop;
        target_x_eff[i] = effective_drop;
        target_area[i] = (coord->J()[i] + coord->J()[ip])
                         / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[ip]))
                         * coord->dx()[i] * coord->dz()[i];

        // Keep the legacy arithmetic when the rollover is disabled.
        const BoutReal gamma_e = floor((2 / (1. - Ge)) + effective_drop, 0.0);

        // Electron velocity into sheath (> 0)
        const BoutReal vesheath =
            (tesheath < 1e-10) ? 0.0
                               : sqrt(tesheath / (TWOPI * Me)) * (1. - Ge)
                                     * (potential_rollover_width > 0.0
                                            ? exp(-effective_drop)
                                            : exp(-(phisheath - phi_wall) / tesheath));

        Ve[ip] = 2 * vesheath - Ve[i];
        NVe[ip] = 2. * Me * nesheath * vesheath - NVe[i];

        // Take into account the flow of energy due to fluid flow
        // This is additional energy flux through the sheath
        // Note: Here this is positive because vesheath > 0
        BoutReal q = ((gamma_e - 1 - 1 / (electron_adiabatic - 1)) * tesheath
                      - 0.5 * Me * SQ(vesheath))
                     * nesheath * vesheath;
        q = std::max(q, 0.0);
        target_heat_correction[i] = q;
        // Multiply by cell area to get power
        BoutReal flux = q * (coord->J()[i] + coord->J()[ip])
                        / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[ip]));

        // Divide by volume of cell to get energy loss rate (> 0)
        BoutReal power = flux / (coord->dy()[i] * coord->J()[i]);
#if CHECKLEVEL >= 1
        if (!std::isfinite(power)) {
          throw BoutException(
              "Non-finite power {} at {} : Te {} Ne {} Ve {} phi {}, {} => q {}, flux {}",
              power, i, tesheath, nesheath, vesheath, phi[i], phi[im], q, flux);
        }
#endif
        electron_energy_source[i] -= power;
        balance.add("thermal_e", "heat_" + DomainBalance::target(mesh, false),
                    flux * coord->dx()[i] * coord->dz()[i]);
      }
    }
  }

  // Set electron density and temperature, now with boundary conditions
  // Note: Clear parallel slices because they do not contain correct boundary conditions
  Ne.clearParallelSlices();
  Te.clearParallelSlices();
  Pe.clearParallelSlices();
  setBoundary(electrons["density"], fromFieldAligned(Ne));
  setBoundary(electrons["temperature"], fromFieldAligned(Te));
  setBoundary(electrons["pressure"], fromFieldAligned(Pe));

  //////////////////////////////////////////////////////////////////
  // Iterate through all ions
  for (auto& kv : allspecies.getChildren()) {
    if (kv.first == "e") {
      continue; // Skip electrons
    }

    GuardedOptions species = allspecies[kv.first]; // Note: Need non-const

    // Ion charge
    const BoutReal Zi =
        IS_SET(species["charge"]) ? get<BoutReal>(species["charge"]) : 0.0;

    if (Zi == 0.0) {
      continue; // Neutral -> skip
    }

    // Characteristics of this species
    const BoutReal Mi = get<BoutReal>(species["AA"]);

    const BoutReal adiabatic = IS_SET(species["adiabatic"])
                                   ? get<BoutReal>(species["adiabatic"])
                                   : 5. / 3; // Ratio of specific heats (ideal gas)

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

    balance.initTargets("thermal_" + kv.first, "heat");
    if (lower_y) {
      for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(Ne, r.ind, mesh->ystart, jz);
          auto ip = i.yp();
          auto im = i.ym();

          // Free gradient of log electron density and temperature
          // This ensures that the guard cell values remain positive
          // exp( 2*log(N[i]) - log(N[ip]) )

          Ni[im] = limitFree(Ni[ip], Ni[i]);
          Ti[im] = limitFree(Ti[ip], Ti[i]);
          Pi[im] = limitFree(Pi[ip], Pi[i]);

          // Calculate sheath values at half-way points (cell edge)
          const BoutReal nesheath = 0.5 * (Ne[im] + Ne[i]);
          const BoutReal nisheath = 0.5 * (Ni[im] + Ni[i]);
          const BoutReal tesheath =
              floor(0.5 * (Te[im] + Te[i]), 1e-5); // electron temperature
          const BoutReal tisheath =
              floor(0.5 * (Ti[im] + Ti[i]), 1e-5); // ion temperature

          // Ion sheath heat transmission coefficient
          // Equation (22) in Tskhakaya 2005
          // with
          //
          // 1 / (1 + ∂_{ln n_e} ln s_i = s_i ∂_z n_e / ∂_z n_i
          // (from comparing C_i^2 in eq. 9 with eq. 20
          //
          // Concentration
          const BoutReal s_i = std::clamp(nisheath / floor(nesheath, 1e-10), 0., 1.);
          BoutReal grad_ne = Ne[i] - nesheath;
          BoutReal grad_ni = Ni[i] - nisheath;

          if (fabs(grad_ni) < 1e-3) {
            grad_ni = grad_ne = 1e-3; // Remove kinetic correction term
          }

          // Ion speed into sheath
          // Equation (9) in Tskhakaya 2005
          //
          // Limit for e.g. Ni zero gradient
          const BoutReal C_i_sq = std::clamp(
              (adiabatic * tisheath + Zi * s_i * tesheath * grad_ne / grad_ni) / Mi, 0.,
              100.);

          // Ion sheath heat transmission coefficient
          const BoutReal gamma_i = 2.5 + (0.5 * Mi * C_i_sq / tisheath);

          // Negative -> into sheath; allow supersonic flow
          const BoutReal visheath = lowerSheathVelocity(sqrt(C_i_sq), Vi[i]);
          target_ion_current[i] += Zi * nisheath * sqrt(C_i_sq) * target_area[i];

          // Set boundary conditions on flows
          Vi[im] = 2. * visheath - Vi[i];
          NVi[im] = 2. * Mi * nisheath * visheath - NVi[i];

          // Take into account the flow of energy due to fluid flow
          // This is additional energy flux through the sheath
          // Note: Here this is negative because visheath < 0
          BoutReal q =
              ((gamma_i - 1 - 1 / (adiabatic - 1)) * tisheath - 0.5 * Mi * C_i_sq)
              * nisheath * visheath;
          q = std::min(q, 0.0);

          // Multiply by cell area to get power
          const BoutReal flux = q * (coord->J()[i] + coord->J()[im])
                                / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[im]));

          // Divide by volume of cell to get energy loss rate (< 0)
          const BoutReal power = flux / (coord->dy()[i] * coord->J()[i]);
          ASSERT1(std::isfinite(power));
          ASSERT2(power <= 0.0);

          energy_source[i] += power;
          balance.add("thermal_" + kv.first, "heat_" + DomainBalance::target(mesh, true),
                      -flux * coord->dx()[i] * coord->dz()[i]);

          if (ion_ee_gamma_max > 0.0) {
            // Ion-induced secondary electron emission

            const BoutReal phi_wall = wall_potential[i];
            const BoutReal phisheath = floor_potential
                                           ? floor(0.5 * (phi[im] + phi[i]), phi_wall)
                                           : 0.5 * (phi[im] + phi[i]);

            // Ion energy at the wall
            const BoutReal Ei = (0.5 * (tisheath + (Mi * SQ(visheath))))
                                + (Zi
                                   * (potential_rollover_width > 0.0
                                          ? tesheath
                                                * smooth_drop(0.5 * (phi[im] + phi[i]),
                                                              phi_wall, tesheath)
                                          : phisheath - phi_wall));

            const BoutReal ion_ee_gamma = ionSecondaryElectronEmissionGamma(Ei);

            // Add flow of cold electrons into plasma
            BoutReal vesheath = 0.5 * (Ve[im] + Ve[i]);
            const BoutReal nvesheath =
                (nesheath * vesheath) - (ion_ee_gamma * nisheath * visheath);
            vesheath = nvesheath / nesheath;

            Ve[im] = 2 * vesheath - Ve[i];
            NVe[im] = 2. * Me * nvesheath - NVe[i];
          }
        }
      }
    }
    if (upper_y) {
      // Note: This is essentially the same as the lower boundary,
      // but with directions reversed e.g. ystart -> yend, ip <-> im
      //
      for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          auto i = indexAt(Ne, r.ind, mesh->yend, jz);
          auto ip = i.yp();
          auto im = i.ym();

          // Free gradient of log electron density and temperature
          // This ensures that the guard cell values remain positive
          // exp( 2*log(N[i]) - log(N[ip]) )

          Ni[ip] = limitFree(Ni[im], Ni[i]);
          Ti[ip] = limitFree(Ti[im], Ti[i]);
          Pi[ip] = limitFree(Pi[im], Pi[i]);

          // Calculate sheath values at half-way points (cell edge)
          const BoutReal nesheath = 0.5 * (Ne[ip] + Ne[i]);
          const BoutReal nisheath = 0.5 * (Ni[ip] + Ni[i]);
          const BoutReal tesheath =
              floor(0.5 * (Te[ip] + Te[i]), 1e-5); // electron temperature
          const BoutReal tisheath =
              floor(0.5 * (Ti[ip] + Ti[i]), 1e-5); // ion temperature

          // Ion sheath heat transmission coefficient
          //
          // 1 / (1 + ∂_{ln n_e} ln s_i = s_i * ∂n_e / (s_i * ∂n_e + ∂ n_i)
          // Concentration
          const BoutReal s_i = std::clamp(nisheath / floor(nesheath, 1e-10), 0., 1.);
          BoutReal grad_ne = Ne[i] - nesheath;
          BoutReal grad_ni = Ni[i] - nisheath;

          if (fabs(grad_ni) < 1e-3) {
            grad_ni = grad_ne = 1e-3; // Remove kinetic correction term
          }

          // Ion speed into sheath
          // Equation (9) in Tskhakaya 2005
          //
          // Limit for e.g. Ni zero gradient
          const BoutReal C_i_sq = std::clamp(
              (adiabatic * tisheath + Zi * s_i * tesheath * grad_ne / grad_ni) / Mi, 0.,
              100.);

          const BoutReal gamma_i = 2.5 + (0.5 * Mi * C_i_sq / tisheath); // + Δγ

          // Positive -> into sheath; allow supersonic flow
          const BoutReal visheath = upperSheathVelocity(sqrt(C_i_sq), Vi[i]);
          target_ion_current[i] += Zi * nisheath * sqrt(C_i_sq) * target_area[i];

          // Set boundary conditions on flows
          Vi[ip] = 2. * visheath - Vi[i];
          NVi[ip] = 2. * Mi * nisheath * visheath - NVi[i];

          // Take into account the flow of energy due to fluid flow
          // This is additional energy flux through the sheath
          // Note: Here this is positive because visheath > 0
          BoutReal q =
              ((gamma_i - 1 - 1 / (adiabatic - 1)) * tisheath - 0.5 * C_i_sq * Mi)
              * nisheath * visheath;

          q = std::max(q, 0.0);

          // Multiply by cell area to get power
          const BoutReal flux = q * (coord->J()[i] + coord->J()[ip])
                                / (sqrt(coord->g_22()[i]) + sqrt(coord->g_22()[ip]));

          // Divide by volume of cell to get energy loss rate (> 0)
          const BoutReal power = flux / (coord->dy()[i] * coord->J()[i]);
          ASSERT1(std::isfinite(power));
          ASSERT2(power >= 0.0);

          energy_source[i] -= power; // Note: Sign negative because power > 0
          balance.add("thermal_" + kv.first, "heat_" + DomainBalance::target(mesh, false),
                      flux * coord->dx()[i] * coord->dz()[i]);

          if (ion_ee_gamma_max > 0.0) {
            // Ion-induced secondary electron emission

            const BoutReal phi_wall = wall_potential[i];
            const BoutReal phisheath = floor_potential
                                           ? floor(0.5 * (phi[ip] + phi[i]), phi_wall)
                                           : 0.5 * (phi[ip] + phi[i]);

            // Ion energy at the wall
            const BoutReal Ei = (0.5 * (tisheath + Mi * SQ(visheath)))
                                + (Zi
                                   * (potential_rollover_width > 0.0
                                          ? tesheath
                                                * smooth_drop(0.5 * (phi[ip] + phi[i]),
                                                              phi_wall, tesheath)
                                          : phisheath - phi_wall));

            const BoutReal ion_ee_gamma = ionSecondaryElectronEmissionGamma(Ei);

            // Add flow of cold electrons into plasma
            BoutReal vesheath = 0.5 * (Ve[ip] + Ve[i]);
            const BoutReal nvesheath =
                (nesheath * vesheath) - (ion_ee_gamma * nisheath * visheath);
            vesheath = nvesheath / nesheath;

            Ve[ip] = 2 * vesheath - Ve[i];
            NVe[ip] = 2. * Me * nvesheath - NVe[i];
          }
        }
      }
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
    // Note: Already includes previously set sources
    set(species["energy_source"], fromFieldAligned(energy_source));
  }

  // Use the final electron velocity, including ion-induced secondary emission.
  // The heat correction retains the existing one-sided clipping. Consequently
  // the total power can exceed gamma_e * Te * particle flux at strong bias.
  for (bool lower : {true, false}) {
    if (!(lower ? lower_y : upper_y)) {
      continue;
    }
    for (RangeIterator r = lower ? mesh->iterateBndryLowerY()
                                 : mesh->iterateBndryUpperY();
         !r.isDone(); r++) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        const auto i = indexAt(Ne, r.ind, lower ? mesh->ystart : mesh->yend, z);
        const auto g = lower ? i.ym() : i.yp();
        const BoutReal density = 0.5 * (Ne[i] + Ne[g]);
        const BoutReal temperature = 0.5 * (Te[i] + Te[g]);
        const BoutReal velocity = 0.5 * (Ve[i] + Ve[g]);
        const BoutReal outward_velocity = lower ? -velocity : velocity;
        target_electron_current[i] = density * outward_velocity * target_area[i];
        target_electron_power[i] =
            ((1 + 1 / (electron_adiabatic - 1)) * temperature + 0.5 * Me * SQ(velocity))
                * target_electron_current[i]
            + target_heat_correction[i] * target_area[i];
      }
    }
  }
  // Keep scalar sums in field-aligned coordinates; thresholding interpolated
  // diagnostic fields would change the saturation area at a shifted target.
  target_sums.fill(0.0);
  for (const auto& i : target_area.getRegion("RGN_NOBNDRY")) {
    target_sums[0] += target_area[i];
    if (target_x[i] < 0.0) {
      target_sums[1] += target_area[i];
    }
    target_sums[2] += target_electron_current[i];
    target_sums[3] += target_ion_current[i];
    target_sums[4] += target_electron_power[i];
  }
  // Add energy source (negative in cell next to sheath)
  // Note: already includes previously set sources
  set(electrons["energy_source"], fromFieldAligned(electron_energy_source));

  if (IS_SET_NOBOUNDARY(electrons["velocity"])) {
    Ve.clearParallelSlices();
    setBoundary(electrons["velocity"], fromFieldAligned(Ve));
  }
  if (IS_SET_NOBOUNDARY(electrons["momentum"])) {
    NVe.clearParallelSlices();
    setBoundary(electrons["momentum"], fromFieldAligned(NVe));
  }
  if (always_set_phi or IS_SET_NOBOUNDARY(state["fields"]["phi"])) {
    // Set the potential, including boundary conditions
    phi.clearParallelSlices();
    setBoundary(state["fields"]["phi"], fromFieldAligned(phi));
  }
}

void SheathBoundary::outputVars(Options& state) {
  balance.output(state, component_name);
  if (!target_area.isAllocated()) {
    return;
  }
  auto sums = target_sums;
  MPI_Allreduce(MPI_IN_PLACE, sums.data(), 5, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  const BoutReal length = get<BoutReal>(state["rho_s0"]);
  const BoutReal particles =
      get<BoutReal>(state["Nnorm"]) * get<BoutReal>(state["Omega_ci"]) * pow(length, 3);
  const BoutReal current = SI::qe * particles;
  const std::string prefix = component_name == "sheath_boundary"
                                 ? "sheath_target_"
                                 : component_name + "_target_";
  const auto scalar = [&](const char* suffix, BoutReal value, const char* units,
                          const char* description) {
    set_with_attrs(state[prefix + suffix], value,
                   {{"time_dimension", "t"},
                    {"units", units},
                    {"conversion", 1.0},
                    {"description", description}});
  };
  scalar("saturation_fraction", sums[0] > 0 ? sums[1] / sums[0] : 0.0, "1",
         "Fraction of target area with negative raw sheath drop");
  scalar("electron_current", sums[2] * current, "A",
         "Outward net electron particle current magnitude, including ion-induced SEE");
  scalar("ion_saturation_current", sums[3] * current, "A",
         "Sum of charge-weighted ion sound-speed flux through targets");
  scalar("electron_power", sums[4] * current * get<BoutReal>(state["Tnorm"]), "W",
         "Electron enthalpy and kinetic power plus the clipped sheath heat correction");
  if (diagnose) {
    for (const auto& item :
         {std::pair{"x", &target_x}, std::pair{"x_eff", &target_x_eff}}) {
      set_with_attrs(state[prefix + item.first], fromFieldAligned(*item.second),
                     {{"time_dimension", "t"}, {"units", "1"}, {"conversion", 1.0}});
    }
    set_with_attrs(
        state[prefix + "area"], fromFieldAligned(target_area),
        {{"time_dimension", "t"},
         {"units", "m^2"},
         {"conversion", length * length},
         {"description", "Target face area in adjacent physical cells; zero elsewhere"}});
  }
}
