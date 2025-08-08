#pragma once
#ifndef SHEATH_BOUNDARY_SIMPLE_H
#define SHEATH_BOUNDARY_SIMPLE_H

#include "component.hxx"
#include "guarded_options.hxx"

#include <bout/bout_enum_class.hxx>
#include <bout/bout_types.hxx>
#include <bout/field3d.hxx>
#include <bout/options.hxx>
#include <bout/yboundary_regions.hxx>

#include <cstdint>
#include <string>

BOUT_ENUM_CLASS_NS(hermes, SheathLimitMode, limit, exponential, linear);

namespace hermes {
enum class SheathKind : std::uint8_t {
  normal,     // Uses a model for electron heat transmission
  simple,     // User-set value for electron heat transmission
  insulating, // Insulating sheath, free potential BC
};
}

/// Generalised sheath boundary condition at the wall in Y
///
/// This is a collective component, because it couples all charged species
///
///
/// Notes:
///   - It is recommended to use SheathBoundary rather than SheathBoundarySimple;
///     this is here for comparison to that more complete model.
///
struct SheathBoundaryBase : public NamedComponent<SheathBoundaryBase> {
  /// # Input options
  /// - <name>  e.g. "sheath_boundary_simple"
  ///   - gamma_e                  Electron sheath heat transmission coefficient
  ///   - gamma_i                  Ion sheath heat transmission coefficient
  ///   - sheath_ion_polytropic    Ion polytropic coefficient in Bohm sound speed.
  ///   Default 1.
  ///   - wall_potential           Voltage of the wall [Volts]
  ///   - secondary_electron_coef  Effective secondary electron emission coefficient
  ///   - sin_alpha                Sine of the angle between magnetic field line and wall surface (0 to 1)
  ///   - always_set_phi           Always set phi field? Default is to only modify if already set
  SheathBoundaryBase(const std::string& name, Options& options, hermes::SheathKind kind);

  void outputVars(Options& state) override;

  /// Ion-induced secondary electron emission yield γ(E_i)
  ///
  /// Input energy `ion_energy` is in Hermes normalised units (same as used internally
  /// in `src/sheath_boundary.cxx`).
  ///
  /// If ion-induced SEE is disabled (`ion_ee_gamma_max < 0`) then returns 0.
  BoutReal ionSecondaryElectronEmissionGamma(BoutReal ion_energy) const;

  /// Ion velocity at the lower (negative, into the sheath) and upper (positive) sheath
  /// entrance from the sound speed C_i and the end-cell velocity V
  BoutReal lowerSheathVelocity(BoutReal C_i, BoutReal V) const;
  BoutReal upperSheathVelocity(BoutReal C_i, BoutReal V) const;

  static constexpr auto type = "sheath_boundary";

private:
  hermes::SheathKind kind; //< Kind of sheath boundary

  BoutReal Ge;       // Secondary electron emission coefficient
  Field3D sin_alpha; // sin of angle between magnetic field and wall.

  BoutReal gamma_e;               ///< Electron sheath heat transmission
  BoutReal gamma_i;               ///< Ion sheath heat transmission
  BoutReal sheath_ion_polytropic; ///< Polytropic coefficient in sheat velocity

  bool always_set_phi;     ///< Set phi field?
  BoutReal bohm_smoothing; ///< Width of the smooth Bohm condition as fraction of C_i

  Field3D wall_potential; ///< Voltage of the wall. Normalised units.
  bool floor_potential;   ///< Apply floor to sheath potential?

  // Ion-induced Secondary Electron Emission
  BoutReal ion_ee_gamma_max; ///< Maximum ion induced secondary emission coefficient
  BoutReal ion_ee_E_th;      ///< Threshold energy [normalised]
  BoutReal ion_ee_E_max;     ///< Peak energy [normalised]
  BoutReal ion_ee_p;         ///< Shape coefficient

  Field3D hflux_e; // Electron heat flux through sheath
  Field3D phi;     // Phi at sheath
  Field3D ion_sum; // Sum of ion current at sheath

  bool diagnose;       // Save diagnostic variables?
  Options diagnostics; // Options object to store diagnostic fields like a dict

  bool no_flow; ///< No flow speed, only remove energy

  /// BC for density
  hermes::SheathLimitMode density_boundary_mode;
  /// BC for pressure
  hermes::SheathLimitMode pressure_boundary_mode;
  /// BC for temperature
  hermes::SheathLimitMode temperature_boundary_mode;

  /// Iterator over Y boundaries
  bout::boundary::YBoundary ybndry;

  /// Calculate intial potential
  Field3D init_phi(GuardedOptions& state, GuardedOptions& allspecies, const Field3D& Ne,
                   const Field3D& Te, BoutReal Me) const;
  /// Calculate potential phi assuming zero current.
  /// Note: This is equation (22) in Tskhakaya 2005, with I = 0
  Field3D calculate_phi_Tskhakaya(GuardedOptions& allspecies, const Field3D& Ne,
                                  const Field3D& Te, BoutReal Me) const;
  /// Calculate potential phi assuming zero current
  Field3D calculate_phi_simple(GuardedOptions& allspecies, const Field3D& Ne,
                               const Field3D& Te, BoutReal Me) const;

  /// # Inputs
  /// - species
  ///   - e
  ///     - density
  ///     - temperature
  ///     - pressure    Optional
  ///     - velocity    Optional
  ///     - mass        Optional
  ///   - <ions>  if charge is set (i.e. not neutrals)
  ///     - charge
  ///     - mass
  ///     - density
  ///     - temperature
  ///     - pressure     Optional
  ///     - velocity     Optional. Default 0
  ///     - momentum     Optional. Default mass * density * velocity
  /// - fields
  ///   - phi    Optional. If not set, calculated at boundary (see note below)
  ///
  /// # Outputs
  /// - species
  ///   - e
  ///     - density      Sets boundary
  ///     - temperature  Sets boundary
  ///     - velocity     Sets boundary
  ///     - energy_source
  ///   - <ions>
  ///     - density      Sets boundary
  ///     - temperature  Sets boundary
  ///     - velocity     Sets boundary
  ///     - momentum     Sets boundary
  ///     - energy_source
  /// - fields
  ///   - phi   Sets boundary
  ///
  /// If the field phi is set, then this is used in the boundary condition.
  /// If not set, phi at the boundary is calculated and stored in the state.
  /// Note that phi in the domain will not be set, so will be invalid data.
  ///
  ///
  void transform_impl(GuardedOptions& state) override;
};

/// Boundary condition at the wall in Y
///
/// This is a collective component, because it couples all charged species
///
/// This implements a simple boundary condition, where each species
/// goes to their own sound velocity at the sheath entrance.
///
/// Notes:
///   - It is recommended to use SheathBoundary rather than SheathBoundarySimple;
///     this is here for comparison to that more complete model.
///
struct SheathBoundarySimple : public SheathBoundaryBase {
  /// # Input options
  /// - <name>  e.g. "sheath_boundary_simple"
  ///   - lower_y                  Boundary on lower y?
  ///   - upper_y                  Boundary on upper y?
  ///   - gamma_e                  Electron sheath heat transmission coefficient
  ///   - gamma_i                  Ion sheath heat transmission coefficient
  ///   - sheath_ion_polytropic    Ion polytropic coefficient in Bohm sound speed.
  ///   Default 1.
  ///   - wall_potential           Voltage of the wall [Volts]
  ///   - secondary_electron_coef  Effective secondary electron emission coefficient
  ///   - sin_alpha                Sine of the angle between magnetic field line and wall
  ///   surface (0 to 1)
  ///   - always_set_phi           Always set phi field? Default is to only modify if
  ///   already set
  SheathBoundarySimple(const std::string& name, Options& options,
                       [[maybe_unused]] Solver* solver)
      : SheathBoundaryBase(name, options, hermes::SheathKind::simple) {}

  static constexpr auto type = "sheath_boundary_simple";
};

/// Boundary condition at the wall in Y
///
/// This is a collective component, because it couples all charged species
///
/// These are based on
/// "Boundary conditions for the multi-ion magnetized plasma-wall transition"
///  by D.Tskhakaya, S.Kuhn. JNM 337-339 (2005), 405-409
///
/// Notes:
///   - The approximation used here is for ions having similar
///     gyro-orbit sizes
///   - No boundary condition is applied to neutral species
///   - Boundary conditions are applied to field-aligned fields
///     using to/fromFieldAligned
struct SheathBoundary : public SheathBoundaryBase {
  /// # Input options
  /// - <name>  e.g. "sheath_boundary_simple"
  ///   - lower_y                  Boundary on lower y?
  ///   - upper_y                  Boundary on upper y?
  ///   - gamma_e                  Electron sheath heat transmission coefficient
  ///   - wall_potential           Voltage of the wall [Volts]
  ///   - floor_potential          Apply floor to sheath potential?
  ///   - secondary_electron_coef  Effective secondary electron emission coefficient
  ///   - sin_alpha                Sine of the angle between magnetic field line and wall
  ///                              surface (0 to 1)
  ///   - always_set_phi           Always set phi field? Default is to only modify if
  ///                              already set
  SheathBoundary(const std::string& name, Options& options,
                 [[maybe_unused]] Solver* solver)
      : SheathBoundaryBase(name, options, hermes::SheathKind::normal) {}

  static constexpr auto type = "sheath_boundary";
};

/// Insulating sheath boundary condition at the wall in Y
///
/// This is a collective component, because it couples all charged species
///
/// Adapted from the `sheath_boundary` component, but always sets the current
/// density to zero
struct SheathBoundaryInsulating : public SheathBoundaryBase {
  /// # Input options
  /// - <name>  e.g. "sheath_boundary_simple"
  ///   - lower_y                  Boundary on lower y?
  ///   - upper_y                  Boundary on upper y?
  ///   - gamma_e                  Electron sheath heat transmission coefficient
  ///   - wall_potential           Voltage of the wall [Volts]
  ///   - floor_potential          Apply floor to sheath potential?
  ///   - secondary_electron_coef  Effective secondary electron emission coefficient
  ///   - sin_alpha                Sine of the angle between magnetic field line and wall
  ///                              surface (0 to 1)
  ///   - always_set_phi           Always set phi field? Default is to only modify if
  ///                              already set
  SheathBoundaryInsulating(const std::string& name, Options& options,
                           [[maybe_unused]] Solver* solver)
      : SheathBoundaryBase(name, options, hermes::SheathKind::insulating) {}

  static constexpr auto type = "sheath_boundary_insulating";
};

namespace {
const RegisterComponent<SheathBoundarySimple> registercomponentsheathboundarysimple;
const RegisterComponent<SheathBoundary> registercomponentsheathboundary;
const RegisterComponent<SheathBoundaryInsulating>
    registercomponentsheathboundaryinsulating;
} // namespace

#endif // SHEATH_BOUNDARY_SIMPLE_H
