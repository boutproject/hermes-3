#pragma once
#ifndef BRAGINSKII_ELECTRON_VISCOSITY_H
#define BRAGINSKII_ELECTRON_VISCOSITY_H

#include <string>

#include <bout/bout_types.hxx>
#include <bout/field3d.hxx>
#include <bout/options.hxx>

#include "component.hxx"

/// Electron viscosity
///
/// Adds Braginskii parallel electron viscosity, with SOLPS-style
/// viscosity flux limiter
///
/// Needs to be calculated after collisions, because collision
/// frequency is used to calculate parallel viscosity
///
/// References
///  - https://farside.ph.utexas.edu/teaching/plasma/lectures1/node56.html
///
struct BraginskiiElectronViscosity : public NamedComponent<BraginskiiElectronViscosity> {
  /// Inputs
  /// - <name>
  ///   - diagnose: bool, default false
  ///     Output diagnostic SNVe_viscosity?
  ///   - eta_limit_alpha: float, default -1.0
  ///     Flux limiter coefficient. < 0 means no limiter
  ///   - precondition: bool, default false
  ///     Precondition the electron parallel viscosity in the momentum equation
  BraginskiiElectronViscosity(const std::string& name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "braginskii_electron_viscosity";

private:
  BoutReal eta_limit_alpha;        ///< Flux limit coefficient
  bool diagnose;                   ///< Output viscosity diagnostic?
  Field3D viscosity;               ///< The viscosity momentum source
  bool bndry_viscosity_flux;       ///< Allow viscosity to act at the sheath?
  bout::FieldMetricParallel sqrtB; ///< Magnetic field variables
  bool
      use_log_interpolation; ///< Use interpolation (Fci-only) in log space to preserve positivity?
  bool precondition; ///< Apply viscosity preconditioner

  /// Inputs
  /// - species
  ///   - e
  ///     - pressure  (skips if not present)
  ///     - velocity  (skips if not present)
  ///     - collision_frequency
  ///
  /// Sets in the state
  /// - species
  ///   - e
  ///     - momentum_source
  ///     - eta_par  Parallel viscosity coefficient after the flux limiter,
  ///       used by the preconditioner in evolve_momentum if precondition=true
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<BraginskiiElectronViscosity>
    registercomponentbraginskiielectronviscosity;
}

#endif
