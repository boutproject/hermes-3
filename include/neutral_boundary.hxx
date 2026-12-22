#pragma once
#ifndef NEUTRAL_BOUNDARY_H
#define NEUTRAL_BOUNDARY_H

#include "component.hxx"

/// Per-species boundary condition for neutral particles at
/// sheath (Y) boundaries.
///
/// Sets boundary conditions:
/// - Free boundary conditions on logarithm
///   of density, temperature and pressure
/// - No-flow boundary conditions on velocity
///   and momentum.
///
/// Adds an energy sink corresponding to a flux of heat to the walls.
///
/// Heat flux into the wall is
///   q = gamma_heat * n * T * v_th
///
/// where v_th = sqrt(eT/m) is the thermal speed
///
struct NeutralBoundary : public NamedComponent<NeutralBoundary> {
  NeutralBoundary(std::string name, Options& options, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "neutral_boundary";

private:
  BoutReal Tnorm; // Temperature normalisation [eV]

  BoutReal target_energy_refl_factor, sol_energy_refl_factor,
      pfr_energy_refl_factor; ///< Fraction of energy retained after reflection
  BoutReal target_fast_refl_fraction, sol_fast_refl_fraction,
      pfr_fast_refl_fraction; ///< Fraction of neutrals undergoing fast reflection

  /// Temperature of thermally reflected (Franck-Condon) neutrals, normalised.
  /// Set in eV by the option `thermal_refl_temperature` (default 3 eV)
  BoutReal thermal_refl_temperature;

  Field3D target_energy_source, wall_energy_source; ///< Diagnostic for power loss

  Field2D is_pump;                ///< Spatial mask of pumped wall cells
  BoutReal pump_refl_factor{1.0}; ///< Unpumped fraction reflecting at pumped walls
  bool pump_target{false};        ///< Active neutral pump on target boundaries?
  bool pump_sol{false};           ///< Active neutral pump on SOL boundary?
  bool pump_pfr{false};           ///< Active neutral pump on PFR boundary?

  bool diagnose; ///> Save diagnostic variables?

  bool lower_y; ///< Boundary condition at lower y?
  bool upper_y; ///< Boundary condition at upper y?
  bool sol;     ///< Boundary condition at sol?
  bool pfr;     ///< Boundary condition at pfr?

  ///
  /// state
  ///  - species
  ///    - <name>
  ///      - density       Free boundary
  ///      - temperature   Free boundary
  ///      - pressure      Free boundary
  ///      - velocity [if set] Zero boundary
  ///      - momentum [if set] Zero boundary
  ///      - energy_source  Adds wall losses
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<NeutralBoundary> registercomponentneutralboundary;
}

#endif // NEUTRAL_BOUNDARY_H
