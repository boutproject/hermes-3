#pragma once
#ifndef VORTICITY_H
#define VORTICITY_H

#include <bout/invert/laplacexy.hxx>
#include <bout/invert_laplace.hxx>
#include <bout/vectormetric.hxx>

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "component.hxx"

class CoupledXY;
struct PreconditionedMomentum;

/// Evolve vorticity in time
///
struct Vorticity : public NamedComponent<Vorticity> {
  /// Options
  ///
  /// - <name>
  ///   - average_atomic_mass: float, default 2.0
  ///     Weighted average ion atomic mass for polarisation current
  ///   - bndry_flux: bool, default true
  ///     Allow flows through radial (X) boundaries?
  ///   - collisional_friction: bool, default false
  ///     Damp vorticity based on mass-weighted collision frequency?
  ///   - diagnose: bool, false
  ///     Output additional diagnostics?
  ///   - diamagnetic: bool, default true
  ///     Include diamagnetic current, using curvature vector?
  ///   - diamagnetic_polarisation: bool, default true
  ///     Include ion diamagnetic drift in polarisation current?
  ///   - exb_advection: bool, default true
  ///     Include ExB advection (nonlinear term)?
  ///   - hyper_z: float, default -1.0
  ///     Hyper-viscosity in Z. < 0 means off
  ///   - laplacian: subsection
  ///     Options for the Laplacian phi solver
  ///   - phi_boundary_relax: bool, default false
  ///     Relax radial phi boundaries towards zero-gradient?
  ///   - phi_boundary_timescale: float, 1e-4
  ///     Timescale for phi boundary relaxation [seconds]
  ///   - phi_core_averagey: bool, default false
  ///     Average phi core boundary in Y? (if phi_boundary_relax)
  ///   - phi_dissipation: bool, default true
  ///     Parallel dissipation of potential (Recommended)
  ///   - poloidal_flows: bool, default true
  ///     Include poloidal ExB flow?
  ///   - sheath_boundary: bool, default false
  ///     If phi_boundary_relax is false, set the radial boundary to the sheath potential?
  ///   - split_n0: bool, default false
  ///     Split phi into n=0 and n!=0 components?
  ///   - viscosity: FieldMetric, default 0.0
  ///     Kinematic viscosity [m^2/s]
  ///   - vort_dissipation: bool, default false
  ///     Parallel dissipation of vorticity?
  ///   - damp_core_vorticity: bool, default false
  ///     Damp axisymmetric component of vorticity in cell next to core boundary
  ///   - precondition_n0: bool, default false
  ///     Precondition axisymmetric vorticity and parallel momentum. Requires split_n0=false.
  ///   - precondition_n0_couple_momentum: bool, default true
  ///     Include cross-corrections between the vorticity and momentum residuals
  ///
  Vorticity(std::string name, Options& options, Solver* solver);

  /// Give the vorticity preconditioner access to the preconditioned momentum residual.
  /// This is necessary if electron viscosity is enabled and is preconditioned, as the
  /// vorticity preconditioner solves a coupled, simplified subset of the vorticity +
  /// potential + electron momentum block.
  void bindPreconMomentum(const std::vector<std::unique_ptr<Component>>& components);

  /// Optional inputs
  /// - fields
  ///   - DivJextra    Divergence of current, including parallel current
  ///                  Not including diamagnetic or polarisation currents
  ///
  void finally(const Options& state) override;

  /// Axisymmetric vorticity + electron momentum + potential preconditioner
  void precon(const Options& state, BoutReal gamma) override;

  void outputVars(Options& state) override;

  // Save and restore potential phi
  void restartVars(Options& state) override {

    // NOTE: This is a hack because we know that the loaded restart file
    //       is passed into restartVars in PhysicsModel::postInit
    // The restart value should be used in init() rather than here
    static bool first = true;
    if (first and state.isSet("phi")) {
      first = false;
      phi = state["phi"].as<Field3D>();
    }

    // Save the potential
    set_with_attrs(state["phi"], phi,
                   {{"long_name", "plasma potential"}, {"source", "vorticity"}});
  }

  // The following are public functions for unit testing

  /// Diamagnetic term in vorticity. Note this is weighted by the mass
  /// This includes all species, including electrons
  Field3D calculatePihat(GuardedOptions allspecies);

  /// Calculates Div(Jdia) and sets energy_source for all
  /// charged species with pressure.
  Field3D calculateDivJdia(Field3D phi, GuardedOptions allspecies);

  static constexpr auto type = "vorticity";

private:
  Field3D Vort; // Evolving vorticity

  Field3D phi;                          // Electrostatic potential
  std::unique_ptr<Laplacian> phiSolver; // Laplacian solver in X-Z

  Field3D Pi_hat; ///< Contribution from ion pressure, weighted by atomic mass / charge

  bool exb_advection;            // Include nonlinear ExB advection?
  bool exb_advection_simplified; // Simplify nonlinear ExB advection form?
  bool diamagnetic;              // Include diamagnetic current?
  bool diamagnetic_polarisation; // Include diamagnetic drift in polarisation current
  BoutReal
      average_atomic_mass; // Weighted average atomic mass, for polarisaion current (Boussinesq approximation)
  bool poloidal_flows; ///< Include poloidal ExB flow?
  bool bndry_flux;     ///< Allow flows through radial boundaries?

  bool collisional_friction; ///< Damping of vorticity due to collisional friction

  bool sheath_boundary; ///< Set outer boundary to j=0?

  bool vort_dissipation;       ///< Parallel dissipation of vorticity
  bool phi_dissipation;        ///< Parallel dissipation of potential
  bool phi_sheath_dissipation; ///< Dissipation at the sheath if phi < 0
  bool damp_core_vorticity;    ///< Damp axisymmetric component of vorticity

  bool phi_boundary_relax;           ///< Relax boundary to zero-gradient
  BoutReal phi_boundary_timescale;   ///< Relaxation timescale [normalised]
  BoutReal phi_boundary_last_update; ///< Time when last updated
  bool phi_core_averagey;            ///< Average phi core boundary in Y?

  bool split_n0;                        // Split phi into n=0 and n!=0 components
  std::unique_ptr<LaplaceXY> laplacexy; // Laplacian solver in X-Y (n=0)

  struct N0Solver {
    explicit N0Solver(Options& options);
    ~N0Solver();
    Options& options;
    bool sheath, check, couple_momentum;
    BoutReal dissipation;
    int reuse_steps;
    const PreconditionedMomentum* momentum{
        nullptr}; // Owned by the electron momentum component
    std::unique_ptr<CoupledXY> solver;
    struct System;
    std::unique_ptr<System> system; // Created once the state supplies the active fields
  };
  std::optional<N0Solver> n0_solver;

  Coordinates::FieldMetric Bsq;       // SQ(coord->Bxy())
  VectorMetric Curlb_B;               // Curvature vector Curl(b/B)
  BoutReal hyper_z;                   ///< Hyper-viscosity in Z
  Coordinates::FieldMetric viscosity; ///< Kinematic viscosity
  Field3D viscous_heating;            ///< Heating due to kinematic viscosity
  bool include_viscosity;             ///< Is viscosity > 0?

  // Diagnostic outputs
  Field3D DivJdia, DivJcol; // Divergence of diamagnetic and collisional current

  bool diagnose; ///< Output additional diagnostics?

  /// Optional inputs
  ///
  /// - species
  ///   - pressure and charge => Calculates diamagnetic terms [if diamagnetic=true]
  ///   - pressure, charge and mass => Calculates polarisation current terms [if
  ///   diamagnetic_polarisation=true]
  ///   - density, charge, and collision_frequency => Calculate damping due to friction
  ///   [if collisional_friction=true]
  ///
  /// Sets in the state
  /// - species
  ///   - [if has pressure and charge and diamagnetic=true]
  ///     - energy_source
  /// - fields
  ///   - vorticity
  ///   - phi         Electrostatic potential
  ///   - DivJdia     Divergence of diamagnetic current [if diamagnetic=true]
  ///   - DivJcol     [if collisional_friction=true]
  ///
  /// Note: Diamagnetic current calculated here, but could be moved
  ///       to a component with the diamagnetic drift advection terms
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<Vorticity> registercomponentvorticity;
}

#endif // VORTICITY_H
