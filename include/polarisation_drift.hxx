#pragma once
#ifndef POLARISATION_DRIFT_H
#define POLARISATION_DRIFT_H

#include <bout/bout_types.hxx>
#include <bout/coordinates.hxx>
#include <bout/field3d.hxx>
#include <bout/options.hxx>

#include "component.hxx"
#include "evolve_vorticity_ion_energy.hxx"
#include "fv_laplace_xz.hxx"
#include "guarded_options.hxx"

#include <memory>
#include <string>

class Laplacian;

BOUT_ENUM_CLASS_NS(bout::polarisation, Implementation, legacy, conservative);
BOUT_ENUM_CLASS_NS(bout::polarisation, TransportWeights, central, upwind);

/// Selects legacy potential-flow or conservative total-ion-energy transport.
/// Conservative mode requires evolve_vorticity_ion_energy and consumes its
/// recovery, Reynolds and wall-state fields independently of diagnostics.
///
/// Calculates polarisation drift terms for all charged species, both
/// ions and electrons.
///
/// Approximates the polarisation drift by a generalised flow potential `phi_pol`
///
///  v_pol = - (A / (Z * B^2)) * Grad_perp(phi_pol)
///
/// phi_pol is approximately the time derivative of the electric potential
/// in the frame of the flow, plus an ion diamagnetic contribution
///
/// phi_pol is calculated using:
///
/// Div(mass_density / B^2 * Grad_perp(phi_pol)) = Div(Jpar) + Div(Jdia) + ...
///
/// Where the divergence of currents on the right is calculated from:
///  - species[...]["momentum"] The parallel momentum of charged species
///  - DivJdia,   diamagnetic current, calculated in vorticity component
///  - DivJcol    collisional current, calculated in vorticity component
///  - DivJextra  Other currents, eg. 2D parallel closures
///
/// The mass_density quantity is the sum of density * atomic mass for all
/// charged species (ions and electrons)
struct PolarisationDrift : public NamedComponent<PolarisationDrift> {
  //
  PolarisationDrift(std::string name, Options& options, Solver* UNUSED(solver));

  void outputVars(Options& state) override;

  // The following functions are public for unit testing

  /// Calculate divergence of all currents except polarisation
  Field3D calcDivJ(GuardedOptions& state);

  /// Calculate energy exchange term nonlinear in pressure
  /// due to compression of polarisation drift
  ///   (3 / 2) ddt(Pi) += (Pi * m_i / n0 / Z) * DivJ
  ///
  /// Adds energy_source for all species that have charge, mass and pressure
  /// Throws a BoutException if boussinesq=true
  ///
  /// This should NOT be enabled if total ion energy is evolved,
  /// since in that case this energy transfer is internal.
  void diamagneticCompression(GuardedOptions& state, Field3D DivJ);

  /// Solve for time derivative of potential
  /// Using Div(mass_density / B^2 Grad_perp(dphi/dt)) = DivJ
  Field3D calcMassDensity(GuardedOptions& state);

  /// Calculate poloidal drift potential-flow approximation
  Field3D calcPolFlowPotential(Field3D mass_density, Field3D DivJ);

  /// Polarisation drift approximated by a potential flow
  ///
  /// v_p = - (m_i / (Z_i * B^2)) * Grad(phi_pol)
  ///
  /// Sets density_source, energy_source and momentum_source
  /// for all species with mass and charge.
  void polarisationAdvection(GuardedOptions& state, Field3D phi_pol);

  static constexpr auto type = "polarisation_drift";

private:
  bout::polarisation::Implementation implementation;
  bout::ion_energy::RadialBoundaryModel radial_model;
  Coordinates::FieldMetric boussinesq_coeff;
  bool poloidal_flows{false};
  BoutReal polarisation_density_threshold{0.0};
  bout::polarisation::TransportWeights transport_weights;
  BoutReal densityLimiter(BoutReal mass_density) const;
  int polarisation_corrections{10}, chi_iterations{0};
  std::string chi_solver;
  std::unique_ptr<FVLaplaceXZ> chiFVSolver;
  BoutReal chi_residual{0.0};
  BoutReal chi_atol{1e-10}, chi_rtol{1e-8}, chi_accept_factor{100};
  int chi_cap_hits{0}, chi_rhs_fails{0};
  int chi_iterations_max{0};
  BoutReal chi_residual_max{0};
  Field3D chi{0.0}, DivJpol, DivEpol;
  Field3D DivEpol_work, DivEpol_transport, DivEpol_phi_work, DivEpol_psi_work;
  Field3D charge_mismatch, limiter;
  Field3D Jpar{0.0}, DivJpar{0.0}, current_rhs{0.0}, auxiliary_residual{0.0};
  bout::ion_energy::XZFaceFluxes polarisation_flux;
  std::map<std::string, Field3D> wall_currents;
  Field3D wall_phi, wall_psi, wall_slice_source;
  std::vector<BoutReal> wall_rate_inner, wall_rate_outer;
  bool core_row{false}, core_zero_current{false};
  bool core_ac_flux_closed{false};
  int core_x_root{0};
  Field3D core_unit_response;
  BoutReal core_conductance{0.0};
  void initialiseCoreResponse();
  void applyChiBoundary(Field3D& field) const;
  void transformConservative(GuardedOptions& state);
  void solveConservativePotential(const Field3D& rhs, const Field3D& surviving_current);
  void outputConservative(Options& state);
  std::unique_ptr<Laplacian> phiSolver; // Laplacian solver in X-Z

  Coordinates::FieldMetric Bsq; // Cached SQ(coord->Bxy())

  // Diagnostic outputs
  bool diagnose;       ///< Save diagnostic outputs?
  Field3D DivJ;        ///< Divergence of all other currents
  Field3D phi_pol;     ///< Polarisation drift potential
  Options diagnostics; ///< Other diagnostic outputs
  DomainBalance balance;

  bool boussinesq;               // If true, assume a constant mass density in Jpol
  BoutReal average_atomic_mass;  // If boussinesq=true, mass density to use
  BoutReal density_floor;        // Minimum mass density if boussinesq=false
  bool advection;                // Advect fluids by an approximate polarisation velocity?
  bool diamagnetic_polarisation; // Calculate compression terms?

  /// Inputs
  ///
  /// - species
  ///   - ...  All species with both charge and mass
  ///     - AA
  ///     - charge
  ///     - density
  ///     - momentum (optional)
  ///
  /// - fields
  ///   - DivJextra  (optional)
  ///   - DivJdia    (optional)
  ///   - DivJcol    (optional)
  ///
  /// Sets
  ///
  /// - species
  ///   - ...  All species with both charge and mass
  ///     - density_source
  ///     - energy_source    (if pressure set)
  ///     - momentum_source  (if momentum set)
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<PolarisationDrift> registercomponentpolarisationdrift;
}

#endif // POLARISATION_DRIFT_H
