#pragma once
#ifndef EVOLVE_VORTICITY_ION_ENERGY_H
#define EVOLVE_VORTICITY_ION_ENERGY_H

#include <bout/bout_enum_class.hxx>
#include <bout/bout_types.hxx>
#include <bout/coordinates.hxx>
#include <bout/field3d.hxx>
#include <bout/invert_laplace.hxx>
#include <bout/vectormetric.hxx>

#include "component.hxx"
#include "diamagnetic_boundary.hxx"
#include "domain_balance.hxx"
#include "floor_recovery.hxx"
#include "fv_laplace_xz.hxx"
#include "guarded_options.hxx"
#include "parallel_cooling.hxx"

#include <array>
#include <limits>
#include <memory>
#include <string>
#include <vector>

BOUT_ENUM_CLASS_NS(bout::ion_energy, RadialBoundary, fixed, free_slip, no_slip,
                   no_slip_core_zero_current, no_slip_core_average);
BOUT_ENUM_CLASS_NS(bout::ion_energy, PolarisationACBoundary, neumann, dirichlet);
BOUT_ENUM_CLASS_NS(bout::ion_energy, CorePsiWall, neumann, surface_mean_dc);
BOUT_ENUM_CLASS_NS(bout::ion_energy, CoreDiamagneticFace, open, surface_mean);
BOUT_ENUM_CLASS_NS(bout::ion_energy, CoreReynoldsAC, open, closed);

namespace bout::ion_energy {
/// All radial settings are derived once from the two boundary enums.
struct RadialBoundaryModel {
  /// True for nonperiodic X, enabling physical radial walls and wall-state storage.
  bool walls{false};
  /// Selected potential/vorticity wall model; fixed retains the initial midpoint.
  RadialBoundary mode{RadialBoundary::fixed};
  /// Radial condition on the Z-dependent part of the auxiliary potential chi.
  PolarisationACBoundary chi_ac{PolarisationACBoundary::neumann};
  /// Evolve the stored mean wall potential for no_slip; otherwise its rate is zero.
  bool evolve_wall_potential{false};
  /// Impose zero vorticity midpoint for free_slip; otherwise use Neumann guards.
  bool vorticity_wall_zero{false};
  /// Retain viscous current through free_slip walls; otherwise close its X faces.
  bool viscous_wall_flux{false};
  /// Average inner-wall potential midpoints and rates over a closed core Y surface.
  /// True only on first-X ranks with physical walls and periodic Y at xstart.
  bool core_flux_surface_average{false};
  /// Positive no_slip relaxation velocity, normalised by Lnorm * Omega_ci.
  /// Multiplies the inward normal potential derivative to give the wall rate.
  BoutReal phi_boundary_velocity{0.0};
  /// Potential inverse flags: INVERT_SET uses the supplied wall guard values.
  int phi_flags{INVERT_SET};
  /// Auxiliary inverse flags: homogeneous DC Dirichlet with AC Neumann
  /// (INVERT_AC_GRAD) or AC Dirichlet (0), as selected by chi_ac.
  int chi_flags{INVERT_AC_GRAD};
};

/// Copy the adjacent physical pressure value to every radial guard layer.
/// Physical Y rows and X walls only; interior and periodic X are preserved.
void applyNeumannPressureBoundary(Field3D& f);
/// Compatibility entry point for radial Neumann pressure guards.
inline void applyWallPressureBoundary(Field3D& f) { applyNeumannPressureBoundary(f); }
/// Neumann vorticity, or zero midpoint for a stress-free wall; all X guards.
void applyVorticityWallBoundary(Field3D& w, bool midpoint_zero);

/// Area-integrated X-Z fluxes, oriented towards increasing coordinate.
/// x(i,j,k) is face (i+1/2,j,k); z(i,j,k) is face (i,j,k+1/2).
/// Physical cells and their adjacent faces are defined; outer guards are unused.
struct XZFaceFluxes {
  Field3D x;
  Field3D z;
};
/// Geometric diagonal/cross faces, including the transverse dy factor.
XZFaceFluxes perpendicularFaces(const Field3D& a, const Field3D& f);
/// Close only physical X wall rows; periodic/inter-rank faces are preserved.
void closeRadialFaces(XZFaceFluxes& flux);
/// Conservative X-Z operator, including the cross metric g13.
Field3D Div_a_Grad_perp_XZ(const Field3D& a, const Field3D& f, bool bndry_flux = true);
/// Face-based energy density consistent with Div_a_Grad_perp_XZ.
Field3D kineticEnergyPerp(const Field3D& a, const Field3D& f);
/// Full-vorticity MC advection plus compact central R = G_impl - omega*v_E.
/// R reads one radial potential guard; MC reads two vorticity guards.
/// Advective X-wall flux is zero for Z-uniform reflected midpoints; R retains
/// two-point wall gradients. No boundary filling or communication occurs.
XZFaceFluxes reynoldsFaceFluxes(const Field3D& c, const Field3D& vorticity,
                                const Field3D& phi, const Field3D& psi);
/// Conservative divergence on physical cells. Optional weights are averaged
/// across each face after reconstruction, with Neumann physical wall guards;
/// the supplied fluxes and weights are preserved.
Field3D divergence(const XZFaceFluxes& flux, const Field3D* weight = nullptr);
/// Half the sum of flux times the increasing-coordinate potential jump on
/// each cell face, divided by cell volume. Uses the same face index convention.
Field3D faceWork(const XZFaceFluxes& flux, const Field3D& potential);
/// Estimate the inward wall derivative from an encoded arithmetic midpoint.
///
/// Reflection sets phi_guard = 2 * phi_midpoint - phi0, so this is the centred
/// face derivative (phi0 - phi_guard) / dx0. With the guard centre mirrored
/// across the face, this is the finite-volume wall-face gradient. For a solved
/// finite-volume potential it converges at second order to the true wall flux
/// by discrete conservation. A sampled quadratic does not encode that solve.
///
/// @param phi_midpoint Arithmetic mean of guard and interior potential, normally
///                     averaged over Z; this is the value stored in Vort guards.
/// @param phi0 Potential in the first interior cell, normally averaged over Z.
/// @param dx0 Positive x-coordinate spacing of the first interior cell.
/// @returns Potential derivative per unit x-coordinate distance, directed into
///          the domain at either wall. The physical normal metric is not applied.
BoutReal wallInwardDerivative(BoutReal phi_midpoint, BoutReal phi0, BoutReal dx0);

/// Impose DC midpoint Dirichlet and the selected AC radial condition on chi.
///
/// Each radial guard layer reflects the corresponding interior layer's Z mean
/// about the supplied DC value. AC fluctuations are retained for Neumann
/// or reflected for zero-midpoint Dirichlet.
/// Interior cells are preserved. All local Y rows are processed at physical X
/// boundaries; periodic X leaves the field unchanged.
///
/// @param[in,out] chi Auxiliary potential whose radial guard cells are updated.
/// @param ac Radial condition on Z-dependent fluctuations.
/// @param dc_inner Inner wall DC values in chi's units, indexed by local Y.
///                 If supplied, the array must contain LocalNy entries;
///                 nullptr specifies a zero DC midpoint.
/// @param dc_outer Outer wall DC values, with the same convention as dc_inner.
/// @throws BoutException If a nonperiodic X mesh lacks complete periodic Z lines.
void applyPolarisationBoundary(Field3D& chi, PolarisationACBoundary ac,
                               const std::vector<BoutReal>* dc_inner = nullptr,
                               const std::vector<BoutReal>* dc_outer = nullptr);

/// Approximate the auxiliary potential with a fixed sequence of spectral solves.
///
/// Starting from zero, perform one initial solve plus the requested number of
/// finite-volume defect corrections. DC wall values enter through the FV residual;
/// spectral corrections use homogeneous boundaries. The result depends on these inputs
/// and the mesh, with no initial guess retained from earlier RHS evaluations.
///
/// @param coefficient Boussinesq coefficient c in L(chi) = div(c grad_perp chi).
/// @param rhs Selected current-continuity RHS to reproduce with L(chi), excluding
///            encoded wall-state rates. Only interior cells supply the residual.
/// @param[in,out] inverse Spectral approximate inverse configured for coefficient
///                       and the appropriate homogeneous correction boundaries.
/// @param corrections Nonnegative number of FV corrections after the first solve.
/// @param ac Radial condition on Z-dependent fluctuations.
/// @param dc_inner Optional inner wall DC values, as in applyPolarisationBoundary.
/// @param dc_outer Optional outer wall DC values, as in applyPolarisationBoundary.
/// @returns A new chi field with the requested radial guards imposed. A finite
///          correction count can leave a nonzero FV residual; coefficient and rhs
///          fields are preserved.
/// @throws BoutException If corrections is negative or the boundary mesh is invalid.
Field3D fixedPolarisationPotential(const Field3D& coefficient, const Field3D& rhs,
                                   Laplacian& inverse, int corrections,
                                   PolarisationACBoundary ac,
                                   const std::vector<BoutReal>* dc_inner = nullptr,
                                   const std::vector<BoutReal>* dc_outer = nullptr);
} // namespace bout::ion_energy

/// Evolves vorticity and ion total energy
///
/// These are evolved together because the ion perpendicular kinetic energy
/// depends on the ion pressure through the diamagnetic drift.
/// Viscous loss of perpendicular kinetic energy heats ions through the recovered
/// thermal-energy partition, with the electron share transferred explicitly.
/// All species energy_source fields supply thermal energy. Electron pressure
/// must be evolved by evolve_pressure; electron parallel electrical work is
/// accounted for by the electron momentum equation.
///
struct EvolveVorticityIonEnergy : public NamedComponent<EvolveVorticityIonEnergy> {
  ///
  /// # Inputs
  ///
  /// - <name>
  ///   - radial_boundary      fixed (default), free_slip or no_slip
  ///   - phi_boundary_velocity  Required positive velocity [m/s] for no_slip
  ///
  /// Requires an explicit conservative polarisation_drift companion.
  ///
  ///   - average_atomic_mass  Boussinesq reference atomic mass, default 2.0
  ///   - density_floor        Minimum normalised total ion density, default 1e-7
  ///   - diagnose             Output additional diagnostic fields? Default false
  ///   - poloidal_flows       Include poloidal ExB flows? Default false
  ///   - viscosity            Kinematic viscosity [m^2/s], default 0.0
  ///   - parallel_cooling_epsilon  Total ion pressure scale [Pa] suppressing net
  ///                              parallel thermal cooling; default 0 disables it.
  ///   - hyper_z: float, default -1.0
  ///     Hyper-viscosity in Z. < 0 means off
  ///   - phi_max_iterations   Recovery iteration limit, default 100
  ///   - phi_atol             Potential convergence scale [eV], default 1.0
  ///   - phi_rtol             Recovery relative tolerance, default 1e-3
  ///   - vort_atol            Normalised vorticity residual tolerance, default 1e-10
  ///   - phi_reset_initial_guess  Use the same starting guess each time?
  ///   - phi_relaxation       adaptive (default) or none wall pressure update
  ///   - phi_relaxation_min   Minimum adaptive factor, default 0.2
  ///   - laplacian            Approximate potential inverse options
  /// Auxiliary boundary, correction count and inverse options belong to drift.
  ///
  EvolveVorticityIonEnergy(std::string name, Options& options, Solver* solver);

  ///
  /// Completed-state inputs used during finalisation
  ///
  /// - species
  ///   - <name>
  ///     - density, pressure, temperature, AA and charge for each charged ion
  ///     - velocity. Optional; enables parallel energy flux and source conversion
  ///     - energy_source. Thermal energy, excluding parallel kinetic energy
  ///     - density_source and momentum_source. Optional external source conversion
  /// - fastest_wave. Optional parallel numerical wave speed; otherwise sqrt(T/AA)
  /// - sound_speed. Completed collective sound speed; required by phi_dissipation
  ///
  void finally(const Options& state) override;

  // Save and restore potential phi
  void restartVars(Options& state) override;

  void outputVars(Options& state) override;

  static constexpr auto type = "evolve_vorticity_ion_energy";

private:
  bool restore_phi_on_restart{true}; ///< Read restart phi only on the first hook call
  Field3D Vort;                      ///< Solver vorticity; radial boundaries store phi
  Field3D vorticity{0.0};            ///< Physical vorticity, including ordinary guards
  Field3D Eion;                      ///< Evolving ion energy
  FloorRecovery floor_recovery;
  ParallelCooling parallel_cooling;
  Field3D parallel_cooling_source, parallel_thermal_rate;
  Field3D Eion_unfloored, floor_energy_source;

  Field3D ion_KE_parallel; ///< Parallel ion kinetic energy K_||i
  Field3D ion_KE_perp;     ///< Perpendicular ion kinetic energy K⊥

  BoutReal average_atomic_mass;     ///< Fixed Boussinesq reference atomic mass
  bool poloidal_flows;              ///< Include poloidal (Y) flows?
  bool phi_dissipation;             ///< Numerical parallel potential damping
  Field3D ion_phi_dissipation{0.0}; ///< Numerical physical-cell vorticity rate
  BoutReal density_floor;           ///< Used to calculate Ti

  bool include_viscosity;                ///< Was kinematic viscosity specified?
  Coordinates::FieldMetric viscosity;    ///< Normalised kinematic viscosity
  Field3D viscous_heating{0.0};          ///< Discrete Phi DivJviscous - DivEviscous
  Field3D electron_viscous_heating{0.0}; ///< Electron mass fraction of viscous heating

  BoutReal hyper_z; ///< Hyper-viscosity in Z

  Field3D phi{0.0}; ///< Electrostatic potential ϕ
  Field3D Pi_sum;   ///< Total ion pressure

  // Starting guess for potential recovery, updated only at outputs
  Field3D phi_guess{0.0};         ///< Potential at the last output state
  Field3D ion_KE_perp_guess{0.0}; ///< K⊥ at the last output state
  bool have_solution{false};      ///< phi and ion_KE_perp hold a converged solution
  int phi_iterations{0};          ///< Iterations used in the last potential recovery
  int phi_iterations_max{0}, phi_cap_hits{0}, phi_rhs_fails{0};
  BoutReal phi_cap_error_max{0};
  Field3D thermal_margin{0.0};
  BoutReal thermal_margin_min{std::numeric_limits<BoutReal>::infinity()};
  BoutReal thermal_negative_fraction{0}, thermal_deficit{0};
  std::array<int, 3> thermal_min_location{-1, -1, -1};
  void recordThermalMargin();
  Field3D psi; ///< Pressure potential Σ A_s p_s / (Abar Z_s)
  Field3D Ti;  ///< Common ion temperature
  Coordinates::FieldMetric boussinesq_coeff; ///< c = mass / B^2
  /// Static bilinear coefficients of J*R, four per face direction, ordered
  /// Phi_x*phi_x, Phi_x*phi_z, Phi_z*phi_x, Phi_z*phi_z.
  std::array<Coordinates::FieldMetric, 8> reynolds_coefficients;
  std::unique_ptr<Laplacian> phiSolver; ///< Spectral inverse in X-Z
  std::unique_ptr<FVLaplaceXZ> phiFVSolver;
  std::string phi_solver;

  bout::ion_energy::RadialBoundaryModel radial_model;
  std::vector<BoutReal> wall_rate_inner; ///< Current inner wall dphi/dt, by local y
  std::vector<BoutReal> wall_rate_outer; ///< Current outer wall dphi/dt, by local y
  bool uniform_core_wall{false}, core_wall_owner{false};
  bout::ion_energy::CorePsiWall core_psi_wall;
  bout::ion_energy::CoreDiamagneticFace core_diamagnetic_face;
  bout::ion_energy::CoreReynoldsAC core_reynolds_ac;
  bool close_diamagnetic_targets{false};
  BoutReal core_area{0.0};
  std::array<BoutReal, 2> core_pressure_means{};
  void initialiseCoreGeometry();
  void validateDiamagneticBoundaryGeometry() const;
  void applyPsiBoundary();
  void updateCorePressureMeans(const Field3D& electron_pressure);
  void outputCoreHybridState(Options& output) const;
  void updateTargetCurrent(const Options& state);
  void outputTargetCurrent(Options& output) const;
  std::array<Field3D, 2> target_parallel_current, target_area, target_phi;
  std::array<std::unique_ptr<bout::ion_energy::DiamagneticBoundary>, 2>
      diamagnetic_boundaries;
  Field3D diamagnetic_phi, diamagnetic_psi;
  BoutReal core_projection_change{0.0};
  void projectCoreBoundaryState();
  void outputCoreWallState(Options& output) const;

  int phi_max_iterations; ///< Maximum number of Vort,E -> phi, Pi iterations
  BoutReal phi_atol;      ///< Absolute tolerance on phi
  BoutReal phi_rtol;      ///< Relative tolerance on phi
  BoutReal vort_atol;     ///< Absolute tolerance on forward vorticity residual
  BoutReal phi_accept_factor;
  bool phi_reset_initial_guess; ///< Reset the initial guess each time?
  bool phi_relaxation_adaptive{false};
  BoutReal phi_relaxation_min{0.2};
  BoutReal phi_relaxation_alpha{1.0}, phi_relaxation_lambda{0.0};
  BoutReal phi_relaxation_alpha_min{1.0};

  VectorMetric Curlb_B; // Curvature vector Curl(b/B)

  // Divergence of currents
  Field3D DivJdia;            ///< Divergence of diamagnetic current
  Field3D reynolds_work;      ///< Face work of the X-Z Reynolds current
  Field3D DivJReynolds;       ///< Divergence of Reynolds stress current
  Field3D DivJviscous{0.0};   ///< Divergence of nu grad_perp(Vort)
  Field3D viscous_x{0.0};     ///< Increasing-coordinate stress faces
  Field3D diamagnetic_x{0.0}; ///< Centred increasing-coordinate radial current

  // Divergence of energy fluxes (polarisation is read from completed state)
  Field3D DivEExB;      ///< E×B advection of total ion energy, including Kperp
  Field3D DivEelectric; ///< Divergence of ion electrical work Div(phi (Jpar + Jdia))
  Field3D Jpar_i{0.0}, Jpar_e{0.0};        ///< Completed currents including target guards
  Field3D DivEdiamagnetic, phi_Div_Jdia_e; ///< Recovery-stage diamagnetic work
  BoutReal electron_diamagnetic_power{0.0}; ///< Integral of Div(phi Jdia_e)
  Field3D DivEparallel; ///< Divergence of parallel ion enthalpy and kinetic energy flux
  Field3D DivEviscous{0.0}; ///< Diagnostic Phi stress flux; work is carried by DivEpol

  Field3D phi_Div_Je;        ///< Energy transferred to/from electrons
  Field3D electron_exb_work; ///< Thermal work -Jdia_e dot Grad(phi)

  Field3D Eion_src; ///< Ion energy sources from other components
  Options energy_source_diagnostics;

  bool diagnose; ///< Output additional diagnostics?

  Field3D external_heating; ///< External heating power
  DomainBalance balance;

  /// Inputs
  /// - species
  ///   - <name>
  ///     - AA and charge
  ///     - density
  ///     - velocity and momentum (optional)
  ///   - e
  ///     - pressure
  ///     - momentum and AA (optional parallel current)
  ///     - density and AA (optional viscous heating partition)
  ///
  /// Sets
  /// - species
  ///   - <name>
  ///     - pressure
  ///     - temperature
  /// Adds
  /// - species:<ion>:density_source and momentum_source (polarisation transport)
  /// - species:e:energy_source (diamagnetic work and optional viscous heating)
  /// Sets
  /// - fields:phi and fields:vorticity
  ///
  void transform_impl(GuardedOptions& state) override;

  /// Encode the initial or legacy-restart phi wall values in the solver state.
  ///
  /// Reads phi's interior and adjacent radial guard values and averages their
  /// midpoints over Z (zero on a fresh start). The inner closed-core midpoint is also
  /// averaged over the connected Y surface using wall-face J dy weights.
  /// Writes that midpoint to every radial Vort guard column and Z cell at each
  /// physical Y row, after zeroing all Vort boundary cells. Interior Vort is
  /// preserved; Y boundary storage remains zero. Used for every wall mode.
  void initialiseBoundaryState();

  /// Restore phi's radial midpoint conditions during potential recovery.
  ///
  /// Reads the Z mean of Vort's first radial guard column as the stored wall
  /// value, using its J dy-weighted surface average at an averaged core wall.
  /// Writes phi_guard = 2 * midpoint - phi_interior and copies that value into
  /// the remaining radial guards at physical Y rows. Neither interior phi nor
  /// solver Vort is modified. Does nothing for periodic X.
  void applyPotentialBoundary();

  /// Compute the current relaxation rates before the auxiliary chi solve.
  ///
  /// Reads the encoded Vort midpoints, the converged phi in the first interior
  /// cell, the model's normalised phi_boundary_velocity, and mesh dx/g11. Uses Z means
  /// and the centred inward face derivative to compute kappa * grad_n(phi).
  /// At an averaged core wall, both the midpoint and physical derivative use
  /// wall-face J dy-weighted Y averages over the connected surface.
  ///
  /// Overwrites wall_rate_inner and wall_rate_outer, indexed by local Y, in
  /// normalised potential/time units. Unused walls and Y guard entries are zero.
  /// These rates supply chi's DC wall values and finally()'s boundary RHS.
  /// Fixed and free-slip rates are zero. Preserves phi/Vort
  /// and recomputes every rate without retaining earlier RHS results.
  void computeWallRates();

  /// Write the precomputed midpoint rates into the time solver's boundary RHS.
  ///
  /// Reads wall_rate_inner and wall_rate_outer from the current transform_impl()
  /// evaluation. Writes each rate into every physical radial ddt(Vort) guard
  /// column and Z cell at its local physical Y row. Preserves interior and Y
  /// boundary derivatives, which finally() must initialise separately. No wall
  /// physics or MPI reduction is performed here; periodic X leaves the RHS alone.
  void writeWallRates();

  /// Shared viscous current, energy flux and heating, using physical vorticity guards.
  void calculateViscosity();

  /// Sum thermal sources and kinetic energy changes from momentum and particle sources
  Field3D sumIonEnergySources(const Options& allspecies) const;

  /// Use the Laplacian as a preconditioner for a finite-volume residual step.
  Field3D correctPotential(const Field3D& rhs, const Field3D& potential) const;
  Field3D correctPotential(const Field3D& rhs, const Field3D& potential,
                           Laplacian& approximate_inverse) const;

  /// Calculate ion perpendicular kinetic energy, K⊥ = 1/2 c |∇⊥Φ|^2
  ///
  /// Uses the same geometric faces as the forward vorticity operator, including
  /// wall gradients and g13, so discrete integration by parts includes boundary work.
  ///
  Field3D calculateKEperp(const Field3D& phi, const Field3D& psi) const;

  /// Store the most recent converged potential and perpendicular kinetic energy
  /// as the starting guess for subsequent right-hand-side evaluations.
  ///
  /// Called from outputVars after an RHS evaluation at the accepted output state.
  /// The guess remains fixed between outputs, including during each step's
  /// nonlinear and linear iterations, so the RHS is deterministic within a step.
  void acceptWarmStart();
};

namespace {
RegisterComponent<EvolveVorticityIonEnergy> registercomponentevolvevorticityionenergy;
}

#endif // EVOLVE_VORTICITY_ION_ENERGY_H
