#pragma once
#ifndef ANOMALOUS_DIFFUSION_H
#define ANOMALOUS_DIFFUSION_H

#include "../include/div_ops.hxx"
#include "component.hxx"

/// Add anomalous diffusion of density, momentum and energy
///
/// # Mesh inputs
///
/// D_<name>, chi_<name>, nu_<name>
/// e.g `D_e`, `chi_e`, `nu_e`
///
/// in units of m^2/s
///
struct AnomalousDiffusion : public NamedComponent<AnomalousDiffusion> {
  /// # Inputs
  ///
  /// - <name>
  ///   - anomalous_D    This overrides D_<name> mesh input
  ///   - anomalous_chi  This overrides chi_<name>
  ///   - anomalous_nu   Overrides nu_<name>
  ///   - anomalous_sheath_flux  Allow anomalous flux into sheath?
  //                             Default false.
  ///   - anomalous_viscous_heating  Turn the parallel kinetic energy that the
  ///                                anomalous momentum terms remove into heat?
  ///                                Default false.
  AnomalousDiffusion(std::string name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "anomalous_diffusion";

private:
  std::string name; ///< Species name

  bool diagnose;                           ///< Outputting diagnostics?
  bool include_D, include_chi, include_nu; ///< Which terms should be included?
  Coordinates::FieldMetric anomalous_D;    ///< Anomalous density diffusion coefficient
  Coordinates::FieldMetric anomalous_chi;  ///< Anomalous thermal diffusion coefficient
  Coordinates::FieldMetric anomalous_nu;   ///< Anomalous momentum diffusion coefficient

  bool anomalous_sheath_flux; ///< Allow anomalous diffusion into sheath?

  /// Heat the species by the parallel kinetic energy the anomalous momentum terms take
  /// out (upwind mixing of the D flux, the nu viscosity), so total energy is conserved
  bool viscous_heating{false};

  // energy channels, only filled when diagnose is on
  Field3D E_anomalous_D;   ///< energy carried by particle diffusion (3/2 T D)
  Field3D E_anomalous_chi; ///< thermal diffusion (chi N grad T)
  Field3D E_anomalous_visc; ///< heating from the anomalous momentum terms (viscous_heating)

  std::shared_ptr<FCI::dagp_fv> dagp_op; ///< Perp. diffusion operator for Fci

  /// Inputs
  /// - species
  ///   - <name>
  ///     - AA
  ///     - density
  ///     - temperature  (optional)
  ///     - velocity     (optional)
  ///
  /// Sets in the state
  ///
  /// - species
  ///   - <name>
  ///     - density_source
  ///     - momentum_source
  ///     - energy_source
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<AnomalousDiffusion> registercomponentanomalousdiffusion;
}

#endif // ANOMALOUS_DIFFUSION_H
