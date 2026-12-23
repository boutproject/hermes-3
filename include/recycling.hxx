#pragma once
#ifndef RECYCLING_H
#define RECYCLING_H

#include "component.hxx"

/// Convert fluxes of species at boundaries
///
/// Since this must be calculated after boundary fluxes (e.g. sheath),
/// it is included as a top-level component
///
struct Recycling : public NamedComponent<Recycling> {

  /// Inputs
  ///
  ///   - <name>
  ///     - species    A comma-separated list of species to recycle
  ///   - <species>
  ///     - recycle_as  The species to recycle into
  ///     - recycle_multiplier   The recycled flux multiplier, between 0 and 1
  ///     - recycle_energy       The energy of the recycled particles [eV]
  ///
  Recycling(std::string name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "recycling";

private:
  struct RecycleChannel {
    std::string from; ///< The species name to recycle
    std::string to;   ///< Species to recycle to

    /// Flux multiplier (recycling fraction).
    /// Combination of recycling fraction and species change e.g h+ -> h2 results in 0.5
    /// multiplier
    BoutReal target_multiplier, sol_multiplier, pfr_multiplier, pump_multiplier;
    BoutReal target_energy, sol_energy,
        pfr_energy; ///< Energy of recycled particle (normalised to Tnorm)
    BoutReal target_fast_recycle_fraction, pfr_fast_recycle_fraction,
        sol_fast_recycle_fraction; ///< Fraction of ions undergoing fast reflection
    BoutReal target_fast_recycle_energy_factor, sol_fast_recycle_energy_factor,
        pfr_fast_recycle_energy_factor; ///< Fraction of energy retained by fast recycled
                                        ///< neutrals
    /// Add the kinetic energy the recycled atoms dilute, 1/2 m V^2 per atom (V = the
    /// velocity of the `to` species), to the `to` species energy source. The atoms are
    /// born at rest and the density source adds no momentum, so without this the neutral
    /// kinetic energy they dilute is lost from the total energy
    bool dilution_heating{false};
    /// Also recycle the poloidal ExB flux of `from` through the target faces
    /// (evolve_density removes it when bndry_flux and poloidal_flows are true)
    bool target_recycle_exb{false};

    // Recycling particle and energy sources for the different sources of recycling
    // These sources are per-channel and added to the `to` species
    /// Recycling density source for target recycling
    Field3D target_recycle_density_source = 0.0;
    /// Recycling energy source for target recycling
    Field3D target_recycle_energy_source = 0.0;
    /// Recycling density source for pfr + sol recycling
    Field3D wall_recycle_density_source = 0.0;
    /// Recycling energy source for pfr + sol recycling
    Field3D wall_recycle_energy_source = 0.0;
    /// Dilution heating (see dilution_heating) at the targets. It goes into the `to`
    /// species energy_source but not into target_recycle_energy_source, which post
    /// processing treats as energy brought in from the wall. Output as
    /// E<to>_target_recycle_ke
    Field3D target_recycle_ke_source = 0.0;
    /// Part of target_recycle_density_source / energy_source from the ExB target flux
    Field3D target_recycle_exb_density_source = 0.0;
    Field3D target_recycle_exb_energy_source = 0.0;
    /// Dilution heating at the sol + pfr walls. Output as E<to>_wall_recycle_ke
    Field3D wall_recycle_ke_source = 0.0;
    /// Recycling density source for pump recycling
    Field3D pump_density_source = 0.0;
    /// Recycling energy source for pump recycling
    Field3D pump_energy_source = 0.0;
  };

  std::vector<RecycleChannel> channels; // Recycling channels

  bool target_recycle{false}, sol_recycle{false}, pfr_recycle{false},
      neutral_pump{false}; ///< Flags for enabling recycling in different regions
  bool diagnose;           ///< Save additional post-processing variables?
  bool has_sheath_boundary_simple{
      false}; ///< Whether sheath_boundary_simple component is available

  BoutReal density_floor,
      pressure_floor; ///< minimum values for Nn, Pn to avoid divide by zero

  BoutReal gamma_i; /// Sheath heat transmission coefficient

  Field3D density_source,
      energy_source;          ///< Recycling particle and energy sources for all locations
  Field3D energy_flow_xlow;   ///< Cell edge fluxes used for calculating
                              ///<
                              ///< fast recycling energy source
  Field3D particle_flow_xlow; ///< Radial wall particle fluxes for recycling calc. No need
                              ///<
                              ///< to get poloidal from here, it's calculated from sheath
                              ///<
                              ///< velocity

  Field2D is_pump; ///< 1 = pump, 0 = no pump. Provided by user in
                   ///<
                   ///< grid file.
  /// Inputs
  ///
  /// - species
  ///   - <from species>
  ///     - density
  ///     - velocity
  ///     - temperature
  ///   - <to species>
  ///     - AA
  ///     - density
  ///     - pressure
  ///     - temperature
  ///     - velocity   (only if <from species>:recycle_dilution_heating and set)
  ///
  /// Outputs
  ///
  /// - species
  ///   - <species>
  ///     - density_source
  ///     - energy_source
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<Recycling> registercomponentrecycling;
}

#endif // RECYCLING_H
