#pragma once
#ifndef BRAGINSKII_CONDUCTION_H
#define BRAGINSKII_CONDUCTION_H

#include <map>
#include <string>
#include <vector>

#include <bout/bout_types.hxx>
#include <bout/field3d.hxx>
#include <bout/options.hxx>

#if BOUT_HAS_PETSC
#include <bout/petsc_operators.hxx>
#endif

#include "component.hxx"

/// Calculates parallel heat conduction due to collisions
///
/// NOTE: This is global as that is the only way to ensure it gets run
/// after all collisions have been calculated. Logically this should
/// really apply species-by-species, but we can't do that until we
/// have dynamic ordering to make sure collision rates get calculated
/// first.
struct BraginskiiConduction : public NamedComponent<BraginskiiConduction> {
  ///
  /// # Inputs
  ///
  /// - <component name>
  ///   - diagnose                     Output additional diagnostic fields?
  ///   - kappa_coefficient            Heat conduction constant. Default is 3.16 for
  ///                                  electrons, 3.9 otherwise
  ///   - kappa_limit_alpha            Flux limiter, off by default.
  ///   - kappa_timescale_limit        Limit kappa_par so that the conduction timescale
  ///                                  between two cells is higher than this limit.
  ///                                  Off by default; 1e-8 (10 ns) was found to work
  ///                                  well for electrons in testing.
  ///   - timescale_limit_closed_only  Apply kappa_timescale_limit only on closed
  ///                                  field lines? Default true in FV, false with FCI.
  ///   - conduction_collisions_mode   Can be multispecies: all collisions, or braginskii:
  ///                                  self collisions and ie
  ///
  /// - <species name>
  ///   - type                         Checks whether energy or pressure are evolved
  ///   - thermal_conduction           Include parallel heat conduction? Default is true
  ///   - conduction_magnetic_flutter  Include magnetic-flutter conduction when
  ///                                  Apar_flutter is set? Default is true
  ///
  BraginskiiConduction(const std::string& name, Options& alloptions, Solver*);

  /// Add extra fields for output, or set attributes e.g docstrings
  void outputVars(Options& state) override;

  static constexpr auto type = "braginskii_conduction";

private:
  std::map<std::string, Field3D> all_nu;        ///< Collision frequency for conduction
  std::map<std::string, Field3D> all_kappa_par; ///< Parallel heat conduction coefficient
  std::map<std::string, std::string>
      all_conduction_collisions_mode; ///< Collision selection, either multispecies or
                                      ///< braginskii
  std::map<std::string, std::vector<std::string>>
      all_collision_names; ///< Collisions used for collisionality
  std::map<std::string, BoutReal>
      all_kappa_coefficient; ///< Leading numerical coefficient in parallel heat flux
                             ///< calculation
  std::map<std::string, BoutReal> all_kappa_limit_alpha; ///< Flux limit if >0
  std::map<std::string, BoutReal>
      all_kappa_timescale_limit; ///< Timescale limiter time if > 0, normalised
  std::map<std::string, bool>
      all_timescale_limit_closed_only; ///< Timescale limiter on closed field lines only?
  std::map<std::string, Field3D>
      all_kappa_par_unlimited; ///< kappa_par before the flux and timescale limiters
  std::map<std::string, Field3D>
      all_kappa_par_fluxlim_max; ///< Largest kappa_par the flux limiter allows
  std::map<std::string, Field3D>
      all_kappa_par_timelim_max; ///< Largest kappa_par the timescale limiter allows
  std::map<std::string, Field3D>
      all_flow_ylow_conduction; ///< Conduction energy flow diagnostics
  /// Save more diagnostics?
  std::map<std::string, bool> all_diagnose;
  std::map<std::string, bool> all_conduction_magnetic_flutter;

  bool use_petsc_operator; ///< Use Petsc operators for parallel heat conduction?

#if BOUT_HAS_PETSC
  PetscOperators::Parallel
      petsc_parallel; ///< Petsc parallel operator object used for conduction
#endif

  /// Calculate conduction of energy for each species where this has been turned on.
  ///
  /// Uses
  ///   - species
  ///     - <name>
  ///       - AA
  ///       - collision_frequencies
  ///       - density
  ///       - temperature
  ///       - pressure
  ///
  /// Modifies
  ///   - species
  ///     - <name>
  ///       - energy_source     Conduction contribution to energy evolution
  ///       - kappa_par         The parallel heat conduction coefficient
  ///       - energy_flow_ylow  Energy flow diagnostics.
  ///
  void transform_impl(GuardedOptions& state) override;

  bout::ConductionMethod conduction_method{bout::ConductionMethod::Original};
};

namespace {
RegisterComponent<BraginskiiConduction> registercomponentbraginskiiconduction;
}

#endif // BRAGINSKII_CONDUCTION_H
