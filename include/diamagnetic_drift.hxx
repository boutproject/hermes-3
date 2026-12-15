#pragma once
#ifndef DIAMAGNETIC_DRIFT_H
#define DIAMAGNETIC_DRIFT_H

#include <bout/vectormetric.hxx>

#include "component.hxx"
#include "domain_balance.hxx"

/// Calculate diamagnetic flows

struct DiamagneticDrift : public NamedComponent<DiamagneticDrift> {
  DiamagneticDrift(std::string name, Options& options, Solver* UNUSED(solver));

  static constexpr auto type = "diamagnetic_drift";
  void outputVars(Options& state) override { balance.output(state, component_name); }

private:
  DomainBalance balance;
  std::string component_name;
  VectorMetric Curlb_B;
  bool bndry_flux;
  Coordinates::FieldMetric diamag_form;
  Field3D bracket_factor; ///< Multiplication factor for the bracket-operator used for Fci
  Field3D logB;           ///< Log of the magnetic field

  /// For every species, if it has:
  ///  - temperature
  ///  - charge
  ///
  /// Modifies:
  ///  - density_source
  ///  - energy_source
  ///  - momentum_source
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<DiamagneticDrift> registercomponentdiamagnetic;
}

#endif // DIAMAGNETIC_DRIFT_H
