#pragma once
#ifndef ADHOCPOTENTIAL_H
#define ADHOCPOTENTIAL_H

#include "component.hxx"
#include "guarded_options.hxx"

#include "bout/bout_types.hxx"
#include "bout/field3d.hxx"
#include "bout/invert_laplace.hxx"

#include <memory>
#include <string>

struct AdhocPotential : public NamedComponent<AdhocPotential> {
  /// Options

  AdhocPotential(std::string name, Options& options, Solver* UNUSED(solver));

  void outputVars(Options& state) override;

  static constexpr auto type = "adhoc_potential";

private:
  Field3D phi;
  BoutReal lambda_sheath;
  bool use_sheath_potential;

  bool input_phi;

  bool diagnose; ///< Output additional diagnostics?

  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<AdhocPotential> registercomponentadhocpotential;
}

#endif // ADHOCPOTENTIAL_H
