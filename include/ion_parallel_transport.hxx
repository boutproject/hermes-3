#pragma once

#include <bout/build_config.hxx>
#include <bout/fv_ops.hxx>
#include <bout/paralleltransform.hxx>

#include "component.hxx"
#include "hermes_build_config.hxx"
#include "hermes_utils.hxx"

namespace hermes::ion_parallel {

// The marker is published during recovery, before any finally() calls.
inline bool active(const Options& state, const Options& species) {
  return species.name() != "e" && species.isSet("charge")
         && get<BoutReal>(species["charge"]) != 0.0 && state.isSection("fields")
         && state["fields"].isSet("ion_pressure_potential");
}

inline Field3D density(const Field3D& n) { return floor(n, 0.0); }

inline Field3D waveSpeed(const Options& state, const Options& species) {
  const Field3D n = get<Field3D>(species["density"]);
  if (n.isFci() || bout::build::use_metric_3d) {
    throw BoutException("Ion parallel energy transport requires 2D metrics and "
                        "identity or standard ShiftedMetric coordinates");
  }
  const auto& transform = n.getCoordinates()->getParallelTransform();
  if (dynamic_cast<const ParallelTransformIdentity*>(&transform) == nullptr
      && dynamic_cast<const ShiftedMetric*>(&transform) == nullptr) {
    throw BoutException("Unsupported parallel transform for ion energy transport");
  }
  if (state.isSection("fields") && state["fields"].isSet("Apar_flutter")) {
    throw BoutException(
        "Ion parallel energy transport does not support magnetic flutter");
  }
  return state.isSet("fastest_wave") ? get<Field3D>(state["fastest_wave"])
                                     : Field3D{sqrt(get<Field3D>(species["temperature"])
                                                    / get<BoutReal>(species["AA"]))};
}

// Use exactly the particle and momentum advection inputs. The companion
// heating completes their conservative kinetic transport, not an extra source.
inline Field3D energyDivergence(const Options& state, const Options& species,
                                bool fix_momentum_boundary_flux, Field3D& flow_ylow) {
  const Field3D n = density(get<Field3D>(species["density"]));
  const Field3D v = get<Field3D>(species["velocity"]);
  const Field3D p = floor(get<Field3D>(species["pressure"]), 0.0);
  const Field3D wave = waveSpeed(state, species);
  const BoutReal mass = get<BoutReal>(species["AA"]);
  Field3D pressure_flow, particle_flow, kinetic_flow;
  const Field3D enthalpy =
      2.5 * FV::Div_par_mod<hermes::Limiter>(p, v, wave, pressure_flow, true);
  const Field3D dn = FV::Div_par_mod<hermes::Limiter>(n, v, wave, particle_flow, true);
  const Field3D dm =
      mass * FV::Div_par_fvv<hermes::Limiter>(n, v, wave, fix_momentum_boundary_flux);
  const Field3D heat = mass
                       * FV::Div_par_fvv_heating<hermes::Limiter>(
                           n, v, wave, kinetic_flow, fix_momentum_boundary_flux);
  flow_ylow = 2.5 * pressure_flow + mass * kinetic_flow;
  return enthalpy + v * dm - 0.5 * mass * SQ(v) * dn - heat;
}

} // namespace hermes::ion_parallel
