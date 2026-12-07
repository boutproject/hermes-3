#pragma once

#include <bout/constants.hxx>
#include <bout/field3d.hxx>
#include <bout/options.hxx>

#include <algorithm>
#include <cmath>

/// Optional artificial heat that suppresses net parallel cooling at low pressure.
struct ParallelCooling {
  BoutReal epsilon;

  ParallelCooling(Options& options, const Options& units) {
    epsilon = options["parallel_cooling_epsilon"]
                  .doc("Pressure scale [Pa] for suppressing net parallel "
                       "advection/pressure-work cooling with P/(P+epsilon). "
                       "Heating is unchanged; 0 disables this artificial heat source.")
                  .withDefault<BoutReal>(0.0);
    if (!std::isfinite(epsilon) || epsilon < 0.0) {
      throw BoutException("parallel_cooling_epsilon must be finite and nonnegative");
    }
    if (enabled()) {
      const BoutReal pressure_unit =
          SI::qe * get<BoutReal>(units["eV"]) * get<BoutReal>(units["inv_meters_cubed"]);
      epsilon /= pressure_unit;
      if (!std::isfinite(epsilon) || epsilon <= 0.0) {
        throw BoutException("parallel_cooling_epsilon requires a finite positive "
                            "pressure normalisation");
      }
    }
  }

  bool enabled() const { return epsilon > 0.0; }

  /// energy_rate is the signed, unlimited thermal-energy rate.
  /// Return only the cancelled cooling, as a positive source in physical cells.
  Field3D source(const Field3D& pressure, const Field3D& energy_rate) const {
    Field3D heat = zeroFrom(energy_rate);
    if (enabled()) {
      BOUT_FOR(i, heat.getRegion("RGN_NOBNDRY")) {
        const BoutReal positive_pressure = std::max(pressure[i], 0.0);
        heat[i] =
            (epsilon / (positive_pressure + epsilon)) * std::max(-energy_rate[i], 0.0);
      }
    }
    return heat;
  }
};
