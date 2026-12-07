#pragma once

#include <bout/field3d.hxx>
#include <bout/options.hxx>

#include <algorithm>
#include <cmath>

/// Optional local relaxation of the unfloored evolving variables.
struct FloorRecovery {
  bool enabled;
  BoutReal time, temperature;

  explicit FloorRecovery(Options& options) {
    auto& settings = options["hermes"];
    enabled = settings["floor_recovery"]
                  .doc("Recover density, pressure and ion energy below small floors")
                  .withDefault(false);
    time = settings["floor_recovery_time"]
               .doc("Floor recovery time in normalised units (1/Omega_ci)")
               .withDefault(10.0);
    const BoutReal temperature_eV =
        settings["floor_recovery_temperature"]
            .doc("Temperature defining pressure and ion thermal-energy floors [eV]")
            .withDefault(0.1);
    if (!std::isfinite(time) || time <= 0 || !std::isfinite(temperature_eV)
        || temperature_eV <= 0) {
      throw BoutException("Floor recovery requires positive finite time and temperature");
    }
    temperature = temperature_eV / options["units"]["eV"].as<BoutReal>();
  }

  Field3D rate(const Field3D& solver_value, BoutReal minimum) const {
    Field3D source = zeroFrom(solver_value);
    for (const auto& i : source.getRegion("RGN_NOBNDRY")) {
      source[i] = std::max(minimum - solver_value[i], 0.0) / time;
    }
    return source;
  }
};
