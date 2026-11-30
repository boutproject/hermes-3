#pragma once

#include <bout/bout_types.hxx>
#include <bout/boutcomm.hxx>
#include <bout/options.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

/// BOUT expression parsing does not recognise the literal infinity keyword.
inline BoutReal iterationAcceptanceFactor(Options& option) {
  if (option.isSet()) {
    const auto value = option.as<std::string>();
    if (value == "inf" || value == "+inf" || value == "infinity") {
      return std::numeric_limits<BoutReal>::infinity();
    }
  }
  return option.withDefault(100.0);
}

/// Fused convergence reduction whose decision is used one iteration later.
/// The send buffer stays untouched until MPI_Wait; current local errors can
/// therefore be computed while the previous reduction is outstanding.
template <size_t N>
class LaggedMax {
public:
  LaggedMax() = default;
  LaggedMax(const LaggedMax&) = delete;
  LaggedMax& operator=(const LaggedMax&) = delete;
  ~LaggedMax() { wait(); }

  void wait() {
    if (request != MPI_REQUEST_NULL) {
      MPI_Wait(&request, MPI_STATUS_IGNORE);
    }
  }
  bool previousConverged() {
    if (request == MPI_REQUEST_NULL) {
      return false;
    }
    wait();
    return maximum(global) <= 1;
  }
  void start(const std::array<BoutReal, N>& current) {
    send = sanitise(current);
    MPI_Iallreduce(send.data(), global.data(), N, MPI_DOUBLE, MPI_MAX, BoutComm::get(),
                   &request);
  }
  std::array<BoutReal, N> reduceCurrent(const std::array<BoutReal, N>& current) {
    wait();
    const auto local = sanitise(current);
    MPI_Allreduce(local.data(), global.data(), N, MPI_DOUBLE, MPI_MAX, BoutComm::get());
    return global;
  }
  static BoutReal maximum(const std::array<BoutReal, N>& errors) {
    return *std::max_element(errors.begin(), errors.end());
  }

private:
  std::array<BoutReal, N> send{}, global{};
  MPI_Request request{MPI_REQUEST_NULL};
  static std::array<BoutReal, N> sanitise(std::array<BoutReal, N> values) {
    for (auto& value : values) {
      if (!std::isfinite(value)) {
        value = std::numeric_limits<BoutReal>::infinity();
      }
    }
    return values;
  }
};
