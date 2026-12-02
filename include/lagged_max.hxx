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

/// Recovery convergence and pressure-defect moments share one lagged wait.
/// Requests own stable send buffers and are drained at every exit.
class LaggedPressureRecovery {
public:
  LaggedPressureRecovery() = default;
  LaggedPressureRecovery(const LaggedPressureRecovery&) = delete;
  LaggedPressureRecovery& operator=(const LaggedPressureRecovery&) = delete;
  ~LaggedPressureRecovery() { wait(); }
  void wait() {
    if (requests[0] != MPI_REQUEST_NULL || requests[1] != MPI_REQUEST_NULL) {
      MPI_Waitall(2, requests.data(), MPI_STATUSES_IGNORE);
    }
  }
  std::array<BoutReal, 2> previousMoments() {
    wait();
    return global_moments;
  }
  bool previousConverged() {
    wait();
    return have_previous && LaggedMax<4>::maximum(global_errors) <= 1;
  }
  void start(const std::array<BoutReal, 4>& errors,
             const std::array<BoutReal, 2>& moments) {
    send_errors = errors;
    for (auto& error : send_errors) {
      if (!std::isfinite(error)) {
        error = std::numeric_limits<BoutReal>::infinity();
      }
    }
    send_moments = moments;
    MPI_Iallreduce(send_errors.data(), global_errors.data(), 4, MPI_DOUBLE, MPI_MAX,
                   BoutComm::get(), &requests[0]);
    MPI_Iallreduce(send_moments.data(), global_moments.data(), 2, MPI_DOUBLE, MPI_SUM,
                   BoutComm::get(), &requests[1]);
    have_previous = true;
  }
  std::array<BoutReal, 4> reduceCurrent(std::array<BoutReal, 4> errors) {
    wait();
    for (auto& error : errors) {
      if (!std::isfinite(error)) {
        error = std::numeric_limits<BoutReal>::infinity();
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, errors.data(), 4, MPI_DOUBLE, MPI_MAX, BoutComm::get());
    return errors;
  }

private:
  bool have_previous{false};
  std::array<MPI_Request, 2> requests{MPI_REQUEST_NULL, MPI_REQUEST_NULL};
  std::array<BoutReal, 4> send_errors{}, global_errors{};
  std::array<BoutReal, 2> send_moments{}, global_moments{};
};
