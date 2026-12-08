#pragma once

#include <bout/solver.hxx>

class FakeSolver : public Solver {
public:
  /// Set the state variables
  void setState(Options state) {
    for (auto& v : f3d) {
      *(v.var) = state[v.name].as<Field3D>();
    }
  }

  Options getState() const {
    Options state;
    for (const auto& v : f3d) {
      state[v.name] = *(v.var);
    }
    for (const auto& v : f2d) {
      state[v.name] = *(v.var);
    }
    return state;
  }

  /// Get the time derivative fields
  Options getTimeDerivs() const {
    Options ddts;
    for (const auto& v : f3d) {
      ddts[v.name] = *(v.F_var);
    }
    for (const auto& v : f2d) {
      ddts[v.name] = *(v.F_var);
    }
    return ddts;
  }

  /// Access the residual that a preconditioner updates in place.
  Field3D& timeDeriv3D(const std::string& name) {
    for (const auto& v : f3d) {
      if (v.name == name) {
        return *v.F_var;
      }
    }
    throw BoutException("No registered 3D field named {}", name);
  }

  int run() override { return 1; }
};
