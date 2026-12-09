#include "../include/evolve_momentum.hxx"
#include "../include/vorticity.hxx"

#include <bout/build_defines.hxx>
#include <bout/constants.hxx>
#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/index_derivs_interface.hxx>
#include <bout/invert/coupledxy.hxx>
#include <bout/sys/timer.hxx>

#include <algorithm>
#include <cmath>

using bout::globals::mesh;

/// Read the preconditioner options and create the coupled n=0 solver.
Vorticity::N0Solver::N0Solver(Options& options) : options(options) {
#if BOUT_USE_METRIC_3D
  throw BoutException("precondition_n0 requires two-dimensional metric coefficients");
#endif
  couple_momentum =
      options["precondition_n0_couple_momentum"]
          .doc("Include cross-corrections between vorticity and momentum residuals")
          .withDefault(true);
  sheath = options["precondition_n0_sheath"]
               .doc("Linearise electron sheath current")
               .withDefault(true);
  dissipation = options["precondition_n0_dissipation"]
                    .doc("Factor on the linearisation of phi_dissipation")
                    .withDefault(1.0);
  check = options["precondition_n0_check"]
              .doc("Report the relative residual of the coupled field equations")
              .withDefault(false);
  reuse_steps = options["precondition_n0_reuse_steps"]
                    .doc("Further steps to reuse the factorisation at fixed gamma")
                    .withDefault(10);
  if (reuse_steps < 0) {
    throw BoutException("precondition_n0_reuse_steps must be >= 0");
  }
  auto& n0_solver_block = options["n0_solver"];
  solver = CoupledXY::create(mesh, &n0_solver_block, "vorticity_n0_");
}

/// Share the residual and coefficients from the preceding electron momentum component.
void Vorticity::bindPreconMomentum(
    const std::vector<std::unique_ptr<Component>>& components) {
  if (!n0_solver) {
    return;
  }
  for (const auto& component : components) {
    if (component.get() == this) {
      break;
    }
    auto* momentum = dynamic_cast<EvolveMomentum*>(component.get());
    if (momentum && momentum->objectName() == "e") {
      n0_solver->momentum = &momentum->trackPreconMomentum();
      return;
    }
  }
}

#if !BOUT_USE_METRIC_3D
namespace {
/// Visit each cell bordering a target with its outward Y direction (-1 or +1).
template <typename F>
void atTargets(F func) {
  for (int side : {-1, 1}) {
    auto range = side < 0 ? mesh->iterateBndryLowerY() : mesh->iterateBndryUpperY();
    for (; !range.isDone(); ++range) {
      if (range.ind >= mesh->xstart && range.ind <= mesh->xend) {
        func(range.ind, side < 0 ? mesh->ystart : mesh->yend, side);
      }
    }
  }
}

/// Return the radial guard multiplier (+1 for Neumann, -1 for Dirichlet).
BoutReal radialGuardSign(int flags) {
  constexpr int unsupported =
      INVERT_DC_GRADPAR | INVERT_DC_GRADPARINV | INVERT_DC_LAP | INVERT_IN_CYLINDER;
  if ((flags & unsupported) || ((flags & INVERT_BNDRY_ONE) && mesh->xstart > 1)) {
    throw BoutException("precondition_n0: unsupported laplacian boundary flags {}",
                        flags);
  }
  return (flags & INVERT_DC_GRAD) ? 1.0 : -1.0;
}

/// Fill the first guard cell at each physical radial boundary.
void radialGuards(Field2D& f, BoutReal inner, BoutReal outer) {
  if (mesh->periodicX) {
    return;
  }
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    if (mesh->firstX()) {
      f(mesh->xstart - 1, y) = inner * f(mesh->xstart, y);
    }
    if (mesh->lastX()) {
      f(mesh->xend + 1, y) = outer * f(mesh->xend, y);
    }
  }
}

/// Extrapolate phi linearly into the target guards for parallel and sheath terms.
void extrapolatePotential(Field2D& phi) {
  atTargets([&](int x, int y, int side) {
    phi(x, y + side) = 2. * phi(x, y) - phi(x, y - side);
  });
}

/// Take the parallel divergence with zero current flux at the target faces.
Field2D currentDivergence(Field2D flux) {
  flux.allocate();
  atTargets([&](int x, int y, int side) { flux(x, y + side) = -flux(x, y); });
  return Div_par(flux, CELL_CENTRE, "C2");
}

// Struct for parallel fluxes with no target flux (sheath terms enter separately)
struct ParallelFlux {
  Field2D lower{0.}, upper{0.};

  /// Sum the weighted differences across the two parallel faces of cell i.
  BoutReal operator()(const Field2D& f, Ind2D i) const {
    return lower[i] * (f[i.ym()] - f[i]) + upper[i] * (f[i.yp()] - f[i]);
  }
};

/// Return -dJ_parallel/dApar for non-electron species at fixed canonical momentum.
Field2D otherSpeciesCurrentResponse(const Options& species) {
  Field2D coefficient{0.0};
  for (const auto& [name, ion] : species.getChildren()) {
    if (name != "e" && ion.isSet("charge") && ion.isSet("momentum")) {
      const BoutReal Z = get<BoutReal>(ion["charge"]);
      if (std::abs(Z) >= 1e-5) {
        coefficient += DC(floor(get<Field3D>(ion["density"]), 1e-5))
                       * (SQ(Z) / get<BoutReal>(ion["AA"]));
      }
    }
  }
  mesh->communicate(coefficient);
  return coefficient;
}

/// Linearise the sheath current and dissipation with respect to target potential.
Field2D sheathResponse(const Options& state, const Options& species, BoutReal gamma,
                       bool current, bool dissipation) {
  Field2D response{0.0};
  if (!current && !dissipation) {
    return response;
  }
  const BoutReal AA = get<BoutReal>(species["AA"]), Z = get<BoutReal>(species["charge"]);
  const auto phi = toFieldAligned(get<Field3D>(state["fields"]["phi"]));
  const auto N = toFieldAligned(get<Field3D>(species["density"]));
  const auto T = toFieldAligned(get<Field3D>(species["temperature"]));
  const auto V = toFieldAligned(get<Field3D>(species["velocity"]));
  const auto& c = *mesh->getCoordinates();
  atTargets([&](int x, int y, int side) {
    const int guard = y + side;
    BoutReal kappa = 0.0, dissipative_fraction = 0.0;
    for (int z = 0; z < mesh->LocalNz; ++z) {
      auto face = [&](const Field3D& f) { return 0.5 * (f(x, y, z) + f(x, guard, z)); };
      const BoutReal phi_s = face(phi);
      if (current && phi_s > 0.0 && face(T) > 1e-10) {
        // dNV_sheath / dphi_sheath = -AA N V / T
        kappa -= AA * face(N) * face(V) / face(T);
      } else if (dissipation && phi_s < 0.0) {
        dissipative_fraction += 1.0;
      }
    }
    const BoutReal div_face =
        side * c.Bxy()(x, y) / (c.Bxy()(x, guard) * c.dy()(x, y) * sqrt(c.g_22()(x, y)));
    response(x, y) = -gamma * (Z / AA) * div_face * (kappa / mesh->LocalNz)
                     - gamma * (dissipative_fraction / mesh->LocalNz);
  });
  return response;
}
} // namespace
#endif

/// Define the vorticity preconditioner system (i.e. all relevant fields and methods)
/// The reduced equation set solved by this preconditioner act on scaled electron momentum q,
/// delta phi, and (for electromagnetic runs) delta Apar
struct Vorticity::N0Solver::System {
#if !BOUT_USE_METRIC_3D
  const bool electromagnetic, split_n0;
  bool viscous{false};
  BoutReal last_time{BoutNaN}, configured_gamma{BoutNaN};
  int age{0};

  CoupledXY& solver;
  const Coordinates& c;
  const Field2D sqrtB, polarCoef;
  Field2D radialSecond, radialFirst, polarDrift;
  BoutReal phiInner{}, phiOuter{-1.}, phiTarget{}, aparInner{-1.}, beta{0.}, current{};
  Field2D density, w_factor, ions_current_response, sheath, damp, mass, apar_drive,
      current_response;
  ParallelFlux viscosity, dissipation;

  /// Cache the geometry and boundary conditions for this system.
  System(const Vorticity& v, bool em)
      : electromagnetic(em), split_n0(v.split_n0), solver(*v.n0_solver->solver),
        c(*v.Vort.getCoordinates()), sqrtB(sqrt(c.Bxy())),
        polarCoef(v.average_atomic_mass / v.Bsq) {
    if (split_n0) {
      // With split_n0 a different definition of axisymmetric vorticity is used, with
      // boundary condition options specified in [laplaxy] part of the input file.
      // Read laplacexy options (note that include_y_derivs=true and y_bndry=neumann or
      // dirichlet is expected)
      const auto& xy = Options::root()["laplacexy"];
      const auto y_boundary = xy["y_bndry"].as<std::string>();
      const auto inner =
          mesh->periodicY(mesh->xstart) ? "core_bndry_dirichlet" : "pf_bndry_dirichlet";
      phiInner = xy[inner].as<bool>() ? -1. : 1.;
      phiTarget = y_boundary == "dirichlet" ? -1. : 1.;
    } else {
      phiInner = radialGuardSign(v.phiSolver->getInnerBoundaryFlags());
      phiOuter = radialGuardSign(v.phiSolver->getOuterBoundaryFlags());
      if ((v.phiSolver->getGlobalFlags() & INVERT_BOTH_BNDRY_ONE) && mesh->xstart > 1) {
        throw BoutException("precondition_n0: unsupported laplacian global flags");
      }
      polarDrift = c.g11() * DDX(polarCoef, CELL_CENTRE, "C2");
    }
    if (!split_n0 || electromagnetic) {
      auto& laplaceOptions = v.n0_solver->options["laplacian"];
      const bool allTerms = laplaceOptions["all_terms"].withDefault(true);
      const bool nonuniform = laplaceOptions["nonuniform"].withDefault(c.non_uniform());
      // Match the radial cyclic solver, including its correction for variable dx.
      radialSecond = c.g11() / SQ(c.dx());
      radialFirst = allTerms ? c.G1() : Field2D{0.};
      if (nonuniform) {
        radialFirst -= c.g11() * DDX(c.dx(), CELL_CENTRE, "C2") / c.dx();
      }
    }

    // Read options for Apar boundary conditions if evolving
    if (electromagnetic) {
      auto& options = Options::root()["electromagnetic"];
      if (options["const_gradient"].withDefault(false)
          || options["apar_boundary_neumann"].withDefault(false)) {
        throw BoutException("precondition_n0: unsupported Apar boundary options");
      }
      const auto& units = Options::root()["units"];
      beta = SI::mu0 * SI::qe * units["eV"].as<BoutReal>()
             * units["inv_meters_cubed"].as<BoutReal>()
             / SQ(units["Tesla"].as<BoutReal>());
      aparInner =
          options["apar_core_neumann"].withDefault(true) && mesh->periodicY(mesh->xstart)
              ? 1.
              : -1.;
    }
  }

  /// Apply the radial part of the perpendicular Laplacian.
  Field2D radial(const Field2D& f) const {
    return radialSecond
               * bout::derivatives::index::D2DX2(f, CELL_CENTRE, "C2", "RGN_NOBNDRY")
           + radialFirst * DDX(f, CELL_CENTRE, "C2");
  }

  /// Map a potential perturbation to vorticity with the split or radial operator.
  Field2D polarisation(Field2D& phi) const {
    radialGuards(phi, phiInner, phiOuter);
    if (split_n0) {
      atTargets(
          [&](int x, int y, int side) { phi(x, y + side) = phiTarget * phi(x, y); });
      return Laplace_perpXY(polarCoef, phi);
    }
    return polarCoef * radial(phi) + polarDrift * DDX(phi, CELL_CENTRE, "C2");
  }

  /// Update coefficients from the plasma state and assemble the matrix for this gamma.
  void configure(const Vorticity& v, const Options& state, BoutReal gamma, BoutReal Z,
                 BoutReal AA) {
    const auto& config = *v.n0_solver;
    const auto& electron = *config.momentum;
    const auto& species = state["species"]["e"];
    density = DC(get<Field3D>(species["density"]));
    w_factor = viscous ? Field2D{electron.mass * sqrtB} : sqrtB;
    mesh->communicate(w_factor);
    current = SQ(gamma * Z) / AA;
    sheath =
        sheathResponse(state, species, gamma, config.sheath, v.phi_sheath_dissipation);
    damp = 1.;
    if (v.damp_core_vorticity && mesh->firstX() && mesh->periodicY(mesh->xstart)) {
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        damp(mesh->xstart, y) += .01 * gamma;
      }
    }
    mass = 1.;
    if (viscous) {
      mass = electron.mass + electron.sheath_diagonal;
    }

    const BoutReal diss = v.phi_dissipation ? config.dissipation : 0.;
    Field2D cs{0.};
    if (diss != 0.) {
      cs = DC(get<Field3D>(state["sound_speed"]));
      mesh->communicate(cs);
    }
    const auto lowerTargets = mesh->iterateBndryLowerY();
    const auto upperTargets = mesh->iterateBndryUpperY();
    BOUT_FOR_SERIAL(i, mesh->getRegion2D("RGN_NOBNDRY")) {
      for (int side : {-1, 1}) {
        const bool target =
            side < 0 ? (i.y() == mesh->ystart && lowerTargets.intersects(i.x()))
                     : (i.y() == mesh->yend && upperTargets.intersects(i.x()));
        if (target) {
          continue;
        }
        const auto j = side < 0 ? i.ym() : i.yp();
        auto face = [&](const Field2D& f) { return .5 * (f[i] + f[j]); };
        if (viscous) {
          (side < 0 ? viscosity.lower : viscosity.upper)[i] =
              face(electron.diffusion) * face(c.J())
              / (face(c.dy()) * face(c.g_22()) * c.J()[i] * c.dy()[i]);
        }
        const auto& area = side < 0 ? c.cell_area_ylow() : c.cell_area_yhigh();
        (side < 0 ? dissipation.lower : dissipation.upper)[i] =
            .5 * gamma * diss * std::max(cs[i], cs[j]) * area[i] / c.cell_volume()[i];
      }
    }
    if (electromagnetic) {
      ions_current_response = otherSpeciesCurrentResponse(state["species"]);
      apar_drive = (-density / sqrtB) / gamma;
      current_response = beta * gamma * (SQ(Z) / AA) * w_factor;
    }
    solver.setOperator(electromagnetic ? 3 : 2, [this, gamma](CoupledXY::Fields& fields) {
      return apply(fields, gamma);
    });
  }

  /// Combine polarisation, parallel dissipation and sheath response.
  Field2D potentialBlock(const Field2D& phi, const Field2D& polarised) const {
    Field2D result{0.};
    BOUT_FOR(i, mesh->getRegion2D("RGN_NOBNDRY")) {
      result[i] = -damp[i] * polarised[i] - dissipation(phi, i);
    }
    atTargets([&](int x, int y, int side) {
      result(x, y) -= .5 * sheath(x, y) * (phi(x, y) + phi(x, y + side));
    });
    return result;
  }

  /// Evaluate the momentum, potential and optional Ampère rows on trial fields.
  CoupledXY::Fields apply(CoupledXY::Fields& f, BoutReal gamma) const {
    Timer timer("vorticity_n0_apply");
    auto& q = f[0];
    auto& phi = f[1];
    if (electromagnetic) {
      mesh->communicate(q, phi, f[2]);
    } else {
      mesh->communicate(q, phi);
    }
    const auto polarised = polarisation(phi);
    // Parallel gradients and sheath terms use extrapolated target values.
    extrapolatePotential(phi);
    CoupledXY::Fields result(f.size());
    result[0] = mass * q + (-density / sqrtB) * Grad_par(phi, CELL_CENTRE, "C2");
    if (viscous) {
      BOUT_FOR(i, mesh->getRegion2D("RGN_NOBNDRY")) { result[0][i] += viscosity(q, i); }
    }
    // The potential row uses the negative polarisation and current divergence.
    Field2D flux = current * w_factor * q;
    if (electromagnetic) {
      auto& apar = f[2];
      radialGuards(apar, aparInner, -1.);
      result[0] += apar_drive * apar;
      flux += gamma * ions_current_response * apar;
      result[2] =
          -radial(apar) + beta * ions_current_response * apar + current_response * q;
    }
    result[1] = potentialBlock(phi, polarised) - currentDivergence(flux);
    return result;
  }

  /// Solve the preconditioner equation set and write the solutions back to the residual fields
  void solve(Field3D& dVort, Field3D* dNV, BoutReal gamma, BoutReal Z, BoutReal AA,
             bool check) {
    Timer timer("vorticity_n0_solve");
    const Field2D rVort = DC(dVort);
    CoupledXY::Fields rhs{Field2D{0.}, -rVort};
    if (electromagnetic) {
      rhs.emplace_back(0.);
    }
    if (dNV) {
      Field2D s = DC(*dNV);
      mesh->communicate(s);
      rhs[1] -= gamma * (Z / AA) * currentDivergence(s);
      if (electromagnetic) {
        rhs[2] = beta * (Z / AA) * s;
      }
    }
    auto solution = solver.solve(rhs);
    if (check) {
      auto action = apply(solution, gamma);
      BoutReal norm = 0., error = 0.;
      for (std::size_t n = 0; n < rhs.size(); ++n) {
        norm += mean(SQ(rhs[n]), true, "RGN_NOBNDRY");
        error += mean(SQ(action[n] - rhs[n]), true, "RGN_NOBNDRY");
      }
      output_info.write("Vorticity field operator relative residual {:.8e}\n",
                        std::sqrt(norm > 0. ? error / norm : error));
    }
    if (dNV) {
      *dNV -= gamma * Z * w_factor * solution[0];
      if (electromagnetic) {
        *dNV += Z * density * solution[2];
      }
    }
    auto& phi = solution[1];
    mesh->communicate(phi);
    const auto polarised = polarisation(phi);
    Field2D dvort{0.};
    BOUT_FOR(i, mesh->getRegion2D("RGN_NOBNDRY")) { dvort[i] = polarised[i]; }
    dVort += dvort - rVort;
  }
#endif
};

// Define the destructor here so the owned System is a complete type.
Vorticity::N0Solver::~N0Solver() = default;

/// Rebuild the coupled matrix when needed, then precondition the current residuals
void Vorticity::precon([[maybe_unused]] const Options& state,
                       [[maybe_unused]] BoutReal gamma) {
#if !BOUT_USE_METRIC_3D
  if (!n0_solver) {
    return;
  }
  auto& config = *n0_solver;
  if (state.isSet("scale_timederivs")) {
    throw BoutException("precondition_n0 does not support scale_timederivs");
  }
  if (!config.momentum) {
    throw BoutException("precondition_n0 needs evolve_momentum for e before vorticity");
  }
  if (gamma == 0.0) {
    return; // I - gamma J is the identity
  }
  const bool em = state.isSection("fields") && state["fields"].isSet("Apar");
  if (!config.system || config.system->electromagnetic != em) {
    config.system = std::make_unique<N0Solver::System>(*this, em);
  }
  auto& system = *config.system;
  const BoutReal time = get<BoutReal>(state["time"]);
  const auto& species = state["species"]["e"];
  const BoutReal Z = get<BoutReal>(species["charge"]), AA = get<BoutReal>(species["AA"]);
  if (time != system.last_time) {
    system.last_time = time;
    ++system.age;
  }
  const bool viscous = config.momentum->viscosity_inverse != nullptr;
  if (gamma != system.configured_gamma || system.age > config.reuse_steps
      || viscous != system.viscous) {
    system.configured_gamma = BoutNaN;
    system.viscous = viscous;
    system.configure(*this, state, gamma, Z, AA);
    system.configured_gamma = gamma;
    system.age = 0;
  }
  auto* dNV = config.couple_momentum ? &config.momentum->residual : nullptr;
  system.solve(ddt(Vort), dNV, gamma, Z, AA, config.check);
#endif
}
