#include <bout/build_defines.hxx>
#include <bout/invert/coupledxy.hxx>

#include "../include/evolve_momentum.hxx"
#include "../include/vorticity.hxx"

#include <bout/constants.hxx>
#include <bout/difops.hxx>

#include <algorithm>
#include <array>
#include <cmath>

using bout::globals::mesh;

Vorticity::N0Solver::N0Solver(Options& options) {
#if BOUT_USE_METRIC_3D
  throw BoutException("precondition_n0 requires two-dimensional metric coefficients");
#endif
  wave_species = options["precondition_wave_species"]
                     .doc("Species whose parallel momentum carries the n=0 current")
                     .withDefault("e");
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
              .doc("Check n=0 operators against BOUT++")
              .withDefault(false);
  reuse_steps = options["precondition_n0_reuse_steps"]
                    .doc("Further steps to reuse the factorisation at fixed gamma")
                    .withDefault(20);
  if (reuse_steps < 0) {
    throw BoutException("precondition_n0_reuse_steps must be >= 0");
  }
  solver = CoupledXY::create(mesh, &options["n0_solver"], "vorticity_n0_");
}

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
    if (momentum && momentum->objectName() == n0_solver->wave_species) {
      n0_solver->momentum = &momentum->trackPreconMomentum();
      return;
    }
  }
}

#if !BOUT_USE_METRIC_3D
namespace {
using Direction = CoupledXY::Direction;
using enum CoupledXY::Direction;
enum Unknown { q, potential, apar }; // Interleaved at each X-Y point
using Weights = CoupledXY::Stencil;

BoutReal faceAverage(const Field2D& f, Ind2D i, Ind2D j) { return 0.5 * (f[i] + f[j]); }

/// A row of each spatial operator uses the same five neighbours in X-Y.
/// Fold physical guard values into the weights before passing a row to BOUT++.
struct Cell {
  std::array<Ind2D, 5> points;
  std::array<bool, 5> interior;
  Weights polarisation{}, ampere{}, grad{}, div{};
  BoutReal sheath_face{0.0}; // Div_par coefficient of the prescribed target-face momentum

  Cell(const CoupledXY& solver, Ind2D i, const Coordinates& coord)
      : points(CoupledXY::points(i)) {
    std::transform(points.begin(), points.end(), interior.begin(),
                   [&](Ind2D j) { return solver.isUnknown(j); });

    const auto& B = coord.Bxy();
    const BoutReal g = 1.0 / (2.0 * coord.dy()[i] * sqrt(coord.g_22()[i]));
    grad[ym] = -g;
    grad[yp] = g;
    div[ym] = -B[i] * g / B[i.ym()];
    div[yp] = B[i] * g / B[i.yp()];
    if (!interior[ym] && !interior[yp]) {
      throw BoutException("precondition_n0 needs two cells along each field line");
    }
    for (auto side : {ym, yp}) {
      if (!interior[side]) {
        // phi_guard = 2 phi - phi_interior, NV_guard = 2 NV_face - NV
        const auto interior = side == ym ? yp : ym;
        grad[centre] = 2.0 * grad[side];
        grad[interior] -= grad[side];
        grad[side] = 0.0;
        sheath_face = 2.0 * div[side];
        div[centre] = -div[side];
        div[side] = 0.0;
      }
    }
  }

  void foldBoundary(Weights& w, Direction side, BoutReal guard_sign) const {
    if (!interior[side]) {
      w[centre] += guard_sign * w[side];
      w[side] = 0.0;
    }
  }

  BoutReal apply(const Weights& weights, const Field2D& f) const {
    BoutReal value = 0.0;
    for (auto k : {xm, centre, xp, ym, yp}) {
      if (weights[k] != 0.0) {
        value += weights[k] * f[points[k]];
      }
    }
    return value;
  }

  /// Stencil of scale * Div_par(coefficient * f) acting on an unknown f.
  Weights divOfProduct(BoutReal scale, const Field2D& coefficient) const {
    Weights result{};
    for (auto k : {ym, centre, yp}) {
      if (div[k] != 0.0) {
        result[k] = scale * div[k] * coefficient[points[k]];
      }
    }
    return result;
  }

  Weights viscousMomentum(const PreconditionedMomentum& momentum,
                          const Coordinates& coord) const {
    if (!momentum.viscosity_inverse) {
      return {1.0};
    }
    const Ind2D i = points[centre];
    Weights w{momentum.mass[i]};
    for (auto side : {ym, yp}) {
      if (interior[side]) {
        const Ind2D j = points[side];
        w[side] = faceAverage(momentum.diffusion, i, j) * faceAverage(coord.J(), i, j)
                  / (faceAverage(coord.dy(), i, j) * faceAverage(coord.g_22(), i, j)
                     * coord.J()[i] * coord.dy()[i]);
        w[centre] -= w[side];
      }
    }
    w[centre] += momentum.sheath_diagonal[i];
    return w;
  }
};

BoutReal radialGuardSign(int flags) {
  constexpr int unsupported =
      INVERT_DC_GRADPAR | INVERT_DC_GRADPARINV | INVERT_DC_LAP | INVERT_IN_CYLINDER;
  if ((flags & unsupported) || ((flags & INVERT_BNDRY_ONE) && mesh->xstart > 1)) {
    throw BoutException("precondition_n0: unsupported laplacian boundary flags {}",
                        flags);
  }
  return (flags & INVERT_DC_GRAD) ? 1.0 : -1.0;
}

Weights radialLaplacian(const Cell& cell, const Laplacian& laplacian, BoutReal inner,
                        BoutReal outer, const Field2D* coef = nullptr) {
  const Ind2D i = cell.points[centre];
  dcomplex a, b, c;
  laplacian.tridagCoefs(i.x(), i.y(), 0, a, b, c, coef);
  const BoutReal scale = coef ? (*coef)[i] : 1.0;
  Weights w{scale * b.real(), scale * a.real(), scale * c.real()};
  cell.foldBoundary(w, xm, inner);
  cell.foldBoundary(w, xp, outer);
  return w;
}

/// Match the finite-volume operator and boundary conditions used by LaplaceXY.
void setXYPolarisation(std::vector<Cell>& cells, const Coordinates& c, const Field2D& A) {
  auto& options = Options::root()["laplacexy"];
  const auto type = LaplaceXYFactory::getInstance().getType(&options);
  const bool core = mesh->periodicY(mesh->xstart);
  const bool x_dirichlet =
      options[core ? "core_bndry_dirichlet" : "pf_bndry_dirichlet"].withDefault(!core);
  const bool y_derivs = options["include_y_derivs"].withDefault(true);
  bool y_dirichlet;
  if (type == "petsc") {
    const auto boundary = options["y_bndry"].withDefault("neumann");
    if (!options["finite_volume"].withDefault(true)
        || (boundary != "neumann" && boundary != "dirichlet")) {
      throw BoutException("precondition_n0 requires five-point finite-volume LaplaceXY");
    }
    y_dirichlet = boundary == "dirichlet";
  } else if (type == "petsc2" || type == "hypre") {
    y_dirichlet = options["y_bndry_dirichlet"].withDefault(false);
  } else {
    throw BoutException("Unsupported LaplaceXY stencil for precondition_n0: {}", type);
  }
  for (auto& cell : cells) {
    const Ind2D i = cell.points[centre];
    auto& w = cell.polarisation;
    for (auto side : {xm, xp, ym, yp}) {
      const Ind2D j = cell.points[side];
      auto face = [&](const Field2D& f) { return faceAverage(f, i, j); };
      if (side == xm || side == xp) {
        w[side] =
            face(A) * face(c.J()) * face(c.g11()) / (c.J()[i] * face(c.dx()) * c.dx()[i]);
      } else if (y_derivs) {
        w[side] = -face(A) * face(c.J()) * face(c.g23()) * face(c.g_23())
                  / (face(c.g_22()) * c.J()[i] * face(c.dy()) * c.dy()[i]);
      }
    }
    w[centre] = -(w[xp] + w[xm]) - (w[yp] + w[ym]);
    cell.foldBoundary(w, xm, x_dirichlet ? -1.0 : 1.0);
    cell.foldBoundary(w, xp, -1.0);
    cell.foldBoundary(w, ym, y_dirichlet ? -1.0 : 1.0);
    cell.foldBoundary(w, yp, y_dirichlet ? -1.0 : 1.0);
  }
}

/// Other species retain their canonical momentum, so dJ_parallel/dA = -sum Z^2 N / AA.
Field2D otherSpeciesCurrent(const Options& species, const std::string& wave_species) {
  Field2D coefficient{0.0};
  for (const auto& [name, ion] : species.getChildren()) {
    if (name != wave_species && ion.isSet("charge") && ion.isSet("momentum")) {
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

Field2D sheathResponse(const std::vector<Cell>& cells, const Options& state,
                       const Options& species, BoutReal gamma, bool current,
                       bool dissipation) {
  Field2D response{0.0};
  if (!current && !dissipation) {
    return response;
  }
  const BoutReal AA = get<BoutReal>(species["AA"]), Z = get<BoutReal>(species["charge"]);
  const auto phi = toFieldAligned(get<Field3D>(state["fields"]["phi"]));
  const auto N = toFieldAligned(get<Field3D>(species["density"]));
  const auto T = toFieldAligned(get<Field3D>(species["temperature"]));
  const auto V = toFieldAligned(get<Field3D>(species["velocity"]));
  for (const auto& cell : cells) {
    if (cell.interior[ym] && cell.interior[yp]) {
      continue;
    }
    const Ind2D i = cell.points[centre];
    const Ind2D guard = cell.points[cell.interior[ym] ? yp : ym];
    BoutReal kappa = 0.0, dissipative_fraction = 0.0;
    for (int z = 0; z < mesh->LocalNz; ++z) {
      auto face = [&](const Field3D& f) { return 0.5 * (f(i, z) + f(guard, z)); };
      const BoutReal phi_s = face(phi);
      if (current && phi_s > 0.0 && face(T) > 1e-10) {
        // dNV_sheath / dphi_sheath = -AA N V / T
        kappa -= AA * face(N) * face(V) / face(T);
      } else if (dissipation && phi_s < 0.0) {
        dissipative_fraction += 1.0;
      }
    }
    response[i] = -gamma * (Z / AA) * cell.sheath_face * (kappa / mesh->LocalNz)
                  - gamma * (dissipative_fraction / mesh->LocalNz);
  }
  return response;
}
} // namespace

struct Vorticity::N0Solver::System {
  CoupledXY& solver;
  std::vector<Cell> cells;
  const int fields;
  bool electromagnetic() const { return fields == 3; }
  Field2D sqrtB, w_factor, density; // w = w_factor * q, at the last factorisation
  BoutReal beta{0.0};
  BoutReal last_time{BoutNaN}, factored_gamma{BoutNaN};
  int age{0};
  bool viscous{false};

  System(Vorticity& v, bool em)
      : solver(*v.n0_solver->solver), fields(em ? 3 : 2),
        sqrtB(sqrt(v.Vort.getCoordinates()->Bxy())) {
    const auto& coord = *v.Vort.getCoordinates();
    const auto& interior = mesh->getRegion2D("RGN_NOBNDRY");
    cells.reserve(interior.size());
    BOUT_FOR_SERIAL(i, interior) { cells.emplace_back(solver, i, coord); }

    const Field2D A = v.average_atomic_mass / v.Bsq;
    if (v.split_n0) {
      setXYPolarisation(cells, coord, A);
    } else {
      if ((v.phiSolver->getGlobalFlags() & INVERT_BOTH_BNDRY_ONE) && mesh->xstart > 1) {
        throw BoutException("precondition_n0: unsupported laplacian global flags");
      }
      const BoutReal inner = radialGuardSign(v.phiSolver->getInnerBoundaryFlags());
      const BoutReal outer = radialGuardSign(v.phiSolver->getOuterBoundaryFlags());
      for (auto& cell : cells) {
        cell.polarisation = radialLaplacian(cell, *v.phiSolver, inner, outer, &A);
      }
    }
    if (em) {
      auto& options = Options::root()["electromagnetic"];
      if (options["const_gradient"].withDefault(false)
          || options["apar_boundary_neumann"].withDefault(false)) {
        throw BoutException("precondition_n0: unsupported Apar boundary options");
      }
      const auto& units = Options::root()["units"];
      beta = SI::mu0 * SI::qe * units["eV"].as<BoutReal>()
             * units["inv_meters_cubed"].as<BoutReal>()
             / SQ(units["Tesla"].as<BoutReal>());
      const bool core_neumann =
          options["apar_core_neumann"].withDefault(true) && mesh->periodicY(mesh->xstart);
      for (auto& cell : cells) {
        cell.ampere =
            radialLaplacian(cell, *v.phiSolver, core_neumann ? 1.0 : -1.0, -1.0);
      }
    }
  }

  /// Assemble the coupled equations with density and temperature frozen.
  /// H_m w = N Grad_par(dphi) + N dA/gamma, where w = A sqrt(B) q.
  /// In the electrostatic limit the potential row, before sheath and dissipation, is
  ///   damp L dphi + gamma^2 (Z^2/AA) Div_par(w) = r_Vort + gamma (Z/AA) Div_par(s),
  /// where s is the viscosity-preconditioned momentum residual. Negating this row
  /// and its RHS stabilises LU without pivoting.
  void assemble(const Vorticity& v, const Options& state, BoutReal gamma, BoutReal Z,
                BoutReal AA) {
    const auto& config = *v.n0_solver;
    const auto& momentum = *config.momentum;
    const auto& species = state["species"][config.wave_species];
    const auto& coord = *v.Vort.getCoordinates();
    density = DC(get<Field3D>(species["density"]));
    w_factor = viscous ? Field2D{momentum.mass * sqrtB} : sqrtB;
    mesh->communicate(w_factor);
    const Field2D ions = electromagnetic()
                             ? otherSpeciesCurrent(state["species"], config.wave_species)
                             : Field2D{};
    const auto sheath = sheathResponse(cells, state, species, gamma,
                                       config.sheath && config.wave_species == "e",
                                       v.phi_sheath_dissipation);
    const BoutReal dissipation = v.phi_dissipation ? config.dissipation : 0.0;
    Field2D cs;
    if (dissipation != 0.0) {
      cs = DC(get<Field3D>(state["sound_speed"]));
      mesh->communicate(cs);
    }
    const bool damp_core =
        v.damp_core_vorticity && mesh->firstX() && mesh->periodicY(mesh->xstart);
    const BoutReal current = SQ(gamma) * SQ(Z) / AA;
    solver.setCoefs(fields, [&](CoupledXY::Matrix& matrix) {
      for (const auto& cell : cells) {
        const Ind2D i = cell.points[centre];
        auto add = [&](Unknown row, Unknown col, const Weights& weights,
                       BoutReal scale = 1.0) {
          matrix.add(i, row, col, weights, row == potential ? -scale : scale);
        };

        add(q, q, cell.viscousMomentum(momentum, coord));
        add(q, potential, cell.grad, -density[i] / sqrtB[i]);

        const BoutReal damp =
            (damp_core && i.x() == mesh->xstart) ? 1.0 + 0.01 * gamma : 1.0;
        auto phi_row = cell.polarisation;
        for (auto& weight : phi_row) {
          weight *= damp;
        }
        add(potential, q, cell.divOfProduct(current, w_factor));
        if (cell.sheath_face != 0.0) {
          // Extrapolate dphi to the target face: 1.5 dphi - 0.5 dphi_interior.
          const auto interior = cell.interior[ym] ? ym : yp;
          phi_row[centre] += 1.5 * sheath[i];
          phi_row[interior] -= 0.5 * sheath[i];
        }
        for (auto side : {yp, ym}) {
          if (dissipation != 0.0 && cell.interior[side]) {
            const auto& area =
                side == ym ? coord.cell_area_ylow() : coord.cell_area_yhigh();
            const BoutReal flux = gamma * dissipation * 0.5
                                  * std::max(cs[i], cs[cell.points[side]]) * area[i]
                                  / coord.cell_volume()[i];
            phi_row[centre] -= flux;
            phi_row[side] += flux;
          }
        }
        add(potential, potential, phi_row);
        if (electromagnetic()) {
          matrix.add(i, q, apar, -density[i] / (gamma * sqrtB[i]));
          add(potential, apar, cell.divOfProduct(gamma, ions));
          // (-Laplace_perp + beta K_ions) dA + beta gamma (Z^2/AA) w = beta (Z/AA) s
          add(apar, apar, cell.ampere, -1.0);
          matrix.add(i, apar, apar, beta * ions[i]);
          matrix.add(i, apar, q, beta * gamma * (SQ(Z) / AA) * w_factor[i]);
        }
      }
    });
  }

  /// With no momentum residual, the same matrix gives the wave response to rVort alone.
  void solve(Field3D& dVort, Field3D* dNV, BoutReal gamma, BoutReal Z,
             BoutReal AA) const {
    const Field2D rVort = DC(dVort);
    std::vector<Field2D> rhs{Field2D{0.0}, -rVort};
    if (electromagnetic()) {
      rhs.emplace_back(0.0);
    }
    if (dNV) {
      Field2D s = DC(*dNV); // Momentum residual after the independent viscosity solve
      mesh->communicate(s);
      for (const auto& cell : cells) {
        const auto i = cell.points[centre];
        rhs[potential][i] -= gamma * (Z / AA) * cell.apply(cell.div, s);
        if (electromagnetic()) {
          rhs[apar][i] = beta * (Z / AA) * s[i];
        }
      }
    }
    auto solution = solver.solve(rhs);
    if (dNV) {
      *dNV += -gamma * Z * w_factor * solution[q];
      if (electromagnetic()) {
        *dNV += Z * density * solution[apar]; // Canonical momentum
      }
    }
    auto& dphi = solution[potential];
    mesh->communicate(dphi);
    Field2D dvort{0.0};
    for (const auto& cell : cells) {
      dvort[cell.points[centre]] = cell.apply(cell.polarisation, dphi);
    }
    dVort += dvort - rVort;
  }

  void check(const Vorticity& v) const;
};

void Vorticity::N0Solver::System::check(const Vorticity& v) const {
  Field2D f{0.0};
  for (const auto& cell : cells) {
    const Ind2D i = cell.points[centre];
    const BoutReal x = mesh->getGlobalXIndex(i.x()), y = mesh->getGlobalYIndex(i.y());
    f[i] = sin(0.37 * x + 1.3) * cos(0.23 * y) + 0.2 * sin(2.9 * x * y + 0.5);
  }
  mesh->communicate(f);
  const BoutReal fmax = max(abs(f), true, "RGN_NOBNDRY");
  auto error = [&](const Field2D& actual, const Field2D& expected) {
    return max(abs(actual - expected), true, "RGN_NOBNDRY") / fmax;
  };
  Field2D Lf{0.0}, grad{0.0}, div{0.0}, Hf{0.0}, LAf{0.0};
  Field3D guarded_grad{f}, guarded_div{f};
  const auto& momentum = *v.n0_solver->momentum;
  for (const auto& cell : cells) {
    const Ind2D i = cell.points[centre];
    Lf[i] = cell.apply(cell.polarisation, f);
    LAf[i] = cell.apply(cell.ampere, f);
    grad[i] = cell.apply(cell.grad, f);
    div[i] = cell.apply(cell.div, f);
    if (viscous) {
      Hf[i] = cell.apply(cell.viscousMomentum(momentum, *v.Vort.getCoordinates()), f);
    }
    for (auto side : {ym, yp}) {
      if (!cell.interior[side]) {
        const auto interior = cell.points[side == ym ? yp : ym];
        for (int z = 0; z < mesh->LocalNz; ++z) {
          guarded_grad(cell.points[side], z) = 2.0 * f[i] - f[interior];
          guarded_div(cell.points[side], z) = -f[i];
        }
      }
    }
  }
  const Field2D recovered =
      v.split_n0 ? v.laplacexy->solve(Lf, Field2D{0.0})
                 : DC(v.phiSolver->solve(Field3D{Lf * v.Bsq / v.average_atomic_mass},
                                         Field3D{0.0}));
  BoutReal err_H = -1.0, err_A = -1.0;
  if (viscous) {
    Hf.applyBoundary("neumann");
    err_H = error(momentum.viscosity_inverse->solve(Hf), f);
  }
  if (electromagnetic()) {
    Options options;
    options["type"] = "cyclic";
    auto laplace = Laplacian::create(&options);
    if (Options::root()["electromagnetic"]["apar_core_neumann"].withDefault(true)
        && mesh->periodicY(mesh->xstart)) {
      laplace->setInnerBoundaryFlags(INVERT_DC_GRAD);
    }
    err_A = error(DC(laplace->solve(Field3D{LAf}, Field3D{0.0})), f);
  }
  output_info.write("precondition_n0 check t={} gamma={}: L {:.2e}, Grad_par {:.2e}, "
                    "Div_par {:.2e}, H_m {:.2e}, Apar {:.2e}, solve residual {:.2e}\n",
                    last_time, factored_gamma, error(recovered, f),
                    error(DC(Grad_par(guarded_grad)), grad),
                    error(DC(Div_par(guarded_div)), div), err_H, err_A,
                    solver.relativeResidual());
}
#else
struct Vorticity::N0Solver::System {};
#endif

Vorticity::N0Solver::~N0Solver() = default;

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
    throw BoutException("precondition_n0 needs evolve_momentum for {} before vorticity",
                        config.wave_species);
  }
  if (gamma == 0.0) {
    return; // I - gamma J is the identity
  }
  const bool em = state.isSection("fields") && state["fields"].isSet("Apar");
  if (!config.system || config.system->electromagnetic() != em) {
    config.system = std::make_unique<N0Solver::System>(*this, em);
  }
  auto& system = *config.system;
  const BoutReal time = get<BoutReal>(state["time"]);
  const auto& species = state["species"][config.wave_species];
  const BoutReal Z = get<BoutReal>(species["charge"]), AA = get<BoutReal>(species["AA"]);
  if (time != system.last_time) {
    system.last_time = time;
    ++system.age;
  }
  const bool viscous = config.momentum->viscosity_inverse != nullptr;
  if (gamma != system.factored_gamma || system.age > config.reuse_steps
      || viscous != system.viscous) {
    system.factored_gamma = BoutNaN; // The matrix is reusable once assembly succeeds
    system.viscous = viscous;
    system.assemble(*this, state, gamma, Z, AA);
    system.factored_gamma = gamma;
    system.age = 0;
  }
  auto* dNV = config.couple_momentum ? &config.momentum->residual : nullptr;
  system.solve(ddt(Vort), dNV, gamma, Z, AA);
  if (config.check) {
    system.check(*this);
  }
#endif
}
