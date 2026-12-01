#include <bout/bout.hxx>
#include <bout/constants.hxx>
#include <bout/field_factory.hxx>
#include <bout/mesh.hxx>

#include "../../unit/fake_solver.hxx"
#include "evolve_density.hxx"
#include "evolve_momentum.hxx"
#include "evolve_pressure.hxx"
#include "sheath_boundary.hxx"

#include <cmath>
#include <vector>

int main(int argc, char** argv) {
  if (BoutInitialise(argc, argv) != 0) {
    return 1;
  }
  int result = 0;
  try {
    auto* mesh = bout::globals::mesh;
    auto& options = Options::root();
    for (const auto* unit : {"eV", "inv_meters_cubed", "seconds", "meters"}) {
      options["units"][unit].force(options["units"][unit].as<BoutReal>());
    }
    options["hermes"]["restarting"].force(false);
    auto* factory = FieldFactory::get();
    const auto expression = [&](const char* key) {
      return factory->create3D(options["initial"][key].as<std::string>(), nullptr, mesh);
    };
    FakeSolver solver;
    EvolveDensity de("e", options, &solver), di("i", options, &solver);
    EvolvePressure pe("e", options, &solver), pi("i", options, &solver);
    EvolveMomentum me("e", options, &solver), mi("i", options, &solver);
    SheathBoundary sheath("sheath_boundary", options, &solver);
    std::vector<Component*> components{&de, &di, &pe, &pi, &me, &mi, &sheath};
    for (auto* component : components) {
      component->declareAllSpecies({"e", "i"});
    }
    const BoutReal electron_mass = options["e"]["AA"].as<BoutReal>();
    const Field3D n = expression("density"), p = expression("pressure");
    solver.setState(Options{{"Ne", n},
                            {"Ni", n},
                            {"Pe", p},
                            {"Pi", p},
                            {"NVe", electron_mass * n * expression("ve")},
                            {"NVi", n * expression("vi")}});
    Options state{{"fields", {{"phi", expression("phi")}}}};
    for (auto* component : components) {
      component->transform(state);
    }
    for (auto* component : components) {
      component->finally(state);
    }
    Options saved{{"rho_s0", 1.0}, {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}};
    sheath.outputVars(saved);
    const Field3D x = saved["sheath_target_x"].as<Field3D>();
    const Field3D eff = saved["sheath_target_x_eff"].as<Field3D>();
    const Field3D area = saved["sheath_target_area"].as<Field3D>();
    const auto derivs = solver.getTimeDerivs();
    BoutReal totals[3]{};
    const auto* coord = mesh->getCoordinates();
    for (const auto* species : {"e", "i"}) {
      const BoutReal mass = options[species]["AA"].as<BoutReal>();
      const Field3D velocity = state["species"][species]["velocity"].as<Field3D>();
      const Field3D dn = derivs[std::string{"N"} + species].as<Field3D>();
      const Field3D dp = derivs[std::string{"P"} + species].as<Field3D>();
      const Field3D dm = derivs[std::string{"NV"} + species].as<Field3D>();
      for (const auto& i : n.getRegion("RGN_NOBNDRY")) {
        const BoutReal rhs =
            1.5 * dp[i] + velocity[i] * dm[i] - 0.5 * mass * SQ(velocity[i]) * dn[i];
        totals[0] +=
            rhs * coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
      }
    }
    const Field3D ve = state["species"]["e"]["velocity"].as<Field3D>();
    const Field3D vi = state["species"]["i"]["velocity"].as<Field3D>();
    for (bool lower : {true, false}) {
      for (RangeIterator r = lower ? mesh->iterateBndryLowerY()
                                   : mesh->iterateBndryUpperY();
           !r.isDone(); r++) {
        if (r.ind < mesh->xstart || r.ind > mesh->xend) {
          continue;
        }
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const auto i = indexAt(n, r.ind, lower ? mesh->ystart : mesh->yend, z);
          const auto g = lower ? i.ym() : i.yp();
          const BoutReal flux = n[i] * sqrt(1 / (TWOPI * electron_mass)) * exp(-eff[i]);
          const BoutReal actual = 0.5 * (ve[i] + ve[g]) * n[i];
          if (fabs(actual - (lower ? -flux : flux)) > 1e-11) {
            throw BoutException("Electron rollover flux mismatch at {}", i);
          }
          totals[1] += (2 + eff[i]) * flux * area[i];
          const BoutReal ion_speed = fabs(0.5 * (vi[i] + vi[g]));
          totals[2] += (2.5 + 0.5 * SQ(ion_speed)) * n[i] * ion_speed * area[i];
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, totals, 3, MPI_DOUBLE, MPI_SUM, BoutComm::get());
    const BoutReal diagnostic =
        saved["sheath_target_electron_power"].as<BoutReal>() / SI::qe;
    if (fabs(diagnostic - totals[1]) > 1e-11 * (1 + fabs(totals[1]))) {
      throw BoutException("Target electron transmission power mismatch {} vs {}",
                          diagnostic, totals[1]);
    }
    const BoutReal error =
        fabs(totals[0] + totals[1] + totals[2]) / (1 + fabs(totals[0]));
    if (error > 1e-11) {
      throw BoutException("Fluid/sheath energy balance error {} (rhs {}, e {}, i {})",
                          error, totals[0], totals[1], totals[2]);
    }
    if (!(saved["sheath_target_saturation_fraction"].as<BoutReal>() > 0)) {
      throw BoutException("Biased target did not exercise electron saturation");
    }
    output.write("SHEATH {{\"power\":{:.17g},\"closure\":{:.17g}}}\n", diagnostic, error);
  } catch (const BoutException& error) {
    output_error.write("{}\n", error.what());
    result = 1;
  }
  BoutFinalise();
  return result;
}
