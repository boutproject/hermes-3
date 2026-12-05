#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"
#include "../../include/domain_balance.hxx"
#include "../../include/ion_parallel_transport.hxx"

#include <bout/fv_ops.hxx>
#include <bout/paralleltransform.hxx>

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
class DivOpsTest : public FakeMeshFixture_tmpl<7, 5, 3, false, 2>,
                   public testing::WithParamInterface<std::tuple<bool, bool, bool>> {};

TEST_P(DivOpsTest, Div_n_bxGrad_f_B_XPPM) {
  Field3D n = 1.0;
  Field3D f = 1.0;
  auto all = GetParam();
  Div_n_bxGrad_f_B_XPPM(n, f, std::get<0>(all), std::get<1>(all), std::get<2>(all));
}
INSTANTIATE_TEST_SUITE_P(DIVOPS, DivOpsTest,
                         testing::Combine(testing::Bool(), testing::Bool(),
                                          testing::Bool()));

class ParallelBalanceTest : public FakeMeshFixture_tmpl<7, 10, 9, false, 2, 2> {};

TEST_F(ParallelBalanceTest, ShiftedFluxesIncludeBothOpenBoundaries) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  Field2D shift = 0.0;
  for (const auto& i : shift.getRegion("RGN_ALL")) {
    shift[i] = 0.1 * i.y();
  }
  mesh->getCoordinates()->setParallelTransform(
      std::make_unique<ShiftedMetric>(*mesh, CELL_CENTRE, shift, 9.0));
  const Field3D density{2.0}, velocity{1.0}, speed{1.0};
  Field3D particle_flow, kinetic_flow;
  const Field3D divergence = FV::Div_par_mod(density, velocity, speed, particle_flow);
  FV::Div_par_fvv_heating(density, velocity, speed, kinetic_flow);
  DomainBalance ledger;
  ledger.addTargets("particles", "target", particle_flow);
  ledger.addTargets("kinetic", "target", kinetic_flow);
  const auto lower = "target_" + DomainBalance::target(mesh, true);
  const auto upper = "target_" + DomainBalance::target(mesh, false);
  for (const auto* quantity : {"particles", "kinetic"}) {
    const auto incoming = ledger.local.at({quantity, lower});
    const auto outgoing = ledger.local.at({quantity, upper});
    EXPECT_LT(incoming, 0.0);
    EXPECT_GT(outgoing, 0.0);
    EXPECT_NEAR(incoming + outgoing, 0.0, 1e-12);
  }
  EXPECT_NEAR(DomainBalance::integral(divergence),
              ledger.local.at({"particles", lower})
                  + ledger.local.at({"particles", upper}),
              1e-12);
}

TEST_F(ParallelBalanceTest, IonEnthalpyAndKineticTargetBalance) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  Field2D shift = 0.0;
  for (const auto& i : shift.getRegion("RGN_ALL")) {
    shift[i] = 0.37 * i.y();
  }
  mesh->getCoordinates()->setParallelTransform(
      std::make_unique<ShiftedMetric>(*mesh, CELL_CENTRE, shift, 9.0));
  Field3D n = 0.0, v = 0.0, p = 0.0;
  for (const auto& i : n.getRegion("RGN_ALL")) {
    const BoutReal z = 2 * PI * i.z() / mesh->LocalNz;
    n[i] = 2 + 0.1 * i.y();
    v[i] = 0.3 * (i.y() - 4.5);
    // Nonuniform interior velocity; primitive target velocities remain Z uniform.
    if (i.y() > mesh->ystart && i.y() < mesh->yend) {
      n[i] += 0.15 * cos(z);
      v[i] += 0.2 * sin(z);
    }
    p[i] = 0.2 + 0.01 * i.y();
  }
  const BoutReal mass = 3.0;
  Options state;
  state["fastest_wave"] = Field3D{2.0};
  auto& ion = state["species"]["d+"];
  ion["density"] = n;
  ion["velocity"] = v;
  ion["pressure"] = p;
  ion["AA"] = mass;
  const auto* coord = n.getCoordinates();
  BoutReal expected = 0.0;
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      for (int side : {-1, 1}) {
        const int y = side == -1 ? mesh->ystart : mesh->yend;
        const BoutReal nm = 0.5 * (n(x, y, z) + n(x, y + side, z));
        const BoutReal vm = 0.5 * (v(x, y, z) + v(x, y + side, z));
        const BoutReal pm = 0.5 * (p(x, y, z) + p(x, y + side, z));
        const BoutReal area =
            side == -1 ? coord->cell_area_ylow()(x, y) : coord->cell_area_yhigh()(x, y);
        expected += side * (2.5 * pm * vm + 0.5 * mass * nm * vm * vm * vm) * area;
      }
    }
  }
  for (bool fixflux : {false, true}) {
    Field3D flow;
    const auto divergence =
        hermes::ion_parallel::energyDivergence(state, ion, fixflux, flow);
    DomainBalance ledger;
    ledger.addTargets("ion_energy", "target", flow);
    BoutReal targets = 0.0;
    for (const auto& [key, power] : ledger.local) {
      if (key.second.find("target_") != 0) {
        continue;
      }
      targets += power;
      EXPECT_GE(power, 0.0);
    }
    EXPECT_NEAR(targets, expected, 1e-11);
    EXPECT_NEAR(DomainBalance::integral(divergence), targets, 1e-11);
  }

  // An empty lower-target cell must not reconstruct outgoing interior enthalpy
  // from a negative guard and positive neighbouring pressure.
  v = 1.0;
  state["fastest_wave"].force(Field3D{1.0});
  ion["velocity"].force(v);
  for (const auto& i : p.getRegion("RGN_ALL")) {
    p[i] = i.y() < mesh->ystart ? -1.0 : (i.y() == mesh->ystart ? 0.0 : 1.0);
  }
  ion["pressure"].force(Field3D{0.0});
  Field3D kinetic_flow;
  hermes::ion_parallel::energyDivergence(state, ion, false, kinetic_flow);
  ion["pressure"].force(p);
  Field3D total_flow;
  hermes::ion_parallel::energyDivergence(state, ion, false, total_flow);
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      EXPECT_NEAR(total_flow(x, mesh->ystart + 1, z),
                  kinetic_flow(x, mesh->ystart + 1, z), 1e-12);
    }
  }
}
