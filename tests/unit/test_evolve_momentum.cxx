#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_momentum.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using EvolveMomentumTest = FakeMeshFixture;

using PoloidalMomentumTest = FakeMeshFixture_tmpl<10, 7, 8, false, 2>;

TEST_F(PoloidalMomentumTest, UniformExBFlowAdvectsBothMomentumSigns) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  mesh->getCoordinates()->setNon_uniform(false);
  mesh->getCoordinates()->setContravariantMetricTensor(
      ContravariantMetricTensor{1.0, 1.0, 1.0, 0.0, 0.0, 0.2});
  for (BoutReal velocity : {-0.4, 0.4}) {
    for (BoutReal slope : {-0.3, 0.3}) {
      SCOPED_TRACE(velocity);
      SCOPED_TRACE(slope);
      FakeSolver solver;
      Options options{
          {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
          {"i",
           {{"AA", 2.0},
            {"charge", 1.0},
            {"poloidal_flows", true},
            {"bndry_flux", false}}}};
      EvolveMomentum component("i", options, &solver);
      const Field3D density =
          makeField<Field3D>([](const Ind3D& i) { return 1.0 + 0.1 * i.y(); });
      const Field3D momentum = 2.0 * velocity * density;
      solver.setState({{"NVi", momentum}});
      Options state{{"fastest_wave", 1.0},
                    {"fields", {{"phi", Field3D{0.0}}}},
                    {"species",
                     {{"i",
                       {{"AA", 2.0},
                        {"charge", 1.0},
                        {"density", density},
                        {"momentum", momentum},
                        {"velocity", Field3D{velocity}}}}}}};
      // Subtract parallel transport to isolate the perpendicular advection rate.
      component.finally(state);
      const Field3D parallel = copy(solver.getTimeDerivs()["NVi"].as<Field3D>());
      state["fields"]["phi"].force(
          makeField<Field3D>([slope](const Ind3D& i) { return slope * i.x(); }));
      component.finally(state);
      const Field3D advection = solver.getTimeDerivs()["NVi"].as<Field3D>() - parallel;
      // v_ExB,y = -g23 * dphi/dx, so d(M)/dt = -v_ExB,y * d(M)/dy.
      const BoutReal expected = 0.2 * slope * 2.0 * velocity * 0.1;
      for (int x = mesh->xstart + 1; x < mesh->xend; ++x) {
        for (int z = mesh->zstart; z <= mesh->zend; ++z) {
          EXPECT_NEAR(advection(x, mesh->ystart + 1, z), expected, 1e-12);
        }
      }
    }
  }
}

TEST_F(EvolveMomentumTest, CreateComponent) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveMomentum component("i", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("NVi"));
}

TEST_F(EvolveMomentumTest, Transform) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveMomentum component("i", options, &solver);

  Options state;
  // Exception if density is not set
  EXPECT_THROW(component.transform(state), BoutException);
  state = {{"species", {{"i", {{"density", 1.0}, {"AA", 1.0}}}}}};
  component.transform(state);

  Options& species = state["species"]["i"];
  ASSERT_TRUE(species.isSet("velocity"));
  ASSERT_TRUE(species.isSet("momentum"));
}

TEST_F(EvolveMomentumTest, Finally) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveMomentum component("i", options, &solver);

  const Options state = {{"fastest_wave", 0.0},
                         {"species",
                          {{"i",
                            {{"AA", 1.0},
                             {"charge", 1.0},
                             {"density", 1.0},
                             {"momentum", 0.0},
                             {"velocity", 0.0},
                             {"momentum_source", 0.5}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  ASSERT_TRUE(ddt.isSet("NVi"));
  Field3D ddt_NVi = ddt["NVi"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_NVi.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_NVi[i]);
  }
}

TEST_F(EvolveMomentumTest, ViscosityPrecon) {
  // Y must not be periodic: Div_par_fvv then reads two guard cells, and FakeMesh has one
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveMomentum component("i", options, &solver);

  Options state = {{"fastest_wave", 0.0},
                   {"species",
                    {{"i",
                      {{"AA", 1.0},
                       {"charge", 1.0},
                       {"density", 1.0},
                       {"momentum", 0.0},
                       {"velocity", 0.0},
                       {"momentum_source", 0.5}}}}}};
  component.finally(state);

  // No eta_par in the state: precon leaves ddt unchanged
  component.precon(state, 1.0);
  Field3D ddt_NVi = solver.getTimeDerivs()["NVi"].as<Field3D>();
  BOUT_FOR_SERIAL(i, ddt_NVi.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_NVi[i]);
  }

  // Zero viscosity: the inversion reduces to the identity
  state["species"]["i"]["eta_par"] = Field3D(0.0);
  component.precon(state, 1.0);
  ddt_NVi = solver.getTimeDerivs()["NVi"].as<Field3D>();
  BOUT_FOR_SERIAL(i, ddt_NVi.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_NVi[i]);
  }

  // Unsupported option
  state["scale_timederivs"] = 1.0;
  EXPECT_THROW(component.precon(state, 1.0), BoutException);
}

// Neutral species do not couple to plasma waves in their parallel fluxes, so an
// uncharged species must ignore state["fastest_wave"] and use its own sqrt(T / AA).
// A charged species must still use fastest_wave.
TEST_F(EvolveMomentumTest, FastestWaveOnlyForChargedSpecies) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  const Field3D density =
      makeField<Field3D>([](const Ind3D& i) { return (i.y() == 2) ? 3.0 : 1.0; });
  const BoutReal velocity = 0.1;

  auto rhs = [&](BoutReal charge, bool set_fastest_wave) {
    FakeSolver solver;
    Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                    {"d", {{"AA", 2.0}, {"charge", charge}}}};
    EvolveMomentum component("d", options, &solver);
    Options state{{"species",
                   {{"d",
                     {{"AA", 2.0},
                      {"density", density},
                      {"momentum", 2.0 * velocity * density},
                      {"temperature", 1.0},
                      {"velocity", velocity}}}}}};
    if (charge != 0.0) {
      state["species"]["d"]["charge"] = charge;
    }
    if (set_fastest_wave) {
      state["fastest_wave"] = 100.0;
    }
    component.finally(state);
    return copy(solver.getTimeDerivs()["NVd"].as<Field3D>());
  };

  // Uncharged: the own-species wave speed is used whether or not fastest_wave is set
  EXPECT_TRUE(IsFieldEqual(rhs(0.0, true), rhs(0.0, false), "RGN_NOBNDRY"));
  // Charged: fastest_wave replaces it, which changes the Lax flux at the bump
  EXPECT_GT(max(abs(rhs(1.0, true) - rhs(1.0, false)), false), 1e-6);
}
