
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_energy.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using EvolveEnergyTest = FakeMeshFixture;

TEST_F(EvolveEnergyTest, CreateComponent) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveEnergy component("i", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("Ei"));
}

TEST_F(EvolveEnergyTest, Transform) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveEnergy component("i", options, &solver);

  Options state;

  // Exception if density, velocity and AA are not set
  EXPECT_THROW(component.transform(state), BoutException);

  state = {{"species", {{"i", {{"density", 1.0}, {"velocity", 0.0}, {"AA", 1.0}}}}}};
  component.transform(state);

  Options& species = state["species"]["i"];
  ASSERT_TRUE(species.isSet("pressure"));
  ASSERT_TRUE(species.isSet("temperature"));
}

TEST_F(EvolveEnergyTest, Finally) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveEnergy component("i", options, &solver);

  Options state = {
      {"species", {{"i", {{"density", 1.0}, {"velocity", 0.0}, {"AA", 1.0}}}}}};
  component.transform(state);

  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  ASSERT_TRUE(ddt.isSet("Ei"));
  ASSERT_TRUE(IsFieldEqual(ddt["Ei"].as<Field3D>(), 0.0));
}

// Neutral species do not couple to plasma waves in their parallel fluxes, so an
// uncharged species must ignore state["fastest_wave"] and use its own sqrt(T / AA).
// A charged species must still use fastest_wave.
TEST_F(EvolveEnergyTest, FastestWaveOnlyForChargedSpecies) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  // E = (3/2) P at rest, so the temperature has the same bump
  const Field3D energy =
      makeField<Field3D>([](const Ind3D& i) { return (i.y() == 2) ? 4.5 : 1.5; });

  auto rhs = [&](BoutReal charge, bool set_fastest_wave) {
    FakeSolver solver;
    Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                    {"d", {{"AA", 2.0}, {"charge", charge}}}};
    EvolveEnergy component("d", options, &solver);
    solver.setState({{"Ed", energy}});
    Options state{
        {"species", {{"d", {{"AA", 2.0}, {"density", 1.0}, {"velocity", 0.0}}}}}};
    if (charge != 0.0) {
      state["species"]["d"]["charge"] = charge;
    }
    component.transform(state);
    if (set_fastest_wave) {
      state["fastest_wave"] = 100.0;
    }
    component.finally(state);
    return copy(solver.getTimeDerivs()["Ed"].as<Field3D>());
  };

  // Uncharged: the own-species wave speed is used whether or not fastest_wave is set
  EXPECT_TRUE(IsFieldEqual(rhs(0.0, true), rhs(0.0, false), "RGN_NOBNDRY"));
  // Charged: fastest_wave replaces it, which changes the Lax flux at the bump
  EXPECT_GT(max(abs(rhs(1.0, true) - rhs(1.0, false)), false), 1e-6);
}
