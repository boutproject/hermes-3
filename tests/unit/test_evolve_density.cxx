
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_density.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using EvolveDensityTest = FakeMeshFixture;

/// Check that EvolveDensity can be constructed and will register the
/// density variable for this species with the solver.
TEST_F(EvolveDensityTest, CreateComponent) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveDensity component("i", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("Ni"));
}

/// Check that EvolveDensity::transform sets density and atomic mass for species
TEST_F(EvolveDensityTest, Transform) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveDensity component("i", options, &solver);

  Options state;
  component.transform(state);

  Options& species = state["species"]["i"];
  ASSERT_TRUE(species.isSet("density"));
  ASSERT_TRUE(species.isSet("AA"));
  ASSERT_TRUE(species.isSet("charge"));
}

/// Check that EvolveDensity::finally sets the time derivative from the density source
TEST_F(EvolveDensityTest, Finally) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolveDensity component("i", options, &solver);

  // Call the finally() method with a density source
  const Options state = {
      {"species", {{"i", {{"density", 1.0}, {"density_source", 0.5}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  ASSERT_TRUE(ddt.isSet("Ni"));
  Field3D ddt_Ni = ddt["Ni"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Ni.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Ni[i]);
  }
}

/// Check that EvolveDensity::outputVars save sthe required diagnostics (with the correct values)
TEST_F(EvolveDensityTest, Output) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}, {"diagnose", true}}}};
  EvolveDensity component("i", options, &solver);

  // Call the finally() method with a density source so that all
  // member variables of the EvolveDensity object are set
  // appropriately
  Options state = {{"species",
                    {{"i",
                      {{"density", 1.0},
                       {"density_source", 0.5},
                       {"particle_flow_xlow", -0.1},
                       {"particle_flow_ylow", 0.1}}}}}};
  component.transform(state);
  component.finally(state);

  Options outputs{{"Nnorm", 1.}, {"Omega_ci", 1.}, {"rho_s0", 1.}};
  component.outputVars(outputs);

  Field3D ddt_Ni = get<Field3D>(outputs["ddt(Ni)"]);
  Field3D SNi = get<Field3D>(outputs["SNi"]);
  Field3D Si = get<Field3D>(outputs["Si_src"]);
  Field3D pfi_xlow = get<Field3D>(outputs["pfi_tot_xlow"]);
  Field3D pfi_ylow = get<Field3D>(outputs["pfi_tot_ylow"]);

  ASSERT_EQ("density", outputs["Ni"].attributes["standard_name"].as<std::string>());
  ASSERT_EQ("i", outputs["Ni"].attributes["species"].as<std::string>());
  BOUT_FOR_SERIAL(i, ddt_Ni.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Ni[i]);
    ASSERT_DOUBLE_EQ(0.5, SNi[i]);
    ASSERT_DOUBLE_EQ(0., Si[i]);
    ASSERT_DOUBLE_EQ(-0.1, pfi_xlow[i]);
    ASSERT_DOUBLE_EQ(0.1, pfi_ylow[i]);
  }
}

// Neutral species do not couple to plasma waves in their parallel fluxes, so an
// uncharged species must ignore state["fastest_wave"] and use its own sqrt(T / AA).
// A charged species must still use fastest_wave.
TEST_F(EvolveDensityTest, FastestWaveOnlyForChargedSpecies) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  const Field3D density =
      makeField<Field3D>([](const Ind3D& i) { return (i.y() == 2) ? 3.0 : 1.0; });

  auto rhs = [&](BoutReal charge, bool set_fastest_wave) {
    FakeSolver solver;
    Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                    {"d", {{"AA", 2.0}, {"charge", charge}}}};
    EvolveDensity component("d", options, &solver);
    Options state{{"species",
                   {{"d",
                     {{"AA", 2.0},
                      {"density", density},
                      {"density_source", 0.0},
                      {"temperature", 1.0},
                      {"velocity", 0.0}}}}}};
    if (set_fastest_wave) {
      state["fastest_wave"] = 100.0;
    }
    component.finally(state);
    return copy(solver.getTimeDerivs()["Nd"].as<Field3D>());
  };

  // Uncharged: the own-species wave speed is used whether or not fastest_wave is set
  EXPECT_TRUE(IsFieldEqual(rhs(0.0, true), rhs(0.0, false), "RGN_NOBNDRY"));
  // Charged: fastest_wave replaces it, which changes the Lax flux at the bump
  EXPECT_GT(max(abs(rhs(1.0, true) - rhs(1.0, false)), false), 1e-6);
}
