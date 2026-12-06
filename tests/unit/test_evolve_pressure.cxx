#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_pressure.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using EvolvePressureTest = FakeMeshFixture;

TEST_F(EvolvePressureTest, CreateComponent) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolvePressure component("i", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("Pi"));
}

TEST_F(EvolvePressureTest, Transform) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolvePressure component("i", options, &solver);

  Options state;
  // Exception if density is not set
  EXPECT_THROW(component.transform(state), BoutException);

  state = {{"species", {{"i", {{"density", 1.0}}}}}};
  component.transform(state);

  Options& species = state["species"]["i"];
  ASSERT_TRUE(species.isSet("pressure"));
  ASSERT_TRUE(species.isSet("temperature"));
}

TEST_F(EvolvePressureTest, Finally) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}, {"thermal_conduction", false}}}};
  EvolvePressure component("i", options, &solver);

  const Options state = {{"species",
                          {{"i",
                            {{"density", 1.0},
                             {"pressure", 1.0},
                             {"temperature", 1.0},
                             {"pressure_source", 0.5}}}}}};
#if CHECKLEVEL >= 1
  // Throws exception due to pressure_source
  EXPECT_THROW(component.finally(state), BoutException);
#endif

  const Options state2 = {{"species",
                           {{"i",
                             {{"density", 1.0},
                              {"pressure", 1.0},
                              {"temperature", 1.0},
                              {"energy_source", 0.5}}}}}};
  component.finally(state2);

  Options ddt = solver.getTimeDerivs();

  ASSERT_TRUE(ddt.isSet("Pi"));
  Field3D ddt_Pi = ddt["Pi"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pi.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ((2. / 3) * 0.5, ddt_Pi[i]);
  }
}

using PressureDiagnosticTest = FakeMeshFixture_tmpl<7, 9, 3, false, 2>;

TEST_F(PressureDiagnosticTest, NumericalViscousHeatingMatchesAppliedEnergy) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  Field3D velocity{0.0};
  for (const auto& i : velocity.getRegion("RGN_ALL")) {
    velocity[i] = 0.1 * i.y() * i.y();
  }
  const Options state{{"fastest_wave", 3.0},
                      {"species",
                       {{"e",
                         {{"AA", 1.0},
                          {"density", 1.0},
                          {"pressure", 1.0},
                          {"temperature", 1.0},
                          {"velocity", velocity}}}}}};
  Field3D unheated_rhs;
  for (bool heating : {false, true}) {
    FakeSolver solver;
    Options options{
        {"units", {{"eV", 3.0}, {"inv_meters_cubed", 2.0}, {"seconds", 0.25}}},
        {"e",
         {{"thermal_conduction", false},
          {"diagnose", true},
          {"numerical_viscous_heating", heating}}}};
    EvolvePressure component("e", options, &solver);
    component.finally(state);
    const Field3D rhs = solver.getTimeDerivs()["Pe"].as<Field3D>();
    Options output{{"Nnorm", 2.0}, {"Tnorm", 3.0}, {"rho_s0", 5.0}, {"Omega_ci", 4.0}};
    component.outputVars(output);
    if (!heating) {
      EXPECT_FALSE(output.isSet("Ee_nvh"));
      unheated_rhs = copy(rhs);
      continue;
    }
    ASSERT_TRUE(output.isSet("Ee_nvh"));
    EXPECT_NEAR(output["balance_pressure_e_thermal_e_numerical_heat"].as<BoutReal>(),
                DomainBalance::integral(Field3D{1.5 * (rhs - unheated_rhs)}), 1e-12);
    const Field3D energy_source = output["Ee_nvh"].as<Field3D>();
    EXPECT_GT(max(abs(rhs - unheated_rhs), false), 1e-8);
    for (const auto& i : rhs.getRegion("RGN_NOBNDRY")) {
      EXPECT_NEAR(energy_source[i], 1.5 * (rhs[i] - unheated_rhs[i]), 1e-12);
    }
    EXPECT_EQ(output["Ee_nvh"].attributes["units"].as<std::string>(), "W m^-3");
    EXPECT_EQ(output["Ee_nvh"].attributes["conversion"].as<BoutReal>(),
              output["ddt(Pe)"].attributes["conversion"].as<BoutReal>());
  }
}
