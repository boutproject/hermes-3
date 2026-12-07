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

using PressureHeatingTest = FakeMeshFixture_tmpl<5, 9, 3, false, 2, 2>;

TEST_F(PressureHeatingTest, ParallelCoolingLimitsNetSinkAndRetainsOriginalFaceFluxes) {
  getMesh().ix_separatrix = 0;
  mesh->getCoordinates()->setNon_uniform(false);
  for (bool p_div_v : {false, true}) {
    for (BoutReal scale : {0.001, 1.0}) {
      for (BoutReal sign : {-1.0, 1.0}) {
        SCOPED_TRACE(p_div_v);
        SCOPED_TRACE(scale);
        SCOPED_TRACE(sign);
        const Field3D pressure = makeField<Field3D>(
            [&](const Ind3D& i) { return scale * (1.0 + 0.1 * i.y()); });
        Field3D baseline, baseline_flow;
        BoutReal baseline_work = 0.0, baseline_out = 0.0;
        for (bool limit : {false, true}) {
          FakeSolver solver;
          Options options{
              {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
              {"e",
               {{"thermal_conduction", false},
                {"diagnose", true},
                {"numerical_viscous_heating", false},
                {"p_div_v", p_div_v},
                {"parallel_cooling_epsilon", limit ? 0.1 * SI::qe : 0.0}}}};
          EvolvePressure component("e", options, &solver);
          solver.setState({{"Pe", pressure}});
          Options state{
              {"fastest_wave", 2.0},
              {"species",
               {{"e", {{"AA", 1.0}, {"density", 1.0}, {"velocity", Field3D{sign}}}}}}};
          component.transform(state);
          component.finally(state);
          const Field3D rate = 1.5 * solver.getTimeDerivs()["Pe"].as<Field3D>();
          Options output{
              {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"rho_s0", 1.0}, {"Omega_ci", 1.0}};
          component.outputVars(output);
          if (!limit) {
            baseline = copy(rate);
            baseline_flow = copy(output["efe_adv_ylow"].as<Field3D>());
            baseline_work = output["balance_pressure_e_thermal_e_pressure_work"];
            baseline_out = output["balance_pressure_e_thermal_e_out_parallel"];
            EXPECT_FALSE(output.isSet("Ee_parallel_cooling"));
            continue;
          }
          const Field3D heat = output["Ee_parallel_cooling"].as<Field3D>();
          for (const auto& i : rate.getRegion("RGN_NOBNDRY")) {
            const BoutReal expected =
                baseline[i] >= 0.0 ? baseline[i]
                                   : baseline[i] * pressure[i] / (pressure[i] + 0.1);
            EXPECT_NEAR(rate[i], expected, 1e-12);
            EXPECT_NEAR(rate[i] - baseline[i], heat[i], 1e-12);
          }
          EXPECT_TRUE(IsFieldEqual(output["efe_adv_ylow"].as<Field3D>(), baseline_flow,
                                   "RGN_NOBNDRY", 1e-12));
          EXPECT_NEAR(output["balance_pressure_e_thermal_e_pressure_work"].as<BoutReal>(),
                      baseline_work, 1e-12);
          EXPECT_NEAR(output["balance_pressure_e_thermal_e_out_parallel"].as<BoutReal>(),
                      baseline_out, 1e-12);
          EXPECT_NEAR(
              output["balance_pressure_e_thermal_e_sources"].as<BoutReal>(),
              output["balance_pressure_e_thermal_e_parallel_cooling"].as<BoutReal>(),
              1e-12);
          EXPECT_NEAR(output["balance_pressure_e_thermal_e_out_other"].as<BoutReal>(),
                      0.0, 1e-12);
        }
      }
    }
  }
}

TEST_F(PressureHeatingTest, DiagnosticHeatingMatchesAppliedEnergyCorrection) {
  getMesh().ix_separatrix = 0;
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
  for (bool fixflux : {false, true}) {
    BoutReal previous_rhs = 0.0;
    BoutReal previous_available = 0.0;
    for (bool heating : {false, true}) {
      FakeSolver solver;
      Options options{
          {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
          {"e",
           {{"thermal_conduction", false},
            {"diagnose", true},
            {"numerical_viscous_heating", heating},
            {"fix_momentum_boundary_flux", fixflux}}}};
      EvolvePressure component("e", options, &solver);
      solver.setState({{"Pe", Field3D{1.0}}});
      Options transformed{{"species", {{"e", {{"density", 1.0}}}}}};
      component.transform(transformed);
      component.finally(state);
      Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"rho_s0", 1.0}, {"Omega_ci", 1.0}};
      component.outputVars(output);
      const BoutReal available =
          output["balance_pressure_e_thermal_e_numerical_heat_available"];
      const BoutReal rhs = output["balance_pressure_e_thermal_e_rhs"];
      const BoutReal applied = output["balance_pressure_e_thermal_e_numerical_heat"];
      if (heating) {
        EXPECT_NEAR(available, previous_available, 1e-12);
        EXPECT_NEAR(applied, available, 1e-12);
        EXPECT_NEAR(rhs - previous_rhs, available, 1e-12);
      } else {
        EXPECT_GT(std::abs(available), 1e-8);
        EXPECT_EQ(applied, 0.0);
        previous_rhs = rhs;
        previous_available = available;
      }
    }
  }
}

TEST_F(EvolvePressureTest, MmsForcingIsNotAddedAsPhysicalPressureSource) {
  FakeSolver solver;
  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"solver", {{"mms", true}}},
                  {"Pi", {{"source", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}, {"thermal_conduction", false}}}};
  EvolvePressure component("i", options, &solver);
  EXPECT_FALSE(options["Pi"]["source"].valueUsed());
  Options state{{"species", {{"i", {{"density", 1.0}, {"energy_source", 0.75}}}}}};
  component.transform(state);
  component.finally(state);
  Field3D derivative = solver.getTimeDerivs()["Pi"].as<Field3D>();
  BOUT_FOR_SERIAL(i, derivative.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(0.5, derivative[i]);
  }
}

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
  solver.setState({{"Pi", Field3D{1.0}}});
  Options transformed{{"species", {{"i", {{"density", 1.0}}}}}};
  component.transform(transformed);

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
    solver.setState({{"Pe", Field3D{1.0}}});
    Options transformed{{"species", {{"e", {{"density", 1.0}}}}}};
    component.transform(transformed);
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

TEST_F(PressureHeatingTest, ParallelAdvectionDoesNotTransportNegativeTrialPressure) {
  getMesh().ix_separatrix = 0;
  Field3D pressure{-1.0};
  Field3D velocity{1.0};
  for (const auto& i : pressure.getRegion("RGN_ALL")) {
    pressure[i] -= 0.1 * (i.y() - mesh->ystart) * (i.y() - mesh->ystart);
    if (i.y() < mesh->ystart || i.y() > mesh->yend) {
      velocity[i] = -1.0; // Zero velocity at both target faces.
    }
  }
  FakeSolver solver;
  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 1.0}, {"thermal_conduction", false}}}};
  EvolvePressure component("i", options, &solver);
  solver.setState({{"Pi", pressure}});
  Options state{{"fastest_wave", 2.0},
                {"species", {{"i", {{"density", 1.0}, {"velocity", velocity}}}}}};
  component.transform(state);
  const Field3D recovered = state["species"]["i"]["pressure"].as<Field3D>();
  const Field3D temperature = state["species"]["i"]["temperature"].as<Field3D>();
  for (const auto& i : pressure.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(recovered[i], 0.0);
    EXPECT_DOUBLE_EQ(temperature[i], 0.0);
  }
  component.finally(state);
  const Field3D derivative = solver.getTimeDerivs()["Pi"].as<Field3D>();
  BoutReal integral = 0.0;
  BoutReal magnitude = 0.0;
  const auto* coord = mesh->getCoordinates();
  for (const auto& i : derivative.getRegion("RGN_NOBNDRY")) {
    integral += derivative[i] * coord->cell_volume()[i];
    magnitude += std::abs(derivative[i]);
  }
  EXPECT_DOUBLE_EQ(magnitude, 0.0);
  EXPECT_NEAR(integral, 0.0, 1e-12);
}
