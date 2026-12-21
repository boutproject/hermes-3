#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_pressure.hxx"
#include "../../include/hermes_utils.hxx" // softFloor
#include "hermes_build_config.hxx"        // hermes::Limiter, generated in the build tree

#include <bout/fv_ops.hxx>

#include <type_traits>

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
                          {"charge", -1.0},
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

// The numerical viscous heating must be computed with the same slope limiter as the
// momentum flux it balances (Div_par_fvv<hermes::Limiter> in evolve_momentum), not with
// the BOUT++ default (MC). With the default MC build both are the same; for any other
// HERMES_SLOPE_LIMITER this test fails if the template argument is dropped.
TEST_F(PressureDiagnosticTest, NumericalViscousHeatingUsesHermesLimiter) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;

  // Non-uniform density, and a velocity with a minimum, so that the left and right
  // differences differ and the limiters give different cell-edge values
  Field3D density{0.0};
  Field3D velocity{0.0};
  for (const auto& i : velocity.getRegion("RGN_ALL")) {
    density[i] = 1.0 + 0.1 * i.y();
    velocity[i] = 0.1 * i.y() * i.y() - 0.6 * i.y() + 0.2 * i.x();
  }
  const BoutReal AA = 2.0;
  const Field3D fastest_wave{3.0};

  const Options state{{"fastest_wave", fastest_wave},
                      {"species",
                       {{"i",
                         {{"AA", AA},
                          {"charge", 1.0},
                          {"density", density},
                          {"pressure", density},
                          {"temperature", 1.0},
                          {"velocity", velocity}}}}}};

  // ddt(Pi) with and without the heating: the difference is exactly Sp_nvh
  Field3D rhs_off;
  Field3D rhs_on;
  for (const bool heating : {false, true}) {
    FakeSolver solver;
    Options options{
        {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
        {"i", {{"thermal_conduction", false}, {"numerical_viscous_heating", heating}}}};
    EvolvePressure component("i", options, &solver);
    component.finally(state);
    (heating ? rhs_on : rhs_off) = solver.getTimeDerivs()["Pi"].as<Field3D>();
  }
  const Field3D nvh = rhs_on - rhs_off;

  // What evolve_pressure should compute: same density floor (default 1e-7),
  // same limiter as the momentum equation
  const Field3D Nlim = softFloor(density, 1e-7);
  Field3D flow_ylow;
  const Field3D expected = (2. / 3) * AA
                           * FV::Div_par_fvv_heating<hermes::Limiter>(
                               Nlim, velocity, fastest_wave, flow_ylow, false);

  ASSERT_GT(max(abs(expected), false), 1e-8); // the heating is not trivially zero
  for (const auto& i : nvh.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(nvh[i], expected[i], 1e-12 * (1.0 + std::abs(rhs_off[i])));
  }

  if constexpr (!std::is_same_v<hermes::Limiter, FV::MC>) {
    // Check the profile actually separates this limiter from MC, so the test above
    // would catch a fallback to the BOUT++ default
    Field3D flow_mc;
    const Field3D with_mc =
        (2. / 3) * AA
        * FV::Div_par_fvv_heating<FV::MC>(Nlim, velocity, fastest_wave, flow_mc, false);
    EXPECT_GT(max(abs(with_mc - expected), false), 1e-8);
  }
}

// Neutral species do not couple to plasma waves in their parallel fluxes, so an
// uncharged species must ignore state["fastest_wave"] and use its own sqrt(T / AA).
// A charged species must still use fastest_wave.
TEST_F(EvolvePressureTest, FastestWaveOnlyForChargedSpecies) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  const Field3D pressure =
      makeField<Field3D>([](const Ind3D& i) { return (i.y() == 2) ? 3.0 : 1.0; });

  auto rhs = [&](BoutReal charge, bool set_fastest_wave) {
    FakeSolver solver;
    Options options{
        {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
        {"d", {{"AA", 2.0}, {"charge", charge}, {"thermal_conduction", false}}}};
    EvolvePressure component("d", options, &solver);
    Options state{{"species",
                   {{"d",
                     {{"AA", 2.0},
                      {"density", 1.0},
                      {"pressure", pressure},
                      {"temperature", pressure},
                      {"velocity", 0.0}}}}}};
    if (charge != 0.0) {
      state["species"]["d"]["charge"] = charge;
    }
    if (set_fastest_wave) {
      state["fastest_wave"] = 100.0;
    }
    component.finally(state);
    return copy(solver.getTimeDerivs()["Pd"].as<Field3D>());
  };

  // Uncharged: the own-species wave speed is used whether or not fastest_wave is set
  EXPECT_TRUE(IsFieldEqual(rhs(0.0, true), rhs(0.0, false), "RGN_NOBNDRY"));
  // Charged: fastest_wave replaces it, which changes the Lax flux at the bump
  EXPECT_GT(max(abs(rhs(1.0, true) - rhs(1.0, false)), false), 1e-6);
}
