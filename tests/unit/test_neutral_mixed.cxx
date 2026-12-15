
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/neutral_mixed.hxx"

#include <cmath>
#include <utility>
#include <vector>

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using NeutralMixedTest = FakeMeshFixture;
// Component test checking only that the state
// includes Nd, Pd, NVd as evolved variables.
TEST_F(NeutralMixedTest, CreateComponent) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d", {{"type", "neutral_mixed"}, {"AA", 2.0}, {"evolve_momentum", true}}}};
  NeutralMixed component("d", options, &solver);

  Options state = solver.getState();

  EXPECT_TRUE(state.isSet("Nd"));
  EXPECT_TRUE(state.isSet("Pd"));
  EXPECT_TRUE(state.isSet("NVd"));
}
// Component test checking only that the state
// includes Nd, Pd as evolved variables when evolve_momentum = false.
TEST_F(NeutralMixedTest, CreateComponentEvolveMomentumFalse) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d", {{"type", "neutral_mixed"}, {"AA", 2.0}, {"evolve_momentum", false}}}};
  NeutralMixed component("d", options, &solver);

  Options state = solver.getState();

  EXPECT_TRUE(state.isSet("Nd"));
  EXPECT_TRUE(state.isSet("Pd"));
  EXPECT_FALSE(state.isSet("NVd"));
}
// Transform test checking only that the state has data set in
// the the required auxiliary variables. Note that boundary conditions
// are also set in the evolved variables.
TEST_F(NeutralMixedTest, Transform) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d", {{"type", "neutral_mixed"}, {"AA", 2.0}, {"evolve_momentum", true}}}};
  NeutralMixed component("d", options, &solver);

  Options state;
  component.transform(state);

  Options& species = state["species"]["d"];
  EXPECT_TRUE(species.isSet("density"));
  EXPECT_TRUE(species.isSet("AA"));
  EXPECT_TRUE(species.isSet("pressure"));
  EXPECT_TRUE(species.isSet("momentum"));
  EXPECT_TRUE(species.isSet("velocity"));
  EXPECT_TRUE(species.isSet("temperature"));
}
// Test of finally() for this component following
// tests of evolve_density and evolve_pressure.
// We provide a state vector where all fields are constants.
// We use finally to compute the ddt() of the evolved
// state variables. For these inputs, the only non-zero
// contribution comes from the sources, which may be tested
// by checking that the ddt() variables match expected constants.
// Note that this test does not check the definition of the
// differential operators in the right-hand-side of the equations.
TEST_F(NeutralMixedTest, Finally) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d", {{"type", "neutral_mixed"}, {"AA", 2.0}, {"evolve_momentum", true}}}};
  NeutralMixed component("d", options, &solver);

  // Call the finally() method with a density, energy, and momentum source
  const Options state = {{"species",
                          {{"d",
                            {{"density", 1.0},
                             {"density_source", 0.5},
                             {"pressure", 1.0},
                             {"energy_source", 1.5},
                             {"momentum", 1.0},
                             {"momentum_source", 0.75},
                             {"temperature", 1.0},
                             {"velocity", 1.0}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  EXPECT_TRUE(ddt.isSet("Nd"));
  Field3D ddt_Nd = ddt["Nd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Nd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Nd[i]);
  }

  EXPECT_TRUE(ddt.isSet("Pd"));
  Field3D ddt_Pd = ddt["Pd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(1.0, ddt_Pd[i]);
  }

  EXPECT_TRUE(ddt.isSet("NVd"));
  Field3D ddt_NVd = ddt["NVd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_NVd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.75, ddt_NVd[i]);
  }
}
// Identical to the test above, but using the collisionality_override variable.
TEST_F(NeutralMixedTest, FinallyCollisionalityOverride) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d",
       {{"type", "neutral_mixed"},
        {"AA", 2.0},
        {"evolve_momentum", true},
        {"collisionality_override", 1.0}}}};
  NeutralMixed component("d", options, &solver);

  // Call the finally() method with a density, energy, and momentum source
  const Options state = {{"species",
                          {{"d",
                            {{"density", 1.0},
                             {"density_source", 0.5},
                             {"pressure", 1.0},
                             {"energy_source", 1.5},
                             {"momentum", 1.0},
                             {"momentum_source", 0.75},
                             {"temperature", 1.0},
                             {"velocity", 1.0}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  EXPECT_TRUE(ddt.isSet("Nd"));
  Field3D ddt_Nd = ddt["Nd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Nd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Nd[i]);
  }

  EXPECT_TRUE(ddt.isSet("Pd"));
  Field3D ddt_Pd = ddt["Pd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(1.0, ddt_Pd[i]);
  }

  EXPECT_TRUE(ddt.isSet("NVd"));
  Field3D ddt_NVd = ddt["NVd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_NVd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.75, ddt_NVd[i]);
  }
}
// Identical to the test above, but using evolve_momentum = false.
TEST_F(NeutralMixedTest, FinallyEvolveMomentumFalse) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d", {{"type", "neutral_mixed"}, {"AA", 2.0}, {"evolve_momentum", false}}}};
  NeutralMixed component("d", options, &solver);

  // Call the finally() method with a density, energy, and momentum source
  const Options state = {{"species",
                          {{"d",
                            {{"density", 1.0},
                             {"density_source", 0.5},
                             {"pressure", 1.0},
                             {"energy_source", 1.5},
                             {"momentum", 1.0},
                             {"momentum_source", 0.75},
                             {"temperature", 1.0},
                             {"velocity", 1.0}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  EXPECT_TRUE(ddt.isSet("Nd"));
  Field3D ddt_Nd = ddt["Nd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Nd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Nd[i]);
  }

  EXPECT_TRUE(ddt.isSet("Pd"));
  Field3D ddt_Pd = ddt["Pd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(1.0, ddt_Pd[i]);
  }

  EXPECT_FALSE(ddt.isSet("NVd"));
}
// Identical to the test above, but using nonorthogonal_operators = true.
TEST_F(NeutralMixedTest, FinallyNonorthogonalOperators) {
  FakeSolver solver;

  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d",
       {{"type", "neutral_mixed"},
        {"AA", 2.0},
        {"evolve_momentum", true},
        {"nonorthogonal_operators", true}}}};
  NeutralMixed component("d", options, &solver);

  // Call the finally() method with a density, energy, and momentum source
  const Options state = {{"species",
                          {{"d",
                            {{"density", 1.0},
                             {"density_source", 0.5},
                             {"pressure", 1.0},
                             {"energy_source", 1.5},
                             {"momentum", 1.0},
                             {"momentum_source", 0.75},
                             {"temperature", 1.0},
                             {"velocity", 1.0}}}}}};
  component.finally(state);

  Options ddt = solver.getTimeDerivs();

  EXPECT_TRUE(ddt.isSet("Nd"));
  Field3D ddt_Nd = ddt["Nd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Nd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.5, ddt_Nd[i]);
  }

  EXPECT_TRUE(ddt.isSet("Pd"));
  Field3D ddt_Pd = ddt["Pd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(1.0, ddt_Pd[i]);
  }

  EXPECT_TRUE(ddt.isSet("NVd"));
  Field3D ddt_NVd = ddt["NVd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_NVd.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ(0.75, ddt_NVd[i]);
  }
}

// General purpose test helper. Has options to enable or disable collision frequencies
// as needed by the tests. Features radial and poloidal variations in P, T and V.
namespace {

Options runNeutralMixedTest(Options options, bool with_collisions = false) {
  FakeSolver solver;

  options["units"] = {
      {"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}};

  // Effectively disable the gradient floors and ceilings - this is necessary
  // because those are tuned to realistic conditions and the tests only check
  // limiter behaviour at the moment. A test that needs a particular value sets
  // it itself, and what it sets is left alone here.
  const auto loosen = [&options](const std::string& key, BoutReal value) {
    if (!options["d"].isSet(key)) {
      options["d"][key] = value;
    }
  };
  loosen("limiter_gradient_floor", 1e-10);
  loosen("limiter_gradient_ceiling", 1e10);

  NeutralMixed component("d", options, &solver);

  Field3D Pn =
      makeField<Field3D>([](Ind3D& i) { return 1.0 + i.x() + 0.5 * i.y(); }, mesh);
  Field3D Tn =
      makeField<Field3D>([](Ind3D& i) { return 1.0 + 0.25 * i.x() + 0.5 * i.y(); }, mesh);
  Field3D Vn =
      makeField<Field3D>([](Ind3D& i) { return 1.0 + 0.5 * i.x() + 0.25 * i.y(); }, mesh);

  // Call the finally() method with a density, energy, and momentum source
  Options state = {{"species",
                    {{"d",
                      {{"density", 1.0},
                       {"density_source", 0.5},
                       {"pressure", Pn},
                       {"energy_source", 1.5},
                       {"momentum", 1.0},
                       {"momentum_source", 0.75},
                       {"temperature", Tn},
                       {"velocity", Vn}}}}}};

  // Simulate collision frequencies if needed
  if (with_collisions) {
    state["species"]["d"]["collision_frequency"] = 1.0;
    state["species"]["d"]["collision_frequencies"]["d_d+_cx"] = 100.0;
  }

  component.finally(state);

  // Construct state with norms for outputVars to add diagnostics to
  Options out{
      {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"Cs0", 1.0}, {"rho_s0", 1.0}};

  component.outputVars(out);

  return out;
}
} // namespace

// Check that flux limiter reduces to a simple harmonic mean when sharpness = 1.0.
TEST_F(NeutralMixedTest, DnnHarmonicLimiter) {

  Options out = runNeutralMixedTest({{"d",
                                      {
                                          {"type", "neutral_mixed"},
                                          {"diagnose", true},
                                          {"AA", 2.0},
                                          {"flux_limiter_sharpness", 1.0},
                                      }}});

  Field3D Dnn = out["Dnnd"].as<Field3D>();
  Field3D Dunl = out["Dnnd_unlimited"].as<Field3D>();
  Field3D Dmax = out["Dnnd_max"].as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(Dnn[i], Dunl[i] * Dmax[i] / (Dunl[i] + Dmax[i]));
  }
}

// Check that an aggressive flux limit limits the flux.
TEST_F(NeutralMixedTest, DnnTightLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"flux_limit", 1e-5}}}});

  Field3D Dnn = out["Dnnd"].as<Field3D>();
  Field3D Dunl = out["Dnnd_unlimited"].as<Field3D>();
  Field3D Dmax = out["Dnnd_max"].as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) {
    EXPECT_LT(Dmax[i], Dunl[i]);
    EXPECT_LT(Dnn[i], Dunl[i]);
    EXPECT_NEAR(Dnn[i], Dmax[i], Dnn[i] * 1e-3);
  }
}

// Check that a loose flux limit doesn't limit the flux.
TEST_F(NeutralMixedTest, DnnLooseLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"flux_limit", 1e6}}}});

  Field3D Dnn = out["Dnnd"].as<Field3D>();
  Field3D Dunl = out["Dnnd_unlimited"].as<Field3D>();
  Field3D Dmax = out["Dnnd_max"].as<Field3D>();
  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) {
    EXPECT_GT(Dmax[i], Dunl[i]);
    EXPECT_NEAR(Dnn[i], Dunl[i], Dnn[i] * 1e-3);
  }
}

// Check that a tight conduction flux limit limits the conductive flux.
TEST_F(NeutralMixedTest, ConductionTightLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_cond_perp", 1e-5},
                                       {"flux_limit_cond_par", 1e-5}}}});

  Field3D kappa_perp = out["kappa_d_perp"].as<Field3D>();
  Field3D kappa_par = out["kappa_d_par"].as<Field3D>();
  Field3D kappa_unlimited = out["kappa_d_unlimited"].as<Field3D>();
  Field3D kappa_max_perp = out["kappa_d_max_perp"].as<Field3D>();
  Field3D kappa_max_par = out["kappa_d_max_par"].as<Field3D>();

  BOUT_FOR_SERIAL(i, kappa_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_LT(kappa_max_perp[i], kappa_unlimited[i]);
    EXPECT_LT(kappa_perp[i], kappa_unlimited[i]);
    EXPECT_NEAR(kappa_perp[i], kappa_max_perp[i], kappa_perp[i] * 1e-3);
    EXPECT_NEAR(kappa_par[i], kappa_max_par[i], kappa_par[i] * 1e-3);
  }
}

// Check that a loose conduction flux limit does not limit the conductive flux.
TEST_F(NeutralMixedTest, ConductionLooseLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_cond_perp", 1e6},
                                       {"flux_limit_cond_par", 1e6}}}});

  Field3D kappa_perp = out["kappa_d_perp"].as<Field3D>();
  Field3D kappa_par = out["kappa_d_par"].as<Field3D>();
  Field3D kappa_unlimited = out["kappa_d_unlimited"].as<Field3D>();
  Field3D kappa_max_perp = out["kappa_d_max_perp"].as<Field3D>();

  BOUT_FOR_SERIAL(i, kappa_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_GT(kappa_max_perp[i], kappa_unlimited[i]);
    EXPECT_NEAR(kappa_perp[i], kappa_unlimited[i], kappa_perp[i] * 1e-3);
    EXPECT_NEAR(kappa_par[i], kappa_unlimited[i], kappa_par[i] * 1e-3);
  }
}

// Check that a tight viscosity flux limit limits the viscous flux.
TEST_F(NeutralMixedTest, ViscosityTightLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_visc_perp", 1e-5},
                                       {"flux_limit_visc_par", 1e-5}}}});

  Field3D eta_perp = out["eta_d_perp"].as<Field3D>();
  Field3D eta_par = out["eta_d_par"].as<Field3D>();
  Field3D eta_unlimited = out["eta_d_unlimited"].as<Field3D>();
  Field3D eta_max_perp = out["eta_d_max_perp"].as<Field3D>();
  Field3D eta_max_par = out["eta_d_max_par"].as<Field3D>();

  BOUT_FOR_SERIAL(i, eta_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_LT(eta_max_perp[i], eta_unlimited[i]);
    EXPECT_LT(eta_perp[i], eta_unlimited[i]);
    EXPECT_NEAR(eta_perp[i], eta_max_perp[i], eta_perp[i] * 1e-3);
    EXPECT_NEAR(eta_par[i], eta_max_par[i], eta_par[i] * 1e-3);
  }
}

// Check that a loose viscosity flux limit does not limit the viscous flux.
TEST_F(NeutralMixedTest, ViscosityLooseLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_visc_perp", 1e6},
                                       {"flux_limit_visc_par", 1e6}}}});

  Field3D eta_perp = out["eta_d_perp"].as<Field3D>();
  Field3D eta_par = out["eta_d_par"].as<Field3D>();
  Field3D eta_unlimited = out["eta_d_unlimited"].as<Field3D>();
  Field3D eta_max_perp = out["eta_d_max_perp"].as<Field3D>();

  BOUT_FOR_SERIAL(i, eta_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_GT(eta_max_perp[i], eta_unlimited[i]);
    EXPECT_NEAR(eta_perp[i], eta_unlimited[i], eta_perp[i] * 1e-3);
    EXPECT_NEAR(eta_par[i], eta_unlimited[i], eta_par[i] * 1e-3);
  }
}

// Check that the explicit diffusion limit can override the flux limitation.
// Dmax is a harmonic mean of the flux limit and the explicit limit, so it will never
// be exactly equal to the explicit limit.
// This test checks if both Dmax and Dnn are within 1% of an explicit limit, and whether
// Dmax is always less than the explicit limit (as expected for a harmonic mean).
TEST_F(NeutralMixedTest, DnnExplicitLimit) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"flux_limit", 0.2},
                                       {"diffusion_limit", 1e-5}}}});

  Field3D Dnn = out["Dnnd"].as<Field3D>();
  Field3D Dmax = out["Dnnd_max"].as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(Dmax[i], 1e-5, 1e-2 * Dmax[i]);
    EXPECT_NEAR(Dnn[i], 1e-5, 1e-2 * Dnn[i]);
    EXPECT_LT(Dmax[i], 1e-5);
  }
}

// Check that adding collisionality reduces Dnn.
TEST_F(NeutralMixedTest, DnnCollisionalityImpact) {

  Options options = {{"d", {{"type", "neutral_mixed"}, {"diagnose", true}, {"AA", 2.0}}}};

  Field3D Dnn = runNeutralMixedTest(options.copy(), false)["Dnnd"].as<Field3D>();
  Field3D Dnn_coll = runNeutralMixedTest(options.copy(), true)["Dnnd"].as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) { EXPECT_LT(Dnn_coll[i], Dnn[i]); }
}

// Check that reducing neutral_lmax raises collisionality floor.
// Lower neutral_lmax leads to a higher nu_pseudo_mfp,
// which increases total nu. and reduces Dnn.
TEST_F(NeutralMixedTest, DnnCollisionalityFloor) {

  Field3D Dnn_lo_lmax = runNeutralMixedTest({{"d",
                                              {{"type", "neutral_mixed"},
                                               {"diagnose", true},
                                               {"AA", 2.0},
                                               {"neutral_lmax", 0.01}}}})["Dnnd"]
                            .as<Field3D>();

  Field3D Dnn_hi_lmax = runNeutralMixedTest({{"d",
                                              {{"type", "neutral_mixed"},
                                               {"diagnose", true},
                                               {"AA", 2.0},
                                               {"neutral_lmax", 100}}}})["Dnnd"]
                            .as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn_lo_lmax.getRegion("RGN_NOBNDRY")) {
    EXPECT_LT(Dnn_lo_lmax[i], Dnn_hi_lmax[i]);
  }
}

// With combined limiters, conduction and viscosity are derived from limited
// Dnn instead of being separately calculated. There is no separate limitation
// for perpendicular and parallel limiters.
TEST_F(NeutralMixedTest, CombinedLimitersDeriveFromDnn) {
  const BoutReal AA = 2.0;
  const BoutReal Nn = 1.0; // density set in the state below

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", AA},
                                       {"combined_limiters", true}}}});

  Field3D Dnn = out["Dnnd"].as<Field3D>();
  Field3D kappa_perp = out["kappa_d_perp"].as<Field3D>();
  Field3D kappa_par = out["kappa_d_par"].as<Field3D>();
  Field3D eta_perp = out["eta_d_perp"].as<Field3D>();
  Field3D eta_par = out["eta_d_par"].as<Field3D>();

  BOUT_FOR_SERIAL(i, Dnn.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(kappa_perp[i], (5. / 2) * Nn * Dnn[i]);
    EXPECT_DOUBLE_EQ(kappa_par[i], kappa_perp[i]);
    EXPECT_DOUBLE_EQ(eta_perp[i], (2. / 5) * AA * kappa_perp[i]);
    EXPECT_DOUBLE_EQ(eta_par[i], eta_perp[i]);
  }
}

// Disabling the viscosity limiter leaves eta unlimited.
TEST_F(NeutralMixedTest, ViscosityLimiterOffLeavesEtaUnlimited) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_visc_perp", -1.0},
                                       {"flux_limit_visc_par", -1.0}}}});

  Field3D eta_perp = out["eta_d_perp"].as<Field3D>();
  Field3D eta_par = out["eta_d_par"].as<Field3D>();
  Field3D eta_unlimited = out["eta_d_unlimited"].as<Field3D>();

  BOUT_FOR_SERIAL(i, eta_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_GT(eta_unlimited[i], 0.0);
    EXPECT_DOUBLE_EQ(eta_perp[i], eta_unlimited[i]);
    EXPECT_DOUBLE_EQ(eta_par[i], eta_unlimited[i]);
  }
}

// Disabling the conduction limiter leaves kappa unlimited.
TEST_F(NeutralMixedTest, ConductionLimiterOffLeavesKappaUnlimited) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"flux_limit_cond_perp", -1.0},
                                       {"flux_limit_cond_par", -1.0}}}});

  Field3D kappa_perp = out["kappa_d_perp"].as<Field3D>();
  Field3D kappa_par = out["kappa_d_par"].as<Field3D>();
  Field3D kappa_unlimited = out["kappa_d_unlimited"].as<Field3D>();

  BOUT_FOR_SERIAL(i, kappa_unlimited.getRegion("RGN_NOBNDRY")) {
    EXPECT_GT(kappa_unlimited[i], 0.0);
    EXPECT_DOUBLE_EQ(kappa_perp[i], kappa_unlimited[i]);
    EXPECT_DOUBLE_EQ(kappa_par[i], kappa_unlimited[i]);
  }
}

// Setting a per-channel option while the limiters are combined throws exception.
TEST_F(NeutralMixedTest, CombinedLimitersRejectPerChannelOptions) {
  EXPECT_THROW(runNeutralMixedTest({{"d",
                                     {{"type", "neutral_mixed"},
                                      {"diagnose", true},
                                      {"AA", 2.0},
                                      {"combined_limiters", true},
                                      {"flux_limit_cond_perp", 0.5}}}}),
               BoutException);
}

/////////////////////////////////////////////////////////////////////////////////
// REGULARISATION
/////////////////////////////////////////////////////////////////////////////////

// Test Dmax in each limit of the regularisation.
TEST_F(NeutralMixedTest, DmaxRegularisationLimits) {

  const auto regularise_Dmax = [](const std::string& key, BoutReal value) {
    return runNeutralMixedTest({{"d",
                                 {{"type", "neutral_mixed"},
                                  {"diagnose", true},
                                  {"AA", 2.0},
                                  {key, value}}}})["Dnnd_max"]
        .as<Field3D>();
  };

  Field3D Dmax_unregularised = regularise_Dmax("limiter_gradient_floor", 1e-10);
  Field3D Dmax_floored = regularise_Dmax("limiter_gradient_floor", 1e3);
  Field3D Dmax_ceilinged = regularise_Dmax("limiter_gradient_ceiling", 1e-4);

  BOUT_FOR_SERIAL(i, Dmax_unregularised.getRegion("RGN_NOBNDRY")) {
    // Flooring the gradient reduces Dmax
    EXPECT_LT(Dmax_floored[i], Dmax_unregularised[i]);

    // Ceiling the gradient increases Dmax
    EXPECT_GT(Dmax_ceilinged[i], Dmax_unregularised[i]);
  }
}
// Test limiter gradient lagging
/////////////////////////////////////////////////////////////////////////////////
//   LagTestNeutrals::Dmax(time, slope) simulates one RHS call at a solver time
//   and returns Dmax for a given Pn gradient.
//
//   Between each call, the only physical quantity that changes is the Pn slope,
//   i.e. the lagged quantity in Dmax. This means if lagging is enabled, Dmax
//   shouldn't change in successive calls if the time doesn't change.
//
//   To test, we simulate three calls with lagging on:
//   - Initial call at t=1 with slope A
//   - Change the slope to B but do not advance time
//   - Advance time to t=2
//   And one call with lagging off:
//   - Fresh call at t=2 with slope B
//
//   The first check confirms that slopes A and B give different Dmax at the first call
//   The second check compares the first two lagged calls. Since time was not advanced,
//     Dmax should remain unchanged at A even though the slope has changed to B.
//   The third check confirms that with lagging enabled, Dmax updates from A to B correctly
//     after time has advanced.

namespace {
// Struct to simulate RHS calls for limiter testing
struct LagTestNeutrals {
  explicit LagTestNeutrals(bool lag)
      : options{
            {"units",
             {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
            {"d",
             {{"type", "neutral_mixed"},
              {"diagnose", true},
              {"AA", 2.0},
              {"lag_limiter_gradient", lag},
              // Keep the regularisation out of the way
              {"limiter_gradient_floor", 1e-10},
              {"limiter_gradient_ceiling", 1e10}}}},
        component("d", options, &solver) {}

  Field3D Dmax(BoutReal time, BoutReal slope) {
    Field3D Pn = makeField<Field3D>(
        [&](Ind3D& i) { return 1.0 + slope * i.x() + 0.5 * i.y(); }, mesh);
    Options state{{"time", time},
                  {"species",
                   {{"d",
                     {{"density", 1.0},
                      {"pressure", Pn},
                      {"temperature", 1.0},
                      {"momentum", 1.0},
                      {"velocity", 1.0}}}}}};
    component.finally(state);

    Options out{
        {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"Cs0", 1.0}, {"rho_s0", 1.0}};
    component.outputVars(out);
    // Deep copy: the component reuses the field's data on the next call
    return copy(out["Dnnd_max"].as<Field3D>());
  }

  FakeSolver solver;
  Options options;
  NeutralMixed component;
};
} // namespace

TEST_F(NeutralMixedTest, LagLimiterGradient) {
  constexpr BoutReal slope_A = 1.0;
  constexpr BoutReal slope_B = 3.0;

  // Create simulated RHS calls
  LagTestNeutrals lagged(true);
  const Field3D A_lag_at_t1 = lagged.Dmax(1.0, slope_A);
  const Field3D B_lag_at_t1 = lagged.Dmax(1.0, slope_B);
  const Field3D B_lag_at_t2 = lagged.Dmax(2.0, slope_B);

  LagTestNeutrals unlagged(false);
  const Field3D B_unlagged_at_t2 = unlagged.Dmax(2.0, slope_B);

  // Baseline: The different slopes A and B result in different Dmax
  ASSERT_FALSE(IsFieldEqual(A_lag_at_t1, B_unlagged_at_t2, "RGN_NOBNDRY"));
  // With lagging on, changing slope without advancing time doesn't change Dmax
  EXPECT_TRUE(IsFieldEqual(B_lag_at_t1, A_lag_at_t1, "RGN_NOBNDRY"));
  // With lagging on, advancing time updates Dmax to the current slope
  EXPECT_TRUE(IsFieldEqual(B_lag_at_t2, B_unlagged_at_t2, "RGN_NOBNDRY"));
}

/////////////////////////////////////////////////////////////////////////////////
// SHEATH TESTS
/////////////////////////////////////////////////////////////////////////////////

namespace {

// Test for zero flux at boundary
void expectZeroedAtTarget(const Field3D& f) {
  Mesh* localmesh = f.getMesh();
  for (int x = localmesh->xstart; x <= localmesh->xend; ++x) {
    for (int z = 0; z < localmesh->LocalNz; ++z) {
      const BoutReal interior = f(x, localmesh->ystart, z);
      ASSERT_GT(interior, 0.0);
      EXPECT_DOUBLE_EQ(f(x, localmesh->ystart - 1, z), -interior);
    }
  }
}

// Test for greater than zero flux at boundary
void expectNotZeroedAtTarget(const Field3D& f) {
  Mesh* localmesh = f.getMesh();
  for (int x = localmesh->xstart; x <= localmesh->xend; ++x) {
    for (int z = 0; z < localmesh->LocalNz; ++z) {
      ASSERT_GT(f(x, localmesh->ystart, z), 0.0);
      EXPECT_GT(f(x, localmesh->ystart - 1, z), 0.0);
    }
  }
}
} // namespace

// Default behaviour: conductivity and viscosity are zeroed at sheath.
// Combined limiters
TEST_F(NeutralMixedTest, CombinedCoefficientsZeroedAtSheath) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", true},
                                       {"zero_sheath_conductivity", true},
                                       {"zero_sheath_viscosity", true}}}});

  expectZeroedAtTarget(out["Dnnd"].as<Field3D>());

  expectZeroedAtTarget(out["kappa_d_perp"].as<Field3D>());
  expectZeroedAtTarget(out["kappa_d_par"].as<Field3D>());
  expectZeroedAtTarget(out["kappa_d_unlimited"].as<Field3D>());

  expectZeroedAtTarget(out["eta_d_perp"].as<Field3D>());
  expectZeroedAtTarget(out["eta_d_par"].as<Field3D>());
  expectZeroedAtTarget(out["eta_d_unlimited"].as<Field3D>());
}

// Default behaviour: conductivity and viscosity are zeroed at sheath.
// Separate limiters
TEST_F(NeutralMixedTest, SeparateCoefficientsZeroedAtSheath) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"zero_sheath_conductivity", true},
                                       {"zero_sheath_viscosity", true}}}});

  expectZeroedAtTarget(out["Dnnd"].as<Field3D>());

  expectZeroedAtTarget(out["kappa_d_perp"].as<Field3D>());
  expectZeroedAtTarget(out["kappa_d_par"].as<Field3D>());
  expectZeroedAtTarget(out["kappa_d_unlimited"].as<Field3D>());

  expectZeroedAtTarget(out["eta_d_perp"].as<Field3D>());
  expectZeroedAtTarget(out["eta_d_par"].as<Field3D>());
  expectZeroedAtTarget(out["eta_d_unlimited"].as<Field3D>());
}

// Conductivity and viscosity are not zeroed at sheath.
// Combined limiters
TEST_F(NeutralMixedTest, CombinedCoefficientsNotZeroedAtSheath) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", true},
                                       {"zero_sheath_conductivity", false},
                                       {"zero_sheath_viscosity", false}}}});

  expectZeroedAtTarget(out["Dnnd"].as<Field3D>());

  expectNotZeroedAtTarget(out["kappa_d_perp"].as<Field3D>());
  expectNotZeroedAtTarget(out["kappa_d_par"].as<Field3D>());
  expectNotZeroedAtTarget(out["kappa_d_unlimited"].as<Field3D>());

  expectNotZeroedAtTarget(out["eta_d_perp"].as<Field3D>());
  expectNotZeroedAtTarget(out["eta_d_par"].as<Field3D>());
  expectNotZeroedAtTarget(out["eta_d_unlimited"].as<Field3D>());
}

// Conductivity and viscosity are not zeroed at sheath.
// Separate limiters
TEST_F(NeutralMixedTest, SeparateCoefficientsNotZeroedAtSheath) {

  Options out = runNeutralMixedTest({{"d",
                                      {{"type", "neutral_mixed"},
                                       {"diagnose", true},
                                       {"AA", 2.0},
                                       {"combined_limiters", false},
                                       {"zero_sheath_conductivity", false},
                                       {"zero_sheath_viscosity", false}}}});

  expectZeroedAtTarget(out["Dnnd"].as<Field3D>());

  expectNotZeroedAtTarget(out["kappa_d_perp"].as<Field3D>());
  expectNotZeroedAtTarget(out["kappa_d_par"].as<Field3D>());
  expectNotZeroedAtTarget(out["kappa_d_unlimited"].as<Field3D>());

  expectNotZeroedAtTarget(out["eta_d_perp"].as<Field3D>());
  expectNotZeroedAtTarget(out["eta_d_par"].as<Field3D>());
  expectNotZeroedAtTarget(out["eta_d_unlimited"].as<Field3D>());
}

/////////////////////////////////////////////////////////////////////////////////
// LAX SOUND SPEED TESTS
/////////////////////////////////////////////////////////////////////////////////

namespace {

Field3D makeNeutralYProfile(const std::vector<BoutReal>& yvals, Mesh* m = mesh) {
  EXPECT_EQ(static_cast<int>(yvals.size()), m->LocalNy);
  Field3D result(0.0, m);
  for (int x = 0; x < m->LocalNx; ++x) {
    for (int y = 0; y < m->LocalNy; ++y) {
      for (int z = 0; z < m->LocalNz; ++z) {
        result(x, y, z) = yvals[static_cast<size_t>(y)];
      }
    }
  }
  return result;
}

Field3DParallel makeNeutralYProfileParallel(const std::vector<BoutReal>& yvals,
                                            Mesh* m = mesh) {
  Field3DParallel result(0.0, m);
  for (int x = 0; x < m->LocalNx; ++x) {
    for (int y = 0; y < m->LocalNy; ++y) {
      for (int z = 0; z < m->LocalNz; ++z) {
        result(x, y, z) = yvals[static_cast<size_t>(y)];
      }
    }
  }
  result.calcParallelSlices();
  return result;
}

// Mock FCI parallel transform whose calcParallelSlices populates yup/ydown
// from adjacent y indices (exercising FCI Div_par_mod / Div_par_fvv slices).
class SliceMockFCITransform : public MockParallelTransform {
public:
  explicit SliceMockFCITransform(Mesh& m) : MockParallelTransform(m, false) {}

  void calcParallelSlices(Field3D& f) override {
    if (!f.hasParallelSlices()) {
      f.splitParallelSlices();
    }
    auto& f_up = f.yup(0);
    auto& f_down = f.ydown(0);
    f_up.allocate();
    f_down.allocate();
    f_up.setRegion("RGN_YPAR_+1");
    f_down.setRegion("RGN_YPAR_-1");
    for (int x = 0; x < mesh.LocalNx; ++x) {
      for (int y = 0; y < mesh.LocalNy; ++y) {
        for (int z = 0; z < mesh.LocalNz; ++z) {
          // Div_par_mod FCI reads f_up[i.yp()] for the +y neighbour of i
          // and f_down[i.ym()] for the -y neighbour of i.
          f_up(x, y, z) = f(x, y, z);
          f_down(x, y, z) = f(x, y, z);
        }
      }
    }
  }
};

} // namespace

// NeutralMixed parallel Rusanov Lax dissipation must use the neutral species'
// own adiabatic sound speed sqrt((5/3) * Tnlim / AA) rather than reading
// state["fastest_wave"] (plasma ion-acoustic or Alfven speed).
TEST_F(NeutralMixedTest, LaxSoundSpeedIgnoresPlasmaFastestWave) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  fmesh->ix_separatrix = 0; // Open field-line targets at ystart and yend
  fmesh->createBoundaries();

  auto run_case = [&](bool lax_flux_on, bool set_plasma_fastest_wave) {
    FakeSolver solver;
    Options options{
        {"units",
         {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
        {"d",
         {{"type", "neutral_mixed"},
          {"AA", 2.0},
          {"evolve_momentum", true},
          {"lax_flux", lax_flux_on},
          {"flux_limit", 0.0},
          {"neutral_conduction", false},
          {"neutral_viscosity", false},
          {"limiter_gradient_floor", 1e-10},
          {"limiter_gradient_ceiling", 1e10}}}};
    NeutralMixed component("d", options, &solver);

    // Non-uniform parallel density bump at rest (Vn = 0) with uniform Tn = 6.0
    const Field3D Nn = makeNeutralYProfile({1.0, 1.0, 4.0, 1.0, 1.0});
    const Field3D Tn = makeNeutralYProfile({6.0, 6.0, 6.0, 6.0, 6.0});
    const Field3D Pn = Nn * Tn;
    const Field3D zero_field = makeNeutralYProfile({0.0, 0.0, 0.0, 0.0, 0.0});

    Options state{{"species",
                   {{"d",
                     {{"density", Nn},
                      {"pressure", Pn},
                      {"temperature", Tn},
                      {"momentum", zero_field},
                      {"velocity", zero_field}}}}}};
    if (set_plasma_fastest_wave) {
      state["fastest_wave"] = makeNeutralYProfile({100.0, 100.0, 100.0, 100.0, 100.0});
    }

    component.finally(state);
    return solver.getTimeDerivs();
  };

  Options ddt_no_fw = run_case(true, false);
  Options ddt_with_fw = run_case(true, true);
  Options ddt_nolax = run_case(false, true);

  const Field3D ddt_Nd_no_fw = ddt_no_fw["Nd"].as<Field3D>();
  const Field3D ddt_Nd_with_fw = ddt_with_fw["Nd"].as<Field3D>();
  const Field3D ddt_Nd_nolax = ddt_nolax["Nd"].as<Field3D>();

  const Field3D ddt_Pd_no_fw = ddt_no_fw["Pd"].as<Field3D>();
  const Field3D ddt_Pd_with_fw = ddt_with_fw["Pd"].as<Field3D>();
  const Field3D ddt_Pd_nolax = ddt_nolax["Pd"].as<Field3D>();

  const Field3D ddt_NVd_no_fw = ddt_no_fw["NVd"].as<Field3D>();
  const Field3D ddt_NVd_with_fw = ddt_with_fw["NVd"].as<Field3D>();

  // At Vn = 0 and Dnn = 0, lax_flux = false produces zero density/pressure evolution,
  // whereas lax_flux = true relaxes the y = 2 density/pressure peak outward.
  for (int z = 0; z < mesh->LocalNz; ++z) {
    EXPECT_DOUBLE_EQ(ddt_Nd_nolax(mesh->xstart, 2, z), 0.0);
    EXPECT_DOUBLE_EQ(ddt_Pd_nolax(mesh->xstart, 2, z), 0.0);
    EXPECT_LT(ddt_Nd_no_fw(mesh->xstart, 2, z), 0.0);
    EXPECT_GT(ddt_Nd_no_fw(mesh->xstart, 1, z), 0.0);
    EXPECT_GT(ddt_Nd_no_fw(mesh->xstart, 3, z), 0.0);
  }

  // Setting plasma fastest_wave = 100.0 must not alter neutral ddt(Nd, Pd, NVd).
  BOUT_FOR_SERIAL(i, ddt_Nd_no_fw.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(ddt_Nd_with_fw[i], ddt_Nd_no_fw[i]);
    EXPECT_DOUBLE_EQ(ddt_Pd_with_fw[i], ddt_Pd_no_fw[i]);
    EXPECT_DOUBLE_EQ(ddt_NVd_with_fw[i], ddt_NVd_no_fw[i]);
  }
}

// transform floors Pn at zero, so Tn = 0 is a state NeutralMixed::finally can
// receive. The Lax wave speed there must be the floored sqrt((5/3) * Tnlim / AA) > 0,
// not sqrt(Tn) = 0, so that a density bump at rest still relaxes.
TEST_F(NeutralMixedTest, LaxSoundSpeedPositiveAtZeroTemperature) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  fmesh->ix_separatrix = 0;
  fmesh->createBoundaries();

  FakeSolver solver;
  Options options{
      {"units",
       {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
      {"d",
       {{"type", "neutral_mixed"},
        {"AA", 2.0},
        {"evolve_momentum", true},
        {"lax_flux", true},
        {"temperature_floor", 0.1},
        {"flux_limit", 0.0},
        {"neutral_conduction", false},
        {"neutral_viscosity", false},
        {"limiter_gradient_floor", 1e-10},
        {"limiter_gradient_ceiling", 1e10}}}};
  NeutralMixed component("d", options, &solver);

  // Density bump at rest (Vn = 0) with Tn = Pn = 0 everywhere
  const Field3D Nn = makeNeutralYProfile({1.0, 1.0, 3.0, 1.0, 1.0});
  const Field3D zero_field = makeNeutralYProfile({0.0, 0.0, 0.0, 0.0, 0.0});

  const Options state{{"species",
                       {{"d",
                         {{"density", Nn},
                          {"pressure", zero_field},
                          {"temperature", zero_field},
                          {"momentum", zero_field},
                          {"velocity", zero_field}}}}}};
  component.finally(state);
  Options ddt = solver.getTimeDerivs();
  const Field3D ddt_Nd = ddt["Nd"].as<Field3D>();

  // With Vn = 0 the only parallel density flux is the Lax term, proportional to the
  // wave speed: zero for sqrt(Tn) = 0, nonzero for softFloor(0, 0.1) = 0.1.
  for (int z = 0; z < mesh->LocalNz; ++z) {
    EXPECT_LT(ddt_Nd(mesh->xstart, 2, z), 0.0);
    EXPECT_GT(ddt_Nd(mesh->xstart, 1, z), 0.0);
    EXPECT_GT(ddt_Nd(mesh->xstart, 3, z), 0.0);
  }
  BOUT_FOR_SERIAL(i, mesh->getRegion3D("RGN_NOBNDRY")) {
    EXPECT_TRUE(std::isfinite(ddt_Nd[i]));
    EXPECT_TRUE(std::isfinite(ddt["Pd"].as<Field3D>()[i]));
    EXPECT_TRUE(std::isfinite(ddt["NVd"].as<Field3D>()[i]));
  }
}

using NeutralMixedTestFCI = FakeMeshFixtureFCI;

// On FCI meshes, FV::Div_par_mod and FV::Div_par_fvv assert
// wave_speed_in.hasParallelSlices(), so NeutralMixed::finally must retain FCI
// parallel slices on sound_speed while still ignoring state["fastest_wave"].
TEST_F(NeutralMixedTestFCI, LaxSoundSpeedKeepsParallelSlicesOnFci) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  auto grid_source = std::make_unique<FakeGridDataSource>(
      Options{{"By", 1.0},
              {"By_cell_ylow", 1.0},
              {"By_cell_yhigh", 1.0},
              {"g_22_cell_ylow", 1.0},
              {"g_22_cell_yhigh", 1.0},
              {"dagp_fv_XX", Field3D(0.0, mesh)},
              {"dagp_fv_XZ", Field3D(0.0, mesh)},
              {"dagp_fv_ZX", Field3D(0.0, mesh)},
              {"dagp_fv_ZZ", Field3D(0.0, mesh)},
              {"dagp_fv_volume", Field3D(1.0, mesh)}});
  fmesh->setGridDataSource(grid_source.get());
  struct RestoreGridSource {
    FakeMesh* m;
    ~RestoreGridSource() { m->setGridDataSource(new FakeGridDataSource()); }
  } restore_grid_source{fmesh};

  mesh->getCoordinates()->setParallelTransform(
      bout::utils::make_unique<SliceMockFCITransform>(*mesh));
  ASSERT_TRUE(mesh->isFci());

  auto run_fci = [&](bool lax_flux_on, bool set_plasma_fastest_wave) {
    FakeSolver solver;
    Options options{
        {"units",
         {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}, {"meters", 1.0}}},
        {"d",
         {{"type", "neutral_mixed"},
          {"AA", 2.0},
          {"evolve_momentum", true},
          {"lax_flux", lax_flux_on},
          {"dissipative", true},
          {"sheath_fci", false},
          {"flux_limit", 0.0},
          {"neutral_conduction", false},
          {"neutral_viscosity", false},
          {"limiter_gradient_floor", 1e-10},
          {"limiter_gradient_ceiling", 1e10}}}};
    NeutralMixed component("d", options, &solver);

    const Field3DParallel Nn = makeNeutralYProfileParallel({1.0, 1.0, 4.0, 1.0, 1.0});
    const Field3DParallel Tn = makeNeutralYProfileParallel({6.0, 6.0, 6.0, 6.0, 6.0});
    const Field3DParallel Pn = makeNeutralYProfileParallel({6.0, 6.0, 24.0, 6.0, 6.0});
    const Field3DParallel zero_field =
        makeNeutralYProfileParallel({0.0, 0.0, 0.0, 0.0, 0.0});

    // Component::set(Options&, Field3DParallel) stores Field3D(value) (retaining
    // yup/ydown parallel slices inside Field3D), so construct state identically.
    Options state{{"species",
                   {{"d",
                     {{"density", Field3D(Nn)},
                      {"pressure", Field3D(Pn)},
                      {"temperature", Field3D(Tn)},
                      {"momentum", Field3D(zero_field)},
                      {"velocity", Field3D(zero_field)}}}}}};
    if (set_plasma_fastest_wave) {
      state["fastest_wave"] =
          Field3D(makeNeutralYProfileParallel({100.0, 100.0, 100.0, 100.0, 100.0}));
    }

    component.finally(state);
    return solver.getTimeDerivs();
  };

  Options ddt_no_fw = run_fci(true, false);
  Options ddt_with_fw = run_fci(true, true);
  Options ddt_nolax = run_fci(false, true);

  const Field3D ddt_Nd_no_fw = ddt_no_fw["Nd"].as<Field3D>();
  const Field3D ddt_Nd_with_fw = ddt_with_fw["Nd"].as<Field3D>();
  const Field3D ddt_Nd_nolax = ddt_nolax["Nd"].as<Field3D>();

  for (int z = 0; z < mesh->LocalNz; ++z) {
    EXPECT_DOUBLE_EQ(ddt_Nd_nolax(mesh->xstart, 2, z), 0.0);
    // FCI dissipative penalty: ddt(Nn) = -Div_par_mod(...) where Div_par_mod adds
    // +0.5 * c_s * ((4 - 1) + (4 - 1)) = +3 * sqrt(5) > 0, so ddt(Nd) = -3 * sqrt(5) < 0.
    EXPECT_NEAR(ddt_Nd_no_fw(mesh->xstart, 2, z), -3.0 * std::sqrt(5.0), 1e-12);
  }

  BOUT_FOR_SERIAL(i, ddt_Nd_no_fw.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(ddt_Nd_with_fw[i], ddt_Nd_no_fw[i]);
    EXPECT_DOUBLE_EQ(ddt_with_fw["Pd"].as<Field3D>()[i],
                     ddt_no_fw["Pd"].as<Field3D>()[i]);
    EXPECT_DOUBLE_EQ(ddt_with_fw["NVd"].as<Field3D>()[i],
                     ddt_no_fw["NVd"].as<Field3D>()[i]);
  }
}
