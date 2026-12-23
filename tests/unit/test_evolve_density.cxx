
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"
#include "../../include/evolve_density.hxx"

#include <bout/constants.hxx>

#include <cmath>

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

using EvolveDensityExbTest = FakeMeshFixture_tmpl<7, 5, 4, false, 2>;

/// Check that ExB flows are output, and included in the total particle flows
TEST_F(EvolveDensityExbTest, OutputExbFlows) {
  FakeSolver solver;

  Options options{
      {"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
      {"i",
       {{"AA", 2.0}, {"charge", 1.0}, {"diagnose", true}, {"poloidal_flows", false}}}};
  EvolveDensity component("i", options, &solver);

  Field3D N, phi;
  N.allocate();
  phi.allocate();
  BOUT_FOR_SERIAL(ind, N.getRegion("RGN_ALL")) {
    const BoutReal z = TWOPI * ind.z() / mesh->LocalNz;
    N[ind] = 2.5 + 0.2 * ind.x() + 0.3 * std::cos(z);
    phi[ind] = 0.3 * std::sin(z) * (1.0 + 0.1 * ind.x());
  }

  Options state{{"species", {{"i", {{"particle_flow_xlow", -0.1}}}}}};
  component.transform(state);
  state["species"]["i"]["density"].force(N); // Replace with a known density
  state["fields"]["phi"] = phi;
  component.finally(state);

  Options outputs{{"Nnorm", 1.}, {"Omega_ci", 1.}, {"rho_s0", 1.}};
  component.outputVars(outputs);

  Field3D exb_xlow, exb_ylow;
  Div_n_bxGrad_f_B_XPPM(N, phi, true, false, true, &exb_xlow, &exb_ylow);

  EXPECT_TRUE(
      IsFieldEqual(get<Field3D>(outputs["pfi_exb_xlow"]), exb_xlow, "RGN_NOBNDRY"));
  EXPECT_TRUE(IsFieldEqual(get<Field3D>(outputs["pfi_tot_xlow"]), Field3D{exb_xlow - 0.1},
                           "RGN_NOBNDRY"));
}
