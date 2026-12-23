
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_density.hxx"
#include "../../include/recycling.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

#include <bout/field_factory.hxx> // For generating functions

// Reuse the "standard" fixture for FakeMesh
using RecyclingTest = FakeMeshFixture;

// Increase velocity, pressure and temperature
// and check that recycled density and energy sources increase
TEST_F(RecyclingTest, RecycleSourceChange) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;

  Options state1;
  Options state2;

  state1["species"]["d+"]["AA"] = 2.0;
  state1["species"]["d+"]["density"] = 1.0;

  state1["species"]["d"]["AA"] = 2.0;
  state1["species"]["d"]["density"] = 1.0;
  state1["species"]["d"]["velocity"] = 1.0;
  state1["species"]["d"]["temperature"] = 1.0;
  state1["species"]["d"]["pressure"] = 1.0;

  state2 = state1.copy();
  state1["species"]["d+"]["velocity"] = 1.0;
  state1["species"]["d+"]["temperature"] = 1.0;
  state1["species"]["d+"]["pressure"] = 1.0;

  state2["species"]["d+"]["velocity"] = 2.0;
  state2["species"]["d+"]["pressure"] = 2.0;
  state2["species"]["d+"]["temperature"] = 2.0;

  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state1);
  component.transform(state2);

  Field3D density_source1 = state1["species"]["d"]["density_source"];
  Field3D density_source2 = state2["species"]["d"]["density_source"];

  Field3D energy_source1 = state1["species"]["d"]["energy_source"];
  Field3D energy_source2 = state2["species"]["d"]["energy_source"];

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {

      auto i = indexAt(density_source1, r.ind, mesh->yend, jz);

      ASSERT_GT(density_source2[i], density_source1[i]);
      ASSERT_GT(energy_source2[i], energy_source1[i]);
    }
  }
}

// Test that enabling the pump leads to a non-zero pump neutral sink
// on targets
TEST_F(RecyclingTest, TargetPumpSource) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["neutral_pump"] = true;
  options["d+"]["pump_recycle_multiplier"] = 0.5;
  options["d+"]["diagnose"] = true;
  options["d"]["diagnose"] = true;

  Options state;

  state["species"]["d+"]["AA"] = 2.0;
  state["species"]["d+"]["density"] = 1.0;
  state["species"]["d+"]["velocity"] = 1.0;
  state["species"]["d+"]["temperature"] = 1.0;
  state["species"]["d+"]["pressure"] = 1.0;

  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = 1.0;
  state["species"]["d"]["velocity"] = 1.0;
  state["species"]["d"]["temperature"] = 1.0;
  state["species"]["d"]["pressure"] = 1.0;

  static_cast<FakeMesh*>(mesh)->setGridDataSource(
      new FakeGridDataSource({{"is_pump", 1.0}}));

  Recycling component("test", options, nullptr);
  component.declareAllSpecies({"d+", "d"});
  component.transform(state);

  Options outputs = {
      {"Tnorm", 1.0},
      {"Nnorm", 1.0},
      {"Omega_ci", 1.0},
  };

  component.outputVars(outputs);

  ASSERT_TRUE(outputs.isSet("Sd_pump"));
  ASSERT_TRUE(outputs.isSet("Ed_pump"));

  auto pump_density_source = get<Field3D>(outputs["Sd_pump"]);
  auto pump_energy_source = get<Field3D>(outputs["Ed_pump"]);
  auto is_pump = get<Field3D>(outputs["is_pump"]);

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {

      auto i = indexAt(pump_density_source, r.ind, mesh->yend, jz);

      ASSERT_LT(pump_density_source[i], 0.0);
      ASSERT_LT(pump_energy_source[i], 0.0);
    }
  }
}

// Test that recycling source matches outgoing ion flux at 100% recycling
TEST_F(RecyclingTest, TargetRecyclingMatchesOutgoingIonFlux) {
  auto make_metric = [](const auto& fn) {
    Coordinates::FieldMetric field{0.0, mesh};
    BOUT_FOR_SERIAL(i, field.getRegion("RGN_ALL")) { field[i] = fn(i.x(), i.y()); }
    return field;
  };

  auto dx = make_metric([](int x, int y) { return 0.8 + 0.15 * x + 0.1 * y; });
  auto dy = make_metric([](int x, int y) { return 0.5 + 0.05 * x + 0.12 * y; });
  auto dz = make_metric([](int x, int y) { return 1.1 + 0.2 * x + 0.08 * y; });
  auto J = make_metric([](int x, int y) { return 1.2 + 0.25 * x + 0.35 * y; });
  auto g_22 = make_metric([](int x, int y) { return 0.9 + 0.1 * x + 0.4 * y; });
  Coordinates::FieldMetric one{1.0, mesh};
  Coordinates::FieldMetric zero{0.0, mesh};

  auto coords = std::make_shared<Coordinates>(mesh, dx, dy, dz, J, one, one, 1.0 / g_22,
                                              one, zero, zero, zero, one, g_22, one, zero,
                                              zero, zero, zero, zero);
  auto* fake_mesh = static_cast<FakeMesh*>(mesh);
  fake_mesh->ix_separatrix = 0; // Open field lines terminating on Y targets
  fake_mesh->setCoordinates(coords);

  FakeSolver solver;
  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"test", {{"species", "d+"}}},
                  {"d+",
                   {{"AA", 2.0},
                    {"charge", 1.0},
                    {"diagnose", true},
                    {"recycle_as", "d"},
                    {"target_recycle", true},
                    {"target_recycle_multiplier", 1.0}}}};

  EvolveDensity evolve_ions("d+", options, &solver);
  Recycling recycling("test", options, nullptr);
  recycling.declareAllSpecies({"d+", "d"});

  Field3D Ni = 0.0;
  Field3D Vi = 0.0;
  Field3D Ti = 0.0;
  const BoutReal y_mid = 0.5 * (mesh->ystart + mesh->yend) - 0.2;
  BOUT_FOR_SERIAL(i, Ni.getRegion("RGN_ALL")) {
    Ni[i] = 1.5 + 0.3 * i.x() + 0.2 * i.y() + 0.05 * i.z();
    Ti[i] = 2.0 + 0.1 * i.y() + 0.05 * i.z();
    // Outgoing at both targets: Vi < 0 at lower Y, Vi > 0 at upper Y
    Vi[i] = (i.y() - y_mid) * (1.0 + 0.2 * i.x() + 0.1 * i.z());
  }

  Options state{{"species",
                 {{"d+",
                   {{"AA", 2.0},
                    {"density", Ni},
                    {"velocity", Vi},
                    {"temperature", Ti},
                    {"density_source", Field3D{0.0}}}},
                  {"d",
                   {{"AA", 2.0},
                    {"density", Field3D{1.0}},
                    {"temperature", Field3D{1.0}},
                    {"pressure", Field3D{1.0}}}}}}};

  recycling.transform(state);
  evolve_ions.finally(state);

  Options outputs{{"Nnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
  evolve_ions.outputVars(outputs);

  const Field3D neutral_source = state["species"]["d"]["density_source"].as<Field3D>();
  const Field3D ion_flow_ylow = get<Field3D>(outputs["pfd+_tot_ylow"]);
  const Field3D ddt_ion_density = solver.getTimeDerivs()["Nd+"].as<Field3D>();
  const auto& volume = coords->cell_volume();

  BoutReal total_outgoing_ion_flow = 0.0;

  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      const auto i = indexAt(neutral_source, r.ind, mesh->ystart, jz);
      const BoutReal outgoing_ion_flow = -ion_flow_ylow[i];
      ASSERT_GT(outgoing_ion_flow, 0.0);
      EXPECT_NEAR(neutral_source[i] * volume[i], outgoing_ion_flow, 1e-13);
      total_outgoing_ion_flow += outgoing_ion_flow;
    }
  }

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      const auto i = indexAt(neutral_source, r.ind, mesh->yend, jz);
      const BoutReal outgoing_ion_flow = ion_flow_ylow[i.yp()];
      ASSERT_GT(outgoing_ion_flow, 0.0);
      EXPECT_NEAR(neutral_source[i] * volume[i], outgoing_ion_flow, 1e-13);
      total_outgoing_ion_flow += outgoing_ion_flow;
    }
  }

  BoutReal total_neutral_source = 0.0;
  BoutReal total_ion_loss = 0.0;
  BOUT_FOR_SERIAL(i, neutral_source.getRegion("RGN_NOBNDRY")) {
    total_neutral_source += neutral_source[i] * volume[i];
    total_ion_loss -= ddt_ion_density[i] * volume[i];
  }

  EXPECT_NEAR(total_neutral_source, total_outgoing_ion_flow, 1e-12);
  EXPECT_NEAR(total_neutral_source, total_ion_loss, 1e-12);
}
