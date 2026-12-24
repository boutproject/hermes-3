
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

// Check 100% target recycling conservation with non-uniform guard-cell metrics
// and SOL recycling enabled without radial edge flows
TEST_F(RecyclingTest, TargetConservationAndSolWithoutFlows) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  Coordinates::FieldMetric metric{0.0, mesh};
  BOUT_FOR_SERIAL(i, metric.getRegion("RGN_ALL")) { metric[i] = 1.0 + i.y(); }
  auto* coord = mesh->getCoordinates();
  coord->setDx(metric, false);
  coord->setJ(metric, false);

  FakeSolver solver;
  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"test", {{"species", "d+"}}},
                  {"d+",
                   {{"AA", 2.0},
                    {"charge", 1.0},
                    {"recycle_as", "d"},
                    {"target_recycle", true},
                    {"sol_recycle", true}}}};

  EvolveDensity evolve_ions("d+", options, &solver);
  Recycling recycling("test", options, nullptr);
  recycling.declareAllSpecies({"d+", "d"});

  Field3D Vi = 0.0;
  const BoutReal y_mid = 0.5 * (mesh->ystart + mesh->yend);
  BOUT_FOR_SERIAL(i, Vi.getRegion("RGN_ALL")) { Vi[i] = i.y() - y_mid; }

  Options state{{"species",
                 {{"d+",
                   {{"AA", 2.0},
                    {"density", Field3D{1.0}},
                    {"velocity", Vi},
                    {"temperature", Field3D{1.0}},
                    {"density_source", Field3D{0.0}}}},
                  {"d",
                   {{"AA", 2.0},
                    {"density", Field3D{1.0}},
                    {"temperature", Field3D{1.0}},
                    {"pressure", Field3D{1.0}}}}}}};

  recycling.transform(state);
  evolve_ions.finally(state);

  const Field3D neutral_source = state["species"]["d"]["density_source"].as<Field3D>();
  const Field3D ddt_ion_density = solver.getTimeDerivs()["Nd+"].as<Field3D>();

  BoutReal neutral_source_int = 0.0;
  BoutReal ion_loss_int = 0.0;
  BOUT_FOR_SERIAL(i, neutral_source.getRegion("RGN_NOBNDRY")) {
    neutral_source_int += neutral_source[i] * coord->cell_volume()[i];
    ion_loss_int -= ddt_ion_density[i] * coord->cell_volume()[i];
  }

  EXPECT_GT(neutral_source_int, 0.0);
  EXPECT_NEAR(neutral_source_int, ion_loss_int, 1e-12);
}
