
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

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

namespace {
/// Options and state for the dilution heating tests: d+ flows out of the upper
/// targets and recycles into d, whose parallel velocity varies along y
Options dilutionOptions(bool heating, bool set_flag = true) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["diagnose"] = true;
  if (set_flag) {
    options["d+"]["recycle_dilution_heating"] = heating;
  }
  return options;
}

Options dilutionState() {
  Options field_options;
  auto make = [&](const std::string& expr) {
    return FieldFactory::get()->create3D(expr, &field_options, bout::globals::mesh);
  };
  Options state;
  state["species"]["d+"]["AA"] = 2.0;
  state["species"]["d+"]["density"] = 1.0;
  state["species"]["d+"]["velocity"] = 1.0;
  state["species"]["d+"]["temperature"] = 1.0;
  state["species"]["d+"]["pressure"] = 1.0;

  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = 1.0;
  state["species"]["d"]["velocity"] = make("0.4 + 0.3*y");
  state["species"]["d"]["temperature"] = 1.0;
  state["species"]["d"]["pressure"] = 1.0;
  return state;
}
} // namespace

// Flag off (explicitly or by default) must not change anything
TEST_F(RecyclingTest, DilutionHeatingOffIsBitIdentical) {
  Options state_default = dilutionState();
  Options state_off = dilutionState();

  Options options_default = dilutionOptions(false, false);
  Recycling component_default("test", options_default, nullptr);
  component_default.declareAllSpecies({"d+", "d"});
  component_default.transform(state_default);

  Options options_off = dilutionOptions(false);
  Recycling component_off("test", options_off, nullptr);
  component_off.declareAllSpecies({"d+", "d"});
  component_off.transform(state_off);

  for (const std::string var : {"density_source", "energy_source"}) {
    EXPECT_TRUE(IsFieldEqual(get<Field3D>(state_off["species"]["d"][var]),
                             get<Field3D>(state_default["species"]["d"][var]),
                             "RGN_NOBNDRY", 0.0))
        << var;
  }

  Options outputs = {{"Tnorm", 1.0}, {"Nnorm", 1.0}, {"Omega_ci", 1.0}};
  component_off.outputVars(outputs);
  EXPECT_FALSE(outputs.isSet("Ed_target_recycle_ke"));
}

// Recycled atoms are born at rest: the neutral kinetic energy they dilute,
// 1/2 m V^2 per atom, must go into the neutral energy source
TEST_F(RecyclingTest, DilutionHeatingIsHalfMV2S) {
  Options state_off = dilutionState();
  Options state_on = dilutionState();

  Options options_off = dilutionOptions(false);
  Recycling component_off("test", options_off, nullptr);
  component_off.declareAllSpecies({"d+", "d"});
  component_off.transform(state_off);

  Options options_on = dilutionOptions(true);
  Recycling component_on("test", options_on, nullptr);
  component_on.declareAllSpecies({"d+", "d"});
  component_on.transform(state_on);

  const Field3D Vn = get<Field3D>(state_on["species"]["d"]["velocity"]);
  const Field3D density_source = get<Field3D>(state_on["species"]["d"]["density_source"]);
  const Field3D energy_on = get<Field3D>(state_on["species"]["d"]["energy_source"]);
  const Field3D energy_off = get<Field3D>(state_off["species"]["d"]["energy_source"]);

  // The particle source does not change
  EXPECT_TRUE(IsFieldEqual(density_source,
                           get<Field3D>(state_off["species"]["d"]["density_source"]),
                           "RGN_NOBNDRY", 0.0));

  Options outputs = {{"Tnorm", 1.0}, {"Nnorm", 1.0}, {"Omega_ci", 1.0}};
  component_on.outputVars(outputs);
  ASSERT_TRUE(outputs.isSet("Ed_target_recycle_ke"));
  const Field3D ke_channel = get<Field3D>(outputs["Ed_target_recycle_ke"]);

  int ncells = 0;
  BOUT_FOR_SERIAL(i, energy_on.getRegion("RGN_NOBNDRY")) {
    const BoutReal expected = 0.5 * 2.0 * SQ(Vn[i]) * density_source[i];
    EXPECT_NEAR(energy_on[i] - energy_off[i], expected, 1e-12) << i.x() << " " << i.y();
    EXPECT_NEAR(ke_channel[i], expected, 1e-12) << i.x() << " " << i.y();
    if (density_source[i] > 0.0) {
      ++ncells;
    }
  }
  // Only the upper targets recycle here (d+ flows in +y), and they must be hit
  EXPECT_GT(ncells, 0);
}
