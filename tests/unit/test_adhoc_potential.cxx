#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/adhoc_potential.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using AdhocPotentialTest = FakeMeshFixture;

TEST_F(AdhocPotentialTest, NeedsElectronTemperature) {
  Options options = {{"units", {{"inv_meters_cubed", 1.0}}},
                     {"test", {{"charge", 1.0}, {"AA", 2.0}}}};

  ASSERT_THROW(AdhocPotential component("test", options, nullptr), BoutException);
}

TEST_F(AdhocPotentialTest, SetSheathPhi) {
  Options options;
  options["units"]["eV"] = 1.0;

  AdhocPotential component("e", options, nullptr);

  Options state;
  Field3D Te = 10.0;
  state["species"]["e"]["temperature"] = Te;

  component.transform(state);

  ASSERT_TRUE(IsFieldEqual(state["fields"]["phi"].as<Field3D>(), 30.0, "RGN_ALL"));
}
