
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"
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

namespace {
/// FakeMesh for the ExB target recycling tests: two x guard cells (the XPPM operator
/// reads n(i+2)), open field lines so every x has both targets, g23 != 0 so a radial
/// phi gradient drives a poloidal ExB flow, and non-uniform J and dy so a wrong volume
/// factor shows up
class RecyclingExBTest : public FakeMeshFixture_tmpl<7, 5, 3, false, 2> {
public:
  void SetUp() override {
    static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
    // Boundary regions, so applyBoundary("neumann") fills the guard cells the XPPM
    // operator reads (communicate does nothing on FakeMesh)
    static_cast<FakeMesh*>(mesh)->createBoundaries();
    auto* coords = mesh->getCoordinates();
    coords->setContravariantMetricTensor(
        ContravariantMetricTensor(1.0, 1.0, 1.0, 0.0, 0.0, 0.5));
    using FieldMetric = Coordinates::FieldMetric;
    coords->setJ(makeField<FieldMetric>([](typename FieldMetric::ind_type& i) {
      return 1.0 + (0.1 * i.x()) + (0.05 * i.y());
    }));
    coords->setDy(makeField<FieldMetric>([](typename FieldMetric::ind_type& i) {
      return 0.8 + (0.03 * i.x()) + (0.1 * i.y());
    }));
  }
};

/// Recycling options: d+ recycles into d at the targets with fast recycling on
Options exbOptions(bool exb, bool set_flag = true) {
  Options options;
  options["units"]["eV"] = 1.0;
  // Fast recycling needs the sheath_boundary_simple section (for gamma_i)
  options["sheath_boundary_simple"]["gamma_i"] = 3.5;
  options["test"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["target_recycle_multiplier"] = 0.99;
  options["d+"]["target_recycle_energy"] = 3.5;
  options["d+"]["target_fast_recycle_fraction"] = 0.8;
  options["d+"]["target_fast_recycle_energy_factor"] = 0.48;
  options["d+"]["diagnose"] = true;
  if (set_flag) {
    options["d+"]["target_recycle_exb"] = exb;
  }
  return options;
}

/// State with phi = sign * 0.3 x, so the poloidal ExB flow goes to the lower targets
/// for sign = +1 and to the upper targets for sign = -1. No parallel flow, so only the
/// ExB flux reaches the targets. N and P vary in x and y
Options exbState(BoutReal sign) {
  Options state;
  state["species"]["d+"]["AA"] = 2.0;
  state["species"]["d+"]["charge"] = 1.0;
  state["species"]["d+"]["density"] =
      makeField<Field3D>([](Ind3D& i) { return 1.0 + (0.1 * i.x()) + (0.07 * i.y()); });
  state["species"]["d+"]["pressure"] =
      makeField<Field3D>([](Ind3D& i) { return 0.5 + (0.05 * i.x()) + (0.11 * i.y()); });
  state["species"]["d+"]["temperature"] = 1.0;
  state["species"]["d+"]["velocity"] = 0.0;

  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = 1.0;
  state["species"]["d"]["velocity"] = 0.0;
  state["species"]["d"]["temperature"] = 1.0;
  state["species"]["d"]["pressure"] = 1.0;

  state["fields"]["phi"] = makeField<Field3D>([sign](Ind3D& i) { return sign * 0.3 * i.x(); });
  return state;
}

/// Target term of the ExB divergence: the part of Div_n_bxGrad_f_B_XPPM that comes from
/// the target faces, i.e. the outflow rate per unit volume in the target cells
Field3D exbTargetTerm(const Field3D& n, const Field3D& phi) {
  return Div_n_bxGrad_f_B_XPPM(n, phi, true, true, true)
         - Div_n_bxGrad_f_B_XPPM(n, phi, false, true, true);
}
} // namespace

// Flag off (explicitly or by default) must not change anything, also with phi set
TEST_F(RecyclingExBTest, ExBRecycleOffIsBitIdentical) {
  Options state_default = exbState(1.0);
  Options state_off = exbState(1.0);

  Options options_default = exbOptions(false, false);
  Recycling component_default("test", options_default, nullptr);
  component_default.declareAllSpecies({"d+", "d"});
  component_default.transform(state_default);

  Options options_off = exbOptions(false);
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
  EXPECT_FALSE(outputs.isSet("Sd_target_recycle_exb"));
  EXPECT_FALSE(outputs.isSet("Ed_target_recycle_exb"));
}

// The recycled ExB particle source is the multiplier times the ExB outflow that
// Div_n_bxGrad_f_B_XPPM removes through the target faces, and the energy source is the
// fast part (3/2 of the ExB P outflow) plus the thermal part, at both targets
TEST_F(RecyclingExBTest, ExBRecycleIsMultiplierTimesTargetFlux) {
  const BoutReal multiplier = 0.99;
  const BoutReal fast_fraction = 0.8;
  const BoutReal fast_factor = 0.48;
  const BoutReal energy = 3.5;

  for (const BoutReal sign : {1.0, -1.0}) {
    SCOPED_TRACE(sign > 0 ? "lower targets" : "upper targets");
    Options state_off = exbState(sign);
    Options state_on = exbState(sign);

    Options options_off = exbOptions(false);
    Recycling component_off("test", options_off, nullptr);
    component_off.declareAllSpecies({"d+", "d"});
    component_off.transform(state_off);

    Options options_on = exbOptions(true);
    Recycling component_on("test", options_on, nullptr);
    component_on.declareAllSpecies({"d+", "d"});
    component_on.transform(state_on);

    const Field3D N = get<Field3D>(state_on["species"]["d+"]["density"]);
    const Field3D P = get<Field3D>(state_on["species"]["d+"]["pressure"]);
    const Field3D phi = get<Field3D>(state_on["fields"]["phi"]);
    const Field3D n_out = exbTargetTerm(N, phi);
    const Field3D p_out = exbTargetTerm(P, phi);

    const Field3D dn = get<Field3D>(state_on["species"]["d"]["density_source"])
                       - get<Field3D>(state_off["species"]["d"]["density_source"]);
    const Field3D de = get<Field3D>(state_on["species"]["d"]["energy_source"])
                       - get<Field3D>(state_off["species"]["d"]["energy_source"]);

    Options outputs = {{"Tnorm", 1.0}, {"Nnorm", 1.0}, {"Omega_ci", 1.0}};
    component_on.outputVars(outputs);
    ASSERT_TRUE(outputs.isSet("Sd_target_recycle_exb"));
    ASSERT_TRUE(outputs.isSet("Ed_target_recycle_exb"));
    const Field3D s_channel = get<Field3D>(outputs["Sd_target_recycle_exb"]);
    const Field3D e_channel = get<Field3D>(outputs["Ed_target_recycle_exb"]);

    int ncells = 0;
    BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
      const BoutReal expected_n = multiplier * n_out[i];
      const BoutReal expected_e =
          (multiplier * fast_factor * fast_fraction * 1.5 * p_out[i])
          + (expected_n * (1 - fast_fraction) * energy);
      EXPECT_NEAR(dn[i], expected_n, 1e-12) << i.x() << " " << i.y();
      EXPECT_NEAR(de[i], expected_e, 1e-12) << i.x() << " " << i.y();
      EXPECT_NEAR(s_channel[i], expected_n, 1e-12) << i.x() << " " << i.y();
      EXPECT_NEAR(e_channel[i], expected_e, 1e-12) << i.x() << " " << i.y();
      if (n_out[i] > 1e-6) {
        ++ncells;
      }
    }
    // Every interior x column has an ExB outflow through one of its targets
    EXPECT_EQ(ncells, (mesh->xend - mesh->xstart + 1) * mesh->LocalNz);
  }
}

// In pump cells the pump multiplier is used, as for the parallel flux
TEST_F(RecyclingExBTest, ExBRecyclePumpUsesPumpMultiplier) {
  static_cast<FakeMesh*>(mesh)->setGridDataSource(
      new FakeGridDataSource({{"is_pump", 1.0}}));

  Options state_off = exbState(-1.0);
  Options state_on = exbState(-1.0);

  Options options_off = exbOptions(false);
  options_off["d+"]["neutral_pump"] = true;
  options_off["d+"]["pump_recycle_multiplier"] = 0.5;
  Recycling component_off("test", options_off, nullptr);
  component_off.declareAllSpecies({"d+", "d"});
  component_off.transform(state_off);

  Options options_on = exbOptions(true);
  options_on["d+"]["neutral_pump"] = true;
  options_on["d+"]["pump_recycle_multiplier"] = 0.5;
  Recycling component_on("test", options_on, nullptr);
  component_on.declareAllSpecies({"d+", "d"});
  component_on.transform(state_on);

  const Field3D n_out =
      exbTargetTerm(get<Field3D>(state_on["species"]["d+"]["density"]),
                    get<Field3D>(state_on["fields"]["phi"]));
  const Field3D dn = get<Field3D>(state_on["species"]["d"]["density_source"])
                     - get<Field3D>(state_off["species"]["d"]["density_source"]);

  int ncells = 0;
  BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(dn[i], 0.5 * n_out[i], 1e-12) << i.x() << " " << i.y();
    if (n_out[i] > 1e-6) {
      ++ncells;
    }
  }
  EXPECT_GT(ncells, 0);
}

// Without boundary or poloidal ExB fluxes nothing leaves through the targets, so
// recycling it would create particles: the option must refuse
TEST_F(RecyclingExBTest, ExBRecycleNeedsTargetExBFlux) {
  for (const std::string flag : {"bndry_flux", "poloidal_flows"}) {
    SCOPED_TRACE(flag);
    Options options = exbOptions(true);
    options["d+"][flag] = false;
    EXPECT_THROW(Recycling("test", options, nullptr), BoutException);
  }
}
