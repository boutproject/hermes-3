
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/neutral_boundary.hxx"
#include "../../include/recycling.hxx"

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

#include <bout/constants.hxx>

#include <cmath>
#include <vector>

// Reuse the "standard" fixture for FakeMesh
using NeutralBoundaryTest = FakeMeshFixture;

namespace {
/// Apply neutral_boundary to a neutral species "d" with uniform
/// (normalised) density and temperature, and return the energy source
Field3D neutralBoundaryEnergySource(Options& options, BoutReal density,
                                    BoutReal temperature) {
  NeutralBoundary component("d", options, nullptr);

  Options state;
  state["species"]["d"]["AA"] = 2.0;
  state["species"]["d"]["density"] = density;
  state["species"]["d"]["temperature"] = temperature;
  state["species"]["d"]["pressure"] = density * temperature;

  component.transform(state);

  return get<Field3D>(state["species"]["d"]["energy_source"]);
}

enum class Wall { target, sol, pfr };

/// Cells next to the given wall
std::vector<Ind3D> wallCells(const Field3D& f, Wall wall) {
  std::vector<Ind3D> cells;
  if (wall == Wall::target) {
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        cells.push_back(indexAt(f, r.ind, mesh->ystart, jz));
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        cells.push_back(indexAt(f, r.ind, mesh->yend, jz));
      }
    }
  } else {
    const int ix = (wall == Wall::sol) ? mesh->xend : mesh->xstart;
    for (int iy = 0; iy < mesh->LocalNy; iy++) {
      for (int iz = 0; iz < mesh->LocalNz; iz++) {
        cells.push_back(indexAt(f, ix, iy, iz));
      }
    }
  }
  return cells;
}

/// With only thermal reflection (fast reflection fraction 0), incident
/// neutrals carry 2 T per particle to the wall and thermally reflected
/// neutrals carry T_FC back. The energy source therefore vanishes for
/// T_FC = 2 T, is a sink below and a source above. This checks that the
/// value of thermal_refl_temperature is used at the given wall.
void checkThermalReflTemperature(Wall wall) {
  constexpr BoutReal Tnorm = 2.0; // eV
  constexpr BoutReal Nn = 1.0;
  constexpr BoutReal Tn = 1.5; // Normalised, i.e. 3 eV, so T_FC = 2 T is 6 eV

  for (const BoutReal T_FC : {5.0, 6.0, 7.0}) {
    Options options;
    options["units"]["eV"] = Tnorm;
    auto& d = options["d"];
    switch (wall) {
    case Wall::target:
      d["target_fast_refl_fraction"] = 0.0;
      break;
    case Wall::sol:
      d["neutral_boundary_lower_y"] = false;
      d["neutral_boundary_upper_y"] = false;
      d["neutral_boundary_sol"] = true;
      d["sol_fast_refl_fraction"] = 0.0;
      break;
    case Wall::pfr:
      d["neutral_boundary_lower_y"] = false;
      d["neutral_boundary_upper_y"] = false;
      d["neutral_boundary_pfr"] = true;
      d["pfr_fast_refl_fraction"] = 0.0;
      break;
    }
    d["thermal_refl_temperature"] = T_FC;

    const Field3D source = neutralBoundaryEnergySource(options, Nn, Tn);

    const auto cells = wallCells(source, wall);
    ASSERT_FALSE(cells.empty());
    for (const auto& i : cells) {
      if (T_FC < 6.0) {
        EXPECT_LT(source[i], 0.0) << "T_FC = " << T_FC;
      } else if (T_FC > 6.0) {
        EXPECT_GT(source[i], 0.0) << "T_FC = " << T_FC;
      } else {
        EXPECT_NEAR(source[i], 0.0, 1e-12) << "T_FC = " << T_FC;
      }
    }
  }
}
} // namespace

// Without the option, thermally reflected neutrals have the Franck-Condon
// temperature of 3 eV that was previously hardcoded
TEST_F(NeutralBoundaryTest, DefaultThermalReflTemperature) {
  constexpr BoutReal Tnorm = 5.0; // eV
  constexpr BoutReal Nn = 1.2;
  constexpr BoutReal Tn = 0.4; // Normalised
  constexpr BoutReal AA = 2.0;

  Options options_default;
  options_default["units"]["eV"] = Tnorm;
  const Field3D source_default = neutralBoundaryEnergySource(options_default, Nn, Tn);

  Options options_set;
  options_set["units"]["eV"] = Tnorm;
  options_set["d"]["thermal_refl_temperature"] = 3.0;
  const Field3D source_set = neutralBoundaryEnergySource(options_set, Nn, Tn);

  // Heat flux to the targets with the default reflection parameters
  // (energy reflection factor 0.75, fast reflection fraction 0.8) and
  // T_FC = 3 eV. The fake mesh has a unit metric, so the energy source
  // in the cell next to the target is minus this heat flux.
  const BoutReal v_th = 0.25 * std::sqrt(8 * Tn / (PI * AA));
  const BoutReal T_FC = 3.0 / Tnorm;
  const BoutReal q = 2 * Nn * Tn * v_th - (0.75 * 0.8) * 2 * Nn * Tn * v_th
                     - (1 - 0.8) * T_FC * Nn * v_th;

  const auto cells = wallCells(source_default, Wall::target);
  ASSERT_FALSE(cells.empty());
  for (const auto& i : cells) {
    EXPECT_NEAR(source_default[i], -q, 1e-12 * std::abs(q));
  }

  // Setting the default value explicitly gives the same result everywhere
  for (const auto& i : source_default.getRegion("RGN_ALL")) {
    EXPECT_EQ(source_default[i], source_set[i]);
  }
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperatureTarget) {
  checkThermalReflTemperature(Wall::target);
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperatureSOL) {
  checkThermalReflTemperature(Wall::sol);
}

TEST_F(NeutralBoundaryTest, ThermalReflTemperaturePFR) {
  // The PFR boundary is only applied where Y is not periodic
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  checkThermalReflTemperature(Wall::pfr);
}

// 5x5x7 mesh (xstart=1, xend=3, ystart=1, yend=3) isolates lower_y (2,1),
// upper_y (2,3), sol (3,2), and pfr (1,2) from corner overlap.
using NeutralBoundaryPumpTest = FakeMeshFixture_tmpl<5, 5, 7>;

TEST_F(NeutralBoundaryPumpTest, PumpScalesWallReflectionAndPreservesEnergyBalance) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  fmesh->ix_separatrix = 0; // Non-periodic X/Y so PFR and target walls are active
  fmesh->setGridDataSource(new FakeGridDataSource({{"is_pump", 1.0}}));

  constexpr BoutReal Tnorm = 2.0; // eV
  constexpr BoutReal Nn_val = 2.0;
  constexpr BoutReal Tn_val = 2.5; // Normalised (5 eV)
  constexpr BoutReal Pn_val = Nn_val * Tn_val;
  constexpr BoutReal AA = 2.0;
  constexpr BoutReal T_FC_eV = 4.0;
  constexpr BoutReal T_FC = T_FC_eV / Tnorm;
  constexpr BoutReal e_refl = 0.75;
  constexpr BoutReal f_refl = 0.80;

  const BoutReal v_th = 0.25 * std::sqrt(8.0 * Tn_val / (PI * AA));
  const BoutReal q_inc = 2.0 * Nn_val * Tn_val * v_th;
  const BoutReal q_ret =
      (e_refl * f_refl) * q_inc + (1.0 - f_refl) * T_FC * Nn_val * v_th;

  struct PumpResult {
    Field3D energy_source;
    Field3D target_refl;
    Field3D wall_refl;
    Field3D pump_sink;
  };

  auto run_combined = [&](BoutReal pump_mult) {
    Options options;
    options["units"]["eV"] = Tnorm;
    options["hermes"]["components"] = "d+, d, recycling";

    options["d"]["diagnose"] = true;
    options["d"]["neutral_boundary_lower_y"] = true;
    options["d"]["neutral_boundary_upper_y"] = true;
    options["d"]["neutral_boundary_sol"] = true;
    options["d"]["neutral_boundary_pfr"] = true;
    options["d"]["target_energy_refl_factor"] = e_refl;
    options["d"]["sol_energy_refl_factor"] = e_refl;
    options["d"]["pfr_energy_refl_factor"] = e_refl;
    options["d"]["target_fast_refl_fraction"] = f_refl;
    options["d"]["sol_fast_refl_fraction"] = f_refl;
    options["d"]["pfr_fast_refl_fraction"] = f_refl;
    options["d"]["thermal_refl_temperature"] = T_FC_eV;

    options["recycling"]["species"] = "d+";
    options["d+"]["diagnose"] = true;
    options["d+"]["recycle_as"] = "d";
    options["d+"]["target_recycle"] = true;
    options["d+"]["sol_recycle"] = true;
    options["d+"]["pfr_recycle"] = true;
    options["d+"]["neutral_pump"] = true;
    options["d+"]["pump_recycle_multiplier"] = pump_mult;

    NeutralBoundary nb("d", options, nullptr);
    Recycling rec("recycling", options, nullptr);
    nb.declareAllSpecies({"d+", "d"});
    rec.declareAllSpecies({"d+", "d"});

    Options state;
    state["species"]["d+"]["AA"] = AA;
    state["species"]["d+"]["density"] = Field3D(1.0, mesh);
    state["species"]["d+"]["velocity"] = Field3D(0.0, mesh);
    state["species"]["d+"]["temperature"] = Field3D(1.0, mesh);
    state["species"]["d+"]["pressure"] = Field3D(1.0, mesh);
    state["species"]["d+"]["particle_flow_xlow"] = Field3D(0.0, mesh);
    state["species"]["d+"]["energy_flow_xlow"] = Field3D(0.0, mesh);

    state["species"]["d"]["AA"] = AA;
    state["species"]["d"]["density"] = Field3D(Nn_val, mesh);
    state["species"]["d"]["temperature"] = Field3D(Tn_val, mesh);
    state["species"]["d"]["pressure"] = Field3D(Pn_val, mesh);

    // ComponentScheduler runs NeutralBoundary (writeBoundaryFinal) before Recycling
    nb.transform(state);
    rec.transform(state);

    Options outputs = {{"Tnorm", Tnorm}, {"Nnorm", 1.0}, {"Omega_ci", 1.0}};
    nb.outputVars(outputs);
    rec.outputVars(outputs);

    return PumpResult{get<Field3D>(state["species"]["d"]["energy_source"]),
                      get<Field3D>(outputs["Ed_target_refl"]),
                      get<Field3D>(outputs["Ed_wall_refl"]),
                      get<Field3D>(outputs["Ed_pump"])};
  };

  // Unit metric on FakeMeshFixture -> da / volume == 1.0 on all faces
  const PumpResult res_r1 = run_combined(1.0);
  const PumpResult res_r05 = run_combined(0.5);
  const PumpResult res_r0 = run_combined(0.0);

  const int x_mid = 2;
  const int y_mid = 2;

  // At R_pump = 1.0 (unpumped): total loss is pure wall reflection -(q_inc - q_ret)
  EXPECT_NEAR(res_r1.energy_source(x_mid, mesh->ystart, 0), -(q_inc - q_ret), 1e-13);
  EXPECT_NEAR(res_r1.energy_source(x_mid, mesh->yend, 0), -(q_inc - q_ret), 1e-13);
  EXPECT_NEAR(res_r1.energy_source(mesh->xend, y_mid, 0), -(q_inc - q_ret), 1e-13);
  EXPECT_NEAR(res_r1.energy_source(mesh->xstart, y_mid, 0), -(q_inc - q_ret), 1e-13);

  // At R_pump = 0.0 (100% absorbing pump): total loss equals -q_inc (never > q_inc)
  EXPECT_NEAR(res_r0.energy_source(x_mid, mesh->ystart, 0), -q_inc, 1e-13);
  EXPECT_NEAR(res_r0.energy_source(x_mid, mesh->yend, 0), -q_inc, 1e-13);
  EXPECT_NEAR(res_r0.energy_source(mesh->xend, y_mid, 0), -q_inc, 1e-13);
  EXPECT_NEAR(res_r0.energy_source(mesh->xstart, y_mid, 0), -q_inc, 1e-13);
  EXPECT_NEAR(res_r0.target_refl(x_mid, mesh->ystart, 0), 0.0, 1e-15);
  EXPECT_NEAR(res_r0.wall_refl(mesh->xend, y_mid, 0), 0.0, 1e-15);
  EXPECT_NEAR(res_r0.pump_sink(x_mid, mesh->ystart, 0), -q_inc, 1e-13);
  EXPECT_NEAR(res_r0.pump_sink(mesh->xend, y_mid, 0), -q_inc, 1e-13);

  // At R_pump = 0.5: total loss is -(q_inc - 0.5 * q_ret), partitioned cleanly
  // between Ed_{target,wall}_refl and Ed_pump
  EXPECT_NEAR(res_r05.energy_source(x_mid, mesh->ystart, 0), -(q_inc - 0.5 * q_ret),
              1e-13);
  EXPECT_NEAR(res_r05.energy_source(x_mid, mesh->yend, 0), -(q_inc - 0.5 * q_ret), 1e-13);
  EXPECT_NEAR(res_r05.energy_source(mesh->xend, y_mid, 0), -(q_inc - 0.5 * q_ret), 1e-13);
  EXPECT_NEAR(res_r05.energy_source(mesh->xstart, y_mid, 0), -(q_inc - 0.5 * q_ret),
              1e-13);
  EXPECT_NEAR(res_r05.target_refl(x_mid, mesh->ystart, 0), -0.5 * (q_inc - q_ret), 1e-13);
  EXPECT_NEAR(res_r05.wall_refl(mesh->xend, y_mid, 0), -0.5 * (q_inc - q_ret), 1e-13);
  EXPECT_NEAR(res_r05.pump_sink(x_mid, mesh->ystart, 0), -0.5 * q_inc, 1e-13);
  EXPECT_NEAR(res_r05.pump_sink(mesh->xend, y_mid, 0), -0.5 * q_inc, 1e-13);

  // Interior cell away from all boundaries receives zero source
  EXPECT_DOUBLE_EQ(res_r05.energy_source(x_mid, y_mid, 0), 0.0);
}

TEST_F(NeutralBoundaryPumpTest, RegionGatedPumpRespectsDisabledSolRecycle) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  fmesh->ix_separatrix = 0;
  fmesh->setGridDataSource(new FakeGridDataSource({{"is_pump", 1.0}}));

  constexpr BoutReal Nn_val = 2.0;
  constexpr BoutReal Tn_val = 5.0;
  constexpr BoutReal AA = 2.0;
  const BoutReal v_th = 0.25 * std::sqrt(8.0 * Tn_val / (PI * AA));
  const BoutReal q_inc = 2.0 * Nn_val * Tn_val * v_th;
  const BoutReal q_ret = (0.75 * 0.80) * q_inc + (1.0 - 0.80) * 3.0 * Nn_val * v_th;

  Options options;
  options["units"]["eV"] = 1.0;
  options["d"]["neutral_boundary_lower_y"] = true;
  options["d"]["neutral_boundary_upper_y"] = true;
  options["d"]["neutral_boundary_sol"] = true;
  options["d"]["neutral_boundary_pfr"] = true;

  // Custom section name with explicit type = recycling
  options["hermes"]["components"] = "d+, d, my_rec";
  options["my_rec"]["type"] = "recycling";
  options["my_rec"]["species"] = "d+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["sol_recycle"] = false; // SOL pump inactive!
  options["d+"]["pfr_recycle"] = true;  // PFR pump active!
  options["d+"]["neutral_pump"] = true;
  options["d+"]["pump_recycle_multiplier"] = 0.0;

  NeutralBoundary nb("d", options, nullptr);
  Recycling rec("my_rec", options, nullptr);
  nb.declareAllSpecies({"d+", "d"});
  rec.declareAllSpecies({"d+", "d"});

  Options state;
  state["species"]["d+"]["AA"] = AA;
  state["species"]["d+"]["density"] = Field3D(1.0, mesh);
  state["species"]["d+"]["velocity"] = Field3D(0.0, mesh);
  state["species"]["d+"]["temperature"] = Field3D(1.0, mesh);
  state["species"]["d+"]["pressure"] = Field3D(1.0, mesh);
  state["species"]["d+"]["particle_flow_xlow"] = Field3D(0.0, mesh);
  state["species"]["d+"]["energy_flow_xlow"] = Field3D(0.0, mesh);

  state["species"]["d"]["AA"] = AA;
  state["species"]["d"]["density"] = Field3D(Nn_val, mesh);
  state["species"]["d"]["temperature"] = Field3D(Tn_val, mesh);
  state["species"]["d"]["pressure"] = Field3D(Nn_val * Tn_val, mesh);

  nb.transform(state);
  rec.transform(state);

  const Field3D es = get<Field3D>(state["species"]["d"]["energy_source"]);

  // Target and PFR have active recycling + pump -> exact -q_inc at R_pump = 0.0
  EXPECT_NEAR(es(2, mesh->ystart, 0), -q_inc, 1e-13);
  EXPECT_NEAR(es(mesh->xstart, 2, 0), -q_inc, 1e-13);

  // SOL has sol_recycle = false -> Recycling adds no SOL pump sink, so NeutralBoundary
  // must retain full unpumped wall reflection -(q_inc - q_ret) rather than zeroing it!
  EXPECT_NEAR(es(mesh->xend, 2, 0), -(q_inc - q_ret), 1e-13);
}

TEST_F(NeutralBoundaryPumpTest, MultiSpeciesRecyclingAndInactiveSectionHandling) {
  auto* fmesh = static_cast<FakeMesh*>(mesh);
  fmesh->ix_separatrix = 0;
  fmesh->setGridDataSource(new FakeGridDataSource({{"is_pump", 1.0}}));

  constexpr BoutReal Nn_val = 1.5;
  constexpr BoutReal Tn_val = 4.0;

  Options options;
  options["units"]["eV"] = 1.0;
  // Multi-line parenthesized component list; "inactive_rec" is intentionally omitted
  options["hermes"]["components"] = "(d+, d,\n  he+, he,\n  recycling)";

  options["recycling"]["species"] = "d+, he+";
  options["d+"]["recycle_as"] = "d";
  options["d+"]["target_recycle"] = true;
  options["d+"]["neutral_pump"] = true;
  options["d+"]["pump_recycle_multiplier"] = 0.25;

  options["he+"]["recycle_as"] = "he";
  options["he+"]["target_recycle"] = true;
  options["he+"]["neutral_pump"] = true;
  options["he+"]["pump_recycle_multiplier"] = 0.80;

  // Inactive section not in hermes:components must be ignored
  options["inactive_rec"]["type"] = "recycling";
  options["inactive_rec"]["species"] = "x+";
  options["x+"]["recycle_as"] = "d";
  options["x+"]["target_recycle"] = true;
  options["x+"]["neutral_pump"] = true;
  options["x+"]["pump_recycle_multiplier"] = 0.0;

  NeutralBoundary nb_d("d", options, nullptr);
  NeutralBoundary nb_he("he", options, nullptr);
  Recycling rec("recycling", options, nullptr);
  nb_d.declareAllSpecies({"d+", "d", "he+", "he"});
  nb_he.declareAllSpecies({"d+", "d", "he+", "he"});
  rec.declareAllSpecies({"d+", "d", "he+", "he"});

  Options state;
  for (const auto& [ion, aa] :
       std::vector<std::pair<std::string, BoutReal>>{{"d+", 2.0}, {"he+", 4.0}}) {
    state["species"][ion]["AA"] = aa;
    state["species"][ion]["density"] = Field3D(1.0, mesh);
    state["species"][ion]["velocity"] = Field3D(0.0, mesh);
    state["species"][ion]["temperature"] = Field3D(1.0, mesh);
    state["species"][ion]["pressure"] = Field3D(1.0, mesh);
  }
  for (const auto& [neut, aa] :
       std::vector<std::pair<std::string, BoutReal>>{{"d", 2.0}, {"he", 4.0}}) {
    state["species"][neut]["AA"] = aa;
    state["species"][neut]["density"] = Field3D(Nn_val, mesh);
    state["species"][neut]["temperature"] = Field3D(Tn_val, mesh);
    state["species"][neut]["pressure"] = Field3D(Nn_val * Tn_val, mesh);
  }

  nb_d.transform(state);
  nb_he.transform(state);
  rec.transform(state);

  const auto expected_target_loss = [&](BoutReal aa, BoutReal r_pump) {
    const BoutReal v_th = 0.25 * std::sqrt(8.0 * Tn_val / (PI * aa));
    const BoutReal q_inc = 2.0 * Nn_val * Tn_val * v_th;
    const BoutReal q_ret = (0.75 * 0.80) * q_inc + (1.0 - 0.80) * 3.0 * Nn_val * v_th;
    return -(q_inc - r_pump * q_ret);
  };

  const Field3D es_d = get<Field3D>(state["species"]["d"]["energy_source"]);
  const Field3D es_he = get<Field3D>(state["species"]["he"]["energy_source"]);
  EXPECT_NEAR(es_d(2, mesh->ystart, 0), expected_target_loss(2.0, 0.25), 1e-13);
  EXPECT_NEAR(es_he(2, mesh->ystart, 0), expected_target_loss(4.0, 0.80), 1e-13);
}

TEST_F(NeutralBoundaryPumpTest, NoUnusedOptionsWhenStandalone) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["d"]["neutral_boundary_lower_y"] = true;
  options["d"]["neutral_boundary_upper_y"] = true;

  NeutralBoundary nb("d", options, nullptr);
  EXPECT_TRUE(options.getUnused().getFlattenedKeys().empty());
}
