#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <bout/bout_types.hxx>
#include <bout/constants.hxx>
#include <bout/deriv_store.hxx>
#include <bout/region.hxx>
#include <bout/solver.hxx>
#include <bout/utils.hxx>
#include "gtest/gtest.h"

#include "../../include/braginskii_conduction.hxx"
#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
class BraginskiiConductionTest : public FakeMeshFixture {
public:
  BraginskiiConductionTest()
      : FakeMeshFixture(), options({
                               {"units",
                                {{"eV", 1.0},
                                 {"meters", 1.0},
                                 {"seconds", 1.0},
                                 {"inv_meters_cubed", 1e19}}},
                               {"test+",
                                {{"type", "evolve_energy"},
                                 {"thermal_conduction", true},
                                 {"diagnose", true}}},
                           }),
        output_base({{"Nnorm", 1e19}, {"Tnorm", 1.}, {"Omega_ci", 1.}, {"rho_s0", 1.}}),
        state_base(
            {{"fastest_wave", 0.},
             {"species",
              {{"test+",
                {{"velocity", 0.}, {"density", 1.}, {"pressure", 1.}, {"AA", 2.}}}}}}) {
    Options::root()["Ptest+"]["function"] = "1.0";
    temp1 = linearGradient(1., 0., 0., 1., 1., 0., 0.);
    temp2 = linearGradient(0., 0., 0., 1., 2., 0., 0.);
    temp_perp_variation = linearGradient(0., 1., 2., 0., 0., 0., 0.);
  }
  Options options, output_base, state_base;
  Field3D temp1, temp2, temp_perp_variation;

  static Field3D linearGradient(BoutReal a, BoutReal b1_x, BoutReal b2_x, BoutReal b1_y,
                                BoutReal b2_y, BoutReal b1_z, BoutReal b2_z) {
    Field3D result(a);
    BOUT_FOR_SERIAL(i, result.getRegion("RGN_ALL")) {
      const int x = i.x();
      const int y = i.y();
      const int z = i.z();
      result[i] +=
          b1_x * x + b2_x * SQ(x) + b1_y * y + b2_y * SQ(y) + b1_z * z + b2_z * SQ(z);
    }
    return result;
  }

  BraginskiiConduction makeComponent(BoutReal kappa, std::string mode = "braginskii",
                                     BoutReal kappa_timescale_limit = -1.,
                                     bool timescale_limit_closed_only = true) {
    Options opts = options.copy();
    opts["test+"]["kappa_coefficient"] = kappa;
    opts["test+"]["conduction_collisions_mode"] = std::move(mode);
    opts["test+"]["kappa_timescale_limit"] = kappa_timescale_limit;
    opts["test+"]["timescale_limit_closed_only"] = timescale_limit_closed_only;
    return BraginskiiConduction("test+", opts, nullptr);
  }

  // Helper to make state for the conduction timescale limiter
  Options makeStateTimescaleLimiter(BoutReal density = 1.) {
    Options state = state_base.copy();
    state["species"]["test+"]["charge"] = 1;
    state["species"]["test+"]["density"].force(density);
    state["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 1.;
    state["species"]["test+"]["collision_frequency"] = 1.;
    state["species"]["test+"]["temperature"] = temp1;
    return state;
  }

  Field3D getDeriv(const Options& state) {
    return state["species"]["test+"]["energy_source"];
  }
};

TEST_F(BraginskiiConductionTest, ConductionGradientScaling) {
  BraginskiiConduction component = this->makeComponent(1.);
  Options state0;
  Options state1 = this->state_base.copy();
  Options state2;
  state1["species"]["test+"]["charge"] = 1;
  state1["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 1.;
  state1["species"]["test+"]["collision_frequency"] = 1.;

  state0 = state1.copy();
  state2 = state1.copy();

  state0["species"]["test+"]["temperature"] = this->temp_perp_variation;
  state1["species"]["test+"]["temperature"] = this->temp1;
  state2["species"]["test+"]["temperature"] = this->temp2;

  component.declareAllSpecies({"test+"});
  component.transform(state0);
  component.transform(state1);
  component.transform(state2);

  Field3D conduction0 = this->getDeriv(state0);
  Field3D conduction1 = this->getDeriv(state1);
  Field3D conduction2 = this->getDeriv(state2);
  BOUT_FOR_SERIAL(i, conduction1.getRegion("RGN_NOBNDRY")) {
    // Conduction is proportional to the parallel second derivative of temperature
    EXPECT_NE(conduction1[i], 0.);
    EXPECT_DOUBLE_EQ(conduction0[i], 0.);
    EXPECT_DOUBLE_EQ(conduction2[i], 2 * conduction1[i]);
  }
}

TEST_F(BraginskiiConductionTest, ConductionKappaScaling) {
  BraginskiiConduction component1 = this->makeComponent(1.);
  BraginskiiConduction component2 = this->makeComponent(2.);
  Options state1 = this->state_base.copy();
  state1["species"]["test+"]["charge"] = 1;
  state1["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 1.;
  state1["species"]["test+"]["collision_frequency"] = 1.;
  state1["species"]["test+"]["temperature"] = this->temp1;
  Options state2 = state1.copy();

  component1.declareAllSpecies({"test+"});
  component1.transform(state1);
  component2.declareAllSpecies({"test+"});
  component2.transform(state2);

  Field3D conduction1 = this->getDeriv(state1);
  Field3D conduction2 = this->getDeriv(state2);
  BOUT_FOR_SERIAL(i, conduction1.getRegion("RGN_NOBNDRY")) {
    // Conduction is proportional to the parallel diffusivity
    EXPECT_NE(conduction1[i], 0.);
    EXPECT_DOUBLE_EQ(conduction2[i], 2 * conduction1[i]);
  }
}

TEST_F(BraginskiiConductionTest, ConductionCollisionScaling) {
  BraginskiiConduction component = this->makeComponent(1.);
  Options state0;
  Options state1 = this->state_base.copy();
  Options state2;
  state1["species"]["test+"]["charge"] = 1;
  state1["species"]["test+"]["temperature"] = this->temp1;

  state0 = state1.copy();
  state2 = state1.copy();

  state0["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 0.5;
  state0["species"]["test+"]["collision_frequency"] = 0.5;
  state1["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 1.;
  state1["species"]["test+"]["collision_frequency"] = 1.;
  state2["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 2.;
  state2["species"]["test+"]["collision_frequency"] = 2.;

  component.declareAllSpecies({"test+"});
  component.transform(state0);
  component.transform(state1);
  component.transform(state2);

  Field3D conduction0 = this->getDeriv(state0);
  Field3D conduction1 = this->getDeriv(state1);
  Field3D conduction2 = this->getDeriv(state2);
  BOUT_FOR_SERIAL(i, conduction1.getRegion("RGN_NOBNDRY")) {
    // Conduction is inversely proportional to the collision frequency
    EXPECT_NE(conduction1[i], 0.);
    EXPECT_DOUBLE_EQ(conduction0[i], 2 * conduction1[i]);
    EXPECT_DOUBLE_EQ(2 * conduction2[i], conduction1[i]);
  }
}

TEST_F(BraginskiiConductionTest, ConductionCollisionsMode) {
  BraginskiiConduction component_braginskii = this->makeComponent(1., "braginskii");
  BraginskiiConduction component_multispecies = this->makeComponent(1., "multispecies");
  Options state_brag = this->state_base.copy();
  state_brag["species"]["test+"]["charge"] = 1;
  state_brag["species"]["test+"]["temperature"] = this->temp1;
  state_brag["species"]["test+"]["collision_frequencies"]["test+_test+_coll"] = 0.5;
  state_brag["species"]["test+"]["collision_frequencies"]["test+_e_coll"] = 0.5;
  state_brag["species"]["test+"]["collision_frequency"] = 1.0;
  Options state_multi = state_brag.copy();

  component_braginskii.declareAllSpecies({"test+"});
  component_braginskii.transform(state_brag);
  component_multispecies.declareAllSpecies({"test+", "e"});
  component_multispecies.transform(state_multi);

  Field3D conduction_brag = this->getDeriv(state_brag);
  Field3D conduction_multi = this->getDeriv(state_multi);
  BOUT_FOR_SERIAL(i, conduction_brag.getRegion("RGN_NOBNDRY")) {
    EXPECT_NE(conduction_brag[i], 0.);
    EXPECT_DOUBLE_EQ(conduction_brag[i], 2 * conduction_multi[i]);
  }
}

// Test timescale limiter. Fake mesh is closed field lines only.
TEST_F(BraginskiiConductionTest, KappaTimescaleLimitFormula) {
  // The density enters only the limiter, so varying it tests the limiter alone
  for (const auto& [tau_limit, density] :
       std::vector<std::pair<BoutReal, BoutReal>>{{1., 1.}, {2., 1.}, {1., 2.}}) {
    BraginskiiConduction component = this->makeComponent(1., "braginskii", tau_limit);
    Options state = this->makeStateTimescaleLimiter(density);

    component.declareAllSpecies({"test+"});
    component.transform(state);
    Options outputs = this->output_base.copy();
    component.outputVars(outputs);

    ASSERT_TRUE(outputs.isSet("kappa_par_test+_timelim_max"));
    ASSERT_TRUE(outputs.isSet("kappa_par_test+_unlimited"));

    // kappa_par / kappa_par_unlimited = 1 / (1 + kappa_par_unlimited / kappa_par_max)
    //                                 = 1 / (1 + 0.5 / (n / tau_limit))
    //                                 = 1 / (1 + 0.5 * tau_limit / n)
    const BoutReal limit_factor = 1. / (1. + 0.5 * tau_limit / density);
    Field3D kappa_par_max = outputs["kappa_par_test+_timelim_max"];
    Field3D kappa_par_unlimited = outputs["kappa_par_test+_unlimited"];
    Field3D kappa_par = state["species"]["test+"]["kappa_par"];
    BOUT_FOR_SERIAL(i, kappa_par.getRegion("RGN_NOBNDRY")) {
      // kappa_par_max = n * dl^2 / tau_limit
      //               = n * (dy * sqrt(g_22))^2 / tau_limit
      //               = n * (1 * sqrt(1))^2 / tau_limit
      //               = n / tau_limit
      EXPECT_DOUBLE_EQ(kappa_par_max[i], density / tau_limit);
      // kappa_par_unlimited = kappa_coefficient * P * (1 / nu) / AA
      //                     = 1 * 1 * (1 / 1) / 2
      //                     = 0.5
      EXPECT_DOUBLE_EQ(kappa_par_unlimited[i], 0.5);
      // kappa_par = kappa_par_unlimited / (1 + kappa_par_unlimited / kappa_par_max)
      //           = 0.5 / (1 + 0.5 / (n / tau_limit))
      //           = 0.5 * limit_factor
      EXPECT_DOUBLE_EQ(kappa_par[i], 0.5 * limit_factor);
      // Harmonic combination: 1 / kappa_par = 1 / kappa_par_unlimited + 1 / kappa_par_max
      EXPECT_DOUBLE_EQ(kappa_par[i], kappa_par_unlimited[i] * kappa_par_max[i]
                                         / (kappa_par_unlimited[i] + kappa_par_max[i]));
    }
  }
}

// Test that timescale limiter is inactive on open field lines by default,
// and active there when timescale_limit_closed_only is false
TEST_F(BraginskiiConductionTest, KappaTimescaleLimitOpenFieldLines) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // Open field lines

  // No timescale limiter
  BraginskiiConduction component_off = this->makeComponent(1.);
  // Timescale limiter with tau_limit = 1, on closed field lines only
  BraginskiiConduction component_limit = this->makeComponent(1., "braginskii", 1.);
  // Timescale limiter with tau_limit = 1, on all field lines
  BraginskiiConduction component_all = this->makeComponent(1., "braginskii", 1., false);

  Options state_off = this->makeStateTimescaleLimiter();
  Options state_limit = this->makeStateTimescaleLimiter();
  Options state_all = this->makeStateTimescaleLimiter();

  component_off.declareAllSpecies({"test+"});
  component_off.transform(state_off);
  component_limit.declareAllSpecies({"test+"});
  component_limit.transform(state_limit);
  component_all.declareAllSpecies({"test+"});
  component_all.transform(state_all);
  Options outputs = this->output_base.copy();
  component_limit.outputVars(outputs);
  Options outputs_all = this->output_base.copy();
  component_all.outputVars(outputs_all);

  Field3D kappa_par_max = outputs["kappa_par_test+_timelim_max"];
  Field3D kappa_par_unlimited = outputs["kappa_par_test+_unlimited"];
  Field3D kappa_par = state_limit["species"]["test+"]["kappa_par"];
  Field3D conduction_off = this->getDeriv(state_off);
  Field3D conduction_limit = this->getDeriv(state_limit);
  Field3D kappa_par_max_all = outputs_all["kappa_par_test+_timelim_max"];
  Field3D kappa_par_unlimited_all = outputs_all["kappa_par_test+_unlimited"];
  Field3D kappa_par_all = state_all["species"]["test+"]["kappa_par"];
  BOUT_FOR_SERIAL(i, kappa_par.getRegion("RGN_NOBNDRY")) {
    EXPECT_TRUE(std::isnan(kappa_par_max[i]));
    EXPECT_DOUBLE_EQ(kappa_par[i], kappa_par_unlimited[i]);
    EXPECT_NE(conduction_off[i], 0.);
    EXPECT_DOUBLE_EQ(conduction_limit[i], conduction_off[i]);
    // Harmonic combination: 1 / kappa_par = 1 / kappa_par_unlimited + 1 / kappa_par_max
    EXPECT_FALSE(std::isnan(kappa_par_max_all[i]));
    EXPECT_DOUBLE_EQ(kappa_par_all[i],
                     kappa_par_unlimited_all[i] * kappa_par_max_all[i]
                         / (kappa_par_unlimited_all[i] + kappa_par_max_all[i]));
  }
}

// TODO: Add tests for more types of collisions (e.g., electron-ion, charge-exchante, ion
// neutral...)

// Fixture with MXG = 2 and MYG = 2 for magnetic-flutter conduction tests
class BraginskiiFlutterTest : public ::testing::Test {
public:
  static constexpr int nx = 9;
  static constexpr int ny = 8;
  static constexpr int nz = 8;
  static constexpr int mxg = 2;

  BraginskiiFlutterTest()
      : mesh_m(nx, ny, nz, mpi, mxg),
        options({
            {"units",
             {{"eV", 1.0},
              {"meters", 1.0},
              {"seconds", 1.0},
              {"inv_meters_cubed", 1e19}}},
            {"test+",
             {{"type", "evolve_energy"},
              {"thermal_conduction", true},
              {"kappa_coefficient", 1.0},
              {"conduction_collisions_mode", "braginskii"}}},
        }) {
    bout::globals::mpi = &mpi;
    bout::globals::mesh = &mesh_m;
    mesh_m.ystart = 2;
    mesh_m.yend = ny - 3;
    mesh_m.ix_separatrix = 0; // Open target-bounded field lines by default
    mesh_m.createDefaultRegions();
    setUniformCoordinates();
    mesh_m.setGridDataSource(new FakeGridDataSource());
    mesh_m.createBoundaries();
    mesh_m.createBoundaryRegions();
    resetDefaultDerivs();
  }

  ~BraginskiiFlutterTest() override {
    resetDefaultDerivs();
    bout::globals::mesh = nullptr;
    bout::globals::mpi = nullptr;
    Options::cleanup();
  }

  void setUniformCoordinates() {
    using FieldMetric = Coordinates::FieldMetric;
    mesh_m.setCoordinates(nullptr);
    coords = std::make_shared<Coordinates>(
        &mesh_m, FieldMetric{1.0}, FieldMetric{1.0}, FieldMetric{1.0}, FieldMetric{1.0},
        FieldMetric{1.0}, FieldMetric{1.0}, FieldMetric{1.0}, FieldMetric{1.0},
        FieldMetric{0.0}, FieldMetric{0.0}, FieldMetric{0.0}, FieldMetric{1.0},
        FieldMetric{1.0}, FieldMetric{1.0}, FieldMetric{0.0}, FieldMetric{0.0},
        FieldMetric{0.0}, FieldMetric{0.0}, FieldMetric{0.0});
    coords->setNon_uniform(false);
    coords->setD1_dx(0.0);
    coords->setD1_dy(0.0);
    coords->setD1_dz(0.0);
    coords->setParallelTransform(
        bout::utils::make_unique<ParallelTransformIdentity>(mesh_m));
    mesh_m.setCoordinates(coords);
  }

  static void resetDefaultDerivs() {
    // DerivativeStore::initialise() seeds from the current map, so an empty
    // Options would leave ddy:first on C4 after the C4 conservation test below.
    Options default_opts;
    default_opts["ddy"]["first"] = "C2";
    DerivativeStore<Field3D>::getInstance().initialise(&default_opts);
    DerivativeStore<Field2D>::getInstance().initialise(&default_opts);
  }

  Options makeBaseState(const Field3D& P, const Field3D& T, const Field3D& nu) const {
    Options state;
    state["fastest_wave"] = 0.0;
    auto& sp = state["species"]["test+"];
    sp["AA"] = 2.0;
    sp["charge"] = 1.0;
    sp["velocity"] = 0.0;
    sp["density"] = 1.0;
    sp["pressure"] = P;
    sp["temperature"] = T;
    sp["collision_frequencies"]["test+_test+_coll"] = nu;
    sp["collision_frequency"] = nu;
    return state;
  }

  MpiWrapper mpi;
  FakeMesh mesh_m;
  std::shared_ptr<Coordinates> coords{nullptr};
  Options options;
  WithQuietOutput quiet_info{output_info};
  WithQuietOutput quiet_warn{output_warn};
};

TEST_F(BraginskiiFlutterTest, ConductionMagneticFlutterOptionDisablesFlutterTerms) {
  Field3D P{1.0};
  Field3D nu{1.0};
  Field3D T{0.0};
  Field3D apar{0.0};
  BOUT_FOR_SERIAL(i, T.getRegion("RGN_ALL")) {
    T[i] = 2.0 + 0.4 * i.x() + 0.2 * i.y() + 0.1 * SQ(i.y())
           + 0.3 * std::sin(TWOPI * i.z() / nz);
    if (i.x() >= mesh_m.xstart + 1 && i.x() <= mesh_m.xend - 1) {
      apar[i] = 1.0 * std::cos(TWOPI * i.z() / nz);
    }
  }

  Options state_no_apar = makeBaseState(P, T, nu);
  Options state_on = makeBaseState(P, T, nu);
  state_on["fields"]["Apar_flutter"] = apar;
  Options state_off = state_on.copy();

  BraginskiiConduction comp_on("test+", options, nullptr);
  comp_on.declareAllSpecies({"test+"});
  comp_on.transform(state_no_apar);
  comp_on.transform(state_on);

  Options opts_off = options.copy();
  opts_off["test+"]["conduction_magnetic_flutter"] = false;
  BraginskiiConduction comp_off("test+", opts_off, nullptr);
  comp_off.declareAllSpecies({"test+"});
  comp_off.transform(state_off);

  const Field3D src_no_apar = state_no_apar["species"]["test+"]["energy_source"];
  const Field3D src_on = state_on["species"]["test+"]["energy_source"];
  const Field3D src_off = state_off["species"]["test+"]["energy_source"];

  BoutReal max_flutter_diff = 0.0;
  BoutReal max_off_diff = 0.0;
  BOUT_FOR_SERIAL(i, src_on.getRegion("RGN_NOBNDRY")) {
    max_flutter_diff = std::max(max_flutter_diff, std::abs(src_on[i] - src_no_apar[i]));
    max_off_diff = std::max(max_off_diff, std::abs(src_off[i] - src_no_apar[i]));
  }
  EXPECT_GT(max_flutter_diff, 1e-2);
  EXPECT_DOUBLE_EQ(max_off_diff, 0.0);
}

TEST_F(BraginskiiFlutterTest, OpenFieldLineTargetRowFlutterHasZeroTargetFaceLoss) {
  // Purely radial T(x) makes equilibrium parallel conduction identically zero.
  // Localising Apar_flutter to the upper target row (y == yend) and interior X cells
  // isolates the parallel face exchange between yend - 1 and yend: with zero target-face
  // flux, row yend and row yend - 1 must exchange equal and opposite power.
  Field3D P{0.0};
  Field3D nu{1.0};
  Field3D T{0.0};
  Field3D apar{0.0};
  BOUT_FOR_SERIAL(i, T.getRegion("RGN_ALL")) {
    T[i] = 2.0 + 0.5 * i.x();
    P[i] = 2.0 + 1.2 * std::sin(TWOPI * i.z() / nz);
    if (i.y() == mesh_m.yend && i.x() >= mesh_m.xstart + 1 && i.x() <= mesh_m.xend - 1) {
      apar[i] = 0.4 * std::cos(TWOPI * i.z() / nz);
    }
  }

  Options state = makeBaseState(P, T, nu);
  state["fields"]["Apar_flutter"] = apar;

  BraginskiiConduction comp("test+", options, nullptr);
  comp.declareAllSpecies({"test+"});
  comp.transform(state);

  const Field3D src = state["species"]["test+"]["energy_source"];
  const auto& vol = coords->cell_volume();

  std::vector<BoutReal> row_power(static_cast<std::size_t>(ny), 0.0);
  BOUT_FOR_SERIAL(i, src.getRegion("RGN_NOBNDRY")) {
    row_power[static_cast<std::size_t>(i.y())] += vol[i] * src[i];
  }

  // bracket(T, Apar) = -dT/dx * dApar/dz > 0 where sin(2*pi*z/nz) > 0, giving
  // row_power[yend - 1] = +0.24 * sqrt(2) and row_power[yend] = -0.24 * sqrt(2)
  // (whereas unpatched Div_par leaks +0.48 * sqrt(2) through the target face and gives
  // row_power[yend] = +0.24 * sqrt(2)).
  const BoutReal p_ystart = row_power[static_cast<std::size_t>(mesh_m.ystart)];
  const BoutReal p_ystart_p1 = row_power[static_cast<std::size_t>(mesh_m.ystart + 1)];
  const BoutReal p_yend_m1 = row_power[static_cast<std::size_t>(mesh_m.yend - 1)];
  const BoutReal p_yend = row_power[static_cast<std::size_t>(mesh_m.yend)];
  EXPECT_NEAR(p_ystart, 0.0, 1e-13);
  EXPECT_NEAR(p_ystart_p1, 0.0, 1e-13);
  EXPECT_GT(p_yend_m1, 0.3);
  EXPECT_NEAR(p_yend, -p_yend_m1, 1e-13);
}

TEST_F(BraginskiiFlutterTest,
       OpenFieldLineConservesVolumeIntegralOnNonUniformMetricAndC4) {
  using FieldMetric = Coordinates::FieldMetric;
  FieldMetric dy_var{1.0};
  FieldMetric J_var{1.0};
  FieldMetric B_var{1.0};
  FieldMetric g_22_var{1.0};
  BOUT_FOR_SERIAL(i, dy_var.getRegion("RGN_ALL")) {
    dy_var[i] = 0.8 + 0.1 * i.y();
    J_var[i] = 1.0 + 0.15 * i.x() + 0.25 * i.y();
    B_var[i] = 1.0 + 0.1 * i.x() - 0.08 * i.y();
    g_22_var[i] = 1.0 + 0.2 * i.y();
  }
  FieldMetric g22_var{FieldMetric{1.0} / g_22_var};

  mesh_m.setCoordinates(nullptr);
  coords = std::make_shared<Coordinates>(
      &mesh_m, FieldMetric{1.0}, dy_var, FieldMetric{1.0}, J_var, B_var, FieldMetric{1.0},
      g22_var, FieldMetric{1.0}, FieldMetric{0.0}, FieldMetric{0.0}, FieldMetric{0.0},
      FieldMetric{1.0}, g_22_var, FieldMetric{1.0}, FieldMetric{0.0}, FieldMetric{0.0},
      FieldMetric{0.0}, FieldMetric{0.0}, FieldMetric{0.0});
  coords->setNon_uniform(true);
  coords->setD1_dx(0.15);
  coords->setD1_dy(0.2);
  coords->setD1_dz(0.0);
  coords->setParallelTransform(
      bout::utils::make_unique<ParallelTransformIdentity>(mesh_m));
  mesh_m.setCoordinates(coords);

  Field3D P{0.0};
  Field3D nu{1.0};
  Field3D T_3d{0.0};
  Field3D T_radial{0.0};
  Field3D apar{0.0};
  BOUT_FOR_SERIAL(i, P.getRegion("RGN_ALL")) {
    P[i] = (1.5 + 0.5 * i.y()) * (1.0 + 0.35 * std::sin(TWOPI * i.z() / nz));
    T_3d[i] = 3.0 + 0.4 * i.x() + 0.25 * i.y() + 0.3 * std::sin(TWOPI * i.z() / nz);
    T_radial[i] = 3.0 + 0.4 * i.x();
    if (i.x() >= mesh_m.xstart + 1 && i.x() <= mesh_m.xend - 1) {
      apar[i] = (0.3 + 0.05 * i.y()) * std::cos(TWOPI * i.z() / nz);
    }
  }

  Field3D src_radial_c2;
  Field3D src_radial_c4;
  const auto& vol = coords->cell_volume();

  for (const std::string ddy_method : {"C2", "C4"}) {
    Options ddy_opts;
    ddy_opts["ddy"]["first"] = ddy_method;
    DerivativeStore<Field3D>::getInstance().initialise(&ddy_opts);
    DerivativeStore<Field2D>::getInstance().initialise(&ddy_opts);

    Options state_3d = makeBaseState(P, T_3d, nu);
    state_3d["fields"]["Apar_flutter"] = apar;
    BraginskiiConduction comp("test+", options, nullptr);
    comp.declareAllSpecies({"test+"});
    comp.transform(state_3d);

    const Field3D src_3d = state_3d["species"]["test+"]["energy_source"];
    BoutReal total_power = 0.0;
    BoutReal max_abs = 0.0;
    int n_cells = 0;
    BOUT_FOR_SERIAL(i, src_3d.getRegion("RGN_NOBNDRY")) {
      const BoutReal cell_power = vol[i] * src_3d[i];
      total_power += cell_power;
      max_abs = std::max(max_abs, std::abs(cell_power));
      ++n_cells;
    }
    EXPECT_GT(max_abs, 1e-2);
    EXPECT_NEAR(total_power, 0.0, 1e-13 * max_abs * n_cells);

    Options state_radial = makeBaseState(P, T_radial, nu);
    state_radial["fields"]["Apar_flutter"] = apar;
    comp.transform(state_radial);
    if (ddy_method == "C2") {
      src_radial_c2 = state_radial["species"]["test+"]["energy_source"].as<Field3D>();
    } else {
      src_radial_c4 = state_radial["species"]["test+"]["energy_source"].as<Field3D>();
    }
  }

  BOUT_FOR_SERIAL(i, src_radial_c2.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(src_radial_c4[i], src_radial_c2[i]);
  }
}

TEST_F(BraginskiiFlutterTest, SecondTargetYGuardRowOfKappaParIsFilledWhenMYGIsTwo) {
  // Reaction-set collision frequencies are only populated inside RGN_NOBNDRY (zero in Y
  // guard cells), so both MYG = 2 target guard rows must be copied from the boundary row.
  Field3D P{0.0};
  Field3D nu{0.0};
  Field3D T{1.0};
  BOUT_FOR_SERIAL(i, P.getRegion("RGN_ALL")) { P[i] = 1.0 + 0.2 * i.y(); }
  BOUT_FOR_SERIAL(i, nu.getRegion("RGN_NOBNDRY")) { nu[i] = 1.0; }

  Options state = makeBaseState(P, T, nu);
  BraginskiiConduction comp("test+", options, nullptr);
  comp.declareAllSpecies({"test+"});
  comp.transform(state);

  const Field3D kappa_par = state["species"]["test+"]["kappa_par"];
  for (int x = mesh_m.xstart; x <= mesh_m.xend; ++x) {
    for (int z = 0; z < nz; ++z) {
      EXPECT_DOUBLE_EQ(kappa_par(x, mesh_m.ystart - 1, z),
                       kappa_par(x, mesh_m.ystart, z));
      EXPECT_DOUBLE_EQ(kappa_par(x, mesh_m.ystart - 2, z),
                       kappa_par(x, mesh_m.ystart, z));
      EXPECT_DOUBLE_EQ(kappa_par(x, mesh_m.yend + 1, z), kappa_par(x, mesh_m.yend, z));
      EXPECT_DOUBLE_EQ(kappa_par(x, mesh_m.yend + 2, z), kappa_par(x, mesh_m.yend, z));
    }
  }
}
