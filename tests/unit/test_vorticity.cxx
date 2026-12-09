#include "gtest/gtest.h"

#include "test_extras.hxx" // FakeMesh
#include "fake_solver.hxx"
#include "fake_mesh_fixture.hxx"

#include "../../include/component_scheduler.hxx"
#include "../../include/vorticity.hxx"

#include <bout/constants.hxx>
#include <bout/difops.hxx>
#include <bout/petsclib.hxx>

#include <cmath>

/// Global mesh
namespace bout{
namespace globals{
extern Mesh *mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using VorticityTest = FakeMeshFixture;

TEST_F(VorticityTest, CreateComponent) {
  FakeSolver solver;

  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";
  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}}};

  Vorticity component("test", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("Vort"));
}

TEST_F(VorticityTest, Transform) {
  FakeSolver solver;

  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";
  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}}};

  Vorticity component("test", options, &solver);

  Options state;
  component.transform(state);

  ASSERT_TRUE(state["fields"].isSet("vorticity"));
  ASSERT_TRUE(state["fields"].isSet("phi"));
}

TEST_F(VorticityTest, TransformNoDiamagnetic) {
  FakeSolver solver;
  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";

  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}},
                   {"test",
                    {{"diamagnetic", false}}}};

  Vorticity component("test", options, &solver);
  component.declareAllSpecies({{"d+"},
                               {}});

  Options state{{"species",
                 {{"d+",
                   {{"AA", 2.0},
                    {"charge", 1.0},
                    {"pressure", 1.0}}}}}};

  component.transform(state);

  // No diamagnetic terms so values are not set
  ASSERT_FALSE(state["species"]["d+"].isSet("energy_source"));
  ASSERT_FALSE(state["fields"].isSet("DivJdia"));
}

TEST_F(VorticityTest, TransformWithCurlb_B) {
  FakeSolver solver;
  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";

  // Add curvature data
  static_cast<FakeMesh*>(bout::globals::mesh)->setGridDataSource(
                                                                 new FakeGridDataSource {{{"bxcvx", 1.0},
                                                                                          {"bxcvy", 0.0},
                                                                                          {"bxcvz", 0.0}}});

  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}},
                   {"test",
                    {{"diamagnetic", true}}}};

  Vorticity component("test", options, &solver);
  component.declareAllSpecies({{"d+"},
                               {}});

  Options state{{"species",
                 {{"d+",
                   {{"AA", 2.0},
                    {"charge", 1.0},
                    {"pressure", 1.0}}}}}};

  component.transform(state);

  // Diamagnetic terms set both the divergence of the current,
  // and energy exchange with charged species
  ASSERT_TRUE(state["species"]["d+"].isSet("energy_source"));
  ASSERT_TRUE(state["fields"].isSet("DivJdia"));
}

TEST_F(VorticityTest, KinematicViscosity) {
  FakeSolver solver;

  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";
  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}},
                   {"test",
                    {{"viscosity", 1.0},
                     {"diamagnetic", false}}}};

  Vorticity component("test", options, &solver);
  component.declareAllSpecies({{"e"},
                               {"d"},
                               {"d+"},
                               {}});

  Options state {{"species",
                  {{"d+",
                    {{"AA", 2.0},
                     {"charge", 1.0},
                     {"density", 1.0}}},
                   {"d",
                    {{"AA", 2.0},
                     {"density", 1.0}}}}}};
  component.transform(state);

  ASSERT_TRUE(state["species"]["d+"].isSet("energy_source"));
  ASSERT_FALSE(state["species"]["d"].isSet("energy_source"));
}

TEST_F(VorticityTest, calculatePihat) {
  FakeSolver solver;
  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";

  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}},
                   {"test",
                    {{"average_atomic_mass", 2.5}}}};

  Vorticity component("test", options, &solver);

  Options state {{"species",
                  {{"d+",
                    {{"pressure", 1.2},
                     {"AA", 2.0},
                     {"charge", 1.4}}}}}};
  Permissions permissions {{readOnly("species"),
                              readWrite("species:d+:energy_source")}};
  GuardedOptions guarded_state {&state, &permissions};

  Field3D Pi_hat = component.calculatePihat(guarded_state["species"]);

  ASSERT_TRUE(IsFieldEqual(Pi_hat,
                           1.2 * 2.0 / 2.5 / 1.4, "RGN_NOBNDRY"));
}

TEST_F(VorticityTest, calculateDivJdia) {
  FakeSolver solver;
  Options::root()["mesh"]["paralleltransform"]["type"] = "shifted";

  Options options {{"units",
                    {{"seconds", 1.0},
                     {"Tesla", 1.0},
                     {"meters", 1.0}}},
                   {"test",
                    {{"average_atomic_mass", 2.5}}}};

  Vorticity component("test", options, &solver);

  Options state {{"species",
                  {{"d+",
                    {{"pressure", 1.2},
                     {"AA", 2.0},
                     {"charge", 1.4}}}}}};
  Permissions permissions {{readOnly("species"),
                              readWrite("species:d+:energy_source")}};
  GuardedOptions guarded_state {&state, &permissions};

  Field3D DivJdia = component.calculateDivJdia(0.0, guarded_state["species"]);

  ASSERT_TRUE(IsFieldEqual(DivJdia,
                           0.0, "RGN_NOBNDRY"));
  ASSERT_TRUE(IsFieldEqual(get<Field3D>(state["species"]["d+"]["energy_source"]),
                           0.0, "RGN_NOBNDRY"));
}

class VorticityPreconTest : public FakeMeshFixture {
protected:
  void SetUp() override {
    if (!bout::build::has_petsc || bout::build::use_metric_3d) {
      GTEST_SKIP() << "CoupledXY requires PETSc and the preconditioner uses 2D metrics";
    }
    // Keep PETSc initialised between tests, including repeated runs in one process.
    static PetscLib petsc;
    static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // Open field lines
    auto& options = Options::root();
    options["mesh"]["paralleltransform"]["type"] = "identity";
    options["units"] = {{"seconds", 1.0}, {"meters", 1.0}, {"Tesla", 1.0}, {"eV", 1.0},
                        {"inv_meters_cubed", 1.0 / (SI::mu0 * SI::qe)}}; // beta = 1
    options["e"]["type"] = "evolve_momentum";
    options["vorticity"] = {{"precondition_n0", true},
                            {"precondition_n0_sheath", false},
                            {"phi_dissipation", true},
                            {"average_atomic_mass", 1.0}};
    options["vorticity"]["n0_solver"]["petsc"] = {{"ksp_type", "preonly"}, {"pc_type", "lu"}};
    state["time"] = 0.0;
    state["species"]["e"] = {{"AA", 1.0}, {"charge", -1.0}, {"density", 1.0}};

    // Three cells along an open field line and one radial cell with Dirichlet faces.
    // For phi = (-1, 0, 1), Grad_par(phi) = 1, Div_par(1) = -phi and L(phi) = -4 phi.
    for (auto i : phi.getRegion("RGN_NOBNDRY")) {
      phi[i] = i.y() - 2;
    }
  }

  void createComponents() {
    Options scheduler_options{{"components", "e, vorticity"}, {"autosort", false}};
    scheduler = ComponentScheduler::create(scheduler_options, Options::root(), &solver);
  }

  void splitPotential() {
    Options::root()["vorticity"]["split_n0"] = true;
    // Choose a metric with unit Y face coefficient in LaplaceXY.
    mesh->getCoordinates()->setMetricTensorJB({1., 2., 1., 0., 0., -1., mesh},
                                              {1., 1., 2., 0., 0., 1., mesh}, 1., 1.);
  }

  void checkCorrection(const Field3D& vort_rhs, BoutReal momentum_rhs,
                       BoutReal expected_momentum, BoutReal polarisation = -4.0) {
    createComponents();
    state["sound_speed"] = 0.0;
    auto& vort = solver.timeDeriv3D("Vort");
    auto& momentum = solver.timeDeriv3D("NVe");
    vort = vort_rhs;
    momentum = momentum_rhs;
    scheduler->precon(state, 1.0);
    for (auto i : phi.getRegion("RGN_NOBNDRY")) {
      EXPECT_NEAR(vort[i], polarisation * phi[i], 1e-12) << getIndexXYZ(i);
      EXPECT_NEAR(momentum[i], expected_momentum, 1e-12) << getIndexXYZ(i);
    }
  }

  FakeSolver solver;
  std::unique_ptr<ComponentScheduler> scheduler;
  Options state;
  Field3D phi{0.0};
};

TEST_F(VorticityPreconTest, ElectrostaticVorticityDrivesMomentum) {
  // The vorticity RHS is L(phi) + Div_par(Grad_par(phi)).
  checkCorrection(-5.0 * phi, 0.0, 1.0);
}

TEST_F(VorticityPreconTest, SplitPotentialIncludesYFluxAtNeumannTargets) {
  splitPotential();
  // For phi = (-1, 0, 1), Neumann targets add
  // -phi to the radial polarisation, while the parallel momentum sees Grad_par(phi) = 1.
  checkCorrection(-6.0 * phi, 0.0, 1.0, -5.0);
}

TEST_F(VorticityPreconTest, SplitPotentialUsesDirichletTargetsForPolarisation) {
  splitPotential();
  Options::root()["laplacexy"]["y_bndry"] = "dirichlet";
  // The target contribution becomes -3 phi, while the momentum gradient is still 1.
  checkCorrection(-8.0 * phi, 0.0, 1.0, -7.0);
}

TEST_F(VorticityPreconTest, SplitPotentialRequiresYDerivatives) {
  splitPotential();
  Options::root()["laplacexy"]["include_y_derivs"] = false;
  try {
    checkCorrection(-5.0 * phi, 0.0, 1.0);
    FAIL() << "Expected include_y_derivs=false to be rejected";
  } catch (const BoutException& error) {
    EXPECT_NE(std::string(error.what()).find("include_y_derivs=true"), std::string::npos);
  }
}

TEST_F(VorticityPreconTest, SplitElectromagneticPotentialKeepsRadialAmpereOperator) {
  splitPotential();
  Options::root()["laplacexy"]["pf_bndry_dirichlet"] = false;
  state["fields"]["Apar"] = 0.0;
  // The inner Neumann face gives L(phi) = -3 phi. With delta Apar = 1 and
  // q = 2 the radial Ampere equation still gives a momentum RHS of -6.
  checkCorrection(phi, -6.0, -5.0, -3.0);
}

using SplitPolarisationTest = FakeMeshFixture_tmpl<6, 7, 3>;

TEST_F(SplitPolarisationTest, FiniteVolumeActionInvertsWithLaplaceXY) {
  if (!bout::build::has_petsc || bout::build::use_metric_3d) {
    GTEST_SKIP();
  }
  static PetscLib petsc;
  mesh->getCoordinates()->setMetricTensorJB({1., 2., 1., 0., 0., -1., mesh},
                                            {1., 1., 2., 0., 0., 1., mesh}, 1., 1.);
  Options options{{"y_bndry", "dirichlet"}, {"rtol", 1e-13}, {"pctype", "lu"}};
  auto xy = LaplaceXY::create(mesh, &options);
  Field2D coefficient{1.0}, phi{0.0};
  // Even at the inner X face (Neumann), odd at the outer X and both Y faces (Dirichlet).
  const auto kx = 0.5 * PI / (mesh->xend - mesh->xstart + 1);
  const auto ky = PI / (mesh->yend - mesh->ystart + 1);
  for (auto i : coefficient.getRegion("RGN_ALL")) {
    coefficient[i] = 1.0 + 0.1 * i.x();
    phi[i] = std::cos(kx * (i.x() - mesh->xstart + 0.5))
             * std::sin(ky * (i.y() - mesh->ystart + 0.5));
  }
  xy->setCoefs(coefficient, 0.0);
  const auto recovered = xy->solve(Laplace_perpXY(coefficient, phi), Field2D{0.0});
  for (auto i : phi.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(recovered[i], phi[i], 1e-10);
  }
}

TEST_F(VorticityPreconTest, ElectromagneticMomentumDrivesVorticity) {
  state["fields"]["Apar"] = 0.0;
  // For delta Apar = 1, q = Grad_par(phi) + delta Apar = 2. Ampere's law gives
  // a momentum RHS of -4 - 2, and the corrected canonical momentum is -6 + 2 - 1.
  checkCorrection(Field3D{0.0}, -6.0, -5.0);
}

TEST_F(VorticityPreconTest, ViscousMomentumAndParallelPotentialDissipation) {
  // phi = (1,-1,1), q = (-1,0,1). With unit viscosity and zero target flux,
  // H q = Grad_par(phi) = (-2,0,2). The dissipative potential flux and
  // Div_par(q) together contribute (-2.5,5,-2.5) to the vorticity RHS.
  createComponents();
  state["sound_speed"] = 2.;
  auto& e = state["species"]["e"];
  e["eta_par"] = 1.;
  e["velocity"] = 0.;
  e["sheath_velocity_closure"] = 1.;
  auto& vort = solver.timeDeriv3D("Vort");
  auto& momentum = solver.timeDeriv3D("NVe");
  vort = 0.;
  momentum = 0.;
  for (auto i : phi.getRegion("RGN_NOBNDRY")) {
    const auto middle = i.y() == 2;
    phi[i] = middle ? -1. : 1.;
    vort[i] = -4. * phi[i] + (middle ? 5. : -2.5);
  }
  scheduler->precon(state, 1.);
  for (auto i : phi.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(vort[i], -4. * phi[i], 1e-10);
    EXPECT_NEAR(momentum[i], i.y() - 2., 1e-10);
  }
}
