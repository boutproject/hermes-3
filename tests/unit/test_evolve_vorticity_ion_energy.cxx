#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "reynolds_reference.hxx"
#include "test_extras.hxx"

#include "../../include/component.hxx"
#include "../../include/component_scheduler.hxx"
#include "../../include/evolve_pressure.hxx"
#include "../../include/evolve_vorticity_ion_energy.hxx"
#include "../../include/polarisation_drift.hxx"
#include "../../include/sound_speed.hxx"

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/field_factory.hxx>
#include <bout/globals.hxx>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <tuple>

using bout::globals::mesh;
using bout::ion_energy::PolarisationACBoundary;

// A test harness for the same two separately registered production components.
class IonEnergyTestSystem : public EvolveVorticityIonEnergy {
  static Options& prepare(const std::string& name, Options& options) {
    options[name]["type"] = std::string{"evolve_vorticity_ion_energy"};
    options["polarisation_drift"]["type"] = std::string{"polarisation_drift"};
    options["polarisation_drift"]["implementation"] = std::string{"conservative"};
    return options;
  }
  PolarisationDrift drift;

public:
  IonEnergyTestSystem(std::string name, Options& options, Solver* solver)
      : EvolveVorticityIonEnergy(name, prepare(name, options), solver),
        drift("polarisation_drift", options, solver) {}
  void declareAllSpecies(const SpeciesInformation& species) {
    EvolveVorticityIonEnergy::declareAllSpecies(species);
    drift.declareAllSpecies(species);
  }
  void transform(Options& state) {
    EvolveVorticityIonEnergy::transform(state);
    drift.transform(state);
  }
  void outputVars(Options& state) override {
    EvolveVorticityIonEnergy::outputVars(state);
    drift.outputVars(state);
  }
};

template <int NY, int MYG = 1, int NZ = 8>
class IonEnergyFixture : public FakeMeshFixture_tmpl<10, NY, NZ, false, 2, MYG> {
protected:
  // Laplacian solver state must not outlive the fixture's mesh.
  void SetUp() override {
    Laplacian::cleanup();
    mesh->addBoundary(
        bout::boundary::NewBoundaryRegionXIn("core", mesh->ystart, mesh->yend, mesh));
    mesh->addBoundary(
        bout::boundary::NewBoundaryRegionXOut("sol", mesh->ystart, mesh->yend, mesh));
  }
  void TearDown() override { Laplacian::cleanup(); }

  Options makeOptions() {
    Options::root()["mesh"]["paralleltransform"]["type"] = "identity";
    return {{"units",
             {{"eV", 1.0},
              {"inv_meters_cubed", 1.0},
              {"seconds", 1.0},
              {"Tesla", 1.0},
              {"meters", 1.0}}},
            {"polarisation_drift", {{"implementation", "conservative"}}},
            {"test",
             {{"average_atomic_mass", 1.5},
              {"phi_boundary_velocity", 0.4},
              {"diagnose", true},
              {"phi_rtol", 1e-10},
              {"phi_max_iterations", 100}}}};
  }

  Options makeState() {
    return {{"species",
             {{"e", {{"charge", -1.0}, {"AA", 1. / 1836}, {"pressure", Field3D{1.0}}}},
              {"d+", {{"charge", 1.0}, {"AA", 2.0}, {"density", Field3D{0.5}}}},
              {"he++", {{"charge", 2.0}, {"AA", 4.0}, {"density", Field3D{0.25}}}}}}};
  }

  void declareSpecies(IonEnergyTestSystem& component) {
    component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
  }

  Options diagnostics(IonEnergyTestSystem& component) {
    Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
    component.outputVars(output);
    return output;
  }

  BoutReal integral(const Field3D& field) {
    const auto* coord = mesh->getCoordinates();
    BoutReal result = 0.0;
    for (const auto& i : field.getRegion("RGN_NOBNDRY")) {
      result +=
          field[i] * coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
    }
    return result;
  }
};

using EvolveVorticityIonEnergyTest = IonEnergyFixture<5>;
using IonEnergyParallelTest = IonEnergyFixture<7, 2>;
using IonEnergyParallelDampingTest = IonEnergyFixture<12, 2>;

using IonEnergySingletonYTest = IonEnergyFixture<1, 0>;

using IonEnergyDCWallTest = IonEnergyFixture<5, 1, 1>;

TEST_F(EvolveVorticityIonEnergyTest,
       FloorRecoveryReportsNetInjectionAndRetainsRawEnergy) {
  FakeSolver solver;
  auto options = makeOptions();
  options["hermes"]["floor_recovery"] = true;
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  auto state = makeState();
  state["species"]["d+"]["velocity"] = Field3D{0.4};
  state["species"]["d+"]["density_source"] = Field3D{0.1};
  state["species"]["d+"]["floor_density_source"] = Field3D{0.1};
  state["species"]["e"]["floor_density_source"] = Field3D{0.2};
  state["species"]["e"]["floor_energy_source"] = Field3D{0.3};
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{10.0}}});
  component.transform(state);
  component.finally(state);
  auto output = diagnostics(component);
  EXPECT_TRUE(IsFieldEqual(output["Eion_src"].as<Field3D>(), 0.0, "RGN_NOBNDRY", 1e-12));
  EXPECT_NEAR(output["balance_ion_energy_particles_floor_recovery_source"].as<BoutReal>(),
              integral(Field3D{0.3}), 1e-12);
  EXPECT_NEAR(output["balance_ion_energy_energy_floor_recovery_source"].as<BoutReal>(),
              integral(Field3D{0.3}), 1e-12);

  state = makeState();
  state["species"]["d+"]["density_source"] = Field3D{0.1};
  state["species"]["d+"]["floor_density_source"] = Field3D{0.1};
  state["species"]["e"]["floor_density_source"] = Field3D{0.2};
  state["species"]["e"]["floor_energy_source"] = Field3D{0.3};
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{-1.0}}});
  component.transform(state);
  component.finally(state);
  output = diagnostics(component);
  const BoutReal minimum = 1.5 * 1e-7 * 0.1;
  const BoutReal source = (minimum + 1.0) / 10.0;
  EXPECT_TRUE(IsFieldEqual(solver.getTimeDerivs()["Eion"].as<Field3D>(), source,
                           "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(IsFieldEqual(solver.getState()["Eion"].as<Field3D>(), -1.0, "RGN_NOBNDRY"));
  EXPECT_GT(min(output["Tion"].as<Field3D>(), false), 0.0);
  EXPECT_LT(output["ion_thermal_margin_min"].as<BoutReal>(), 0.0);
  EXPECT_NEAR(output["balance_ion_energy_energy_floor_recovery_source"].as<BoutReal>(),
              integral(Field3D{source + 0.3}), 1e-12);
}

TEST_F(EvolveVorticityIonEnergyTest,
       FloorRecoveryProtectsThermalEnergyIncludingBothKineticContributions) {
  mesh->getCoordinates()->setNon_uniform(false);
  for (const auto* inverse : {"fv", "spectral"}) {
    for (const auto* relaxation : {"none", "adaptive"}) {
      SCOPED_TRACE(std::string{inverse} + "/" + relaxation);
      FakeSolver solver;
      auto options = makeOptions();
      options["hermes"]["floor_recovery"] = true;
      options["hermes"]["floor_recovery_time"] = 4.0;
      options["hermes"]["floor_recovery_temperature"] = 0.3;
      options["test"]["density_floor"] = 0.02;
      options["test"]["phi_solver"] = inverse;
      options["test"]["phi_relaxation"] = relaxation;
      options["polarisation_drift"]["chi_solver"] = inverse;
      IonEnergyTestSystem component("test", options, &solver);
      declareSpecies(component);
      const Field3D vort = makeField<Field3D>(
          [&](const Ind3D& i) { return 0.02 * sin(2 * PI * i.z() / nz); });
      for (const BoutReal raw_energy : {0.04, -0.1, 2.0}) {
        SCOPED_TRACE(raw_energy);
        auto state = makeState();
        state["species"]["d+"]["velocity"] = Field3D{0.4};
        state["species"]["he++"]["velocity"] = Field3D{-0.3};
        solver.setState({{"Vort", vort}, {"Eion", Field3D{raw_energy}}});
        component.transform(state);
        // Inspect the physics energy before finally() restores the raw state.
        const Field3D physics_energy = copy(solver.getState()["Eion"].as<Field3D>());
        component.finally(state);
        const auto output = diagnostics(component);
        const Field3D parallel = output["ion_KE_parallel"].as<Field3D>();
        const Field3D perpendicular = output["ion_KE_perp"].as<Field3D>();
        const Field3D recovery = output["Eion_source_floor_recovery"].as<Field3D>();
        const Field3D margin = output["ion_thermal_margin"].as<Field3D>();
        const Field3D pressure = state["species"]["d+"]["pressure"].as<Field3D>()
                                 + state["species"]["he++"]["pressure"].as<Field3D>();
        const BoutReal thermal_minimum = 1.5 * 0.02 * 0.3;
        EXPECT_GT(max(perpendicular, false), 1e-6);
        EXPECT_TRUE(IsFieldEqual(parallel, 0.125, "RGN_NOBNDRY", 1e-12));
        BOUT_FOR_SERIAL(i, parallel.getRegion("RGN_NOBNDRY")) {
          const BoutReal kinetic = parallel[i] + perpendicular[i];
          const BoutReal expected =
              std::max(kinetic + thermal_minimum - raw_energy, 0.0) / 4.0;
          EXPECT_NEAR(recovery[i], expected, 1e-12);
          EXPECT_NEAR(margin[i], raw_energy - kinetic, 1e-12);
          EXPECT_GE(physics_energy[i] - kinetic, thermal_minimum - 1e-12);
          EXPECT_GE(1.5 * pressure[i], thermal_minimum - 1e-12);
          if (raw_energy == 2.0) {
            EXPECT_EQ(recovery[i], 0.0);
            EXPECT_EQ(physics_energy[i], raw_energy);
          }
        }
        EXPECT_NEAR(
            output["balance_ion_energy_energy_floor_recovery_source"].as<BoutReal>(),
            integral(recovery), 1e-12);
        EXPECT_TRUE(IsFieldEqual(solver.getState()["Eion"].as<Field3D>(), raw_energy,
                                 "RGN_NOBNDRY"));
        EXPECT_EQ(output["ion_phi_rhs_fails"].as<int>(), 0);
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, AdaptiveWallRecoveryPreservesTheFixedPoint) {
  mesh->getCoordinates()->setNon_uniform(false);
  std::vector<Options> outputs;
  for (const auto* mode : {"default", "none", "adaptive"}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = "fv";
    options["test"]["phi_rtol"].force(1e-12);
    options["test"]["phi_max_iterations"].force(1000);
    if (std::string{mode} != "default") {
      options["test"]["phi_relaxation"] = mode;
    }
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    const auto expression = [&](const char* text) {
      return FieldFactory::get()->create3D(text, nullptr, mesh);
    };
    solver.setState(
        {{"Vort", expression("0.25")}, {"Eion", expression("20+0.01*cos(z)")}});
    auto state = makeState();
    component.transform(state);
    outputs.push_back(diagnostics(component));
  }
  for (const auto* name : {"phi", "ion_pressure_potential", "Tion"}) {
    const auto baseline = outputs[0][name].as<Field3D>();
    const auto unrelaxed = outputs[1][name].as<Field3D>();
    const auto relaxed = outputs[2][name].as<Field3D>();
    for (const auto& i : baseline.getRegion("RGN_NOBNDRY")) {
      EXPECT_DOUBLE_EQ(baseline[i], relaxed[i]);
      EXPECT_NEAR(relaxed[i], unrelaxed[i], 1e-10);
    }
  }
  EXPECT_EQ(outputs[0]["ion_phi_iterations"].as<int>(),
            outputs[2]["ion_phi_iterations"].as<int>());
  EXPECT_LT(outputs[2]["ion_phi_iterations"].as<int>(),
            outputs[1]["ion_phi_iterations"].as<int>());
}

TEST_F(EvolveVorticityIonEnergyTest,
       AdaptiveContractingRecoveryPreservesUnrelaxedFields) {
  mesh->getCoordinates()->setNon_uniform(false);
  std::vector<Options> outputs;
  for (const auto* mode : {"none", "adaptive"}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = "fv";
    options["test"]["phi_relaxation"] = mode;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    const Field3D energy = FieldFactory::get()->create3D("3+0.001*cos(z)", nullptr, mesh);
    solver.setState({{"Vort", Field3D{-0.01}}, {"Eion", energy}});
    auto state = makeState();
    component.transform(state);
    outputs.push_back(diagnostics(component));
  }
  EXPECT_EQ(outputs[0]["ion_phi_iterations"].as<int>(),
            outputs[1]["ion_phi_iterations"].as<int>());
  for (const auto* name : {"phi", "ion_pressure_potential", "Tion"}) {
    const auto reference = outputs[0][name].as<Field3D>();
    const auto adaptive = outputs[1][name].as<Field3D>();
    for (const auto& i : reference.getRegion("RGN_NOBNDRY")) {
      EXPECT_DOUBLE_EQ(reference[i], adaptive[i]);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, FVAndSpectralRecoveryHaveTheSameFixedPoint) {
  mesh->getCoordinates()->setNon_uniform(false);
  std::vector<Options> outputs, states;
  for (const auto* inverse : {"fv", "spectral"}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = inverse;
    options["polarisation_drift"]["chi_solver"] = "fv";
    options["test"]["phi_rtol"].force(1e-12);
    options["test"]["vort_atol"] = 1e-13;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    const auto expr = [&](const char* text) {
      return FieldFactory::get()->create3D(text, nullptr, mesh);
    };
    solver.setState(
        {{"Vort", expr("0.01*sin(z)*cos(pi*x)")}, {"Eion", expr("3+0.1*cos(2*z)")}});
    auto state = makeState();
    state["fields"]["DivJextra"] = expr("0.01*cos(3*z)+0.001*x");
    component.transform(state);
    component.finally(state);
    auto output = diagnostics(component);
    const auto phi = output["phi"].as<Field3D>();
    const auto psi = output["ion_pressure_potential"].as<Field3D>();
    const auto coefficient = Field3D{1.5 / SQ(mesh->getCoordinates()->Bxy())};
    const auto residual = state["fields"]["vorticity"].as<Field3D>()
                          - bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, phi + psi);
    EXPECT_LT(max(abs(residual), false), 1e-12);
    EXPECT_LT(output["ion_chi_residual"].as<BoutReal>(), 1e-13);
    const Field3D partition = 1.5
                                  * (state["species"]["d+"]["pressure"].as<Field3D>()
                                     + state["species"]["he++"]["pressure"].as<Field3D>())
                              + output["ion_KE_perp"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(partition, expr("3+0.1*cos(2*z)"), "RGN_NOBNDRY", 1e-12));
    outputs.push_back(output);
    states.push_back(state);
  }
  for (const auto* field : {"phi", "ion_pressure_potential", "ion_KE_perp", "ion_chi"}) {
    EXPECT_TRUE(IsFieldEqual(outputs[0][field].as<Field3D>(),
                             outputs[1][field].as<Field3D>(), "RGN_NOBNDRY", 1e-10));
  }
  for (const auto* ion : {"d+", "he++"}) {
    EXPECT_TRUE(IsFieldEqual(states[0]["species"][ion]["pressure"].as<Field3D>(),
                             states[1]["species"][ion]["pressure"].as<Field3D>(),
                             "RGN_NOBNDRY", 1e-10));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, RecoveryCapsAcceptOrThrowRecoverableFailures) {
  mesh->getCoordinates()->setNon_uniform(false);
  for (BoutReal factor : {1.0, std::numeric_limits<BoutReal>::infinity()}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = "fv";
    options["test"]["phi_max_iterations"].force(1);
    options["test"]["phi_rtol"].force(1e-20);
    options["test"]["vort_atol"] = 1e-25;
    if (std::isinf(factor)) {
      options["test"]["phi_accept_factor"] = "inf";
    } else {
      options["test"]["phi_accept_factor"] = factor;
    }
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState(
        {{"Vort", FieldFactory::get()->create3D("0.01*sin(z)*cos(pi*x)", nullptr, mesh)},
         {"Eion", Field3D{3.0}}});
    auto state = makeState();
    if (factor == 1) {
      EXPECT_THROW(component.transform(state), BoutRhsFail);
    } else {
      component.transform(state);
      component.finally(state);
      const auto output = diagnostics(component);
      EXPECT_EQ(output["ion_phi_cap_hits"].as<int>(), 1);
      EXPECT_EQ(output["ion_phi_iterations"].as<int>(), 1);
      EXPECT_GT(output["ion_phi_cap_error_max"].as<BoutReal>(), 1);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ThermalAndSolverScalarsAreAlwaysSavedAndReset) {
  mesh->getCoordinates()->setNon_uniform(false);
  for (bool diagnose : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = "fv";
    options["test"]["diagnose"].force(diagnose);
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{-1.0}}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    const auto output = diagnostics(component);
    for (const auto* name :
         {"ion_phi_iterations", "ion_phi_iterations_max", "ion_phi_cap_hits",
          "ion_phi_rhs_fails", "ion_phi_cap_error_max", "ion_chi_iterations",
          "ion_chi_iterations_max", "ion_chi_residual", "ion_chi_residual_max",
          "ion_chi_cap_hits", "ion_chi_rhs_fails", "ion_thermal_margin_min",
          "ion_thermal_margin_min_x", "ion_thermal_margin_min_y",
          "ion_thermal_margin_min_z", "ion_thermal_negative_volume_fraction",
          "ion_thermal_deficit"}) {
      EXPECT_TRUE(output.isSet(name)) << name;
    }
    EXPECT_EQ(output.isSet("ion_thermal_margin"), diagnose);
    EXPECT_EQ(output.isSet("ion_auxiliary_residual"), diagnose);
    EXPECT_EQ(output["ion_phi_cap_hits"].as<int>(), 0);
    EXPECT_GE(output["ion_phi_iterations"].as<int>(), 2);
    EXPECT_EQ(output["ion_thermal_margin_min"].as<BoutReal>(), -1);
    EXPECT_EQ(output["ion_thermal_negative_volume_fraction"].as<BoutReal>(), 1);
    EXPECT_NEAR(output["ion_thermal_deficit"].as<BoutReal>(), integral(Field3D{1.0}),
                1e-12);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    state = makeState();
    component.transform(state);
    component.finally(state);
    const auto reset = diagnostics(component);
    EXPECT_EQ(reset["ion_thermal_margin_min"].as<BoutReal>(), 3);
    EXPECT_EQ(reset["ion_thermal_negative_volume_fraction"].as<BoutReal>(), 0);
    EXPECT_EQ(reset["ion_thermal_deficit"].as<BoutReal>(), 0);
  }
}

TEST_F(EvolveVorticityIonEnergyTest, SpectralChiCapsAcceptOrThrowRecoverableFailures) {
  mesh->getCoordinates()->setNon_uniform(false);
  for (BoutReal factor : {1.0, std::numeric_limits<BoutReal>::infinity()}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["polarisation_corrections"] = 0;
    options["polarisation_drift"]["chi_atol"] = 1e-25;
    options["polarisation_drift"]["chi_rtol"] = 0.0;
    if (std::isinf(factor)) {
      options["polarisation_drift"]["chi_accept_factor"] = "inf";
    } else {
      options["polarisation_drift"]["chi_accept_factor"] = factor;
    }
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    state["fields"]["DivJextra"] =
        FieldFactory::get()->create3D("0.01*cos(3*z)", nullptr, mesh);
    if (factor == 1) {
      EXPECT_THROW(component.transform(state), BoutRhsFail);
    } else {
      component.transform(state);
      component.finally(state);
      const auto output = diagnostics(component);
      EXPECT_EQ(output["ion_chi_cap_hits"].as<int>(), 1);
      EXPECT_GT(output["ion_chi_residual"].as<BoutReal>(), 1e-10);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, FVChiAgreesWithinTheConvergedSpectralResidual) {
  mesh->getCoordinates()->setNon_uniform(false);
  std::vector<Options> outputs;
  for (const auto* inverse : {"fv", "spectral"}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = inverse;
    options["polarisation_drift"]["polarisation_corrections"] =
        inverse == std::string{"fv"} ? 0 : 64;
    options["polarisation_drift"]["chi_atol"] = 1e-13;
    options["polarisation_drift"]["chi_rtol"] = 1e-12;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    state["fields"]["DivJextra"] =
        FieldFactory::get()->create3D("0.01*cos(3*z)", nullptr, mesh);
    component.transform(state);
    component.finally(state);
    outputs.push_back(diagnostics(component));
  }
  const BoutReal bound = outputs[1]["ion_chi_residual"].as<BoutReal>() + 1e-17;
  EXPECT_LE(
      max(abs(outputs[0]["ion_chi"].as<Field3D>() - outputs[1]["ion_chi"].as<Field3D>()),
          false),
      bound);
  EXPECT_LT(outputs[0]["ion_chi_residual"].as<BoutReal>(), 1e-16);
  EXPECT_LT(outputs[1]["ion_chi_residual"].as<BoutReal>(), 1e-13 + 1e-12 * 0.01);
  EXPECT_LT(outputs[1]["ion_chi_iterations"].as<int>(), 65);
  EXPECT_EQ(outputs[1]["ion_chi_cap_hits"].as<int>(), 0);
}

TEST_F(EvolveVorticityIonEnergyTest, ChiToleranceUsesTheSurvivingCurrentScale) {
  mesh->getCoordinates()->setNon_uniform(false);
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["phi_solver"] = "fv";
  options["polarisation_drift"]["polarisation_corrections"] = 64;
  options["polarisation_drift"]["chi_atol"] = 1e-13;
  options["polarisation_drift"]["chi_rtol"] = 0.1;
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  solver.setState(
      {{"Vort", FieldFactory::get()->create3D(
                    "0.01*sin(z)*sin(0.4*x)+0.02*cos(2*z)*sin(0.3*x)^2", nullptr, mesh)},
       {"Eion", Field3D{3.0}}});
  auto state = makeState();
  component.transform(state);
  component.finally(state);
  const auto rhs = state["fields"]["ion_current_rhs"].as<Field3D>();
  const auto reynolds = state["fields"]["DivJReynolds"].as<Field3D>();
  EXPECT_GT(max(abs(rhs), false), 1e-7);
  EXPECT_LT(max(abs(rhs - reynolds), false), 1e-15);
  const auto output = diagnostics(component);
  EXPECT_LT(output["ion_chi_residual"].as<BoutReal>(), 1e-13);
  EXPECT_GT(output["ion_chi_iterations"].as<int>(), 2);
  EXPECT_EQ(output["ion_chi_cap_hits"].as<int>(), 0);
}

// Density boundary values need not be valid during thermodynamic recovery.
TEST_F(IonEnergyDCWallTest, ZeroDensityGuardsDoNotCreateHotWallEnergyFlux) {
  mesh->getCoordinates()->setNon_uniform(false);
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["radial_boundary"] = "no_slip";
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
  auto state = makeState();
  for (const auto* name : {"d+", "he++"}) {
    Field3D density = copy(state["species"][name]["density"].as<Field3D>());
    for (const auto& i : density.getRegion("RGN_NOY")) {
      if (i.x() < mesh->xstart || i.x() > mesh->xend) {
        density[i] = 0.0;
      }
    }
    state["species"][name]["density"] = density;
  }
  // A smooth parallel current drives a nonzero radial polarisation wall flux.
  state["species"]["e"]["momentum"] =
      makeField<Field3D>([](const Ind3D& i) { return 1e-5 * i.y() / 1836; });
  component.transform(state);
  component.finally(state);
  const auto output = diagnostics(component);
  const Field3D temperature = output["Tion"].as<Field3D>();
  const Field3D phi = output["phi"].as<Field3D>();
  for (const auto* name : {"d+", "he++"}) {
    const Field3D pressure = state["species"][name]["pressure"].as<Field3D>();
    const Field3D density = state["species"][name]["density"].as<Field3D>();
    for (const auto& i : pressure.getRegion("RGN_NOY")) {
      const int interior = std::clamp(i.x(), mesh->xstart, mesh->xend);
      EXPECT_NEAR(temperature[i], 8. / 3, 1e-12);
      EXPECT_NEAR(pressure[i], pressure(interior, i.y(), i.z()), 1e-12);
      EXPECT_NEAR(phi[i], 0.0, 1e-12);
      if (i.x() != interior) {
        EXPECT_EQ(density[i], 0.0); // Recovery must preserve the density input.
      }
    }
  }
  const Field3D flux = output["polarisation_flux_x"].as<Field3D>();
  EXPECT_GT(max(abs(flux), true), 1e-8);
  EXPECT_TRUE(IsFieldEqual(output["polarisation_charge_mismatch"].as<Field3D>(), 0.0,
                           "RGN_NOBNDRY", 1e-12));
  EXPECT_LT(max(abs(output["DivEpol"].as<Field3D>()), true), 1e-3);
  EXPECT_LT(max(abs(solver.getTimeDerivs()["Eion"].as<Field3D>()), true), 1e-3);
}

// Recovery and finite-volume energy identities.
TEST_F(IonEnergyParallelTest, UniformStateHasZeroRHS) {
  FakeSolver solver;
  auto options = makeOptions();
  options["components"] = "e, d+, he++, test, polarisation_drift";
  options["test"]["type"] = "evolve_vorticity_ion_energy";
  options["test"]["radial_boundary"] = "fixed";
  options["e"]["type"] = "quasineutral, evolve_pressure, zero_current";
  options["e"]["charge"] = -1.0;
  options["e"]["AA"] = 1. / 1836;
  options["e"]["thermal_conduction"] = false;
  for (const auto& name : {"d+", "he++"}) {
    options[name]["type"] = "evolve_density, evolve_momentum";
    options[name]["charge"] = name == std::string{"d+"} ? 1.0 : 2.0;
    options[name]["AA"] = name == std::string{"d+"} ? 2.0 : 4.0;
  }
  auto scheduler = ComponentScheduler::create(options, options, &solver);
  solver.setState({{"Vort", Field3D{0.0}},
                   {"Eion", Field3D{3.0}},
                   {"Pe", Field3D{1.0}},
                   {"Nd+", Field3D{0.5}},
                   {"Nhe++", Field3D{0.25}},
                   {"NVd+", Field3D{0.0}},
                   {"NVhe++", Field3D{0.0}}});
  Options state{{"time", 0.0}, {"fastest_wave", Field3D{1.0}}};
  scheduler->transform(state);
  for (const auto* ion : {"d+", "he++"}) {
    EXPECT_TRUE(IsFieldEqual(state["species"][ion]["temperature"].as<Field3D>(), 8. / 3,
                             "RGN_NOBNDRY", 1e-12));
  }
  const auto derivatives = solver.getTimeDerivs();
  for (const auto& [name, value] : derivatives.getChildren()) {
    EXPECT_TRUE(IsFieldEqual(value.as<Field3D>(), 0.0, "RGN_NOBNDRY", 1e-13)) << name;
  }
  for (const auto& [name, species] : state["species"].getChildren()) {
    for (const auto& source : {"density_source", "momentum_source", "energy_source"}) {
      if (species.isSet(source)) {
        EXPECT_TRUE(
            IsFieldEqual(species[source].as<Field3D>(), 0.0, "RGN_NOBNDRY", 1e-13))
            << name << ":" << source;
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ExternalHeatingCanBeConfinedToClosedFieldLines) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 5;
  for (bool core_only : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["external_heating"] = Field3D{3.0 * SI::qe};
    options["test"]["source_only_in_core"] = core_only;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    auto output = diagnostics(component);
    const auto heating = output["ion_external_heating"].as<Field3D>();
    const auto rate = solver.getTimeDerivs()["Eion"].as<Field3D>();
    for (const auto& i : heating.getRegion("RGN_NOBNDRY")) {
      const auto expected = core_only && !mesh->periodicY(i.x()) ? 0.0 : 3.0;
      EXPECT_DOUBLE_EQ(heating[i], expected);
      EXPECT_NEAR(rate[i], expected, 1e-12);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, PotentialRecoverySatisfiesFiniteVolumeVorticity) {
  auto* coord = mesh->getCoordinates();
  coord->setContravariantMetricTensor(
      ContravariantMetricTensor{1.0, 1.0, 1.0, 0.0, 0.3, 0.0});
  // Avoid the fixture's unrelated nonuniform first-derivative correction.
  coord->setNon_uniform(false);
  const BoutReal kz = 2 * PI / nz;
  const Field3D Phi = makeField<Field3D>([&](const Ind3D& i) {
    return 0.05 * sin((0.4 * (i.x() - mesh->xstart)) + (3 * kz * i.z()));
  });
  const Field3D coefficient{Coordinates::FieldMetric{1.5 / SQ(coord->Bxy())}};
  const Field3D vort = bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, Phi);
  const Field3D energy =
      makeField<Field3D>([&](const Ind3D& i) { return 3.0 + 0.1 * cos(2 * kz * i.z()); });
  for (int iterations : {1, 100}) {
    SCOPED_TRACE(iterations);
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["phi_max_iterations"].force(iterations);
    options["polarisation_drift"]["polarisation_corrections"] = 64;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", vort}, {"Eion", energy}});
    auto state = makeState();
    if (iterations == 1) {
      EXPECT_THROW(component.transform(state), BoutException);
      continue;
    }
    component.transform(state);
    component.finally(state);
    auto output = diagnostics(component);
    const Field3D phi = output["phi"].as<Field3D>();
    const Field3D psi = output["ion_pressure_potential"].as<Field3D>();
    const Field3D forward = bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, phi + psi);
    EXPECT_TRUE(IsFieldEqual(forward, vort, "RGN_NOBNDRY", 3e-10));
    const Field3D partition = 1.5
                                  * (get<Field3D>(state["species"]["d+"]["pressure"])
                                     + get<Field3D>(state["species"]["he++"]["pressure"]))
                              + output["ion_KE_perp"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(partition, energy, "RGN_NOBNDRY", 1e-12));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, IntegrationByPartsOnNonuniformCrossMetricMesh) {
  auto* coord = mesh->getCoordinates();
  const BoutReal kx = 2 * PI / (mesh->xend - mesh->xstart + 1);
  const BoutReal kz = 2 * PI / nz;
  // Profiles, coefficients and guard cells are periodic in X and Z. In a
  // metric-3D build this also exercises metrics varying in Z.
  const auto phase = [&](const auto& i) {
    const BoutReal value = kx * (i.x() - mesh->xstart);
    if constexpr (bout::build::use_metric_3d) {
      value += kz * i.z();
    }
    return value;
  };
  using Metric = Coordinates::FieldMetric;
  coord->setDx(
      makeField<Metric>([&](const auto& i) { return 1.0 + 0.2 * cos(phase(i)); }));
  coord->setDz(
      makeField<Metric>([&](const auto& i) { return 1.0 + 0.1 * sin(phase(i)); }));
  coord->setJ(
      makeField<Metric>([&](const auto& i) { return 1.3 + 0.1 * cos(phase(i)); }));
  coord->setContravariantMetricTensor(ContravariantMetricTensor{
      makeField<Metric>([&](const auto& i) { return 1.2 + 0.1 * sin(phase(i)); }),
      Metric{1.0}, Metric{1.4}, Metric{0.0},
      makeField<Metric>([&](const auto& i) { return 0.3 + 0.1 * cos(phase(i)); }),
      Metric{0.0}});
  const Field3D a = makeField<Field3D>([&](const Ind3D& i) {
    return 1.0 + 0.2 * sin(kx * (i.x() - mesh->xstart) - kz * i.z());
  });
  const Field3D f = makeField<Field3D>([&](const Ind3D& i) {
    return cos(kx * (i.x() - mesh->xstart) + kz * i.z()) + 0.3 * sin(2 * kz * i.z());
  });
  const Field3D h = makeField<Field3D>(
      [&](const Ind3D& i) { return sin(kx * (i.x() - mesh->xstart) + 2 * kz * i.z()); });
  const Field3D Lf = bout::ion_energy::Div_a_Grad_perp_XZ(a, f);
  const Field3D Lh = bout::ion_energy::Div_a_Grad_perp_XZ(a, h);
  const Field3D ke = bout::ion_energy::kineticEnergyPerp(a, f);
  BoutReal fLf = 0.0, hLf = 0.0, fLh = 0.0, energy = 0.0, divergence = 0.0;
  for (const auto& i : f.getRegion("RGN_NOBNDRY")) {
    const BoutReal volume = coord->J()[i] * coord->dx()[i] * coord->dz()[i];
    fLf += volume * f[i] * Lf[i];
    hLf += volume * h[i] * Lf[i];
    fLh += volume * f[i] * Lh[i];
    energy += volume * ke[i];
    divergence += volume * Lf[i];
  }
  EXPECT_GT(energy, 0.0);
  EXPECT_NEAR(fLf, -2 * energy, 1e-11);
  EXPECT_NEAR(hLf, fLh, 1e-11);
  EXPECT_NEAR(divergence, 0.0, 1e-11);
}

TEST_F(EvolveVorticityIonEnergyTest, IntegrationByPartsIncludesRadialBoundaryWork) {
  auto* coord = mesh->getCoordinates();
  coord->setContravariantMetricTensor(
      ContravariantMetricTensor{1.0, 1.0, 1.0, 0.0, 0.3, 0.0});
  const Field3D f = makeField<Field3D>([&](const Ind3D& i) {
    return (0.2 * i.x()) + sin((0.4 * i.x()) + (2 * PI * i.z() / nz));
  });
  const Field3D Lf = bout::ion_energy::Div_a_Grad_perp_XZ(Field3D{1.5}, f);
  const Field3D ke = bout::ion_energy::kineticEnergyPerp(Field3D{1.5}, f);
  BoutReal fLf = 0.0, energy = 0.0, boundary_work = 0.0;
  for (const auto& i : f.getRegion("RGN_NOBNDRY")) {
    fLf += f[i] * Lf[i];
    energy += ke[i];
    if (i.x() == mesh->xend || i.x() == mesh->xstart) {
      const auto l = i.x() == mesh->xend ? i : i.xm();
      const auto r = l.xp();
      // On a uniform mesh the normal flux at a radial face uses the
      // centred transverse derivative averaged between its two cells.
      const BoutReal transverse = 0.25 * (f[l.zp()] - f[l.zm()] + f[r.zp()] - f[r.zm()]);
      const BoutReal flux = 1.5 * (f[r] - f[l] + (0.3 * transverse));
      const BoutReal outward = i.x() == mesh->xend ? 1.0 : -1.0;
      boundary_work += outward * 0.5 * (f[l] + f[r]) * flux;
    }
  }
  EXPECT_GT(abs(boundary_work), 1e-3);
  EXPECT_NEAR(fLf, -2 * energy + boundary_work, 1e-11);
}

// Energy transfers and species transport.
TEST_F(IonEnergyParallelTest, ElectricalAccountingMatchesForceAndCurrentBoundaryWork) {
  mesh->getCoordinates()->setNon_uniform(false);
  // Sheath metric guards need not preserve the interior flux-tube area.
  mesh->getCoordinates()->setJ(makeField<Coordinates::FieldMetric>(
      [](auto& i) { return i.y() < mesh->ystart || i.y() > mesh->yend ? 1.7 : 1.0; }));
  for (bool periodic : {false, true}) {
    getMesh().ix_separatrix = periodic ? 1000000 : -1;
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["diagnose"].force(false);
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    component.transform(state);
    const Field3D current = makeField<Field3D>([&](const Ind3D& i) {
      const auto y = periodic ? sin(2 * PI * (i.y() - mesh->ystart) / 3) : 0.1 * i.y();
      return 1.0 + y * y + 0.1 * cos(2 * PI * i.z() / nz);
    });
    const Field3D potential = makeField<Field3D>([&](const Ind3D& i) {
      const auto y = periodic ? cos(2 * PI * (i.y() - mesh->ystart) / 3) : 0.2 * i.y();
      return y * y + 0.1 * sin(2 * PI * i.z() / nz);
    });
    state["species"]["e"]["momentum"] = -current / 1836;
    state["species"]["d+"]["momentum"] = 0.5 * current; // Ion current = 0.25 * current
    BoutReal previous_power = 0.0;
    for (BoutReal shift : {0.0, 2.0}) {
      const Field3D shifted = potential + shift;
      state["fields"]["phi"] = shifted;
      component.finally(state);
      const auto output = diagnostics(component);
      const BoutReal power = output["balance_ion_energy_thermal_e_out_electric"];
      const BoutReal work =
          integral(shifted * Div_par(current) + current * Grad_par(shifted));
      EXPECT_NEAR(power, work, 1e-11);
      const BoutReal ion_power = integral(Div_par(0.25 * shifted * current));
      BoutReal sheath_power = 0.0;
      for (const auto* side : {"lower_y", "upper_y", "lower_y_inner", "upper_y_inner"}) {
        sheath_power +=
            output["balance_ion_energy_electrical_target_" + std::string{side}]
                .as<BoutReal>();
      }
      EXPECT_NEAR(sheath_power, power + ion_power, 1e-11);
      if (periodic) {
        EXPECT_NEAR(power, 0.0, 1e-11);
      } else if (shift == 0.0) {
        EXPECT_GT(std::abs(power - integral(Div_par(shifted * current))), 1e-3);
      }
      if (shift != 0.0) {
        EXPECT_NEAR(power - previous_power, shift * integral(Div_par(current)), 1e-11);
      }
      previous_power = power;
      // Accounting must not add the boundary correction to the evolved energy.
      EXPECT_NEAR(integral(solver.getTimeDerivs()["Eion"].as<Field3D>()),
                  -integral(shifted * Div_par(current)) - ion_power, 1e-11);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ParallelFluxCarriesEnthalpyAndKineticEnergy) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = -1; // Open ends for the linear profile.
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["average_atomic_mass"].force(2.0);
  IonEnergyTestSystem component("test", options, &solver);
  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+"}, {}));
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{1.5}}});
  Options state{{"species",
                 {{"e", {{"charge", -1.0}, {"pressure", Field3D{1.0}}}},
                  {"d+",
                   {{"charge", 1.0},
                    {"AA", 2.0},
                    {"density", Field3D{1.0}},
                    {"velocity", Field3D{0.0}}}}}}};
  component.transform(state);

  // Set the completed state independently of the inversion. With v=1 and
  // n=p=1+0.1*y, d/dy[(5/2*p + K)*v] = 0.35, including kinetic transport.
  state["species"]["d+"]["velocity"].force(Field3D{1.0});
  const Field3D profile =
      makeField<Field3D>([](const Ind3D& i) { return 1.0 + (0.1 * i.y()); });
  state["species"]["d+"]["density"].force(profile);
  state["species"]["d+"]["pressure"].force(profile);
  state["fastest_wave"] = Field3D{1.0};
  component.finally(state);
  auto output = diagnostics(component);

  EXPECT_TRUE(
      IsFieldEqual(output["DivEparallel"].as<Field3D>(), 0.35, "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(IsFieldEqual(solver.getTimeDerivs()["Eion"].as<Field3D>(), -0.35,
                           "RGN_NOBNDRY", 1e-12));
}

TEST_F(IonEnergyParallelTest, ParallelCoolingPreservesHeatingAndKineticEnergyTransport) {
  getMesh().ix_separatrix = -1;
  mesh->getCoordinates()->setNon_uniform(false);
  for (BoutReal pressure_scale : {0.0, 0.001, 1.0}) {
    for (BoutReal sign : {-1.0, 1.0}) {
      SCOPED_TRACE(pressure_scale);
      SCOPED_TRACE(sign);
      const Field3D profile =
          makeField<Field3D>([](const Ind3D& i) { return 1.0 + 0.1 * i.y(); });
      Field3D baseline, baseline_divergence;
      for (bool enabled : {false, true}) {
        FakeSolver solver;
        auto options = makeOptions();
        options["test"]["average_atomic_mass"].force(2.0);
        options["test"]["parallel_cooling_epsilon"] = enabled ? 0.1 * SI::qe : 0.0;
        IonEnergyTestSystem component("test", options, &solver);
        component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+"}, {}));
        solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{1.5}}});
        Options state{{"species",
                       {{"e", {{"charge", -1.0}, {"pressure", Field3D{1.0}}}},
                        {"d+",
                         {{"charge", 1.0},
                          {"AA", 2.0},
                          {"density", Field3D{1.0}},
                          {"velocity", Field3D{0.0}}}}}}};
        component.transform(state);
        state["species"]["d+"]["density"].force(profile);
        state["species"]["d+"]["pressure"].force(Field3D{pressure_scale * profile});
        state["species"]["d+"]["velocity"].force(Field3D{sign});
        state["fastest_wave"] = Field3D{1.0};
        component.finally(state);
        const Field3D rate = copy(solver.getTimeDerivs()["Eion"].as<Field3D>());
        auto output = diagnostics(component);
        if (!enabled) {
          baseline = copy(rate);
          baseline_divergence = copy(output["DivEparallel"].as<Field3D>());
          EXPECT_FALSE(output.isSet("Eion_source_parallel_cooling"));
          continue;
        }
        const Field3D heat = output["Eion_source_parallel_cooling"].as<Field3D>();
        const Field3D thermal_rate = output["ion_parallel_thermal_rate"].as<Field3D>();
        for (const auto& i : rate.getRegion("RGN_NOBNDRY")) {
          const BoutReal thermal = -0.15 * sign * pressure_scale;
          const BoutReal expected_heat =
              std::max(-thermal, 0.0) * 0.1 / (pressure_scale * profile[i] + 0.1);
          EXPECT_NEAR(thermal_rate[i], thermal, 1e-12);
          EXPECT_NEAR(heat[i], expected_heat, 1e-12);
          EXPECT_NEAR(rate[i], baseline[i] + expected_heat, 1e-12);
          if (pressure_scale == 0.0) {
            EXPECT_NEAR(rate[i], -0.1 * sign, 1e-12); // Pure kinetic transport.
          }
        }
        EXPECT_TRUE(IsFieldEqual(output["DivEparallel"].as<Field3D>(),
                                 baseline_divergence, "RGN_NOBNDRY", 1e-12));
        EXPECT_TRUE(
            IsFieldEqual(output["Eion_src"].as<Field3D>(), heat, "RGN_NOBNDRY", 1e-12));
        EXPECT_NEAR(
            output["balance_ion_energy_ion_energy_parallel_cooling"].as<BoutReal>(),
            integral(heat), 1e-12);
      }
    }
  }
}

TEST_F(IonEnergyParallelTest, ParallelCoolingUsesCombinedAndStationaryIonPressure) {
  getMesh().ix_separatrix = -1;
  mesh->getCoordinates()->setNon_uniform(false);
  for (bool stationary : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["parallel_cooling_epsilon"] = 0.1 * SI::qe;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    component.transform(state);
    const Field3D pressure =
        makeField<Field3D>([](const Ind3D& i) { return 0.001 * (1.0 + 0.1 * i.y()); });
    state["species"]["d+"]["pressure"].force(pressure);
    state["species"]["he++"]["pressure"].force(pressure);
    state["species"]["d+"]["velocity"] = Field3D{1.0};
    if (!stationary) {
      state["species"]["he++"]["velocity"] = Field3D{-1.0};
    }
    state["fastest_wave"] = Field3D{1.0};
    component.finally(state);
    auto output = diagnostics(component);
    const Field3D heat = output["Eion_source_parallel_cooling"].as<Field3D>();
    for (const auto& i : heat.getRegion("RGN_NOBNDRY")) {
      const BoutReal expected =
          stationary ? 0.00015 * 0.1 / (2 * pressure[i] + 0.1) : 0.0;
      EXPECT_NEAR(heat[i], expected, 1e-12);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ParticleSourcesCarryTransferredEnergy) {
  for (const bool injection : {false, true}) {
    SCOPED_TRACE(injection);
    FakeSolver solver;
    auto options = makeOptions();
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{10.0}}});
    auto state = makeState();
    auto& ion = state["species"]["d+"];
    ion["velocity"] = Field3D{injection ? 1.0 : 3.0};
    ion["density_source"] = Field3D{injection ? 1.0 : -1.0};
    ion["momentum_source"] = Field3D{injection ? 6.0 : -6.0};
    ion["energy_source"] = Field3D{injection ? 4.0 : -4.0};
    component.transform(state);
    component.finally(state);
    // Removal carries thermal energy and the existing ion kinetic energy;
    // injection at velocity 3 includes mixing heat relative to velocity 1.
    EXPECT_TRUE(IsFieldEqual(diagnostics(component)["Eion_src"].as<Field3D>(),
                             injection ? 9.0 : -13.0, "RGN_NOBNDRY", 1e-12));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ComponentEnergySourcesIncludeDensityKineticWork) {
  FakeSolver solver;
  auto options = makeOptions();
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{10.0}}});
  auto state = makeState();
  component.transform(state);
  auto& ion = state["species"]["d+"];
  ion["velocity"] = Field3D{3.0};
  ion["density_source"] = Field3D{0.75};
  ion["momentum_source"] = Field3D{5.0};
  ion["energy_source"] = Field3D{2.0};
  auto& beam = state["component_sources"]["beam"]["d+"];
  beam["density"] = Field3D{1.0};
  beam["momentum"] = Field3D{6.0};
  beam["thermal_energy"] = Field3D{4.0};
  auto& cooling = state["component_sources"]["cooling"]["d+"];
  cooling["density"] = Field3D{-0.25};
  cooling["momentum"] = Field3D{-1.0};
  cooling["thermal_energy"] = Field3D{-2.0};
  component.finally(state);
  const auto output = diagnostics(component);
  EXPECT_TRUE(
      IsFieldEqual(output["Eion_source_beam"].as<Field3D>(), 13.0, "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(IsFieldEqual(output["Eion_source_cooling"].as<Field3D>(), -2.75,
                           "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(
      IsFieldEqual(output["Eion_source_polarisation_conversion_correction"].as<Field3D>(),
                   0.0, "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(
      IsFieldEqual(output["Eion_src"].as<Field3D>(), 10.25, "RGN_NOBNDRY", 1e-12));
}

TEST_F(EvolveVorticityIonEnergyTest,
       ElectronHeatingDistinguishesCompressionAndElectricalWork) {
  for (bool curvature : {false, true}) {
    SCOPED_TRACE(curvature);
    static_cast<FakeMesh*>(mesh)->ix_separatrix = -1;
    static_cast<FakeMesh*>(mesh)->setGridDataSource(new FakeGridDataSource{
        {{"bxcvx", 0.0}, {"bxcvy", 0.0}, {"bxcvz", curvature ? 0.5 : 0.0}}});
    FakeSolver solver;
    auto options = makeOptions();
    options["e"]["poloidal_flows"] = false;
    options["e"]["bndry_flux"] = false;
    EvolvePressure electrons("e", options, &solver);
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    electrons.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
    const Field3D vort = makeField<Field3D>([&](const Ind3D& i) {
      return curvature ? 0.03 * cos(TWOPI * i.z() / nz) : 0.02 * i.y();
    });
    solver.setState({{"Vort", vort}, {"Eion", Field3D{3.0}}, {"Pe", Field3D{1.0}}});
    auto state = makeState();
    state["species"]["e"]["density"] = Field3D{1.0};
    if (!curvature) {
      state["species"]["e"]["momentum"] =
          makeField<Field3D>([](const Ind3D& i) { return -(1.0 + 0.1 * i.y()) / 1836; });
    }
    electrons.transform(state);
    component.transform(state);
    component.finally(state);
    electrons.finally(state);
    const auto output = diagnostics(component);
    // Curvature supplies thermal compression work; parallel electrical work
    // changes total energy without heating uniform electron pressure.
    const Field3D expected =
        curvature ? Field3D{-DDZ(output["phi"].as<Field3D>())} : Field3D{0.0};
    EXPECT_TRUE(IsFieldEqual(state["species"]["e"]["energy_source"].as<Field3D>(),
                             expected, "RGN_NOBNDRY", 1e-12));
    if (curvature) {
      EXPECT_GT(max(abs(expected), true), 1e-5);
    } else {
      EXPECT_GT(max(abs(output["phi_Div_Je"].as<Field3D>()), true), 1e-5);
      EXPECT_TRUE(IsFieldEqual(solver.getTimeDerivs()["Pe"].as<Field3D>(), 0.0,
                               "RGN_NOBNDRY", 1e-12));
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, VaryingSpeciesFractionsPreserveChargeCurrent) {
  for (bool poloidal : {false, true}) {
    SCOPED_TRACE(poloidal);
    mesh->getCoordinates()->setContravariantMetricTensor(
        ContravariantMetricTensor{1.0, 1.0, 1.0, 0.0, 0.0, 0.3});
    FakeSolver solver;
    auto options = makeOptions();
    options["polarisation_drift"]["polarisation_corrections"] = 64;
    options["test"]["poloidal_flows"] = poloidal;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", makeField<Field3D>([](const Ind3D& i) {
                        return 0.02 * sin(0.8 * i.x() + 1.7 * i.y() + TWOPI * i.z() / nz);
                      })},
                     {"Eion", Field3D{4.0}}});
    auto state = makeState();
    // Drive a physical surviving current instead of relying on inverse error.
    state["fields"]["DivJextra"] =
        FieldFactory::get()->create3D("0.01*sin(3*z)", nullptr, mesh);

    state["species"]["d+"]["density"].force(makeField<Field3D>([](const Ind3D& i) {
      return 0.5 + (0.2 * sin((0.6 * i.x()) + (TWOPI * i.z() / nz)));
    }));
    state["species"]["he++"]["density"].force(makeField<Field3D>([](const Ind3D& i) {
      return 0.25 + 0.1 * cos(0.4 * i.x() - 2 * TWOPI * i.z() / nz);
    }));
    state["species"]["he++"]["AA"].force(3.0);
    for (const auto* name : {"d+", "he++"}) {
      auto& species = state["species"][name];
      const BoutReal velocity = std::string{name} == "d+" ? 2.0 : -1.0;
      species["velocity"] = Field3D{velocity};
      species["momentum"] = Field3D{species["AA"].as<BoutReal>() * velocity
                                    * species["density"].as<Field3D>()};
    }
    component.transform(state);
    component.finally(state);
    const Field3D current = diagnostics(component)["DivJpol"].as<Field3D>();
    const Field3D charge = state["species"]["d+"]["density_source"].as<Field3D>()
                           + 2 * state["species"]["he++"]["density_source"].as<Field3D>();
    EXPECT_GT(max(abs(current), true), 1e-10);
    EXPECT_TRUE(IsFieldEqual(diagnostics(component)["Eion_src"].as<Field3D>(), 0.0,
                             "RGN_NOBNDRY", 1e-12));
    for (const auto& i : current.getRegion("RGN_NOBNDRY")) {
      // FakeMesh does not communicate the species weights into Y halos.
      if (!poloidal || (i.y() > mesh->ystart && i.y() < mesh->yend)) {
        EXPECT_NEAR(charge[i], -current[i], 1e-12);
        for (const auto* name : {"d+", "he++"}) {
          const auto& species = state["species"][name];
          const BoutReal velocity = std::string{name} == "d+" ? 2.0 : -1.0;
          EXPECT_NEAR(species["momentum_source"].as<Field3D>()[i],
                      species["AA"].as<BoutReal>() * velocity
                          * species["density_source"].as<Field3D>()[i],
                      1e-12);
        }
      }
    }
  }
}

// Dissipation changes the thermal/kinetic partition and preserves energy.
TEST_F(EvolveVorticityIonEnergyTest, KinematicViscosityDampsZModeInPhysicalUnits) {
  const Field3D vort = makeField<Field3D>(
      [&](const Ind3D& i) { return 0.001 * cos(2 * PI * i.z() / nz); });
  const auto run = [&](bool viscous) {
    FakeSolver solver;
    auto options = makeOptions();
    options["units"]["meters"].force(2.0);
    options["units"]["seconds"].force(0.5);
    if (viscous) {
      options["test"]["viscosity"] = 8.0; // 8 / (2^2 * 2) = 1 normalised.
    }
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", vort}, {"Eion", Field3D{10.0}}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    auto output = diagnostics(component);
    output["vorticity_rhs"] = solver.getTimeDerivs()["Vort"].as<Field3D>();
    return output;
  };
  const auto baseline = run(false);
  const auto viscous = run(true);
  EXPECT_FALSE(baseline.isSet("kinematic_viscosity"));
  const Field3D expected = -4 * SQ(sin(PI / nz)) * vort;
  EXPECT_TRUE(IsFieldEqual(viscous["kinematic_viscosity"].as<Coordinates::FieldMetric>(),
                           1.0, "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(
      IsFieldEqual(viscous["DivJviscous"].as<Field3D>(), expected, "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(IsFieldEqual(Field3D{viscous["vorticity_rhs"].as<Field3D>()
                                   - baseline["vorticity_rhs"].as<Field3D>()},
                           expected, "RGN_NOBNDRY", 1e-12));
  for (const auto* field : {"ion_chi", "DivJpol", "DivEpol", "ddt(Eion)"}) {
    EXPECT_TRUE(IsFieldEqual(viscous[field].as<Field3D>(), baseline[field].as<Field3D>(),
                             "RGN_NOBNDRY", 1e-13))
        << field;
  }
  // Missing electron density is supported, as in the legacy component.
  EXPECT_TRUE(IsFieldEqual(viscous["electron_viscous_heating"].as<Field3D>(), 0.0,
                           "RGN_NOBNDRY", 0.0));
}

TEST_F(EvolveVorticityIonEnergyTest, ViscousHeatingPairsIonAndElectronEnergy) {
  mesh->getCoordinates()->setNon_uniform(false);
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["viscosity"] = 0.1;
  options["e"]["poloidal_flows"] = false;
  options["e"]["bndry_flux"] = false;
  EvolvePressure electrons("e", options, &solver);
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  electrons.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
  const Field3D vort = makeField<Field3D>([&](const Ind3D& i) {
    return 0.02
           * sin(2 * PI * (i.x() - mesh->xstart + 0.5) / (mesh->xend - mesh->xstart + 1));
  });
  solver.setState({{"Vort", vort}, {"Eion", Field3D{10.0}}, {"Pe", Field3D{1.0}}});
  auto state = makeState();
  state["species"]["e"]["density"] = Field3D{1.0};
  electrons.transform(state);
  component.transform(state);
  component.finally(state);
  electrons.finally(state);
  const auto output = diagnostics(component);
  const auto rhs = solver.getTimeDerivs();
  const Field3D heat_e = output["electron_viscous_heating"].as<Field3D>();
  EXPECT_GT(integral(output["kinematic_viscous_heating"].as<Field3D>()), 1e-8);
  EXPECT_TRUE(IsFieldEqual(
      heat_e, Field3D{output["kinematic_viscous_heating"].as<Field3D>() / 3673},
      "RGN_NOBNDRY", 1e-12));
  EXPECT_TRUE(
      IsFieldEqual(Field3D{1.5 * rhs["Pe"].as<Field3D>()}, heat_e, "RGN_NOBNDRY", 1e-12));
  const BoutReal wall_power = integral(output["DivEpol"].as<Field3D>());
  EXPECT_NEAR(integral(Field3D{rhs["Eion"].as<Field3D>() + heat_e}), -wall_power, 1e-12);

  // Check the finite-update energy partition without assuming monotonic Kperp:
  // warm-ion pressure-potential wall values also evolve during recovery.
  const BoutReal kinetic_before = integral(output["ion_KE_perp"].as<Field3D>());
  const BoutReal ion_thermal_before =
      integral(Field3D{1.5
                       * (state["species"]["d+"]["pressure"].as<Field3D>()
                          + state["species"]["he++"]["pressure"].as<Field3D>())});
  const BoutReal dt = 1e-4;
  solver.setState({{"Vort", Field3D{vort + dt * rhs["Vort"].as<Field3D>()}},
                   {"Eion", Field3D{10.0 + dt * rhs["Eion"].as<Field3D>()}},
                   {"Pe", Field3D{1.0 + dt * rhs["Pe"].as<Field3D>()}}});
  state = makeState();
  state["species"]["e"]["density"] = Field3D{1.0};
  electrons.transform(state);
  component.transform(state);
  const BoutReal kinetic_after =
      integral(diagnostics(component)["ion_KE_perp"].as<Field3D>());
  const BoutReal ion_thermal_after =
      integral(Field3D{1.5
                       * (state["species"]["d+"]["pressure"].as<Field3D>()
                          + state["species"]["he++"]["pressure"].as<Field3D>())});
  EXPECT_NEAR(ion_thermal_after - ion_thermal_before
                  + dt * (integral(heat_e) + wall_power),
              kinetic_before - kinetic_after, 1e-11);
}

TEST_F(IonEnergyParallelDampingTest, DampingChangesOnlyPhysicalVorticityRate) {
  mesh->getCoordinates()->setNon_uniform(false);
  for (const auto* mode : {"fixed", "free_slip", "no_slip"}) {
    const auto run = [&](bool enabled) {
      FakeSolver solver;
      auto options = makeOptions();
      options["test"]["radial_boundary"] = std::string{mode};
      options["test"]["phi_dissipation"] = enabled;
      options["sound_speed"]["electron_dynamics"] = false;
      IonEnergyTestSystem component("test", options, &solver);
      SoundSpeed sound("sound_speed", options, &solver);
      declareSpecies(component);
      sound.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
      const Field3D vort = makeField<Field3D>([](const Ind3D& i) {
        return 0.001 * (1 + (0.1 * i.x())) * cos(TWOPI * i.z() / 8)
               * (i.y() % 2 ? -1 : 1);
      });
      solver.setState({{"Vort", vort}, {"Eion", Field3D{3.0}}});
      auto state = makeState();
      component.transform(state);
      sound.transform(state);
      component.finally(state);
      auto result = diagnostics(component);
      result["rhs"] = solver.getTimeDerivs()["Vort"].as<Field3D>();
      result["species"] = state["species"].copy();
      return result;
    };
    const auto off = run(false), on = run(true);
    const Field3D damping = on["ion_phi_dissipation"].as<Field3D>();
    EXPECT_GT(max(abs(damping), true), 1e-8);
    EXPECT_TRUE(
        IsFieldEqual(off["ion_phi_dissipation"].as<Field3D>(), 0.0, "RGN_ALL", 0.0));
    EXPECT_TRUE(IsFieldEqual(Field3D{on["rhs"].as<Field3D>() - off["rhs"].as<Field3D>()},
                             damping, "RGN_NOBNDRY", 1e-13));
    for (const auto* field : {"phi", "ion_chi", "DivJpol", "ddt(Eion)"}) {
      EXPECT_TRUE(IsFieldEqual(on[field].as<Field3D>(), off[field].as<Field3D>(),
                               "RGN_NOBNDRY", 0.0))
          << field;
    }
    for (const auto& [name, species] : on["species"].getChildren()) {
      for (const auto* source : {"density_source", "momentum_source", "energy_source"}) {
        if (species.isSet(source)) {
          EXPECT_TRUE(IsFieldEqual(species[source].as<Field3D>(),
                                   off["species"][name][source].as<Field3D>(),
                                   "RGN_NOBNDRY", 0.0))
              << name << ':' << source;
        }
      }
    }
    for (int x : {mesh->xstart - 1, mesh->xend + 1}) {
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          EXPECT_EQ(on["rhs"].as<Field3D>()(x, y, z), off["rhs"].as<Field3D>()(x, y, z));
          EXPECT_EQ(damping(x, y, z), 0.0);
        }
      }
    }
  }
}

TEST_F(IonEnergyParallelDampingTest, DampingLossIsRecoveredAsIonThermalEnergy) {
  mesh->periodicX = true;
  static_cast<FakeMesh*>(mesh)->copy_periodic_halos = true;
  mesh->getCoordinates()->setNon_uniform(false);
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["phi_dissipation"] = true;
  options["sound_speed"]["electron_dynamics"] = false;
  IonEnergyTestSystem component("test", options, &solver);
  SoundSpeed sound("sound_speed", options, &solver);
  declareSpecies(component);
  sound.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
  const Field3D vort = makeField<Field3D>([](const Ind3D& i) {
    return 0.02 * cos(TWOPI * (i.x() - 1.5) / 6) * cos(TWOPI * i.z() / 8)
           * (i.y() % 2 ? -1 : 1);
  });
  solver.setState({{"Vort", vort}, {"Eion", Field3D{3.0}}});
  auto state = makeState();
  component.transform(state);
  sound.transform(state);
  component.finally(state);
  const auto before = diagnostics(component);
  const auto thermal = [&](const Options& value) {
    return integral(Field3D{1.5
                            * (value["species"]["d+"]["pressure"].as<Field3D>()
                               + value["species"]["he++"]["pressure"].as<Field3D>())});
  };
  const BoutReal thermal_before = thermal(state);
  // One small, isolated numerical-damping update at fixed evolved Eion. The
  // off/on test checks the full physical RHS independently; this update tests
  // the recovery partition without contamination from physical transport.
  solver.setState(
      {{"Vort", Field3D{vort + 1e-3 * before["ion_phi_dissipation"].as<Field3D>()}},
       {"Eion", Field3D{3.0}}});
  state = makeState();
  component.transform(state);
  const auto after = diagnostics(component);
  const BoutReal kinetic_loss = integral(before["ion_KE_perp"].as<Field3D>())
                                - integral(after["ion_KE_perp"].as<Field3D>());
  EXPECT_GT(kinetic_loss, 1e-9);
  EXPECT_NEAR(thermal(state) - thermal_before, kinetic_loss, 1e-11);
}

// Boundary and restart behaviour.
TEST_F(IonEnergyParallelTest, UnusedBoundaryCurrentsCannotEnterSolverDerivatives) {
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["radial_boundary"] = "fixed";
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  ASSERT_TRUE(solver.evolvesBoundary("Vort"));
  solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{4.0}}});
  auto state = makeState();
  component.transform(state);

  // Differential operators only define their interior values. Large but
  // finite guard values would overflow CVODE's squared vector norms.
  Field3D current{1e200};
  BOUT_FOR(i, current.getRegion("RGN_NOBNDRY")) { current[i] = 0.001; }
  state["fields"]["ion_current_rhs"].force(current);
  component.finally(state);
  solver.applyDerivativeBoundaries();

  const Field3D rate = solver.getTimeDerivs()["Vort"].as<Field3D>();
  for (const auto& i : rate.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(rate[i], 0.001);
  }
  for (const auto& i : rate.getRegion("RGN_BNDRY")) {
    EXPECT_DOUBLE_EQ(rate[i], 0.0);
  }
}

TEST_F(EvolveVorticityIonEnergyTest, RestartAndBoundaryHooksPreserveSolverWallState) {
  Options::root()["Vort"]["bndry_all"] = "neumann";
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["radial_boundary"] = "no_slip";
  options["test"]["phi_boundary_velocity"] = 0.4;
  options["test"]["viscosity"] = 0.3;
  options["polarisation_drift"]["polarisation_corrections"] = 6;
  options["units"]["seconds"].force(0.2); // Normalised velocity is 0.08.
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  ASSERT_TRUE(solver.evolvesBoundary("Vort"));
  Field3D encoded = makeField<Field3D>([&](const Ind3D& i) {
    if (i.x() < mesh->xstart) {
      return 0.08;
    }
    if (i.x() > mesh->xend) {
      return -0.03;
    }
    return 0.002 * sin(2 * PI * i.z() / nz);
  });
  solver.setState({{"Vort", encoded}, {"Eion", Field3D{4.0}}});
  auto packed = solver.packState();
  auto state = makeState();
  solver.applyValueBoundaries(5.0);
  EXPECT_EQ(solver.packState(), packed);
  component.transform(state);
  component.finally(state);
  EXPECT_EQ(solver.packState(), packed);
  const auto before = copy(solver.getTimeDerivs()["Vort"].as<Field3D>());
  solver.applyDerivativeBoundaries();
  EXPECT_TRUE(
      IsFieldEqual(before, solver.getTimeDerivs()["Vort"].as<Field3D>(), "RGN_ALL", 0.0));
  const auto output = diagnostics(component);
  const Field3D phi = output["phi"].as<Field3D>();
  const Field3D physical = state["fields"]["vorticity"].as<Field3D>();
  const Field3D saved = output["Vort"].as<Field3D>();
  EXPECT_TRUE(IsFieldEqual(physical, saved, "RGN_ALL", 0.0));
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (const auto side : {std::pair{mesh->xstart, mesh->xstart - 1},
                            std::pair{mesh->xend, mesh->xend + 1}}) {
      const auto [interior, guard] = side;
      BoutReal phi0 = 0.0;
      for (int z = 0; z < nz; ++z) {
        phi0 += phi(interior, y, z) / nz;
      }
      const BoutReal rate = 0.08 * 2.0 * (phi0 - encoded(guard, y, 0));
      for (int z = 0; z < nz; ++z) {
        EXPECT_NEAR(0.5 * (phi(guard, y, z) + phi(interior, y, z)), encoded(guard, y, z),
                    1e-12);
        EXPECT_NEAR(before(guard, y, z), rate, 1e-12);
        EXPECT_EQ(output["phi_wall_rate"].as<Field3D>()(guard, y, z),
                  before(guard, y, z));
        EXPECT_NEAR(physical(guard, y, z), physical(interior, y, z), 1e-12);
      }
    }
  }
  // Repeated and earlier RHS evaluations leave the integrator's state intact.
  solver.applyValueBoundaries(1.0);
  component.transform(state = makeState());
  component.finally(state);
  EXPECT_EQ(solver.packState(), packed);
  Options restart{{"phi", Field3D{0.2}}, {"ion_energy_boundary_state_version", 1}};
  component.restartVars(restart);
  EXPECT_EQ(solver.packState(), packed);
}

TEST_F(EvolveVorticityIonEnergyTest, CoreWallUsesWeightedStateAndRate) {
  for (const auto* mode : {"fixed", "free_slip", "no_slip"}) {
    auto* coord = mesh->getCoordinates();
    coord->setJ(makeField<Coordinates::FieldMetric>(
        [](const auto& i) { return 1.0 + 0.1 * i.x() + 0.3 * i.y(); }));
    coord->setDy(makeField<Coordinates::FieldMetric>(
        [](const auto& i) { return 0.5 + 0.2 * i.y(); }));
    coord->setContravariantMetricTensor(
        ContravariantMetricTensor{makeField<Coordinates::FieldMetric>(
                                      [](const auto& i) { return 1.0 + 0.2 * i.y(); }),
                                  1.0, 1.0, 0.0, 0.0, 0.0});
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["radial_boundary"] = mode;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    const Field3D restart_phi = makeField<Field3D>([&](const Ind3D& i) {
      return i.y() < mesh->ystart || i.y() > mesh->yend ? 999.0 : 0.01 * (1 + i.y());
    });
    Options restart{{"phi", restart_phi}};
    component.restartVars(restart);
    const int interior = mesh->xstart, guard = interior - 1;
    BoutReal expected_midpoint = 0.0, weight_sum = 0.0;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      const BoutReal weight = 0.5 * (coord->J()(guard, y, 0) + coord->J()(interior, y, 0))
                              * coord->dy()(interior, y, 0);
      expected_midpoint += weight * restart_phi(interior, y, 0);
      weight_sum += weight;
    }
    expected_midpoint /= weight_sum;
    const Field3D initial = solver.getState()["Vort"].as<Field3D>();
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      EXPECT_NEAR(initial(guard, y, 0), expected_midpoint, 1e-15);
    }
    // A version-1 restart may contain per-Y differences. Recovery must apply
    // only their flux-surface average, without altering the solver state.
    Field3D encoded{0.0};
    for (int x = 0; x < mesh->xstart; ++x) {
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        for (int z = 0; z < nz; ++z) {
          encoded(x, y, z) = restart_phi(interior, y, 0);
        }
      }
    }
    solver.setState({{"Vort", encoded}, {"Eion", Field3D{4.0}}});
    auto packed = solver.packState();
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    EXPECT_EQ(packed, solver.packState());
    const auto output = diagnostics(component);
    const Field3D phi = output["phi"].as<Field3D>();
    const Field3D rates = output["phi_wall_rate"].as<Field3D>();
    BoutReal expected_rate = 0.0;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      const BoutReal midpoint = 0.5 * (phi(guard, y, 0) + phi(interior, y, 0));
      EXPECT_NEAR(midpoint, expected_midpoint, 1e-12);
      const BoutReal weight = 0.5 * (coord->J()(guard, y, 0) + coord->J()(interior, y, 0))
                              * coord->dy()(interior, y, 0);
      const BoutReal phi0 = phi(interior, y, 0);
      expected_rate += weight * 0.4 * sqrt(coord->g11()(interior, y, 0)) * 2.0
                       * (phi0 - expected_midpoint);
    }
    expected_rate = std::string{mode} == "no_slip" ? expected_rate / weight_sum : 0.0;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      EXPECT_NEAR(rates(guard, y, 0), expected_rate, 1e-12);
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, NoCoreModesReduceToOrdinaryNoSlip) {
  getMesh().ix_separatrix = 0;
  std::vector<Options> outputs;
  for (const auto* mode :
       {"no_slip", "no_slip_core_average", "no_slip_core_zero_current"}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["radial_boundary"] = mode;
    options["test"]["phi_solver"] = "fv";
    options["polarisation_drift"]["chi_solver"] = "fv";
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    Field3D vort{0.0};
    for (const auto& i : vort.getRegion("RGN_NOBNDRY")) {
      vort[i] = 0.001 * sin(TWOPI * i.z() / nz) * (1 + 0.1 * i.x() + 0.05 * i.y());
    }
    solver.setState({{"Vort", vort}, {"Eion", Field3D{4.0}}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    outputs.push_back(diagnostics(component));
  }
  for (const auto* field :
       {"phi", "ion_pressure_potential", "ion_chi", "Tion", "ddt(Vort)", "ddt(Eion)"}) {
    const auto reference = outputs[0][field].as<Field3D>();
    for (size_t i = 1; i < outputs.size(); ++i) {
      EXPECT_TRUE(
          IsFieldEqual(reference, outputs[i][field].as<Field3D>(), "RGN_NOBNDRY", 1e-12))
          << field;
    }
  }
  const auto wall_rates = outputs[0]["ddt(Vort)"].as<Field3D>();
  for (size_t i = 1; i < outputs.size(); ++i) {
    EXPECT_TRUE(IsFieldEqual(wall_rates, outputs[i]["ddt(Vort)"].as<Field3D>(), "RGN_NOY",
                             1e-12));
  }
}

TEST_F(IonEnergySingletonYTest, RecoveryAndRelaxationWorkWithoutYGuards) {
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["radial_boundary"] = "no_slip";
  options["test"]["viscosity"] = 0.1;
  IonEnergyTestSystem component("test", options, &solver);
  declareSpecies(component);
  const Field3D vort = makeField<Field3D>([](const Ind3D& i) {
    return i.x() >= mesh->xstart && i.x() <= mesh->xend ? 0.001 * sin(TWOPI * i.z() / nz)
                                                        : 0.0;
  });
  solver.setState({{"Vort", vort}, {"Eion", Field3D{4.0}}});
  auto packed = solver.packState();
  auto state = makeState();
  component.transform(state);
  component.finally(state);
  EXPECT_EQ(solver.packState(), packed);
  const auto output = diagnostics(component);
  const Field3D total_potential =
      output["phi"].as<Field3D>() + output["ion_pressure_potential"].as<Field3D>();
  EXPECT_TRUE(
      IsFieldEqual(bout::ion_energy::Div_a_Grad_perp_XZ(Field3D{1.5}, total_potential),
                   vort, "RGN_NOBNDRY", 1e-10));
  EXPECT_GT(max(abs(output["DivJviscous"].as<Field3D>()), true), 1e-8);
}

TEST_F(EvolveVorticityIonEnergyTest, WallModelsPairParticleChargeAndEnergyBudgets) {
  for (const auto* mode : {"fixed", "free_slip", "no_slip"}) {
    for (const auto* ac : {"neumann", "dirichlet"}) {
      SCOPED_TRACE(std::string{mode} + "/" + ac);
      FakeSolver solver;
      auto options = makeOptions();
      options["test"]["radial_boundary"] = mode;
      options["polarisation_drift"]["polarisation_ac_boundary"] = ac;
      options["test"]["viscosity"] = 0.1;
      IonEnergyTestSystem component("test", options, &solver);
      declareSpecies(component);
      ASSERT_TRUE(solver.evolvesBoundary("Vort"));
      Field3D vort = makeField<Field3D>([&](const Ind3D& i) {
        if (i.x() < mesh->xstart || i.x() > mesh->xend) {
          return 0.01;
        }
        return 0.002 * (1.0 + sin(0.4 * i.x() + 2 * PI * i.z() / nz));
      });
      solver.setState({{"Vort", vort}, {"Eion", Field3D{6.0}}});
      auto state = makeState();
      // Neumann density guards retain the local Z-dependent wall composition.
      state["species"]["he++"]["density"] = makeField<Field3D>([&](const Ind3D& i) {
        const int x = std::clamp(i.x(), mesh->xstart, mesh->xend);
        return 0.25 + 0.03 * cos(0.6 * x + 2 * PI * i.z() / nz);
      });
      component.transform(state);
      component.finally(state);
      const auto output = diagnostics(component);
      const Field3D physical = state["fields"]["vorticity"].as<Field3D>();
      const Field3D psi = output["ion_pressure_potential"].as<Field3D>();
      const Field3D phi = output["phi"].as<Field3D>();
      for (int x : {mesh->xstart, mesh->xend}) {
        const int guard = x == mesh->xstart ? x - 1 : x + 1;
        for (int y = mesh->ystart; y <= mesh->yend; ++y) {
          for (int z = 0; z < nz; ++z) {
            EXPECT_EQ(psi(guard, y, z), psi(x, y, z));
            EXPECT_NEAR((phi(x, y, z) + phi(guard, y, z)) / 2, 0.01, 1e-12);
            EXPECT_EQ(physical(guard, y, z),
                      (std::string{mode} == "free_slip" ? -1 : 1) * physical(x, y, z));
            if (std::string{mode} != "no_slip") {
              EXPECT_EQ(solver.getTimeDerivs()["Vort"].as<Field3D>()(guard, y, z), 0.0);
            }
          }
        }
      }
      EXPECT_NEAR(integral(output["DivEExB"].as<Field3D>()), 0.0, 1e-12);
      for (const auto* species : {"d+", "he++"}) {
        const Field3D loss =
            output[std::string{"particle_pol_wall_loss_"} + species].as<Field3D>();
        EXPECT_NEAR(integral(state["species"][species]["density_source"].as<Field3D>()),
                    -integral(loss), 1e-12);
      }
      const Field3D flux = output["polarisation_flux_x"].as<Field3D>();
      BoutReal wall_power = 0.0, wall_signal = 0.0;
      for (int x : {mesh->xstart - 1, mesh->xend}) {
        BoutReal boundary_power = 0.0;
        const int cell = x == mesh->xend ? x : x + 1;
        for (int y = mesh->ystart; y <= mesh->yend; ++y) {
          for (int z = 0; z < nz; ++z) {
            BoutReal weight = 0.5 * (phi(x, y, z) + phi(x + 1, y, z)) + psi(cell, y, z);
            BoutReal mass_density = 0.0;
            for (const auto* name : {"d+", "he++"}) {
              const auto& species = state["species"][name];
              mass_density += species["AA"].as<BoutReal>()
                              * species["density"].as<Field3D>()(cell, y, z);
            }
            for (const auto* name : {"d+", "he++"}) {
              const auto& species = state["species"][name];
              weight += 1.5 * species["AA"].as<BoutReal>()
                        / species["charge"].as<BoutReal>()
                        * species["pressure"].as<Field3D>()(cell, y, z) / mass_density;
            }
            const BoutReal outward = x == mesh->xend ? flux(x, y, z) : -flux(x, y, z);
            wall_power += outward * weight;
            boundary_power += outward * weight;
            wall_signal += std::abs(outward);
          }
        }
        EXPECT_NEAR(
            output[std::string{
                       "balance_polarisation_drift_ion_energy_radial_polarisation_"}
                   + (x == mesh->xend ? "outer" : "core")]
                .as<BoutReal>(),
            boundary_power, 1e-12);
      }
      EXPECT_GT(wall_signal, 1e-9);
      EXPECT_NEAR(integral(solver.getTimeDerivs()["Eion"].as<Field3D>()), -wall_power,
                  1e-12);
      if (std::string{mode} != "free_slip") {
        EXPECT_NEAR(integral(output["DivJviscous"].as<Field3D>()), 0.0, 1e-12);
        EXPECT_NEAR(integral(output["DivEviscous"].as<Field3D>()), 0.0, 1e-12);
      } else {
        EXPECT_GT(std::abs(integral(output["DivJviscous"].as<Field3D>())), 1e-8);
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, AuxiliaryInverseRecoversDCAndNyquist) {
  Options options{{"type", "cyclic"},
                  {"inner_boundary_flags", INVERT_AC_GRAD},
                  {"outer_boundary_flags", INVERT_AC_GRAD}};
  auto inverse = Laplacian::create(&options);
  inverse->setCoefC(Coordinates::FieldMetric{1.5});
  for (int mode : {0, 1, nz / 2}) {
    SCOPED_TRACE(mode);
    Field3D exact = makeField<Field3D>([&](const Ind3D& i) {
      const BoutReal x = i.x() - mesh->xstart + 0.5;
      return x * (x - (mesh->xend - mesh->xstart + 1)) - 0.25
             + (mode ? cos(TWOPI * mode * i.z() / nz) : 0.0);
    });
    bout::ion_energy::applyPolarisationBoundary(exact, PolarisationACBoundary::neumann);
    const Field3D rhs = bout::ion_energy::Div_a_Grad_perp_XZ(Field3D{1.5}, exact);
    const Field3D recovered = bout::ion_energy::fixedPolarisationPotential(
        Field3D{1.5}, rhs, *inverse, 64, PolarisationACBoundary::neumann);
    EXPECT_TRUE(IsFieldEqual(recovered, exact, "RGN_NOBNDRY", 1e-11));
    EXPECT_TRUE(
        IsFieldEqual(bout::ion_energy::Div_a_Grad_perp_XZ(Field3D{1.5}, recovered), rhs,
                     "RGN_NOBNDRY", 1e-11));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ConservativeComponentsRequireEachOther) {
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["type"] = "evolve_vorticity_ion_energy";
  options["hermes"]["components"] = "test";
  EXPECT_THROW(EvolveVorticityIonEnergy("test", options, &solver), BoutException);
  options["hermes"]["components"].force("polarisation_drift");
  EXPECT_THROW(PolarisationDrift("polarisation_drift", options, &solver), BoutException);
}

class IonEnergyPeriodicCurrentTest : public FakeMeshFixture_tmpl<10, 5, 8, false, 2> {
protected:
  void SetUp() override {
    Laplacian::cleanup();
    mesh->periodicX = true;
    static_cast<FakeMesh*>(mesh)->copy_periodic_halos = true;
    mesh->getCoordinates()->setNon_uniform(false);
  }
  void TearDown() override { Laplacian::cleanup(); }
};

TEST_F(IonEnergyPeriodicCurrentTest, FVRecoveryAndChiRefinementsRetainRoundoffResiduals) {
  FakeSolver solver;
  Options options{
      {"units",
       {{"eV", 1.0},
        {"inv_meters_cubed", 1.0},
        {"seconds", 1.0},
        {"Tesla", 1.0},
        {"meters", 1.0}}},
      {"test", {{"phi_solver", "fv"}, {"phi_rtol", 1e-12}}},
      {"polarisation_drift", {{"chi_solver", "fv"}, {"polarisation_corrections", 2}}}};
  Options::root()["mesh"]["paralleltransform"]["type"] = "identity";
  IonEnergyTestSystem component("test", options, &solver);
  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+"}, {}));
  const auto expression = [&](const char* text) {
    return FieldFactory::get()->create3D(text, nullptr, mesh);
  };
  solver.setState({{"Vort", expression("0.01*sin(z)+0.02*cos(3*z)")},
                   {"Eion", expression("1.5+0.01*cos(z)")}});
  Options state{
      {"species",
       {{"e", {{"charge", -1.0}, {"AA", 1. / 1836}, {"pressure", Field3D{1.0}}}},
        {"d+", {{"charge", 1.0}, {"AA", 2.0}, {"density", Field3D{1.0}}}}}}};
  state["fields"]["DivJextra"] = expression("0.01*cos(3*z)");
  component.transform(state);
  component.finally(state);
  Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
  component.outputVars(output);
  const auto phi = output["phi"].as<Field3D>();
  const auto psi = state["fields"]["ion_pressure_potential"].as<Field3D>();
  const auto residual = state["fields"]["vorticity"].as<Field3D>()
                        - bout::ion_energy::Div_a_Grad_perp_XZ(Field3D{2.0}, phi + psi);
  EXPECT_LT(max(abs(residual), false), 1e-14);
  EXPECT_LT(output["ion_chi_residual"].as<BoutReal>(), 1e-14);
  EXPECT_EQ(output["ion_chi_iterations"].as<int>(), 3);
}

TEST_F(IonEnergyPeriodicCurrentTest, RejectsUnsolvableMeanWithoutDiscardingCurrent) {
  for (bool zero_mean : {false, true}) {
    FakeSolver solver;
    Options options{{"units",
                     {{"eV", 1.0},
                      {"inv_meters_cubed", 1.0},
                      {"seconds", 1.0},
                      {"Tesla", 1.0},
                      {"meters", 1.0}}},
                    {"test", {{"phi_rtol", 1e-10}}}};
    Options::root()["mesh"]["paralleltransform"]["type"] = "identity";
    IonEnergyTestSystem component("test", options, &solver);
    component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+"}, {}));
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{1.5}}});
    Options state{
        {"species",
         {{"e", {{"charge", -1.0}, {"AA", 1. / 1836}, {"pressure", Field3D{1.0}}}},
          {"d+", {{"charge", 1.0}, {"AA", 2.0}, {"density", Field3D{1.0}}}}}}};
    state["fields"]["DivJextra"] = makeField<Field3D>(
        [&](const Ind3D& i) { return zero_mean ? 0.1 * sin(TWOPI * i.z() / nz) : 0.1; });
    if (zero_mean) {
      EXPECT_NO_THROW(component.transform(state));
    } else {
      EXPECT_THROW(component.transform(state), BoutException);
    }
  }
}

// Repeated evaluations and production component scheduling.
// Note: RHS is only independent of history if phi_reset_initial_guess = true
TEST_F(EvolveVorticityIonEnergyTest, RHSDoesNotDependOnEvaluationHistory) {
  for (const bool relax : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["radial_boundary"] = relax ? "no_slip" : "fixed";
    // Reset phi each time rhs is called
    options["test"]["phi_reset_initial_guess"] = true;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    const auto evaluate = [&](int phase) {
      solver.setState({{"Vort", makeField<Field3D>([&](const Ind3D& i) {
                          return 0.01 * sin(2 * PI * i.z() / nz + phase);
                        })},
                       {"Eion", Field3D{3.0}}});
      auto state = makeState();
      component.transform(state);
      component.finally(state);
      return state;
    };
    auto state = evaluate(0);
    const Field3D phi = copy(state["fields"]["phi"].as<Field3D>());
    const Field3D rhs = copy(solver.getTimeDerivs()["Eion"].as<Field3D>());
    evaluate(1);
    state = evaluate(0);
    EXPECT_TRUE(
        IsFieldEqual(phi, state["fields"]["phi"].as<Field3D>(), "RGN_NOBNDRY", 0.0));
    EXPECT_TRUE(IsFieldEqual(rhs, solver.getTimeDerivs()["Eion"].as<Field3D>(),
                             "RGN_NOBNDRY", 0.0));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ConservativeStateAndSourcesDoNotDependOnDiagnose) {
  Options reference;
  for (bool diagnose : {true, false}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["diagnose"].force(diagnose);
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState(
        {{"Vort", Field3D{0.0}}, {"Eion", makeField<Field3D>([&](const Ind3D& i) {
                                    return 3.0 + 0.2 * sin(2 * PI * i.z() / nz);
                                  })}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    Options actual;
    actual["phi"] = state["fields"]["phi"].as<Field3D>();
    actual["ion_chi"] = state["fields"]["ion_chi"].as<Field3D>();
    for (const auto* name : {"d+", "he++"}) {
      for (const auto* field :
           {"pressure", "density_source", "momentum_source", "energy_source"}) {
        if (state["species"][name].isSet(field)) {
          actual[std::string{name} + "/" + field] =
              state["species"][name][field].as<Field3D>();
        }
      }
    }
    actual["ddt_Eion"] = solver.getTimeDerivs()["Eion"].as<Field3D>();
    actual["ddt_Vort"] = solver.getTimeDerivs()["Vort"].as<Field3D>();
    if (diagnose) {
      reference = actual.copy();
    } else {
      for (const auto& [name, value] : actual.getChildren()) {
        EXPECT_TRUE(IsFieldEqual(value.as<Field3D>(), reference[name].as<Field3D>(),
                                 "RGN_NOBNDRY", 0.0))
            << name;
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ProductionSheathAutosortsBeforeConservativeDrift) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = -1;
  Options reference;
  for (bool reversed : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["components"] =
        reversed ? "polarisation_drift, sheath_boundary, test, he++, d+, e"
                 : "e, d+, he++, test, sheath_boundary, polarisation_drift";
    options["test"]["type"] = "evolve_vorticity_ion_energy";
    options["e"]["type"] = "quasineutral, evolve_pressure, evolve_momentum";
    options["e"]["charge"] = -1.0;
    options["e"]["AA"] = 1. / 1836;
    options["e"]["thermal_conduction"] = false;
    options["e"]["poloidal_flows"] = false;
    for (const auto* name : {"d+", "he++"}) {
      options[name]["type"] = "evolve_density, evolve_momentum";
      options[name]["charge"] = std::string{name} == "d+" ? 1.0 : 2.0;
      options[name]["AA"] = std::string{name} == "d+" ? 2.0 : 4.0;
      options[name]["poloidal_flows"] = false;
    }
    auto scheduler = ComponentScheduler::create(options, options, &solver);
    solver.setState({{"Vort", Field3D{0.02}},
                     {"Eion", Field3D{1.5}},
                     {"Pe", Field3D{1.0}},
                     {"Nd+", Field3D{0.5}},
                     {"Nhe++", Field3D{0.25}},
                     {"NVd+", Field3D{0.0}},
                     {"NVhe++", Field3D{0.0}},
                     {"NVe", Field3D{0.0}}});
    Options state{{"time", 0.0}, {"fastest_wave", Field3D{4.0}}};
    scheduler->transform(state);
    EXPECT_GT(max(abs(state["fields"]["DivJpar"].as<Field3D>()), true), 1e-4);
    const auto& fields = state["fields"];
    EXPECT_TRUE(IsFieldEqual(
        Field3D{fields["DivJpol"].as<Field3D>() + fields["DivJdia"].as<Field3D>()
                + fields["DivJpar"].as<Field3D>()},
        fields["ion_auxiliary_residual"].as<Field3D>(), "RGN_NOBNDRY", 1e-10));
    Options actual = solver.getTimeDerivs().copy();
    for (const auto* name : {"phi", "ion_chi", "DivJpol", "DivJpar", "ion_current_rhs",
                             "ion_auxiliary_residual"}) {
      actual[name] = state["fields"][name].as<Field3D>();
    }
    if (!reversed) {
      reference = actual.copy();
    } else {
      for (const auto& [name, value] : actual.getChildren()) {
        EXPECT_TRUE(IsFieldEqual(value.as<Field3D>(), reference[name].as<Field3D>(),
                                 "RGN_NOBNDRY", 0.0))
            << name;
      }
    }
  }
}

// Reynolds current: conservation, work, symmetry and continuum convergence.
TEST_F(EvolveVorticityIonEnergyTest, ReynoldsObeysGaussAndBoundaryWork) {
  using namespace bout::ion_energy;
  auto* coord = mesh->getCoordinates();
  coord->setJ(makeField<Coordinates::FieldMetric>(
      [](const auto& i) { return 1.2 + 0.05 * i.x(); }));
  coord->setContravariantMetricTensor(
      ContravariantMetricTensor{1.2, 1.0, 1.4, 0.0, 0.3, 0.0});
  Field3D phi = makeField<Field3D>(
      [](const Ind3D& i) { return sin(0.7 * i.x()) * cos(2 * PI * i.z() / nz); });
  Field3D psi = makeField<Field3D>([](const Ind3D& i) {
    return 1.0 + 0.1 * cos(0.8 * i.x()) * sin(2 * PI * i.z() / nz);
  });
  applyVorticityWallBoundary(phi, true);
  applyWallPressureBoundary(psi);
  const Field3D c = makeField<Field3D>(
      [](const Ind3D& i) { return 1.0 + 0.1 * cos(i.x() + 2 * PI * i.z() / nz); });
  const auto flux = reynoldsFaceFluxes(c, Div_a_Grad_perp_XZ(c, phi + psi), phi, psi);
  std::mt19937 generator(1729);
  std::uniform_real_distribution<BoutReal> distribution(0.1, 2.0);
  const Field3D weight =
      makeField<Field3D>([&](const Ind3D&) { return distribution(generator); });
  Field3D changed = copy(weight);
  for (const auto& i : changed.getRegion("RGN_ALL")) {
    if (i.x() < mesh->xstart || i.x() > mesh->xend) {
      changed[i] = 100 * distribution(generator);
    }
  }
  EXPECT_TRUE(IsFieldEqual(divergence(flux, &weight), divergence(flux, &changed),
                           "RGN_NOBNDRY", 0.0));
  BoutReal boundary_work = 0, weighted_outward = 0, signal = 0;
  for (int x : {mesh->xstart - 1, mesh->xend}) {
    const int interior = x == mesh->xend ? x : x + 1;
    const BoutReal sign = x == mesh->xend ? 1 : -1;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      BoutReal charge = 0;
      for (int z = 0; z < nz; ++z) {
        const auto F = flux.x(x, y, z);
        charge += F;
        signal += std::abs(F);
        boundary_work +=
            sign * F * 0.5
            * (phi(x, y, z) + psi(x, y, z) + phi(x + 1, y, z) + psi(x + 1, y, z));
        weighted_outward += sign * F * weight(interior, y, z);
      }
      EXPECT_TRUE(std::isfinite(charge));
    }
  }
  EXPECT_GT(signal, 1e-6);
  EXPECT_NEAR(integral(divergence(flux, &weight)), weighted_outward, 1e-12);
  EXPECT_NEAR(integral(faceWork(flux, phi + psi)),
              boundary_work - integral((phi + psi) * divergence(flux)), 1e-12);
  const Field3D complement = 1.0 - weight;
  EXPECT_LT(max(abs(divergence(flux, &weight) + divergence(flux, &complement)
                    - divergence(flux)),
                true),
            1e-13);
}

TEST_F(EvolveVorticityIonEnergyTest, ReynoldsMirrorSymmetry) {
  using namespace bout::ion_energy;
  auto* coord = mesh->getCoordinates();
  coord->setNon_uniform(false);
  const Field3D phi = makeField<Field3D>(
      [](const Ind3D& i) { return 0.2 * sin(0.4 * i.x()) * cos(2 * PI * i.z() / nz); });
  const Field3D psi = makeField<Field3D>([](const Ind3D& i) {
    return 1.0 + 0.1 * cos(0.3 * i.x()) * sin(2 * PI * i.z() / nz);
  });
  const Field3D vort = Div_a_Grad_perp_XZ(Field3D{1.0}, phi + psi);
  const auto reflect = [&](const Field3D& f) {
    return makeField<Field3D>(
        [&](const Ind3D& i) { return f(i.x(), i.y(), (nz - i.z()) % nz); });
  };
  const auto original = reynoldsFaceFluxes(Field3D{1.0}, vort, phi, psi);
  const auto mirrored =
      reynoldsFaceFluxes(Field3D{1.0}, -reflect(vort), -reflect(phi), -reflect(psi));
  for (const auto& i : phi.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(mirrored.x[i], -original.x(i.x(), i.y(), (nz - i.z()) % nz), 1e-12);
    EXPECT_NEAR(mirrored.z[i], original.z(i.x(), i.y(), (nz - i.z() - 1) % nz), 1e-12);
  }
}

// The analytic reference is generated from covariant derivatives with
// Christoffel symbols, independently of the discrete current.
template <int NX, int NZ>
class ReynoldsConvergenceMesh : public FakeMeshFixture_tmpl<NX, 1, NZ, false, 2> {
public:
  void TestBody() override {}

  BoutReal error() {
    using namespace bout::ion_energy;
    const BoutReal h = 1.0 / NZ;
    Options::root()["h"] = h;
    Options::root()["r"] = std::string{"1+h*(x-1.5)"};
    // Parsed option references retain constants; each refinement needs its h.
    FieldFactory::get()->cleanCache();
    auto* coord = mesh->getCoordinates();
    coord->setNon_uniform(false);
    coord->setDx(h);
    coord->setDz(2 * PI / NZ);
    const auto metric = [&](const char* expression) {
      return Coordinates::FieldMetric{
          FieldFactory::get()->create2D(expression, nullptr, mesh)};
    };
    coord->setJ(metric(reynolds_reference::J));
    coord->setBxy(metric("1/r"));
    coord->setContravariantMetricTensor(ContravariantMetricTensor{
        metric(reynolds_reference::g11), Coordinates::FieldMetric{1.0},
        metric(reynolds_reference::g33), Coordinates::FieldMetric{0.0},
        metric(reynolds_reference::g13), Coordinates::FieldMetric{0.0}});
    const auto field = [&](const char* expression) {
      return FieldFactory::get()->create3D(expression, nullptr, mesh);
    };
    const Field3D phi = field(reynolds_reference::phi);
    const Field3D psi = field(reynolds_reference::psi);
    const Field3D expected = field(reynolds_reference::expected);
    const Field3D actual = divergence(reynoldsFaceFluxes(
        field(reynolds_reference::c), field(reynolds_reference::omega), phi, psi));
    BoutReal sum = 0;
    int count = 0;
    for (const auto& i : expected.getRegion("RGN_NOBNDRY")) {
      if (i.x() >= mesh->xstart + 3 && i.x() <= mesh->xend - 3) {
        sum += abs(actual[i] - expected[i]);
        ++count;
      }
    }
    return sum / count;
  }
};

TEST(IonEnergyReynoldsConvergence, LimitedCurrentConvergesInShearedAnnulus) {
  const BoutReal coarse = ReynoldsConvergenceMesh<36, 32>{}.error();
  const BoutReal fine = ReynoldsConvergenceMesh<68, 64>{}.error();
  const BoutReal finest = ReynoldsConvergenceMesh<132, 128>{}.error();
  ASSERT_GT(finest, 0.0);
  EXPECT_GE(std::log2(coarse / fine), 1.5);
  EXPECT_GE(std::log2(fine / finest), 1.5);
}

// Sample prescribed face currents and independent cell states, then check the
// resulting particle, momentum and energy rates against their face balances.
TEST_F(EvolveVorticityIonEnergyTest, ConservativeTransportMatchesFaceBalances) {
  for (bool core : {true, false}) {
    static_cast<FakeMesh*>(mesh)->ix_separatrix = core ? 1000000 : 0;
    for (const auto* weights : {"central", "upwind"}) {
      for (const auto& [threshold, zero_density_guards] :
           {std::tuple{0.0, false}, std::tuple{1e-5, false}, std::tuple{0.02, false},
            std::tuple{0.0, true}, std::tuple{1e-5, true}, std::tuple{0.02, true}}) {
        SCOPED_TRACE(zero_density_guards);
        SCOPED_TRACE(std::string{weights} + "/" + std::to_string(threshold));
        FakeSolver solver;
        auto options = makeOptions();
        options["test"]["type"] = "evolve_vorticity_ion_energy";
        options["polarisation_drift"]["polarisation_density_threshold"] = threshold;
        options["polarisation_drift"]["polarisation_transport_weights"] = weights;
        PolarisationDrift component("polarisation_drift", options, &solver);
        component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
        auto state = makeState();
        Field3D rho{0.0}, thermal{0.0};
        for (const auto* name : {"d+", "he++"}) {
          auto& species = state["species"][name];
          const BoutReal mass = species["AA"].as<BoutReal>();
          const Field3D n = makeField<Field3D>([&](const Ind3D& i) {
            // Recovery only requires interior density. Reproduce unavailable
            // radial density and mass-density guards as in production runs.
            if (zero_density_guards && (i.x() < mesh->xstart || i.x() > mesh->xend)) {
              return 0.0;
            }
            const int x = std::clamp(i.x(), mesh->xstart, mesh->xend);
            return (mass == 2.0 ? 0.001 : 0.0004)
                   + 0.02 * SQ(x - mesh->xstart) * (1.0 + 0.2 * cos(TWOPI * i.z() / nz));
          });
          const Field3D t = makeField<Field3D>(
              [&](const Ind3D& i) { return 0.4 + 0.1 * sin(TWOPI * i.z() / nz); });
          const Field3D v = makeField<Field3D>(
              [&](const Ind3D& i) { return 0.2 * cos(TWOPI * i.z() / nz); });
          species["density"] = n;
          species["temperature"] = t;
          species["pressure"] = n * t;
          species["velocity"] = v;
          species["momentum"] = mass * n * v;
          rho += mass * n;
        }
        const Field3D rho_floor = floor(rho, 1.5e-7);
        for (const auto* name : {"d+", "he++"}) {
          const auto& species = state["species"][name];
          thermal +=
              species["AA"].as<BoutReal>() / species["charge"].as<BoutReal>() / rho_floor
              * (1.5 * species["pressure"].as<Field3D>()
                 + 0.5 * species["AA"].as<BoutReal>() * species["density"].as<Field3D>()
                       * SQ(species["velocity"].as<Field3D>()));
        }
        bout::ion_energy::XZFaceFluxes reynolds{
            makeField<Field3D>([&](const Ind3D& i) {
              return 0.03 * cos(0.6 * i.x() + TWOPI * i.z() / nz);
            }),
            makeField<Field3D>([&](const Ind3D& i) {
              return 0.02 * sin(0.4 * i.x() + TWOPI * i.z() / nz);
            })};
        auto& fields = state["fields"];
        fields["phi"] = Field3D{0.0};
        fields["ion_pressure_potential"] = Field3D{0.7};
        fields["vorticity"] = Field3D{0.0};
        fields["ion_boussinesq_coefficient"] = Coordinates::FieldMetric{1.5};
        fields["ion_mass_density"] = rho;
        fields["ion_reynolds_x"] = reynolds.x;
        fields["ion_reynolds_z"] = reynolds.z;
        fields["DivJReynolds"] = bout::ion_energy::divergence(reynolds);
        fields["DivJdia"] = -bout::ion_energy::divergence(reynolds);
        fields["ion_wall_rate"] = Field3D{0.0};
        component.transform(state);
        Options output{
            {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
        component.outputVars(output);
        const Field3D jx = output["polarisation_flux_x"].as<Field3D>();
        const Field3D jz = output["polarisation_flux_z"].as<Field3D>();
        EXPECT_TRUE(IsFieldEqual(jx, Field3D{-reynolds.x}, "RGN_NOY", 1e-14));
        EXPECT_TRUE(IsFieldEqual(jz, Field3D{-reynolds.z}, "RGN_NOBNDRY", 1e-14));
        const auto face = [&](const Field3D& weight, const Ind3D& left,
                              const Ind3D& right, BoutReal current, bool wall) {
          const auto donor = wall ? (left.x() < mesh->xstart ? right : left)
                                  : (current >= 0.0 ? left : right);
          const BoutReal r = rho[donor];
          const BoutReal limit =
              threshold == 0.0 ? 1.0
                               : r / (r + 1.5 * threshold * exp(-r / (1.5 * threshold)));
          const BoutReal w = wall || std::string{weights} == "upwind"
                                 ? weight[donor]
                                 : 0.5 * (weight[left] + weight[right]);
          return current * limit * w;
        };
        const auto expected = [&](const Field3D& weight, bool work = false) {
          Field3D rate{0.0};
          const auto* c = mesh->getCoordinates();
          for (const auto& i : rate.getRegion("RGN_NOBNDRY")) {
            BoutReal net = face(weight, i, i.xp(), jx[i], i.x() == mesh->xend)
                           - face(weight, i.xm(), i, jx[i.xm()], i.x() == mesh->xstart)
                           + face(weight, i, i.zp(), jz[i], false)
                           - face(weight, i.zm(), i, jz[i.zm()], false);
            if (work) {
              net += 0.7 * (jx[i] - jx[i.xm()] + jz[i] - jz[i.zm()]);
            }
            rate[i] = net / (c->J()[i] * c->dx()[i] * c->dy()[i] * c->dz()[i]);
          }
          return rate;
        };
        Field3D mismatch = copy(output["DivJpol"].as<Field3D>());
        for (const auto* name : {"d+", "he++"}) {
          const auto& species = state["species"][name];
          const BoutReal coefficient =
              species["AA"].as<BoutReal>() / species["charge"].as<BoutReal>();
          const Field3D weight =
              coefficient * species["density"].as<Field3D>() / rho_floor;
          const Field3D density_source =
              species["polarisation_density_source"].as<Field3D>();
          EXPECT_TRUE(IsFieldEqual(density_source, Field3D{-expected(weight)},
                                   "RGN_NOBNDRY", 1e-12));
          EXPECT_TRUE(IsFieldEqual(
              species["polarisation_momentum_source"].as<Field3D>(),
              Field3D{
                  -expected(coefficient * species["momentum"].as<Field3D>() / rho_floor)},
              "RGN_NOBNDRY", 1e-12));
          mismatch += species["charge"].as<BoutReal>() * density_source;
          BoutReal wall_total = 0.0;
          for (const auto* side : {"core", "pf", "outer"}) {
            const auto term = std::string{"balance_polarisation_drift_particles_"} + name
                              + "_radial_polarisation_" + side;
            ASSERT_TRUE(output.isSet(term));
            wall_total += output[term].as<BoutReal>();
            if (std::string{side} == (core ? "pf" : "core")) {
              EXPECT_EQ(output[term].as<BoutReal>(), 0.0);
            }
          }
          EXPECT_NEAR(wall_total, -integral(density_source), 1e-12);
          EXPECT_NEAR(
              wall_total,
              integral(
                  output[std::string{"particle_pol_wall_loss_"} + name].as<Field3D>()),
              1e-12);
        }
        EXPECT_TRUE(IsFieldEqual(output["DivEpol"].as<Field3D>(), expected(thermal, true),
                                 "RGN_NOBNDRY", 1e-12));
        const Field3D work = output["DivEpol_work"].as<Field3D>();
        const Field3D transported = output["DivEpol_transport"].as<Field3D>();
        EXPECT_TRUE(IsFieldEqual(work, Field3D{0.7 * output["DivJpol"].as<Field3D>()},
                                 "RGN_NOBNDRY", 1e-12));
        EXPECT_TRUE(IsFieldEqual(transported, expected(thermal), "RGN_NOBNDRY", 1e-12));
        EXPECT_TRUE(IsFieldEqual(output["DivEpol"].as<Field3D>(),
                                 Field3D{work + transported}, "RGN_NOBNDRY", 1e-12));
        EXPECT_TRUE(IsFieldEqual(output["DivEpol_phi_work"].as<Field3D>(), 0.0,
                                 "RGN_NOBNDRY", 1e-12));
        EXPECT_TRUE(IsFieldEqual(output["DivEpol_psi_work"].as<Field3D>(), work,
                                 "RGN_NOBNDRY", 1e-12));
        BoutReal wall_power = 0.0;
        for (const auto* side : {"core", "pf", "outer"}) {
          wall_power +=
              output[std::string{
                         "balance_polarisation_drift_ion_energy_radial_polarisation_"}
                     + side]
                  .as<BoutReal>();
        }
        EXPECT_NEAR(wall_power, integral(output["DivEpol"].as<Field3D>()), 1e-12);
        BoutReal diagnosed_wall_power = 0.0;
        const Field3D wall_weight =
            output["polarisation_wall_energy_weight"].as<Field3D>();
        for (int x : {mesh->xstart - 1, mesh->xend}) {
          for (int y = mesh->ystart; y <= mesh->yend; ++y) {
            for (int z = 0; z < nz; ++z) {
              diagnosed_wall_power +=
                  (x == mesh->xend ? 1.0 : -1.0) * jx(x, y, z) * wall_weight(x, y, z);
            }
          }
        }
        EXPECT_NEAR(diagnosed_wall_power, wall_power, 1e-12);
        EXPECT_TRUE(IsFieldEqual(output["polarisation_charge_mismatch"].as<Field3D>(),
                                 mismatch, "RGN_NOBNDRY", 1e-14));
        const BoutReal volume = integral(Field3D{1.0});
        EXPECT_NEAR(output["polarisation_charge_mismatch_l2"].as<BoutReal>(),
                    sqrt(integral(SQ(mismatch)) / volume), 1e-14);
        EXPECT_NEAR(output["polarisation_charge_mismatch_linf"].as<BoutReal>(),
                    max(abs(mismatch), true), 1e-14);
        if (threshold < 1e-4) {
          EXPECT_LT(output["polarisation_charge_mismatch_rel"].as<BoutReal>(), 1e-12);
          EXPECT_EQ(output["polarisation_limiter_volume_fraction"].as<BoutReal>(), 0.0);
        } else {
          EXPECT_GT(output["polarisation_charge_mismatch_rel"].as<BoutReal>(), 0.01);
          EXPECT_GT(output["polarisation_limiter_volume_fraction"].as<BoutReal>(), 0.0);
          EXPECT_LT(output["polarisation_limiter_volume_fraction"].as<BoutReal>(), 1.0);
        }
        for (const auto* name : {"d+", "he++"}) {
          const Field3D density = state["species"][name]["density"].as<Field3D>();
          for (const auto& i : density.getRegion("RGN_NOY")) {
            if (zero_density_guards && (i.x() < mesh->xstart || i.x() > mesh->xend)) {
              EXPECT_EQ(density[i], 0.0); // Transport must preserve density inputs.
            }
          }
        }
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest,
       CentralWallCompositionPreservesMidpointWorkAndTransport) {
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["type"] = "evolve_vorticity_ion_energy";
  options["polarisation_drift"]["polarisation_transport_weights"] = "central";
  PolarisationDrift component("polarisation_drift", options, &solver);
  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
  auto state = makeState();
  const auto radial_guards = [](const Ind3D& i) {
    return i.x() < mesh->xstart || i.x() > mesh->xend;
  };
  Field3D rho{0.0};
  for (const auto* name : {"d+", "he++"}) {
    auto& species = state["species"][name];
    const bool deuterium = std::string{name} == "d+";
    const Field3D density = makeField<Field3D>([&](const Ind3D& i) {
      return radial_guards(i) ? 0.0 : (deuterium ? 0.5 : 0.25);
    });
    const Field3D temperature = makeField<Field3D>([&](const Ind3D& i) {
      return (deuterium ? 0.8 : 1.2) + (radial_guards(i) ? 0.8 : 0.0);
    });
    const Field3D velocity = makeField<Field3D>([&](const Ind3D& i) {
      return (deuterium ? 0.2 : -0.1) + (radial_guards(i) ? 0.4 : 0.0);
    });
    const BoutReal mass = species["AA"].as<BoutReal>();
    species["density"] = density;
    species["pressure"] = density * temperature;
    species["temperature"] = temperature;
    species["velocity"] = velocity;
    species["momentum"] = mass * density * velocity;
    rho += mass * density;
  }
  // Pure wall currents: chi is zero because the supplied currents cancel.
  const Field3D current = makeField<Field3D>([](const Ind3D& i) {
    return i.x() == mesh->xstart - 1 ? -0.03 : (i.x() == mesh->xend ? 0.05 : 0.0);
  });
  const bout::ion_energy::XZFaceFluxes reynolds{-current, Field3D{0.0}};
  auto& fields = state["fields"];
  fields["phi"] =
      makeField<Field3D>([&](const Ind3D& i) { return radial_guards(i) ? 6.0 : 2.0; });
  fields["ion_pressure_potential"] =
      makeField<Field3D>([&](const Ind3D& i) { return radial_guards(i) ? 3.0 : 1.0; });
  fields["vorticity"] = Field3D{0.0};
  fields["ion_boussinesq_coefficient"] = Coordinates::FieldMetric{1.5};
  fields["ion_mass_density"] = rho;
  fields["ion_reynolds_x"] = reynolds.x;
  fields["ion_reynolds_z"] = reynolds.z;
  fields["DivJReynolds"] = bout::ion_energy::divergence(reynolds);
  fields["DivJdia"] = -bout::ion_energy::divergence(reynolds);
  fields["ion_wall_rate"] = Field3D{0.0};
  component.transform(state);
  Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
  component.outputVars(output);
  EXPECT_TRUE(IsFieldEqual(output["polarisation_charge_mismatch"].as<Field3D>(), 0.0,
                           "RGN_NOBNDRY", 1e-12));
  // Each ion carries half the mass fraction. Midpoint temperatures are 1.2
  // and 1.6; midpoint velocities are 0.4 and 0.1. The current work is 4 + 2.
  constexpr BoutReal work = 6.0;
  constexpr BoutReal thermal = 1.5;
  constexpr BoutReal kinetic = 0.085;
  const auto* coord = mesh->getCoordinates();
  for (int x : {mesh->xstart - 1, mesh->xend}) {
    const bool inner = x == mesh->xstart - 1;
    const int cell = inner ? x + 1 : x;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < nz; ++z) {
        const BoutReal volume = coord->J()(cell, y, z) * coord->dx()(cell, y, z)
                                * coord->dy()(cell, y, z) * coord->dz()(cell, y, z);
        const BoutReal outward_rate = (inner ? -1.0 : 1.0) * current(x, y, z) / volume;
        EXPECT_NEAR(output["polarisation_wall_work_weight"].as<Field3D>()(x, y, z), work,
                    1e-12);
        EXPECT_NEAR(output["polarisation_wall_thermal_weight"].as<Field3D>()(x, y, z),
                    thermal + kinetic, 1e-12);
        EXPECT_NEAR(output["polarisation_wall_energy_weight"].as<Field3D>()(x, y, z),
                    work + thermal + kinetic, 1e-12);
        EXPECT_NEAR(output["DivEpol"].as<Field3D>()(cell, y, z),
                    outward_rate * (work + thermal + kinetic), 1e-12);
        for (const auto* name : {"d+", "he++"}) {
          const auto& species = state["species"][name];
          const bool deuterium = std::string{name} == "d+";
          EXPECT_NEAR(species["polarisation_density_source"].as<Field3D>()(cell, y, z),
                      -outward_rate * (deuterium ? 0.5 : 0.25), 1e-12);
          EXPECT_NEAR(species["polarisation_momentum_source"].as<Field3D>()(cell, y, z),
                      -outward_rate * (deuterium ? 0.4 : 0.1), 1e-12);
        }
      }
    }
  }
}

TEST_F(EvolveVorticityIonEnergyTest, ConservativeDiagnosticsAreOptionalFields) {
  for (bool diagnose : {false, true}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["diagnose"].force(diagnose);
    options["polarisation_drift"]["polarisation_density_threshold"] = 3.0;
    IonEnergyTestSystem component("test", options, &solver);
    declareSpecies(component);
    solver.setState({{"Vort", Field3D{0.0}}, {"Eion", Field3D{3.0}}});
    auto state = makeState();
    component.transform(state);
    component.finally(state);
    const auto output = diagnostics(component);
    for (const auto* name :
         {"polarisation_charge_mismatch_l2", "polarisation_charge_mismatch_linf",
          "polarisation_charge_mismatch_rel", "polarisation_limiter_volume_fraction"}) {
      ASSERT_TRUE(output.isSet(name));
      EXPECT_TRUE(std::isfinite(output[name].as<BoutReal>()));
    }
    EXPECT_EQ(output.isSet("polarisation_charge_mismatch"), diagnose);
    for (const auto* name :
         {"DivEpol_work", "DivEpol_transport", "DivEpol_phi_work", "DivEpol_psi_work"}) {
      EXPECT_EQ(output.isSet(name), diagnose);
    }
    EXPECT_EQ(output["polarisation_limiter_volume_fraction"].as<BoutReal>(), 1.0);
    EXPECT_EQ(output["polarisation_charge_mismatch_rel"].as<BoutReal>(), 0.0);
  }
}

TEST_F(IonEnergyParallelTest, PoloidalParticleWeightsUseCellLimiter) {
  mesh->getCoordinates()->setContravariantMetricTensor(
      ContravariantMetricTensor{1.0, 1.0, 1.0, 0.0, 0.0, 0.2});
  static_cast<FakeMesh*>(mesh)->copy_periodic_halos = true;
  const auto run = [&](BoutReal threshold, bool thermal) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["type"] = "evolve_vorticity_ion_energy";
    options["test"]["poloidal_flows"] = true;
    options["polarisation_drift"]["polarisation_density_threshold"] = threshold;
    PolarisationDrift component("polarisation_drift", options, &solver);
    component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
    auto state = makeState();
    for (const auto* name : {"d+", "he++"}) {
      auto& species = state["species"][name];
      species["pressure"] =
          thermal ? 0.2 * species["density"].as<Field3D>() : Field3D{0.0};
      species["temperature"] = Field3D{thermal ? 0.2 : 0.0};
    }
    auto& fields = state["fields"];
    fields["phi"] = makeField<Field3D>([&](const Ind3D& i) {
      return 0.1 * sin(0.4 * i.x()) * sin(TWOPI * (i.y() - mesh->ystart) / 3)
             * cos(TWOPI * i.z() / nz);
    });
    fields["ion_pressure_potential"] = Field3D{0.7};
    fields["vorticity"] = makeField<Field3D>([&](const Ind3D& i) {
      return 0.1 * cos(0.3 * i.x()) * cos(TWOPI * (i.y() - mesh->ystart) / 3)
             * sin(TWOPI * i.z() / nz);
    });
    fields["ion_boussinesq_coefficient"] = Coordinates::FieldMetric{1.5};
    fields["ion_mass_density"] = Field3D{2.0};
    fields["ion_reynolds_x"] = Field3D{0.0};
    fields["ion_reynolds_z"] = Field3D{0.0};
    fields["DivJReynolds"] = Field3D{0.0};
    fields["DivJdia"] = Field3D{0.0};
    fields["ion_wall_rate"] = Field3D{0.0};
    component.transform(state);
    return state;
  };
  const auto full = run(0.0, true);
  const auto limited = run(3.0, true);
  const auto work = run(3.0, false);
  const BoutReal scale = 2.0 / (2.0 + 4.5 * exp(-2.0 / 4.5));
  for (const auto* name : {"d+", "he++"}) {
    const Field3D full_source =
        full["species"][name]["polarisation_density_source"].as<Field3D>();
    EXPECT_GT(max(abs(full_source), true), 1e-8);
    EXPECT_TRUE(IsFieldEqual(
        limited["species"][name]["polarisation_density_source"].as<Field3D>(),
        Field3D{scale * full_source}, "RGN_NOBNDRY", 1e-12));
  }
  EXPECT_TRUE(IsFieldEqual(limited["fields"]["DivJpol"].as<Field3D>(),
                           full["fields"]["DivJpol"].as<Field3D>(), "RGN_NOBNDRY",
                           1e-12));
  const Field3D work_rate =
      work["fields"]["ion_polarisation_energy_divergence"].as<Field3D>();
  const Field3D transported =
      full["fields"]["ion_polarisation_energy_divergence"].as<Field3D>() - work_rate;
  EXPECT_TRUE(
      IsFieldEqual(limited["fields"]["ion_polarisation_energy_divergence"].as<Field3D>(),
                   Field3D{work_rate + scale * transported}, "RGN_NOBNDRY", 1e-12));
}

TEST_F(EvolveVorticityIonEnergyTest, NonpositiveDensityStopsParticleFluxButRetainsWork) {
  for (BoutReal density : {0.0, -0.001}) {
    FakeSolver solver;
    auto options = makeOptions();
    options["test"]["type"] = "evolve_vorticity_ion_energy";
    options["polarisation_drift"]["polarisation_density_threshold"] = 0.02;
    PolarisationDrift component("polarisation_drift", options, &solver);
    component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
    auto state = makeState();
    for (const auto* name : {"d+", "he++"}) {
      auto& species = state["species"][name];
      species["density"].force(Field3D{density});
      species["pressure"] = Field3D{0.0};
      species["temperature"] = Field3D{0.0};
    }
    const bout::ion_energy::XZFaceFluxes reynolds{
        makeField<Field3D>([](const Ind3D& i) { return 0.01 * i.x(); }), Field3D{0.0}};
    auto& fields = state["fields"];
    fields["phi"] = Field3D{0.7};
    fields["ion_pressure_potential"] = Field3D{0.0};
    fields["vorticity"] = Field3D{0.0};
    fields["ion_boussinesq_coefficient"] = Coordinates::FieldMetric{1.5};
    fields["ion_mass_density"] = Field3D{6.0 * density};
    fields["ion_reynolds_x"] = reynolds.x;
    fields["ion_reynolds_z"] = reynolds.z;
    fields["DivJReynolds"] = bout::ion_energy::divergence(reynolds);
    fields["DivJdia"] = -bout::ion_energy::divergence(reynolds);
    fields["ion_wall_rate"] = Field3D{0.0};
    component.transform(state);
    for (const auto* name : {"d+", "he++"}) {
      EXPECT_TRUE(IsFieldEqual(
          state["species"][name]["polarisation_density_source"].as<Field3D>(), 0.0,
          "RGN_NOBNDRY"));
    }
    const Field3D current = fields["DivJpol"].as<Field3D>();
    EXPECT_GT(max(abs(current), true), 1e-8);
    EXPECT_TRUE(IsFieldEqual(fields["ion_polarisation_energy_divergence"].as<Field3D>(),
                             Field3D{0.7 * current}, "RGN_NOBNDRY", 1e-12));
  }
}

TEST_F(EvolveVorticityIonEnergyTest, DivergenceFreeCurrentReportsNonzeroChargeMismatch) {
  FakeSolver solver;
  auto options = makeOptions();
  options["test"]["type"] = "evolve_vorticity_ion_energy";
  options["polarisation_drift"]["polarisation_density_threshold"] = 0.02;
  PolarisationDrift component("polarisation_drift", options, &solver);
  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+", "he++"}, {}));
  auto state = makeState();
  const Field3D density = makeField<Field3D>([](const Ind3D& i) {
    const int x = std::clamp(i.x(), mesh->xstart, mesh->xend);
    return 0.001 + 0.1 * (x - mesh->xstart);
  });
  for (const auto* name : {"d+", "he++"}) {
    auto& species = state["species"][name];
    species["density"].force(density);
    species["pressure"] = Field3D{0.0};
    species["temperature"] = Field3D{0.0};
  }
  auto& fields = state["fields"];
  fields["phi"] = Field3D{0.7};
  fields["ion_pressure_potential"] = Field3D{0.0};
  fields["vorticity"] = Field3D{0.0};
  fields["ion_boussinesq_coefficient"] = Coordinates::FieldMetric{1.5};
  fields["ion_mass_density"] = 6.0 * density;
  fields["ion_reynolds_x"] = Field3D{0.01};
  fields["ion_reynolds_z"] = Field3D{0.0};
  fields["DivJReynolds"] = Field3D{0.0};
  fields["DivJdia"] = Field3D{0.0};
  fields["ion_wall_rate"] = Field3D{0.0};
  component.transform(state);
  Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
  component.outputVars(output);
  EXPECT_TRUE(IsFieldEqual(output["DivJpol"].as<Field3D>(), 0.0, "RGN_NOBNDRY"));
  EXPECT_GT(output["polarisation_charge_mismatch_l2"].as<BoutReal>(), 1e-5);
  EXPECT_EQ(output["polarisation_charge_mismatch_rel"].as<BoutReal>(),
            std::numeric_limits<BoutReal>::infinity());
}
