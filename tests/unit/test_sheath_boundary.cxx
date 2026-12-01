#include "gtest/gtest.h"
#include <cmath>

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/output.hxx>
#include <bout/region.hxx>

#include "../../include/sheath_boundary.hxx"

#include <algorithm>
#include <cmath>

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

#include <bout/constants.hxx>
#include <bout/field_factory.hxx> // For generating functions

// Reuse the "standard" fixture for FakeMesh
using SheathBoundaryTest = FakeMeshFixture;

TEST_F(SheathBoundaryTest, DontSetPotential) {
  Options options;
  options["units"]["eV"] = 1.0; // Voltage normalisation

  SheathBoundary component("test", options, nullptr);

  Field3D N = FieldFactory::get()->create3D("1 + y", &options, mesh);
  const BoutReal Te = 2.0;
  const BoutReal Ti = 3.0;
  const BoutReal Zi = 1.1;
  const BoutReal si = 0.5;

  Options state{{"species",
                 {// Electrons
                  {"e", {{"density", N}, {"temperature", Te}, {"velocity", 0.0}}},
                  // Ion species
                  {"h+",
                   {{"density", si * N},
                    {"temperature", Ti},
                    {"AA", 1.0},
                    {"charge", Zi},
                    {"velocity", 0.0}}}}}};

  component.declareAllSpecies({"e", "h+"});
  component.transform(state);

  // Should have calculated, but not set potential
  ASSERT_FALSE(state["fields"].isSet("phi"));
}

TEST_F(SheathBoundaryTest, CalculatePotential) {
  Options options{{"test", {{"always_set_phi", true}}}};
  options["units"]["eV"] = 1.0; // Voltage normalisation

  SheathBoundary component("test", options, nullptr);

  Field3D N = FieldFactory::get()->create3D("1 + y", &options, mesh);
  const BoutReal Te = 2.0;
  const BoutReal Ti = 3.0;
  const BoutReal Zi = 1.1;
  const BoutReal si = 0.5;

  Options state{{"species",
                 {// Electrons
                  {"e", {{"density", N}, {"temperature", Te}, {"velocity", 0.0}}},
                  // Ion species
                  {"h+",
                   {{"density", si * N},
                    {"temperature", Ti},
                    {"AA", 1.0},
                    {"charge", Zi},
                    {"velocity", 0.0}}}}}};

  component.declareAllSpecies({"e", "h+"});
  component.transform(state);

  // Should have calculated, but not set potential
  ASSERT_TRUE(state["fields"].isSet("phi"));

  // Calculate the expected value of phi
  const BoutReal adiabatic = 5. / 3;
  BoutReal Vzi = sqrt((adiabatic * Ti) + (Zi * Te));
  BoutReal phi_ref = Te * log(sqrt(Te * SI::Mp / SI::Me / TWOPI) / (si * Zi * Vzi));

  output.write("TEST: {:e} {:e} {:e}\n", Te, si * Zi * Vzi, phi_ref);
  output.write("ION: {:e} {:e} {:e}\n", adiabatic * Ti, Zi * Te * si / (si + 1), Vzi);

  Field3D phi = state["fields"]["phi"];

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      ASSERT_DOUBLE_EQ(phi_ref, phi(r.ind, mesh->yend, jz));
    }
  }
}

TEST_F(SheathBoundaryTest, CalculatePotentialIonSEE) {
  // Same setup as CalculatePotential, but enable ion-induced secondary electron emission
  // and check that the floating potential decreases.

  Field3D N = FieldFactory::get()->create3D("1 + y", &Options::root(), mesh);
  const BoutReal Te = 2.0;
  const BoutReal Ti = 3.0;
  const BoutReal Zi = 1.1;
  const BoutReal si = 0.5;

  Options state{{"species",
                 {// Electrons
                  {"e", {{"density", N}, {"temperature", Te}, {"velocity", 0.0}}},
                  // Ion species
                  {"h+",
                   {{"density", si * N},
                    {"temperature", Ti},
                    {"AA", 1.0},
                    {"charge", Zi},
                    {"velocity", 0.0}}}}}};

  Options state_iee = state.copy();

  // Baseline: no ion-induced SEE
  {
    Options options{{"test", {{"always_set_phi", true}}}};
    options["units"]["eV"] = 1.0; // Voltage normalisation

    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    component.transform(state);
  }

  // With ion-induced SEE: use low thresholds so the yield is non-zero in this unit test
  {
    Options options{{"test",
                     {{"always_set_phi", true},
                      {"ion_ee_gamma_max", 0.5},
                      {"ion_ee_E_th", 0.1},
                      {"ion_ee_E_max", 10.0},
                      {"ion_ee_p", 1.0}}}};
    options["units"]["eV"] = 1.0; // Voltage normalisation

    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    component.transform(state_iee);
  }

  const Field3D phi0 = state["fields"]["phi"];
  const Field3D phi1 = state_iee["fields"]["phi"];

  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      ASSERT_LT(phi1(r.ind, mesh->yend, jz), phi0(r.ind, mesh->yend, jz));
    }
  }
}

TEST_F(SheathBoundaryTest, PotentialChangeSymmetricOnYBoundaries) {
  // Use a y-symmetric density (no y dependence) and vary Te/Ti over x and z.
  // With symmetric input, the ion-SEE-induced change in floating potential should be
  // identical at both y boundaries.

  Options field_options;
  Field3D N = FieldFactory::get()->create3D("1 + x", &field_options, mesh);
  Field3D Te =
      FieldFactory::get()->create3D("2.0 * (1 + 0.5*sin(z)*x)", &field_options, mesh);
  Field3D Ti =
      FieldFactory::get()->create3D("3.0 * (1 + 0.25*cos(z)*x)", &field_options, mesh);

  const BoutReal Zi = 1.1;
  const BoutReal si = 0.5;

  Options state{{"species",
                 {// Electrons
                  {"e", {{"density", N}, {"temperature", Te}, {"velocity", 0.0}}},
                  // Ion species
                  {"h+",
                   {{"density", si * N},
                    {"temperature", Ti},
                    {"AA", 1.0},
                    {"charge", Zi},
                    {"velocity", 0.0}}}}}};

  Options state_iee = state.copy();

  // Baseline: no ion-induced SEE
  {
    Options options{{"test", {{"always_set_phi", true}}}};
    options["units"]["eV"] = 1.0; // Voltage normalisation

    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    component.transform(state);
  }

  // With ion-induced SEE: use low thresholds so the yield is non-zero.
  {
    Options options{{"test",
                     {{"always_set_phi", true},
                      {"ion_ee_gamma_max", 0.5},
                      {"ion_ee_E_th", 0.1},
                      {"ion_ee_E_max", 10.0},
                      {"ion_ee_p", 1.0}}}};
    options["units"]["eV"] = 1.0; // Voltage normalisation

    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    component.transform(state_iee);
  }

  const Field3D phi0 = state["fields"]["phi"];
  const Field3D phi1 = state_iee["fields"]["phi"];

  for (int ix = mesh->xstart; ix <= mesh->xend; ++ix) {
    for (int kz = mesh->zstart; kz <= mesh->zend; ++kz) {
      const BoutReal dphi_lower = phi1(ix, mesh->ystart, kz) - phi0(ix, mesh->ystart, kz);
      const BoutReal dphi_upper = phi1(ix, mesh->yend, kz) - phi0(ix, mesh->yend, kz);
      ASSERT_NEAR(dphi_lower, dphi_upper, 1e-10);
    }
  }
}

TEST_F(SheathBoundaryTest, IonSEE) {
  // Test ion-induced secondary electron emission

  const BoutReal Ne = 0.4;
  const BoutReal Te = 2.0;
  const BoutReal Ti = 3.0;
  const BoutReal Zi = 1.1;
  const BoutReal si = 0.5;
  const BoutReal phi = 4.0;

  // Prepare a state and a copy
  Options state{{"fields", {{"phi", phi}}},
                {"species",
                 {// Electrons
                  {"e", {{"density", Ne}, {"temperature", Te}, {"velocity", 0.0}}},
                  // Ion species
                  {"h+",
                   {{"density", si * Ne},
                    {"temperature", Ti},
                    {"AA", 1.0},
                    {"charge", Zi},
                    {"velocity", 0.0}}}}}};
  Options state2 = state.copy();

  {
    // Run without ion-induced secondary electron emission
    Options options;
    options["units"]["eV"] = 1.0; // Voltage normalisation

    SheathBoundary component("test", options, nullptr);

    component.declareAllSpecies({"e", "h+"});
    component.transform(state);

    // Check that the velocity of both species is antisymmetric and non-zero
    const auto Ve = state["species"]["e"]["velocity"].as<Field3D>();
    const auto Vi = state["species"]["h+"]["velocity"].as<Field3D>();

    for (int ix = mesh->xstart; ix <= mesh->xend; ++ix) {
      for (int kz = mesh->zstart; kz <= mesh->zend; ++kz) {
        ASSERT_DOUBLE_EQ(Ve(ix, mesh->ystart - 1, kz), -Ve(ix, mesh->yend + 1, kz));
        ASSERT_DOUBLE_EQ(Vi(ix, mesh->ystart - 1, kz), -Vi(ix, mesh->yend + 1, kz));
      }
    }
  }

  {
    // Enable ion-induced secondary electron emission
    Options options;
    options["units"]["eV"] = 1.0; // Voltage normalisation
    options["test"] = {{"ion_ee_gamma_max", 0.5}};

    SheathBoundary component("test", options, nullptr);

    component.declareAllSpecies({"e", "h+"});
    component.transform(state2);

    // Check that the velocity of both species is antisymmetric and non-zero
    const auto Ve = state2["species"]["e"]["velocity"].as<Field3D>();
    const auto Vi = state2["species"]["h+"]["velocity"].as<Field3D>();

    for (int ix = mesh->xstart; ix <= mesh->xend; ++ix) {
      for (int kz = mesh->zstart; kz <= mesh->zend; ++kz) {
        ASSERT_DOUBLE_EQ(Ve(ix, mesh->ystart - 1, kz), -Ve(ix, mesh->yend + 1, kz));
        ASSERT_DOUBLE_EQ(Vi(ix, mesh->ystart - 1, kz), -Vi(ix, mesh->yend + 1, kz));
      }
    }
  }

  // Check that the ion velocity is unchanged by IEE
  const auto Vi1 = state["species"]["h+"]["velocity"].as<Field3D>();
  const auto Vi2 = state2["species"]["h+"]["velocity"].as<Field3D>();
  for (int ix = mesh->xstart; ix <= mesh->xend; ++ix) {
    for (int kz = mesh->zstart; kz <= mesh->zend; ++kz) {
      ASSERT_DOUBLE_EQ(Vi1(ix, mesh->ystart - 1, kz), Vi2(ix, mesh->ystart - 1, kz));
      ASSERT_DOUBLE_EQ(Vi1(ix, mesh->yend + 1, kz), Vi2(ix, mesh->yend + 1, kz));
    }
  }

  // Check that electron velocity changes so that some electrons are coming into the domain
  const auto Ve1 = state["species"]["e"]["velocity"].as<Field3D>();
  const auto Ve2 = state2["species"]["e"]["velocity"].as<Field3D>();
  for (int ix = mesh->xstart; ix <= mesh->xend; ++ix) {
    for (int kz = mesh->zstart; kz <= mesh->zend; ++kz) {
      ASSERT_GT(Ve2(ix, mesh->ystart - 1, kz), Ve1(ix, mesh->ystart - 1, kz));
      ASSERT_LT(Ve2(ix, mesh->yend + 1, kz), Ve1(ix, mesh->yend + 1, kz));
    }
  }
}

TEST_F(SheathBoundaryTest, IonSEEYieldFunction) {
  Options options;
  options["units"]["eV"] = 1.0; // Voltage normalisation

  // Disabled by default (ion_ee_gamma_max < 0)
  {
    SheathBoundary component("test", options, nullptr);
    ASSERT_DOUBLE_EQ(component.ionSecondaryElectronEmissionGamma(100.0), 0.0);
  }

  // Enabled: check value at E_i = E_max where the model reduces to smooth_turn_on * gamma_max
  {
    options["test"] = {{"ion_ee_gamma_max", 0.5},
                       {"ion_ee_E_th", 50.0},
                       {"ion_ee_E_max", 5e3},
                       {"ion_ee_p", 1.0}};

    SheathBoundary component("test", options, nullptr);

    const BoutReal Ei = 5e3;
    const BoutReal smooth = 0.5 * (1. + std::tanh((Ei - 50.0) / (0.3 * 50.0)));
    const BoutReal expected = smooth * 0.5;

    ASSERT_DOUBLE_EQ(component.ionSecondaryElectronEmissionGamma(Ei), expected);
  }
}

TEST_F(SheathBoundaryTest, SheathVelocitySharp) {
  Options options;
  options["units"]["eV"] = 1.0;

  // Default bohm_smoothing = 0: sharp max/min
  SheathBoundary component("test", options, nullptr);
  const BoutReal C_i = 2.0;

  // Subsonic towards the wall: clamped to the sound speed
  EXPECT_DOUBLE_EQ(component.upperSheathVelocity(C_i, 1.0), C_i);
  EXPECT_DOUBLE_EQ(component.lowerSheathVelocity(C_i, -1.0), -C_i);

  // Supersonic towards the wall: end-cell velocity kept
  EXPECT_DOUBLE_EQ(component.upperSheathVelocity(C_i, 3.0), 3.0);
  EXPECT_DOUBLE_EQ(component.lowerSheathVelocity(C_i, -3.0), -3.0);

  // Flow away from the wall: clamped to the sound speed towards the wall
  EXPECT_DOUBLE_EQ(component.upperSheathVelocity(C_i, -5.0), C_i);
  EXPECT_DOUBLE_EQ(component.lowerSheathVelocity(C_i, 5.0), -C_i);
}

TEST_F(SheathBoundaryTest, SheathVelocitySmoothValues) {
  Options options{{"test", {{"bohm_smoothing", 0.2}}}};
  options["units"]["eV"] = 1.0;

  SheathBoundary component("test", options, nullptr);
  const BoutReal C_i = 2.0;
  const BoutReal w = 0.2 * C_i;

  // At V = C_i the smooth maximum is raised by w / 2 above C_i
  EXPECT_DOUBLE_EQ(component.upperSheathVelocity(C_i, C_i), C_i + 0.5 * w);
  EXPECT_DOUBLE_EQ(component.lowerSheathVelocity(C_i, -C_i), -(C_i + 0.5 * w));

  // Closed form (C_i + u + sqrt((C_i - u)^2 + w^2)) / 2 at an arbitrary point
  const BoutReal V = 2.7;
  const BoutReal expected = 0.5 * (C_i + V + std::sqrt(SQ(C_i - V) + SQ(w)));
  EXPECT_DOUBLE_EQ(component.upperSheathVelocity(C_i, V), expected);
}

TEST_F(SheathBoundaryTest, SheathVelocitySmoothProperties) {
  Options options{{"test", {{"bohm_smoothing", 0.1}}}};
  options["units"]["eV"] = 1.0;

  SheathBoundary component("test", options, nullptr);
  const BoutReal C_i = 1.5;

  for (BoutReal V : {-10.0, -2.0, -1.5, -0.3, 0.0, 0.3, 1.5, 2.0, 10.0}) {
    const BoutReal upper = component.upperSheathVelocity(C_i, V);
    const BoutReal lower = component.lowerSheathVelocity(C_i, V);

    // Never below the sharp Bohm condition
    EXPECT_GE(upper, std::max(C_i, V)) << "V = " << V;
    EXPECT_LE(lower, std::min(-C_i, V)) << "V = " << V;

    // Lower boundary is the mirror image of the upper boundary
    EXPECT_DOUBLE_EQ(lower, -component.upperSheathVelocity(C_i, -V)) << "V = " << V;
  }

  // Far from V = C_i the smooth form approaches the sharp one
  EXPECT_NEAR(component.upperSheathVelocity(C_i, 100.0), 100.0, 1e-4);
  EXPECT_NEAR(component.upperSheathVelocity(C_i, -100.0), C_i, 1e-4);
}

TEST_F(SheathBoundaryTest, NegativeBohmSmoothingThrows) {
  Options options{{"test", {{"bohm_smoothing", -0.1}}}};
  options["units"]["eV"] = 1.0;

  EXPECT_THROW(SheathBoundary("test", options, nullptr), BoutException);
}

TEST(SheathDropTest, ValuesSlopesAndMonotonicity) {
  for (BoutReal width : {0.5, 1.0, 2.0}) {
    for (BoutReal slope : {0.0, 0.03}) {
      const auto drop = [&](BoutReal x) {
        return bout::sheath::effectiveDrop(x, width, slope);
      };
      EXPECT_NEAR(drop(0), (1 - slope) * width * std::log(2.0), 1e-14);
      EXPECT_NEAR(drop(10 * width), 10 * width, 5e-5 * width);
      EXPECT_NEAR(drop(-10 * width), -10 * width * slope, 5e-5 * width);
      const BoutReal h = 1e-5 * width;
      for (BoutReal x : {-10 * width, 0.0, 10 * width}) {
        const BoutReal derivative = (drop(x + h) - drop(x - h)) / (2 * h);
        EXPECT_NEAR(derivative, slope + (1 - slope) / (1 + std::exp(-x / width)), 1e-9);
      }
      EXPECT_NEAR((drop(h) - drop(0)) / h, (drop(0) - drop(-h)) / h, 3e-6);
      for (int k = -100; k < 100; ++k) {
        EXPECT_LE(drop(k * width / 10), drop((k + 1) * width / 10));
      }
      EXPECT_TRUE(std::isfinite(drop(1e300)));
      EXPECT_TRUE(std::isfinite(drop(-1e300)));
    }
  }
  EXPECT_DOUBLE_EQ(bout::sheath::effectiveDrop(-1.0, 0.0, 0.03), 0.0);
}

TEST_F(SheathBoundaryTest, InvalidRolloverOptions) {
  for (const auto& pair :
       {std::pair{"potential_rollover_width", -1.0},
        std::pair{"potential_rollover_width", static_cast<BoutReal>(INFINITY)},
        std::pair{"potential_rollover_slope", -0.1},
        std::pair{"potential_rollover_slope", 1.0},
        std::pair{"potential_rollover_slope", static_cast<BoutReal>(NAN)}}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"][pair.first] = pair.second;
    EXPECT_THROW(SheathBoundary("test", options, nullptr), BoutException);
  }
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["floor_potential"] = false;
  options["test"]["potential_rollover_width"] = 1.0;
  EXPECT_THROW(SheathBoundary("test", options, nullptr), BoutException);
}

using SheathRolloverTest = FakeMeshFixture_tmpl<10, 5, 7>;

TEST_F(SheathRolloverTest, RolloverTargetFluxAndPower) {
  const BoutReal mass = SI::Me / SI::Mp;
  BoutReal previous_current = 0;
  for (BoutReal bias : {0.05, 0.15, 0.25}) {
    Options options;
    options["units"]["eV"] = 1.0;
    options["test"]["wall_potential"] = std::to_string(bias) + "*cos(2*pi*x)";
    options["test"]["potential_rollover_width"] = 1.0;
    options["test"]["potential_rollover_slope"] = 0.03;
    options["test"]["diagnose"] = true;
    options["test"]["secondary_electron_coef"] = 0.1;
    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    Options state{
        {"fields", {{"phi", 0.0}}},
        {"species",
         {{"e",
           {{"density", 1.0}, {"temperature", 1.0}, {"AA", mass}, {"velocity", 0.0}}},
          {"h+",
           {{"density", 1.0},
            {"temperature", 1.0},
            {"AA", 1.0},
            {"charge", 1.0},
            {"velocity", 0.0}}}}}};
    component.transform(state);
    Options output{{"rho_s0", 1.0}, {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}};
    component.outputVars(output);
    const Field3D x = output["test_target_x"].as<Field3D>();
    const Field3D eff = output["test_target_x_eff"].as<Field3D>();
    const Field3D area = output["test_target_area"].as<Field3D>();
    const Field3D velocity = state["species"]["e"]["velocity"].as<Field3D>();
    BoutReal expected_power = 0.0, expected_current = 0.0;
    for (bool lower : {true, false}) {
      for (RangeIterator r = lower ? mesh->iterateBndryLowerY()
                                   : mesh->iterateBndryUpperY();
           !r.isDone(); r++) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const auto i = indexAt(x, r.ind, lower ? mesh->ystart : mesh->yend, z);
          const auto g = lower ? i.ym() : i.yp();
          const BoutReal flux = 0.9 * std::sqrt(1 / (TWOPI * mass)) * std::exp(-eff[i]);
          EXPECT_NEAR(0.5 * (velocity[i] + velocity[g]), lower ? -flux : flux, 1e-12);
          EXPECT_NEAR(eff[i], bout::sheath::effectiveDrop(x[i], 1.0, 0.03), 1e-14);
          expected_current += flux * area[i];
          expected_power += (2 / 0.9 + eff[i]) * flux * area[i];
        }
      }
    }
    EXPECT_NEAR(output["test_target_electron_current"].as<BoutReal>() / SI::qe,
                expected_current, 1e-10);
    EXPECT_NEAR(output["test_target_electron_power"].as<BoutReal>() / SI::qe,
                expected_power, 1e-10);
    EXPECT_GT(output["test_target_saturation_fraction"].as<BoutReal>(), 0.0);
    // On the negative-drop portion, increasing positive bias increases flux.
    const auto i = indexAt(x, mesh->xstart, mesh->ystart, mesh->zstart);
    const BoutReal current = std::exp(-eff[i]);
    EXPECT_GT(current, previous_current);
    previous_current = current;
  }
}

TEST_F(SheathBoundaryTest, WidthZeroRetainsLegacyOutput) {
  Options initial{{"fields", {{"phi", -0.2}}},
                  {"species",
                   {{"e", {{"density", 1.0}, {"temperature", 1.0}, {"velocity", 0.0}}},
                    {"h+",
                     {{"density", 1.0},
                      {"temperature", 1.0},
                      {"AA", 1.0},
                      {"charge", 1.0},
                      {"velocity", 0.0}}}}}};
  std::vector<Options> states;
  for (bool explicit_zero : {false, true}) {
    Options options;
    options["units"]["eV"] = 1.0;
    if (explicit_zero) {
      options["test"]["potential_rollover_width"] = 0.0;
      options["test"]["potential_rollover_slope"] = 0.03;
    }
    auto state = initial.copy();
    SheathBoundary component("test", options, nullptr);
    component.declareAllSpecies({"e", "h+"});
    component.transform(state);
    Options output{{"rho_s0", 1.0}, {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}};
    component.outputVars(output);
    EXPECT_TRUE(output.isSet("test_target_electron_current"));
    EXPECT_FALSE(output.isSet("test_target_x"));
    states.push_back(std::move(state));
  }
  for (const auto* species : {"e", "h+"}) {
    for (const auto* field :
         {"density", "temperature", "pressure", "velocity", "energy_source"}) {
      const Field3D a = states[0]["species"][species][field].as<Field3D>();
      const Field3D b = states[1]["species"][species][field].as<Field3D>();
      for (const auto& i : a.getRegion("RGN_ALL")) {
        EXPECT_DOUBLE_EQ(a[i], b[i]);
      }
    }
  }
}

TEST_F(SheathBoundaryTest, FloatingRolloverBalancesCurrent) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["potential_rollover_width"] = 2.0;
  options["test"]["potential_rollover_slope"] = 0.03;
  options["test"]["always_set_phi"] = true;
  SheathBoundary component("test", options, nullptr);
  component.declareAllSpecies({"e", "h+"});
  Options state{{"species",
                 {{"e", {{"density", 1.0}, {"temperature", 1.0}, {"velocity", 0.0}}},
                  {"h+",
                   {{"density", 1.0},
                    {"temperature", 1.0},
                    {"AA", 1.0},
                    {"charge", 1.0},
                    {"velocity", 0.0}}}}}};
  component.transform(state);
  const Field3D ve = state["species"]["e"]["velocity"].as<Field3D>();
  const Field3D vi = state["species"]["h+"]["velocity"].as<Field3D>();
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      EXPECT_NEAR(ve(r.ind, mesh->yend + 1, z), vi(r.ind, mesh->yend + 1, z), 1e-12);
    }
  }
}

TEST_F(SheathBoundaryTest, RolloverIonEmissionAndClippedPowerDiagnostics) {
  Options options;
  options["units"]["eV"] = 1.0;
  options["test"]["potential_rollover_width"] = 1.0;
  options["test"]["potential_rollover_slope"] = 0.03;
  options["test"]["wall_potential"] = 3.0;
  options["test"]["ion_ee_gamma_max"] = 0.5;
  options["test"]["ion_ee_E_th"] = 0.1;
  options["test"]["ion_ee_E_max"] = 10.0;
  SheathBoundary component("test", options, nullptr);
  component.declareAllSpecies({"e", "h+"});
  const BoutReal mass = SI::Me / SI::Mp;
  Options state{
      {"fields", {{"phi", 0.0}}},
      {"species",
       {{"e", {{"density", 1.0}, {"temperature", 1.0}, {"AA", mass}, {"velocity", 0.0}}},
        {"h+",
         {{"density", 1.0},
          {"temperature", 1.0},
          {"AA", 1.0},
          {"charge", 1.0},
          {"velocity", 0.0}}}}}};
  component.transform(state);
  Options output{{"rho_s0", 1.0}, {"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}};
  component.outputVars(output);
  const BoutReal eff = bout::sheath::effectiveDrop(-3.0, 1.0, 0.03);
  const BoutReal incident = sqrt(1 / (TWOPI * mass)) * exp(-eff);
  const BoutReal ion_speed = sqrt(5.0 / 3 + 1);
  const BoutReal yield =
      component.ionSecondaryElectronEmissionGamma(0.5 * (1 + SQ(ion_speed)) + eff);
  const BoutReal outgoing = incident - yield * ion_speed;
  const Field3D ve = state["species"]["e"]["velocity"].as<Field3D>();
  BoutReal area = 0.0;
  for (bool lower : {true, false}) {
    for (RangeIterator r = lower ? mesh->iterateBndryLowerY()
                                 : mesh->iterateBndryUpperY();
         !r.isDone(); r++) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        const auto i = indexAt(ve, r.ind, lower ? mesh->ystart : mesh->yend, z);
        const auto g = lower ? i.ym() : i.yp();
        EXPECT_NEAR(0.5 * (ve[i] + ve[g]), lower ? -outgoing : outgoing, 1e-12);
        area += 1.0;
      }
    }
  }
  EXPECT_NEAR(output["test_target_electron_current"].as<BoutReal>() / SI::qe,
              outgoing * area, 1e-10);
  // gamma lies below the advective baseline here, so the correction is clipped.
  const BoutReal actual_power = (2.5 + 0.5 * mass * SQ(outgoing)) * outgoing * area;
  EXPECT_NEAR(output["test_target_electron_power"].as<BoutReal>() / SI::qe, actual_power,
              1e-10);
}
