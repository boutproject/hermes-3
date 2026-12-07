#include <cmath>
#include <limits>

#include <bout/bout_types.hxx>
#include <bout/region.hxx>
#include "gtest/gtest.h"

#include "../../include/braginskii_collisions.hxx"
#include "../../include/component.hxx"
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
using BraginskiiCollisionsTest = FakeMeshFixture;

TEST_F(BraginskiiCollisionsTest,
       ElectronIonCeilingPreservesReciprocityAndOtherCollisionChannels) {
  for (const BoutReal seconds : {1.0, 1e-8}) {
    SCOPED_TRACE(seconds);
    Options options{{"units",
                     {{"eV", 50.0},
                      {"meters", 1.0},
                      {"seconds", seconds},
                      {"inv_meters_cubed", 1e19}}},
                    {"test", {{"ei_multiplier", 2.5}}}};
    const Options initial{
        {"species",
         {{"e",
           {{"density", 1.0}, {"temperature", 0.001}, {"charge", -1}, {"AA", 1. / 1836}}},
          {"d+", {{"density", 0.4}, {"temperature", 0.1}, {"charge", 1}, {"AA", 2}}},
          {"he++", {{"density", 0.3}, {"temperature", 0.2}, {"charge", 2}, {"AA", 4}}}}}};
    const SpeciesInformation species({"e"}, {}, {"d+", "he++"}, {});
    BraginskiiCollisions baseline("test", options, nullptr);
    baseline.declareAllSpecies(species);
    Options raw = initial.copy();
    baseline.transform(raw);
    for (const BoutReal ceiling : {-1.0, 0.0, 1e4, 1e8, 1e12}) {
      SCOPED_TRACE(ceiling);
      options["test"]["ei_frequency_ceiling"].force(ceiling);
      BraginskiiCollisions component("test", options, nullptr);
      component.declareAllSpecies(species);
      Options state = initial.copy();
      component.transform(state);
      const auto& electrons = state["species"]["e"];
      const auto& raw_electrons = raw["species"]["e"];
      const Field3D self_rate =
          get<Field3D>(electrons["collision_frequencies"]["e_e_coll"]);
      EXPECT_TRUE(IsFieldEqual(
          self_rate, get<Field3D>(raw_electrons["collision_frequencies"]["e_e_coll"])));
      Field3D total_rate = copy(self_rate);
      for (const auto* ion : {"d+", "he++"}) {
        const std::string forward = std::string{"e_"} + ion + "_coll";
        const std::string reverse = std::string{ion} + "_e_coll";
        const Field3D rate = get<Field3D>(electrons["collision_frequencies"][forward]);
        const Field3D raw_rate =
            get<Field3D>(raw_electrons["collision_frequencies"][forward]);
        const Field3D reverse_rate =
            get<Field3D>(state["species"][ion]["collision_frequencies"][reverse]);
        const BoutReal ni = get<BoutReal>(initial["species"][ion]["density"]);
        const BoutReal ai = get<BoutReal>(initial["species"][ion]["AA"]);
        BOUT_FOR_SERIAL(i, rate.getRegion("RGN_NOBNDRY")) {
          const BoutReal expected =
              ceiling > 0 ? ceiling * seconds * std::tanh(raw_rate[i] / seconds / ceiling)
                          : raw_rate[i];
          EXPECT_NEAR(rate[i], expected, 1e-12 * expected);
          EXPECT_NEAR(rate[i] / 1836, ai * ni * reverse_rate[i], 1e-12 * rate[i] / 1836);
          if (ceiling > 0) {
            EXPECT_LE(rate[i], ceiling * seconds);
          }
        }
        total_rate += rate;
      }
      EXPECT_TRUE(IsFieldEqual(get<Field3D>(electrons["collision_frequency"]), total_rate,
                               "RGN_NOBNDRY", 1e-12 * max(total_rate, false)));
      EXPECT_TRUE(IsFieldEqual(
          get<Field3D>(state["species"]["d+"]["collision_frequencies"]["d+_he++_coll"]),
          get<Field3D>(raw["species"]["d+"]["collision_frequencies"]["d+_he++_coll"])));
    }
  }
}

TEST_F(BraginskiiCollisionsTest, ElectronIonCeilingRejectsNonfiniteValues) {
  for (const BoutReal ceiling : {std::numeric_limits<BoutReal>::infinity(),
                                 -std::numeric_limits<BoutReal>::infinity(),
                                 std::numeric_limits<BoutReal>::quiet_NaN()}) {
    Options options{
        {"units",
         {{"eV", 1.0}, {"meters", 1.0}, {"seconds", 1.0}, {"inv_meters_cubed", 1.0}}},
        {"test", {{"ei_frequency_ceiling", ceiling}}}};
    EXPECT_THROW(BraginskiiCollisions("test", options, nullptr), BoutException);
  }
}

TEST_F(BraginskiiCollisionsTest, ElectronIonLowTemperatureContinuity) {
  const BoutReal Tnorm = 50.;
  Options options{{"units",
                   {{"eV", Tnorm},
                    {"meters", sqrt(Tnorm)},
                    {"seconds", 1.0},
                    {"inv_meters_cubed", 1.0}}}};
  BraginskiiCollisions component("test", options, nullptr);
  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {"d+"}, {}));

  for (const BoutReal density : {1e18, 6.688e18, 1e19}) {
    SCOPED_TRACE(density);
    const auto collision_rate = [&](BoutReal temperature) {
      Options state{{"species",
                     {{"e",
                       {{"density", density},
                        {"temperature", temperature / Tnorm},
                        {"charge", -1},
                        {"AA", 1. / 1836}}},
                      {"d+",
                       {{"density", density},
                        {"temperature", 8. / Tnorm},
                        {"charge", 1},
                        {"AA", 2}}}}}};
      component.transform(state);
      return get<Field3D>(state["species"]["e"]["collision_frequencies"]["e_d+_coll"])(
          mesh->xstart, mesh->ystart, 0);
    };

    const BoutReal zero = collision_rate(0.);
    EXPECT_TRUE(std::isfinite(zero));
    EXPECT_GT(zero, 0.);
    EXPECT_NEAR(collision_rate(1e-8), zero, 1e-6 * zero);

    // The collision rate must vary smoothly across the old 0.1 eV switch.
    const BoutReal below = collision_rate(0.1 - 1e-6);
    const BoutReal at = collision_rate(0.1);
    const BoutReal above = collision_rate(0.1 + 1e-6);
    EXPECT_NEAR(below, at, 1e-4 * at);
    EXPECT_NEAR(above, at, 1e-4 * at);
    EXPECT_NEAR(below - at, at - above, 1e-6 * at);
    EXPECT_GT(zero, below);
    EXPECT_GT(below, at);
    EXPECT_GT(at, above);
  }
}

TEST_F(BraginskiiCollisionsTest, OnlyElectrons) {
  Options options;

  options["units"]["eV"] = 1.0;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;
  options["units"]["inv_meters_cubed"] = 1.0;

  BraginskiiCollisions component("test", options, nullptr);

  Options state;
  state["species"]["e"]["density"] = 1e19;
  state["species"]["e"]["temperature"] = 10.;

  component.declareAllSpecies(SpeciesInformation({"e"}, {}, {}, {}));
  component.transform(state);

  ASSERT_TRUE(state["species"]["e"].isSet("collision_frequency"));
}

TEST_F(BraginskiiCollisionsTest, OneOrTwoSpeciesCharged) {
  Options options;

  options["units"]["eV"] = 1.0;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;
  options["units"]["inv_meters_cubed"] = 1.0;

  BraginskiiCollisions component("test", options, nullptr);

  Options state1;
  state1["species"]["s1"]["density"] = 1e19;
  state1["species"]["s1"]["temperature"] = 10;
  state1["species"]["s1"]["charge"] = 1;
  state1["species"]["s1"]["AA"] = 2;

  Options state2;
  state2["species"]["s1"]["density"] = 5e18; // Half density
  state2["species"]["s1"]["temperature"] = 10;
  state2["species"]["s1"]["charge"] = 1;
  state2["species"]["s1"]["AA"] = 2;

  state2["species"]["s2"] = state2["species"]["s1"].copy();

  // Run calculations
  component.declareAllSpecies(SpeciesInformation({}, {}, {"s1", "s2"}, {}));
  component.transform(state1);
  component.transform(state2);

  Field3D nu1 = get<Field3D>(state1["species"]["s1"]["collision_frequency"]);
  Field3D nu21 = get<Field3D>(state2["species"]["s1"]["collision_frequency"]);
  Field3D nu22 = get<Field3D>(state2["species"]["s2"]["collision_frequency"]);

  BOUT_FOR_SERIAL(i, nu1.getRegion("RGN_ALL")) {
    // Collision rates for species1 and species2 should be equal
    ASSERT_DOUBLE_EQ(nu21[i], nu22[i]);

    // Whether one or two species, the collision rates should be similar
    // Note: Not exactly the same, because coulomb logarithm is slightly different
    ASSERT_TRUE(abs(nu1[i] - nu21[i]) / (nu1[i] + nu21[i]) < 0.05);
  }
}

TEST_F(BraginskiiCollisionsTest, TnormDependence) {
  // Calculate rates with normalisation factors 1
  Options options{
      {"units",
       {{"eV", 1.0}, {"meters", 1.0}, {"seconds", 1.0}, {"inv_meters_cubed", 1.0}}},
      {"test",
       {{"electron_neutral", true},
        {"ion_neutral", true},
        {"electron_electron", true},
        {"ion_ion", true},
        {"neutral_neutral", true}}}};

  BraginskiiCollisions component("test", options, nullptr);

  Options state{
      {"species",
       {{"e",
         {{"density", 1e19}, {"temperature", 10}, {"charge", -1}, {"AA", 1. / 1836}}},
        {"d+", {{"density", 2e19}, {"temperature", 20}, {"charge", 1}, {"AA", 2}}},
        {"d", {{"density", 1e18}, {"temperature", 3}, {"AA", 2}}}}}};

  component.declareAllSpecies(SpeciesInformation({"e"}, {"d"}, {"d+"}, {}));
  component.transform(state);

  ASSERT_TRUE(state["species"]["e"].isSet("collision_frequency"));
  ASSERT_TRUE(state["species"]["d"].isSet("collision_frequency"));
  ASSERT_TRUE(state["species"]["d+"].isSet("collision_frequency"));

  // Collision frequencies should be positive, non-zero
  ASSERT_GT(get<Field3D>(state["species"]["e"]["collision_frequency"])(0, 0, 0), 0.0);
  ASSERT_GT(get<Field3D>(state["species"]["d"]["collision_frequency"])(0, 0, 0), 0.0);
  ASSERT_GT(get<Field3D>(state["species"]["d+"]["collision_frequency"])(0, 0, 0), 0.0);

  // Re-calculate with Tnorm != 1
  // To keep frequency normalisation fixed, rho_s0 scales like sqrt(Tnorm)
  const BoutReal Tnorm = 100;
  Options options2{{"units",
                    {{"eV", Tnorm},
                     {"meters", sqrt(Tnorm)},
                     {"seconds", 1.0},
                     {"inv_meters_cubed", 1.0}}},
                   {"test",
                    {{"electron_neutral", true},
                     {"ion_neutral", true},
                     {"electron_electron", true},
                     {"ion_ion", true},
                     {"neutral_neutral", true}}}};

  BraginskiiCollisions component2("test", options2, nullptr);

  Options state2{
      {"species",
       {{"e",
         {{"density", 1e19},
          {"temperature", 10 / Tnorm},
          {"charge", -1},
          {"AA", 1. / 1836}}},
        {"d+",
         {{"density", 2e19}, {"temperature", 20 / Tnorm}, {"charge", 1}, {"AA", 2}}},
        {"d", {{"density", 1e18}, {"temperature", 3 / Tnorm}, {"AA", 2}}}}}};

  component2.declareAllSpecies(SpeciesInformation({"e"}, {"d"}, {"d+"}, {}));
  component2.transform(state2);

  // Normalised frequencies should be unchanged
  ASSERT_DOUBLE_EQ(get<Field3D>(state["species"]["e"]["collision_frequency"])(0, 0, 0),
                   get<Field3D>(state2["species"]["e"]["collision_frequency"])(0, 0, 0));
  ASSERT_DOUBLE_EQ(get<Field3D>(state["species"]["d"]["collision_frequency"])(0, 0, 0),
                   get<Field3D>(state2["species"]["d"]["collision_frequency"])(0, 0, 0));
  ASSERT_DOUBLE_EQ(get<Field3D>(state["species"]["d+"]["collision_frequency"])(0, 0, 0),
                   get<Field3D>(state2["species"]["d+"]["collision_frequency"])(0, 0, 0));
}

TEST_F(BraginskiiCollisionsTest, IonNeutral) {
  Options options{
      {"units",
       {{"eV", 1.0}, {"meters", 1.0}, {"seconds", 1.0}, {"inv_meters_cubed", 1.0}}},
      {"test",
       {{"electron_neutral", false},
        {"ion_neutral", true},
        {"electron_electron", false},
        {"ion_ion", false},
        {"neutral_neutral", false}}}};

  BraginskiiCollisions component("test", options, nullptr);

  // Put ion in between neutral species to test both orders (ion-neutral and neutral-ion)
  Options state{
      {"species",
       {{"d", {{"density", 1e18}, {"temperature", 3}, {"AA", 2}}},
        {"d+", {{"density", 2e19}, {"temperature", 20}, {"charge", 1}, {"AA", 2}}},
        {"d2", {{"density", 1e17}, {"temperature", 1}, {"AA", 4}}}}}};

  component.declareAllSpecies(SpeciesInformation({}, {"d", "d2"}, {"d+"}, {}));
  component.transform(state);

  ASSERT_TRUE(state["species"]["d"].isSet("collision_frequency"));
  ASSERT_TRUE(state["species"]["d"]["collision_frequencies"].isSet("d_d+_coll"));

  ASSERT_TRUE(state["species"]["d2"].isSet("collision_frequency"));
  ASSERT_TRUE(state["species"]["d2"]["collision_frequencies"].isSet("d2_d+_coll"));

  ASSERT_TRUE(state["species"]["d+"].isSet("collision_frequency"));
  ASSERT_TRUE(state["species"]["d+"]["collision_frequencies"].isSet("d+_d_coll"));
  ASSERT_TRUE(state["species"]["d+"]["collision_frequencies"].isSet("d+_d2_coll"));

  Options options2{
      {"units",
       {{"eV", 1.0}, {"meters", 1.0}, {"seconds", 1.0}, {"inv_meters_cubed", 1.0}}},
      {"test",
       {{"electron_neutral", false},
        {"ion_neutral", false}, // Turn off ion_neutral collisions
        {"electron_electron", false},
        {"ion_ion", false},
        {"neutral_neutral", false}}}};

  BraginskiiCollisions component2("test", options2, nullptr);

  Options state2{
      {"species",
       {{"d", {{"density", 1e18}, {"temperature", 3}, {"AA", 2}}},
        {"d+", {{"density", 2e19}, {"temperature", 20}, {"charge", 1}, {"AA", 2}}},
        {"d2", {{"density", 1e17}, {"temperature", 1}, {"AA", 4}}}}}};

  component2.declareAllSpecies(SpeciesInformation({}, {"d", "d2"}, {"d+"}, {}));
  component2.transform(state2);

  // All ion-neutral collision frequencies should be missing
  ASSERT_FALSE(state2["species"]["d"].isSet("collision_frequency"));
  ASSERT_FALSE(state2["species"]["d"]["collision_frequencies"].isSet("d_d+_coll"));

  ASSERT_FALSE(state2["species"]["d2"].isSet("collision_frequency"));
  ASSERT_FALSE(state2["species"]["d2"]["collision_frequencies"].isSet("d2_d+_coll"));

  ASSERT_FALSE(state2["species"]["d+"].isSet("collision_frequency"));
  ASSERT_FALSE(state2["species"]["d+"]["collision_frequencies"].isSet("d+_d_coll"));
  ASSERT_FALSE(state2["species"]["d+"]["collision_frequencies"].isSet("d+_d2_coll"));
}
