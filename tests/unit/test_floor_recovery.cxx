#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx"

#include "evolve_density.hxx"
#include "evolve_pressure.hxx"
#include "quasineutral.hxx"

using FloorRecoveryTest = FakeMeshFixture_tmpl<7, 7, 5, false, 2, 2>;

TEST_F(FloorRecoveryTest, RawDeficitsRecoverWithColdParticleMixingAndNeutrality) {
  FakeSolver solver;
  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"hermes", {{"floor_recovery", true}}},
                  {"d+",
                   {{"AA", 2.0},
                    {"charge", 2.0},
                    {"density_floor", 0.01},
                    {"thermal_conduction", false}}},
                  {"e", {{"AA", 1.0 / 1836}, {"charge", -1.0}}}};
  EvolveDensity density("d+", options, &solver);
  EvolvePressure pressure("d+", options, &solver);
  Quasineutral electrons("e", options, &solver);
  const SpeciesInformation species({"e"}, {}, {"d+"}, {});
  density.declareAllSpecies(species);
  pressure.declareAllSpecies(species);
  electrons.declareAllSpecies(species);

  for (bool deficit : {true, false}) {
    SCOPED_TRACE(deficit);
    const BoutReal n = deficit ? -0.005 : 0.02;
    const BoutReal p = deficit ? -0.001 : 0.003;
    solver.setState({{"Nd+", Field3D{n}}, {"Pd+", Field3D{p}}});
    Options state;
    density.transform(state);
    electrons.transform(state);
    pressure.transform(state);
    const BoutReal sn = deficit ? 0.0015 : 0.0;
    const auto ion_source = state["species"]["d+"]["floor_density_source"].as<Field3D>();
    const auto electron_source =
        state["species"]["e"]["floor_density_source"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(ion_source, sn, "RGN_NOBNDRY", 1e-15));
    EXPECT_TRUE(IsFieldEqual(electron_source, 2 * sn, "RGN_NOBNDRY", 1e-15));
    EXPECT_FALSE(state["species"]["d+"].isSet("momentum_source"));
    state["species"]["d+"]["velocity"] = Field3D{0.4};
    state["fastest_wave"] = Field3D{1.0};
    density.finally(state);
    pressure.finally(state);
    const auto rates = solver.getTimeDerivs();
    const BoutReal heat = deficit ? 0.0003 : 0.0;
    const BoutReal mixing = 0.5 * 2.0 * 0.4 * 0.4 * sn;
    EXPECT_TRUE(IsFieldEqual(rates["Nd+"].as<Field3D>(), sn, "RGN_NOBNDRY", 1e-15));
    const Field3D thermal_rate = 1.5 * rates["Pd+"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(thermal_rate, heat + mixing, "RGN_NOBNDRY", 1e-15));
    // Heat gained by dilution cancels the kinetic loss: only pressure recovery
    // supplies net energy. Stored evolving fields retain the raw solver values.
    const Field3D net_energy_rate = 1.5 * rates["Pd+"].as<Field3D>()
                                    - 0.5 * 2.0 * 0.4 * 0.4 * rates["Nd+"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(net_energy_rate, heat, "RGN_NOBNDRY", 1e-15));
    EXPECT_TRUE(IsFieldEqual(solver.getState()["Nd+"].as<Field3D>(), n, "RGN_NOBNDRY"));
    EXPECT_TRUE(IsFieldEqual(solver.getState()["Pd+"].as<Field3D>(), p, "RGN_NOBNDRY"));
  }
}
