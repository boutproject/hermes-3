#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "fake_solver.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/evolve_pressure.hxx"
#include "hermes_build_config.hxx" // hermes::Limiter, generated in the build tree

#include <bout/fv_ops.hxx>

#include <bout/field_factory.hxx> // For generating functions

/// Global mesh
namespace bout {
namespace globals {
extern Mesh* mesh;
} // namespace globals
} // namespace bout

// The unit tests use the global mesh
using namespace bout::globals;

// Reuse the "standard" fixture for FakeMesh
using EvolvePressureTest = FakeMeshFixture;

TEST_F(EvolvePressureTest, CreateComponent) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolvePressure component("i", options, &solver);

  Options state = solver.getState();

  ASSERT_TRUE(state.isSet("Pi"));
}

TEST_F(EvolvePressureTest, Transform) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}}}};
  EvolvePressure component("i", options, &solver);

  Options state;
  // Exception if density is not set
  EXPECT_THROW(component.transform(state), BoutException);

  state = {{"species", {{"i", {{"density", 1.0}}}}}};
  component.transform(state);

  Options& species = state["species"]["i"];
  ASSERT_TRUE(species.isSet("pressure"));
  ASSERT_TRUE(species.isSet("temperature"));
}

TEST_F(EvolvePressureTest, Finally) {
  FakeSolver solver;

  Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                  {"i", {{"AA", 2.0}, {"charge", 1.0}, {"thermal_conduction", false}}}};
  EvolvePressure component("i", options, &solver);

  const Options state = {{"species",
                          {{"i",
                            {{"density", 1.0},
                             {"pressure", 1.0},
                             {"temperature", 1.0},
                             {"pressure_source", 0.5}}}}}};
#if CHECKLEVEL >= 1
  // Throws exception due to pressure_source
  EXPECT_THROW(component.finally(state), BoutException);
#endif

  const Options state2 = {{"species",
                           {{"i",
                             {{"density", 1.0},
                              {"pressure", 1.0},
                              {"temperature", 1.0},
                              {"energy_source", 0.5}}}}}};
  component.finally(state2);

  Options ddt = solver.getTimeDerivs();

  ASSERT_TRUE(ddt.isSet("Pi"));
  Field3D ddt_Pi = ddt["Pi"].as<Field3D>();

  BOUT_FOR_SERIAL(i, ddt_Pi.getRegion("RGN_NOBNDRY")) {
    ASSERT_DOUBLE_EQ((2. / 3) * 0.5, ddt_Pi[i]);
  }
}

namespace {
// wider in x since the ExB operator reaches two cells out
using EvolvePressureChannelsTest = FakeMeshFixture_tmpl<6, 7, 8, false, 2>;

// every term in ddt(P) switched on, so each channel has something in it
Options channelOptions(bool diagnose, bool p_div_v) {
  return Options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                 {"i",
                  {{"AA", 2.0},
                   {"charge", 1.0},
                   {"thermal_conduction", false},
                   {"diagnose", diagnose},
                   {"p_div_v", p_div_v},
                   // the poloidal ExB part reads DDY(phi) in corner guard cells that
                   // are never set (0 * junk on this metric, but junk can be NaN)
                   {"poloidal_flows", false},
                   {"temperature_floor", 3.0}, // so low_T_diffuse_perp is not zero
                   {"low_n_diffuse_perp", true},
                   {"low_T_diffuse_perp", true},
                   {"low_p_diffuse_perp", true},
                   {"hyper_z", 0.1},
                   {"hyper_z_T", 0.2},
                   {"damp_p_nt", true},
                   {"numerical_viscous_heating", true}}}};
}

// P is not N * T on purpose, so damp_p_nt does something
Options channelState() {
  Options field_options;
  auto make = [&](const std::string& expr) {
    return FieldFactory::get()->create3D(expr, &field_options, bout::globals::mesh);
  };
  return Options{
      {"species",
       {{"i",
         {{"AA", 2.0},
          {"charge", 1.0},
          {"density", make("1 + 0.1*x + 0.2*y + 0.05*sin(z)")},
          {"pressure", make("2 + 0.3*x*y + 0.1*cos(z)")},
          {"temperature", make("1.5 + 0.2*y + 0.1*sin(2*z)")},
          {"velocity", make("0.3 + 0.1*y + 0.05*x*cos(z)")},
          {"energy_source", make("0.2 + 0.1*x*sin(z)")},
          {"low_n_coeff", make("0.01*(1 + y)")}}}}},
      {"fields", {{"phi", make("0.5*x*x + 0.3*sin(z) + 0.1*y*cos(z)")}}}};
}

Options channelOutputs() {
  return Options{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
}

// 3/2 ddt(P) against the sum of what's saved, relative to the biggest 3/2 ddt(P)
void checkPressureClosure(bool p_div_v) {
  FakeSolver solver;
  Options options = channelOptions(true, p_div_v);
  EvolvePressure component("i", options, &solver);

  component.finally(channelState());
  Options outputs = channelOutputs();
  component.outputVars(outputs);

  const Field3D lhs = 1.5 * solver.getTimeDerivs()["Pi"].as<Field3D>();
  const Field3D work = get<Field3D>(outputs[p_div_v ? "Ei_PdivV" : "Ei_VgradP"]);
  const Field3D rhs = 1.5 * get<Field3D>(outputs["SPi"])
                      + get<Field3D>(outputs["Ei_Div_VExB_32P"])
                      + get<Field3D>(outputs["Ei_Div_Vpar_32P"]) + work
                      + get<Field3D>(outputs["Ei_numerical_P"])
                      + get<Field3D>(outputs["Ei_nvh"]);

  const BoutReal scale = max(abs(lhs), false, "RGN_NOBNDRY");
  ASSERT_GT(scale, 0.0);
  EXPECT_TRUE(IsFieldEqual(lhs, rhs, "RGN_NOBNDRY", 1e-12 * scale));

  // and each channel actually has something in it
  for (const std::string ch : {"Ei_Div_VExB_32P", "Ei_Div_Vpar_32P", "Ei_numerical_P"}) {
    EXPECT_GT(max(abs(get<Field3D>(outputs[ch])), false, "RGN_NOBNDRY"), 0.0) << ch;
  }
}
} // namespace

TEST_F(EvolvePressureChannelsTest, ChannelsCloseVgradP) { checkPressureClosure(false); }

TEST_F(EvolvePressureChannelsTest, ChannelsClosePdivV) { checkPressureClosure(true); }

TEST_F(EvolvePressureChannelsTest, NumericalChannelIsEachTerm) {
  // switching one numerical term off should move E_numerical_P by what it took out of
  // 3/2 ddt(P), for every term in turn
  auto run = [](Options& options) {
    FakeSolver solver;
    EvolvePressure component("i", options, &solver);
    component.finally(channelState());
    Options outputs = channelOutputs();
    component.outputVars(outputs);
    return std::make_pair(Field3D{1.5 * solver.getTimeDerivs()["Pi"].as<Field3D>()},
                          get<Field3D>(outputs["Ei_numerical_P"]));
  };
  Options options_all = channelOptions(true, false);
  const auto [ddt_all, num_all] = run(options_all);
  const BoutReal scale = max(abs(num_all), false, "RGN_NOBNDRY");

  for (const std::string option : {"low_n_diffuse_perp", "low_T_diffuse_perp",
                                   "low_p_diffuse_perp", "hyper_z", "hyper_z_T",
                                   "damp_p_nt"}) {
    Options options = channelOptions(true, false);
    if (option.substr(0, 5) == "hyper") {
      options["i"][option].force(-1.0); // off when not positive
    } else {
      options["i"][option].force(false);
    }
    const auto [ddt_one, num_one] = run(options);
    const Field3D d_ddt = ddt_all - ddt_one;
    const Field3D d_num = num_all - num_one;
    EXPECT_GT(max(abs(d_num), false, "RGN_NOBNDRY"), 0.0) << option;
    EXPECT_TRUE(IsFieldEqual(d_num, d_ddt, "RGN_NOBNDRY", 1e-12 * scale)) << option;
  }
}

TEST_F(EvolvePressureChannelsTest, DiagnoseDoesNotChangeDdt) {
  for (const bool p_div_v : {false, true}) {
    FakeSolver solver_off;
    Options options_off = channelOptions(false, p_div_v);
    EvolvePressure component_off("i", options_off, &solver_off);
    component_off.finally(channelState());
    Options outputs_off = channelOutputs();
    component_off.outputVars(outputs_off);

    FakeSolver solver_on;
    Options options_on = channelOptions(true, p_div_v);
    EvolvePressure component_on("i", options_on, &solver_on);
    component_on.finally(channelState());

    // nothing new saved when it's off
    EXPECT_FALSE(outputs_off.isSet("Ei_Div_VExB_32P"));
    EXPECT_FALSE(outputs_off.isSet("Ei_Div_Vpar_32P"));
    EXPECT_FALSE(outputs_off.isSet("Ei_numerical_P"));

    // interior only, the operators leave the guard cells of ddt unset
    const Field3D off = solver_off.getTimeDerivs()["Pi"].as<Field3D>();
    const Field3D on = solver_on.getTimeDerivs()["Pi"].as<Field3D>();
    EXPECT_TRUE(IsFieldEqual(on, off, "RGN_NOBNDRY", 0.0)) << "p_div_v = " << p_div_v;
  }
}


// Numerical viscous heating must hand back exactly the kinetic energy the discrete
// density and momentum advection destroy (Energy_Balance_last_steps, step A).
// With K = 1/2 AA N V^2, dK/dt from parallel advection is -V AA Div_par_fvv(N, V) +
// 1/2 AA V^2 Div_par_mod(N, V). Summed over the domain, that plus the heating must equal
// minus the kinetic energy flow out through the two target faces (the flow the sheath
// assumes, saved as ef<sp>_visc_heat_ylow). Open field lines, so both targets exist.
TEST_F(EvolvePressureChannelsTest, NumericalViscousHeatingClosesKineticEnergy) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0; // every flux tube open, two targets

  // Fields from the cell indices, guard cells included (the generator's y is not
  // monotonic along this FakeMesh). s runs from -1 at the lower target face to +1 at
  // the upper one, so the flow leaves through both targets.
  auto fill = [](auto&& fn) {
    Field3D f{0.0, mesh};
    f.allocate();
    const BoutReal ny = mesh->yend - mesh->ystart + 1;
    for (int x = 0; x < mesh->LocalNx; x++) {
      for (int y = 0; y < mesh->LocalNy; y++) {
        for (int z = 0; z < mesh->LocalNz; z++) {
          const BoutReal s = 2. * (y - mesh->ystart + 0.5) / ny - 1.;
          f(x, y, z) = fn(static_cast<BoutReal>(x), s, static_cast<BoutReal>(z));
        }
      }
    }
    return f;
  };
  const BoutReal AA = 2.0;
  const Field3D N =
      fill([](BoutReal x, BoutReal s, BoutReal z) { return 1. + 0.1 * x - 0.3 * s * s + 0.05 * std::cos(z); });
  const Field3D V = fill([](BoutReal x, BoutReal s, BoutReal z) {
    return 1.4 * s + 0.3 * s * s * s + 0.1 * std::sin(z) + 0.02 * x;
  });
  const Field3D T = fill([](BoutReal, BoutReal s, BoutReal) { return 1.5 - 0.4 * s * s; });
  const Field3D fastest_wave =
      fill([](BoutReal x, BoutReal s, BoutReal) { return 2.5 + 0.2 * s + 0.1 * x; });

  for (const bool fixflux : {false, true}) {
    FakeSolver solver;
    Options options{{"units", {{"eV", 1.0}, {"inv_meters_cubed", 1.0}, {"seconds", 1.0}}},
                    {"i",
                     {{"AA", AA},
                      {"thermal_conduction", false},
                      {"diagnose", true},
                      {"numerical_viscous_heating", true},
                      {"fix_momentum_boundary_flux", fixflux}}}};
    EvolvePressure component("i", options, &solver);

    Options state{{"species",
                   {{"i",
                     {{"AA", AA},
                      {"density", N},
                      {"pressure", N * T},
                      {"temperature", T},
                      {"velocity", V}}}}},
                  {"fastest_wave", fastest_wave}};
    component.finally(state);
    Options outputs = channelOutputs();
    component.outputVars(outputs);

    ASSERT_TRUE(outputs.isSet("Ei_nvh"));
    ASSERT_TRUE(outputs.isSet("efi_visc_heat_ylow"));
    const Field3D nvh = get<Field3D>(outputs["Ei_nvh"]);
    const Field3D ke_flow = get<Field3D>(outputs["efi_visc_heat_ylow"]);

    // the operators the density and momentum equations use
    // (N is far above the density floor, so softFloor(N) == N exactly)
    Field3D particle_flow;
    const Field3D div_n =
        FV::Div_par_mod<hermes::Limiter>(N, V, fastest_wave, particle_flow, true);
    const Field3D div_nvv =
        AA * FV::Div_par_fvv<hermes::Limiter>(N, V, fastest_wave, fixflux);

    auto* coord = mesh->getCoordinates();
    BoutReal interior = 0.0;
    BoutReal scale = 0.0;
    BOUT_FOR_SERIAL(i, nvh.getRegion("RGN_NOBNDRY")) {
      const BoutReal dv = coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
      const BoutReal dK = -V[i] * div_nvv[i] + 0.5 * AA * SQ(V[i]) * div_n[i];
      interior += (nvh[i] + dK) * dv;
      scale += (std::abs(nvh[i]) + std::abs(dK)) * dv;
    }
    // kinetic energy flowing out through the targets, + y direction positive
    BoutReal out = 0.0;
    for (int x = mesh->xstart; x <= mesh->xend; x++) {
      for (int z = 0; z < mesh->LocalNz; z++) {
        out += ke_flow(x, mesh->yend + 1, z) - ke_flow(x, mesh->ystart, z);
      }
    }
    ASSERT_GT(std::abs(out), 0.0);
    EXPECT_NEAR(interior + out, 0.0, 1e-12 * (scale + std::abs(out)))
        << "fix_momentum_boundary_flux = " << fixflux << ", heating " << interior
        << ", target KE flow " << out;
  }
}
