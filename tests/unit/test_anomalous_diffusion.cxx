
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/anomalous_diffusion.hxx"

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
using AnomalousDiffusionTest = FakeMeshFixture;

TEST_F(AnomalousDiffusionTest, NoDiffusion) {
  Options options;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;

  AnomalousDiffusion component("h", options, nullptr);

  Field3D N = FieldFactory::get()->create3D("1 + y * (x - 0.5)", &options, mesh);
  mesh->communicate(N);

  Options state;
  state["species"]["h"]["density"] = N;

  // If D is not set, then the diffusion should not be calculated
  component.transform(state);

  ASSERT_FALSE(state["species"]["h"].isSet("density_source"));
  ASSERT_FALSE(state["species"]["h"].isSet("momentum_source"));
  ASSERT_FALSE(state["species"]["h"].isSet("energy_source"));
}

TEST_F(AnomalousDiffusionTest, ParticleDiffusion) {

  Coordinates* coords = mesh->getCoordinates();
  coords->setBxy(1.0); // Note: This is non-finite or zero?

  Options options;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;

  options["h"]["anomalous_D"] = 1.0; // Set particle diffusion for "h" species

  AnomalousDiffusion component("h", options, nullptr);

  Options state;
  state["species"]["h"]["density"] =
      FieldFactory::get()->create3D("1 + y * (x - 0.5)", &options, mesh);
  state["species"]["h"]["AA"] = 1.0; // Atomic mass number

  component.transform(state);

  // Expect all sources to be set
  ASSERT_TRUE(state["species"]["h"].isSet("density_source"));
  ASSERT_TRUE(state["species"]["h"].isSet("momentum_source"));
  ASSERT_TRUE(state["species"]["h"].isSet("energy_source"));

  // Expect momentum and energy sources to be zero
  ASSERT_TRUE(IsFieldEqual(get<Field3D>(state["species"]["h"]["momentum_source"]), 0.0,
                           "RGN_NOBNDRY"));
  ASSERT_TRUE(IsFieldEqual(get<Field3D>(state["species"]["h"]["energy_source"]), 0.0,
                           "RGN_NOBNDRY"));

  // Expect the sum over all cells of density source to be zero
  auto dV = coords->cell_volume(); // Cell volume

  Field3D source = get<Field3D>(state["species"]["h"]["density_source"]);
  BoutReal integral = 0.0;
  BOUT_FOR_SERIAL(i, source.getRegion("RGN_NOBNDRY")) {
    ASSERT_TRUE(std::isfinite(dV[i]))
        << "Volume element not finite at " << i.x() << ", " << i.y() << ", " << i.z();
    ASSERT_TRUE(std::isfinite(source[i]))
        << "Density source not finite at " << i.x() << ", " << i.y() << ", " << i.z();
    integral += source[i] * dV[i];
  }
  ASSERT_LT(abs(integral), 1e-3) << "Integral of density source should be close to zero";
}

namespace {
Options anomalousOptions(bool diagnose, bool D, bool chi) {
  Options options;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;
  if (D) {
    options["h"]["anomalous_D"] = 1.0;
  }
  if (chi) {
    options["h"]["anomalous_chi"] = 0.5;
  }
  options["h"]["diagnose"] = diagnose;
  return options;
}

Options anomalousState() {
  Options field_options;
  Options state;
  state["species"]["h"]["density"] =
      FieldFactory::get()->create3D("1 + y * (x - 0.5)", &field_options, mesh);
  state["species"]["h"]["temperature"] =
      FieldFactory::get()->create3D("2 + 0.3 * x * x + 0.1 * y", &field_options, mesh);
  state["species"]["h"]["velocity"] =
      FieldFactory::get()->create3D("0.2 * y", &field_options, mesh);
  state["species"]["h"]["AA"] = 1.0;
  return state;
}

Options anomalousOutputs() {
  return Options{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
}
} // namespace

TEST_F(AnomalousDiffusionTest, EnergyChannelsAreEnergySource) {
  mesh->getCoordinates()->setBxy(1.0);

  // each term on its own is the whole energy_source, both together sum to it
  for (const auto& [D, chi] : std::vector<std::pair<bool, bool>>{
           {true, false}, {false, true}, {true, true}}) {
    Options options = anomalousOptions(true, D, chi);
    AnomalousDiffusion component("h", options, nullptr);
    Options state = anomalousState();
    component.transform(state);
    Options outputs = anomalousOutputs();
    component.outputVars(outputs);

    const Field3D energy_source = get<Field3D>(state["species"]["h"]["energy_source"]);
    Field3D sum = zeroFrom(energy_source);
    EXPECT_EQ(D, outputs.isSet("Eh_anomalous_D"));
    EXPECT_EQ(chi, outputs.isSet("Eh_anomalous_chi"));
    for (const std::string ch : {"Eh_anomalous_D", "Eh_anomalous_chi"}) {
      if (outputs.isSet(ch)) {
        const Field3D E = get<Field3D>(outputs[ch]);
        EXPECT_GT(max(abs(E), false, "RGN_NOBNDRY"), 0.0) << ch;
        EXPECT_EQ("h", outputs[ch].attributes["species"].as<std::string>());
        sum += E;
      }
    }
    EXPECT_TRUE(IsFieldEqual(sum, energy_source, "RGN_NOBNDRY", 0.0))
        << "D = " << D << ", chi = " << chi;
  }
}

TEST_F(AnomalousDiffusionTest, EnergyChannelsAreCopies) {
  mesh->getCoordinates()->setBxy(1.0);

  // only D on, so energy_source is set from the D field and would share its data
  Options options = anomalousOptions(true, true, false);
  AnomalousDiffusion component("h", options, nullptr);
  Options state = anomalousState();
  component.transform(state);
  const Field3D expected = copy(get<Field3D>(state["species"]["h"]["energy_source"]));

  // a later component adding in place (like the sheath) mustn't change the channel
  Field3D energy_source = state["species"]["h"]["energy_source"].as<Field3D>();
  BOUT_FOR_SERIAL(i, energy_source.getRegion("RGN_ALL")) { energy_source[i] += 1.0; }

  Options outputs = anomalousOutputs();
  component.outputVars(outputs);
  EXPECT_TRUE(
      IsFieldEqual(get<Field3D>(outputs["Eh_anomalous_D"]), expected, "RGN_NOBNDRY", 0.0));
}

TEST_F(AnomalousDiffusionTest, DiagnoseDoesNotChangeState) {
  mesh->getCoordinates()->setBxy(1.0);

  Options options_off = anomalousOptions(false, true, true);
  Options options_on = anomalousOptions(true, true, true);
  AnomalousDiffusion component_off("h", options_off, nullptr);
  AnomalousDiffusion component_on("h", options_on, nullptr);
  Options state_off = anomalousState();
  Options state_on = anomalousState();
  component_off.transform(state_off);
  component_on.transform(state_on);

  Options outputs_off = anomalousOutputs();
  component_off.outputVars(outputs_off);
  EXPECT_FALSE(outputs_off.isSet("Eh_anomalous_D"));
  EXPECT_FALSE(outputs_off.isSet("Eh_anomalous_chi"));

  for (const std::string var :
       {"density_source", "momentum_source", "energy_source", "particle_flow_xlow",
        "particle_flow_ylow", "momentum_flow_xlow", "momentum_flow_ylow",
        "energy_flow_xlow", "energy_flow_ylow"}) {
    const Field3D on = get<Field3D>(state_on["species"]["h"][var]);
    const Field3D off = get<Field3D>(state_off["species"]["h"][var]);
    EXPECT_TRUE(IsFieldEqual(on, off, "RGN_NOBNDRY", 0.0)) << var;
  }
}

// Energy_Balance_last_steps, step C: the kinetic energy that anomalous particle
// diffusion (upwind mixing) and anomalous viscosity take out of the parallel flow goes
// into heat when anomalous_viscous_heating is on.
namespace {
// wider in x so there are interior x faces as well as the two boundary faces
using AnomalousHeatingTest = FakeMeshFixture_tmpl<6, 5, 7>;

Options heatingOptions(bool D, bool nu, bool set_flag, bool heating) {
  Options options;
  options["units"]["meters"] = 1.0;
  options["units"]["seconds"] = 1.0;
  if (D) {
    options["h"]["anomalous_D"] = 1.0;
  }
  if (nu) {
    options["h"]["anomalous_nu"] = 0.7;
  }
  options["h"]["diagnose"] = true;
  if (set_flag) {
    options["h"]["anomalous_viscous_heating"] = heating;
  }
  return options;
}

Options heatingState() {
  Options field_options;
  auto make = [&](const std::string& expr) {
    return FieldFactory::get()->create3D(expr, &field_options, mesh);
  };
  Options state;
  // gradients of both signs in x, so both upwind directions are used
  state["species"]["h"]["density"] = make("1 + 0.8 * (x - 0.4)^2 + 0.1 * y");
  state["species"]["h"]["temperature"] = make("2 + 0.3 * x");
  state["species"]["h"]["velocity"] = make("0.5 - 1.2 * x + 0.9 * x^2 + 0.2 * y");
  state["species"]["h"]["AA"] = 2.0;
  return state;
}

struct HeatingRun {
  Options state;
  Options outputs;
};

HeatingRun runHeating(bool D, bool nu, bool set_flag, bool heating) {
  Options options = heatingOptions(D, nu, set_flag, heating);
  AnomalousDiffusion component("h", options, nullptr);
  HeatingRun run{heatingState(), anomalousOutputs()};
  component.transform(run.state);
  component.outputVars(run.outputs);
  return run;
}

const std::vector<std::pair<bool, bool>> heating_cases{{true, false}, {false, true}, {true, true}};
} // namespace

TEST_F(AnomalousHeatingTest, AnomalousViscousHeatingOffIsBitIdentical) {
  mesh->getCoordinates()->setBxy(1.0);
  for (const auto& [D, nu] : heating_cases) {
    const auto by_default = runHeating(D, nu, false, false);
    const auto off = runHeating(D, nu, true, false);
    EXPECT_FALSE(off.outputs.isSet("Eh_anomalous_visc"));
    for (const std::string var :
         {"density_source", "momentum_source", "energy_source", "particle_flow_xlow",
          "momentum_flow_xlow", "energy_flow_xlow"}) {
      const auto& a = by_default.state["species"]["h"];
      const auto& b = off.state["species"]["h"];
      ASSERT_EQ(a.isSet(var), b.isSet(var)) << var;
      if (a.isSet(var)) {
        EXPECT_TRUE(IsFieldEqual(get<Field3D>(b[var]), get<Field3D>(a[var]), "RGN_NOBNDRY", 0.0))
            << var << " D = " << D << ", nu = " << nu;
      }
    }
  }
}

// The heating is the energy the momentum terms take out of 1/2 m N V^2, so with it the
// total (kinetic + thermal) changes only by the kinetic energy flow through the x
// boundaries, which is added to energy_flow_xlow
TEST_F(AnomalousHeatingTest, AnomalousViscousHeatingConservesEnergy) {
  mesh->getCoordinates()->setBxy(1.0);
  auto* coord = mesh->getCoordinates();
  for (const auto& [D, nu] : heating_cases) {
    const auto off = runHeating(D, nu, true, false);
    const auto on = runHeating(D, nu, true, true);
    ASSERT_TRUE(on.outputs.isSet("Eh_anomalous_visc"));

    const auto& sp = on.state["species"]["h"];
    const Field3D Q = get<Field3D>(on.outputs["Eh_anomalous_visc"]);
    const Field3D V = get<Field3D>(sp["velocity"]);
    const Field3D M = get<Field3D>(sp["momentum_source"]);
    const Field3D S = sp.isSet("density_source") ? get<Field3D>(sp["density_source"])
                                                 : Field3D{zeroFrom(Q)};
    // the heating is exactly what was added to energy_source
    Field3D source_off = off.state["species"]["h"].isSet("energy_source")
                             ? get<Field3D>(off.state["species"]["h"]["energy_source"])
                             : Field3D{zeroFrom(Q)};
    const Field3D source_on = get<Field3D>(sp["energy_source"]);
    const BoutReal qmax = max(abs(Q), false, "RGN_NOBNDRY");
    ASSERT_GT(qmax, 0.0) << "D = " << D << ", nu = " << nu;
    const Field3D added = source_on - source_off;
    EXPECT_TRUE(IsFieldEqual(added, Q, "RGN_NOBNDRY", 1e-12 * qmax));

    // kinetic energy flow through the faces: what the heating added to energy_flow_xlow
    const Field3D ke_flow = get<Field3D>(sp["energy_flow_xlow"])
                            - (off.state["species"]["h"].isSet("energy_flow_xlow")
                                   ? get<Field3D>(off.state["species"]["h"]["energy_flow_xlow"])
                                   : Field3D{zeroFrom(Q)});
    BoutReal total = 0.0;
    BoutReal scale = 0.0;
    BOUT_FOR_SERIAL(i, Q.getRegion("RGN_NOBNDRY")) {
      const BoutReal dv = coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
      const BoutReal dK = V[i] * M[i] - 0.5 * 2.0 * SQ(V[i]) * S[i];
      total += (Q[i] + dK) * dv;
      scale += (std::abs(Q[i]) + std::abs(dK)) * dv;
    }
    BoutReal boundary_in = 0.0;
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      for (int z = 0; z < mesh->LocalNz; z++) {
        boundary_in += ke_flow(mesh->xstart, y, z) - ke_flow(mesh->xend + 1, y, z);
      }
    }
    EXPECT_NEAR(total, boundary_in, 1e-12 * (scale + std::abs(boundary_in)))
        << "D = " << D << ", nu = " << nu;
  }
}

// On an orthogonal mesh (no y part in the perpendicular operator) every cell is heated:
// mixing at an upwind face and viscous dissipation are both positive definite
TEST_F(AnomalousHeatingTest, AnomalousViscousHeatingIsNonNegative) {
  mesh->getCoordinates()->setBxy(1.0);
  for (const auto& [D, nu] : heating_cases) {
    const auto on = runHeating(D, nu, true, true);
    const Field3D Q = get<Field3D>(on.outputs["Eh_anomalous_visc"]);
    const BoutReal qmax = max(abs(Q), false, "RGN_NOBNDRY");
    ASSERT_GT(qmax, 0.0);
    BOUT_FOR_SERIAL(i, Q.getRegion("RGN_NOBNDRY")) {
      EXPECT_GE(Q[i], -1e-14 * qmax) << i.x() << " " << i.y() << " " << i.z();
    }
  }
}
