#include "../../include/domain_balance.hxx"
#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx"

#include <bout/constants.hxx>
#include <bout/globals.hxx>

using bout::globals::mesh;

using DomainBalanceTest = FakeMeshFixture_tmpl<7, 9, 5, false, 2>;

TEST_F(DomainBalanceTest, PhysicalVolumeAndOutputNormalisation) {
  Field3D field{1e6};
  auto* c = mesh->getCoordinates();
  c->setJ(Coordinates::FieldMetric{2.0}, false);
  BoutReal expected{0.0};
  for (const auto& i : field.getRegion("RGN_NOBNDRY")) {
    field[i] = 1.0 + i.z();
    expected += field[i] * 2.0;
  }
  DomainBalance balance;
  balance.set("particles_i", "input", field);
  balance.set("thermal_i", "content", field);
  balance.set("thermal_i", "rhs", field);
  Options output{{"Nnorm", 3.0}, {"Tnorm", 7.0}, {"rho_s0", 2.0}, {"Omega_ci", 5.0}};
  balance.output(output, "test");
  const auto& particles = output["balance_test_particles_i_input"];
  EXPECT_DOUBLE_EQ(particles.as<BoutReal>(), expected);
  EXPECT_EQ(particles.attributes.at("units").as<std::string>(), "s^-1");
  EXPECT_DOUBLE_EQ(particles.attributes.at("conversion").as<BoutReal>(), 3.0 * 8.0 * 5.0);
  EXPECT_EQ(particles.attributes.at("balance_quantity").as<std::string>(), "particles_i");
  const auto& energy = output["balance_test_thermal_i_content"];
  EXPECT_DOUBLE_EQ(energy.as<BoutReal>(), expected);
  EXPECT_EQ(energy.attributes.at("units").as<std::string>(), "J");
  EXPECT_DOUBLE_EQ(energy.attributes.at("conversion").as<BoutReal>(),
                   SI::qe * 3.0 * 7.0 * 8.0);
  EXPECT_FALSE(output.isSet("balance_test_thermal_i_rhs"));
  balance.clear();
  balance.set("particles_i", "input", zeroFrom(field));
  output = Options{{"Nnorm", 3.0}, {"Tnorm", 7.0}, {"rho_s0", 2.0}, {"Omega_ci", 5.0}};
  balance.output(output, "test");
  EXPECT_DOUBLE_EQ(output["balance_test_particles_i_input"].as<BoutReal>(), 0.0);
}

TEST_F(DomainBalanceTest, TargetsUseOutwardSignsAndExcludeRadialGuards) {
  static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
  Field3D flow{1e6};
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int z = mesh->zstart; z <= mesh->zend; ++z) {
      flow(x, mesh->ystart, z) = -2.0;
      flow(x, mesh->yend + 1, z) = 3.0;
    }
  }
  DomainBalance balance;
  balance.addTargets("particles_i", "target", flow);
  const BoutReal faces =
      (mesh->xend - mesh->xstart + 1) * (mesh->zend - mesh->zstart + 1);
  const auto lower = DomainBalance::target(mesh, true);
  const auto upper = DomainBalance::target(mesh, false);
  EXPECT_DOUBLE_EQ(balance.local.at({"particles_i", "target_" + lower}), 2.0 * faces);
  EXPECT_DOUBLE_EQ(balance.local.at({"particles_i", "target_" + upper}), 3.0 * faces);
  EXPECT_DOUBLE_EQ(balance.local.at({"particles_i", "present_" + lower}), faces);
  EXPECT_DOUBLE_EQ(balance.local.at({"particles_i", "present_" + upper}), faces);
}
