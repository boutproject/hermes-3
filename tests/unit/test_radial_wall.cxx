#include "fake_mesh_fixture.hxx"

#include "../../include/div_ops.hxx"
#include "../../include/radial_wall.hxx"

#include <bout/constants.hxx>
#include <bout/field_factory.hxx>
#include <bout/globals.hxx>
#include <gtest/gtest.h>

using bout::globals::mesh;

using RadialWallTest = FakeMeshFixture_tmpl<10, 10, 8, false, 2, 2>;

TEST_F(RadialWallTest, DecompositionMatchesDirectFaceWorkAndSliceBalance) {
  const auto expression = [&](const char* text) {
    return FieldFactory::get()->create3D(text, nullptr, mesh);
  };
  Field3D chi = expression("x^2*(1+0.2*sin(y)+0.1*cos(z))");
  Field3D phi = expression("0.2*x+0.1*sin(y)");
  Field3D psi = expression("0.3+0.1*sin(z)+0.02*cos(y)");
  bout::ion_energy::applyNeumannPressureBoundary(psi);
  const auto chi_faces = bout::ion_energy::perpendicularFaces(Field3D{1.0}, chi);
  bout::ion_energy::XZFaceFluxes reynolds{expression("0.02*x*sin(z)"), Field3D{0.0}};
  const auto currents = bout::ion_energy::radialWallFaceFluxes(
      -chi_faces.x, -reynolds.x, Field3D{0.0}, Field3D{0.0});
  const Field3D source =
      bout::ion_energy::divergence(chi_faces) + bout::ion_energy::divergence(reynolds);
  for (bool diagnose : {false, true}) {
    Options output{{"Nnorm", 2.0}, {"Tnorm", 3.0}, {"rho_s0", 4.0}, {"Omega_ci", 5.0}};
    bout::ion_energy::outputRadialWallCurrents(output, currents, phi, psi, source,
                                               diagnose);
    const BoutReal conversion = SI::qe * 2 * 3 * 64 * 5;
    BoutReal direct = 0.0, split = 0.0;
    for (bool inner : {true, false}) {
      const int x = inner ? mesh->xstart : mesh->xend;
      const int guard = inner ? x - 1 : x + 1;
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        for (int z = mesh->zstart; z <= mesh->zend; ++z) {
          direct += (0.5 * (phi(x, y, z) + phi(guard, y, z)) + psi(x, y, z))
                    * (currents.at("chi")(x, y, z) + currents.at("reynolds")(x, y, z));
        }
      }
    }
    for (const auto* category : {"core", "pf", "outer"}) {
      for (const auto* channel : {"chi", "reynolds"}) {
        for (const auto* part : {"phi", "psi_dc", "psi_ac"}) {
          split +=
              output[std::string{"wall_power_"} + category + "_" + channel + "_" + part]
                  .as<BoutReal>();
        }
      }
    }
    EXPECT_NEAR(split / conversion, direct, 1e-12);
    EXPECT_LT(output["wall_slice_current_closure_max"].as<BoutReal>(), 1e-25);
    EXPECT_EQ(output.isSet("wall_face_current_chi"), diagnose);
    EXPECT_EQ(output.isSet("wall_potential"), diagnose);
    EXPECT_TRUE(output.isSet("wall_current_pf_viscous_net"));
  }
}

TEST_F(RadialWallTest, ExBFaceCapturePreservesOperatorAndBoundaryPolicy) {
  const auto expression = [&](const char* text) {
    return FieldFactory::get()->create3D(text, nullptr, mesh);
  };
  const auto n = expression("1+0.1*cos(z)+0.1*x");
  const auto phi = expression("0.2*sin(z)+0.1*x*cos(y)");
  for (bool open : {false, true}) {
    ExBWallFluxes faces;
    const auto expected = Div_n_bxGrad_f_B_XPPM(n, phi, open, true, true);
    const auto captured =
        Div_n_bxGrad_f_B_XPPM(n, phi, open, true, true, nullptr, &faces);
    for (const auto& i : expected.getRegion("RGN_NOBNDRY")) {
      EXPECT_DOUBLE_EQ(expected[i], captured[i]);
    }
    if (!open) {
      EXPECT_EQ(max(abs(faces.xz), false), 0.0);
      EXPECT_EQ(max(abs(faces.xy), false), 0.0);
    } else {
      EXPECT_GT(max(abs(faces.xz), false), 0.0);
    }
  }
}
