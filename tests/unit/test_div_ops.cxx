#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"

#include <bout/constants.hxx>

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

// Reuse the "standard" fixture for FakeMesh
class DivOpsTest : public FakeMeshFixture_tmpl<7, 5, 3, false, 2>,
                   public testing::WithParamInterface<std::tuple<bool, bool, bool>> {};

TEST_P(DivOpsTest, Div_n_bxGrad_f_B_XPPM) {
  Field3D n = 1.0;
  Field3D f = 1.0;
  auto all = GetParam();
  Div_n_bxGrad_f_B_XPPM(n, f, std::get<0>(all), std::get<1>(all), std::get<2>(all));
}
INSTANTIATE_TEST_SUITE_P(DIVOPS, DivOpsTest,
                         testing::Combine(testing::Bool(), testing::Bool(),
                                          testing::Bool()));

using DivOpsXZTest = FakeMeshFixture_tmpl<9, 5, 8, false, 2>;

TEST_F(DivOpsXZTest, Div_n_g_bxGrad_f_B_XZ_SimultaneousSignFlipOfGAndFIsInvariant) {
  Field3D n = 0.0;
  Field3D g = 0.0;
  Field3D f = 0.0;
  BOUT_FOR_SERIAL(ind, n.getRegion("RGN_ALL")) {
    const BoutReal phase = TWOPI * ind.z() / mesh->LocalNz;
    n[ind] = 1.8 + 0.9 * std::cos(phase) + 0.25 * ind.x();
    g[ind] = 1.4 * std::sin(phase) - 0.6;
    f[ind] = 0.35 * std::cos(phase + 0.3) * (1.0 + 0.15 * ind.x());
  }

  // Since (-g) * (b0 x Grad(-f)) / B == g * (b0 x Grad(f)) / B identically,
  // upwinding on u = v(f) * g must be invariant under (g, f) -> (-g, -f).
  for (bool bndry_flux : {false, true}) {
    const Field3D div_pos_gf = Div_n_g_bxGrad_f_B_XZ(n, g, f, bndry_flux);
    const Field3D div_neg_gf = Div_n_g_bxGrad_f_B_XZ(n, -g, -f, bndry_flux);
    BOUT_FOR_SERIAL(ind, div_pos_gf.getRegion("RGN_NOBNDRY")) {
      EXPECT_DOUBLE_EQ(div_neg_gf[ind], div_pos_gf[ind]);
    }
  }
}

TEST_F(DivOpsXZTest, Div_n_g_bxGrad_f_B_XZ_NegativeGDoesNotDrainZeroCell) {
  Field3D n = 10.0;
  // Empty interior cell surrounded by n = 10 neighbours
  const int ic = 3;
  const int jc = 2;
  const int kc = 0;
  n(ic, jc, kc) = 0.0;

  Field3D g = -2.0;
  Field3D f = 0.0;
  BOUT_FOR_SERIAL(ind, f.getRegion("RGN_ALL")) {
    // Pure Z variation (vU = vD = 0). At kc = 0, df/dz < 0 -> vR = vL < 0,
    // so uR = uL = v * g > 0 transports in +X (in from ic - 1, out to ic + 1).
    f[ind] = -0.7 * std::sin(TWOPI * ind.z() / mesh->LocalNz);
  }

  const Field3D div = Div_n_g_bxGrad_f_B_XZ(n, g, f, true);
  // Upwind reconstruction fills (ic, jc, kc) from ic - 1 with zero MC outflow
  // at the n = 0 local minimum, giving div < 0 (ddt(n) = -div > 0), whereas
  // branching on sign(v) alone took s.L = 10 from ic + 1 and gave div > 0.
  EXPECT_LT(div(ic, jc, kc), -1.0);
}

TEST_F(DivOpsXZTest, Div_n_g_bxGrad_f_B_XZ_ConservesVolumeIntegral) {
  Field3D n = 0.0;
  Field3D g = 0.0;
  Field3D f = 0.0;
  BOUT_FOR_SERIAL(ind, n.getRegion("RGN_ALL")) {
    const BoutReal phase = TWOPI * ind.z() / mesh->LocalNz;
    n[ind] = 1.5 + 1.2 * std::cos(phase) + 0.2 * ind.x();
    g[ind] = std::sin(phase) - 0.5;
    f[ind] = 0.3 * std::cos(phase + 0.4) * (1.0 + 0.1 * ind.x());
  }

  // With bndry_flux = false, interior X-Z sum vanishes at every poloidal row j
  const Field3D div_nobndry = Div_n_g_bxGrad_f_B_XZ(n, g, f, false);
  const auto* coord = mesh->getCoordinates();
  BoutReal max_abs = 0.0;
  for (int j = mesh->ystart; j <= mesh->yend; ++j) {
    BoutReal sum_int = 0.0;
    for (int i = mesh->xstart; i <= mesh->xend; ++i) {
      for (int k = 0; k < mesh->LocalNz; ++k) {
        const BoutReal area_xz =
            coord->J(i, j, k) * coord->dx(i, j, k) * coord->dz(i, j, k);
        sum_int += div_nobndry(i, j, k) * area_xz;
        max_abs = std::max(max_abs, std::abs(div_nobndry(i, j, k)));
      }
    }
    EXPECT_NEAR(sum_int, 0.0, 1e-13);
  }
  EXPECT_GT(max_abs, 1e-2);
}
