#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"

#include <bout/constants.hxx>
#include <bout/difops.hxx>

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

#if BOUT_USE_METRIC_3D
// FCI meshes need 3D metrics

// FCI mesh: 8 X points inside the domain (MXG = 2), one Y point, 16 Z points
class DivOpsFCITest : public FakeMeshFixture_tmpl<12, 3, 16, true, 2> {
public:
  DivOpsFCITest() {
    // A metric that varies in X, Y and Z, with nonuniform dx and dz, so that
    // K = sqrt(g_22) / B and J vary on every X-Z plane
    auto* coord = mesh->getCoordinates();
    const auto smooth = [](BoutReal a, BoutReal b, BoutReal c) {
      return [a, b, c](const Ind3D& i) {
        const BoutReal z = 2. * PI * i.z() / nz;
        return 1. + a * std::sin(0.7 * i.x() + 0.3 * i.y())
               + b * std::cos(z + 0.2 * i.x()) + c * std::sin(2. * z);
      };
    };
    const Field3D g_22 = makeField<Field3D>(smooth(0.2, 0.3, 0.1));
    const Field3D one{1.0};
    const Field3D zero{0.0};
    coord->setMetricTensorJB(
        ContravariantMetricTensor(one, 1. / g_22, one, zero, zero, zero),
        CovariantMetricTensor(one, g_22, one, zero, zero, zero),
        makeField<Field3D>(smooth(0.3, -0.2, 0.15)),
        makeField<Field3D>(smooth(-0.25, 0.2, 0.05)));
    coord->setDx(makeField<Field3D>(smooth(0.1, 0.05, 0.0)));
    coord->setDz(0.4 * makeField<Field3D>(smooth(0.05, 0.1, 0.0)));

    // Arbitrary positive density, including the guard cells
    n = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      return 2. + std::sin(0.9 * i.x()) * std::cos(z) + 0.5 * std::sin(3. * z + i.x());
    });

    // Potential that is constant in Z on the cells next to the radial boundaries
    // (inside and guard), with structure inside the domain
    phi = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      const int x = i.x();
      if (x <= mesh->xstart or x >= mesh->xend) {
        return 0.7;
      }
      return 0.7
             + std::sin(PI * (x - mesh->xstart) / (mesh->xend - mesh->xstart))
                   * (std::cos(z) + 0.4 * std::sin(2. * z + 0.3 * x));
    });
  }
  ~DivOpsFCITest() override { setFciExbScheme(FciExbScheme::upwind); }

  /// sum over the domain of J dx dz a b, relative to the sum of J dx dz |a b|
  static BoutReal relativeIntegral(const Field3D& a, const Field3D& b) {
    const auto* coord = mesh->getCoordinates();
    BoutReal sum = 0.0;
    BoutReal abssum = 0.0;
    BOUT_FOR_SERIAL(i, a.getRegion("RGN_NOBNDRY")) {
      const BoutReal dV = coord->J()[i] * coord->dx()[i] * coord->dz()[i];
      sum += dV * a[i] * b[i];
      abssum += dV * std::abs(a[i] * b[i]);
    }
    return sum / abssum;
  }

  Field3D n, phi;
};

TEST_F(DivOpsFCITest, UpwindIsDefault) {
  EXPECT_EQ(fciExbScheme(), FciExbScheme::upwind);
}

TEST_F(DivOpsFCITest, ArakawaConservesParticles) {
  // No flux through the radial boundaries: the volume integral vanishes for any n and phi
  setFciExbScheme(FciExbScheme::arakawa);
  const Field3D div = Div_n_bxGrad_f_B_XPPM(n, n * phi, false);
  EXPECT_LT(std::abs(relativeIntegral(div, Field3D{1.0})), 1e-13);
}

TEST_F(DivOpsFCITest, ArakawaConservesEnergy) {
  // E x B energy: integral of phi Div(n v_E) vanishes when phi does not vary along
  // the radial boundaries (on the cells next to them). The upwind scheme fails this
  // check (2.5e-2 with these fields)
  setFciExbScheme(FciExbScheme::arakawa);
  const Field3D div = Div_n_bxGrad_f_B_XPPM(n, phi, false);
  EXPECT_LT(std::abs(relativeIntegral(div, Field3D{1.0})), 1e-13);
  EXPECT_LT(std::abs(relativeIntegral(div, phi)), 1e-13);
}

TEST_F(DivOpsFCITest, UpwindConservesParticles) {
  setFciExbScheme(FciExbScheme::upwind);
  const Field3D div = Div_n_bxGrad_f_B_XPPM(n, n * phi, false);
  EXPECT_LT(std::abs(relativeIntegral(div, Field3D{1.0})), 1e-13);
}

TEST_F(DivOpsFCITest, CentredConservesParticles) {
  setFciExbScheme(FciExbScheme::centred);
  const Field3D div = Div_n_bxGrad_f_B_XPPM(n, n * phi, false);
  EXPECT_LT(std::abs(relativeIntegral(div, Field3D{1.0})), 1e-13);
}

TEST_F(DivOpsFCITest, CentredIsLinearInDensity) {
  // Centred face values make the operator linear in n. The MC limiter of the
  // upwind scheme does not (negative control)
  const Field3D n2 = makeField<Field3D>([](const Ind3D& i) {
    const BoutReal z = 2. * PI * i.z() / nz;
    return 1. + std::cos(1.3 * i.x()) * std::sin(2. * z + 0.5);
  });
  const auto nonlinearity = [&]() {
    const Field3D lhs = Div_n_bxGrad_f_B_XPPM(n + 2. * n2, phi, false);
    const Field3D rhs =
        Div_n_bxGrad_f_B_XPPM(n, phi, false) + 2. * Div_n_bxGrad_f_B_XPPM(n2, phi, false);
    BoutReal diff = 0.0;
    BoutReal scale = 0.0;
    BOUT_FOR_SERIAL(i, lhs.getRegion("RGN_NOBNDRY")) {
      diff = std::max(diff, std::abs(lhs[i] - rhs[i]));
      scale = std::max(scale, std::abs(lhs[i]));
    }
    return diff / scale;
  };
  setFciExbScheme(FciExbScheme::centred);
  EXPECT_LT(nonlinearity(), 1e-13);
  setFciExbScheme(FciExbScheme::upwind);
  EXPECT_GT(nonlinearity(), 1e-3);
}

TEST_F(DivOpsFCITest, AdvectiveFormDoesNotConserve) {
  // Negative control: the metric varies enough that the advective form
  // -(K/J)[n, phi], which lacks the compression n Div(v_E), fails both checks
  const auto* coord = mesh->getCoordinates();
  Field3D K = sqrt(coord->g_22()) / coord->Bxy();
  const Field3D advective = -K * bracket(n, phi, BRACKET_ARAKAWA) / coord->J();
  EXPECT_GT(std::abs(relativeIntegral(advective, Field3D{1.0})), 1e-3);
  EXPECT_GT(std::abs(relativeIntegral(advective, phi)), 1e-3);
}
#endif // BOUT_USE_METRIC_3D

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
