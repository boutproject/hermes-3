#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"

#include <bout/constants.hxx>
#include <bout/difops.hxx>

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
