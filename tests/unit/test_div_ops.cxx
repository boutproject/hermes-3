#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/div_ops.hxx"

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

// FakeMesh with open field lines (both targets at every x), boundary regions so that
// applyBoundary fills the guard cells, g23 != 0 so a radial gradient of f drives a
// poloidal flow, and non-uniform J and dy
class ExBTargetFluxTest : public FakeMeshFixture_tmpl<7, 5, 3, false, 2> {
public:
  void SetUp() override {
    static_cast<FakeMesh*>(mesh)->ix_separatrix = 0;
    static_cast<FakeMesh*>(mesh)->createBoundaries();
    auto* coords = mesh->getCoordinates();
    coords->setContravariantMetricTensor(
        ContravariantMetricTensor(1.0, 1.0, 1.0, 0.0, 0.0, 0.5));
    using FieldMetric = Coordinates::FieldMetric;
    coords->setJ(makeField<FieldMetric>([](typename FieldMetric::ind_type& i) {
      return 1.0 + (0.1 * i.x()) + (0.05 * i.y());
    }));
    coords->setDy(makeField<FieldMetric>([](typename FieldMetric::ind_type& i) {
      return 0.8 + (0.03 * i.x()) + (0.1 * i.y());
    }));
  }
};

// ExB_target_fluxes is the target face part of Div_n_bxGrad_f_B_XPPM: in each target
// cell, flux / (J dy) equals the change of the divergence when the boundary fluxes are
// switched on. f depends on x only, so no flux crosses the x boundaries and the
// difference is the target faces alone
TEST_F(ExBTargetFluxTest, ExBTargetFluxesAreTheOperatorTargetTerms) {
  const Field3D n =
      makeField<Field3D>([](Ind3D& i) { return 1.0 + (0.1 * i.x()) + (0.07 * i.y()); });
  const auto* coords = mesh->getCoordinates();

  for (const BoutReal sign : {1.0, -1.0}) {
    SCOPED_TRACE(sign > 0 ? "lower targets" : "upper targets");
    const Field3D f = makeField<Field3D>([sign](Ind3D& i) { return sign * 0.3 * i.x(); });

    const Field3D target_term = Div_n_bxGrad_f_B_XPPM(n, f, true, true, true)
                                - Div_n_bxGrad_f_B_XPPM(n, f, false, true, true);
    const auto fluxes = ExB_target_fluxes(n, f, true);
    const Field3D& lower = fluxes.first;
    const Field3D& upper = fluxes.second;

    int nlower = 0;
    int nupper = 0;
    BOUT_FOR_SERIAL(i, n.getRegion("RGN_NOBNDRY")) {
      EXPECT_GE(lower[i], 0.0);
      EXPECT_GE(upper[i], 0.0);
      if (i.y() != mesh->ystart) {
        EXPECT_EQ(lower[i], 0.0) << i.x() << " " << i.y();
      }
      if (i.y() != mesh->yend) {
        EXPECT_EQ(upper[i], 0.0) << i.x() << " " << i.y();
      }
      const BoutReal volume_factor = coords->J()[i] * coords->dy()[i];
      EXPECT_NEAR((lower[i] + upper[i]) / volume_factor, target_term[i], 1e-12)
          << i.x() << " " << i.y();
      nlower += lower[i] > 1e-6 ? 1 : 0;
      nupper += upper[i] > 1e-6 ? 1 : 0;
    }
    // The flow leaves through one target at every interior x
    const int ncolumns = (mesh->xend - mesh->xstart + 1) * mesh->LocalNz;
    EXPECT_EQ(nlower, sign > 0 ? ncolumns : 0);
    EXPECT_EQ(nupper, sign > 0 ? 0 : ncolumns);
  }
}
