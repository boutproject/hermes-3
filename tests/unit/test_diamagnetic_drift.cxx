
#include "gtest/gtest.h"

#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx" // FakeMesh

#include "../../include/diamagnetic_drift.hxx"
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
using DiamagneticDriftTest = FakeMeshFixture;

#if BOUT_USE_METRIC_3D
// FCI meshes need 3D metrics

// FCI mesh: 8 X points inside the domain (MXG = 2), one Y point, 16 Z points
using DiamagneticDriftFCIMesh = FakeMeshFixture_tmpl<12, 3, 16, true, 2>;

namespace {
/// Smooth function of the indices, periodic in Z
auto smooth(BoutReal a, BoutReal b, BoutReal c) {
  return [a, b, c](const Ind3D& i) {
    const BoutReal z = 2. * PI * i.z() / DiamagneticDriftFCIMesh::nz;
    return 1. + a * std::sin(0.7 * i.x() + 0.3 * i.y()) + b * std::cos(z + 0.2 * i.x())
           + c * std::sin(2. * z);
  };
}
} // namespace

class DiamagneticDriftFCITest : public DiamagneticDriftFCIMesh {
public:
  DiamagneticDriftFCITest() {
    // Magnetic field that is constant in Z on the cells next to the radial
    // boundaries (inside and guard), so that no drift crosses them, with
    // structure inside the domain
    B = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      const int x = i.x();
      if (x <= mesh->xstart or x >= mesh->xend) {
        return 1.0;
      }
      return 1.0
             + 0.3 * std::sin(PI * (x - mesh->xstart) / (mesh->xend - mesh->xstart))
                   * (std::cos(z) + 0.3 * std::sin(2. * z + 0.4 * x));
    });
    J = makeField<Field3D>(smooth(-0.25, 0.2, 0.05));
    setMetric(makeField<Field3D>(smooth(0.2, 0.3, 0.1)));

    // Arbitrary positive temperature and density, and a momentum, including the
    // guard cells
    T = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      return 1.5 + 0.4 * std::cos(0.8 * i.x() + z) + 0.2 * std::sin(2. * z);
    });
    N = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      return 2. + std::sin(0.9 * i.x()) * std::cos(z) + 0.5 * std::sin(3. * z + i.x());
    });
    NV = makeField<Field3D>([](const Ind3D& i) {
      const BoutReal z = 2. * PI * i.z() / nz;
      return 0.3 + std::cos(0.7 * i.x() + 2. * z);
    });
  }
  ~DiamagneticDriftFCITest() override { setFciExbScheme(FciExbScheme::arakawa); }

  /// Metric with the given g_22 and the fixture's J and B, so that
  /// K = sqrt(g_22) / B and J vary on every X-Z plane
  void setMetric(const Field3D& g_22) {
    auto* coord = mesh->getCoordinates();
    const Field3D one{1.0};
    const Field3D zero{0.0};
    coord->setMetricTensorJB(
        ContravariantMetricTensor(one, 1. / g_22, one, zero, zero, zero),
        CovariantMetricTensor(one, g_22, one, zero, zero, zero), J, B);
    coord->setDx(makeField<Field3D>(smooth(0.1, 0.05, 0.0)));
    coord->setDz(0.4 * makeField<Field3D>(smooth(0.05, 0.1, 0.0)));
  }

  /// The state after the component, for one species with charge 1
  Options run(bool bndry_flux) const {
    Options options;
    options["units"]["Tesla"] = 1.0;
    options["units"]["meters"] = 1.0;
    options["diamagnetic_drift"]["bndry_flux"] = bndry_flux;
    DiamagneticDrift component("diamagnetic_drift", options, nullptr);

    Options state;
    state["species"]["i"]["charge"] = 1.0;
    state["species"]["i"]["temperature"] = T;
    state["species"]["i"]["density"] = N;
    state["species"]["i"]["pressure"] = N * T;
    state["species"]["i"]["momentum"] = NV;
    component.declareAllSpecies({"i"});
    component.transform(state);
    return state;
  }

  /// sum over the domain of J dx dz a, relative to the sum of J dx dz |a|
  static BoutReal relativeIntegral(const Field3D& a) {
    const auto* coord = mesh->getCoordinates();
    BoutReal sum = 0.0;
    BoutReal abssum = 0.0;
    BOUT_FOR_SERIAL(i, a.getRegion("RGN_NOBNDRY")) {
      const BoutReal dV = coord->J()[i] * coord->dx()[i] * coord->dz()[i];
      sum += dV * a[i];
      abssum += dV * std::abs(a[i]);
    }
    return sum / abssum;
  }

  /// largest difference of a and b in the domain, relative to the largest |b|
  static BoutReal relativeDifference(const Field3D& a, const Field3D& b) {
    BoutReal diff = 0.0;
    BoutReal scale = 0.0;
    BOUT_FOR_SERIAL(i, a.getRegion("RGN_NOBNDRY")) {
      diff = std::max(diff, std::abs(a[i] - b[i]));
      scale = std::max(scale, std::abs(b[i]));
    }
    return diff / scale;
  }

  static constexpr const char* sources[] = {"density_source", "energy_source",
                                            "momentum_source"};

  Field3D B, J, T, N, NV;
};

TEST_F(DiamagneticDriftFCITest, FluxFormConserves) {
  // No drift through the radial boundaries: the volume integrals of the density,
  // energy and momentum sources vanish
  for (const auto scheme : {FciExbScheme::arakawa, FciExbScheme::centred}) {
    setFciExbScheme(scheme);
    const Options state = run(false);
    for (const auto* source : sources) {
      EXPECT_LT(std::abs(relativeIntegral(get<Field3D>(state["species"]["i"][source]))),
                1e-13)
          << toString(scheme) << " " << source;
    }
  }
}

TEST_F(DiamagneticDriftFCITest, UpwindKeepsPreviousForm) {
  // With upwind the drift is unchanged: 2 [log B, T n / q] sqrt(g_22) / (J B). This
  // advective form misses the compression and does not conserve n, although no
  // drift crosses the radial boundaries (negative control)
  setFciExbScheme(FciExbScheme::upwind);
  const Options state = run(false);
  const auto* coord = mesh->getCoordinates();
  const Field3D previous = 2 * bracket(log(coord->Bxy()), T * N / 1.0, BRACKET_ARAKAWA)
                           * (sqrt(coord->g_22()) / (coord->J() * coord->Bxy()));
  const Field3D source = get<Field3D>(state["species"]["i"]["density_source"]);
  EXPECT_LT(relativeDifference(source, -previous), 1e-14);
  EXPECT_GT(std::abs(relativeIntegral(source)), 1e-3);
}

TEST_F(DiamagneticDriftFCITest, FluxFormEqualsPreviousFormWhenKIsConstant) {
  // With g_22 = B^2, K = sqrt(g_22) / B = 1 and the two forms are the same expression,
  // which checks the sign and the factors 2 and 5/2
  setMetric(B * B);
  setFciExbScheme(FciExbScheme::upwind);
  const Options previous = run(true);
  setFciExbScheme(FciExbScheme::arakawa);
  const Options flux_form = run(true);
  for (const auto* source : sources) {
    EXPECT_LT(relativeDifference(get<Field3D>(flux_form["species"]["i"][source]),
                                 get<Field3D>(previous["species"]["i"][source])),
              1e-12)
        << source;
  }
}
#endif // BOUT_USE_METRIC_3D
