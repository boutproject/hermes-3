#include <bout/bout.hxx>
#include <bout/boutcomm.hxx>
#include <bout/field_factory.hxx>
#include <bout/mesh.hxx>

#include "evolve_vorticity_ion_energy.hxx"
#include "fv_laplace_xz.hxx"

int main(int argc, char** argv) {
  if (BoutInitialise(argc, argv) != 0) {
    return 1;
  }
  int result = 0;
  try {
    auto* mesh = bout::globals::mesh;
    auto& options = Options::root()["test"];
    auto* factory = FieldFactory::get();
    const auto expression = [&](const char* name, const char* fallback) {
      return factory->create3D(options[name].withDefault(std::string{fallback}), nullptr,
                               mesh);
    };
    Field3D coefficient = expression("coefficient", "1.2 + 0.1*cos(2*pi*x)");
    Field3D rhs = expression("rhs", "sin(z) + 0.3*cos(3*z)*sin(pi*x) + 0.2*x");
    auto* coord = mesh->getCoordinates();
    using Metric = Coordinates::FieldMetric;
    const auto metric = [&](const char* name, const char* fallback) {
#if BOUT_USE_METRIC_3D
      Metric value{expression(name, fallback)};
#else
      Metric value{factory->create2D(options[name].withDefault(std::string{fallback}),
                                     nullptr, mesh)};
#endif
      mesh->communicate_no_slices(value);
      return value;
    };
    if (options["native_geometry"].withDefault(false)) {
      coefficient = Field3D{2.0 / SQ(coord->Bxy())};
    } else {
      coord->setDx(metric("dx", "1 + 0.3*cos(2*pi*x)"));
      coord->setDy(metric("dy", "1 + 0.1*sin(pi*x)"));
      coord->setDz(metric("dz", "0.7"));
      coord->setJ(metric("J", "1.3 + 0.2*sin(pi*x)"));
      coord->setContravariantMetricTensor(ContravariantMetricTensor{
          metric("g11", "1.1 + 0.2*x"), Metric{1.0}, metric("g33", "1.5 + 0.1*x"),
          Metric{0.0}, metric("g13", "0.2 + 0.03*x"), Metric{0.0}});
    }
    mesh->communicate(coefficient);
    const int inner = options["inner_flags"].withDefault(0);
    const int outer = options["outer_flags"].withDefault(0);
    FVLaplaceXZ inverse(coefficient, inner, outer);
    if (!options["self_check_only"].withDefault(false)) {
      auto solution = inverse.solve(rhs);
      for (int refinement = 0; refinement < options["refinements"].withDefault(0);
           ++refinement) {
        const auto defect =
            rhs - bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, solution);
        solution += inverse.solve(defect, &rhs);
      }
      const auto forward = bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, solution);
      const BoutReal relative = max(abs(rhs - forward), true) / max(abs(rhs), true);
      output.write("FV inverse forward relative residual: {:e}\n", relative);
      if (!std::isfinite(relative) || relative > 5e-13) {
        result = 1;
      }
    }
  } catch (const BoutException& error) {
    output_error.write("{}\n", error.what());
    result = 1;
  }
  BoutFinalise();
  return result;
}
