#include <bout/bout.hxx>
#include <bout/boutcomm.hxx>
#include <bout/field_factory.hxx>
#include <bout/mesh.hxx>

#include "../../unit/fake_solver.hxx"
#include "evolve_vorticity_ion_energy.hxx"
#include "polarisation_drift.hxx"

#include <array>
#include <vector>

int main(int argc, char** argv) {
  if (BoutInitialise(argc, argv) != 0) {
    return 1;
  }
  int result = 0;
  try {
    auto* mesh = bout::globals::mesh;
    auto& options = Options::root();
    auto* factory = FieldFactory::get();
    const auto expression = [&](const char* name) {
      return factory->create3D(options["initial"][name].as<std::string>(), nullptr, mesh);
    };
    std::vector<Options> outputs;
    for (const auto* mode : {"none", "adaptive"}) {
      options["evolve_vorticity_ion_energy"]["phi_relaxation"].force(std::string{mode});
      FakeSolver solver;
      EvolveVorticityIonEnergy recovery("evolve_vorticity_ion_energy", options, &solver);
      PolarisationDrift drift("polarisation_drift", options, &solver);
      const SpeciesInformation species({"e"}, {}, {"d+", "he++"}, {});
      recovery.declareAllSpecies(species);
      drift.declareAllSpecies(species);
      Options state{
          {"species",
           {{"e", {{"charge", -1.0}, {"AA", 1.0 / 1836}, {"pressure", expression("Pe")}}},
            {"d+", {{"charge", 1.0}, {"AA", 2.0}, {"density", expression("Nd")}}},
            {"he++", {{"charge", 2.0}, {"AA", 4.0}, {"density", expression("Nhe")}}}}}};
      recovery.transform(state);
      drift.transform(state);
      Options output{{"Nnorm", 1.0}, {"Tnorm", 1.0}, {"Omega_ci", 1.0}, {"rho_s0", 1.0}};
      recovery.outputVars(output);
      drift.outputVars(output);
      outputs.push_back(std::move(output));
    }
    for (const auto* name : {"phi", "ion_pressure_potential", "Tion"}) {
      const Field3D none = outputs[0][name].as<Field3D>();
      const Field3D adaptive = outputs[1][name].as<Field3D>();
      const BoutReal difference = max(abs(none - adaptive), true);
      if (difference > 1e-9) {
        throw BoutException("Recovery fixed point {} differs by {}", name, difference);
      }
    }
    const int plain_iterations = outputs[0]["ion_phi_iterations"].as<int>();
    const int iterations = outputs[1]["ion_phi_iterations"].as<int>();
    const BoutReal alpha = outputs[1]["ion_phi_relaxation_alpha_min"].as<BoutReal>();
    if (!options["test"]["contracting"].withDefault(false)) {
      if (!(iterations < plain_iterations && alpha < 1)) {
        throw BoutException(
            "Adaptive recovery did not improve: none={}, adaptive={}, alpha={}",
            plain_iterations, iterations, alpha);
      }
    } else if (iterations != plain_iterations || alpha != 1.0) {
      throw BoutException("Contracting recovery changed its full update");
    }
    std::array<BoutReal, 2> low{static_cast<BoutReal>(iterations), alpha}, high = low;
    MPI_Allreduce(MPI_IN_PLACE, low.data(), 2, MPI_DOUBLE, MPI_MIN, BoutComm::get());
    MPI_Allreduce(MPI_IN_PLACE, high.data(), 2, MPI_DOUBLE, MPI_MAX, BoutComm::get());
    if (low != high) {
      throw BoutException("Recovery decisions differ between ranks");
    }
    output.write("RECOVERY {{\"none\":{},\"adaptive\":{},\"alpha_min\":{:.17g}}}\n",
                 plain_iterations, iterations, alpha);
  } catch (const BoutException& error) {
    output_error.write("{}\n", error.what());
    result = 1;
  }
  BoutFinalise();
  return result;
}
