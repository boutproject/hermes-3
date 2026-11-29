#include "fv_laplace_xz.hxx"

#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/coordinates.hxx>
#include <bout/mesh.hxx>

#include <algorithm>
#include <cmath>
#include <limits>

void validateFVLaplaceXZ(const Field3D& coefficient) {
  auto* mesh = coefficient.getMesh();
  const auto* coord = coefficient.getCoordinates();
  int invalid = 0;
  const auto check = [&](const auto& field, int code, bool positive) {
    for (int x = mesh->xstart - 1; x <= mesh->xend + 1; ++x) {
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        const BoutReal reference = field(x, y, 0);
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const BoutReal value = field(x, y, z);
          const BoutReal tolerance = 64 * std::numeric_limits<BoutReal>::epsilon()
                                     * std::max(std::abs(value), std::abs(reference));
          if (!std::isfinite(value) || (positive && value <= 0)
              || std::abs(value - reference) > tolerance) {
            invalid = std::max(invalid, code);
          }
        }
      }
    }
  };
  check(coefficient, 1, true);
  check(coord->J(), 2, true);
  check(coord->dx(), 3, true);
  check(coord->dy(), 4, true);
  check(coord->dz(), 5, true);
  check(coord->g11(), 6, true);
  check(coord->g33(), 7, true);
  check(coord->g13(), 8, false);
  if (mesh->LocalNz != mesh->GlobalNz || mesh->zstart != 0
      || mesh->zend != mesh->LocalNz - 1 || mesh->xstart < 1
      || mesh->xend + 1 >= mesh->LocalNx || mesh->xend - mesh->xstart + 1 < 2) {
    invalid = 9;
  }
  int global_invalid = 0;
  MPI_Allreduce(&invalid, &global_invalid, 1, MPI_INT, MPI_MAX, BoutComm::get());
  if (global_invalid != 0) {
    const char* factors[] = {"",   "coefficient", "J",   "dx",  "dy",
                             "dz", "g11",         "g33", "g13", "mesh layout"};
    throw BoutException("FV X-Z solver requires Z-independent finite coefficients "
                        "and metrics, positive diagonal factors, uniform Z spacing, "
                        "complete local Z lines and at least two local X cells "
                        "with adjacent guards; invalid {}",
                        factors[global_invalid]);
  }
}
