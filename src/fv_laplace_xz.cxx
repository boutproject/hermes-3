#include "fv_laplace_xz.hxx"

#include "evolve_vorticity_ion_energy.hxx"
#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/fft.hxx>
#include <bout/invert_laplace.hxx>
#include <bout/mesh.hxx>
#include <bout/output.hxx>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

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

namespace {
BoutReal guardSign(int flags, int k) {
  return (flags & (k == 0 ? INVERT_DC_GRAD : INVERT_AC_GRAD)) ? 1.0 : -1.0;
}
} // namespace

FVLaplaceXZ::FVLaplaceXZ(const Field3D& coefficient, int inner_flags, int outer_flags,
                         bool core_ac_flux_closed)
    : mesh(coefficient.getMesh()), coefficient(copy(coefficient)),
      inner_flags(inner_flags), outer_flags(outer_flags),
      nx(mesh->xend - mesh->xstart + 1), ny(mesh->yend - mesh->ystart + 1),
      modes(mesh->LocalNz / 2 + 1),
      constant_null_mode(
          mesh->periodicX
          || ((inner_flags & INVERT_DC_GRAD) && (outer_flags & INVERT_DC_GRAD))),
      core_ac_flux_closed(core_ac_flux_closed) {
  validateFVLaplaceXZ(coefficient);
  radial_solver.setup(mesh->getXcomm(), nx);
  radial_solver.setPeriodic(mesh->periodicX);
  assemble();

  Field3D probe = zeroFrom(coefficient);
  for (const auto& i : probe.getRegion("RGN_NOBNDRY")) {
    // Stateless integer mixing gives the same probe on every decomposition.
    uint64_t hash = 1 + static_cast<uint64_t>(mesh->getGlobalXIndex(i.x()))
                    + 104729ULL * static_cast<uint64_t>(mesh->getGlobalYIndex(i.y()))
                    + 15485863ULL * static_cast<uint64_t>(i.z());
    hash = (hash ^ (hash >> 30)) * 0xbf58476d1ce4e5b9ULL;
    hash = (hash ^ (hash >> 27)) * 0x94d049bb133111ebULL;
    probe[i] =
        static_cast<BoutReal>((hash ^ (hash >> 31)) >> 11) / 9007199254740992.0 - 0.5;
  }
  applyBoundary(probe);
  const auto rhs = bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, probe);
  const auto recovered = solve(rhs);
  const auto residual =
      rhs - bout::ion_energy::Div_a_Grad_perp_XZ(coefficient, recovered);
  std::array<BoutReal, 2> local{max(abs(residual), false), max(abs(rhs), false)},
      global{};
  MPI_Allreduce(local.data(), global.data(), 2, MPI_DOUBLE, MPI_MAX, BoutComm::get());
  self_check_residual =
      global[0] / std::max(global[1], std::numeric_limits<BoutReal>::min());
  output.write("FV X-Z startup self-check relative residual: {:e}\n",
               self_check_residual);
  if (!std::isfinite(self_check_residual) || self_check_residual > 1e-10) {
    throw BoutException("FV X-Z startup self-check failed: relative residual {} > 1e-10",
                        self_check_residual);
  }
}

dcomplex FVLaplaceXZ::coreACMultiplier(int y, int mode) const {
  const auto* coord = coefficient.getCoordinates();
  const int guard = mesh->xstart - 1, cell = mesh->xstart;
  const BoutReal k =
      0.5 * (coefficient(guard, y, 0) + coefficient(cell, y, 0))
      * (coord->J()(guard, y, 0) * coord->g11()(guard, y, 0) * coord->dz()(guard, y, 0)
         + coord->J()(cell, y, 0) * coord->g11()(cell, y, 0) * coord->dz()(cell, y, 0))
      / (coord->dx()(guard, y, 0) + coord->dx()(cell, y, 0)) * coord->dy()(guard, y, 0);
  const BoutReal q = 0.25 * (coefficient(guard, y, 0) + coefficient(cell, y, 0))
                     * (coord->J()(guard, y, 0) * coord->g13()(guard, y, 0)
                        + coord->J()(cell, y, 0) * coord->g13()(cell, y, 0));
  const BoutReal sine =
      2 * mode == mesh->LocalNz ? 0 : sin(2 * PI * mode / mesh->LocalNz);
  const dcomplex t(0, 0.5 * q * coord->dy()(guard, y, 0) * sine);
  // F_x = k*(f_b-f_g) + t*(f_b+f_g); this ghost relation sets AC F_x to zero.
  return (k + t) / (k - t);
}

void FVLaplaceXZ::applyCoreACBoundary(Field3D& field) const {
  if (!core_ac_flux_closed || !mesh->firstX() || !mesh->periodicY(mesh->xstart)) {
    return;
  }
  const int cell = mesh->xstart, guard = cell - 1;
  Array<dcomplex> spectrum(modes), guard_spectrum(modes);
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    bout::fft::rfft(&field(cell, y, 0), mesh->LocalNz, std::begin(spectrum));
    bout::fft::rfft(&field(guard, y, 0), mesh->LocalNz, std::begin(guard_spectrum));
    spectrum[0] = guard_spectrum[0];
    for (int k = 1; k < modes; ++k) {
      spectrum[k] *= coreACMultiplier(y, k);
    }
    bout::fft::irfft(std::begin(spectrum), mesh->LocalNz, &field(guard, y, 0));
    for (int x = 0; x < guard; ++x) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        field(x, y, z) = field(guard, y, z);
      }
    }
  }
}

void FVLaplaceXZ::assemble() {
  lower.reallocate(ny * modes, nx);
  diagonal.reallocate(ny * modes, nx);
  upper.reallocate(ny * modes, nx);
  row_scale.reallocate(ny * modes, nx);
  const auto* coord = coefficient.getCoordinates();
  const auto xface = [&](int x, int y) {
    return 0.5 * (coefficient(x, y, 0) + coefficient(x + 1, y, 0))
           * (coord->J()(x, y, 0) * coord->g11()(x, y, 0) * coord->dz()(x, y, 0)
              + coord->J()(x + 1, y, 0) * coord->g11()(x + 1, y, 0)
                    * coord->dz()(x + 1, y, 0))
           / (coord->dx()(x, y, 0) + coord->dx()(x + 1, y, 0)) * coord->dy()(x, y, 0);
  };
  const auto corner = [&](int x, int y) {
    return 0.25 * (coefficient(x, y, 0) + coefficient(x + 1, y, 0))
           * (coord->J()(x, y, 0) * coord->g13()(x, y, 0)
              + coord->J()(x + 1, y, 0) * coord->g13()(x + 1, y, 0));
  };
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (int k = 0; k < modes; ++k) {
      const int system = (y - mesh->ystart) * modes + k;
      const BoutReal theta = 2 * PI * k / mesh->LocalNz;
      // sin(pi) is mathematically zero: keep the Nyquist matrix real.
      const dcomplex derivative(0, (2 * k == mesh->LocalNz) ? 0 : std::sin(theta));
      for (int x = mesh->xstart; x <= mesh->xend; ++x) {
        const int row = x - mesh->xstart;
        const BoutReal dy = coord->dy()(x, y, 0), dym = coord->dy()(x - 1, y, 0);
        const BoutReal km = xface(x - 1, y), kp = xface(x, y);
        const BoutReal qm = corner(x - 1, y), qp = corner(x, y);
        const BoutReal kz = coefficient(x, y, 0) * coord->J()(x, y, 0)
                            * coord->g33()(x, y, 0) * coord->dx()(x, y, 0)
                            / coord->dz()(x, y, 0) * dy;
        dcomplex a = km - 0.5 * derivative * qm * (dy + dym);
        dcomplex b = -(km + kp) - 4 * kz * SQ(std::sin(theta / 2))
                     + 0.5 * derivative * qm * (dy - dym);
        dcomplex c = kp + derivative * qp * dy;
        if (!mesh->periodicX && mesh->firstX() && row == 0) {
          b += core_ac_flux_closed && mesh->periodicY(mesh->xstart) && k > 0
                   ? coreACMultiplier(y, k) * a
                   : guardSign(inner_flags, k) * a;
          a = 0;
        }
        if (!mesh->periodicX && mesh->lastX() && row == nx - 1) {
          b += guardSign(outer_flags, k) * c;
          c = 0;
        }
        // Pin one DC cell to remove the constant nullspace. The
        // omitted equation follows from compatibility of the volume sum.
        if (constant_null_mode && mesh->firstX() && row == 0 && k == 0) {
          a = c = 0;
          b = 1;
        }
        const BoutReal scale = std::abs(b);
        lower(system, row) = a / scale;
        diagonal(system, row) = b / scale;
        upper(system, row) = c / scale;
        row_scale(system, row) = coord->J()(x, y, 0) * coord->dx()(x, y, 0) * dy
                                 * coord->dz()(x, y, 0) / scale;
      }
    }
  }
  radial_solver.setCoefs(lower, diagonal, upper);
}

void FVLaplaceXZ::applyBoundary(Field3D& field) const {
  mesh->communicate(field);
  if (mesh->periodicX) {
    return;
  }
  Array<dcomplex> spectrum(modes);
  for (int side = 0; side < 2; ++side) {
    if (side == 0 ? !mesh->firstX() : !mesh->lastX()) {
      continue;
    }
    const int x = side == 0 ? mesh->xstart : mesh->xend;
    const int guard = side == 0 ? x - 1 : x + 1;
    const int flags = side == 0 ? inner_flags : outer_flags;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      bout::fft::rfft(&field(x, y, 0), mesh->LocalNz, std::begin(spectrum));
      for (int k = 0; k < modes; ++k) {
        if (side == 0 && core_ac_flux_closed && mesh->periodicY(mesh->xstart) && k > 0) {
          spectrum[k] *= coreACMultiplier(y, k);
        } else {
          spectrum[k] *= guardSign(flags, k);
        }
      }
      bout::fft::irfft(std::begin(spectrum), mesh->LocalNz, &field(guard, y, 0));
      for (int layer = 2; layer <= (side == 0 ? mesh->xstart : mesh->LocalNx - 1 - x);
           ++layer) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          field(x + (side == 0 ? -layer : layer), y, z) = field(guard, y, z);
        }
      }
    }
  }
}

Field3D FVLaplaceXZ::solve(const Field3D& rhs, const Field3D* reference_rhs) {
  if (constant_null_mode) {
    std::vector<BoutReal> local(static_cast<size_t>(2 * ny), 0), global(local.size(), 0);
    const auto* coord = rhs.getCoordinates();
    for (const auto& i : rhs.getRegion("RGN_NOBNDRY")) {
      const auto y = static_cast<size_t>(2 * (i.y() - mesh->ystart));
      const BoutReal volume =
          coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
      const BoutReal weighted = rhs[i] * volume;
      local[y] += weighted;
      local[y + 1] += std::abs(weighted);
      // Subtracting the forward operator introduces cancellation at the
      // original source scale, even when the defect is already roundoff.
      if (reference_rhs != nullptr) {
        local[y + 1] += std::abs((*reference_rhs)[i] * volume);
      }
    }
    MPI_Allreduce(local.data(), global.data(), 2 * ny, MPI_DOUBLE, MPI_SUM,
                  mesh->getXcomm());
    int invalid = 0, global_invalid = 0;
    for (int y = 0; y < ny; ++y) {
      const auto index = static_cast<size_t>(2 * y);
      if (std::abs(global[index])
          > 128 * std::numeric_limits<BoutReal>::epsilon() * global[index + 1]) {
        invalid = 1;
      }
    }
    MPI_Allreduce(&invalid, &global_invalid, 1, MPI_INT, MPI_MAX, BoutComm::get());
    if (global_invalid) {
      throw BoutException("FV X-Z constant null mode requires a zero volume-integrated "
                          "source on every Y slice (periodic X or Neumann DC walls)");
    }
  }
  Matrix<dcomplex> transformed(ny * modes, nx), solution(ny * modes, nx);
  Array<dcomplex> spectrum(modes);
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      bout::fft::rfft(&rhs(x, y, 0), mesh->LocalNz, std::begin(spectrum));
      for (int k = 0; k < modes; ++k) {
        const int system = (y - mesh->ystart) * modes + k, row = x - mesh->xstart;
        transformed(system, row) = spectrum[k] * row_scale(system, row);
        if (constant_null_mode && mesh->firstX() && row == 0 && k == 0) {
          transformed(system, row) = 0;
        }
      }
    }
  }
  radial_solver.solve(transformed, solution);
  if (constant_null_mode) {
    std::vector<BoutReal> local(static_cast<size_t>(ny + 1), 0), global(local.size(), 0);
    local.back() = nx;
    for (int y = 0; y < ny; ++y) {
      for (int row = 0; row < nx; ++row) {
        local[static_cast<size_t>(y)] += solution(y * modes, row).real();
      }
    }
    MPI_Allreduce(local.data(), global.data(), ny + 1, MPI_DOUBLE, MPI_SUM,
                  mesh->getXcomm());
    for (int y = 0; y < ny; ++y) {
      for (int row = 0; row < nx; ++row) {
        solution(y * modes, row) -= global[static_cast<size_t>(y)] / global.back();
      }
    }
  }
  Field3D result = zeroFrom(rhs);
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      for (int k = 0; k < modes; ++k) {
        spectrum[k] = solution((y - mesh->ystart) * modes + k, x - mesh->xstart);
      }
      bout::fft::irfft(std::begin(spectrum), mesh->LocalNz, &result(x, y, 0));
    }
  }
  applyBoundary(result);
  return result;
}
