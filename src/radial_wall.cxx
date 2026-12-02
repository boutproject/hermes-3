#include "../include/radial_wall.hxx"

#include <bout/boutcomm.hxx>
#include <bout/constants.hxx>
#include <bout/mesh.hxx>
#include <bout/output_bout_types.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace bout::ion_energy {
namespace {
constexpr std::array<const char*, 3> categories{"core", "pf", "outer"};
constexpr std::array<const char*, 4> channels{"chi", "reynolds", "viscous", "other"};

template <typename Function>
void eachWall(Mesh* m, Function function) {
  if (m->periodicX) {
    return;
  }
  if (m->firstX()) {
    function(m->xstart, m->xstart - 1, -1.0, m->periodicY(m->xstart) ? 0 : 1);
  }
  if (m->lastX()) {
    function(m->xend, m->xend, 1.0, 2);
  }
}
} // namespace

BoutReal radialWallArea(const Coordinates& coord, int cell, int guard, int y, int z) {
  return 0.5 * (coord.J()(cell, y, z) + coord.J()(guard, y, z))
         * sqrt(0.5 * (coord.g11()(cell, y, z) + coord.g11()(guard, y, z)))
         * coord.dy()(cell, y, z) * coord.dz()(cell, y, z);
}

std::map<std::string, Field3D> radialWallFaceFluxes(const Field3D& chi_x,
                                                    const Field3D& reynolds_x,
                                                    const Field3D& viscous_x,
                                                    const Field3D& other_x) {
  std::map<std::string, Field3D> result;
  const std::array<const Field3D*, 4> faces{&chi_x, &reynolds_x, &viscous_x, &other_x};
  auto* m = chi_x.getMesh();
  for (size_t n = 0; n < channels.size(); ++n) {
    auto field = zeroFrom(chi_x);
    eachWall(m, [&](int cell, int face, BoutReal sign, int) {
      for (int y = m->ystart; y <= m->yend; ++y) {
        for (int z = m->zstart; z <= m->zend; ++z) {
          field(cell, y, z) = sign * (*faces[n])(face, y, z);
        }
      }
    });
    result.emplace(channels[n], std::move(field));
  }
  return result;
}

void outputRadialWallCurrents(Options& output,
                              const std::map<std::string, Field3D>& currents,
                              const Field3D& phi, const Field3D& psi,
                              const Field3D& slice_source, bool diagnose) {
  auto* m = phi.getMesh();
  const auto* coord = phi.getCoordinates();
  const BoutReal current_unit = SI::qe * get<BoutReal>(output["Nnorm"])
                                * get<BoutReal>(output["Omega_ci"])
                                * pow(get<BoutReal>(output["rho_s0"]), 3);
  const BoutReal power_unit = current_unit * get<BoutReal>(output["Tnorm"]);
  std::array<BoutReal, 3 * 4 * 5> sums{};
  std::array<Field3D, 3> slice_current{zeroFrom(phi), zeroFrom(phi), zeroFrom(phi)};
  Field3D wall_potential = zeroFrom(phi);
  std::vector<BoutReal> closure(static_cast<size_t>(m->LocalNy), 0.0);
  eachWall(m, [&](int cell, int face, BoutReal, int category) {
    const int guard = face == cell ? cell + 1 : cell - 1;
    for (int y = m->ystart; y <= m->yend; ++y) {
      BoutReal phi_w = 0.0, psi_dc = 0.0;
      for (int z = m->zstart; z <= m->zend; ++z) {
        phi_w += 0.5 * (phi(cell, y, z) + phi(guard, y, z));
        psi_dc += 0.5 * (psi(cell, y, z) + psi(guard, y, z));
      }
      phi_w /= m->LocalNz;
      psi_dc /= m->LocalNz;
      for (size_t channel = 0; channel < channels.size(); ++channel) {
        const auto& flux = currents.at(channels[channel]);
        BoutReal dc = 0.0;
        for (int z = m->zstart; z <= m->zend; ++z) {
          dc += flux(cell, y, z);
        }
        dc /= m->LocalNz;
        const auto offset = (static_cast<size_t>(category) * 4 + channel) * 5;
        for (int z = m->zstart; z <= m->zend; ++z) {
          const BoutReal value = flux(cell, y, z);
          sums[offset] += value;
          sums[offset + 1] += std::abs(value - dc);
          sums[offset + 2] += phi_w * value;
          sums[offset + 3] += psi_dc * value;
          sums[offset + 4] +=
              (0.5 * (psi(cell, y, z) + psi(guard, y, z)) - psi_dc) * (value - dc);
          slice_current[static_cast<size_t>(category)](cell, y, z) += dc * m->LocalNz;
          // Viscous and other radial currents are explicitly accounted on
          // both sides of the slice balance; chi solves only current_rhs.
          if (channel < 2) {
            closure[static_cast<size_t>(y)] += value;
          }
          wall_potential(cell, y, z) = phi_w;
        }
      }
    }
  });
  for (const auto& i : slice_source.getRegion("RGN_NOBNDRY")) {
    closure[static_cast<size_t>(i.y())] += slice_source[i] * coord->J()[i]
                                           * coord->dx()[i] * coord->dy()[i]
                                           * coord->dz()[i];
  }
  MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()), MPI_DOUBLE,
                MPI_SUM, BoutComm::get());
  MPI_Allreduce(MPI_IN_PLACE, closure.data(), static_cast<int>(closure.size()),
                MPI_DOUBLE, MPI_SUM, m->getXcomm());
  BoutReal errors[3]{0.0, 0.0, 0.0};
  if (m->firstX()) {
    for (int y = m->ystart; y <= m->yend; ++y) {
      const BoutReal error = closure[static_cast<size_t>(y)] * current_unit;
      errors[0] = std::max(errors[0], std::abs(error));
      errors[1] += error * error;
      errors[2] += 1;
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, errors, 1, MPI_DOUBLE, MPI_MAX, BoutComm::get());
  MPI_Allreduce(MPI_IN_PLACE, errors + 1, 2, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  constexpr std::array<const char*, 5> suffixes{"net", "ac", "phi", "psi_dc", "psi_ac"};
  for (size_t category = 0; category < categories.size(); ++category) {
    for (size_t channel = 0; channel < channels.size(); ++channel) {
      for (size_t term = 0; term < suffixes.size(); ++term) {
        const bool current = term < 2;
        const auto name = std::string{current ? "wall_current_" : "wall_power_"}
                          + categories[category] + "_" + channels[channel] + "_"
                          + suffixes[term];
        set_with_attrs(output[name],
                       sums[(category * 4 + channel) * 5 + term]
                           * (current ? current_unit : power_unit),
                       {{"time_dimension", "t"},
                        {"units", current ? "A" : "W"},
                        {"conversion", 1.0},
                        {"description", "Outward radial wall flux; simulated domain"}});
      }
    }
    if (diagnose) {
      set_with_attrs(output[std::string{"wall_slice_current_"} + categories[category]],
                     slice_current[category],
                     {{"time_dimension", "t"},
                      {"units", "A"},
                      {"conversion", current_unit},
                      {"description", "Per-Y net wall current, repeated over Z; "
                                      "stored in the adjacent boundary cell"}});
    }
  }
  for (const auto& [name, value] :
       {std::pair{"max", errors[0]},
        std::pair{"rms", errors[2] > 0 ? sqrt(errors[1] / errors[2]) : 0.0}}) {
    set_with_attrs(output[std::string{"wall_slice_current_closure_"} + name], value,
                   {{"time_dimension", "t"},
                    {"units", "A"},
                    {"conversion", 1.0},
                    {"description", "Radial chi/Reynolds flux plus the non-X-Z-"
                                    "Reynolds current source integrated per Y slice"}});
  }
  if (diagnose) {
    for (const auto& [channel, field] : currents) {
      set_with_attrs(output["wall_face_current_" + channel], field,
                     {{"time_dimension", "t"},
                      {"units", "A"},
                      {"conversion", current_unit},
                      {"description", "Area-integrated outward wall current; "
                                      "stored in the adjacent boundary cell"}});
    }
    set_with_attrs(output["wall_potential"], wall_potential,
                   {{"time_dimension", "t"},
                    {"units", "V"},
                    {"conversion", get<BoutReal>(output["Tnorm"])}});
  }
}
} // namespace bout::ion_energy
