#include "../include/radial_wall.hxx"

#include <bout/mesh.hxx>

#include <array>
#include <cmath>

namespace bout::ion_energy {
namespace {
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

} // namespace bout::ion_energy
