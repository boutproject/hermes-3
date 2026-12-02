#include "../include/diamagnetic_boundary.hxx"
#include "../include/domain_balance.hxx"

#include <bout/coordinates.hxx>
#include <bout/mesh.hxx>
#include <bout/vecops.hxx>

namespace bout::ion_energy {
DiamagneticBoundary::DiamagneticBoundary(const Vector3D& supplied,
                                         const VectorMetric& curvature,
                                         bool core_surface_mean, BoutReal mean_pressure,
                                         bool close_targets)
    : current(supplied), radial_flux(zeroFrom(supplied.x)) {
  current.toContravariant();
  auto* mesh = current.getMesh();
  const auto* coord = current.x.getCoordinates();
  const Coordinates::FieldMetric volume =
      coord->J() * coord->dx() * coord->dy() * coord->dz();
  const Field3D ax = coord->J() * current.x;
  for (int x = mesh->xstart - 1; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        radial_flux(x, y, z) = 0.5 * (ax(x, y, z) + ax(x + 1, y, z))
                               * coord->dy()(x, y, z) * coord->dz()(x, y, z);
      }
    }
  }
  if (!mesh->periodicX) {
    for (bool inner : {true, false}) {
      if (inner ? !mesh->firstX() : !mesh->lastX()) {
        continue;
      }
      const int cell = inner ? mesh->xstart : mesh->xend;
      const int guard = inner ? cell - 1 : cell + 1;
      const int face = inner ? guard : cell;
      const bool modified = inner && mesh->periodicY(cell) && core_surface_mean;
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const BoutReal area = coord->dy()(cell, y, z) * coord->dz()(cell, y, z);
          if (modified) {
            radial_flux(face, y, z) =
                0.5 * mean_pressure
                * (coord->J()(cell, y, z) * curvature.x(cell, y, z)
                   + coord->J()(guard, y, z) * curvature.x(guard, y, z))
                * area;
          }
          faces.push_back({cell, y, z, guard, y, false, modified, inner ? -1.0 : 1.0,
                           volume(cell, y, z), ax(cell, y, z) * area,
                           ax(guard, y, z) * area, radial_flux(face, y, z)});
        }
      }
    }
  }
  // DDY uses the field-aligned centered stencil, or its equivalent yup/ydown
  // neighbors. Geometry is Z independent, so scalar corrections transform back.
  const Field3D ay = toFieldAligned(Field3D{coord->J() * current.y}, "RGN_NOX");
  for (bool lower : {true, false}) {
    const int cell = lower ? mesh->ystart : mesh->yend;
    const int guard = lower ? cell - 1 : cell + 1;
    auto range = lower ? mesh->iterateBndryLowerY() : mesh->iterateBndryUpperY();
    for (; !range.isDone(); range++) {
      const int x = range.ind;
      if (x < mesh->xstart || x > mesh->xend) {
        continue;
      }
      for (int z = 0; z < mesh->LocalNz; ++z) {
        const BoutReal area = coord->dx()(x, cell, z) * coord->dz()(x, cell, z);
        const BoutReal a = ay(x, cell, z) * area;
        const BoutReal ag = ay(x, guard, z) * area;
        faces.push_back({x, cell, z, x, guard, true, close_targets, lower ? -1.0 : 1.0,
                         volume(x, cell, z), a, ag,
                         close_targets ? 0.0 : 0.5 * (a + ag)});
      }
    }
  }
}

Field3D DiamagneticBoundary::correction(const Field3D& potential, Pairing pairing) const {
  Field3D result = zeroFrom(potential);
  const Field3D aligned = toFieldAligned(potential, "RGN_NOX");
  Field3D y_correction = zeroFrom(aligned);
  for (const auto& face : faces) {
    if (!face.modified) {
      continue;
    }
    const auto& p = face.aligned ? aligned : potential;
    const BoutReal pb = p(face.x, face.y, face.z);
    const BoutReal pg = p(face.guard_x, face.guard_y, face.z);
    const BoutReal midpoint = 0.5 * (pb + pg);
    BoutReal change;
    if (pairing == Pairing::divergence) {
      change = face.flux - 0.5 * (face.cell_current + face.guard_current);
    } else if (pairing == Pairing::gradient) {
      change = face.flux * (midpoint - pb) - 0.5 * face.cell_current * (pg - pb);
    } else {
      // Div(p*J) has product averages, rather than the cross-products of SBP.
      change =
          midpoint * face.flux - 0.5 * (pb * face.cell_current + pg * face.guard_current);
    }
    auto& output = face.aligned ? y_correction : result;
    output(face.x, face.y, face.z) += face.sign * change / face.volume;
  }
  return result + fromFieldAligned(y_correction, "RGN_NOBNDRY");
}

Field3D DiamagneticBoundary::correctDivergence(Field3D divergence) const {
  bool modified = false;
  for (const auto& face : faces) {
    modified |= face.modified;
  }
  if (modified) {
    divergence += correction(zeroFrom(divergence), Pairing::divergence);
  }
  return divergence;
}

Field3D DiamagneticBoundary::targetFlux(bool lower, bool open_reconstruction) const {
  Field3D result = zeroFrom(current.y);
  result.setDirectionY(YDirectionType::Aligned);
  for (const auto& face : faces) {
    if (face.aligned && (face.sign < 0) == lower) {
      result(face.x, face.y, face.z) =
          face.sign
          * (open_reconstruction ? 0.5 * (face.cell_current + face.guard_current)
                                 : face.flux);
    }
  }
  return fromFieldAligned(result, "RGN_ALL");
}

Field3D DiamagneticBoundary::gradientWork(const Field3D& potential) const {
  Field3D result = current * Grad(potential);
  bool modified = false;
  for (const auto& face : faces) {
    modified |= face.modified;
  }
  if (modified) {
    result += correction(potential, Pairing::gradient);
  }
  return result;
}

Field3D DiamagneticBoundary::energyDivergence(const Field3D& potential) const {
  Field3D result = Div(potential * current);
  bool modified = false;
  for (const auto& face : faces) {
    modified |= face.modified;
  }
  if (modified) {
    result += correction(potential, Pairing::energy);
  }
  return result;
}

std::array<BoutReal, 2>
DiamagneticBoundary::boundaryWork(const Field3D& potential) const {
  const auto aligned = toFieldAligned(potential, "RGN_NOX");
  std::array<BoutReal, 2> result{};
  for (const auto& face : faces) {
    const auto& p = face.aligned ? aligned : potential;
    const BoutReal pb = p(face.x, face.y, face.z);
    const BoutReal pg = p(face.guard_x, face.guard_y, face.z);
    const BoutReal work =
        face.sign
        * (face.modified ? 0.5 * (pb + pg) * face.flux
                         : 0.5 * (pb * face.guard_current + pg * face.cell_current));
    result[0] += work;
    result[1] += std::abs(work);
  }
  return result;
}

std::array<BoutReal, 2> DiamagneticBoundary::sbpResidual(const Field3D& potential) const {
  const Field3D div_work = potential * correctDivergence(Div(current));
  const Field3D grad_work = gradientWork(potential);
  const auto boundary = boundaryWork(potential);
  return {DomainBalance::integral(div_work + grad_work) - boundary[0],
          DomainBalance::integral(abs(div_work) + abs(grad_work)) + boundary[1]};
}
} // namespace bout::ion_energy
