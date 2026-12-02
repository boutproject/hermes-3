#pragma once

#include <bout/field3d.hxx>
#include <bout/vector3d.hxx>
#include <bout/vectormetric.hxx>

#include <array>
#include <vector>

namespace bout::ion_energy {

/// Shared boundary faces for the centered diamagnetic current and its work.
class DiamagneticBoundary {
public:
  DiamagneticBoundary(const Vector3D& current, const VectorMetric& curvature,
                      bool core_surface_mean, BoutReal mean_pressure,
                      bool close_targets = false);
  Field3D correctDivergence(Field3D divergence) const;
  Field3D gradientWork(const Field3D& potential) const;
  Field3D energyDivergence(const Field3D& potential) const;
  /// Local SBP residual and absolute work scale, for a subsequent MPI sum.
  std::array<BoutReal, 2> sbpResidual(const Field3D& potential) const;
  const Field3D& radialFlux() const { return radial_flux; }
  /// Outward target current, stored in adjacent physical cells in mesh coordinates.
  Field3D targetFlux(bool lower, bool open_reconstruction) const;

private:
  struct Face {
    int x, y, z, guard_x, guard_y;
    bool aligned, modified;
    BoutReal sign, volume, cell_current, guard_current, flux;
  };
  Vector3D current;
  Field3D radial_flux;
  std::vector<Face> faces;
  enum class Pairing { divergence, gradient, energy };
  Field3D correction(const Field3D& potential, Pairing pairing) const;
  std::array<BoutReal, 2> boundaryWork(const Field3D& potential) const;
};
} // namespace bout::ion_energy
