#pragma once

#include "evolve_vorticity_ion_energy.hxx"

#include <map>
#include <string>

namespace bout::ion_energy {
/// Physical X-face area J sqrt(g11) dy dz, with midpoint geometry.
BoutReal radialWallArea(const Coordinates& coordinates, int cell, int guard, int y,
                        int z);
/// Area-integrated outward currents at owned physical radial wall faces.
/// Values are stored in the adjacent physical cells, not in guard cells.
/// Input X faces use the increasing-coordinate (i+1/2,j,k) convention.
std::map<std::string, Field3D> radialWallFaceFluxes(const Field3D& chi_x,
                                                    const Field3D& reynolds_x,
                                                    const Field3D& viscous_x,
                                                    const Field3D& other_x);

} // namespace bout::ion_energy
