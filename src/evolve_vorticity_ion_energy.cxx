#include <bout/assert.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/coordinates.hxx>
#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/field.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/fv_ops_impl.hxx>
#include <bout/globals.hxx>
#include <bout/initialprofiles.hxx>
#include <bout/invert_pardiv.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/output_bout_types.hxx>
#include <bout/region.hxx>
#include <bout/solver.hxx>
#include <bout/sys/range.hxx>
#include <bout/utils.hxx>
#include <bout/vecops.hxx>

#include "../include/component.hxx"
#include "../include/div_ops.hxx"
#include "../include/evolve_vorticity_ion_energy.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_build_config.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/lagged_max.hxx"
#include "../include/permissions.hxx"
#include "../include/radial_wall.hxx"
#include <bout/field_factory.hxx>

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using bout::globals::mesh;

namespace {
/// Update every physical radial guard column, preserving interior and Y guards.
///
/// @param[in,out] field Field whose owned X-wall guards are overwritten at physical
///                     Y rows and every local Z index, using the field's mesh.
/// @param value Callback returning each guard value in field's units. Called as
///              value(interior_x, step, layer, y, z), where step points outwards
///              (-1 or +1) and layer starts at 1; interior_x is the wall-adjacent cell.
///
/// Returns no value. Periodic X is a no-op. No communication occurs; any further
/// side effects come from the callback.
template <typename Field, typename Value>
void fillRadialGuards(Field& field, Value value) {
  auto* localmesh = field.getMesh();
  if (localmesh->periodicX) {
    return;
  }
  const auto fill = [&](int interior, int step, int count) {
    for (int y = localmesh->ystart; y <= localmesh->yend; ++y) {
      for (int z = 0; z < localmesh->LocalNz; ++z) {
        for (int layer = 1; layer <= count; ++layer) {
          field(interior + (step * layer), y, z) = value(interior, step, layer, y, z);
        }
      }
    }
  };
  if (localmesh->firstX()) {
    fill(localmesh->xstart, -1, localmesh->xstart);
  }
  if (localmesh->lastX()) {
    fill(localmesh->xend, 1, localmesh->LocalNx - localmesh->xend - 1);
  }
}

/// Average a local X-Y line over Z for wall-state and geometry calculations.
///
/// @param field Read-only potential, storage field or 2D/3D metric field.
/// @param x Local radial cell index.
/// @param y Local poloidal cell index.
/// @returns Arithmetic mean over all LocalNz cells, in the input field's units.
///          A 2D field is treated as constant in Z. Uses the global mesh and
///          assumes a complete local Z line; no communication or mutation occurs.
template <typename Field>
BoutReal meanZ(const Field& field, int x, int y) {
  BoutReal mean = 0.0;
  for (int z = 0; z < mesh->LocalNz; ++z) {
    mean += field(x, y, z);
  }
  return mean / mesh->LocalNz;
}

/// Average per-Y wall values over the connected flux surface with J dy weights.
///
/// @param values Read-only wall values indexed by local Y, with LocalNy entries.
///               Only physical Y rows contribute to the average.
/// @param interior Local index of the first interior radial cell at the wall.
/// @param guard Local index of its adjacent radial guard cell.
/// @returns Weighted surface mean in the input values' units, identical on all
///          ranks in mesh->getYcomm(interior). The face weight is the mean of
///          guard/interior J times interior dy, using Z-averaged geometry.
///
/// This MPI collective must be called by every rank in that Y communicator.
/// Callers restrict it to a first-X core surface and assume positive weights.
/// Uses the global mesh; values and geometry are preserved.
BoutReal fluxSurfaceAverage(const std::vector<BoutReal>& values, int interior,
                            int guard) {
  const auto* coord = mesh->getCoordinates();
  BoutReal local[2]{0.0, 0.0};
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    const BoutReal weight =
        0.5 * (meanZ(coord->J(), guard, y) + meanZ(coord->J(), interior, y))
        * meanZ(coord->dy(), interior, y);
    local[0] += weight * values[static_cast<size_t>(y)];
    local[1] += weight;
  }
  BoutReal global[2];
  MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_SUM, mesh->getYcomm(interior));
  return global[0] / global[1];
}

/// Broadcast per-Y wall values into all physical radial guard columns and Z cells.
///
/// @param[in,out] field Destination storage, RHS or diagnostic field. Only radial
///                     guards at physical Y rows on this rank's X walls are written;
///                     interior cells and Y boundary cells retain their values.
/// @param inner Read-only inner wall values in field's units, indexed by local Y.
///              Must contain LocalNy entries when this rank owns the inner wall.
/// @param outer Read-only outer wall values, with the same convention as inner.
///
/// Uses the global mesh without communication. Periodic X leaves field unchanged.
/// Returns no value; the output is written directly into field.
void writeRadialValues(Field3D& field, const std::vector<BoutReal>& inner,
                       const std::vector<BoutReal>& outer) {
  if (mesh->periodicX) {
    return;
  }
  const auto write = [&](int begin, int end, const std::vector<BoutReal>& values) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int x = begin; x < end; ++x) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          field(x, y, z) = values[static_cast<size_t>(y)];
        }
      }
    }
  };
  if (mesh->firstX()) {
    write(0, mesh->xstart, inner);
  }
  if (mesh->lastX()) {
    write(mesh->xend + 1, mesh->LocalNx, outer);
  }
}

/// Visit charged non-electron species through permission-checked option handles.
///
/// @param allspecies Species section; children named "e", without a charge, or
///                   with absolute charge below 1e-5 are skipped.
/// @param func Callback receiving each selected GuardedOptions child by value.
///             It may read or modify species state within its granted permissions.
///
/// Returns no value. Traversal reads options without writing fields or communicating;
/// state changes and other side effects are those of func.
template <typename Function>
void forAllIons(GuardedOptions allspecies, Function func) {
  for (auto& kv : allspecies.getChildren()) {
    if (kv.first == "e") {
      continue; // Skip electrons
    }
    auto species = allspecies[kv.first];

    if (!IS_SET(species["charge"])) {
      continue;
    }
    if (fabs(get<BoutReal>(species["charge"])) < 1e-5) {
      // No charge
      continue;
    }
    func(species);
  }
}
/// Visit charged non-electron species in a read-only options tree.
///
/// @param allspecies Species section, with the same selection as the guarded overload:
///                   skip "e", missing charge, and absolute charge below 1e-5.
/// @param func Callback receiving each selected child as a const Options reference.
///
/// Returns no value. The species tree is preserved and no communication occurs;
/// func may have side effects on other state it captures.
template <typename Function>
void forAllIons(const Options& allspecies, Function func) {
  for (const auto& kv : allspecies.getChildren()) {
    if (kv.first == "e") {
      continue; // Skip electrons
    }
    const auto& species = allspecies[kv.first];

    if (!IS_SET(species["charge"])) {
      continue;
    }
    if (fabs(get<BoutReal>(species["charge"])) < 1e-5) {
      // No charge
      continue;
    }
    func(species);
  }
}

} // namespace

namespace bout::ion_energy {
/// Impose radial Neumann guards on a pressure or pressure-potential field.
///
/// @param[in,out] f Pressure or pressure-potential field. Each owned radial guard
///                 layer copies the wall-adjacent physical cell at the same Y
///                 and Z, retaining pressure fluctuations along the wall.
///
/// Returns no value. Only physical Y rows at physical X walls are written;
/// interior cells and Y guards are preserved. Periodic X is a no-op and no
/// communication occurs.
void applyNeumannPressureBoundary(Field3D& f) {
  fillRadialGuards(f, [&](int x, int, int, int y, int z) { return f(x, y, z); });
}

/// Fill vorticity guards for stress-free or Neumann radial walls.
///
/// @param[in,out] w Vorticity-like field whose owned radial guards are overwritten.
/// @param midpoint_zero True copies minus the wall-adjacent interior value, giving
///                      a zero face midpoint; false copies it with the same sign.
///
/// Returns no value. Every radial layer uses the same adjacent interior cell;
/// only physical Y rows are written. Interior cells and Y guards are preserved,
/// periodic X is a no-op, and no communication occurs.
void applyVorticityWallBoundary(Field3D& w, bool midpoint_zero) {
  fillRadialGuards(w, [&](int x, int, int, int y, int z) {
    return midpoint_zero ? -w(x, y, z) : w(x, y, z);
  });
}

/// Recover the inward wall-face derivative from a stored potential midpoint.
///
/// @param phi_midpoint Arithmetic guard/interior midpoint, usually Z-averaged.
/// @param phi0 Potential of the wall-adjacent interior cell in the same units.
/// @param dx0 Positive x-coordinate width of that interior cell.
/// @returns 2*(phi0 - phi_midpoint)/dx0, directed into the domain at either wall.
///          This is a coordinate derivative; the normal metric is not included.
///
/// No state is changed and no communication occurs.
BoutReal wallInwardDerivative(BoutReal phi_midpoint, BoutReal phi0, BoutReal dx0) {
  // The stored midpoint is the arithmetic mean of a mirrored guard/interior
  // pair. The finite-volume solve determines its wall-face gradient.
  return 2.0 * (phi0 - phi_midpoint) / dx0;
}

namespace {
/// Get or create a mesh-owned region for X faces or X-Z corners.
///
/// @param[in,out] m Mesh supplying index dimensions and owning the cached region.
/// @param name Cache key; an existing region is reused without checking its bounds.
/// @param low Inclusive lower X index, used only when creating the region.
/// @param high Inclusive upper X index, used only when creating the region.
/// @returns A mesh-owned reference covering the requested X range, physical Y
///          rows and all local Z cells, valid for the lifetime of m.
///
/// First use adds to the mesh region registry; no communication occurs. Mesh
/// ownership prevents stale pointer caches when a test mesh is destroyed.
const Region<Ind3D>& faceRegion(Mesh* m, const std::string& name, int low, int high) {
  if (!m->hasRegion3D(name)) {
    m->addRegion3D(name, Region<Ind3D>{low, high, m->ystart, m->yend, 0, m->LocalNz - 1,
                                       m->LocalNy, m->LocalNz});
  }
  return m->getRegion3D(name);
}
/// Get the local X faces adjoining physical cells, including both end faces.
///
/// @param[in,out] m Mesh owning the region cache.
/// @returns Mesh-owned indices xstart-1 through xend, physical Y and all local Z.
///          Index i denotes face (i+1/2,j,k) or corner (i+1/2,j,k+1/2).
///
/// First use creates the ion_energy_xfaces region; no communication occurs.
const Region<Ind3D>& xFaces(Mesh* m) {
  return faceRegion(m, "ion_energy_xfaces", m->xstart - 1, m->xend);
}
/// Get only the physical radial wall faces owned by this rank.
///
/// @param[in,out] m Mesh supplying wall ownership and owning the region cache.
/// @returns Indices at xstart-1 for an owned inner wall and xend for an owned outer
///          wall, at physical Y and all local Z. Periodic X or no owned walls gives
///          an empty region; periodic X uses a static, rather than mesh-owned, region.
///
/// First nonperiodic use creates the ion_energy_walls region in m. No communication
/// occurs, and inter-rank faces are excluded.
const Region<Ind3D>& wallFaces(Mesh* m) {
  if (m->periodicX) {
    static const Region<Ind3D> empty;
    return empty;
  }
  if (!m->hasRegion3D("ion_energy_walls")) {
    Region<Ind3D>::RegionIndices indices;
    for (int x : {m->xstart - 1, m->xend}) {
      if ((x == m->xstart - 1 && m->firstX()) || (x == m->xend && m->lastX())) {
        for (int y = m->ystart; y <= m->yend; ++y) {
          for (int z = 0; z < m->LocalNz; ++z) {
            indices.emplace_back((((x * m->LocalNy) + y) * m->LocalNz) + z, m->LocalNy,
                                 m->LocalNz);
          }
        }
      }
    }
    m->addRegion3D("ion_energy_walls", Region<Ind3D>{indices});
  }
  return m->getRegion3D("ion_energy_walls");
}
/// Interpolate a cell-centred field to the upper X-Z corner with equal weights.
///
/// @param f Read-only 2D or 3D field with valid values at i, xp, zp and xp.zp.
/// @param i Lower-X, lower-Z cell of the four-cell corner stencil.
/// @returns Arithmetic corner mean in f's units; a 2D field is constant in Z.
///
/// Reads supplied guards as needed; no boundary filling, communication or mutation.
template <typename Field>
BoutReal cornerAverage(const Field& f, const Ind3D& i) {
  return 0.25 * (f[i] + f[i.xp()] + f[i.zp()] + f[i.xp().zp()]);
}
/// Construct the symmetric cross-metric contributions to a perpendicular flux.
///
/// @param a Read-only cell-centred coefficient, averaged to the corner.
/// @param f Read-only scalar whose transverse jumps supply the gradients.
/// @param coord Read-only geometry; J*g13 is averaged over the four corner cells.
/// @param i Lower-X, lower-Z cell of the corner stencil.
/// @returns Pair of corner contributions: first to the X flux from Z jumps,
///          second to the Z flux from X jumps. The transverse dy factor is omitted;
///          perpendicularX/Z average these corner values onto faces and apply dy.
///
/// Requires valid stencil values, including guards. No boundary filling,
/// communication or input mutation occurs.
std::pair<BoutReal, BoutReal> crossCorner(const Field3D& a, const Field3D& f,
                                          const Coordinates& coord, const Ind3D& i) {
  const auto x = i.xp(), z = i.zp(), xz = x.zp();
  const auto& J = coord.J();
  const auto& g13 = coord.g13();
  const BoutReal coefficient =
      0.25 * cornerAverage(a, i)
      * (J[i] * g13[i] + J[x] * g13[x] + J[z] * g13[z] + J[xz] * g13[xz]);
  return {0.5 * coefficient * (f[z] - f[i] + f[xz] - f[x]),
          0.5 * coefficient * (f[x] - f[i] + f[xz] - f[z])};
}
/// Area-integrated diagonal X flux, including dy and the physical wall jump.
/// Reads only the two adjoining cells; no boundary filling or communication.
BoutReal perpendicularXDiagonal(const Field3D& a, const Field3D& f,
                                const Coordinates& coord, const Ind3D& i) {
  const auto r = i.xp();
  return 0.5 * (a[i] + a[r])
         * (coord.J()[i] * coord.g11()[i] * coord.dz()[i]
            + coord.J()[r] * coord.g11()[r] * coord.dz()[r])
         * (f[r] - f[i]) / (coord.dx()[i] + coord.dx()[r]) * coord.dy()[i];
}
/// Area-integrated diagonal Z flux, including dy.
/// Reads only the two adjoining cells; no boundary filling or communication.
BoutReal perpendicularZDiagonal(const Field3D& a, const Field3D& f,
                                const Coordinates& coord, const Ind3D& i) {
  const auto r = i.zp();
  return 0.5 * (a[i] + a[r])
         * (coord.J()[i] * coord.g33()[i] * coord.dx()[i]
            + coord.J()[r] * coord.g33()[r] * coord.dx()[r])
         * (f[r] - f[i]) / (coord.dz()[i] + coord.dz()[r]) * coord.dy()[i];
}
/// Combine diagonal and corner cross terms on one increasing-X face.
///
/// @param a Read-only cell-centred coefficient of a*grad_perp(f).
/// @param f Read-only scalar with a valid jump from i to i.xp().
/// @param cross Read-only crossCorner contributions stored at corner indices;
///              cross.x at i and i.zm() must be defined, without a dy factor.
/// @param coord Read-only J, g11 and cell widths at the face stencil.
/// @param i Lower-X cell adjoining face (i+1/2,j,k).
/// @returns Area-integrated flux towards increasing X, including dy and g13.
///
/// No wall closure, boundary filling, communication or input mutation occurs.
BoutReal perpendicularX(const Field3D& a, const Field3D& f, const XZFaceFluxes& cross,
                        const Coordinates& coord, const Ind3D& i) {
  return perpendicularXDiagonal(a, f, coord, i)
         + 0.5 * (cross.x[i] + cross.x[i.zm()]) * coord.dy()[i];
}
/// Combine diagonal and corner cross terms on one increasing-Z face.
///
/// @param a Read-only cell-centred coefficient of a*grad_perp(f).
/// @param f Read-only scalar with a valid jump from i to i.zp().
/// @param cross Read-only crossCorner contributions stored at corner indices;
///              cross.z at i and i.xm() must be defined, without a dy factor.
/// @param coord Read-only J, g33 and cell widths at the face stencil.
/// @param i Lower-Z cell adjoining face (i,j,k+1/2).
/// @returns Area-integrated flux towards increasing Z, including dy and g13.
///
/// No wall closure, boundary filling, communication or input mutation occurs.
BoutReal perpendicularZ(const Field3D& a, const Field3D& f, const XZFaceFluxes& cross,
                        const Coordinates& coord, const Ind3D& i) {
  return perpendicularZDiagonal(a, f, coord, i)
         + 0.5 * (cross.z[i] + cross.z[i.xm()]) * coord.dy()[i];
}
/// Reconstruct the donor-side scalar at a face with the MC slope limiter.
///
/// @tparam direction Stencil direction, X or Z.
/// @param n Read-only cell-centred scalar with a valid three-point donor stencil.
/// @param i Lower-coordinate cell adjoining the requested face.
/// @param velocity Signed face velocity or integrated velocity; only its sign is
///                 used. Positive selects i's right edge; otherwise the upper
///                 neighbour's left edge is used, including when velocity is zero.
/// @returns Reconstructed scalar in n's units, before multiplication by velocity.
///
/// X-face reconstruction can read two radial guard layers. No boundary filling,
/// communication or input mutation occurs.
template <DIRECTION direction>
BoutReal upwind(const Field3D& n, const Ind3D& i, BoutReal velocity) {
  const auto donor = velocity > 0 ? i : i.plus<1, direction>();
  FV::Stencil1D stencil;
  stencil.m = n[donor.template minus<1, direction>()];
  stencil.c = n[donor];
  stencil.p = n[donor.template plus<1, direction>()];
  FV::MC{}(stencil);
  return velocity > 0 ? stencil.R : stencil.L;
}
} // namespace

/// Suppress a flux through physical X walls while retaining all other faces.
///
/// @param[in,out] flux Face fields in the XZFaceFluxes index convention. Only flux.x
///                    at owned physical wall rows and physical Y is set to zero;
///                    flux.z, interior faces and inter-rank faces are preserved.
///
/// Returns no value. Allocates or detaches flux.x storage even for periodic X,
/// whose values are unchanged. May create the mesh's wall-region cache; no
/// communication occurs.
void closeRadialFaces(XZFaceFluxes& flux) {
  flux.x.allocate();
  BOUT_FOR(i, wallFaces(flux.x.getMesh())) { flux.x[i] = 0.0; }
}
/// Construct the shared finite-volume faces for a*grad_perp(f), including g13.
///
/// @param a Read-only cell-centred coefficient at the same location as f.
/// @param f Read-only scalar with valid adjacent guard values and geometry.
/// @returns Area-integrated fluxes, including dy, towards increasing X and Z.
///          x(i,j,k) is face (i+1/2,j,k), defined from xstart-1 through xend;
///          z(i,j,k) is face (i,j,k+1/2), defined on physical cells. Both use
///          physical Y and all local Z; unused guard entries are zero.
///
/// Physical wall gradients are retained. No boundary filling, communication or
/// input mutation occurs; the mesh's face-region cache may be initialised.
XZFaceFluxes perpendicularFaces(const Field3D& a, const Field3D& f) {
  ASSERT0(a.getLocation() == f.getLocation());
  const auto* coord = f.getCoordinates();
  XZFaceFluxes cross{zeroFrom(f), zeroFrom(f)}, flux{zeroFrom(f), zeroFrom(f)};
  BOUT_FOR(i, xFaces(f.getMesh())) {
    const auto value = crossCorner(a, f, *coord, i);
    cross.x[i] = value.first;
    cross.z[i] = value.second;
  }
  BOUT_FOR(i, xFaces(f.getMesh())) { flux.x[i] = perpendicularX(a, f, cross, *coord, i); }
  BOUT_FOR(i, f.getRegion("RGN_NOBNDRY")) {
    flux.z[i] = perpendicularZ(a, f, cross, *coord, i);
  }
  return flux;
}
/// Evaluate div(a*grad_perp(f)) with the shared conservative X-Z face stencil.
///
/// @param a Read-only cell-centred coefficient at the same location as f.
/// @param f Read-only scalar with valid guards for perpendicularFaces.
/// @param bndry_flux True retains geometric physical X-wall fluxes; false sets
///                   only those faces to zero, preserving periodic and inter-rank faces.
/// @returns Divergence per cell volume on physical cells, with unused guards zero.
///
/// No input mutation, boundary filling or communication occurs. Temporary faces
/// may be closed, and mesh face/wall-region caches may be initialised.
Field3D Div_a_Grad_perp_XZ(const Field3D& a, const Field3D& f, bool bndry_flux) {
  auto flux = perpendicularFaces(a, f);
  if (!bndry_flux) {
    closeRadialFaces(flux);
  }
  return divergence(flux);
}
/// Calculate perpendicular kinetic energy consistent with the forward face operator.
///
/// @param a Read-only kinetic-energy coefficient, at the same location as f.
/// @param f Read-only total drift potential, with valid adjacent guard values.
/// @returns 0.5*faceWork(perpendicularFaces(a,f),f) on physical cells, with unused
///          guards zero. Each adjacent face contributes one quarter of its
///          potential jump times integrated flux, divided by cell volume.
///
/// Uses geometric faces, including wall gradients, without wall closure. No input
/// mutation, boundary filling or communication occurs; mesh face-region caches
/// may be initialised.
Field3D kineticEnergyPerp(const Field3D& a, const Field3D& f) {
  // faceWork assigns half the jump*flux to each cell; energy supplies another half.
  return 0.5 * faceWork(perpendicularFaces(a, f), f);
}
/// Take a conservative cell-volume divergence, optionally weighting each face.
///
/// @param flux Read-only area-integrated, increasing-coordinate face fluxes. Each
///             physical cell's two X faces and periodic Z faces must be defined.
/// @param weight Optional read-only cell-centred scalar, averaged arithmetically
///               across each face. Inter-rank guards must already be communicated;
///               physical radial guards are replaced by Neumann values in a copy.
/// @returns Net outward weighted flux divided by J*dx*dy*dz on physical cells,
///          with unused guards zero. nullptr uses the supplied flux without weighting.
///
/// Inputs are preserved. Only the temporary weight copy's guards are changed;
/// no communication or flux closure occurs.
Field3D divergence(const XZFaceFluxes& flux, const Field3D* weight) {
  Field3D result = zeroFrom(flux.x);
  const auto* coord = result.getCoordinates();
  if (weight == nullptr) {
    BOUT_FOR(i, result.getRegion("RGN_NOBNDRY")) {
      result[i] = (flux.x[i] - flux.x[i.xm()] + flux.z[i] - flux.z[i.zm()])
                  / (coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i]);
    }
  } else {
    Field3D w = copy(*weight);
    fillRadialGuards(w, [&](int x, int, int, int y, int z) { return w(x, y, z); });
    BOUT_FOR(i, result.getRegion("RGN_NOBNDRY")) {
      result[i] =
          0.5
          * ((w[i] + w[i.xp()]) * flux.x[i] - (w[i] + w[i.xm()]) * flux.x[i.xm()]
             + (w[i] + w[i.zp()]) * flux.z[i] - (w[i] + w[i.zm()]) * flux.z[i.zm()])
          / (coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i]);
    }
  }
  return result;
}
/// Allocate half of each face's flux-times-potential-jump work to each adjacent cell.
///
/// @param flux Read-only area-integrated fluxes towards increasing X and Z, with
///             both X faces and periodic Z faces of every physical cell defined.
/// @param f Read-only potential with valid neighbours, including wall guards.
/// @returns Half the sum of the four integrated face fluxes times their respective
///          increasing-coordinate jumps in f, divided by J*dx*dy*dz. Defined on
///          physical cells, with unused guards zero.
///
/// No input mutation, boundary filling, communication or flux closure occurs.
Field3D faceWork(const XZFaceFluxes& flux, const Field3D& f) {
  Field3D result = zeroFrom(f);
  const auto* coord = f.getCoordinates();
  BOUT_FOR(i, result.getRegion("RGN_NOBNDRY")) {
    result[i] = 0.5
                * ((f[i.xp()] - f[i]) * flux.x[i] + (f[i] - f[i.xm()]) * flux.x[i.xm()]
                   + (f[i.zp()] - f[i]) * flux.z[i] + (f[i] - f[i.zm()]) * flux.z[i.zm()])
                / (coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i]);
  }
  return result;
}
namespace {
/// Static coefficients of J*R after replacing pure tangential derivatives with
/// diagonal FV divergences. The order is Phi_x*phi_x, Phi_x*phi_z,
/// Phi_z*phi_x, Phi_z*phi_z. These expressions follow by symbolic collection
/// of G_impl-omega*v_E, including the diagonal FV metric-gradient correction.
template <typename Field>
std::array<Field, 8> reynoldsMetricCoefficients(const Field& c) {
  auto* m = c.getMesh();
  ASSERT0(m->xstart >= 2);
  const auto* coord = c.getCoordinates();
  std::array<Field, 8> coeff;
  for (auto& field : coeff) {
    field = zeroFrom(c);
  }
  const Field cJ = c * coord->J();
  const Coordinates::FieldMetric det = coord->g11() * coord->g33() - SQ(coord->g13());
  BOUT_FOR(
      i, faceRegion(m, "ion_energy_reynolds_coefficients", m->xstart - 1, m->xend + 1)) {
    if constexpr (std::is_same_v<Field, Field2D>) {
      if (i.z() != 0) {
        continue;
      }
    }
    const auto derivativeX = [&](const auto& f) {
      return (f[i.xp()] - f[i.xm()]) / (2 * coord->dx()[i]);
    };
    const auto derivativeZ = [&](const auto& f) {
      return (f[i.zp()] - f[i.zm()]) / (2 * coord->dz()[i]);
    };
    const BoutReal A = cJ[i], Ax = derivativeX(cJ), Az = derivativeZ(cJ);
    const BoutReal D = det[i], Dx = derivativeX(det), Dz = derivativeZ(det);
    const BoutReal g11 = coord->g11()[i], g13 = coord->g13()[i], g33 = coord->g33()[i];
    const BoutReal g11x = derivativeX(coord->g11()), g11z = derivativeZ(coord->g11());
    const BoutReal g13x = derivativeX(coord->g13()), g13z = derivativeZ(coord->g13());
    const BoutReal g33x = derivativeX(coord->g33()), g33z = derivativeZ(coord->g33());
    coeff[0][i] = -1.0 / 2.0 * A * g11z - 1.0 / 2.0 * Az * g11;
    coeff[1][i] = -1.0 / 2.0 * A * g11x - A * g13z - 1.0 / 2.0 * Ax * g11 - Az * g13;
    coeff[2][i] = (1.0 / 2.0)
                  * (A * D * g11x * g33 + 2 * A * D * g13 * g33z - A * Dx * g11 * g33
                     - A * Dz * g13 * g33 + Az * D * g13 * g33)
                  / (D * g33);
    coeff[3][i] =
        (1.0 / 2.0) * (A * D * g33z - A * Dx * g13 - A * Dz * g33 - Ax * D * g13) / D;
    coeff[4][i] =
        -1.0 / 2.0 * (A * D * g11x - A * Dx * g11 - A * Dz * g13 - Az * D * g13) / D;
    coeff[5][i] = -1.0 / 2.0
                  * (A * D * g11 * g33z + 2 * A * D * g11x * g13 - A * Dx * g11 * g13
                     - A * Dz * g11 * g33 + Ax * D * g11 * g13)
                  / (D * g11);
    coeff[6][i] = A * g13x + (1.0 / 2.0) * A * g33z + Ax * g13 + (1.0 / 2.0) * Az * g33;
    coeff[7][i] = (1.0 / 2.0) * A * g33x + (1.0 / 2.0) * Ax * g33;
  }
  return coeff;
}

/// Evaluate the shared current using precomputed, immutable metric coefficients.
template <typename Field>
XZFaceFluxes reynoldsFaces(const Field3D& c, const Field3D& vort, const Field3D& phi,
                           const Field3D& psi, const std::array<Field, 8>& coeff) {
  auto* m = phi.getMesh();
  ASSERT0(m->xstart >= 2);
  const auto* coord = phi.getCoordinates();
  const Field3D Phi = phi + psi;
  Field3D phi_corner = zeroFrom(phi), Phi_corner = zeroFrom(phi);
  XZFaceFluxes gradient{zeroFrom(phi), zeroFrom(phi)}, flux{zeroFrom(phi), zeroFrom(phi)};
  BOUT_FOR(i, xFaces(m)) {
    phi_corner[i] = cornerAverage(phi, i);
    Phi_corner[i] = cornerAverage(Phi, i);
    gradient.x[i] = (Phi[i.xp()] - Phi[i] + Phi[i.xp().zp()] - Phi[i.zp()])
                    / (2 * cornerAverage(coord->dx(), i));
    gradient.z[i] = (Phi[i.zp()] - Phi[i] + Phi[i.xp().zp()] - Phi[i.xp()])
                    / (2 * cornerAverage(coord->dz(), i));
  }
  const auto volume = [&](const Ind3D& i) {
    return coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
  };
  // Evaluate each diagonal divergence directly from original potential samples.
  // In particular Lx uses the physical wall-face jumps; no derived guards exist.
  const auto Lx = [&](const Ind3D& i) {
    return (perpendicularXDiagonal(c, Phi, *coord, i)
            - perpendicularXDiagonal(c, Phi, *coord, i.xm()))
           / volume(i);
  };
  const auto Lz = [&](const Ind3D& i) {
    return (perpendicularZDiagonal(c, Phi, *coord, i)
            - perpendicularZDiagonal(c, Phi, *coord, i.zm()))
           / volume(i);
  };
  const auto bilinear = [&](const auto& coefficients, size_t offset, const Ind3D& i,
                            const Ind3D& r, BoutReal hx, BoutReal hz, BoutReal px,
                            BoutReal pz) {
    return 0.5
           * ((coefficients[offset + 0][i] + coefficients[offset + 0][r]) * hx * px
              + (coefficients[offset + 1][i] + coefficients[offset + 1][r]) * hx * pz
              + (coefficients[offset + 2][i] + coefficients[offset + 2][r]) * hz * px
              + (coefficients[offset + 3][i] + coefficients[offset + 3][r]) * hz * pz);
  };
  BOUT_FOR(i, xFaces(m)) {
    const auto r = i.xp();
    const BoutReal J = 0.5 * (coord->J()[i] + coord->J()[r]);
    const BoutReal dz = 0.5 * (coord->dz()[i] + coord->dz()[r]);
    const BoutReal dx = 0.5 * (coord->dx()[i] + coord->dx()[r]);
    const BoutReal velocity = J * (phi_corner[i] - phi_corner[i.zm()]);
    const BoutReal px = (phi[r] - phi[i]) / dx;
    const BoutReal pz = velocity / (J * dz);
    const BoutReal hx = (Phi[r] - Phi[i]) / dx;
    const BoutReal hz = (Phi_corner[i] - Phi_corner[i.zm()]) / dz;
    const BoutReal hxz = (gradient.x[i] - gradient.x[i.zm()]) / dz;
    const BoutReal cf = 0.5 * (c[i] + c[r]);
    const BoutReal g11 = 0.5 * (coord->g11()[i] + coord->g11()[r]);
    const BoutReal g13 = 0.5 * (coord->g13()[i] + coord->g13()[r]);
    const BoutReal g33 = 0.5 * (coord->g33()[i] + coord->g33()[r]);
    const BoutReal tangential = 0.5 * (Lz(i) + Lz(r));
    const BoutReal R = -J * cf * (g11 * px + g13 * pz) * hxz
                       - J * (g13 / g33) * px * tangential
                       + bilinear(coeff, 0, i, r, hx, hz, px, pz);
    // The same velocity multiplies omega and the tangential FV diagonal part.
    // Central omega would cancel that part exactly, including at shared faces.
    flux.x[i] =
        (velocity * (upwind<DIRECTION::X>(vort, i, velocity) - tangential) + dz * R)
        * coord->dy()[i];
  }
  BOUT_FOR(i, phi.getRegion("RGN_NOBNDRY")) {
    const auto r = i.zp();
    // Retain the existing integrated Z velocity, including its cell-centred J.
    const BoutReal J = coord->J()[i];
    const BoutReal dx = coord->dx()[i];
    const BoutReal dz = 0.5 * (coord->dz()[i] + coord->dz()[r]);
    const BoutReal velocity = J * (phi_corner[i.xm()] - phi_corner[i]);
    const BoutReal px = -velocity / (J * dx);
    const BoutReal pz = (phi[r] - phi[i]) / dz;
    const BoutReal hx = (Phi_corner[i] - Phi_corner[i.xm()]) / dx;
    const BoutReal hz = (Phi[r] - Phi[i]) / dz;
    const BoutReal hxz = (gradient.z[i] - gradient.z[i.xm()]) / dx;
    const BoutReal cf = 0.5 * (c[i] + c[r]);
    const BoutReal g11 = 0.5 * (coord->g11()[i] + coord->g11()[r]);
    const BoutReal g13 = 0.5 * (coord->g13()[i] + coord->g13()[r]);
    const BoutReal g33 = 0.5 * (coord->g33()[i] + coord->g33()[r]);
    const BoutReal tangential = 0.5 * (Lx(i) + Lx(r));
    const BoutReal R = J * cf * (g13 * px + g33 * pz) * hxz
                       + J * (g13 / g11) * pz * tangential
                       + bilinear(coeff, 4, i, r, hx, hz, px, pz);
    flux.z[i] =
        (velocity * (upwind<DIRECTION::Z>(vort, i, velocity) - tangential) + dx * R)
        * coord->dy()[i];
  }
  return flux;
}
} // namespace

/// Construct full-vorticity MC advection plus the compact central remainder R.
///
/// @param c Static Boussinesq coefficient, with valid geometry and guards.
/// @param vort Full physical vorticity, with two valid radial MC guard layers.
/// @param phi Electric potential, with communicated guards and reflected walls.
/// @param psi Pressure potential, with communicated guards and Neumann radial walls.
/// @returns Area-integrated increasing-coordinate faces including dy: X indices
///          xstart-1..xend, Z on physical cells; unused entries are zero.
///
/// R reads only one radial guard layer of the input potentials. Tangential
/// diagonal FV divergences are evaluated from those samples, never extrapolated
/// or communicated. The MC stencil of vort still reads two layers. Reflected
/// phi wall midpoints make the advective X-wall velocity zero; R retains the same
/// two-point normal wall gradients as perpendicularFaces and their Z differences.
/// No wall closure, input mutation, boundary filling or communication occurs.
/// This standalone entry computes geometry coefficients locally; the component
/// precomputes them once in its constructor and uses the same evaluator.
/// Coefficient gradients use two supplied geometry/coefficient guard layers;
/// no derived field guard values are filled or read by the current evaluator.
XZFaceFluxes reynoldsFaceFluxes(const Field3D& c, const Field3D& vort, const Field3D& phi,
                                const Field3D& psi) {
  return reynoldsFaces(c, vort, phi, psi, reynoldsMetricCoefficients(c));
}
} // namespace bout::ion_energy

using bout::ion_energy::Div_a_Grad_perp_XZ;

EvolveVorticityIonEnergy::EvolveVorticityIonEnergy(std::string name, Options& alloptions,
                                                   Solver* solver)
    : NamedComponent(
          name,
          {readOnly("species:{all_species}:charge"),
           readIfSet("species:{charged}:velocity", Regions::Interior),
           readIfSet("species:{charged}:momentum", Regions::Interior),

           // Electron inputs
           readOnly("species:e:pressure", Regions::Interior), readIfSet("species:e:AA"),
           // Electron outputs
           readWrite("species:e:energy_source"),
           // Ion inputs
           readOnly("species:{ions}:density", Regions::Interior),
           readOnly("species:{ions}:AA"),
           // Ion outputs
           readWrite("species:{ions}:pressure"), readWrite("species:{ions}:temperature"),
           // Fields
           readWrite("fields:vorticity"), readWrite("fields:phi"),
           readWrite("fields:ion_boussinesq_coefficient"),
           readWrite("fields:ion_pressure_potential"),
           readWrite("fields:ion_mass_density"), readWrite("fields:ion_reynolds_x"),
           readWrite("fields:ion_reynolds_z"), readWrite("fields:DivJReynolds"),
           readWrite("fields:DivJdia"), readWrite("fields:ion_wall_rate"),
           readWrite("fields:ion_viscous_x"), readWrite("fields:ion_diamagnetic_x")}),
      floor_recovery(alloptions),
      parallel_cooling(alloptions[name], alloptions["units"]) {

  auto& options = alloptions[name];
  if (floor_recovery.enabled) {
    setPermissions(
        readIfSet("species:{all_species}:floor_density_source", Regions::Interior));
    setPermissions(
        readIfSet("species:{all_species}:floor_energy_source", Regions::Interior));
  }
  // Conservative drift is an explicit companion, not an implicit second RHS.
  int drift_count = 0;
  std::vector<std::string> enabled;
  const Options& scheduler =
      alloptions.isSet("components") ? alloptions : alloptions["hermes"];
  if (scheduler.isSet("components")) {
    for (const auto& item : strsplit(scheduler["components"].as<std::string>(), ',')) {
      enabled.push_back(trim(item, " \t\r\n()"));
    }
  }
  for (const auto& [component_name, section] : alloptions.getChildren()) {
    if (!enabled.empty()
        && std::find(enabled.begin(), enabled.end(), component_name) == enabled.end()) {
      continue;
    }
    const std::string component_type =
        section.isSet("type") ? section["type"].as<std::string>() : component_name;
    if (component_type == "polarisation_drift") {
      if (section["implementation"].withDefault(std::string{"legacy"})
          != "conservative") {
        throw BoutException("evolve_vorticity_ion_energy requires "
                            "polarisation_drift:implementation=conservative");
      }
      ++drift_count;
    }
  }
  if (drift_count != 1) {
    throw BoutException("evolve_vorticity_ion_energy requires exactly one enabled "
                        "conservative polarisation_drift component");
  }
  for (const auto* key : {"polarisation_ac_boundary", "polarisation_corrections"}) {
    if (options.isSet(key)) {
      throw BoutException("{}:{} moved to the conservative polarisation_drift section",
                          name, key);
    }
  }
  if (options.isSection("polarisation_laplacian")
      && !options["polarisation_laplacian"].getChildren().empty()) {
    throw BoutException("{}:polarisation_laplacian moved to polarisation_drift:laplacian",
                        name);
  }

  const Options& units = alloptions["units"];
  const BoutReal Nnorm = units["inv_meters_cubed"];
  const BoutReal Tnorm = units["eV"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();
  const BoutReal Bnorm = units["Tesla"];
  const BoutReal Lnorm = units["meters"];

  using bout::ion_energy::PolarisationACBoundary;
  using bout::ion_energy::RadialBoundary;
  radial_model.walls = !mesh->periodicX;
  radial_model.mode = options["radial_boundary"]
                          .doc("Radial wall model: fixed, free_slip, no_slip, "
                               "no_slip_core_average or no_slip_core_zero_current")
                          .withDefault(RadialBoundary::fixed);
  core_psi_wall = options["core_psi_wall"]
                      .doc("Core pressure-potential wall: neumann or surface_mean_dc")
                      .withDefault(bout::ion_energy::CorePsiWall::neumann);
  core_diamagnetic_face = options["core_diamagnetic_face"]
                              .doc("Core diamagnetic current face: open or surface_mean")
                              .withDefault(bout::ion_energy::CoreDiamagneticFace::open);
  core_reynolds_ac = options["core_reynolds_ac"]
                         .doc("Core Reynolds AC current: open or closed")
                         .withDefault(bout::ion_energy::CoreReynoldsAC::open);
  const auto target_current = options["diamagnetic_target_current"]
                                  .doc("Diamagnetic target current: open or closed")
                                  .withDefault(std::string{"open"});
  if (target_current != "open" && target_current != "closed") {
    throw BoutException("diamagnetic_target_current must be open or closed");
  }
  close_diamagnetic_targets = target_current == "closed";
  const bool hybrid_option =
      core_psi_wall != bout::ion_energy::CorePsiWall::neumann
      || core_diamagnetic_face != bout::ion_energy::CoreDiamagneticFace::open
      || core_reynolds_ac != bout::ion_energy::CoreReynoldsAC::open;
  if (hybrid_option && radial_model.mode != RadialBoundary::no_slip_core_average
      && radial_model.mode != RadialBoundary::no_slip_core_zero_current) {
    throw BoutException("Core wall options require no_slip_core_average or "
                        "no_slip_core_zero_current");
  }
  if (mesh->LocalNz != mesh->GlobalNz || mesh->zstart != 0
      || mesh->zend != mesh->LocalNz - 1) {
    throw BoutException("Ion-energy wall means require complete local Z lines");
  }
  core_wall_owner = radial_model.walls && mesh->firstX() && mesh->periodicY(mesh->xstart);
  uniform_core_wall = radial_model.mode == RadialBoundary::no_slip_core_average
                      || radial_model.mode == RadialBoundary::no_slip_core_zero_current;
  if (uniform_core_wall) {
    int present = core_wall_owner ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &present, 1, MPI_INT, MPI_MAX, BoutComm::get());
    if (!present) {
      output_info.write("{}: no core wall; using no_slip\n", name);
      uniform_core_wall = false;
      radial_model.mode = RadialBoundary::no_slip;
    }
  }
  radial_model.evolve_wall_potential =
      radial_model.mode == RadialBoundary::no_slip || uniform_core_wall;
  radial_model.vorticity_wall_zero = radial_model.mode == RadialBoundary::free_slip;
  radial_model.viscous_wall_flux = radial_model.vorticity_wall_zero;
  radial_model.core_flux_surface_average = core_wall_owner && !uniform_core_wall;

  // These flags are owned by the wall model, including when X is periodic.
  // Reject before creating a solver, which would otherwise consume the setting.
  for (const auto* section : {"laplacian"}) {
    for (const auto* key : {"inner_boundary_flags", "outer_boundary_flags"}) {
      if (options[section][key].isSet()) {
        throw BoutException("{}:{} is controlled by radial_boundary", section, key);
      }
    }
  }
  auto& vort_options = Options::root()["Vort"];
  for (const auto* key : {"bndry_xin", "bndry_xout"}) {
    if (vort_options[key].isSet()) {
      throw BoutException("Vort:{} is controlled by radial_boundary", key);
    }
  }
  auto& evolve_boundary = vort_options["evolve_bndry"];
  if (evolve_boundary.isSet() && !evolve_boundary.as<bool>()) {
    throw BoutException("radial_boundary requires Vort:evolve_bndry=true");
  }
  if (radial_model.evolve_wall_potential) {
    const BoutReal kappa_SI =
        options["phi_boundary_velocity"]
            .doc("Required finite positive velocity relaxing the mean wall-normal "
                 "E-field to zero for radial_boundary=no_slip [m/s].")
            .as<BoutReal>();
    if (!std::isfinite(kappa_SI) || kappa_SI <= 0.0) {
      throw BoutException("radial_boundary=no_slip requires finite positive "
                          "phi_boundary_velocity");
    }
    radial_model.phi_boundary_velocity = kappa_SI / (Lnorm * Omega_ci);
  }
  if (radial_model.walls) {
    if (mesh->xstart < 2) {
      throw BoutException("radial_boundary requires two radial guard cells");
    }
    evolve_boundary.force(true, "evolve_vorticity_ion_energy");
    wall_rate_inner.resize(static_cast<size_t>(mesh->LocalNy), 0.0);
    wall_rate_outer.resize(static_cast<size_t>(mesh->LocalNy), 0.0);
    // Own a no-op boundary configuration before moving the original Vort
    // boundary operators into the physical-vorticity field. Swap only the
    // FieldData metadata: solver pointers to Vort and ddt(Vort) stay valid.
    const std::string storage_name = name + "_boundary_storage";
    Options::root()[storage_name]["bndry_all"].force(std::string{"none"});
    vorticity.setBoundary(storage_name);
  }
  output_info.write(
      "{}: radial_boundary={}, walls={}, "
      "evolve_wall_potential={}, vorticity_wall_zero={}, viscous_wall_flux={}, "
      "core_flux_surface_average={}, "
      "phi_boundary_velocity(normalised)={}, phi_flags={}\n",
      name, toString(radial_model.mode), radial_model.walls,
      radial_model.evolve_wall_potential, radial_model.vorticity_wall_zero,
      radial_model.viscous_wall_flux, radial_model.core_flux_surface_average,
      radial_model.phi_boundary_velocity, radial_model.phi_flags);

  // Evolve the vorticity and ion energy in time
  solver->add(Vort, "Vort");
  solver->add(Eion, "Eion");

  if (options.isSet("initial_phi")) {
    phi = FieldFactory::get()->create3D(
        options["initial_phi"]
            .doc("Initial potential expression in units of Tnorm")
            .as<std::string>(),
        nullptr, mesh);
    phi_guess = copy(phi);
  }

  if (radial_model.walls) {
    swap(static_cast<FieldData&>(Vort), static_cast<FieldData&>(vorticity));
    ddt(Vort).copyBoundary(Vort);
    initialiseBoundaryState();
    projectCoreBoundaryState();
  }

  const auto* coord = mesh->getCoordinates();

  average_atomic_mass = options["average_atomic_mass"]
                            .doc("Fixed reference atomic mass for the Boussinesq "
                                 "polarisation coefficient")
                            .withDefault<BoutReal>(2.0); // Deuterium

  poloidal_flows =
      options["poloidal_flows"].doc("Include poloidal ExB flow").withDefault<bool>(false);
  phi_dissipation = options["phi_dissipation"]
                        .doc("Numerically damp parallel potential variations using "
                             "the completed collective sound_speed")
                        .withDefault<bool>(false);

  density_floor = options["density_floor"].doc("Minimum density floor").withDefault(1e-7);
  ASSERT0(density_floor > 1e-16); // Needs to be non-zero

  // Match vorticity's physical units, scalar coefficient and guards.
  include_viscosity = options.isSet("viscosity");
  viscosity =
      options["viscosity"].doc("Kinematic viscosity [m^2/s]").withDefault<BoutReal>(0.0)
      / (Lnorm * Lnorm * Omega_ci);
  viscosity.applyBoundary("dirichlet");

  hyper_z = options["hyper_z"].doc("Hyper-viscosity in Z. < 0 -> off").withDefault(-1.0);

  // Keep the physical coefficient at radial faces. Dirichlet coefficient guards
  // would cancel nu at the wall and suppress even the free-slip viscous flux.
  if (radial_model.walls) {
    fillRadialGuards(viscosity,
                     [&](int x, int, int, int y, int z) { return viscosity(x, y, z); });
  }
  mesh->communicate(viscosity);
  if (include_viscosity) {
    setPermissions(readIfSet("species:e:density", Regions::Interior));
  }
  // Add phi to restart files so that the value in the boundaries
  // is restored on restart. This is done even when phi is not evolving,
  // so that phi can be saved and re-loaded

  // Coefficients for Boussinesq solve
  boussinesq_coeff = average_atomic_mass / SQ(coord->Bxy());
  reynolds_coefficients = bout::ion_energy::reynoldsMetricCoefficients(boussinesq_coeff);

  phi_solver = options["phi_solver"]
                   .doc("Recovery inverse: spectral or fv")
                   .withDefault(std::string{"spectral"});
  if (phi_solver != "spectral" && phi_solver != "fv") {
    throw BoutException("phi_solver must be spectral or fv");
  }
  output.write("evolve_vorticity_ion_energy: phi_solver={}\n", phi_solver);
  if (phi_solver == "fv") {
    phiFVSolver = std::make_unique<FVLaplaceXZ>(Field3D{boussinesq_coeff});
  } else {
    phiSolver = Laplacian::create(&options["laplacian"]);
    phiSolver->setCoefC(boussinesq_coeff);
    if (radial_model.walls) {
      phiSolver->setInnerBoundaryFlags(radial_model.phi_flags);
      phiSolver->setOuterBoundaryFlags(radial_model.phi_flags);
    }
  }

  // Coupled pressure/potential recovery settings
  const auto relaxation = options["phi_relaxation"]
                              .doc("Boundary pressure relaxation: none or adaptive")
                              .withDefault(std::string{"adaptive"});
  if (relaxation != "none" && relaxation != "adaptive") {
    throw BoutException("phi_relaxation must be none or adaptive");
  }
  phi_relaxation_adaptive = relaxation == "adaptive";
  phi_relaxation_min = options["phi_relaxation_min"]
                           .doc("Minimum adaptive boundary pressure relaxation factor")
                           .withDefault(0.2);
  if (!std::isfinite(phi_relaxation_min) || phi_relaxation_min <= 0
      || phi_relaxation_min > 1) {
    throw BoutException("phi_relaxation_min must be finite and in (0,1]");
  }
  phi_max_iterations = options["phi_max_iterations"]
                           .doc("Maximum number of finite-volume potential iterations")
                           .withDefault(100);
  phi_atol = options["phi_atol"]
                 .doc("Potential scale in the relative recovery criterion [eV]")
                 .withDefault(1.0)
             / Tnorm;
  phi_rtol =
      options["phi_rtol"].doc("phi convergence relative tolerance").withDefault(1e-3);
  vort_atol = options["vort_atol"]
                  .doc("Absolute tolerance on the normalised forward vorticity residual")
                  .withDefault(1e-10);
  phi_accept_factor = iterationAcceptanceFactor(options["phi_accept_factor"].doc(
      "Accept recovery cap errors up to this multiple of "
      "tolerance; inf always accepts, 1 requires tolerance"));
  if (phi_max_iterations < 1 || !std::isfinite(phi_atol) || phi_atol <= 0
      || !std::isfinite(phi_rtol) || phi_rtol <= 0 || !std::isfinite(vort_atol)
      || vort_atol <= 0 || std::isnan(phi_accept_factor) || phi_accept_factor < 1) {
    throw BoutException("Potential recovery requires phi_max_iterations >= 1, finite "
                        "positive tolerances and phi_accept_factor >= 1 (or inf)");
  }

  phi_reset_initial_guess = options["phi_reset_initial_guess"]
                                .doc("Reset the initial phi guess to the last output "
                                     "value. Removes dependence on "
                                     "previous calls.")
                                .withDefault<bool>(false);

  // Read curvature vector
  try {
    Curlb_B.covariant = false; // Contravariant
    mesh->get(Curlb_B, "bxcv");

  } catch (BoutException& e) {
    try {
      // May be 2D, reading as 3D
      Vector2D curv2d;
      curv2d.covariant = false;
      mesh->get(curv2d, "bxcv");
      Curlb_B = curv2d;
    } catch (BoutException& e) {
      output_warn.write("No curvature vector in input grid");
      Curlb_B = 0.0;
    }
  }

  if (Options::root()["mesh"]["paralleltransform"]["type"].as<std::string>()
      == "shifted") {
    Field2D I;
    mesh->get(I, "sinty");
    Curlb_B.z += I * Curlb_B.x;
  }

  Curlb_B.x /= Bnorm;
  Curlb_B.y *= SQ(Lnorm);
  Curlb_B.z *= SQ(Lnorm);

  Curlb_B *= 2. / coord->Bxy();
  initialiseCoreGeometry();

  diagnose =
      options["diagnose"].doc("Output additional diagnostics?").withDefault<bool>(false);

  const BoutReal source_normalisation = SI::qe * Nnorm * Tnorm * Omega_ci; // [W/m^3]

  external_heating = options["external_heating"]
                         .doc("Heating source in [W/m^3]")
                         .withDefault(Field3D{0.0})
                     / source_normalisation;
  if (options["source_only_in_core"]
          .doc("Zero external_heating outside the closed field-line region?")
          .withDefault<bool>(false)) {
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      if (!mesh->periodicY(x)) {
        for (int y = mesh->ystart; y <= mesh->yend; ++y) {
          for (int z = mesh->zstart; z <= mesh->zend; ++z) {
            external_heating(x, y, z) = 0.0;
          }
        }
      }
    }
  }
}

void EvolveVorticityIonEnergy::acceptWarmStart() {
  if (!have_solution) {
    return; // No converged recovery yet: keep the initial or restart guess
  }
  phi_guess = copy(phi);
  ion_KE_perp_guess = copy(ion_KE_perp);
}

void EvolveVorticityIonEnergy::transform_impl(GuardedOptions& state) {
  mesh->communicate(Vort, Eion);
  if (floor_recovery.enabled) {
    Eion_unfloored = copy(Eion);
  }
  vorticity = copy(Vort);

  if (phi_reset_initial_guess) {
    // Start from the guess stored at the last output state, not from whatever
    // the previous RHS call (possibly a Jacobian probe or rejected solver evaluation) left.
    // This keeps the RHS a deterministic function of the state within a step.
    // It does however typically take more iterations to converge.
    phi = copy(phi_guess);
  }

  if (radial_model.walls) {
    // Assignment preserves vorticity's independently owned boundary rules.
    vorticity.applyBoundary();
    bout::ion_energy::applyVorticityWallBoundary(vorticity,
                                                 radial_model.vorticity_wall_zero);
    mesh->communicate(vorticity);
    applyPotentialBoundary();
  }

  auto allspecies = state["species"];
  auto electrons = allspecies["e"];

  // From vorticity and ion energy E we will recover
  // the potential phi (ϕ) and ion pressure p_i
  //
  // With Boussinesq approximation this can be solved once for Φ but
  // applying boundary conditions on pressure and phi separately
  // requires iteration.

  // Calculate K_||i = ( m_i n v_||i )^2 / (2 m_i n)

  ion_KE_parallel = 0.0;
  Field3D Ni_sum = 0.0;
  Field3D mass_charge_density = 0.0;
  Field3D mass_density = 0.0;
  forAllIons(allspecies, [&](GuardedOptions species) {
    const BoutReal AA = get<BoutReal>(species["AA"]);
    const BoutReal Z = get<BoutReal>(species["charge"]);
    auto N = GET_NOBOUNDARY(Field3D, species["density"]);
    Ni_sum += N;
    mass_charge_density += (AA / Z) * N;
    mass_density += AA * N;

    if (!species.isSet("velocity")) {
      return;
    }
    auto V = GET_NOBOUNDARY(Field3D, species["velocity"]);

    ion_KE_parallel += 0.5 * AA * N * SQ(V);
  });

  const Field3D Ni_sum_floor = softFloor(Ni_sum, density_floor);
  // With a common temperature, psi = Ti * sum_s(A_s n_s / Z_s) / Abar.
  // Use the same density floor as the temperature recovery.
  const Field3D pressure_weight =
      mass_charge_density / (average_atomic_mass * Ni_sum_floor);
  const BoutReal pressure_minimum =
      floor_recovery.enabled ? density_floor * floor_recovery.temperature : 0.0;
  // Initial pressure: this state's E and K_|| with K⊥ from the last output
  // state. Equivalent to reusing the previous Pi_sum corrected for the change in
  // (E - K_||), so only the change in K⊥ is left for the iteration. Before the
  // first output the guess is K⊥ = 0.
  // Pressure guards must be consistent before the first Phi correction.
  Pi_sum =
      floor((2. / 3) * (Eion - ion_KE_parallel - ion_KE_perp_guess), pressure_minimum);
  bout::ion_energy::applyNeumannPressureBoundary(Pi_sum);
  psi = pressure_weight * Pi_sum;
  applyPsiBoundary();
  BoutReal vort_tolerance;
  BoutReal moment_threshold = 0.0;
  if (phi_relaxation_adaptive) {
    std::array<BoutReal, 2> scales{max(abs(Vort), false), max(abs(Pi_sum), false)};
    MPI_Allreduce(MPI_IN_PLACE, scales.data(), 2, MPI_DOUBLE, MPI_MAX, BoutComm::get());
    vort_tolerance = vort_atol + phi_rtol * scales[0];
    const BoutReal roundoff =
        128 * std::numeric_limits<BoutReal>::epsilon() * (scales[1] + phi_atol);
    moment_threshold = 2.0 * mesh->GlobalNyNoBoundaries * mesh->GlobalNzNoBoundaries
                       * roundoff * roundoff;
  } else {
    vort_tolerance = vort_atol + (phi_rtol * max(abs(Vort), true));
  }

  int iteration = 0;
  LaggedMax<3> convergence;
  LaggedPressureRecovery adaptive_convergence;
  Field3D previous_defect = zeroFrom(Pi_sum);
  std::array<BoutReal, 2> recovery_moments{};
  BoutReal pressure_error = 0.0;
  phi_relaxation_alpha = 1.0;
  phi_relaxation_lambda = 0.0;
  std::array<BoutReal, 3> local_errors{};
  bool converged = false;
  try {
    for (iteration = 1; iteration <= phi_max_iterations; ++iteration) {
      // Both potentials must converge: phi can be unchanged on the first
      // iteration even though the recovered pressure potential has changed.
      const Field3D phi_last = copy(phi);
      const Field3D psi_last = copy(psi);

      // Solve
      // ∇·(c∇⊥Φ) = ω for Φ = ϕ + psi
      // with c = rho_0 / B^2 and psi = sum_s(A_s p_s / (Abar Z_s))

      mesh->communicate(phi, psi);
      applyPotentialBoundary();
      // Conducting walls fix phi's Z-uniform midpoint. Neumann psi guards give
      // Phi the local wall value phi_w + psi_w without constraining wall pressure.
      // The spectral solver is only an approximate inverse. Defect correction
      // converges to the same finite-volume operator used for kinetic energy.
      phi = correctPotential(Vort, phi + psi) - psi;
      applyPotentialBoundary();
      const Field3D Phi = phi + psi;

      // With the Boussinesq approximation the perpendicular flow velocity is
      // v⊥0 = b × ∇Φ / B = v_E + v∗
      // The mass density is constant so kinetic energy K⊥ = 1/2 c |∇⊥Φ|^2,

      ion_KE_perp = calculateKEperp(phi, psi);

      // Calculate pressure
      // E = Cv * P + (1/2) m n v^2 + K_\perp
      // Recovery protects the thermal reserve, including states whose positive
      // total energy is smaller than their kinetic energy.
      if (!phi_relaxation_adaptive) {
        Pi_sum =
            floor((2. / 3) * (Eion - ion_KE_parallel - ion_KE_perp), pressure_minimum);
      } else {
        const Field3D target =
            floor((2. / 3) * (Eion - ion_KE_parallel - ion_KE_perp), pressure_minimum);
        const Field3D defect = target - Pi_sum;
        pressure_error = max(abs(defect) / (abs(Pi_sum) + phi_atol), false) / phi_rtol;
        // The previous MAX and SUM requests are waited together after this
        // iteration's potential solve, before applying its pressure update.
        const auto moments = adaptive_convergence.previousMoments();
        phi_relaxation_lambda =
            moments[1] > moment_threshold ? moments[0] / moments[1] : 0.0;
        if (!std::isfinite(phi_relaxation_lambda)) {
          phi_relaxation_lambda = 0.0;
        }
        phi_relaxation_alpha = std::clamp(
            2.0 / (2.0 - std::min(phi_relaxation_lambda, 0.0)), phi_relaxation_min, 1.0);
        phi_relaxation_alpha_min =
            std::min(phi_relaxation_alpha_min, phi_relaxation_alpha);
        std::array<BoutReal, 2> local_moments{};
        Field3D relaxed = copy(target);
        if (radial_model.walls) {
          BOUT_FOR(i, target.getRegion("RGN_NOBNDRY")) {
            if ((mesh->firstX() && i.x() == mesh->xstart)
                || (mesh->lastX() && i.x() == mesh->xend)) {
              local_moments[0] += defect[i] * previous_defect[i];
              local_moments[1] += previous_defect[i] * previous_defect[i];
              if (phi_relaxation_alpha != 1.0) {
                relaxed[i] = Pi_sum[i] + phi_relaxation_alpha * defect[i];
              }
            }
          }
        }
        Pi_sum = std::move(relaxed);
        previous_defect = copy(defect);
        // Store this iteration's local moments until the MAX errors below
        // are ready, then post both reductions in the same rank order.
        recovery_moments = local_moments;
      }

      bout::ion_energy::applyNeumannPressureBoundary(Pi_sum);
      psi = pressure_weight * Pi_sum;
      applyPsiBoundary();
      // Pressure recovery changes the split into phi and psi, while the
      // interior total potential used for this pass's kinetic energy is held.
      phi = Phi - psi;
      mesh->communicate(phi, psi);
      applyPotentialBoundary();

      local_errors = {
          max(abs(phi - phi_last) / (abs(phi) + phi_atol), false) / phi_rtol,
          max(abs(psi - psi_last) / (abs(psi) + phi_atol), false) / phi_rtol,
          max(abs(Vort
                  - bout::ion_energy::Div_a_Grad_perp_XZ(boussinesq_coeff, phi + psi)),
              false)
              / vort_tolerance};
      // All ranks use the previous global errors after doing this iteration.
      // Convergence therefore takes at least two iterations.
      if (phi_relaxation_adaptive ? adaptive_convergence.previousConverged()
                                  : convergence.previousConverged()) {
        converged = true;
        break;
      }
      if (phi_relaxation_adaptive) {
        adaptive_convergence.start(
            {local_errors[0], local_errors[1], local_errors[2], pressure_error},
            recovery_moments);
      } else {
        convergence.start(local_errors);
      }
    }
  } catch (...) {
    convergence.wait();
    adaptive_convergence.wait();
    throw;
  }
  convergence.wait();
  adaptive_convergence.wait();
  recordThermalMargin();
  phi_iterations = std::min(iteration, phi_max_iterations);
  phi_iterations_max = std::max(phi_iterations_max, phi_iterations);
  if (!converged) {
    iteration = phi_max_iterations;
    std::array<BoutReal, 4> global_errors{};
    if (phi_relaxation_adaptive) {
      global_errors = adaptive_convergence.reduceCurrent(
          {local_errors[0], local_errors[1], local_errors[2], pressure_error});
    } else {
      const auto errors = convergence.reduceCurrent(local_errors);
      std::copy(errors.begin(), errors.end(), global_errors.begin());
    }
    const BoutReal error = LaggedMax<4>::maximum(global_errors);
    phi_cap_error_max = std::max(phi_cap_error_max, error);
    if (error <= phi_accept_factor) {
      ++phi_cap_hits;
    } else {
      ++phi_rhs_fails;
      throw BoutRhsFail(
          "Potential recovery did not converge in {} iterations: "
          "normalised phi, psi, vorticity, raw pressure errors {}, {}, {}, {}",
          iteration, global_errors[0], global_errors[1], global_errors[2],
          global_errors[3]);
    }
  }
  phi_iterations = iteration;
  mesh->communicate(phi, Pi_sum, psi);
  applyPotentialBoundary();

  // Free parallel boundaries, as in the vorticity component. The spectral
  // inverse does not supply these, but electron compression uses Grad(phi).
  if (mesh->ystart > 0) {
    Field3D phi_fa = toFieldAligned(phi);
    const int lower_neighbour = std::min(mesh->ystart + 1, mesh->yend);
    const int upper_neighbour = std::max(mesh->yend - 1, mesh->ystart);
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        phi_fa(r.ind, mesh->ystart - 1, z) =
            (2 * phi_fa(r.ind, mesh->ystart, z)) - phi_fa(r.ind, lower_neighbour, z);
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        phi_fa(r.ind, mesh->yend + 1, z) =
            (2 * phi_fa(r.ind, mesh->yend, z)) - phi_fa(r.ind, upper_neighbour, z);
      }
    }
    phi = fromFieldAligned(phi_fa);
  }
  applyPotentialBoundary();
  have_solution = true; // phi and ion_KE_perp are converged for this state
  if (radial_model.walls) {
    computeWallRates();
  }
  if (floor_recovery.enabled) {
    const BoutReal thermal_minimum = 1.5 * pressure_minimum;
    const Field3D kinetic_energy = ion_KE_parallel + ion_KE_perp;
    floor_energy_source =
        floor_recovery.rate(Eion_unfloored - kinetic_energy, thermal_minimum);
    // Transport uses a positive thermal reserve. Keep the raw solver energy
    // for the recovery source, thermal-margin diagnostics and restart files.
    Eion = floor(Eion, thermal_minimum);
    BOUT_FOR(i, Eion.getRegion("RGN_NOBNDRY")) {
      Eion[i] = std::max(Eion[i], kinetic_energy[i] + thermal_minimum);
    }
    mesh->communicate(Eion);
  }

  auto fields = state["fields"];
  set(fields["vorticity"], vorticity);
  set(fields["phi"], phi);

  //////////////////////////////////////////////////////////
  // Calculate common ion temperature
  // Set temperature and pressure of each ion species

  Ti = Pi_sum / Ni_sum_floor;
  // Only interior density is available here. Its radial guards can be zero,
  // so dividing the Neumann pressure guards by the density floor creates a
  // spurious hot wall. Extrapolate the recovered interior temperature instead.
  bout::ion_energy::applyNeumannPressureBoundary(Ti);
  forAllIons(allspecies, [&](GuardedOptions species) {
    set(species["temperature"], Ti);
    auto Ni = GET_NOBOUNDARY(Field3D, species["density"]);
    Field3D pressure = Ni * Ti;
    bout::ion_energy::applyNeumannPressureBoundary(pressure);
    set(species["pressure"], pressure);
  });

  //////////////////////////////////////////////////////////
  // Reynolds stress

  const Field3D Phi = phi + psi;
  auto reynolds = bout::ion_energy::reynoldsFaces(Field3D{boussinesq_coeff}, vorticity,
                                                  phi, psi, reynolds_coefficients);
  if (core_wall_owner && core_reynolds_ac == bout::ion_energy::CoreReynoldsAC::closed) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      const BoutReal dc = meanZ(reynolds.x, mesh->xstart - 1, y);
      for (int z = 0; z < mesh->LocalNz; ++z) {
        reynolds.x(mesh->xstart - 1, y, z) = dc;
      }
    }
  }
  DivJReynolds = -bout::ion_energy::divergence(reynolds);
  if (poloidal_flows) {
    DivJReynolds -= Div_n_bxGrad_f_B_XPPM(vorticity, phi, false, true)
                    - Div_n_bxGrad_f_B_XPPM(vorticity, phi, false, false);
  }
  if (diagnose) {
    reynolds_work = bout::ion_energy::faceWork(reynolds, Phi);
  }

  //////////////////////////////////////////////////////////
  // Diamagnetic drift

  // Electron diamagnetic current
  const auto Pe = GET_NOBOUNDARY(Field3D, electrons["pressure"]);
  const Vector3D Jdia_e = Pe * Curlb_B;

  // Ion diamagnetic current
  const Vector3D Jdia_i = Pi_sum * Curlb_B;

  updateCorePressureMeans(Pe);
  diamagnetic_phi = copy(phi);
  diamagnetic_psi = copy(psi);
  const bool averaged_face =
      core_diamagnetic_face == bout::ion_energy::CoreDiamagneticFace::surface_mean;
  diamagnetic_boundaries[0] = std::make_unique<bout::ion_energy::DiamagneticBoundary>(
      Jdia_e, Curlb_B, averaged_face, core_pressure_means[0], close_diamagnetic_targets);
  diamagnetic_boundaries[1] = std::make_unique<bout::ion_energy::DiamagneticBoundary>(
      Jdia_i, Curlb_B, averaged_face, core_pressure_means[1], close_diamagnetic_targets);
  DivJdia = diamagnetic_boundaries[1]->correctDivergence(
      diamagnetic_boundaries[0]->correctDivergence(Div(Jdia_e + Jdia_i)));
  // Div(Vector3D) uses centred differences of J times contravariant current.
  // Its X-face flux is the arithmetic mean of those cell products.
  Vector3D Jdia = Jdia_e + Jdia_i;
  Jdia.toContravariant();
  diamagnetic_x = zeroFrom(phi);
  const auto* current_coord = phi.getCoordinates();
  for (int x = mesh->xstart - 1; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = mesh->zstart; z <= mesh->zend; ++z) {
        diamagnetic_x(x, y, z) =
            0.5
            * (current_coord->J()(x, y, z) * Jdia.x(x, y, z)
               + current_coord->J()(x + 1, y, z) * Jdia.x(x + 1, y, z))
            * current_coord->dy()(x, y, z) * current_coord->dz()(x, y, z);
      }
    }
  }
  if (core_wall_owner && averaged_face) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        diamagnetic_x(mesh->xstart - 1, y, z) =
            diamagnetic_boundaries[0]->radialFlux()(mesh->xstart - 1, y, z)
            + diamagnetic_boundaries[1]->radialFlux()(mesh->xstart - 1, y, z);
      }
    }
  }
  const Field3D DivJdia_e = diamagnetic_boundaries[0]->correctDivergence(Div(Jdia_e));

  // Diamagnetic electrical terms belong to recovery. Parallel electrical
  // terms require boundary-conditioned momentum and potential in finally().
  DivEdiamagnetic = diamagnetic_boundaries[1]->energyDivergence(phi);
  electron_diamagnetic_power =
      DomainBalance::integral(diamagnetic_boundaries[0]->energyDivergence(phi));
  DivEelectric = DivEdiamagnetic;

  //////////////////////////////////////////////////////////
  // ExB drift

  // ExB drift of total ion energy. This includes the Reynolds work that
  // is the advection of K_perp by ExB for the Reynolds current used here.
  DivEExB = Div_n_bxGrad_f_B_XPPM(Eion, phi, false, poloidal_flows, true);

  // The total electron energy exchange is phi * Div(J_e). evolve_pressure
  // evolves thermal energy, so only ExB compression belongs in energy_source.
  // Parallel electrical work is already in the electron momentum equation.
  phi_Div_Jdia_e = phi * DivJdia_e;
  phi_Div_Je = phi_Div_Jdia_e;
  electron_exb_work = -diamagnetic_boundaries[0]->gradientWork(phi);
  add(electrons["energy_source"], electron_exb_work);

  //////////////////////////////////////////////////////////
  // Kinematic viscosity

  // The polarisation energy transport already carries viscous drift work and
  // enthalpy. Do not add a separate Phi-weighted viscous energy flux: that would
  // count the work twice. Ion heating follows from total-energy recovery;
  // the discrete stress-work diagnostic supplies the electron heating share.
  if (include_viscosity) {
    calculateViscosity();
    // Match vorticity's mass-density partition, including electrons when
    // their mass and density are available. Ion heating is already internal
    // to Eion; only transfer the electron share out of the ion reservoir.
    if (electrons.isSet("AA") && electrons.isSet("density")) {
      const Field3D electron_mass_density =
          get<BoutReal>(electrons["AA"]) * GET_NOBOUNDARY(Field3D, electrons["density"]);
      electron_viscous_heating = viscous_heating * electron_mass_density
                                 / floor(mass_density + electron_mass_density,
                                         average_atomic_mass * density_floor);
      add(electrons["energy_source"], electron_viscous_heating);
    }
  }

  // Physics inputs for conservative drift, independent of diagnostics.
  set(fields["ion_viscous_x"], viscous_x);
  set(fields["ion_diamagnetic_x"], diamagnetic_x);
  set(fields["ion_boussinesq_coefficient"], boussinesq_coeff);
  set(fields["ion_pressure_potential"], psi);
  set(fields["ion_mass_density"], mass_density);
  set(fields["ion_reynolds_x"], reynolds.x);
  set(fields["ion_reynolds_z"], reynolds.z);
  set(fields["DivJReynolds"], DivJReynolds);
  set(fields["DivJdia"], DivJdia);
  Field3D wall_rate = zeroFrom(phi);
  writeRadialValues(wall_rate, wall_rate_inner, wall_rate_outer);
  set(fields["ion_wall_rate"], wall_rate);
}

void EvolveVorticityIonEnergy::finally(const Options& state) {
  balance.clear();
  const Field3D DivEpol =
      get<Field3D>(state["fields"]["ion_polarisation_energy_divergence"]);
  const Field3D current_rhs = get<Field3D>(state["fields"]["ion_current_rhs"]);

  // The completed potential includes the sheath's guards. Keep it for output
  // too, so saved target work can be checked against the numerical expression.
  phi = get<Field3D>(state["fields"]["phi"]);
  if (uniform_core_wall && core_wall_owner
      && radial_model.mode
             == bout::ion_energy::RadialBoundary::no_slip_core_zero_current) {
    const Field3D rates = get<Field3D>(state["fields"]["ion_wall_rate"]);
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      wall_rate_inner[static_cast<size_t>(y)] = rates(mesh->xstart - 1, y, 0);
    }
  }
  ion_phi_dissipation = zeroFrom(phi);
  if (phi_dissipation) {
    if (!state.isSet("sound_speed")) {
      throw BoutException("evolve_vorticity_ion_energy:phi_dissipation requires "
                          "completed sound_speed; enable the sound_speed component");
    }
    // Same MC face flux and default physical-Y flux treatment as Vorticity.
    // Sound speed is constructed after recovery publishes ion pressure.
    const Field3D damping = -FV::Div_par(-phi, 0.0, get<Field3D>(state["sound_speed"]));
    BOUT_FOR(i, Vort.getRegion("RGN_NOBNDRY")) { ion_phi_dissipation[i] = damping[i]; }
  }
  Jpar_e = zeroFrom(phi);
  Jpar_i = zeroFrom(phi);
  const auto& electrons = state["species"]["e"];
  if (electrons.isSet("momentum")) {
    Jpar_e = (get<BoutReal>(electrons["charge"]) / get<BoutReal>(electrons["AA"]))
             * get<Field3D>(electrons["momentum"]);
  }
  forAllIons(state["species"], [&](const Options& species) {
    if (species.isSet("momentum")) {
      Jpar_i += (get<BoutReal>(species["charge"]) / get<BoutReal>(species["AA"]))
                * get<Field3D>(species["momentum"]);
    }
  });
  mesh->communicate(Jpar_e, Jpar_i);
  updateTargetCurrent(state);
  DivEelectric = DivEdiamagnetic + Div_par(phi * Jpar_i);
  phi_Div_Je = phi_Div_Jdia_e + phi * Div_par(Jpar_e);

  //////////////////////////////////////////////////////////
  // Vorticity equation

  // Note: current_rhs = DivJReynolds + DivJdia + DivJpar
  // is set in polarisation_drift.
  if (radial_model.walls) {
    // CVODE also evolves the parallel boundary entries when evolve_bndry is
    // enabled for the radial wall state. Current operators do not define those
    // entries: keep them fixed, and supply only the physical and radial rates.
    ddt(Vort) = zeroFrom(Vort);
    BOUT_FOR(i, Vort.getRegion("RGN_NOBNDRY")) {
      ddt(Vort)[i] = current_rhs[i] + DivJviscous[i] + ion_phi_dissipation[i];
    }
    writeWallRates();
  } else {
    ddt(Vort) = current_rhs + DivJviscous + ion_phi_dissipation;
  }

  if (hyper_z > 0) {
    // Form of hyper-viscosity to suppress zig-zags in Z
    const auto* coord = Vort.getCoordinates();
    Field3D Vort_hyper = hyper_z * SQ(SQ(coord->dz())) * D4DZ4(Vort);
    for (const auto& i : Vort.getRegion("RGN_NOBNDRY")) {
      ddt(Vort)[i] -= Vort_hyper[i];
    }
  }

  //////////////////////////////////////////////////////////
  // Ion energy equation

  // Each species carries its own parallel enthalpy and kinetic energy.
  // Read these from the completed state so boundary values are available.
  DivEparallel = 0.0;
  Field3D parallel_pressure;
  if (parallel_cooling.enabled()) {
    parallel_pressure = zeroFrom(Eion);
    parallel_thermal_rate = zeroFrom(Eion);
  }
  forAllIons(state["species"], [&](const Options& species) {
    if (!species.isSet("velocity")) {
      return;
    }
    const Field3D N = get<Field3D>(species["density"]);
    const Field3D V = get<Field3D>(species["velocity"]);
    const Field3D P = get<Field3D>(species["pressure"]);
    const BoutReal AA = get<BoutReal>(species["AA"]);
    const Field3D energy = (5. / 2) * P + 0.5 * AA * N * SQ(V);
    const Field3D fastest_wave = state.isSet("fastest_wave")
                                     ? get<Field3D>(state["fastest_wave"])
                                     : sqrt(get<Field3D>(species["temperature"]) / AA);
    Field3D flow_ylow;
    const Field3D divergence =
        FV::Div_par_mod<hermes::Limiter>(energy, V, fastest_wave, flow_ylow);
    DivEparallel += divergence;
    balance.addTargets("ion_energy", "target", flow_ylow);
    if (parallel_cooling.enabled()) {
      const Field3D kinetic_energy = 0.5 * AA * N * SQ(V);
      Field3D kinetic_flow;
      const Field3D kinetic_divergence =
          FV::Div_par_mod<hermes::Limiter>(kinetic_energy, V, fastest_wave, kinetic_flow);
      // Isolate the thermal part of the actual total-energy face flux. The
      // limited FV operator is nonlinear, so separately advecting 5/2 P would
      // not reproduce the thermal contribution to the existing energy flux.
      // V Grad(P) converts pressure-force kinetic work back to thermal energy.
      parallel_thermal_rate +=
          -divergence + kinetic_divergence + V * Grad_par(P.asField3DParallel());
    }
  });
  if (parallel_cooling.enabled()) {
    // Include pressure of stationary ions in the common thermal reservoir.
    forAllIons(state["species"], [&](const Options& species) {
      parallel_pressure += get<Field3D>(species["pressure"]);
    });
    parallel_cooling_source =
        parallel_cooling.source(parallel_pressure, parallel_thermal_rate);
  }

  Eion_src = sumIonEnergySources(state["species"]);
  if (parallel_cooling.enabled()) {
    Eion_src += parallel_cooling_source;
    balance.set("ion_energy", "parallel_cooling", parallel_cooling_source);
  }
  if (floor_recovery.enabled) {
    Eion_src += floor_energy_source;
    balance.set("ion_energy", "floor_recovery", floor_energy_source);
    balance.add("particles_floor_recovery", "source", 0.0);
    balance.add("energy_floor_recovery", "source",
                DomainBalance::integral(floor_energy_source));
    for (const auto& [species_name, species] : state["species"].getChildren()) {
      if (species.isSet("floor_density_source")) {
        balance.add(
            "particles_floor_recovery", "source",
            DomainBalance::integral(get<Field3D>(species["floor_density_source"])));
      }
      if (species.isSet("floor_energy_source")) {
        balance.add(
            "energy_floor_recovery", "source",
            DomainBalance::integral(get<Field3D>(species["floor_energy_source"])));
      }
    }
  }
  if (diagnose) {
    energy_source_diagnostics = Options{};
    if (state.isSection("component_sources")) {
      for (const auto& [channel, species_section] :
           state["component_sources"].getChildren()) {
        Field3D contribution = zeroFrom(Eion);
        for (const auto& [name, sources] : species_section.getChildren()) {
          const auto& species = state["species"][name];
          contribution += getNonFinal<Field3D>(sources["thermal_energy"]);
          if (species.isSet("velocity")) {
            const Field3D V = getNonFinal<Field3D>(species["velocity"]);
            contribution += V * getNonFinal<Field3D>(sources["momentum"]);
            contribution -= 0.5 * getNonFinal<BoutReal>(species["AA"]) * SQ(V)
                            * getNonFinal<Field3D>(sources["density"]);
          }
        }
        energy_source_diagnostics[channel] = contribution;
      }
      // The conservative polarisation flux carries its parallel kinetic energy.
      // This correction removes its conversion from the generic source sum.
      Field3D correction = zeroFrom(Eion);
      forAllIons(state["species"], [&](const Options& species) {
        if (!species.isSet("velocity")) {
          return;
        }
        const Field3D V = getNonFinal<Field3D>(species["velocity"]);
        if (species.isSet("polarisation_momentum_source")) {
          correction -= V * getNonFinal<Field3D>(species["polarisation_momentum_source"]);
        }
        if (species.isSet("polarisation_density_source")) {
          correction += 0.5 * getNonFinal<BoutReal>(species["AA"]) * SQ(V)
                        * getNonFinal<Field3D>(species["polarisation_density_source"]);
        }
      });
      energy_source_diagnostics["polarisation_conversion_correction"] = correction;
      if (floor_recovery.enabled) {
        Field3D mixing = zeroFrom(Eion);
        forAllIons(state["species"], [&](const Options& species) {
          if (species.isSet("floor_density_source") && species.isSet("velocity")) {
            mixing += 0.5 * getNonFinal<BoutReal>(species["AA"])
                      * SQ(getNonFinal<Field3D>(species["velocity"]))
                      * getNonFinal<Field3D>(species["floor_density_source"]);
          }
        });
        energy_source_diagnostics["floor_recovery_mixing"] = mixing;
      }
    }
    if (floor_recovery.enabled) {
      energy_source_diagnostics["floor_recovery"] = floor_energy_source;
    }
    if (parallel_cooling.enabled()) {
      energy_source_diagnostics["parallel_cooling"] = parallel_cooling_source;
    }
  }

  ddt(Eion) = -(DivEExB + DivEelectric + DivEparallel + DivEpol) - phi_Div_Je
              - electron_viscous_heating + Eion_src + external_heating;

  if (hyper_z > 0) {
    // Form of hyper-diffusion to suppress zig-zags in Z
    const auto* coord = Eion.getCoordinates();
    ddt(Eion) -= hyper_z * SQ(SQ(coord->dz())) * D4DZ4(Eion);
  }

  // Record energy balance diagnostics

  balance.set("ion_energy", "input", external_heating);
  balance.set("ion_energy", "out_exb", DivEExB);
  balance.set("ion_energy", "out_electric", DivEelectric);
  balance.add("thermal_e", "out_electric", electron_diamagnetic_power);
  balance.set("ion_energy", "out_parallel", DivEparallel);
  balance.set("ion_energy", "out_polarisation", DivEpol);
  balance.set("ion_energy", "sources", Eion_src);
  balance.set("ion_energy", "electron_work", -phi_Div_Je - electron_viscous_heating);
  if (diagnose) {
    balance.set("ion_energy", "electron_diamagnetic_work", -phi_Div_Jdia_e);
    balance.set("ion_energy", "electron_parallel_work", phi_Div_Jdia_e - phi_Div_Je);
    balance.set("thermal_e", "diamagnetic_electric_work", electron_exb_work);
    balance.add("thermal_e", "diamagnetic_electric_transport",
                electron_diamagnetic_power);
  }
  balance.set("ion_energy", "rhs", ddt(Eion));
  if (floor_recovery.enabled) {
    Eion_unfloored.setBoundaryTo(Eion);
    Eion = Eion_unfloored;
  }
}

void EvolveVorticityIonEnergy::calculateViscosity() {
  const Field3D nu{viscosity};
  const Field3D Phi = phi + psi;
  auto flux = bout::ion_energy::perpendicularFaces(nu, vorticity);
  // The stress diagnostic has the same wall closure as the vorticity rate.
  // Its Phi-weighted flux is diagnostic only; DivEpol carries the drift work
  // for both open and closed viscous wall faces.
  if (!radial_model.viscous_wall_flux) {
    bout::ion_energy::closeRadialFaces(flux);
  }
  DivJviscous = bout::ion_energy::divergence(flux);
  viscous_x = flux.x;
  DivEviscous = zeroFrom(vorticity);
  electron_viscous_heating = 0.0;
  const auto* coord = mesh->getCoordinates();
  BOUT_FOR(i, vorticity.getRegion("RGN_NOBNDRY")) {
    DivEviscous[i] =
        0.5
        * ((Phi[i] + Phi[i.xp()]) * flux.x[i] - (Phi[i] + Phi[i.xm()]) * flux.x[i.xm()]
           + (Phi[i] + Phi[i.zp()]) * flux.z[i] - (Phi[i] + Phi[i.zm()]) * flux.z[i.zm()])
        / (coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i]);
  }
  viscous_heating = Phi * DivJviscous - DivEviscous;
}

void EvolveVorticityIonEnergy::outputVars(Options& state) {
  outputCoreWallState(state);
  outputCoreHybridState(state);
  outputTargetCurrent(state);
  for (const auto& [name, value] :
       {std::pair{"ion_phi_relaxation_alpha", phi_relaxation_alpha},
        std::pair{"ion_phi_relaxation_lambda", phi_relaxation_lambda},
        std::pair{"ion_phi_relaxation_alpha_min", phi_relaxation_alpha_min}}) {
    set_with_attrs(state[name], value,
                   {{"time_dimension", "t"}, {"units", "1"}, {"conversion", 1.0}});
  }
  phi_relaxation_alpha_min = 1.0;
  if (balance.local.count({"thermal_e", "out_electric"})) {
    // Centred Div(phi*J) uses same-cell products; the force/current pair uses
    // cross products at sheaths. Its discrete identity should be
    // sum V [phi Div_par(J) + J Grad_par(phi)] = sum outward face power.
    const auto* coord = phi.getCoordinates();
    const Field3D j = Jpar_e / coord->Bxy();
    const Coordinates::FieldMetric factor =
        coord->J() * coord->Bxy() * coord->dx() * coord->dz() / sqrt(coord->g_22());
    const Field3D p_aligned = toFieldAligned(phi, "RGN_NOX");
    const Field3D j_aligned = toFieldAligned(j, "RGN_NOX");
    const Field3D weighted_p = toFieldAligned(Field3D{factor * phi}, "RGN_NOX");
    const Field3D weighted_j = toFieldAligned(Field3D{factor * j}, "RGN_NOX");
    // Ion electrical transport uses the centred same-cell product in DivEelectric.
    const Field3D ion_power =
        toFieldAligned(Field3D{phi * Jpar_i / coord->Bxy()}, "RGN_NOX");
    const Field3D aligned_factor = toFieldAligned(Field3D{factor}, "RGN_NOX");
    balance.set("electrical", "perpendicular", DivEdiamagnetic);
    balance.add("electrical", "perpendicular", electron_diamagnetic_power);
    for (const auto* side : {"lower_y", "upper_y", "lower_y_inner", "upper_y_inner"}) {
      balance.local[{"electrical", "target_" + std::string{side}}] = 0.0;
    }
    BoutReal power = 0.0;
    for (bool lower : {true, false}) {
      const auto side = DomainBalance::target(mesh, lower);
      const int y = lower ? mesh->ystart : mesh->yend;
      const int step = lower ? -1 : 1;
      auto range = lower ? mesh->iterateBndryLowerY() : mesh->iterateBndryUpperY();
      for (; !range.isDone(); ++range) {
        const int x = *range;
        if (x < mesh->xstart || x > mesh->xend || mesh->periodicY(x)) {
          continue;
        }
        for (int z = mesh->zstart; z <= mesh->zend; ++z) {
          const BoutReal electron_power =
              0.5 * step
              * (weighted_p(x, y, z) * j_aligned(x, y + step, z)
                 + weighted_j(x, y, z) * p_aligned(x, y + step, z));
          power += electron_power;
          balance.add("electrical", "target_" + side,
                      electron_power
                          + 0.5 * step * aligned_factor(x, y, z)
                                * (ion_power(x, y, z) + ion_power(x, y + step, z)));
        }
      }
    }
    balance.local[{"thermal_e", "out_electric"}] = electron_diamagnetic_power + power;
    if (diagnose) {
      balance.local[{"thermal_e", "parallel_electric_transport"}] = power;
    }
  }
  balance.output(state, "ion_energy", diagnose);
  // Outputs follow an RHS evaluation at the accepted output state.
  // Update the recovery guess here so it remains fixed between outputs.
  acceptWarmStart();

  set_with_attrs(
      state["evolve_vorticity_ion_energy_version"], 1,
      {{"description", "Component equation and discretisation version: "
                       "MC full-vorticity advection plus compact central R; "
                       "Neumann radial ion pressure and pressure potential; "
                       "local Phi-weighted wall work and local species transport; "
                       "viscous drift energy carried by polarisation transport; "
                       "conservative polarisation owned by polarisation_drift; "
                       "boundary-conditioned parallel/extra/collisional currents; "
                       "completed-state parallel electrical work; "
                       "optional collective-sound-speed potential damping; "
                       "independent of restart layout"}});
  set_with_attrs(
      state["ion_phi_dissipation_enabled"], phi_dissipation,
      {{"description", "Resolved numerical parallel potential damping option"}});

  // Normalisations
  auto Nnorm = get<BoutReal>(state["Nnorm"]);
  auto Tnorm = get<BoutReal>(state["Tnorm"]);
  auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  auto rho_s0 = get<BoutReal>(state["rho_s0"]);

  BoutReal Pnorm = SI::qe * Tnorm * Nnorm; // Pressure normalisation

  for (const auto& [name, value, description] :
       {std::tuple{"ion_phi_iterations", phi_iterations,
                   "Recovery iterations in the last call"},
        std::tuple{"ion_phi_iterations_max", phi_iterations_max,
                   "Maximum recovery iterations since output"},
        std::tuple{"ion_phi_cap_hits", phi_cap_hits,
                   "Accepted recovery cap hits since output"},
        std::tuple{"ion_phi_rhs_fails", phi_rhs_fails,
                   "Recoverable recovery RHS failures since output"}}) {
    set_with_attrs(state[name], value,
                   {{"time_dimension", "t"},
                    {"description", description},
                    {"source", "evolve_vorticity_ion_energy"}});
  }
  set_with_attrs(
      state["ion_phi_cap_error_max"], phi_cap_error_max,
      {{"time_dimension", "t"},
       {"description", "Maximum normalised recovery error at any cap since output"}});
  set_with_attrs(
      state["ion_thermal_margin_min"],
      std::isfinite(thermal_margin_min) ? thermal_margin_min : 0.0,
      {{"time_dimension", "t"},
       {"units", "J m^-3"},
       {"conversion", Pnorm},
       {"description",
        "Minimum Eion-Kparallel-Kperp over physical cells and calls since output"}});
  for (size_t axis = 0; axis < 3; ++axis) {
    set_with_attrs(state[std::string{"ion_thermal_margin_min_"} + "xyz"[axis]],
                   thermal_min_location[axis],
                   {{"time_dimension", "t"},
                    {"description", "Global cell index of the interval minimum thermal "
                                    "margin, including mesh boundaries"}});
  }
  set_with_attrs(state["ion_thermal_negative_volume_fraction"], thermal_negative_fraction,
                 {{"time_dimension", "t"},
                  {"description",
                   "Maximum physical volume fraction with H<0 over calls since output"}});
  set_with_attrs(state["ion_thermal_deficit"], thermal_deficit,
                 {{"time_dimension", "t"},
                  {"units", "J"},
                  {"conversion", Pnorm * pow(rho_s0, 3)},
                  {"description", "Maximum volume integral of max(-H,0) over calls since "
                                  "output; state deficit, not a source"}});
  if (diagnose) {
    set_with_attrs(
        state["ion_thermal_margin"], thermal_margin,
        {{"time_dimension", "t"},
         {"units", "J m^-3"},
         {"conversion", Pnorm},
         {"description", "Unfloored Eion-Kparallel-Kperp in the last recovery call"}});
  }
  phi_iterations_max = phi_cap_hits = phi_rhs_fails = 0;
  phi_cap_error_max = 0;
  thermal_margin_min = std::numeric_limits<BoutReal>::infinity();
  thermal_min_location = {-1, -1, -1};
  thermal_negative_fraction = thermal_deficit = 0;

  state["Eion"].setAttributes({{"time_dimension", "t"},
                               {"units", "J/m^3"},
                               {"conversion", Pnorm},
                               {"standard_name", "E_ion"},
                               {"long_name", "Ion energy density"},
                               {"species", "all ions"},
                               {"source", "evolve_vorticity_ion_energy"}});

  set_with_attrs(state["Tion"], Ti,
                 {{"time_dimension", "t"},
                  {"units", "eV"},
                  {"conversion", Tnorm},
                  {"standard_name", "temperature"},
                  {"long_name", "Common ion temperature"},
                  {"species", "all ions"},
                  {"source", "evolve_vorticity_ion_energy"}});

  // Saving without time axis because heating is not varying in time
  set_with_attrs(state["ion_external_heating"], external_heating,
                 {{"units", "W/m^3"},
                  {"conversion", SI::qe * Nnorm * Tnorm * Omega_ci},
                  {"standard_name", "external heating"},
                  {"long_name", "external ion heating"},
                  {"species", "all ions"},
                  {"source", "evolve_vorticity_ion_energy"}});

  if (radial_model.walls) {
    set(state["Vort"], vorticity);
  }
  state["Vort"].setAttributes({{"time_dimension", "t"},
                               {"units", "C m^-3"},
                               {"conversion", SI::qe * Nnorm},
                               {"long_name", "vorticity"},
                               {"source", "evolve_vorticity_ion_energy"}});

  set_with_attrs(state["phi"], phi,
                 {{"time_dimension", "t"},
                  {"units", "V"},
                  {"conversion", Tnorm},
                  {"standard_name", "potential"},
                  {"long_name", "plasma potential"},
                  {"source", "evolve_vorticity_ion_energy"}});

  if (diagnose) {
    for (const auto& [channel, source] : energy_source_diagnostics.getChildren()) {
      set_with_attrs(
          state["Eion_source_" + channel], getNonFinal<Field3D>(source),
          {{"time_dimension", "t"},
           {"units", "W m^-3"},
           {"conversion", Pnorm * Omega_ci},
           {"source", channel},
           {"description", "Signed ion energy source: thermal plus momentum "
                           "and density kinetic conversion. Sum channels "
                           "including polarisation correction gives Eion_src."}});
    }
    set_with_attrs(state["ion_phi_dissipation"], ion_phi_dissipation,
                   {{"time_dimension", "t"},
                    {"units", "A m^-3"},
                    {"conversion", SI::qe * Nnorm * Omega_ci},
                    {"long_name", "Numerical parallel potential vorticity rate"},
                    {"description", "Minus FV::Div_par(-phi,0,sound_speed); excluded "
                                    "from chi and physical currents; no explicit "
                                    "heating or external power sink"}});
    set_with_attrs(state["DivJReynolds"], DivJReynolds,
                   {{"time_dimension", "t"},
                    {"units", "A m^-3"},
                    {"conversion", SI::qe * Nnorm * Omega_ci},
                    {"long_name", "Reynolds current divergence"}});

    set_with_attrs(state["ddt(Vort)"], ddt(Vort),
                   {{"time_dimension", "t"},
                    {"units", "A m^-3"},
                    {"conversion", SI::qe * Nnorm * Omega_ci},
                    {"long_name", "Completed vorticity rate in physical cells"}});
    for (const auto& [name, current] :
         {std::pair{"ion_parallel_current", &Jpar_i},
          std::pair{"electron_parallel_current", &Jpar_e}}) {
      set_with_attrs(state[name], *current,
                     {{"time_dimension", "t"},
                      {"units", "A m^-2"},
                      {"conversion", SI::qe * Nnorm * rho_s0 * Omega_ci},
                      {"source", "evolve_vorticity_ion_energy"},
                      {"long_name", "Completed parallel current with sheath guards"}});
    }
    if (radial_model.walls) {
      Field3D wall_rate = zeroFrom(phi);
      writeRadialValues(wall_rate, wall_rate_inner, wall_rate_outer);
      set_with_attrs(state["phi_wall_rate"], wall_rate,
                     {{"time_dimension", "t"},
                      {"units", "V s^-1"},
                      {"conversion", Tnorm * Omega_ci},
                      {"long_name", "Radial midpoint potential rate"},
                      {"description", "Wall rates in physical radial guard cells; "
                                      "zero in interior and Y boundary cells"}});
    }
    if (include_viscosity) {
      set_with_attrs(state["kinematic_viscosity"], viscosity,
                     {{"units", "m^2 s^-1"},
                      {"conversion", SQ(rho_s0) * Omega_ci},
                      {"long_name", "Kinematic viscosity"}});
      set_with_attrs(state["kinematic_viscous_heating"], viscous_heating,
                     {{"time_dimension", "t"},
                      {"units", "W m^-3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"long_name", "Discrete kinematic viscous heating"}});
      set_with_attrs(state["electron_viscous_heating"], electron_viscous_heating,
                     {{"time_dimension", "t"},
                      {"units", "W m^-3"},
                      {"conversion", Pnorm * Omega_ci},
                      {"long_name", "Electron share of kinematic viscous heating"}});
      set_with_attrs(state["DivJviscous"], DivJviscous,
                     {{"time_dimension", "t"},
                      {"units", "A m^-3"},
                      {"conversion", SI::qe * Nnorm * Omega_ci},
                      {"long_name", "Kinematic viscous current divergence"}});
      set_with_attrs(
          state["DivEviscous"], DivEviscous,
          {{"time_dimension", "t"},
           {"units", "W m^-3"},
           {"conversion", Pnorm * Omega_ci},
           {"long_name", "Diagnostic Phi-weighted viscous stress flux divergence"},
           {"description", "Viscous drift energy is carried by "
                           "polarisation transport"}});
    }
    set_with_attrs(state["ion_pressure_potential"], psi,
                   {{"time_dimension", "t"}, {"units", "V"}, {"conversion", Tnorm}});
    set_with_attrs(state["ion_KE_parallel"], ion_KE_parallel,
                   {{"time_dimension", "t"}, {"units", "J m^-3"}, {"conversion", Pnorm}});
    set_with_attrs(state["ion_KE_perp"], ion_KE_perp,
                   {{"time_dimension", "t"}, {"units", "J m^-3"}, {"conversion", Pnorm}});
    if (parallel_cooling.enabled()) {
      set_with_attrs(
          state["ion_parallel_thermal_rate"], parallel_thermal_rate,
          {{"time_dimension", "t"},
           {"units", "W m^-3"},
           {"conversion", Pnorm * Omega_ci},
           {"description", "Unlimited parallel enthalpy advection plus "
                           "pressure work, excluding kinetic-energy advection"}});
    }
    set_with_attrs(
        state["ddt(Eion)"], ddt(Eion),
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["DivEExB"], DivEExB,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["reynolds_work"], reynolds_work,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["DivEelectric"], DivEelectric,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["DivEparallel"], DivEparallel,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["phi_Div_Je"], phi_Div_Je,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["electron_exb_work"], electron_exb_work,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
    set_with_attrs(
        state["Eion_src"], Eion_src,
        {{"time_dimension", "t"}, {"units", "W m^-3"}, {"conversion", Pnorm * Omega_ci}});
  }
}

void EvolveVorticityIonEnergy::validateDiamagneticBoundaryGeometry() const {
  auto& mesh_options = Options::root()["mesh"];
  const auto fallback = mesh_options["diff"]["first"].withDefault(std::string{"C2"});
  for (const auto* direction : {"ddx", "ddy"}) {
    if (uppercase(mesh_options[direction]["first"].withDefault(fallback)) != "C2") {
      throw BoutException(
          "Modified diamagnetic boundary faces require C2 X/Y derivatives");
    }
  }
  const auto transform =
      mesh_options["paralleltransform"]["type"].withDefault(std::string{"identity"});
  if ((transform != "identity" && transform != "shifted") || mesh->IncIntShear) {
    throw BoutException("Modified diamagnetic boundary faces require identity or "
                        "shifted parallel coordinates without integrated X shear");
  }
  validateFVLaplaceXZ(Field3D{boussinesq_coeff});
  const auto* coord = mesh->getCoordinates();
  int invalid = 0;
  const auto unequal = [](BoutReal a, BoutReal b) {
    return !std::isfinite(a) || !std::isfinite(b)
           || std::abs(a - b) > 64 * std::numeric_limits<BoutReal>::epsilon()
                                    * std::max(std::abs(a), std::abs(b));
  };
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      const auto qx = [&](int jx) {
        return coord->dy()(jx, y, 0) * coord->dz()(jx, y, 0);
      };
      const auto qy = [&](int jy) {
        return coord->dx()(x, jy, 0) * coord->dz()(x, jy, 0);
      };
      invalid |= unequal(qx(x), qx(x + 1)) || unequal(qx(x), qx(x - 1))
                 || unequal(qy(y), qy(y + 1)) || unequal(qy(y), qy(y - 1));
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, BoutComm::get());
  if (invalid) {
    throw BoutException("Centered diamagnetic SBP requires dy*dz constant along X "
                        "and dx*dz constant along Y");
  }
}

void EvolveVorticityIonEnergy::initialiseCoreGeometry() {
  if (core_psi_wall != bout::ion_energy::CorePsiWall::neumann
      || core_diamagnetic_face != bout::ion_energy::CoreDiamagneticFace::open
      || core_reynolds_ac != bout::ion_energy::CoreReynoldsAC::open
      || close_diamagnetic_targets) {
    validateDiamagneticBoundaryGeometry();
  }
  std::array<BoutReal, 3> geometry{};
  if (core_wall_owner) {
    const auto* coord = mesh->getCoordinates();
    const int cell = mesh->xstart, guard = cell - 1;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        geometry[0] += bout::ion_energy::radialWallArea(*coord, cell, guard, y, z);
        const BoutReal flux = 0.5
                              * (coord->J()(cell, y, z) * Curlb_B.x(cell, y, z)
                                 + coord->J()(guard, y, z) * Curlb_B.x(guard, y, z))
                              * coord->dy()(cell, y, z) * coord->dz()(cell, y, z);
        geometry[1] += flux;
        geometry[2] += std::abs(flux);
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, geometry.data(), 3, MPI_DOUBLE, MPI_SUM,
                  mesh->getYcomm(0));
    core_area = geometry[0];
  }
  int invalid =
      core_wall_owner
      && (!(core_area > 0) || !std::isfinite(core_area)
          || (core_diamagnetic_face == bout::ion_energy::CoreDiamagneticFace::surface_mean
              && (!std::isfinite(geometry[1])
                  || std::abs(geometry[1]) > 1e-10 * geometry[2])));
  MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, BoutComm::get());
  if (invalid) {
    throw BoutException("Core surface-mean current requires finite positive face "
                        "area and zero integrated curvature flux (relative 1e-10)");
  }
  std::array<BoutReal, 2> curvature{};
  if (core_wall_owner) {
    int rank;
    MPI_Comm_rank(mesh->getYcomm(0), &rank);
    if (rank == 0) {
      curvature = {geometry[1], geometry[2]};
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, curvature.data(), 2, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  output.write("Core curvature face flux relative net: {:e}\n",
               curvature[1] > 0 ? curvature[0] / curvature[1] : 0.0);
}

void EvolveVorticityIonEnergy::applyPsiBoundary() {
  bout::ion_energy::applyNeumannPressureBoundary(psi);
  if (!core_wall_owner
      || core_psi_wall != bout::ion_energy::CorePsiWall::surface_mean_dc) {
    return;
  }
  const auto* coord = mesh->getCoordinates();
  BoutReal weighted = 0.0;
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      weighted +=
          bout::ion_energy::radialWallArea(*coord, mesh->xstart, mesh->xstart - 1, y, z)
          * psi(mesh->xstart, y, z);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &weighted, 1, MPI_DOUBLE, MPI_SUM, mesh->getYcomm(0));
  const BoutReal mean = weighted / core_area;
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    const BoutReal shift = 2 * (mean - meanZ(psi, mesh->xstart, y));
    for (int x = 0; x < mesh->xstart; ++x) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        psi(x, y, z) = psi(mesh->xstart, y, z) + shift;
      }
    }
  }
}

void EvolveVorticityIonEnergy::updateCorePressureMeans(const Field3D& Pe) {
  core_pressure_means = {};
  if (!core_wall_owner) {
    return;
  }
  const auto* coord = mesh->getCoordinates();
  for (int y = mesh->ystart; y <= mesh->yend; ++y) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      const BoutReal area =
          bout::ion_energy::radialWallArea(*coord, mesh->xstart, mesh->xstart - 1, y, z);
      core_pressure_means[0] += area * Pe(mesh->xstart, y, z);
      core_pressure_means[1] += area * Pi_sum(mesh->xstart, y, z);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, core_pressure_means.data(), 2, MPI_DOUBLE, MPI_SUM,
                mesh->getYcomm(0));
  for (auto& mean : core_pressure_means) {
    mean /= core_area;
  }
}

void EvolveVorticityIonEnergy::outputCoreHybridState(Options& output) const {
  if (!have_solution) {
    return;
  }
  const Field3D Phi = phi + psi;
  const auto* coord = phi.getCoordinates();
  const auto flux = bout::ion_energy::perpendicularFaces(Field3D{boussinesq_coeff}, Phi);
  std::array<BoutReal, 5> sums{};
  if (core_wall_owner) {
    const int cell = mesh->xstart, guard = cell - 1;
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        const BoutReal area = bout::ion_energy::radialWallArea(*coord, cell, guard, y, z);
        sums[0] += area;
        sums[1] += area * psi(cell, y, z);
        sums[2] += area * core_pressure_means[0];
        sums[3] += area * core_pressure_means[1];
        sums[4] += 0.25 * (Phi(cell, y, z) - Phi(guard, y, z)) * flux.x(guard, y, z);
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, sums.data(), 5, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  const BoutReal mean = sums[0] > 0 ? sums[1] / sums[0] : 0;
  BoutReal spread = 0;
  if (core_wall_owner) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      spread = std::max(
          spread,
          std::abs(0.5 * (meanZ(psi, mesh->xstart, y) + meanZ(psi, mesh->xstart - 1, y))
                   - mean));
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &spread, 1, MPI_DOUBLE, MPI_MAX, BoutComm::get());
  const BoutReal Tnorm = get<BoutReal>(output["Tnorm"]);
  const BoutReal Pnorm = SI::qe * Tnorm * get<BoutReal>(output["Nnorm"]);
  const BoutReal volume = pow(get<BoutReal>(output["rho_s0"]), 3);
  for (const auto& [name, value, units, conversion] :
       {std::tuple{"ion_core_psi_surface_mean", mean, "V", Tnorm},
        std::tuple{"ion_core_psi_wall_dc_spread", spread, "V", Tnorm},
        std::tuple{"ion_core_pressure_mean_e", sums[0] > 0 ? sums[2] / sums[0] : 0, "Pa",
                   Pnorm},
        std::tuple{"ion_core_pressure_mean_i", sums[0] > 0 ? sums[3] / sums[0] : 0, "Pa",
                   Pnorm},
        std::tuple{"ion_core_wall_KE_perp", sums[4], "J", Pnorm * volume}}) {
    set_with_attrs(output[name], value,
                   {{"time_dimension", "t"},
                    {"units", units},
                    {"conversion", conversion},
                    {"source", "ion_energy"}});
  }
  std::array<BoutReal, 12> residuals{};
  // These guards are the ones used for diamagnetic work, before sheath updates.
  const std::array<Field3D, 3> potentials{diamagnetic_phi, diamagnetic_psi,
                                          diamagnetic_phi + diamagnetic_psi};
  for (size_t group = 0; group < 2; ++group) {
    for (size_t pot = 0; pot < 3; ++pot) {
      const auto values = diamagnetic_boundaries[group]->sbpResidual(potentials[pot]);
      residuals[6 * group + 2 * pot] = values[0];
      residuals[6 * group + 2 * pot + 1] = values[1];
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, residuals.data(), 12, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  const std::array<const char*, 2> groups{"e", "i"};
  const std::array<const char*, 3> names{"phi", "psi", "Phi"};
  for (size_t group = 0; group < 2; ++group) {
    for (size_t pot = 0; pot < 3; ++pot) {
      for (size_t term = 0; term < 2; ++term) {
        set_with_attrs(
            output[std::string{term == 0 ? "diamagnetic_sbp_residual_"
                                         : "diamagnetic_sbp_scale_"}
                   + groups[group] + "_" + names[pot]],
            residuals[6 * group + 2 * pot + term],
            {{"time_dimension", "t"},
             {"units", "W"},
             {"conversion", Pnorm * volume * get<BoutReal>(output["Omega_ci"])},
             {"source", "ion_energy"}});
      }
    }
  }
}

void EvolveVorticityIonEnergy::updateTargetCurrent(const Options& state) {
  const auto* coord = phi.getCoordinates();
  const auto face_phi = toFieldAligned(get<Field3D>(state["fields"]["phi"]), "RGN_NOX");
  for (size_t side = 0; side < 2; ++side) {
    const bool lower = side == 0;
    const int cell = lower ? mesh->ystart : mesh->yend;
    const int guard = cell + (lower ? -1 : 1);
    target_parallel_current[side] = zeroFrom(phi);
    target_parallel_current[side].setDirectionY(YDirectionType::Aligned);
    target_area[side] = zeroFrom(phi);
    target_phi[side] = zeroFrom(phi);
    target_phi[side].setDirectionY(YDirectionType::Aligned);
    auto range = lower ? mesh->iterateBndryLowerY() : mesh->iterateBndryUpperY();
    for (; !range.isDone(); ++range) {
      const int x = *range;
      if (x < mesh->xstart || x > mesh->xend) {
        continue;
      }
      for (int z = 0; z < mesh->LocalNz; ++z) {
        target_area[side](x, cell, z) =
            (coord->J()(x, cell, z) + coord->J()(x, guard, z))
            / (sqrt(coord->g_22()(x, cell, z)) + sqrt(coord->g_22()(x, guard, z))) * 0.5
            * (coord->dx()(x, cell, z) + coord->dx()(x, guard, z)) * 0.5
            * (coord->dz()(x, cell, z) + coord->dz()(x, guard, z));
        target_phi[side](x, cell, z) =
            0.5 * (face_phi(x, cell, z) + face_phi(x, guard, z));
      }
    }
  }
  // Midpoints of completed density and velocity match the sheath's face states;
  // momentum averages can differ from their product and may be stale here.
  for (const auto& [name, species] : state["species"].getChildren()) {
    if (!species.isSet("charge") || !species.isSet("density")
        || !species.isSet("velocity")) {
      continue;
    }
    const BoutReal charge = get<BoutReal>(species["charge"]);
    if (charge == 0) {
      continue;
    }
    const auto density = toFieldAligned(get<Field3D>(species["density"]), "RGN_NOX");
    const auto velocity = toFieldAligned(get<Field3D>(species["velocity"]), "RGN_NOX");
    for (size_t side = 0; side < 2; ++side) {
      const bool lower = side == 0;
      const int cell = lower ? mesh->ystart : mesh->yend;
      const int guard = cell + (lower ? -1 : 1);
      auto range = lower ? mesh->iterateBndryLowerY() : mesh->iterateBndryUpperY();
      for (; !range.isDone(); ++range) {
        const int x = *range;
        if (x < mesh->xstart || x > mesh->xend) {
          continue;
        }
        for (int z = 0; z < mesh->LocalNz; ++z) {
          target_parallel_current[side](x, cell, z) +=
              (lower ? -1 : 1) * charge * target_area[side](x, cell, z) * 0.25
              * (density(x, cell, z) + density(x, guard, z))
              * (velocity(x, cell, z) + velocity(x, guard, z));
        }
      }
    }
  }
  for (size_t side = 0; side < 2; ++side) {
    target_parallel_current[side] =
        fromFieldAligned(target_parallel_current[side], "RGN_ALL");
  }
}

void EvolveVorticityIonEnergy::outputTargetCurrent(Options& output) const {
  if (!have_solution || !target_parallel_current[0].isAllocated()) {
    return;
  }
  const BoutReal current_unit = SI::qe * get<BoutReal>(output["Nnorm"])
                                * get<BoutReal>(output["Omega_ci"])
                                * pow(get<BoutReal>(output["rho_s0"]), 3);
  constexpr std::array<const char*, 4> labels{"lower_y", "upper_y", "lower_y_inner",
                                              "upper_y_inner"};
  constexpr std::array<const char*, 3> channels{"diamagnetic_open",
                                                "diamagnetic_effective", "parallel"};
  std::array<BoutReal, 12> totals{};
  for (size_t side = 0; side < 2; ++side) {
    const bool lower = side == 0;
    const std::string suffix = lower ? "lower" : "upper";
    const auto label = DomainBalance::target(mesh, lower);
    const size_t target = static_cast<size_t>(
        std::find(labels.begin(), labels.end(), label) - labels.begin());
    const std::array<Field3D, 3> currents{
        diamagnetic_boundaries[0]->targetFlux(lower, true)
            + diamagnetic_boundaries[1]->targetFlux(lower, true),
        diamagnetic_boundaries[0]->targetFlux(lower, false)
            + diamagnetic_boundaries[1]->targetFlux(lower, false),
        target_parallel_current[side]};
    for (size_t channel = 0; channel < channels.size(); ++channel) {
      // These fields contain area-integrated face currents, not volume densities.
      for (const auto& i : currents[channel].getRegion("RGN_NOBNDRY")) {
        totals[4 * channel + target] += currents[channel][i];
      }
      if (diagnose) {
        set_with_attrs(
            output["target_face_" + std::string{channels[channel]} + "_" + suffix],
            currents[channel],
            {{"time_dimension", "t"},
             {"units", "A"},
             {"conversion", current_unit},
             {"description",
              "Outward target current; adjacent physical cell in mesh coordinates"}});
      }
    }
    if (diagnose) {
      set_with_attrs(output["target_face_area_" + suffix], target_area[side],
                     {{"time_dimension", "t"},
                      {"units", "m^2"},
                      {"conversion", SQ(get<BoutReal>(output["rho_s0"]))}});
      set_with_attrs(
          output["target_face_phi_" + suffix], target_phi[side],
          {{"time_dimension", "t"},
           {"units", "V"},
           {"conversion", get<BoutReal>(output["Tnorm"])},
           {"description", "Sheath midpoint potential in field-aligned Z coordinates"}});
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, totals.data(), static_cast<int>(totals.size()), MPI_DOUBLE,
                MPI_SUM, BoutComm::get());
  for (size_t channel = 0; channel < channels.size(); ++channel) {
    for (size_t target = 0; target < labels.size(); ++target) {
      set_with_attrs(
          output["target_current_" + std::string{channels[channel]} + "_"
                 + labels[target]],
          totals[4 * channel + target],
          {{"time_dimension", "t"},
           {"units", "A"},
           {"conversion", current_unit},
           {"description", "Outward current through target; simulated domain"}});
    }
  }
}

void EvolveVorticityIonEnergy::projectCoreBoundaryState() {
  if (!uniform_core_wall) {
    return;
  }
  std::array<BoutReal, 2> status{};
  // This is the same first-X closed-surface guard as the vorticity component.
  if (mesh->firstX() && mesh->periodicY(mesh->xstart)) {
    const auto* coord = mesh->getCoordinates();
    const int guard = mesh->xstart - 1;
    BoutReal weighted[2]{};
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = mesh->zstart; z <= mesh->zend; ++z) {
        const BoutReal area =
            bout::ion_energy::radialWallArea(*coord, mesh->xstart, guard, y, z);
        weighted[0] += area * Vort(guard, y, z);
        weighted[1] += area;
      }
    }
    MPI_Comm comm_inner = mesh->getYcomm(0);
    MPI_Allreduce(MPI_IN_PLACE, weighted, 2, MPI_DOUBLE, MPI_SUM, comm_inner);
    if (!(weighted[1] > 0) || !std::isfinite(weighted[0] / weighted[1])) {
      status[1] = 1;
    } else {
      const BoutReal average = weighted[0] / weighted[1];
      for (int x = 0; x < mesh->xstart; ++x) {
        for (int y = mesh->ystart; y <= mesh->yend; ++y) {
          for (int z = mesh->zstart; z <= mesh->zend; ++z) {
            status[0] = std::max(status[0], std::abs(Vort(x, y, z) - average));
            Vort(x, y, z) = average;
          }
        }
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, status.data(), 2, MPI_DOUBLE, MPI_MAX, BoutComm::get());
  if (status[1] != 0) {
    throw BoutException("Core wall projection requires finite positive face areas");
  }
  core_projection_change = std::max(core_projection_change, status[0]);
  output_info.write("Core wall potential projection maximum change: {} (normalised)\n",
                    status[0]);
}

void EvolveVorticityIonEnergy::outputCoreWallState(Options& output) const {
  if (!uniform_core_wall) {
    return;
  }
  BoutReal extremes[2]{-std::numeric_limits<BoutReal>::infinity(),
                       -std::numeric_limits<BoutReal>::infinity()};
  BoutReal rate[2]{};
  if (core_wall_owner) {
    const auto* coord = mesh->getCoordinates();
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = mesh->zstart; z <= mesh->zend; ++z) {
        const BoutReal value = Vort(mesh->xstart - 1, y, z);
        extremes[0] = std::max(extremes[0], -value);
        extremes[1] = std::max(extremes[1], value);
        const BoutReal area = bout::ion_energy::radialWallArea(*coord, mesh->xstart,
                                                               mesh->xstart - 1, y, z);
        rate[0] += area * wall_rate_inner[static_cast<size_t>(y)];
        rate[1] += area;
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, extremes, 2, MPI_DOUBLE, MPI_MAX, BoutComm::get());
  MPI_Allreduce(MPI_IN_PLACE, rate, 2, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  const BoutReal voltage = get<BoutReal>(output["Tnorm"]);
  for (const auto& [name, value, units] :
       {std::tuple{"ion_core_wall_potential_spread",
                   (extremes[0] + extremes[1]) * voltage, "V"},
        std::tuple{"ion_core_wall_projection_change", core_projection_change * voltage,
                   "V"},
        std::tuple{"ion_core_wall_rate",
                   rate[0] / rate[1] * voltage * get<BoutReal>(output["Omega_ci"]),
                   "V s^-1"}}) {
    set_with_attrs(output[name], value,
                   {{"time_dimension", "t"}, {"units", units}, {"conversion", 1.0}});
  }
}

void EvolveVorticityIonEnergy::initialiseBoundaryState() {
  if (!radial_model.walls) {
    return;
  }
  BOUT_FOR(i, Vort.getRegion("RGN_BNDRY")) { Vort[i] = 0.0; }
  const auto initialise = [&](int interior, int guard, int begin, int end,
                              bool average_y) {
    std::vector<BoutReal> midpoints(static_cast<size_t>(mesh->LocalNy), 0.0);
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      midpoints[static_cast<size_t>(y)] =
          0.5 * (meanZ(phi, guard, y) + meanZ(phi, interior, y));
    }
    if (average_y) {
      const BoutReal average = fluxSurfaceAverage(midpoints, interior, guard);
      std::fill(midpoints.begin(), midpoints.end(), average);
    }
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int x = begin; x < end; ++x) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          Vort(x, y, z) = midpoints[static_cast<size_t>(y)];
        }
      }
    }
  };
  if (mesh->firstX()) {
    initialise(mesh->xstart, mesh->xstart - 1, 0, mesh->xstart,
               radial_model.core_flux_surface_average);
  }
  if (mesh->lastX()) {
    initialise(mesh->xend, mesh->xend + 1, mesh->xend + 1, mesh->LocalNx, false);
  }
}

void EvolveVorticityIonEnergy::applyPotentialBoundary() {
  if (!radial_model.walls) {
    return;
  }
  const auto apply = [&](int interior, int guard, int begin, int end, bool average_y) {
    std::vector<BoutReal> midpoints(static_cast<size_t>(mesh->LocalNy), 0.0);
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      midpoints[static_cast<size_t>(y)] = meanZ(Vort, guard, y);
    }
    if (average_y) {
      const BoutReal average = fluxSurfaceAverage(midpoints, interior, guard);
      std::fill(midpoints.begin(), midpoints.end(), average);
    }
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        phi(guard, y, z) = 2.0 * midpoints[static_cast<size_t>(y)] - phi(interior, y, z);
        for (int x = begin; x < end; ++x) {
          phi(x, y, z) = phi(guard, y, z);
        }
      }
    }
  };
  if (mesh->firstX()) {
    apply(mesh->xstart, mesh->xstart - 1, 0, mesh->xstart - 1,
          radial_model.core_flux_surface_average);
  }
  if (mesh->lastX()) {
    apply(mesh->xend, mesh->xend + 1, mesh->xend + 2, mesh->LocalNx, false);
  }
}

void EvolveVorticityIonEnergy::computeWallRates() {
  // Reset every RHS evaluation; no rate survives from a previous solver state.
  std::fill(wall_rate_inner.begin(), wall_rate_inner.end(), 0.0);
  std::fill(wall_rate_outer.begin(), wall_rate_outer.end(), 0.0);
  if (!radial_model.walls || !radial_model.evolve_wall_potential) {
    return;
  }
  const auto* coord = mesh->getCoordinates();
  const auto compute = [&](int interior, int guard, bool average_y,
                           std::vector<BoutReal>& rates) {
    BoutReal core_midpoint = 0.0;
    if (average_y) {
      std::vector<BoutReal> midpoints(static_cast<size_t>(mesh->LocalNy), 0.0);
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        midpoints[static_cast<size_t>(y)] = meanZ(Vort, guard, y);
      }
      core_midpoint = fluxSurfaceAverage(midpoints, interior, guard);
    }
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      const BoutReal midpoint = average_y ? core_midpoint : meanZ(Vort, guard, y);
      const BoutReal derivative = bout::ion_energy::wallInwardDerivative(
          midpoint, meanZ(phi, interior, y), meanZ(coord->dx(), interior, y));
      // For a 2D metric the mean g13 contribution vanishes on periodic Z.
      // With BOUT_USE_METRIC_3D we use Z-averaged geometry, averaging g11
      // before taking the square root to estimate the DC normal derivative.
      const BoutReal normal_metric =
          sqrt(0.5 * (meanZ(coord->g11(), guard, y) + meanZ(coord->g11(), interior, y)));
      rates[static_cast<size_t>(y)] =
          radial_model.phi_boundary_velocity * normal_metric * derivative;
    }
    if (average_y) {
      const BoutReal average = fluxSurfaceAverage(rates, interior, guard);
      // Y guard entries stay zero, including the DC values passed to chi.
      std::fill(rates.begin() + mesh->ystart, rates.begin() + mesh->yend + 1, average);
    }
  };
  if (mesh->firstX()) {
    if (!(uniform_core_wall && core_wall_owner
          && radial_model.mode
                 == bout::ion_energy::RadialBoundary::no_slip_core_zero_current)) {
      compute(mesh->xstart, mesh->xstart - 1, radial_model.core_flux_surface_average,
              wall_rate_inner);
    }
    if (uniform_core_wall && core_wall_owner
        && radial_model.mode == bout::ion_energy::RadialBoundary::no_slip_core_average) {
      BoutReal weighted[2]{};
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        for (int z = mesh->zstart; z <= mesh->zend; ++z) {
          const BoutReal area = bout::ion_energy::radialWallArea(*coord, mesh->xstart,
                                                                 mesh->xstart - 1, y, z);
          weighted[0] += area * wall_rate_inner[static_cast<size_t>(y)];
          weighted[1] += area;
        }
      }
      MPI_Allreduce(MPI_IN_PLACE, weighted, 2, MPI_DOUBLE, MPI_SUM, mesh->getYcomm(0));
      std::fill(wall_rate_inner.begin() + mesh->ystart,
                wall_rate_inner.begin() + mesh->yend + 1, weighted[0] / weighted[1]);
    }
  }
  if (mesh->lastX()) {
    compute(mesh->xend, mesh->xend + 1, false, wall_rate_outer);
  }
}

void EvolveVorticityIonEnergy::writeWallRates() {
  writeRadialValues(ddt(Vort), wall_rate_inner, wall_rate_outer);
}

void EvolveVorticityIonEnergy::restartVars(Options& state) {
  // The first call is the postInit hook, after solver variables were loaded.
  if (restore_phi_on_restart) {
    restore_phi_on_restart = false;
    if (state.isSet("phi")) {
      phi = state["phi"].as<Field3D>();
      phi_guess = copy(phi);
    }
    if (radial_model.walls) {
      const int version = state["ion_energy_boundary_state_version"].withDefault(0);
      if (version < 0 || version > 1) {
        throw BoutException("Unsupported ion energy boundary state version {}", version);
      }
      if (version == 0) {
        initialiseBoundaryState();
      }
      projectCoreBoundaryState();
    }
  }
  if (radial_model.walls) {
    set_with_attrs(state["ion_energy_boundary_state_version"], 1,
                   {{"description", "Restart Vort physical radial boundary cells store "
                                    "phi midpoints in normalised potential units"}});
  }
  set_with_attrs(
      state["phi"], phi,
      {{"long_name", "plasma potential"}, {"source", "evolve_vorticity_ion_energy"}});
}

Field3D EvolveVorticityIonEnergy::sumIonEnergySources(const Options& allspecies) const {
  Field3D src = 0.0;
  forAllIons(allspecies, [&](const Options& species) {
    if (species.isSet("energy_source")) {
      src += get<Field3D>(species["energy_source"]); // Thermal energy only
    }
    if (species.isSet("velocity")) {
      const Field3D V = get<Field3D>(species["velocity"]);
      if (species.isSet("momentum_source")) {
        src += V * get<Field3D>(species["momentum_source"]);
      }
      if (species.isSet("density_source")) {
        const BoutReal AA = get<BoutReal>(species["AA"]);
        src -= 0.5 * AA * SQ(V) * get<Field3D>(species["density_source"]);
        if (floor_recovery.enabled && species.isSet("floor_density_source")) {
          // Cold recovery particles carry zero total energy. Dilution reduces
          // kinetic energy, which is retained as heat by total-energy recovery.
          src += 0.5 * AA * SQ(V) * get<Field3D>(species["floor_density_source"]);
        }
      }
      // Polarisation advection is already present in the total-energy flux.
      // Remove its local kinetic-energy conversion using the completed V.

      if (species.isSet("polarisation_momentum_source")) {
        src -= V * get<Field3D>(species["polarisation_momentum_source"]);
      }
      if (species.isSet("polarisation_density_source")) {
        const BoutReal AA = get<BoutReal>(species["AA"]);
        src += 0.5 * AA * SQ(V) * get<Field3D>(species["polarisation_density_source"]);
      }
    }
  });
  return src;
}

// Use exactly the same face fluxes as the forward vorticity operator.
Field3D EvolveVorticityIonEnergy::calculateKEperp(const Field3D& phi,
                                                  const Field3D& psi) const {
  return bout::ion_energy::kineticEnergyPerp(boussinesq_coeff, phi + psi);
}

Field3D EvolveVorticityIonEnergy::correctPotential(const Field3D& rhs,
                                                   const Field3D& potential) const {
  if (phiFVSolver) {
    return potential
           + phiFVSolver->solve(
               rhs - bout::ion_energy::Div_a_Grad_perp_XZ(boussinesq_coeff, potential),
               &rhs);
  }
  return correctPotential(rhs, potential, *phiSolver);
}

Field3D EvolveVorticityIonEnergy::correctPotential(const Field3D& rhs,
                                                   const Field3D& potential,
                                                   Laplacian& approximate_inverse) const {
  // Homogeneous correction boundaries preserve the supplied local Phi wall
  // midpoint phi_w + psi_w(z), including phi_w restored from a restart.
  Field3D residual{zeroFrom(rhs)};
  const Field3D forward =
      bout::ion_energy::Div_a_Grad_perp_XZ(boussinesq_coeff, potential);
  BOUT_FOR(i, residual.getRegion("RGN_NOBNDRY")) {
    residual[i] = (rhs[i] - forward[i]) / boussinesq_coeff[i];
  }
  const Field3D approximate = approximate_inverse.solve(residual, zeroFrom(potential));
  // Spectral solvers can leave Y guard cells uninitialised. Only copy the
  // X-Z planes they solve; communication supplies inter-process Y guards.
  Field3D correction{zeroFrom(potential)};
  BOUT_FOR(i, correction.getRegion("RGN_NOY")) { correction[i] = approximate[i]; }
  mesh->communicate(correction);
  return potential + correction;
}

void EvolveVorticityIonEnergy::recordThermalMargin() {
  thermal_margin =
      (floor_recovery.enabled ? Eion_unfloored : Eion) - ion_KE_parallel - ion_KE_perp;
  int rank;
  MPI_Comm_rank(BoutComm::get(), &rank);
  struct {
    double value;
    int rank;
  } local_min{std::numeric_limits<double>::infinity(), rank}, global_min{};
  std::array<int, 3> location{-1, -1, -1};
  std::array<BoutReal, 3> local_volume{}, global_volume{};
  const auto* coord = thermal_margin.getCoordinates();
  for (const auto& i : thermal_margin.getRegion("RGN_NOBNDRY")) {
    const BoutReal h = thermal_margin[i];
    const BoutReal volume =
        coord->J()[i] * coord->dx()[i] * coord->dy()[i] * coord->dz()[i];
    local_volume[0] += volume;
    if (h < 0) {
      local_volume[1] += volume;
      local_volume[2] -= h * volume;
    }
    if (h < local_min.value) {
      local_min.value = h;
      location = {mesh->getGlobalXIndex(i.x()), mesh->getGlobalYIndex(i.y()),
                  mesh->getGlobalZIndex(i.z())};
    }
  }
  MPI_Allreduce(&local_min, &global_min, 1, MPI_DOUBLE_INT, MPI_MINLOC, BoutComm::get());
  MPI_Allreduce(local_volume.data(), global_volume.data(), 3, MPI_DOUBLE, MPI_SUM,
                BoutComm::get());
  if (global_min.value < thermal_margin_min) {
    MPI_Bcast(location.data(), 3, MPI_INT, global_min.rank, BoutComm::get());
    thermal_margin_min = global_min.value;
    thermal_min_location = location;
  }
  thermal_negative_fraction =
      std::max(thermal_negative_fraction, global_volume[1] / global_volume[0]);
  thermal_deficit = std::max(thermal_deficit, global_volume[2]);
}
