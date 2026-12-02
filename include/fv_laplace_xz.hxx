#pragma once

#include <bout/cyclic_reduction.hxx>
#include <bout/dcomplex.hxx>
#include <bout/field3d.hxx>

/// Require a static, Z-independent, cell-centred FV X-Z stencil.
/// All ranks report the same failing factor before any distributed solve starts.
void validateFVLaplaceXZ(const Field3D& coefficient);

/// Exact inverse of ion_energy::Div_a_Grad_perp_XZ for static Fourier geometry.
/// Flags INVERT_DC_GRAD and INVERT_AC_GRAD select homogeneous Neumann rows;
/// other modes have midpoint Dirichlet rows. Singular DC has zero arithmetic mean.
class FVLaplaceXZ {
public:
  FVLaplaceXZ(const Field3D& coefficient, int inner_flags = 0, int outer_flags = 0,
              bool core_ac_flux_closed = false);
  /// A refinement may supply its original source to scale null-mode roundoff.
  Field3D solve(const Field3D& rhs, const Field3D* reference_rhs = nullptr);
  BoutReal selfCheckResidual() const { return self_check_residual; }
  /// Close normal AC flux at the core while preserving the current guard DC.
  void applyCoreACBoundary(Field3D& field) const;

private:
  Mesh* mesh;
  Field3D coefficient;
  int inner_flags, outer_flags, nx, ny, modes;
  bool constant_null_mode;
  bool core_ac_flux_closed;
  Matrix<dcomplex> lower, diagonal, upper;
  Matrix<BoutReal> row_scale;
  CyclicReduce<dcomplex> radial_solver;
  BoutReal self_check_residual{0};
  void assemble();
  void applyBoundary(Field3D& field) const;
  dcomplex coreACMultiplier(int y, int mode) const;
};
