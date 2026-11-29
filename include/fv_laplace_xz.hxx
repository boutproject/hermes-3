#pragma once

#include <bout/field3d.hxx>

/// Require a static, Z-independent, cell-centred FV X-Z stencil.
/// All ranks report the same failing factor before any distributed solve starts.
void validateFVLaplaceXZ(const Field3D& coefficient);
