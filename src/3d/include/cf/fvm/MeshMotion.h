#pragma once

#include "cf/common/Field.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.501 (S1/S2): rigid rotation helpers shared by the sliding-mesh and overset
/// increments.
///
/// A rotating zone is moved by turning every vertex rigidly about `axis`
/// through `origin` by `angle` radians (right-handed). The transformation is an
/// isometry, so the cell volumes and face areas of the moved zone are unchanged
/// up to round-off; the only thing that changes is their position, which is
/// what the GCL (d V/dt = sum U_m . Sf) has to attest.
///
/// `rotatePoints` refuses an unknown/zero axis, a non-finite angle/point, and
/// any mesh whose faces are not currently valid (the geometry cache is
/// refreshed by `movePoints`). `rigidRotationVertexVelocity` returns U_m(x) =
/// omega x (x - origin) evaluated at the CURRENT vertex positions -- the
/// velocity of a solid-body rotation at the state the mesh is in now.
void rotatePoints(polyMesh& mesh, const Vector& axis, const Vector& origin,
                  scalar angle);

Field<Vector> rigidRotationVertexVelocity(const polyMesh& mesh, const Vector& axis,
                                          const Vector& origin, scalar omega);

/// Right-handed Rodrigues rotation of a free vector by `angle` about unit
/// `axis` (the caller normalises; zero axis is refused).
Vector rotateVector(const Vector& v, const Vector& axis, scalar angle);

} // namespace cf
