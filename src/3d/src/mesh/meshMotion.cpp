#include "cf/fvm/MeshMotion.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

Vector rotateVector(const Vector& v, const Vector& axis, scalar angle)
{
    const scalar n = mag(axis);
    if (!(n > 0) || !std::isfinite(n))
        cfFatal("meshMotion: rotation axis must be finite and non-zero");
    const Vector a = axis / n;
    if (!std::isfinite(angle))
        cfFatal("meshMotion: rotation angle must be finite");
    const scalar c = std::cos(angle), s = std::sin(angle);
    return v * c + cross(a, v) * s + a * (dot(a, v) * (1.0 - c));
}

void rotatePoints(polyMesh& mesh, const Vector& axis, const Vector& origin,
                  scalar angle)
{
    if (!(mag(axis) > 0) || !std::isfinite(mag(axis)))
        cfFatal("meshMotion: rotation axis must be finite and non-zero");
    if (!std::isfinite(angle))
        cfFatal("meshMotion: rotation angle must be finite");
    const Field<Vector>& pts = mesh.points();
    Field<Vector> moved(pts.size(), Vector::zero());
    for (std::size_t i = 0; i < pts.size(); ++i)
        moved[i] = origin + rotateVector(pts[i] - origin, axis, angle);
    mesh.movePoints(moved);
}

Field<Vector> rigidRotationVertexVelocity(const polyMesh& mesh, const Vector& axis,
                                          const Vector& origin, scalar omega)
{
    if (!(mag(axis) > 0) || !std::isfinite(mag(axis)))
        cfFatal("meshMotion: rotation axis must be finite and non-zero");
    if (!std::isfinite(omega))
        cfFatal("meshMotion: rotation speed must be finite");
    const Vector w = axis * (omega / mag(axis));
    const Field<Vector>& pts = mesh.points();
    Field<Vector> v(pts.size(), Vector::zero());
    for (std::size_t i = 0; i < pts.size(); ++i)
        v[i] = cross(w, pts[i] - origin);
    return v;
}

} // namespace cf
