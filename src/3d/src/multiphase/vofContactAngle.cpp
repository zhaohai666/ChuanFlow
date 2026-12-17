#include "cf/multiphase/VofContactAngle.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "cf/common/Error.h"

namespace cf::vof
{

namespace
{

scalar radians(scalar deg) { return deg * 3.14159265358979323846 / 180.0; }

Vector wallNormal(const polyMesh& mesh, label face)
{
    const Vector sf = mesh.faceSf()[static_cast<std::size_t>(face)];
    const scalar m = mag(sf);
    if (!(m > 0)) cfFatal("vof: contactAngle wall face has zero area");
    return sf * (1.0 / m);
}

} // namespace

Field<Vector> applyContactAngle(const polyMesh& mesh, const Field<Vector>& normal,
                                const std::vector<ContactAngleWall>& walls)
{
    const label nC = mesh.nCells();
    if (static_cast<label>(normal.size()) != nC)
        cfFatal("vof: contactAngle normal must hold one value per cell");
    Field<Vector> out = normal;
    for (const ContactAngleWall& w : walls)
    {
        if (w.patch < 0 || w.patch >= mesh.nPatches())
            cfFatal("vof: contactAngle wall patch index is not in the mesh");
        if (!(w.thetaDeg >= 0.0 && w.thetaDeg <= 180.0) || !std::isfinite(w.thetaDeg))
            cfFatal("vof: contactAngle angle must lie in [0, 180] degrees");
        const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(w.patch)];
        const scalar th = radians(w.thetaDeg);
        const scalar st = std::sin(th), ct = std::cos(th);
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            const label o = mesh.owner()[static_cast<std::size_t>(f)];
            const std::size_t u = static_cast<std::size_t>(o);
            if (mag2(out[u]) == 0) continue; // no interface in this cell
            const Vector nw = wallNormal(mesh, f); // outward, into the solid
            const Vector n = out[u];
            Vector t = n - nw * dot(n, nw);
            scalar tm = mag(t);
            if (tm < 1e-12)
            {
                // the cell normal is wall-normal already: pick a deterministic
                // tangent from the coordinate axis least aligned with the wall
                Vector ref{1.0, 0.0, 0.0};
                if (std::abs(nw.x) > std::abs(nw.y)) ref = Vector{0.0, 1.0, 0.0};
                if (std::abs(nw.z) > std::abs(nw.x) && std::abs(nw.z) > std::abs(nw.y))
                    ref = Vector{0.0, 0.0, 1.0};
                t = ref - nw * dot(ref, nw);
                tm = mag(t);
            }
            t = t * (1.0 / tm);
            out[u] = t * st - nw * ct;
        }
    }
    return out;
}

ContactAngleState contactAngleState(const polyMesh& mesh, const Field<Vector>& normal,
                                    const std::vector<ContactAngleWall>& walls)
{
    const label nC = mesh.nCells();
    if (static_cast<label>(normal.size()) != nC)
        cfFatal("vof: contactAngle normal must hold one value per cell");

    ContactAngleState st;
    st.cosTheta = Field<scalar>(static_cast<std::size_t>(nC), 0.0);
    std::vector<char> marked(static_cast<std::size_t>(nC), 0);
    std::vector<scalar> target(static_cast<std::size_t>(nC), 0.0);
    std::vector<Vector> nwCell(static_cast<std::size_t>(nC), Vector::zero());

    for (const ContactAngleWall& w : walls)
    {
        if (w.patch < 0 || w.patch >= mesh.nPatches())
            cfFatal("vof: contactAngle wall patch index is not in the mesh");
        const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(w.patch)];
        const scalar ct = std::cos(radians(w.thetaDeg));
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            const label o = mesh.owner()[static_cast<std::size_t>(f)];
            const std::size_t u = static_cast<std::size_t>(o);
            if (mag2(normal[u]) == 0) continue;
            marked[u] = 1;
            target[u] = ct;
            nwCell[u] = wallNormal(mesh, f);
        }
    }

    scalar sum = 0;
    for (label c = 0; c < nC; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (!marked[u]) continue;
        const scalar cosT = -dot(normal[u], nwCell[u]);
        st.cosTheta[u] = cosT;
        ++st.cells;
        sum += cosT;
        st.maxDeviation = std::max(st.maxDeviation, std::abs(cosT - target[u]));
    }
    if (st.cells > 0) st.meanCos = sum / static_cast<scalar>(st.cells);
    return st;
}

} // namespace cf::vof
