#include "cf/fvm/Fsi.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

std::vector<scalar> solveClampedBeam(int intervals, scalar length, scalar rigidity,
                                     const std::vector<scalar>& q)
{
    if (intervals < 3)
        cfFatal("fsi: beam needs at least 3 intervals");
    if (!(length > 0) || !std::isfinite(length))
        cfFatal("fsi: beam length must be positive");
    if (!(rigidity > 0) || !std::isfinite(rigidity))
        cfFatal("fsi: beam rigidity EI must be positive and finite");
    const std::size_t n = static_cast<std::size_t>(intervals);
    if (q.size() != n + 1)
        cfFatal("fsi: beam load has " + std::to_string(q.size())
                + " entries for " + std::to_string(n + 1) + " nodes");
    const scalar h = length / static_cast<scalar>(n);
    const scalar coef = rigidity / (h * h * h * h);
    const int m = intervals - 1; // unknowns w_1 .. w_{n-1}
    std::vector<std::vector<scalar>> A(static_cast<std::size_t>(m),
                                       std::vector<scalar>(static_cast<std::size_t>(m) + 1, 0.0));
    for (int i = 1; i < intervals; ++i)
    {
        const int row = i - 1;
        const int offset[5] = {-2, -1, 0, 1, 2};
        const scalar c[5] = {1.0, -4.0, 6.0, -4.0, 1.0};
        for (int k = 0; k < 5; ++k)
        {
            int j = i + offset[k];
            if (j == -1) j = 1;              // ghost w_-1 = w_1
            else if (j == intervals + 1) j = intervals - 1; // ghost w_{n+1} = w_{n-1}
            if (j <= 0 || j >= intervals) continue;         // w_0 = w_n = 0
            A[static_cast<std::size_t>(row)][static_cast<std::size_t>(j - 1)]
                += coef * c[k];
        }
        A[static_cast<std::size_t>(row)][static_cast<std::size_t>(m)] = q[static_cast<std::size_t>(i)];
    }
    // Gaussian elimination with partial pivoting (m is small: <= ~100).
    for (int col = 0; col < m; ++col)
    {
        int piv = col;
        scalar best = std::abs(A[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)]);
        for (int r = col + 1; r < m; ++r)
        {
            const scalar v = std::abs(A[static_cast<std::size_t>(r)][static_cast<std::size_t>(col)]);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0)) cfFatal("fsi: singular beam system");
        if (piv != col) std::swap(A[static_cast<std::size_t>(col)],
                                  A[static_cast<std::size_t>(piv)]);
        const scalar d = A[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)];
        for (int r = col + 1; r < m; ++r)
        {
            const scalar f = A[static_cast<std::size_t>(r)][static_cast<std::size_t>(col)] / d;
            if (f == 0) continue;
            for (int j = col; j <= m; ++j)
                A[static_cast<std::size_t>(r)][static_cast<std::size_t>(j)]
                    -= f * A[static_cast<std::size_t>(col)][static_cast<std::size_t>(j)];
        }
    }
    std::vector<scalar> x(static_cast<std::size_t>(m), 0.0);
    for (int r = m - 1; r >= 0; --r)
    {
        scalar s = A[static_cast<std::size_t>(r)][static_cast<std::size_t>(m)];
        for (int j = r + 1; j < m; ++j)
            s -= A[static_cast<std::size_t>(r)][static_cast<std::size_t>(j)]
                 * x[static_cast<std::size_t>(j)];
        x[static_cast<std::size_t>(r)] =
            s / A[static_cast<std::size_t>(r)][static_cast<std::size_t>(r)];
    }
    std::vector<scalar> w(n + 1, 0.0);
    for (int i = 1; i < intervals; ++i) w[static_cast<std::size_t>(i)] = x[static_cast<std::size_t>(i - 1)];
    return w;
}

std::vector<scalar> beamNodalLoad(const polyMesh& mesh, const Field<scalar>& pCells,
                                  label patch, int intervals, scalar x0, scalar length,
                                  scalar pRef)
{
    if (intervals < 1) cfFatal("fsi: beam needs at least one interval");
    if (!(length > 0)) cfFatal("fsi: beam length must be positive");
    if (patch < 0 || patch >= mesh.nPatches()) cfFatal("fsi: invalid wall patch");
    if (pCells.size() != static_cast<std::size_t>(mesh.nCells()))
        cfFatal("fsi: pressure field does not match the mesh");
    const scalar h = length / static_cast<scalar>(intervals);
    std::vector<scalar> force(static_cast<std::size_t>(intervals + 1), 0.0);
    const auto& faces = mesh.patches()[static_cast<std::size_t>(patch)];
    const auto& centres = mesh.faceCentres();
    const auto& areas = mesh.faceAreas();
    const auto& owner = mesh.owner();
    for (label f = faces.start; f < faces.start + faces.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar xf = centres[u].x;
        const scalar dp = pCells[static_cast<std::size_t>(owner[u])] - pRef;
        const scalar load = dp * areas[u];
        for (int i = 0; i <= intervals; ++i)
        {
            const scalar xi = x0 + static_cast<scalar>(i) * h;
            const scalar shape = 1.0 - std::abs(xf - xi) / h;
            if (shape > 0) force[static_cast<std::size_t>(i)] += load * shape;
        }
    }
    std::vector<scalar> q(static_cast<std::size_t>(intervals + 1), 0.0);
    for (int i = 0; i <= intervals; ++i)
        q[static_cast<std::size_t>(i)] = force[static_cast<std::size_t>(i)] / h;
    return q;
}

Field<Vector> wallMorphedPoints(const Field<Vector>& basePoints,
                                const std::vector<scalar>& w, scalar x0, scalar length,
                                scalar yBottom, scalar yTop)
{
    const std::size_t intervals = w.empty() ? 0 : w.size() - 1;
    if (intervals < 1) cfFatal("fsi: beam deflection has no nodes");
    if (!(length > 0)) cfFatal("fsi: beam length must be positive");
    if (!(yTop > yBottom)) cfFatal("fsi: mesh wall top must be above the bottom");
    Field<Vector> out(basePoints.size(), Vector::zero());
    for (std::size_t p = 0; p < basePoints.size(); ++p)
    {
        const Vector& x = basePoints[p];
        scalar s = (x.x - x0) / length;
        if (s < 0) s = 0;
        if (s > 1) s = 1;
        s *= static_cast<scalar>(intervals);
        std::size_t i0 = static_cast<std::size_t>(std::floor(s));
        if (i0 >= intervals) i0 = intervals - 1;
        const scalar frac = s - static_cast<scalar>(i0);
        const scalar wv = w[i0] * (1.0 - frac) + w[i0 + 1] * frac;
        const scalar scale = (x.y - yBottom) / (yTop - yBottom);
        out[p] = Vector{x.x, x.y + wv * scale, x.z};
    }
    return out;
}

} // namespace cf
