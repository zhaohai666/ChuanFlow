#include "cf/fvm/Overset.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

void OversetOptions::validate() const
{
    if (!std::isfinite(centre.x) || !std::isfinite(centre.y))
        cfFatal("overset: component centre must be finite");
    if (!(holeRadius > 0) || !std::isfinite(holeRadius))
        cfFatal("overset: holeRadius must be finite and positive");
    if (!std::isfinite(z0) || !std::isfinite(z1) || !(z1 > z0))
        cfFatal("overset: needs z0 < z1");
}

void BoxGrid::validate() const
{
    for (int a = 0; a < 3; ++a)
    {
        if (n[a] < 1) cfFatal("overset: background cell counts must be >= 1");
        if (!(mx[a] > mn[a])) cfFatal("overset: background max must exceed min");
    }
}

std::vector<char> oversetBlanked(const polyMesh& bg, const OversetOptions& opt)
{
    opt.validate();
    std::vector<char> blank(static_cast<std::size_t>(bg.nCells()), 0);
    const auto& centres = bg.cellCentres();
    for (label c = 0; c < bg.nCells(); ++c)
    {
        const Vector& x = centres[static_cast<std::size_t>(c)];
        const scalar dx = x.x - opt.centre.x, dy = x.y - opt.centre.y;
        const scalar r = std::sqrt(dx * dx + dy * dy);
        if (r < opt.holeRadius && x.z >= opt.z0 && x.z <= opt.z1)
            blank[static_cast<std::size_t>(c)] = 1;
    }
    return blank;
}

std::vector<char> oversetFringe(const polyMesh& comp, const OversetOptions& opt)
{
    opt.validate();
    std::vector<char> fringe(static_cast<std::size_t>(comp.nCells()), 0);
    const auto& centres = comp.cellCentres();
    for (label c = 0; c < comp.nCells(); ++c)
    {
        const Vector& x = centres[static_cast<std::size_t>(c)];
        const scalar dx = x.x - opt.centre.x, dy = x.y - opt.centre.y;
        const scalar r = std::sqrt(dx * dx + dy * dy);
        if (r > opt.holeRadius) fringe[static_cast<std::size_t>(c)] = 1;
    }
    return fringe;
}

TrilinearStencil trilinearStencil(const BoxGrid& grid, const Vector& p)
{
    grid.validate();
    const scalar len[3] = {grid.mx.x - grid.mn.x, grid.mx.y - grid.mn.y,
                           grid.mx.z - grid.mn.z};
    scalar s[3], f[3];
    label i0[3];
    for (int a = 0; a < 3; ++a)
    {
        const scalar coord = p[a];
        const scalar lo = grid.mn[a], hi = grid.mx[a];
        const scalar tol = 1e-9 * std::max(1.0, len[a]);
        if (coord < lo - tol || coord > hi + tol)
            cfFatal("overset: donor point (" + std::to_string(p.x) + " "
                    + std::to_string(p.y) + " " + std::to_string(p.z)
                    + ") lies outside the background box at axis "
                    + std::to_string(a));
        const scalar u = (coord - lo) / (hi - lo);
        s[a] = u * static_cast<scalar>(grid.n[a]) - 0.5;
        if (grid.n[a] == 1)
        {
            i0[a] = 0;
            f[a] = 0;
        }
        else
        {
            if (s[a] < 0) s[a] = 0;
            const scalar smax = static_cast<scalar>(grid.n[a] - 1) - 1e-12;
            if (s[a] > smax) s[a] = smax;
            i0[a] = static_cast<label>(std::floor(s[a]));
            if (i0[a] < 0) i0[a] = 0;
            if (i0[a] > grid.n[a] - 2) i0[a] = grid.n[a] - 2;
            f[a] = s[a] - static_cast<scalar>(i0[a]);
            if (f[a] < 0) f[a] = 0;
            if (f[a] > 1) f[a] = 1;
        }
    }
    TrilinearStencil st;
    int k = 0;
    for (int c = 0; c < 2; ++c)
    {
        const label iz = (c == 0) ? i0[2] : std::min(i0[2] + 1, grid.n[2] - 1);
        const scalar wz = (c == 0) ? (1.0 - f[2]) : f[2];
        for (int b = 0; b < 2; ++b)
        {
            const label iy = (b == 0) ? i0[1] : std::min(i0[1] + 1, grid.n[1] - 1);
            const scalar wy = (b == 0) ? (1.0 - f[1]) : f[1];
            for (int a = 0; a < 2; ++a)
            {
                const label ix = (a == 0) ? i0[0] : std::min(i0[0] + 1, grid.n[0] - 1);
                const scalar wx = (a == 0) ? (1.0 - f[0]) : f[0];
                st.cell[k] = ix + grid.n[0] * (iy + grid.n[1] * iz);
                st.weight[k] = wx * wy * wz;
                ++k;
            }
        }
    }
    return st;
}

scalar trilinearSample(const BoxGrid& grid, const Field<scalar>& bgValues,
                       const Vector& p)
{
    const TrilinearStencil st = trilinearStencil(grid, p);
    scalar v = 0;
    for (int k = 0; k < 8; ++k)
    {
        if (st.cell[k] < 0 || static_cast<std::size_t>(st.cell[k]) >= bgValues.size())
            cfFatal("overset: donor cell out of range");
        v += st.weight[k] * bgValues[static_cast<std::size_t>(st.cell[k])];
    }
    return v;
}

} // namespace cf
