#include "cf/1d/MultiphasePumpMap.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

/// Locate v on a strictly ascending grid: the cell index and the fraction
/// inside it. Outside the grid the value clamps to the edge cell at
/// fraction 0 or 1 -- the same convention the PVT property tables use.
void locate(const std::vector<double>& grid, double v,
            std::size_t& lo, std::size_t& hi, double& frac)
{
    if (v <= grid.front())
    {
        lo = 0;
        hi = 1;
        frac = 0.0;
        return;
    }
    if (v >= grid.back())
    {
        lo = grid.size() - 2;
        hi = grid.size() - 1;
        frac = 1.0;
        return;
    }
    const auto it = std::upper_bound(grid.begin(), grid.end(), v);
    hi = static_cast<std::size_t>(it - grid.begin());
    lo = hi - 1;
    frac = (v - grid[lo]) / (grid[hi] - grid[lo]);
}

double sample(const std::vector<double>& values,
              const std::vector<double>& gvfGrid,
              const std::vector<double>& fnGrid,
              std::size_t i0, std::size_t i1, double fx,
              std::size_t j0, std::size_t j1, double fy)
{
    const std::size_t ny = fnGrid.size();
    const double v00 = values[i0 * ny + j0];
    const double v01 = values[i0 * ny + j1];
    const double v10 = values[i1 * ny + j0];
    const double v11 = values[i1 * ny + j1];
    const double a = v00 + fx * (v10 - v00);
    const double b = v01 + fx * (v11 - v01);
    return a + fy * (b - a);
}

} // namespace

MultiphasePumpMapSolution multiphasePumpMapSolve(const MultiphasePumpMap& m)
{
    if (m.gvfGrid.size() < 2 || m.fnGrid.size() < 2)
        cfFatal("multiphasePumpMap: a pump map needs at least 2 points "
                "per axis");
    if (!(m.operatingFn > 0.0))
        cfFatal("multiphasePumpMap: the operating shaft speed is positive");
    if (!(m.operatingGvf >= 0.0) || !(m.operatingGvf <= 1.0))
        cfFatal("multiphasePumpMap: the suction GVF is a volume fraction "
                "in [0,1]");
    for (std::size_t i = 1; i < m.gvfGrid.size(); ++i)
        if (!(m.gvfGrid[i] > m.gvfGrid[i - 1]))
            cfFatal("multiphasePumpMap: the GVF grid must be strictly "
                    "ascending");
    for (std::size_t j = 1; j < m.fnGrid.size(); ++j)
        if (!(m.fnGrid[j] > m.fnGrid[j - 1]))
            cfFatal("multiphasePumpMap: the FN grid must be strictly "
                    "ascending");
    if (!(m.gvfGrid.front() >= 0.0) || !(m.gvfGrid.back() <= 1.0))
        cfFatal("multiphasePumpMap: the GVF grid sits inside [0,1]");

    const std::size_t cells = m.gvfGrid.size() * m.fnGrid.size();
    if (m.flow.size() != cells || m.dp.size() != cells || m.power.size() != cells)
        cfFatal("multiphasePumpMap: each table needs gvfGrid x fnGrid = "
                + std::to_string(cells) + " values (flow "
                + std::to_string(m.flow.size()) + ", dp "
                + std::to_string(m.dp.size()) + ", power "
                + std::to_string(m.power.size()) + ")");
    for (double q : m.flow)
        if (!(q >= 0.0)) cfFatal("multiphasePumpMap: map flows are non-negative");
    for (double d : m.dp)
        if (!(d >= 0.0)) cfFatal("multiphasePumpMap: map pressure rises are "
                                 "non-negative: the pump does not consume "
                                 "head");
    for (double p : m.power)
        if (!(p >= 0.0)) cfFatal("multiphasePumpMap: map shaft powers are "
                                 "non-negative");

    std::size_t i0 = 0, i1 = 0, j0 = 0, j1 = 0;
    double fx = 0, fy = 0;
    locate(m.gvfGrid, m.operatingGvf, i0, i1, fx);
    locate(m.fnGrid, m.operatingFn, j0, j1, fy);

    MultiphasePumpMapSolution s;
    s.flow = sample(m.flow, m.gvfGrid, m.fnGrid, i0, i1, fx, j0, j1, fy);
    const double dp = sample(m.dp, m.gvfGrid, m.fnGrid, i0, i1, fx, j0, j1, fy);
    s.shaftPower = sample(m.power, m.gvfGrid, m.fnGrid, i0, i1, fx, j0, j1, fy);

    // The gas-lock boundary: as the suction gas fraction approaches unity
    // the map's head collapses, and at zero head the pump moves nothing
    // hydraulically -- locked, regardless of what the shaft is burning.
    if (dp <= 0.0)
    {
        s.pressureRise = 0.0;
        s.gasLocked = true;
        return s;
    }
    s.pressureRise = dp;
    s.hydraulicPower = dp * s.flow;
    if (s.shaftPower > 0.0) s.efficiency = s.hydraulicPower / s.shaftPower;
    return s;
}

} // namespace cf
