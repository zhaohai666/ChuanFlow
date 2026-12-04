#pragma once

#include <vector>

namespace cf
{

/// 5.281 family, batch 18: the table-driven multiphase booster pump --
/// the Framo pump map.
///
/// The vendor's Framo multiphase pump model (Framo Engineering AS, Fortran
/// origin) is a monolith whose pump maps are the manufacturer's test-rig data: the
/// published physics is the SHAPE -- a multiphase pump whose duty point
/// (flow, pressure rise, shaft power) is a function of the suction gas
/// volume fraction and the shaft speed, tabulated on a GVF x FN grid and
/// read by interpolation -- while the numbers are the vendor's property.
/// Its output header is exactly that triple:
///     CASE|PID|FQ|FZ|QO|QW|QG|P|ROG|ROL|FNout|DP|POW
/// with the map itself printed as "FRAMO Multiphase Pump Map FQ =",
/// "GVF =", and the envelope points Qmax_DPmin / Qmin_DPmax / DPMAX.
///
/// The element here is the reproducible mechanism: three tables FQ / DP /
/// POW on the (GVF, FN) grid, bilinear interpolation with the edges
/// clamped (the same convention the PVT tables use in cf::pvt), and the
/// gas-lock boundary -- a multiphase pump loses its pressure rise as the
/// suction gas fraction approaches unity, and once the interpolated DP
/// collapses to zero the pump is gas-locked: no head, no hydraulic power,
/// whatever the shaft is still burning.
///
/// The tables are declared in SI: flow m3/s at suction conditions,
/// pressure rise Pa, shaft power W. GVF is the volume fraction of free
/// gas at the suction, in [0, 1]. The grids must be strictly ascending,
/// the GVF grid inside [0, 1], and each table must hold
/// gvfGrid.size() * fnGrid.size() values, row-major over GVF then FN.
struct MultiphasePumpMap
{
    std::vector<double> gvfGrid; // suction gas volume fraction, ascending
    std::vector<double> fnGrid;  // shaft speed, ascending (rpm or 1/s --
                                 // only the grid ordering is used)
    std::vector<double> flow;    // m3/s at suction, row-major gvf x fn
    std::vector<double> dp;      // Pa, row-major gvf x fn
    std::vector<double> power;   // W shaft, row-major gvf x fn
    double operatingGvf = 0;     // suction GVF the duty is read at
    double operatingFn = 0;      // shaft speed the duty is read at
};

struct MultiphasePumpMapSolution
{
    double flow = 0;           // m3/s at suction
    double pressureRise = 0;   // Pa, 0 when gas-locked
    double shaftPower = 0;     // W
    double hydraulicPower = 0; // W: dp * q
    double efficiency = 0;     // hydraulic / shaft, 0 when locked
    bool gasLocked = false;    // the interpolated DP collapsed to zero
};

/// Bilinear read of the pump map at (operatingGvf, operatingFn), with the
/// gas-lock boundary applied.
MultiphasePumpMapSolution multiphasePumpMapSolve(const MultiphasePumpMap& m);

} // namespace cf
