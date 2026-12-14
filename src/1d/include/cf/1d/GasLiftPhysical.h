#pragma once

#include <string>
#include <vector>

#include "cf/1d/GasLiftValve.h"
#include "cf/1d/Nodal.h"
#include "cf/common/Dictionary.h"

namespace cf
{

/// 5.467 (GL): physics-based continuous gas-lift response and constrained
/// allocation.
///
/// The chain has no declared response curve anywhere: the per-well operating
/// point comes from the two-leg VLP split at the injection depth, the gas
/// that actually passes a valve comes from the 5.431 isentropic nozzle
/// (bellows force balance + choked flux), and the group allocation solves the
/// box-constrained Lagrangian on those physical curves. The three prior
/// layers this sits above are deliberately kept separate:
///   * 5.160 / P21 `gasLiftAllocation{}` folds the injected gas into the
///     producing GOR at bottom hole and samples the budget on an integer
///     grid with a multiple-choice knapsack DP; it has physical response but
///     no continuous optimality residual, no per-well box, no valve arm.
///   * 5.289 `gasLiftOpt{}` equalises marginal on a DECLARED exponential
///     `q(g) = base + gain(1 - exp(-g/knee))`; the curve is asserted, not
///     solved, so it is not physics-based.
///   * 5.431 / T33 `GasLiftValve` already prices the IPO bellows mechanics
///     and the isentropic nozzle flux; this module feeds that law the real
///     tubing pressure at the valve depth instead of a declared curve.
///
/// Per-well declaration reuses the nodal loader verbatim: each well carries
/// its own fluid{blackoil{}} / ipr{} / well{} / wellheadPressure / solve{}
/// sub-dictionary, exactly the grammar of `loadNodalCaseFromDict`.
///
/// Honest boundaries (see the README 5.467 entry): under a fixed wellhead
/// pressure boundary the physical q(g) is monotone non-decreasing and
/// saturates; the classic left branch where over-injection lowers the rate
/// needs a fixed-choke / liquid-column instability model this module does
/// not carry. Deepening the valve lifts the static-column limit; this module
/// does not price liquid loading, energy use or valve-spacing practice.

struct GasLiftPhysicalValve
{
    GasLiftValve valve;
    double injectionPressure = 0; // Pc, Pa absolute (annulus / injection head)
    bool present = false;
};

/// Compressor duty, closed-form isentropic. Every coefficient is an explicit
/// declared key with no built-in default: a missing key refuses rather than
/// substituting a remembered "typical" value.
struct GasLiftPhysicalCompressor
{
    double p1 = 0;             // suction pressure, Pa absolute
    double p2 = 0;             // discharge pressure, Pa absolute
    double temperature1 = 0;    // suction temperature, K
    double kappa = 0;           // cp/cv of the lift gas, k > 1
    double z = 0;              // suction deviation factor, Z
    double etaIsentropic = 0;  // isentropic efficiency, (0,1]
    bool present = false;
};

struct GasLiftPhysicalWell
{
    std::string name;
    NodalCase base;            // fluid / ipr / well / wellheadPressure / solve
    double liftDepth = 0;      // Lv, m measured depth from bottom hole along flow
    double liftElevation = 0;   // ev, m vertical above bottom hole
    bool depthDeclared = false;
    bool elevationDeclared = false;
    bool interpolatedElevation = false; // ev linearly interpolated from Lv
    double gasMin = 0;         // g_min, sm3/s stock-tank gas
    double gasMax = 0;         // g_max, sm3/s stock-tank gas
    GasLiftPhysicalValve valve;
};

struct GasLiftPhysicalWellResult
{
    std::string name;
    double gas = 0;            // sm3/s stock-tank injection gas actually routed
    double gasBase = 0;        // g at the zero-gas base point (0 by construction)
    double rate = 0;           // sm3/s stock-tank oil
    double bottomHolePressure = 0; // Pa
    double valvePressure = 0;   // Pa, tubing pressure at valve depth
    double gorEffective = 0;    // sm3/sm3, producing GOR on the upper leg
    double marginal = 0;       // dq/dg, central difference
    double guf = 0;            // g / (q - q0)
    double igor = 0;           // (q - q0) / g
    double valveDp = 0;        // Pc - pValve, Pa
    double valveRhoUp = 0;     // upstream lift-gas density at Pc, kg/m3
    bool choked = false;
    // 0 closed, 1 open, 2 runs-open (spread inverted: Pt >= Pd + St(1-R))
    int valveState = 0;
    double compressorPower = 0;   // W, shaft power on this well's injected gas
    double specificPowerGas = 0;  // J per sm3 of stock-tank gas
    double specificPowerOil = 0;  // W per sm3/s of stock-tank oil
    bool converged = false;
    bool boxBoundMin = false;
    bool boxBoundMax = false;
    // Precomputed response curve (g, q, bottom-hole pressure, valve pressure),
    // dumped for the independent checker re-solve.
    std::vector<double> curveG;
    std::vector<double> curveQ;
    std::vector<double> curveBh;
    std::vector<double> curveValve;
};

struct GasLiftPhysicalInput
{
    double budget = 0;
    std::vector<GasLiftPhysicalWell> wells;
    GasLiftPhysicalCompressor compressor;
    bool reportCurves = false;
};

struct GasLiftPhysicalReport
{
    std::vector<GasLiftPhysicalWellResult> wells;
    double budget = 0;
    double totalGas = 0;
    double totalOil = 0;
    double slack = 0;          // budget - sum g, sm3/s stock-tank gas
    double lambda = 0;         // gas shadow price, sm3 oil / sm3 gas
    double marginalScatter = 0; // max |m_i - lambda| over interior wells
    bool feasible = false;
};

/// Parse the `gasLiftPhysical{}` top-level block. Refuses unknown keys, an
/// empty wells{} set, a non-positive budget, an inverted per-well box and a
/// missing/unknown coefficient key.
GasLiftPhysicalInput loadGasLiftPhysical(const Dictionary& block);

/// The two-leg operating point of one well at a declared stock-tank injection
/// rate g (sm3/s). Upper leg: mixture GOR gorStd + g/q; lower leg: producing
/// GOR. g == 0 reproduces the shipped single-leg nodal point.
GasLiftPhysicalWellResult evaluateWellAtGas(const GasLiftPhysicalWell& well,
                                            double g);

/// Solve the group allocation: max sum q_i s.t. sum g_i <= budget,
/// g_i in [g_min_i, g_max_i]. Valve-arm wells are held at their Pc-derived
/// delivery (the Pc arm is a feasibility / capacity statement; see the
/// boundary note in the header comment).
GasLiftPhysicalReport solveGasLiftPhysical(const GasLiftPhysicalInput& in);

} // namespace cf
