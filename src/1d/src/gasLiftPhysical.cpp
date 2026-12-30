#include "cf/1d/GasLiftPhysical.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"

namespace cf
{

namespace
{

constexpr double kStdPressure = 101325.0;    // Pa absolute, standard conditions
constexpr double kStdTemperature = 288.15;   // K, standard conditions
constexpr double kUniversalGasR = 8.314462618; // J/(mol K)
constexpr double kMolarAir = 28.9647e-3;   // kg/mol, M_air = 28.9647 g/mol
constexpr double kRateFloor = 1e-12;       // sm3/s, q below which g/q diverges

void rejectUnknown(const Dictionary& d, const std::vector<std::string>& allowed,
                   const std::string& who)
{
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("gasLiftPhysical: " + who + " unknown key '" + k + "'");
}

// Stock-tank gas density (ideal gas at standard conditions): the lift gas is
// priced through the black-oil gas EOS at the annulus state, then converted
// back to a stock-tank volume with this density. The conversion is reported
// in the case report so the volume-to-mass bookkeeping is visible rather than
// implicit.
double gasStdDensity(const pvt::BlackOilFluid& f)
{
    const double molarMass = f.gasGravity * kMolarAir;
    return kStdPressure * molarMass / (kUniversalGasR * kStdTemperature);
}

// One two-leg fixed point. g is a stock-tank gas rate (sm3/s); g == 0 leaves
// the producing GOR untouched.
struct LegPoint
{
    double rate = 0;
    double bottomHolePressure = 0;
    double valvePressure = 0;
    double gorEffective = 0;
    bool converged = false;
};

LegPoint solveLegPoint(const GasLiftPhysicalWell& well, double g)
{
    const NodalCase& nc = well.base;
    const double pWH = nc.wellheadPressure;
    const double L = nc.well.length;
    const double Ev = well.liftElevation;
    LegPoint pt;
    g = std::max(0.0, g);

    // Two-leg pressures at a trial rate q. The upper leg carries the mixture
    // GOR gorStd + g/q; the lower leg carries the producing GOR. At q at or
    // below the declared floor the g/q term is clamped to the producing GOR
    // instead of dividing by zero (floor 1e-12 sm3/s; this clamp, not a
    // rejection, is the declared behaviour).
    auto pressures = [&](double q, double& gorEffOut)
    {
        gorEffOut = (g > 0.0 && q > kRateFloor)
                        ? nc.fluid.gorStd + g / q
                        : nc.fluid.gorStd;
        const double Lu = L - well.liftDepth;
        const double eu = nc.well.elevation - Ev;
        double pValve = pWH;
        if (Lu > 0.0)
        {
            pvt::BlackOilFluid mix = pvt::blackOilAtComposition(
                nc.fluid, gorEffOut, nc.fluid.waterCut);
            WellLift upper;
            upper.length = Lu;
            upper.diameter = nc.well.diameter;
            upper.roughness = nc.well.roughness;
            upper.elevation = eu;
            pValve = vlpBottomHolePressure(mix, upper, q, pWH);
        }
        const double Ll = well.liftDepth;
        double pBh = pValve;
        if (Ll > 0.0)
        {
            WellLift lower;
            lower.length = Ll;
            lower.diameter = nc.well.diameter;
            lower.roughness = nc.well.roughness;
            lower.elevation = Ev;
            pBh = vlpBottomHolePressure(nc.fluid, lower, q, pValve);
        }
        return std::make_pair(pValve, pBh);
    };

    // f(q) = p_bh_VLP(q) - p_ipr(q), the same pressure residual the shipped
    // nodal solve brackets from the high-rate end downward (largest root),
    // then closes with an Illinois secant.
    auto f = [&](double q)
    {
        double gorEff = nc.fluid.gorStd;
        const auto pvpb = pressures(q, gorEff);
        return pvpb.second - nc.ipr.pWf(q);
    };

    const double qMax = nc.ipr.rateMax();
    double qHi = qMax;
    double fHi = f(qHi);
    double qLo = 0.0, fLo = 0.0;
    bool bracketed = false;
    double qProbe = qHi;
    for (int k = 0; k < 60 && !bracketed; ++k)
    {
        qProbe *= 0.5;
        const double fk = f(qProbe);
        if (fk <= 0.0)
        {
            qLo = qProbe;
            fLo = fk;
            bracketed = true;
        }
    }
    if (!bracketed && f(0.0) <= 0.0)
    {
        qLo = 0.0;
        fLo = f(0.0);
        bracketed = true;
    }
    if (!bracketed)
    {
        // The reservoir cannot lift the static column: the well is dead, q=0.
        pt.rate = 0.0;
        pt.converged = true;
        return pt;
    }

    const double pScale = std::max(nc.ipr.reservoirPressure, pWH);
    double q = qLo + (qHi - qLo) * fLo / (fLo - fHi);
    bool converged = false;
    for (int it = 0; it < nc.controls.maxIter; ++it)
    {
        const double fq = f(q);
        if (std::abs(fq) < 1e-7 * pScale)
        {
            converged = true;
            break;
        }
        if (fq > 0.0)
        {
            qHi = q;
            fHi = fq;
            fHi *= 0.5;
        }
        else
        {
            qLo = q;
            fLo = fq;
            fLo *= 0.5;
        }
        const double qNew = qLo + (qHi - qLo) * fLo / (fLo - fHi);
        q = (qNew > qLo && qNew < qHi) ? qNew : 0.5 * (qLo + qHi);
        if (std::abs(qHi - qLo) < nc.controls.tol * std::max(qHi, 1e-30))
        {
            converged = true;
            break;
        }
    }

    double gorEff = nc.fluid.gorStd;
    const auto pvpb = pressures(q, gorEff);
    pt.rate = q;
    pt.bottomHolePressure = pvpb.second;
    pt.valvePressure = pvpb.first;
    pt.gorEffective = gorEff;
    pt.converged = converged;
    return pt;
}

// Precomputed per-well response curve: q(g) solved once on a fixed grid, then
// the equal-marginal allocation scans/refines on this curve. Re-solving the
// whole two-leg VLP inside every lambda-bisection step was a VLP-call storm;
// the grid keeps the optimizer bounded while the curve itself is the physical
// two-leg chain, not a declared response.
struct Curve
{
    std::vector<double> g;
    std::vector<double> q;
    std::vector<double> pBh;
    std::vector<double> pValve;
    std::vector<double> gorEff;
};

Curve buildCurve(const GasLiftPhysicalWell& w, std::size_t n = 25)
{
    Curve c;
    c.g.reserve(n);
    c.q.reserve(n);
    c.pBh.reserve(n);
    c.pValve.reserve(n);
    c.gorEff.reserve(n);
    for (std::size_t k = 0; k < n; ++k)
    {
        const double g = w.gasMin + (w.gasMax - w.gasMin) * k / (n - 1);
        const LegPoint pt = solveLegPoint(w, g);
        c.g.push_back(g);
        c.q.push_back(pt.rate);
        c.pBh.push_back(pt.bottomHolePressure);
        c.pValve.push_back(pt.valvePressure);
        c.gorEff.push_back(pt.gorEffective);
    }
    return c;
}

double curveField(const Curve& c, const std::vector<double>& v, double g)
{
    if (c.g.size() == 1) return v.front();
    if (g <= c.g.front()) return v.front();
    if (g >= c.g.back()) return v.back();
    for (std::size_t i = 1; i < c.g.size(); ++i)
    {
        if (g <= c.g[i])
        {
            const double t = (g - c.g[i - 1]) / (c.g[i] - c.g[i - 1]);
            return v[i - 1] * (1.0 - t) + v[i] * t;
        }
    }
    return v.back();
}

// Maximiser of f(g) = q(g) - lambda.g on the precomputed curve. Grid scan for
// the basin, golden-section refinement on the bracketing interval. The physical
// q(g) is smooth, non-decreasing and saturating on the declared domain, so f
// is unimodal; golden section is kept instead of Brent's inverse-quadratic
// step because the VLP leg runs on an Illinois/secant solve whose small kinks
// do not reward parabolic interpolation.
double allocateForLambda(const Curve& c, double lambda)
{
    if (c.g.size() == 1) return c.g.front();
    std::size_t bi = 0;
    double bestF = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < c.g.size(); ++i)
    {
        const double f = c.q[i] - lambda * c.g[i];
        if (f > bestF) { bestF = f; bi = i; }
    }
    // bi is unsigned: when the maximiser picks the first grid point, bi - 1
    // would wrap to SIZE_MAX and std::max(0, SIZE_MAX) would keep it -- a
    // data()-8 heap read whose junk varies with the allocator layout (this
    // was the intermittent wrong-allocation ASan pinned to line 602). Guard
    // with a branch, not max().
    const double lo = c.g[bi > 0 ? bi - 1 : 0];
    const double hi = c.g[std::min(c.g.size() - 1, bi + 1)];
    const double phi = (std::sqrt(5.0) - 1.0) / 2.0;
    double a = lo, b = hi;
    double x = b - phi * (b - a);
    double y = a + phi * (b - a);
    double fx = curveField(c, c.q, x) - lambda * x;
    double fy = curveField(c, c.q, y) - lambda * y;
    for (int it = 0; it < 12; ++it)
    {
        if (fx > fy)
        {
            b = y; y = x; fy = fx;
            x = b - phi * (b - a);
            fx = curveField(c, c.q, x) - lambda * x;
        }
        else
        {
            a = x; x = y; fx = fy;
            y = a + phi * (b - a);
            fy = curveField(c, c.q, y) - lambda * y;
        }
    }
    return 0.5 * (a + b);
}

} // namespace

GasLiftPhysicalWellResult evaluateWellAtGas(const GasLiftPhysicalWell& well,
                                            double g)
{
    GasLiftPhysicalWellResult res;
    res.name = well.name;
    res.gas = g;

    // Zero-gas base point: the same two-leg chain at g = 0 must reproduce the
    // shipped single-leg nodal operating point (anchor A1).
    const LegPoint base = solveLegPoint(well, 0.0);
    res.gasBase = 0.0;
    res.bottomHolePressure = base.bottomHolePressure;
    res.valvePressure = base.valvePressure;

    const LegPoint pt = solveLegPoint(well, g);
    res.rate = pt.rate;
    res.bottomHolePressure = pt.bottomHolePressure;
    res.valvePressure = pt.valvePressure;
    res.gorEffective = pt.gorEffective;
    res.converged = pt.converged;

    const double lift = res.rate - base.rate;
    res.guf = g > 0.0 && lift > 0.0 ? g / lift : 0.0;
    res.igor = g > 0.0 && lift > 0.0 ? lift / g : 0.0;
    return res;
}

GasLiftPhysicalInput loadGasLiftPhysical(const Dictionary& block)
{
    GasLiftPhysicalInput in;
    rejectUnknown(block, {"budget", "wells", "compressor", "reportCurves"},
                  "gasLiftPhysical{}:");

    in.budget = block.getScalar("budget");
    if (!(in.budget > 0.0))
        cfFatal("gasLiftPhysical: budget must be a positive stock-tank gas "
                "rate (sm3/s)");

    if (!block.has("wells"))
        cfFatal("gasLiftPhysical: gasLiftPhysical{} has no wells{} block");
    const Dictionary& wd = block.getDict("wells");
    if (wd.keys().empty())
        cfFatal("gasLiftPhysical: wells{} declares no wells");

    for (const std::string& name : wd.keys())
    {
        const Dictionary& x = wd.getDict(name);
        rejectUnknown(x, {"fluid", "ipr", "well", "wellheadPressure", "solve",
                          "liftValveMeasuredDepth", "liftValveElevation",
                          "gasMin", "gasMax", "valve"},
                      "well '" + name + "' ");
        GasLiftPhysicalWell well;
        well.name = name;
        // Reuse the nodal loader verbatim: fluid/ipr/well/wellheadPressure/
        // solve{} are read from the same sub-dictionary grammar.
        well.base = loadNodalCaseFromDict(x);

        well.depthDeclared = x.has("liftValveMeasuredDepth");
        well.elevationDeclared = x.has("liftValveElevation");
        if (well.depthDeclared)
        {
            well.liftDepth = x.getScalar("liftValveMeasuredDepth");
            if (well.liftDepth < 0.0 || well.liftDepth > well.base.well.length)
                cfFatal("gasLiftPhysical: well '" + name
                        + "' liftValveMeasuredDepth must lie in [0, well "
                          "length]");
        }
        if (well.elevationDeclared)
        {
            well.liftElevation = x.getScalar("liftValveElevation");
            if (well.liftElevation < 0.0
                || well.liftElevation > well.base.well.elevation)
                cfFatal("gasLiftPhysical: well '" + name
                        + "' liftValveElevation must lie in [0, well "
                          "elevation]");
        }
        if (!well.depthDeclared && !well.elevationDeclared)
        {
            // No injection depth declared: degenerate to bottom-hole injection,
            // which is exactly the 5.160 GOR-folding law.
            well.liftDepth = well.base.well.length;
            well.liftElevation = well.base.well.elevation;
        }
        else if (well.depthDeclared && !well.elevationDeclared)
        {
            // Only the measured depth is given: interpolate the vertical
            // elevation linearly along the bore and say so on the report.
            well.liftElevation = well.base.well.elevation
                               * well.liftDepth / well.base.well.length;
            well.interpolatedElevation = true;
        }

        well.gasMin = x.getScalarOr("gasMin", 0.0);
        well.gasMax = x.getScalarOr("gasMax",
                                    std::numeric_limits<double>::infinity());
        if (well.gasMin < 0.0)
            cfFatal("gasLiftPhysical: well '" + name + "' gasMin must be "
                    "non-negative");
        if (well.gasMax < well.gasMin)
            cfFatal("gasLiftPhysical: well '" + name
                    + "' gasMin exceeds gasMax: the per-well injection box "
                      "is inverted");

        if (x.has("valve"))
        {
            const Dictionary& vd = x.getDict("valve");
            rejectUnknown(vd, {"domePressure", "areaRatio", "springPressure",
                               "portArea", "dischargeCoeff", "kappa",
                               "injectionPressure"},
                          "valve of well '" + name + "' ");
            GasLiftPhysicalValve v;
            v.present = true;
            v.valve.domePressure = vd.getScalar("domePressure");
            v.valve.areaRatio = vd.getScalar("areaRatio");
            v.valve.springPressure = vd.getScalarOr("springPressure", 0.0);
            v.valve.portArea = vd.getScalar("portArea");
            v.valve.dischargeCoeff = vd.getScalar("dischargeCoeff");
            v.valve.kappa = vd.getScalar("kappa");
            v.injectionPressure = vd.getScalar("injectionPressure");
            if (!(v.valve.domePressure > 0.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' domePressure (Pd) must be positive absolute");
            if (!(v.valve.areaRatio > 0.0) || !(v.valve.areaRatio < 1.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' area ratio R = Ap/Ab must lie in (0,1)");
            if (!(v.valve.portArea > 0.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' portArea must be positive");
            if (!(v.valve.dischargeCoeff > 0.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' discharge coefficient Cd must be positive");
            if (!(v.valve.kappa > 1.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' isentropic exponent k must exceed 1");
            if (!(v.injectionPressure > 0.0))
                cfFatal("gasLiftPhysical: valve of well '" + name
                        + "' injectionPressure Pc must be positive absolute");
            well.valve = v;
        }

        in.wells.push_back(std::move(well));
    }

    if (block.has("compressor"))
    {
        const Dictionary& cd = block.getDict("compressor");
        rejectUnknown(cd, {"p1", "p2", "temperature1", "kappa", "z",
                           "etaIsentropic"},
                      "compressor: ");
        GasLiftPhysicalCompressor c;
        c.present = true;
        c.p1 = cd.getScalar("p1");
        c.p2 = cd.getScalar("p2");
        c.temperature1 = cd.getScalar("temperature1");
        c.kappa = cd.getScalar("kappa");
        c.z = cd.getScalar("z");
        c.etaIsentropic = cd.getScalar("etaIsentropic");
        if (!(c.p1 > 0.0))
            cfFatal("gasLiftPhysical: compressor p1 (suction pressure) must "
                    "be positive absolute");
        if (!(c.p2 > c.p1))
            cfFatal("gasLiftPhysical: compressor p2 (discharge pressure) must "
                    "exceed p1");
        if (!(c.temperature1 > 0.0))
            cfFatal("gasLiftPhysical: compressor suction temperature1 must be "
                    "positive kelvin");
        if (!(c.kappa > 1.0))
            cfFatal("gasLiftPhysical: compressor isentropic exponent k must "
                    "exceed 1");
        if (!(c.z > 0.0))
            cfFatal("gasLiftPhysical: compressor deviation factor Z must be "
                    "positive");
        if (!(c.etaIsentropic > 0.0) || !(c.etaIsentropic <= 1.0))
            cfFatal("gasLiftPhysical: compressor isentropic efficiency must "
                    "lie in (0,1]");
        in.compressor = c;
    }

    if (block.has("reportCurves"))
    {
        const std::string w = block.getWord("reportCurves");
        if (w != "yes" && w != "no")
            cfFatal("gasLiftPhysical: reportCurves must be yes or no");
        in.reportCurves = (w == "yes");
    }

    double sumMin = 0.0;
    for (const auto& w : in.wells) sumMin += w.gasMin;
    if (sumMin > in.budget)
        cfFatal("gasLiftPhysical: the sum of per-well minimum gas rates "
                "exceeds the budget: the declared box is infeasible");

    return in;
}

namespace
{

double marginalOnCurve(const Curve& c, double g)
{
    if (c.g.size() < 2) return 0.0;
    if (c.g.size() == 2)
        return (c.q[1] - c.q[0]) / (c.g[1] - c.g[0]);
    if (g <= c.g.front())
        return (c.q[1] - c.q[0]) / (c.g[1] - c.g[0]);
    if (g >= c.g.back())
    {
        const std::size_t m = c.g.size() - 1;
        return (c.q[m] - c.q[m - 1]) / (c.g[m] - c.g[m - 1]);
    }
    // bracketing interval [i-1, i] with i <= size-2 always: the loop steps
    // while i+1 <= size-2, so even when g sits in the last grid interval the
    // central difference clamps to [size-3, size-1] instead of reading
    // q[size] off the end (the previous form could exit with i == size-1)
    std::size_t i = 1;
    for (; i + 1 < c.g.size() - 1; ++i)
        if (g <= c.g[i]) break;
    return (c.q[i + 1] - c.q[i - 1]) / (c.g[i + 1] - c.g[i - 1]);
}

} // namespace

GasLiftPhysicalReport solveGasLiftPhysical(const GasLiftPhysicalInput& in)
{
    GasLiftPhysicalReport rep;
    rep.budget = in.budget;

    const std::size_t n = in.wells.size();
    rep.wells.reserve(n);

    // Per-well response curves (non-valve wells) plus the monotonicity
    // pre-check. The continuous equal-marginal solve assumes q(g) is
    // non-decreasing on the declared box; a falling branch is the classic
    // over-injection leg this model cannot price under a fixed wellhead
    // boundary, so it is refused loudly instead of being handed to the
    // bisection.
    std::vector<Curve> curves(n);
    std::vector<bool> isValve(n, false);
    std::vector<LegPoint> base(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        const GasLiftPhysicalWell& w = in.wells[i];
        base[i] = solveLegPoint(w, 0.0);
        if (w.valve.present)
        {
            isValve[i] = true;
            continue;
        }
        curves[i] = buildCurve(w, 25);
        for (std::size_t k = 1; k < curves[i].q.size(); ++k)
        {
            if (curves[i].q[k] < curves[i].q[k - 1]
                    - 1e-9 * std::max(1.0, curves[i].q[k - 1]))
                cfFatal("gasLiftPhysical: well '" + w.name
                        + "' q(g) falls on the declared gas box: the curve "
                          "is not unimodal, and the continuous equal-marginal "
                          "allocation needs a non-decreasing response");
        }
    }

    // P1 arm: Pc prices the gas that actually passes the valve. Outer fixed
    // point between the upper-leg VLP (which gives the tubing pressure at
    // valve depth) and the valve delivery law. This arm is reported as a
    // feasibility / capacity statement: the optimizer still allocates on the
    // declared-gas box, and a valve-arm well is held at its Pc-derived
    // delivery rather than re-solved on Pc.
    auto deliverValve = [&](const GasLiftPhysicalWell& w,
                            GasLiftPhysicalWellResult& res)
    {
        double g = 0.0;
        for (int outer = 0; outer < 15; ++outer)
        {
            LegPoint pt = solveLegPoint(w, g);
            res.valvePressure = pt.valvePressure;
            res.rate = pt.rate;
            res.bottomHolePressure = pt.bottomHolePressure;
            res.gorEffective = pt.gorEffective;
            res.converged = pt.converged;

            const pvt::BlackOilState st =
                pvt::evaluateBlackOil(w.base.fluid, w.valve.injectionPressure);
            const double rhoUp = st.rhoGas;
            res.valveRhoUp = rhoUp;
            const GasLiftValveThresholds th =
                gasLiftValveThresholds(w.valve.valve, res.valvePressure);
            const double runsOpenLimit =
                w.valve.valve.domePressure
                + w.valve.valve.springPressure
                      * (1.0 - w.valve.valve.areaRatio);
            const bool runsOpen = res.valvePressure >= runsOpenLimit;
            const bool open = w.valve.injectionPressure >= th.openingPressure;
            double gNew = 0.0;
            res.valveDp = w.valve.injectionPressure - res.valvePressure;
            if (!open)
            {
                res.valveState = 0;
                res.choked = false;
            }
            else
            {
                const GasLiftValveFlow fl = gasLiftValveFlow(
                    w.valve.valve, w.valve.injectionPressure, rhoUp,
                    res.valvePressure);
                gNew = fl.massRate / gasStdDensity(w.base.fluid);
                res.choked = fl.choked;
                res.valveState = runsOpen ? 2 : 1;
            }
            if (std::abs(gNew - g) <= 1e-10 * std::max(1.0, gNew))
            {
                g = gNew;
                break;
            }
            g = gNew;
        }
        res.gas = g;
    };

    // Lambda bisection: at lambda = 0 every non-valve well sits at g_max; as
    // lambda grows each well backs toward g_min. G(lambda) = sum g_i(lambda)
    // is non-increasing in lambda.
    std::vector<double> gAlloc(n, 0.0);
    double lambda = 0.0;
    double totalG = 0.0;
    auto evaluateAtLambda = [&](double lam)
    {
        totalG = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (isValve[i]) continue;
            gAlloc[i] = allocateForLambda(curves[i], lam);
            totalG += gAlloc[i];
        }
    };

    evaluateAtLambda(0.0);
    if (totalG <= in.budget)
    {
        // Budget exceeds the sum of the individual maxima: every well sits
        // at its own gas ceiling, slack is the unused headroom.
        lambda = 0.0;
    }
    else
    {
        double lo = 0.0, hi = 1.0;
        evaluateAtLambda(hi);
        while (totalG > in.budget && hi < 1e12)
        {
            hi *= 2.0;
            evaluateAtLambda(hi);
        }
        for (int it = 0; it < 60; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            evaluateAtLambda(mid);
            if (totalG > in.budget) lo = mid; else hi = mid;
            if (hi - lo <= 1e-12 * std::max(1.0, hi)) break;
        }
        lambda = 0.5 * (lo + hi);
        evaluateAtLambda(lambda);
    }

    // Assemble results.
    for (std::size_t i = 0; i < n; ++i)
    {
        const GasLiftPhysicalWell& w = in.wells[i];
        GasLiftPhysicalWellResult res;
        res.name = w.name;
        if (isValve[i])
        {
            deliverValve(w, res);
            res.marginal = marginalOnCurve(curves[i], res.gas);
        }
        else
        {
            const Curve& c = curves[i];
            res.gas = gAlloc[i];
            res.rate = curveField(c, c.q, res.gas);
            res.bottomHolePressure = curveField(c, c.pBh, res.gas);
            res.valvePressure = curveField(c, c.pValve, res.gas);
            res.gorEffective = curveField(c, c.gorEff, res.gas);
            res.converged = true;
            res.marginal = marginalOnCurve(c, res.gas);
            res.curveG = c.g;
            res.curveQ = c.q;
            res.curveBh = c.pBh;
            res.curveValve = c.pValve;

            res.boxBoundMin = res.gas <= w.gasMin
                + 1e-12 * std::max(1.0, w.gasMin);
            res.boxBoundMax = !res.boxBoundMin
                && res.gas >= w.gasMax - 1e-12 * std::max(1.0, w.gasMax);
        }

        const double lift = res.rate - base[i].rate;
        res.guf = res.gas > 0.0 && lift > 0.0 ? res.gas / lift : 0.0;
        res.igor = res.gas > 0.0 && lift > 0.0 ? lift / res.gas : 0.0;

        // Compressor duty on this well's routed gas.
        if (in.compressor.present && res.gas > 0.0)
        {
            const GasLiftPhysicalCompressor& c = in.compressor;
            const double molarMass = w.base.fluid.gasGravity * kMolarAir;
            const double rSpec = kUniversalGasR / molarMass;
            const double ratio = c.p2 / c.p1;
            const double ws = c.kappa / (c.kappa - 1.0) * c.z * rSpec
                              * c.temperature1
                              * (std::pow(ratio, (c.kappa - 1.0) / c.kappa) - 1.0);
            const double wAct = ws / c.etaIsentropic;
            const double rhoStd = gasStdDensity(w.base.fluid);
            res.compressorPower = res.gas * rhoStd * wAct;
            res.specificPowerGas = wAct * rhoStd;
            res.specificPowerOil = res.rate > kRateFloor
                ? res.compressorPower / res.rate : 0.0;
        }

        rep.wells.push_back(std::move(res));
    }

    rep.totalGas = 0.0;
    rep.totalOil = 0.0;
    for (const auto& r : rep.wells)
    {
        rep.totalGas += r.gas;
        rep.totalOil += r.rate;
    }
    rep.slack = in.budget - rep.totalGas;
    rep.feasible = true;

    double scatter = 0.0;
    for (const auto& r : rep.wells)
    {
        if (!r.boxBoundMin && !r.boxBoundMax)
            scatter = std::max(scatter, std::fabs(r.marginal - lambda));
    }
    rep.marginalScatter = scatter;
    rep.lambda = lambda;
    return rep;
}

} // namespace cf
