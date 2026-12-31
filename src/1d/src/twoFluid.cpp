#include "cf/1d/TwoFluid.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

#include "cf/common/Error.h"

#include "cf/1d/Network.h" // churchillFriction
#include "cf/1d/BeggsBrill.h" // 5.567 HTCREG: Mukherjee-Brill flow-pattern map
#include "cf/1d/GasLiftValve.h" // 5.527 GLTRANS: 5.89 valve bellows + nozzle
#include "cf/1d/ValveSchedule.h" // 5.736 TFVALVE: shared valveKAt/eventTableAt
#include "cf/pvt/WaxSolubility.h" // van't Hoff wax saturation (5.96)
#include "cf/pvt/WaxCoutinho.h"   // Coutinho activity wax saturation
#include "cf/pvt/Components.h" // G1: named components for the feed (5.143)
#include "cf/pvt/PengRobinson.h" // 5.566 TSATEOS: PR pure-component saturation
#include "cf/pvt/Flash.h"      // G1: per-cell tpFlash diagnostics (5.143)
#include "cf/pvt/HydrateEquilibrium.h" // 5.186: the declared CC hydrate line
#include "DenseSolve.h"

namespace cf
{
namespace
{

constexpr double kGravity = 9.80665;

// 5.552 (ZONEPVT): piecewise-linear lookup on a strictly ascending pressure
// grid, clamped at both ends (the steady PvtFluid table convention).
double twoFluidZoneTableValue(const std::vector<double>& grid,
                              const std::vector<double>& value, double x)
{
    const std::size_t n = grid.size();
    if (n < 2 || value.size() != n) return 0.0;
    if (x <= grid[0]) return value[0];
    if (x >= grid[n - 1]) return value[n - 1];
    std::size_t lo = 0, hi = n - 1;
    while (hi - lo > 1)
    {
        const std::size_t mid = (lo + hi) / 2;
        if (grid[mid] <= x) lo = mid;
        else hi = mid;
    }
    const double s = (value[lo + 1] - value[lo]) / (grid[lo + 1] - grid[lo]);
    return value[lo] + s * (x - grid[lo]);
}

// 5.552 (ZONEPVT): invert the strictly ascending rhoG(p) table for p(rho),
// clamped at both ends; dpdrho carries 1 / (d rhoG/dp) of the segment holding
// the query (the end segment's slope inside the clamps, so the acoustic
// compliance stays finite and positive outside the table as well).
double twoFluidZoneTableInvert(const std::vector<double>& grid,
                               const std::vector<double>& rho,
                               double rhoQ, double* dpdrho)
{
    const std::size_t n = grid.size();
    if (n < 2 || rho.size() != n) return 0.0;
    std::size_t lo = 0;
    if (rhoQ >= rho[n - 1]) lo = n - 2;
    else if (rhoQ > rho[0])
    {
        std::size_t hi = n - 1;
        while (hi - lo > 1)
        {
            const std::size_t mid = (lo + hi) / 2;
            if (rho[mid] <= rhoQ) lo = mid;
            else hi = mid;
        }
    }
    const double slope = (rho[lo + 1] - rho[lo]) / (grid[lo + 1] - grid[lo]);
    if (dpdrho) *dpdrho = slope > 0.0 ? 1.0 / slope : 0.0;
    if (rhoQ <= rho[0]) return grid[0];
    if (rhoQ >= rho[n - 1]) return grid[n - 1];
    return grid[lo] + (rhoQ - rho[lo]) / slope;
}

double mixtureMu(const TwoFluidFluid& f, double a)
{
    return a * f.muL + (1.0 - a) * f.muG;
}

/// Theis well function E1(x) = int_x^inf exp(-u)/u du. Two independent
/// branches: the convergent series for x < 1 (Euler's gamma + logarithm),
/// and the Legendre continued fraction for x >= 1. x -> inf is the s -> 0
/// limit of the line-source kernel and is exactly zero: that is what makes
/// the Duhamel superposition explicit in the flux history.
double expIntegralE1(double x)
{
    if (!(x > 0.0) || !std::isfinite(x)) return 0.0;
    if (x < 1.0)
    {
        constexpr double gamma = 0.577215664901532860606512090082402431;
        double sum = -gamma - std::log(x);
        double term = 1.0;
        for (int n = 1; n <= 80; ++n)
        {
            term *= -x / double(n);          // (-x)^n / n!
            const double add = -term / double(n);
            sum += add;
            if (std::abs(add) < 1e-18 * std::abs(sum)) break;
        }
        return sum;
    }
    // NR expint(n=1,x): b = x + 1; h = 1/b; a_i = -i^2; b_i = x + 2i + 1
    constexpr double tiny = 1e-300;
    constexpr double eps = 1e-16;
    double b = x + 1.0;
    double c = 1.0 / tiny;
    double d = 1.0 / b;
    double h = d;
    for (int i = 1; i <= 300; ++i)
    {
        const double a = -double(i) * double(i);
        b += 2.0;
        d = 1.0 / (a * d + b);
        if (std::abs(d) < tiny) d = tiny;
        c = b + a / c;
        if (std::abs(c) < tiny) c = tiny;
        const double del = d * c;
        h *= del;
        if (std::abs(del - 1.0) < eps) break;
    }
    return std::exp(-x) * h;
}

/// Duhamel superposition of a piecewise-constant far-field flux history.
/// q'(t) = q'_m on (t_{m-1}, t_m]; the step response is
/// F(s) = E1(r_e^2/(4 alpha s))/(4 pi k), F(0) = 0, so
///   dT(t_n) = sum_m (q'_m - q'_{m-1}) F(t_n - t_m),  q'_0 = 0.
double lineSourceRise(double tNow, const std::vector<double>& qHist,
                      const std::vector<double>& tHist, double rOuter,
                      double alpha, double k)
{
    double rise = 0.0;
    double qPrev = 0.0;
    for (std::size_t m = 0; m < qHist.size(); ++m)
    {
        const double s = tNow - tHist[m];
        // s == 0 is the current step: F(0) = 0, so its own flux cannot feed
        // back into its own boundary. No implicit loop is needed.
        const double F = (s > 0.0)
            ? expIntegralE1(rOuter * rOuter / (4.0 * alpha * s))
              / (4.0 * M_PI * k)
            : 0.0;
        rise += (qHist[m] - qPrev) * F;
        qPrev = qHist[m];
    }
    return rise;
}

/// Godunov flux of the quadratic F(a) = qa a^2 + qb a + qc between the left
/// and right states. Convex F (qa > 0) shocks on a falling jump and
/// rarefies on a rising one, concave F mirrors both, and the linear case
/// (qa = 0) is plain upwind on the constant slope. The rarefaction branch
/// evaluates F at the sonic state -qb/(2 qa) clamped into the jump.
double godunovQuadratic(double qa, double qb, double qc, double aL, double aR)
{
    const double fL = qc + aL * (qb + qa * aL);
    if (aL == aR) return fL;
    const double fR = qc + aR * (qb + qa * aR);
    const bool shock = qa > 0 ? aL > aR : aL < aR;
    if (shock)
    {
        const double s = (fL - fR) / (aL - aR);
        return s >= 0 ? fL : fR;
    }
    if (qa == 0) return qb >= 0 ? fL : fR;
    const double sonic = -qb / (2.0 * qa);
    const double lo = std::min(aL, aR), hi = std::max(aL, aR);
    const double a = std::min(std::max(sonic, lo), hi);
    return qc + a * (qb + qa * a);
}

/// 5.543 (P0-1): TVD limiter function phi(r) in the downstream/upstream slope
/// ratio form used by the 3D reconstruction (src/3d/src/discrete/
/// reconstruction.cpp): minmod = min(r,1), vanLeer = 2r/(1+r),
/// MC = min(2r, (1+r)/2, 2), superbee = max(min(2r,1), min(r,2)); opposite
/// signed gradients (r <= 0) get zero slope. limiter == 0 is unavailable here:
/// the caller only invokes this on the opt-in limiter path.
double tvdLimiterPhi(int limiter, double r)
{
    if (r <= 0.0) return 0.0;
    switch (limiter)
    {
        case 1: return std::min(r, 1.0);
        case 2: return 2.0 * r / (1.0 + r);
        case 3: return std::min(std::min(2.0 * r, 0.5 * (1.0 + r)), 2.0);
        case 4: return std::max(std::min(2.0 * r, 1.0), std::min(r, 2.0));
        default: return 0.0;
    }
}

/// Limited cell slope (dimensionless slope * dx) from the cell and its two
/// neighbours; 0 where the gradient reverses sign. 5.547 callers pass the
/// linear-extrapolation ghost (2 q_0 - q_1 / 2 q_{n-1} - q_{n-2}) at the
/// boundary cells, which makes s1 == s2 (r == 1, phi == 1) there, i.e. the
/// one-sided cell difference; the pre-5.547 mirror ghost (q_L = q_0) gave a
/// zero boundary slope and is no longer used on the limiter path.
double tvdLimitedSlope(int limiter, double aL, double aC, double aR)
{
    const double s1 = aC - aL;
    if (s1 == 0.0) return 0.0;
    const double s2 = aR - aC;
    return tvdLimiterPhi(limiter, s2 / s1) * s1;
}

/// 5.515 (CALCITEKIN): Plummer-Wigley-Parkhurst (1978) calcite surface rate
/// with the Plummer & Busenberg (1982) Ksp(T). Returns the net surface flux
/// in mmol cm^-2 s^-1 (positive = dissolution, negative = precipitation) and
/// writes SI = log10(IAP / Ksp(T)) through `si`. The caller owns the declared
/// brine and the temperature-range check (PWP measured 5-60 C).
double calcitePwpNetRate(const TwoFluidScale& sc, double T, double& si)
{
    const double log10Ksp = -171.9065 - 0.077993 * T
                          + 2839.319 / T + 71.595 * std::log10(T);
    const double ksp = std::pow(10.0, log10Ksp);
    const double iap = sc.calciumActivity * sc.carbonateActivity;
    si = std::log10(iap / ksp);
    const double k1 = std::pow(10.0, 0.198 - 444.0 / T);
    const double k2 = std::pow(10.0, 2.84 - 2177.0 / T);
    const double k3 = T <= 298.15 ? std::pow(10.0, -5.86 - 317.0 / T)
                                  : std::pow(10.0, -1.1 - 1737.0 / T);
    const double aH = std::pow(10.0, -sc.pH);
    const double rf = k1 * aH + k2 * sc.co2Activity
                    + k3 * sc.waterActivity;
    return rf * (1.0 - std::pow(10.0, (2.0 / 3.0) * si));
}

} // namespace

// 5.734 (PTCPL): forward declaration - defined below, next to the
// phaseThermal saturation helpers.
double prSaturationTemperature(double p, double Tc, double Pc, double omega,
                               int cell);

double exponentialIntegralE1(double x)
{
    return expIntegralE1(x);
}

// 5.550 (GASCOMP): component molar masses in the declared order and the
// exact mole <-> mass fraction conversions for the gas-phase tracer. Both
// conversions normalise their input first and preserve the component order.
static std::vector<double> twoFluidComponentMolarMasses(
    const std::vector<std::string>& names)
{
    std::vector<double> M(names.size(), 0.0);
    for (std::size_t k = 0; k < names.size(); ++k)
        M[k] = pvt::requireComponent(names[k]).molarMass;
    return M;
}

static void twoFluidMoleToMass(const std::vector<double>& y,
                               const std::vector<double>& M,
                               std::vector<double>& Y)
{
    const std::size_t nc = M.size();
    Y.assign(nc, 0.0);
    double sy = 0.0;
    for (std::size_t k = 0; k < nc; ++k) sy += y[k];
    if (!(sy > 0.0)) return;
    double mbar = 0.0;
    for (std::size_t k = 0; k < nc; ++k)
        mbar += (y[k] / sy) * M[k];
    if (!(mbar > 0.0)) return;
    for (std::size_t k = 0; k < nc; ++k)
        Y[k] = (y[k] / sy) * M[k] / mbar;
}

static void twoFluidMassToMole(const std::vector<double>& Y,
                               const std::vector<double>& M,
                               std::vector<double>& y)
{
    const std::size_t nc = M.size();
    y.assign(nc, 0.0);
    double sy = 0.0;
    for (std::size_t k = 0; k < nc; ++k) sy += Y[k];
    if (!(sy > 0.0)) return;
    double invM = 0.0;
    for (std::size_t k = 0; k < nc; ++k) invM += (Y[k] / sy) / M[k];
    if (!(invM > 0.0)) return;
    for (std::size_t k = 0; k < nc; ++k)
        y[k] = (Y[k] / sy) / M[k] / invM;
}

TwoFluidPipe::TwoFluidPipe(const TwoFluidCase& c)
    : cfg_(c)
{
    const TwoFluidFluid& f = cfg_.fluid;
    if (!(f.rhoL > 0) || !(f.rhoG > 0) || !(f.muL > 0) || !(f.muG > 0))
        cfFatal("twoFluid: fluid needs positive densities and viscosities");
    if (f.gasR < 0)
        cfFatal("twoFluid: negative gasR");
    if (cfg_.pipes.empty())
        cfFatal("twoFluid: case has no pipe segment");
    diameter_ = cfg_.pipes.front().diameter;
    length_ = 0;
    for (const TwoFluidGeo& g : cfg_.pipes)
    {
        if (!(g.length > 0) || !(g.diameter > 0) || g.sections < 1)
            cfFatal("twoFluid: pipe needs positive length/diameter and >= 1"
                    " sections");
        if (g.roughness < 0)
            cfFatal("twoFluid: negative roughness");
        // the mixture momentum is lumped on one velocity, which needs a
        // constant bore along the chain
        if (g.diameter != diameter_)
            cfFatal("twoFluid: a serial chain needs a uniform diameter"
                    " (the lumped mixture momentum carries one velocity)");
        length_ += g.length;
    }

    const TwoFluidBoundary& in = cfg_.inlet;
    const TwoFluidBoundary& out = cfg_.outlet;
    if (!cfg_.networkMode)
    {
        // serial-case boundary combinations; network members are checked
        // by the network loader instead (the junction end boundary is
        // owned by the TwoFluidNetwork and rewritten every step)
        const bool inSealed = in.type == TwoFluidBoundary::Type::sealed;
        const bool outSealed = out.type == TwoFluidBoundary::Type::sealed;
        if (inSealed && !outSealed)
            cfFatal("twoFluid: a sealed inlet needs a sealed outlet"
                    " (incompressible phases cannot draw through-flow)");
        if (outSealed && in.type == TwoFluidBoundary::Type::fixedPressure)
            cfFatal("twoFluid: fixed-pressure inlet into a sealed pipe has no"
                    " steady state with incompressible phases");
        if (in.type == TwoFluidBoundary::Type::phaseRates
            && in.vsl + in.vsg < 0)
            cfFatal("twoFluid: phaseRates injection with negative total rate"
                    " is not supported");
    }
    if (slipClosure() && !(cfg_.closure.interfacialDrag > 0))
        cfFatal("twoFluid: the dynamic/full closures need a positive"
                " interfacialDrag");

    n_ = 0;
    for (const TwoFluidGeo& g : cfg_.pipes) n_ += g.sections;
    dxs_.reserve(n_);
    sinT_.reserve(n_);
    relrough_.reserve(n_);
    for (const TwoFluidGeo& g : cfg_.pipes)
    {
        const double dx = g.length / g.sections;
        const double st = std::sin(g.angleDeg * M_PI / 180.0);
        for (int k = 0; k < g.sections; ++k)
        {
            dxs_.push_back(dx);
            sinT_.push_back(st);
            relrough_.push_back(g.roughness / g.diameter);
        }
    }
    alpha_.assign(n_, cfg_.alpha0);
    water_.assign(n_, cfg_.water0);
    waterSlip_.assign(n_, 0.0); // 5.402: the split starts undeveloped
    slip_.assign(n_, 0.0);
    sDotOld_.assign(n_, 0.0);
    std::vector<double> centers(n_);
    double arc = 0;
    for (int i = 0; i < n_; ++i)
    {
        centers[i] = arc + 0.5 * dxs_[i];
        arc += dxs_[i];
    }
    // J2 (5.450): per-block initial gas density; 0 keeps the fluid rhoG so
    // an undeclared fill leaves the inventory exactly as shipped
    std::vector<double> gas0(n_, cfg_.fluid.rhoG);
    for (const TwoFluidFill& fill : cfg_.fills)
    {
        if (fill.from > fill.to || fill.alpha < 0 || fill.alpha > 1
            || (fill.gas != 0 && !(fill.gas > 0)))
            cfFatal("twoFluid: fill block needs from <= to, alpha in"
                    " [0,1] and a positive gas when declared");
        for (int i = 0; i < n_; ++i)
        {
            if (centers[i] >= fill.from && centers[i] <= fill.to)
            {
                alpha_[i] = fill.alpha;
                if (fill.gas > 0) gas0[i] = fill.gas;
            }
        }
    }
    // incompressible phases: an imposed rate is felt along the whole pipe
    // from t = 0; pressure-driven and sealed pipes start from rest unless
    // 5.77 gave the case an explicit initial velocity (network members own
    // their velocity through the junction Newton, so vm0 is serial-only)
    if (cfg_.inlet.type == TwoFluidBoundary::Type::phaseRates)
        vM_ = vMOld_ = cfg_.inlet.vsl + cfg_.inlet.vsg;
    else if (!cfg_.networkMode && cfg_.vm0 != 0.0)
        vM_ = vMOld_ = cfg_.vm0;

    // vertical drop of each cell centre from the chain inlet (geothermal
    // depth), accumulated along the per-segment slopes
    centerDrop_.assign(n_, 0.0);
    double drop = 0;
    for (int i = 0; i < n_; ++i)
    {
        drop += 0.5 * dxs_[i] * sinT_[i];
        centerDrop_[i] = drop;
        drop += 0.5 * dxs_[i] * sinT_[i];
    }

    // gas inventory per unit area: rhoG (1 - alpha) dx; with the EOS on it
    // is the transported state, otherwise it stays at its initial value
    // and every density lookup falls back to the constant fluid rhoG
    gasMass_.resize(n_);
    for (int i = 0; i < n_; ++i)
        gasMass_[i] = gas0[i] * (1.0 - alpha_[i]) * dxs_[i];

    // 5.520 (BLACKVISC): allocate the lazily refreshed black-oil viscosity
    // cache only on the declared feedback path, so undeclared pipes keep the
    // old footprint and every closure fallback is a plain declared-fluid read.
    if (cfg_.blackOilOn && cfg_.blackOilViscosityFeedback)
    {
        boMuL_.assign(n_, 0.0);
        boMuGas_.assign(n_, 0.0);
        boCacheAlpha_.assign(n_, std::numeric_limits<double>::quiet_NaN());
        boCacheMass_.assign(n_, std::numeric_limits<double>::quiet_NaN());
        boCacheValid_.assign(n_, 0);
    }

    // 5.519 (DISTFEED): map the distributed feed windows onto the cell layout.
    // Each source spreads its total rates uniformly per metre over the sections
    // whose centres lie in [from, to]: the per-cell source strength is the
    // total rate divided by the nominal bore area and the covered length, so
    // the injected volume/mass of a cell is proportional to its dx and the sum
    // over the window recovers the declared total. Claimed exactly once, every
    // source covers at least one section.
    if (cfg_.distFeedOn)
    {
        const double area = 0.25 * M_PI * diameter_ * diameter_;
        feedLiquid_.assign(n_, 0.0);
        feedGas_.assign(n_, 0.0);
        feedWater_.assign(n_, 0.0);
        feedHeatK_.assign(n_, 0.0);
        feedHeatW_.assign(n_, 0.0);
        feedMomentumSource_ = 0.0;
        if (cfg_.compositionOn)
            feedZ_.assign(cfg_.compositionNames.size() - 1,
                          std::vector<double>(n_, 0.0));
        std::vector<int> claim(n_, -1);
        for (std::size_t fi = 0; fi < cfg_.distFeeds.size(); ++fi)
        {
            const TwoFluidDistFeed& fd = cfg_.distFeeds[fi];
            double len = 0.0;
            for (int i = 0; i < n_; ++i)
                if (centers[i] >= fd.from && centers[i] <= fd.to)
                    len += dxs_[i];
            if (!(len > 0.0))
                cfFatal("twoFluid: feed source '" + fd.name
                        + "' covers no section");
            const double sL = fd.liquidRate / (area * len);
            for (int i = 0; i < n_; ++i)
            {
                if (centers[i] < fd.from || centers[i] > fd.to) continue;
                if (claim[i] >= 0)
                    cfFatal("twoFluid: feed sources '"
                            + cfg_.distFeeds[claim[i]].name + "' and '"
                            + fd.name + "' both cover section "
                            + std::to_string(i));
                claim[i] = static_cast<int>(fi);
                feedLiquid_[i] = sL;
                // gasMass_ is the inventory kg/m2 = rhoG ag dx of the cell, so
                // the cell's share is proportional to its dx
                feedGas_[i] = fd.gasRate * dxs_[i] / (area * len);
                feedWater_[i] = fd.waterFraction;
                if (cfg_.compositionOn)
                    for (std::size_t k = 0; k + 1 < fd.z.size(); ++k)
                        feedZ_[k][i] = fd.z[k];
                // 5.551 (FEEDSRC): axial momentum per unit area carried by the
                // injected liquid and gas masses (Pa, same sign convention as
                // the boundary pressure drive) and the energy-source weights
                // (W/K) of the injected mass at the declared temperature.
                if (fd.liquidVelocityDeclared || fd.gasVelocityDeclared)
                    feedMomentumSource_ += cfg_.fluid.rhoL * sL * dxs_[i]
                                              * fd.liquidVelocity
                                         + feedGas_[i] * fd.gasVelocity;
                if (fd.temperatureDeclared)
                {
                    const double k = area
                        * (cfg_.fluid.cL * cfg_.fluid.rhoL * dxs_[i] * sL
                           + cfg_.fluid.cG * feedGas_[i]);
                    feedHeatK_[i] += k;
                    feedHeatW_[i] += k * fd.temperature;
                }
            }
        }
    }

    // 5.527 (GLTRANS): map the declared gas-lift injection point to its cell
    // and initialise the lumped casing state (closed valve, zero flow).
    if (cfg_.gasLiftOn)
    {
        const TwoFluidGasLift& gl = cfg_.gasLift;
        if (!(cfg_.fluid.gasR > 0))
            cfFatal("twoFluid: gasLift needs the gas EOS (fluid gasR > 0)");
        if (!(gl.at >= 0.0 && gl.at <= length_))
            cfFatal("twoFluid: gasLift at must lie in [0, pipe length]");
        double arc0 = 0.0;
        gasLiftCell_ = n_ - 1;
        for (int i = 0; i < n_; ++i)
        {
            const double arc1 = arc0 + dxs_[i];
            if (gl.at >= arc0 && (gl.at < arc1 || i == n_ - 1))
            {
                gasLiftCell_ = i;
                break;
            }
            arc0 = arc1;
        }
        gasLiftPc_ = gl.casingPressure;
        gasLiftRate_ = 0.0;
        gasLiftCum_ = 0.0;
        gasLiftOpen_ = false;
        gasLiftChoked_ = false;
    }

    // O3 (5.162): the purge wave window must be a real window on this
    // chain's cell layout (the loader checked the values, only the arc
    // geometry is known here)
    if (cfg_.purgeWaveOn)
    {
        const TwoFluidPurgeWave& pw = cfg_.purgeWave;
        const double end = pw.riserEnd > 0 ? pw.riserEnd : length_;
        if (pw.riserStart >= end || end > length_ + 1e-9)
            cfFatal("twoFluid: purgeWave riser window outside the chain");
        bool any = false;
        double acc = 0;
        for (int i = 0; i < n_; ++i)
        {
            const double centre = acc + 0.5 * dxs_[i];
            if (centre >= pw.riserStart && centre <= end)
            { any = true; break; }
            acc += dxs_[i];
        }
        if (!any)
            cfFatal("twoFluid: purgeWave riser window holds no cell centre");
    }

    // E6 (5.176): the pig's launch/arrival arcs must sit on this chain. The
    // loader checked their signs and ordering; only the arc geometry is
    // known here. Launch the pig at construction so the t = 0 report already
    // shows it RUN at startX with a zero pile.
    if (cfg_.piggingOn)
    {
        const TwoFluidPigging& pg = cfg_.pigging;
        const double end = pg.endX > 0 ? pg.endX : length_;
        if (pg.startX < 0 || pg.startX > length_ + 1e-9 || end > length_ + 1e-9
            || pg.startX >= end)
            cfFatal("twoFluid: pigging launch/arrival arc outside the chain");
        pigState_.launched = true;
        pigState_.x = pg.startX;
        pigState_.v = pg.pigVelocity;
    }

    // E7c (5.183): the acoustic field starts at the uniform declared
    // overpressure with the line at rest (u' = 0 on every face); the vent
    // opens at t = 0. The state is allocated only on the declared path, so
    // the undeclared constructor keeps the old footprint verbatim.
    if (cfg_.acousticsOn)
    {
        pA_.assign(n_, cfg_.acoustics.initialGauge);
        uA_.assign(n_ + 1, 0.0);
        // 5.454 (J6): the finite-amplitude arm carries a DENSITY state, and the
        // starting profile (pulseWidth) plus the simple-wave velocity seed live
        // there. Seeded after the initial conditions (alpha_, gasMass_) so the
        // t = 0 frame already reports pT / rhoA / aA.
        if (cfg_.acoustics.nonlinear) seedAcousticBaro();
    }

    // 5.229 (H1b): the six-equation phase velocities start from the declared
    // uG0/uL0, or from the initial mixture velocity when undeclared (the
    // line starts at rest with no slip). The slip state rides the phase
    // difference from the first frame. Allocated only on the declared path,
    // so the undeclared constructor keeps the old footprint verbatim.
    if (cfg_.sixEquationOn)
    {
        const TwoFluidSixEquation& se = cfg_.sixEquation;
        uG_.assign(n_, se.hasU0 ? se.uG0 : vM_);
        uL_.assign(n_, se.hasU0 ? se.uL0 : vM_);
        for (int i = 0; i < n_; ++i) slip_[i] = uG_[i] - uL_[i];
        vM_ = vMOld_ = mixtureVelocityFromPhases();
    }

    if (cfg_.thermalOn)
    {
        const TwoFluidThermal& th = cfg_.thermal;
        if (!(f.cL > 0) || !(f.cG > 0))
            cfFatal("twoFluid: thermal on needs positive fluid cL/cG");
        // 5.521 (HTC): the flow-regime film needs both phase conductivities
        if (th.htcOn)
        {
            if (!(th.liquidConductivity > 0)
                || !(th.gasConductivity > 0))
                cfFatal("twoFluid: thermal htc needs positive"
                        " liquidConductivity and gasConductivity");
            if (!std::isfinite(th.liquidConductivity)
                || !std::isfinite(th.gasConductivity))
                cfFatal("twoFluid: thermal htc conductivities must be finite");
            htc_.assign(n_, 0.0);
            htcMapRegime_.assign(n_, 0);
            htcMapPattern_.assign(n_, 0);
        }
        if (th.wallModel != 0 && th.wallModel != 1)
            cfFatal("twoFluid: thermal wallModel is constant or geothermal");
        if (th.wallModel == 1)
        {
            if (!(th.geothermalGradient > 0))
                cfFatal("twoFluid: geothermal wall needs a positive gradient");
            double dropTotal = 0;
            for (int i = 0; i < n_; ++i) dropTotal += dxs_[i] * sinT_[i];
            const double dExit = th.inletDepth - dropTotal;
            if (dExit < 0)
                cfFatal("twoFluid: geothermal pipe leaves the ground "
                        "(depth at the outlet is " + std::to_string(dExit)
                        + " m)");
        }
        // both ghost temperatures are required: the outlet one only feeds
        // backflow, but backflow is a normal fixed-pressure outcome
        if (cfg_.inlet.type != TwoFluidBoundary::Type::sealed
            && !(cfg_.inlet.temperature > 0))
            cfFatal("twoFluid: thermal on needs an inlet boundary temperature");
        if (cfg_.outlet.type != TwoFluidBoundary::Type::sealed
            && !(cfg_.outlet.temperature > 0))
            cfFatal("twoFluid: thermal on needs an outlet boundary temperature");
        T_.assign(n_, cfg_.temperature0);
        // 5.534 (THPHASE): separate phase temperatures start from the
        // declared phase initial values; the stored mixture temperature is
        // their capacity-weighted mean so every existing reader stays
        // consistent from t = 0.
        if (th.phaseThermalOn)
        {
            // 5.734 (PTCPL): the fully-coupled six-row block owns
            // phaseThermal when sixEquation{implicitPV; fullyCoupled;} is
            // declared - Tl/Tg join X as the 5th/6th unknowns and the split
            // thermalStep is skipped. The block momentum rows price the live
            // ideal-gas pressure, so the arm needs gasR > 0 and the plain
            // fluid closure; the reaction / momentum / acoustics opt-ins
            // stay on their own paths.
            const bool blockPhase = cfg_.sixEquationOn
                                    && cfg_.sixEquation.implicitPV
                                    && cfg_.sixEquation.fullyCoupled;
            if (blockPhase)
            {
                if (!(cfg_.fluid.gasR > 0))
                    cfFatal("twoFluid: thermal phaseThermal with sixEquation"
                            " fullyCoupled needs gasR > 0: the block"
                            " momentum rows price the live ideal-gas"
                            " pressure");
                if (cfg_.compositionOn || cfg_.blackOilOn
                    || cfg_.massTransferOn)
                    cfFatal("twoFluid: thermal phaseThermal with sixEquation"
                            " fullyCoupled needs the ideal-gas closure (no"
                            " composition, blackOil or massTransfer)");
                if (cfg_.hydrateOn || cfg_.waxOn || cfg_.freezeoutOn)
                    cfFatal("twoFluid: thermal phaseThermal with sixEquation"
                            " fullyCoupled does not support hydrate, wax or"
                            " freezeout reactions");
                if (th.phaseThermalMomentum || th.phaseThermalVolumeSource)
                    cfFatal("twoFluid: thermal phaseThermal with sixEquation"
                            " fullyCoupled does not support the phaseThermal"
                            " momentum/volumeSource opt-ins");
            }
            else
            {
                if (cfg_.sixEquationOn)
                    cfFatal("twoFluid: thermal phaseThermal requires"
                            " sixEquation implicitPV with fullyCoupled (the"
                            " four-row block has no phase-energy rows)");
                // 5.568 (PHASEFLASH): the composition flash saturation route
                // is the one opt-in exception to the incompressible-only
                // gate on the split path.
                const bool flashSat = th.phaseThermalSaturationFlash
                                      && cfg_.compositionOn;
                if ((cfg_.fluid.gasR > 0 && !flashSat)
                    || (cfg_.compositionOn
                        && !th.phaseThermalSaturationFlash)
                    || cfg_.blackOilOn || cfg_.massTransferOn)
                    cfFatal("twoFluid: thermal phaseThermal needs the"
                            " incompressible two-fluid closure (no EOS,"
                            " composition, blackOil or massTransfer)");
            }
            // 5.734: formation{} now combines with phaseThermal on both
            // paths - the rock march runs after the phase solve with the
            // holdup-weighted effective fluid temperature and the wall
            // phase change's latent flux (formationStep books both, so the
            // intake = storage + far + latent ledger closes).
            if (th.saturationCurveOn
                && cfg_.inlet.type != TwoFluidBoundary::Type::fixedPressure
                && cfg_.outlet.type != TwoFluidBoundary::Type::fixedPressure)
                cfFatal("twoFluid: phaseThermal saturationCurve reads the"
                        " cell pressure profile: declare a fixedPressure"
                        " inlet or outlet");
            if (th.saturationEosOn
                && cfg_.inlet.type != TwoFluidBoundary::Type::fixedPressure
                && cfg_.outlet.type != TwoFluidBoundary::Type::fixedPressure)
                cfFatal("twoFluid: phaseThermal saturationEos reads the"
                        " cell pressure profile: declare a fixedPressure"
                        " inlet or outlet");
            Tl_.assign(n_, th.initialLiquidTemperature);
            Tg_.assign(n_, th.initialGasTemperature);
            phaseGain_.assign(n_, 0.0);
            phaseHeat_.assign(n_, 0.0);
            phaseTsatB_.assign(n_, th.saturationTemperature);
            phaseTsatD_.assign(n_, th.saturationTemperature);
            for (int i = 0; i < n_; ++i)
            {
                const double cl = alpha_[i] * f.rhoL * f.cL;
                const double cg = (1.0 - alpha_[i]) * f.rhoG * f.cG;
                const double den = cl + cg;
                T_[i] = den > 0
                    ? (cl * Tl_[i] + cg * Tg_[i]) / den : 0.5 * (Tl_[i] + Tg_[i]);
            }
        }
    }

    if (cfg_.formationOn)
    {
        if (!cfg_.thermalOn)
            cfFatal("twoFluid: formation{} needs a thermal{} block");
        const TwoFluidFormation& fm = cfg_.formation;
        const double rw = 0.5 * diameter_;
        if (!(fm.conductivity > 0))
            cfFatal("twoFluid: formation needs a positive conductivity");
        if (!(fm.outerRadius > rw))
            cfFatal("twoFluid: formation outerRadius must exceed the bore"
                    " radius (diameter/2)");
        if (!(fm.rhoC > 0))
            cfFatal("twoFluid: formation needs a positive rhoC");
        if (fm.shells < 1)
            cfFatal("twoFluid: formation shells must be at least one");
        const int M = fm.shells;
        // geometric node radii from the bore wall out to the far field
        formR_.resize(M + 1);
        const double ratio = fm.outerRadius / rw;
        for (int j = 0; j <= M; ++j)
            formR_[j] = rw * std::pow(ratio, double(j) / M);
        formR_[0] = rw;
        formR_[M] = fm.outerRadius;
        formG_.assign(n_, std::vector<double>(M, 0.0));
        formC_.assign(n_, std::vector<double>(M, 0.0));
        formT_.assign(n_, std::vector<double>(M + 1, 0.0));
        const double twoPiK = 2.0 * M_PI * fm.conductivity;
        for (int i = 0; i < n_; ++i)
        {
            const double dx = dxs_[i];
            for (int j = 0; j < M; ++j)
            {
                // cylindrical Fourier conductance between adjacent nodes
                formG_[i][j] = twoPiK * dx
                             / std::log(formR_[j + 1] / formR_[j]);
                // node j owns the shell between geometric midpoints; the
                // last node extends out to the far-field radius r_e
                const double lo = (j == 0)
                    ? rw : std::sqrt(formR_[j - 1] * formR_[j]);
                const double hi = (j == M - 1)
                    ? fm.outerRadius : std::sqrt(formR_[j] * formR_[j + 1]);
                formC_[i][j] = fm.rhoC * dx * M_PI * (hi * hi - lo * lo);
            }
            // the rock starts at the far-field temperature
            const double te = wallTemperature(i);
            for (int j = 0; j <= M; ++j) formT_[i][j] = te;
        }
    }

    if (cfg_.hydrateOn)
    {
        if (!eosOn())
            cfFatal("twoFluid: hydrate kinetics needs the gas EOS"
                    " (fluid gasR > 0)");
        if (!cfg_.thermalOn)
            cfFatal("twoFluid: hydrate kinetics needs a thermal{} block");
        const TwoFluidHydrate& hy = cfg_.hydrate;
        if (!(hy.growthRate >= 0) || !(hy.dissociationRate >= 0))
            cfFatal("twoFluid: negative hydrate rate");
        if (!(hy.gasContent > 0))
            cfFatal("twoFluid: hydrate needs a positive gasContent");
        if (!(hy.latentHeat > 0))
            cfFatal("twoFluid: hydrate needs a positive latentHeat");
        if (hy.initial < 0 || hy.initial > 1)
            cfFatal("twoFluid: initial hydrate fraction outside [0,1]");
        if (cfg_.water0 + hy.initial > 1.0)
            cfFatal("twoFluid: water cut plus initial hydrate fraction"
                    " exceeds 1");
        hydrate_.assign(n_, hy.initial);
        hydrateDelta_.assign(n_, 0.0);
    }

    if (cfg_.waxOn)
    {
        if (!(cfg_.thermalOn))
            cfFatal("twoFluid: wax precipitation needs a thermal{} block");
        const TwoFluidWax& wx = cfg_.wax;
        if (!(wx.meltingTemperature > 0) || !(wx.fusionEnthalpy > 0))
            cfFatal("twoFluid: wax needs positive meltingTemperature and"
                    " fusionEnthalpy");
        if (!(wx.waxFraction >= 0) || wx.waxFraction > 1)
            cfFatal("twoFluid: waxFraction outside [0,1]");
        if (!(wx.growthRate >= 0) || !(wx.dissolutionRate >= 0))
            cfFatal("twoFluid: negative wax rate");
        if (wx.initial < 0 || wx.initial > 1)
            cfFatal("twoFluid: initial wax fraction outside [0,1]");
        if (wx.latentHeat < 0)
            cfFatal("twoFluid: negative wax latentHeat");
        if (wx.depositRoughness < 0)
            cfFatal("twoFluid: negative wax depositRoughness");
        if (wx.activity
            && (!(wx.deltaWax > 0) || !(wx.deltaOil > 0) || !(wx.vWax > 0)))
            cfFatal("twoFluid: wax activity needs positive"
                    " waxSolubilityParameter, oilSolubilityParameter and"
                    " waxMolarVolume");
        wax_.assign(n_, wx.initial);
        waxDelta_.assign(n_, 0.0);
        waxSat_.assign(n_, 0.0);
    }

    if (cfg_.freezeoutOn)
    {
        // 5.474 (F3): the generic freezeout primitive. Same requirements as
        // the wax predecessor (a thermal{} block owns the temperature the
        // solubility is priced at and receives the latent heat).
        if (!(cfg_.thermalOn))
            cfFatal("twoFluid: freezeout precipitation needs a thermal{}"
                    " block");
        const TwoFluidFreezeout& fr = cfg_.freezeout;
        if (!(fr.meltingTemperature > 0) || !(fr.fusionEnthalpy > 0))
            cfFatal("twoFluid: freezeout needs positive meltingTemperature"
                    " and fusionEnthalpy");
        if (!(fr.dissolvedFraction >= 0) || fr.dissolvedFraction > 1)
            cfFatal("twoFluid: freezeout dissolvedFraction outside [0,1]");
        if (!(fr.growthRate >= 0) || !(fr.dissolutionRate >= 0))
            cfFatal("twoFluid: negative freezeout rate");
        if (fr.initial < 0 || fr.initial > fr.dissolvedFraction)
            cfFatal("twoFluid: initial freezeout fraction outside [0,"
                    " dissolvedFraction]");
        if (fr.latentHeat < 0)
            cfFatal("twoFluid: negative freezeout latentHeat");
        if (fr.depositRoughness < 0)
            cfFatal("twoFluid: negative freezeout depositRoughness");
        freeze_.assign(n_, fr.initial);
        freezeDelta_.assign(n_, 0.0);
        freezeSat_.assign(n_, 0.0);
        freezeSup_.assign(n_, 0.0);
    }

    if (cfg_.asphalteneOn)
    {
        // 5.99: the AOP and its ramp are declared experimental/model inputs;
        // the kernel only implements the onset equilibrium and the kinetics.
        const TwoFluidAsphaltene& az = cfg_.asphaltene;
        if (!(az.onsetPressure > 0))
            cfFatal("twoFluid: asphaltene needs a positive onsetPressure");
        if (az.onsetWidth < 0)
            cfFatal("twoFluid: negative asphaltene onsetWidth");
        if (!(az.asphalteneFraction >= 0) || az.asphalteneFraction > 1)
            cfFatal("twoFluid: asphalteneFraction outside [0,1]");
        if (!(az.growthRate >= 0) || !(az.dissolutionRate >= 0))
            cfFatal("twoFluid: negative asphaltene rate");
        if (az.initial < 0 || az.initial > 1)
            cfFatal("twoFluid: initial asphaltene fraction outside [0,1]");
        asph_.assign(n_, az.initial);
    }

    if (cfg_.scaleOn)
    {
        // 5.99: activities and Ksp are declared; the default Ksp cites
        // calcite at 25 C. Only the drive Omega = IAP/Ksp vs 1 is physics.
        const TwoFluidScale& sc = cfg_.scale;
        if (sc.calciumActivity < 0 || sc.carbonateActivity < 0)
            cfFatal("twoFluid: negative scale ion activity");
        if (!(sc.solubilityProduct > 0))
            cfFatal("twoFluid: scale needs a positive solubilityProduct");
        if (!(sc.scaleFraction >= 0) || sc.scaleFraction > 1)
            cfFatal("twoFluid: scaleFraction outside [0,1]");
        if (!(sc.growthRate >= 0) || !(sc.dissolutionRate >= 0))
            cfFatal("twoFluid: negative scale rate");
        if (sc.initial < 0 || sc.initial > 1)
            cfFatal("twoFluid: initial scale fraction outside [0,1]");
        scale_.assign(n_, sc.initial);
        // 5.515: the kinetic model's gated report columns start at the
        // declared initial state (t = 0 readout), the 5.275 seed idiom.
        scaleSI_.assign(n_, 0.0);
        scaleRate_.assign(n_, 0.0);
        if (sc.model == 1)
        {
            if (!(sc.pH >= 0.0 && sc.pH <= 14.0))
                cfFatal("twoFluid: scale pwp pH must lie in [0, 14]");
            if (!(sc.co2Activity >= 0.0))
                cfFatal("twoFluid: negative scale pwp co2Activity");
            if (!(sc.waterActivity >= 0.0))
                cfFatal("twoFluid: negative scale pwp waterActivity");
            if (!(sc.areaFactor > 0.0))
                cfFatal("twoFluid: scale model pwp needs a positive"
                        " areaFactor");
            if (!(sc.molarVolume > 0.0))
                cfFatal("twoFluid: scale model pwp needs a positive"
                        " molarVolume");
            if (!(sc.calciumActivity > 0.0)
                || !(sc.carbonateActivity > 0.0))
                cfFatal("twoFluid: scale model pwp needs positive"
                        " calciumActivity and carbonateActivity (they define"
                        " SI)");
            if (!(sc.scaleFraction > 0.0))
                cfFatal("twoFluid: scale model pwp needs a positive"
                        " scaleFraction");
            for (int i = 0; i < n_; ++i)
            {
                const double T = sectionTemperature(i);
                if (!(T >= 278.15 && T <= 333.15))
                    cfFatal("twoFluid: scale model pwp temperature is outside"
                            " the Plummer-Wigley-Parkhurst (1978) range"
                            " [278.15, 333.15] K (5-60 C)");
                double si = 0.0;
                scaleRate_[i] = calcitePwpNetRate(sc, T, si);
                scaleSI_[i] = si;
            }
        }
    }

    if (cfg_.sandOn)
    {
        if (!(cfg_.sand.terminalVelocity > 0))
            cfFatal("twoFluid: sand needs a positive terminalVelocity");
        if (!(cfg_.sand.criticalVelocity > 0))
            cfFatal("twoFluid: sand needs a positive criticalVelocity");
        if (cfg_.sand.erodeRate < 0)
            cfFatal("twoFluid: negative sand erodeRate");
        if (cfg_.sand.initial < 0 || cfg_.sand.initial > 1)
            cfFatal("twoFluid: initial suspended sand fraction outside [0,1]");
        if (cfg_.sand.bedInitial < 0 || cfg_.sand.bedInitial >= 1)
            cfFatal("twoFluid: initial sand bed fraction outside [0,1)");
        sandFrac_.assign(n_, cfg_.sand.initial);
        bed_.assign(n_, cfg_.sand.bedInitial);
    }

    if (cfg_.compositionOn)
    {
        // G1: the loader validated the feed (names known, 2..8 components,
        // z >= 0, sum within 1e-8 of 1, auto-normalised). The boundary
        // inflow composition defaults to the declared feed; a declared
        // zInlet is checked against the same rules.
        const int nc = static_cast<int>(cfg_.compositionZ0.size());
        if (nc < 2 || nc > 8)
            cfFatal("twoFluid: composition needs 2..8 components");
        for (const std::string& name : cfg_.compositionNames)
            pvt::requireComponent(name); // unknown names are loud
        auto prepare = [this, nc](TwoFluidBoundary& b, const char* who) {
            if (b.zInlet.empty())
            {
                b.zInlet = cfg_.compositionZ0;
                return;
            }
            if (static_cast<int>(b.zInlet.size()) != nc)
                cfFatal(std::string("twoFluid: ") + who + " zInlet needs "
                        + std::to_string(nc) + " fractions");
            double sum = 0;
            for (double z : b.zInlet)
            {
                if (!(z >= 0))
                    cfFatal(std::string("twoFluid: ") + who
                            + " zInlet has a negative fraction");
                sum += z;
            }
            if (std::fabs(sum - 1.0) > 1e-8)
                cfFatal(std::string("twoFluid: ") + who + " zInlet fractions"
                        " must sum to 1 within 1e-8");
            for (double& z : b.zInlet) z /= sum;
        };
        prepare(cfg_.inlet, "inlet");
        prepare(cfg_.outlet, "outlet");
        // flash pressure reference where the cell EOS pressure is not
        // available (gasR off, or a liquid-full cell): outlet first (the
        // gauge convention's base), then inlet
        flashPRef_ = 0.0;
        if (cfg_.outlet.type == TwoFluidBoundary::Type::fixedPressure
            && cfg_.outlet.pressure > 0)
            flashPRef_ = cfg_.outlet.pressure;
        else if (cfg_.inlet.type == TwoFluidBoundary::Type::fixedPressure
                 && cfg_.inlet.pressure > 0)
            flashPRef_ = cfg_.inlet.pressure;
        if (!eosOn() && flashPRef_ <= 0)
            cfFatal("twoFluid: composition flash needs a pressure: enable"
                    " the gas EOS (gasR) or declare a fixedPressure"
                    " boundary");
        compZ_.assign(nc - 1, std::vector<double>(n_, 0.0));
        for (int k = 0; k < nc - 1; ++k)
            std::fill(compZ_[k].begin(), compZ_[k].end(),
                      cfg_.compositionZ0[k]);
        // 5.516 (FLUIDZONE): per-zone initial liquid composition. Every
        // section whose centre lies in a zone's [from, to] starts at that
        // zone's mole fractions; sections no zone covers keep the declared
        // feed compositionZ0. Claimed exactly once, every declared zone must
        // claim at least one section: both are checked here, where the cell
        // centres are known.
        if (!cfg_.compositionZones.empty())
        {
            std::vector<int> claim(n_, -1);
            for (std::size_t zi = 0; zi < cfg_.compositionZones.size(); ++zi)
            {
                const TwoFluidZone& zn = cfg_.compositionZones[zi];
                if (static_cast<int>(zn.z.size()) != nc)
                    cfFatal("twoFluid: composition zone '" + zn.name
                            + "' needs " + std::to_string(nc) + " fractions");
                int hit = 0;
                for (int i = 0; i < n_; ++i)
                {
                    if (centers[i] < zn.from || centers[i] > zn.to) continue;
                    if (claim[i] >= 0)
                        cfFatal("twoFluid: composition zones '"
                                + cfg_.compositionZones[claim[i]].name
                                + "' and '" + zn.name
                                + "' both cover section " + std::to_string(i));
                    claim[i] = static_cast<int>(zi);
                    for (int k = 0; k < nc - 1; ++k) compZ_[k][i] = zn.z[k];
                    ++hit;
                }
                if (hit == 0)
                    cfFatal("twoFluid: composition zone '" + zn.name
                            + "' covers no section");
            }
        }
        // 5.549 (TFLZONE): per-section initial composition from the PVT-file
        // fluidZones{} mapping. Same cell-centre convention and loud
        // coverage/double-claim rules as composition.zones (mutually
        // exclusive with it at load); the zone's coupled/lagged route is
        // resolved per cell by coupledFlashAtCell().
        if (!cfg_.fluidZones.empty())
        {
            fluidZoneOf_.assign(n_, -1);
            for (std::size_t zi = 0; zi < cfg_.fluidZones.size(); ++zi)
            {
                const TwoFluidFluidZone& zn = cfg_.fluidZones[zi];
                if (static_cast<int>(zn.z.size()) != nc)
                    cfFatal("twoFluid: fluidZones zone '" + zn.name
                            + "' needs " + std::to_string(nc) + " fractions");
                int hit = 0;
                for (int i = 0; i < n_; ++i)
                {
                    if (centers[i] < zn.from || centers[i] > zn.to) continue;
                    if (fluidZoneOf_[i] >= 0)
                        cfFatal("twoFluid: fluidZones zones '"
                                + cfg_.fluidZones[fluidZoneOf_[i]].name
                                + "' and '" + zn.name
                                + "' both cover section " + std::to_string(i));
                    fluidZoneOf_[i] = static_cast<int>(zi);
                    for (int k = 0; k < nc - 1; ++k) compZ_[k][i] = zn.z[k];
                    ++hit;
                }
                if (hit == 0)
                    cfFatal("twoFluid: fluidZones zone '" + zn.name
                            + "' covers no section");
            }
        }
        compZInitial_ = compZ_;
        trackZoneOf_.assign(n_, 0);
        if (!cfg_.fluidZones.empty())
        {
            trackZoneOf_ = fluidZoneOf_;
        }
        else if (!cfg_.compositionZones.empty())
        {
            for (int i = 0; i < n_; ++i)
            {
                for (std::size_t zi = 0; zi < cfg_.compositionZones.size(); ++zi)
                {
                    const TwoFluidZone& zn = cfg_.compositionZones[zi];
                    if (centers[i] >= zn.from && centers[i] <= zn.to)
                    { trackZoneOf_[i] = static_cast<int>(zi); break; }
                }
            }
        }
        compBeta_.assign(n_, 0.0);
        compRhoL_.assign(n_, 0.0);
        compRhoG_.assign(n_, 0.0);
        compRhoMix_.assign(n_, 0.0); // 5.431: 0 until a feedback flash sets it
        // 5.483 (REALEOS): the gas-phase mole fractions of the last flash,
        // seeded with the transported liquid composition (the declared feed
        // everywhere when no zones are declared, each zone's own feed inside
        // its range) so the t=0 pressure closure has a composition before
        // compositionStep(0.0) writes the first one
        if (cfg_.compositionRealGas)
            compY_ = compZ_;
        // 5.550 (GASCOMP): seed the independent gas-phase mass fractions from
        // the (zone-aware) initial overall composition; every later step
        // carries them with the gas mass flux instead of overwriting them with
        // the equilibrium flash.
        if (cfg_.compositionGasPhase)
        {
            const std::vector<double> M
                = twoFluidComponentMolarMasses(cfg_.compositionNames);
            gasY_.assign(nc - 1, std::vector<double>(n_, 0.0));
            std::vector<double> ym(nc, 0.0), Ym;
            for (int i = 0; i < n_; ++i)
            {
                double s = 0.0;
                for (int k = 0; k < nc - 1; ++k)
                {
                    ym[k] = compZ_[k][i];
                    s += ym[k];
                }
                ym[nc - 1] = std::max(0.0, 1.0 - s);
                twoFluidMoleToMass(ym, M, Ym);
                for (int k = 0; k < nc - 1; ++k) gasY_[k][i] = Ym[k];
            }
        }
        // J3 (5.451): the equilibrium vapour mass fraction rides every flash
        // the mass-transfer closure consumes
        if (cfg_.massTransferOn)
        {
            compWV_.assign(n_, 0.0);
            massTransferDelta_.assign(n_, 0.0); // 5.487
        }
        // 5.458 (C1): the three-phase partition, sized only when declared so an
        // undeclared case never pays for it and no existing column changes.
        if (cfg_.compositionThreePhase)
        {
            compBetaO_.assign(n_, 0.0);
            compBetaW_.assign(n_, 0.0);
            compWvap_.assign(n_, 0.0);
            compWoil_.assign(n_, 0.0);
            compWaqua_.assign(n_, 0.0);
            compBalance_.assign(n_, 0.0);
        }
        compositionStep(0.0); // the t=0 frame already reports the flash
    }

    // 5.98/5.99: start the effective diameter from the TOTAL declared
    // deposit. With feedback off dEff_ is never read by the wall law, so the
    // old expressions stay bit-for-bit; with feedback on the deposit steps
    // refresh it every step via refreshDepositDiameter(). The sand bed must
    // be sized BEFORE this call: a feedback bore starts from the initial
    // bed, not from the raw diameter.
    dEff_.assign(n_, diameter_);
    // 5.227/5.228: the blockage layer and the wear start at zero; the
    // deposit refresh below already composes them (both steps are inert
    // when the blocks are undeclared).
    blockage_.assign(n_, 0.0);
    plug_.assign(n_, 0.0);        // 5.411 (T4)
    plugShear_.assign(n_, 0.0);   // 5.411 (T4)
    plugFailing_.assign(n_, 0);   // 5.411 (T4)
    plugFailDepth_.assign(n_, 0.0);   // 5.411 (T4)
    wear_.assign(n_, 0.0);
    // 5.272/5.273/5.275: the three new deposition layers start at zero; the
    // deposit refresh composes them exactly as the 5.227 layer.
    hydDep_.assign(n_, 0.0);
    waxDep_.assign(n_, 0.0);
    waxDrv_.assign(n_, 0.0);
    waxT_.assign(n_, 0.0);
    scaleDep_.assign(n_, 0.0);
    scaleOm_.assign(n_, 0.0);
    scaleP_.assign(n_, 0.0);
    // 5.278: the production readout's section pressures start at zero; the
    // seed call below records the initial profile.
    spP_.assign(n_, 0.0);
    // 5.276: the criterion model's suspended/bed fractions ride the declared
    // initial; 5.277: the synthetic train's first arrival is the probe
    // crossing of the front born at t = 0.
    if (cfg_.sandTransportOn)
    {
        stSand_.assign(n_, cfg_.sandTransport.suspendedFraction);
        stBed_.assign(n_, 0.0);
    }
    if (cfg_.slugStatsOn)
    {
        if (!(cfg_.slugStats.probe <= length_))
            cfFatal("twoFluid: slugStats probe beyond the pipe length: the"
                    " synthetic train would never reach it");
        slugStatNext_ = cfg_.slugStats.probe / cfg_.slugStats.velocity;
    }
    refreshDepositDiameter(0.0);
    // 5.278: the first frame reports the production profile of the initial
    // pressure field (dt = 0 records the rate, it accumulates nothing).
    sandProductionStep(0.0);
    // 5.230: the first frame reports the schedule's wall temperature at
    // t = 0 (the expression is time-free when the schedule is undeclared).
    if (cfg_.ambientScheduleOn)
    {
        wallTUsed_.assign(n_, 0.0);
        for (int i = 0; i < n_; ++i) wallTUsed_[i] = wallTemperatureAt(i, 0.0);
    }

    if (cfg_.entrainmentOn)
    {
        if (!(cfg_.entrainment.vRef > 0))
            cfFatal("twoFluid: entrainment needs a positive vRef ramp"
                    " width");
        if (!(cfg_.entrainment.relaxTime >= 0))
            cfFatal("twoFluid: negative entrainment relaxTime");
        if (cfg_.entrainment.initial < 0 || cfg_.entrainment.initial > 1)
            cfFatal("twoFluid: initial entrained fraction outside [0,1]");
        entrained_.assign(n_, cfg_.entrainment.initial);
    }

    if (cfg_.emulsionOn)
    {
        // the law prices the Newtonian liquid share; a power-law liquid
        // carries its own wall law and the declaration would be ignored
        if (cfg_.fluid.flowIndex > 0)
            cfFatal("twoFluid: emulsion{} declares a mixing viscosity for"
                    " the Newtonian liquid share, but the fluid declares a"
                    " power-law flowIndex: the two laws would fight over"
                    " the same wall");
        if (!(cfg_.emulsion.muWater > 0))
            cfFatal("twoFluid: emulsion needs a positive muWater");
        if (cfg_.emulsion.inversion
            && !(cfg_.emulsion.inversionWaterCut > 0.0
                 && cfg_.emulsion.inversionWaterCut < 1.0))
            cfFatal("twoFluid: emulsion inversionWaterCut must lie in (0, 1)");
        if (cfg_.emulsion.model == 3
            && (!(cfg_.emulsion.packingLimit > 0.0
                  && cfg_.emulsion.packingLimit <= 1.0)
                || !(cfg_.emulsion.intrinsicViscosity > 0.0)))
            cfFatal("twoFluid: emulsion kriegerDougherty needs packingLimit in"
                    " (0, 1] and a positive intrinsicViscosity");
        // 5.531 (EMULRHEO): the opt-in constitutive closure. The loader
        // already validated the declaration; the constructor re-checks the
        // invariants that matter at run time and sizes the two states.
        const TwoFluidEmulsionRheology& er = cfg_.emulsion.rheology;
        if (er.on)
        {
            if (cfg_.emulsion.model != 3)
                cfFatal("twoFluid: emulsion rheology needs model"
                        " kriegerDougherty (packingLimit)");
            if (er.yieldStress > 0
                && (!(er.yieldThreshold >= 0.0
                      && er.yieldThreshold < cfg_.emulsion.packingLimit)
                    || !(er.yieldExponent > 0)))
                cfFatal("twoFluid: emulsion rheology yield needs a threshold"
                        " in [0, packingLimit) and a positive exponent");
            if (er.elasticOn
                && (!(er.elasticModulus > 0) || !(er.relaxationTime > 0)))
                cfFatal("twoFluid: emulsion rheology viscoelastic needs a"
                        " positive elasticModulus and relaxationTime");
            solid_.assign(n_, 0.0);
            elastic_.assign(n_, 0.0);
            if (er.solidsOn)
            {
                if (!cfg_.thermalOn)
                    cfFatal("twoFluid: emulsion rheology solids needs a"
                            " thermal{} block (it prices the section"
                            " temperature)");
                if (!(er.solidSlope > 0)
                    || !(er.solidCap > 0
                         && er.solidCap < cfg_.emulsion.packingLimit)
                    || !(er.solidRate > 0)
                    || !(er.solidInitial >= 0
                         && er.solidInitial <= er.solidCap))
                    cfFatal("twoFluid: emulsion rheology solids needs positive"
                            " slope/rate, cap in (0, packingLimit) and"
                            " initial in [0, cap]");
                solid_.assign(n_, er.solidInitial);
                for (int i = 0; i < n_; ++i)
                    if (!(emulsionDispersedFraction(i) + solid_[i]
                          < cfg_.emulsion.packingLimit))
                        cfFatal("twoFluid: emulsion rheology solids initial"
                                " puts the effective dispersed fraction at or"
                                " above packingLimit (section "
                                + std::to_string(i) + ")");
            }
        }
    }

    // 5.520 (BLACKVISC): the black-oil viscosity feedback prices the wall
    // friction and interfacial drag on the cell's black-oil muL/muG. It
    // shares the liquid viscosity slot with emulsion{} and needs a Newtonian
    // liquid wall law (the power-law branch never reads a liquid viscosity).
    if (cfg_.blackOilOn && cfg_.blackOilViscosityFeedback)
    {
        if (cfg_.fluid.flowIndex > 0)
            cfFatal("twoFluid: blackOil viscosityFeedback prices a Newtonian"
                    " liquid viscosity, but the fluid declares a power-law"
                    " flowIndex: the two laws would fight over the same wall");
        if (cfg_.emulsionOn)
            cfFatal("twoFluid: blackOil viscosityFeedback conflicts with"
                    " emulsion{}: one liquid mixing viscosity per deck");
    }

    if (cfg_.inhibitorOn)
    {
        if (!cfg_.hydrateOn)
            cfFatal("twoFluid: inhibitor{} depresses the hydrate"
                    " equilibrium line but no hydrate{} is declared: the"
                    " offset would act on nothing");
        if (!(cfg_.inhibitor.kDepression > 0))
            cfFatal("twoFluid: inhibitor needs a positive kDepression"
                    " (K per unit mass fraction)");
        if (cfg_.inhibitor.initial < 0 || cfg_.inhibitor.initial > 1)
            cfFatal("twoFluid: initial inhibitor fraction outside [0,1]");
        inhibitor_.assign(n_, cfg_.inhibitor.initial);
    }

    // O4 (5.163): the rigorous activity root rides the transported
    // inhibitor fraction, so both parent declarations must be present
    if (cfg_.inhibitorEquilibriumOn)
    {
        if (!cfg_.inhibitorOn)
            cfFatal("twoFluid: inhibitorEquilibrium{} roots the curve at"
                    " the transported inhibitor fraction but no inhibitor{}"
                    " is declared: the activity would act on nothing");
        if (!cfg_.hydrateOn)
            cfFatal("twoFluid: inhibitorEquilibrium{} shifts the hydrate"
                    " equilibrium curve but no hydrate{} is declared");
        if (!(cfg_.inhibitorEquilibrium.activityK > 0))
            cfFatal("twoFluid: inhibitorEquilibrium needs a positive"
                    " activityK (the activity constant in"
                    " aW = 1/(1 + activityK w))");
    }

    // 5.532 (WATMOMP): the water phase's own velocity state starts on the
    // closure's initial liquid velocity (zero slip), so the first momentum
    // step starts from the split the readout reports at t = 0. Allocated only
    // on the declared path: an undeclared pipe keeps the old footprint.
    if (cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum)
    {
        waterVel_.assign(n_, 0.0);
        waterMomP_.assign(n_, 0.0);
        waterMomF_.assign(n_, 0.0);
        waterMomL_.assign(n_, 0.0);
        for (int i = 0; i < n_; ++i)
        {
            const double a = alpha_[i];
            const double vL = a > 1e-12
                            ? liquidFlux(a, slipClosure() ? slip_[i] : 0.0, i)
                                  / a
                            : vM_;
            waterVel_[i] = vL;
            waterMomL_[i] = vL;
        }
        waterMomVmOld_ = vM_;
        waterMomVmNew_ = vM_;
    }
}

void TwoFluidPipe::fluxCoeffs(double& qa, double& qb, double& qc) const
{
    // F(a) = a_l * vL(a): liquid volume flux per unit area (algebraic
    // closures; the dynamic closure builds face-local coefficients from
    // the slip state)
    if (cfg_.closure.model == 0) // wallis: vG = vM + alpha*us
    {
        qa = cfg_.closure.slipVelocity;
        qb = vM_ - cfg_.closure.slipVelocity;
        qc = 0.0;
    }
    else // zuber: vG = C0 vM + vD
    {
        qa = 0.0;
        qb = cfg_.closure.c0 * vM_ + cfg_.closure.driftVelocity;
        qc = vM_ * (1.0 - cfg_.closure.c0) - cfg_.closure.driftVelocity;
    }
}

double TwoFluidPipe::liquidFlux(double alpha, double s, int cell) const
{
    if (slipClosure()) // dynamic/full: vL = vM - alpha_g s
        return s * alpha * alpha + (vM_ - s) * alpha;
    if (cell >= 0 && (cfg_.closure.gravitySlip || stratLiveAt(cell)))
    {
        // gravity-projected drift at the section (shut-in-safe variant)
        const double d = driftOf(cell);
        if (cfg_.closure.model == 0)
            return alpha * (d * alpha + vM_ - d);
        return alpha * (cfg_.closure.c0 * vM_ + d)
             + vM_ * (1.0 - cfg_.closure.c0) - d;
    }
    double qa, qb, qc;
    fluxCoeffs(qa, qb, qc);
    return qc + alpha * (qb + qa * alpha);
}

double TwoFluidPipe::gasVelocity(double alpha, double s, int cell) const
{
    if (cfg_.closure.model == 0)
    {
        if (cell >= 0 && (cfg_.closure.gravitySlip || stratLiveAt(cell)))
            return vM_ + alpha * driftOf(cell);
        return vM_ + alpha * cfg_.closure.slipVelocity;
    }
    if (slipClosure()) // dynamic/full: vG = vM + alpha s
        return vM_ + alpha * s;
    if (cell >= 0 && (cfg_.closure.gravitySlip || stratLiveAt(cell)))
        return cfg_.closure.c0 * vM_ + driftOf(cell);
    return cfg_.closure.c0 * vM_ + cfg_.closure.driftVelocity;
}

void TwoFluidPipe::gasFluxCoeffs(double& qa, double& qb, double& qc) const
{
    // G(a) = alpha_g * vG(a): gas volume flux per unit area (algebraic
    // closures; the dynamic closure builds face-local coefficients from
    // the slip state)
    if (cfg_.closure.model == 0) // wallis: vG = vM + alpha*us
    {
        qa = -cfg_.closure.slipVelocity;
        qb = cfg_.closure.slipVelocity - vM_;
        qc = vM_;
    }
    else // zuber: vG = C0 vM + vD (constant)
    {
        qa = 0.0;
        qb = -(cfg_.closure.c0 * vM_ + cfg_.closure.driftVelocity);
        qc = cfg_.closure.c0 * vM_ + cfg_.closure.driftVelocity;
    }
}

double TwoFluidPipe::gasVolumeFlux(double alpha, double s, int cell) const
{
    if (slipClosure()) // dynamic/full: G = (1 - alpha)(vM + alpha s)
        return vM_ + (s - vM_) * alpha - s * alpha * alpha;
    if (cell >= 0 && (cfg_.closure.gravitySlip || stratLiveAt(cell)))
    {
        // gravity-projected drift at the section (shut-in-safe variant)
        const double d = driftOf(cell);
        if (cfg_.closure.model == 0)
            return vM_ + (d - vM_) * alpha - d * alpha * alpha;
        const double vg = cfg_.closure.c0 * vM_ + d;
        return (1.0 - alpha) * vg;
    }
    double qa, qb, qc;
    gasFluxCoeffs(qa, qb, qc);
    return qc + alpha * (qb + qa * alpha);
}

// 5.402: the liquid the cell actually holds. Without waterPhase{} the liquid is
// one phase of the declared density and this returns it verbatim; with the
// declaration the cell's liquid is the transported cut of two liquids, so the
// inertia, the gravity head and the water column follow the separated profile.
double TwoFluidPipe::liquidRhoCell(int i) const
{
    // 5.483 (REALEOS): with composition{ eos pengRobinson; } the flash liquid
    // density (fallback: the declared fluid.rhoL where the flash found no
    // liquid) is the oil density; bit-identical to the declared value when the
    // real-gas closure is off.
    const double rhoOil = compositionLiquidDensity(i);
    if (!cfg_.waterPhaseOn) return rhoOil;
    const double fw = std::min(std::max(water_[i], 0.0), 1.0);
    return fw * cfg_.waterPhase.rhoWater + (1.0 - fw) * rhoOil;
}

// 5.483 (REALEOS): the oil density the holdup inertia and the interphase
// exchange read. The flash prices a liquid at the cell's own (T, p): where it
// found a liquid phase (beta < 1, including the single-phase liquid collapse
// beta == 0) its liquid density is the holdup density; a vapour-only flash
// (beta == 1) has no liquid root and leaves the declared fluid.rhoL pricing
// the holdup. Off (realGas off) every cell returns the declared density.
double TwoFluidPipe::compositionLiquidDensity(int i) const
{
    // 5.518 (BLACKOIL): the black-oil closure prices the liquid density with
    // the volume-weighted live-oil/water density (blackOilLiquid)
    if (cfg_.blackOilOn) return blackOilLiquidDensity(i);
    // 5.552 (ZONEPVT): a tabulated zone prices the liquid density as the
    // piecewise-linear table rhoL(p) at the cell's own inventory pressure
    if (tableZoneAtCell(i)) return zoneTableRhoLAt(i);
    if (!realGasOn()) return cfg_.fluid.rhoL;
    // before the composition block is sized (construction-order calls from the
    // initial momentum/slip seeds) the declared density is the only price
    if (static_cast<int>(compRhoL_.size()) != n_
        || static_cast<int>(compBeta_.size()) != n_)
        return cfg_.fluid.rhoL;
    if (i >= 0 && i < n_ && compRhoL_[i] > 0.0
        && compBeta_[i] < 1.0 - 1e-12)
        return compRhoL_[i];
    return cfg_.fluid.rhoL;
}

// 5.484 (REALAC): the gas compliance term of the linear acoustic layer. The
// ideal-gas path returns the declared gasR * T bit for bit (so every existing
// acoustic deck stays byte-identical). With composition eos pengRobinson the
// isothermal derivative dp/drho of the PR state at the cell's gas inventory
// density (gasMass/(ag dx)) and last-flash gas composition replaces gasR * T:
// the same derivative the pressure closure and the implicit saddle point use,
// so the acoustic layer waves at the same real-gas speed the mean state is
// priced at. A cell with no gas inventory (ag <= 1e-12) or a non-positive
// inventory density has no state to price and keeps the declared ideal limit
// (the dilute-gas branch of the closure).
double TwoFluidPipe::acousticGasSpeed2(int i) const
{
    const double T = sectionTemperature(i);
    if (cfg_.blackOilOn)
    {
        // 5.518 (BLACKOIL): the inverted black-oil gas EOS derivative
        const double ag = 1.0 - alpha_[i];
        if (!(ag > 1e-12)) return cfg_.fluid.gasR * T;
        double dpdm = 0.0, dpda = 0.0;
        blackOilPressureAg(i, gasMass_[i], ag, dpdm, dpda);
        const double dpdrho = dpdm * ag * dxs_[i];
        if (!(dpdrho > 0.0))
            cfFatal("twoFluid: blackOil: acoustic wave speed is not positive"
                    " in cell " + std::to_string(i));
        return dpdrho;
    }
    if (tableZoneAtCell(i))
    {
        // 5.552 (ZONEPVT): isothermal dp/drho of the zone table's rhoG(p) at
        // the cell inventory density (end-segment slope inside the clamps)
        const double ag = 1.0 - alpha_[i];
        if (!(ag > 1e-12)) return cfg_.fluid.gasR * T;
        const double dpdrho = zoneTableDpDrho(i);
        if (!(dpdrho > 0.0))
            cfFatal("twoFluid: tabulated zone PVT wave speed is not positive"
                    " in cell " + std::to_string(i));
        return dpdrho;
    }
    if (!realGasOn()) return cfg_.fluid.gasR * T;
    const double ag = 1.0 - alpha_[i];
    if (!(ag > 1e-12)) return cfg_.fluid.gasR * T;
    const double rhoG = cellGasDensity(i);
    if (!(rhoG > 0.0)) return cfg_.fluid.gasR * T;
    double p = 0.0, dpdrho = 0.0;
    if (coupledFlashAtCell(i))
    {
        // 5.517 (EOSCPL): the coupled map's total density derivative
        // (5.549: per-section route, zone override or case switch)
        double dpdm = 0.0, dpda = 0.0;
        coupledRealGasPressureAg(i, gasMass_[i], ag, dpdm, dpda);
        dpdrho = dpdm * ag * dxs_[i];
    }
    else
    {
        realGasState(realGasCellY(i), T, rhoG, p, dpdrho);
    }
    if (!(dpdrho > 0.0))
        cfFatal("twoFluid: acoustic real-gas wave speed is not positive in"
                " cell " + std::to_string(i) + " (dp/drho = "
                + std::to_string(dpdrho) + " Pa m3/kg)");
    return dpdrho;
}

double TwoFluidPipe::mixtureRhoCell(int i) const
{
    // 5.431 (T33): with composition flash feedback the flash's no-slip
    // homogeneous mixture density (liveFlash recipe) is the density that
    // enters the gravity, momentum and acoustic terms. Off by default, so
    // every existing case stays bit-identical.
    if (cfg_.compositionFlashFeedback && compRhoMix_[i] > 0.0)
        return compRhoMix_[i];
    double rhoG = cfg_.fluid.rhoG;
    if (eosOn())
    {
        const double ag = 1.0 - alpha_[i];
        rhoG = ag > 1e-12 ? gasMass_[i] / (ag * dxs_[i]) : cfg_.fluid.rhoG;
    }
    return alpha_[i] * liquidRhoCell(i) + (1.0 - alpha_[i]) * rhoG;
}

// 5.187 (F-class): the transient risk report, the transient P22 readout
// priced off this frame's own sections. PURE REPORT: nothing below writes any
// model field; every number is recomputed from the state the last step left.
TwoFluidRiskReadout TwoFluidPipe::riskReadout() const
{
    TwoFluidRiskReadout r;
    if (!cfg_.riskOn) return r;
    const TwoFluidRiskConfig& rk = cfg_.risk;
    r.declared = true;

    // ---- erosion: API RP 14E at the worst vm / Ve section ----------------
    // Ve = C / sqrt(rho_m) with C quoted in ft/s at lb/ft3; the SI density
    // converts with 1 lb/ft3 = 16.0184634 kg/m3 and the result with 0.3048,
    // the exact conversion 5.159 already uses on the steady march.
    double best = -1.0;
    int over = 0;
    for (int i = 0; i < n_; ++i)
    {
        const double rhoM = mixtureRhoCell(i);
        const double rhoLb = rhoM / 16.0184634;
        const double velim = rhoLb > 0.0
                                 ? 0.3048 * rk.erosionC / std::sqrt(rhoLb)
                                 : 0.0;
        const double ratio = velim > 0.0 ? std::fabs(vM_) / velim : 0.0;
        if (ratio > 1.0) ++over;
        if (ratio > best)
        {
            best = ratio;
            r.erosionSeg = i;
            r.erosionRhoM = rhoM;
            r.erosionVm = std::fabs(vM_);
            r.erosionVelim = velim;
            r.erosionRatio = ratio;
        }
    }
    r.erosionOverCount = over;

    // ---- hydrate: the NON-BLOCKING reading -------------------------------
    // The declared dissociation line priced at each section's own EOS
    // pressure and temperature; the worst is the LARGEST subcooling Teq - T
    // (formation needs the stream below Teq and the margin grows with it).
    // h itself never enters: the field is reported, not charged.
    if (rk.hydrateOn)
    {
        r.hydrateOn = true;
        const std::vector<double> p = cellPressure();
        double worst = 0.0;
        bool any = false;
        for (int i = 0; i < n_; ++i)
        {
            if (!(p[i] > 0.0)) continue; // sealed section: no pressure to price
            const double teq = pvt::hydrateEquilibriumTemperature(
                p[i], rk.hydrateTref, rk.hydratePRef, rk.hydrateDH);
            const double t = sectionTemperature(i);
            const double dts = teq - t;
            if (!any || dts > worst)
            {
                any = true;
                worst = dts;
                r.hydrateSeg = i;
                r.hydrateP = p[i];
                r.hydrateT = t;
                r.hydrateTeq = teq;
                r.hydrateSubcool = dts;
            }
        }
        r.hydrateGrade = r.hydrateSubcool < 0.0
                             ? 0
                             : (r.hydrateSubcool < rk.hydrateLowK
                                    ? 1
                                    : (r.hydrateSubcool < rk.hydrateMediumK
                                           ? 2
                                           : 3));
    }

    // ---- corrosion: the declared sour fractions at the highest pressure --
    if (rk.corrosionOn)
    {
        r.corrosionOn = true;
        const std::vector<double> p = cellPressure();
        double pmax = 0.0;
        for (int i = 0; i < n_; ++i) pmax = std::max(pmax, p[i]);
        // Without the gas EOS there is no section pressure at all; the loader
        // refuses that declaration, so pmax > 0 here by construction.
        r.co2Partial = rk.co2Fraction * pmax;
        r.h2sPartial = rk.h2sFraction * pmax;
        r.co2Band = r.co2Partial < rk.co2LowPa
                        ? 0
                        : (r.co2Partial < rk.co2HighPa ? 1 : 2);
        r.sour = r.h2sPartial >= 3447.0; // 0.5 psia
    }
    return r;
}

std::vector<double> TwoFluidPipe::cellPressure() const
{
    std::vector<double> p(n_, 0.0);
    if (!eosOn()) return p;
    if (cfg_.blackOilOn)
    {
        // 5.518 (BLACKOIL): p inverted from the gas inventory density through
        // the black-oil gas EOS rhoGas(p) = p M_g/(z(p) R T)
        for (int i = 0; i < n_; ++i)
        {
            double dpdm = 0.0, dpda = 0.0;
            p[i] = blackOilPressureAg(i, gasMass_[i], 1.0 - alpha_[i],
                                      dpdm, dpda);
        }
        return p;
    }
    if (realGasOn())
    {
        // 5.483 (REALEOS): p = p_PR(rhoG, T, y) from the transcript's gas
        // inventory and holdup - not the ideal-gas p = rhoG gasR T
        // 5.517 (EOSCPL): with coupledFlash the pressure is the coupled
        // fixed point p_PR(rhoG, T, y*(rhoG)) so it belongs to the same EOS
        // state the compositionStep report carries
        for (int i = 0; i < n_; ++i)
        {
            double dpdm = 0.0, dpda = 0.0;
            if (coupledFlashAtCell(i))
                p[i] = coupledRealGasPressureAg(i, gasMass_[i], 1.0 - alpha_[i],
                                                dpdm, dpda);
            else
                p[i] = realGasPressureAg(i, gasMass_[i], 1.0 - alpha_[i],
                                         dpdm, dpda);
        }
        return p;
    }
    for (int i = 0; i < n_; ++i)
    {
        if (tableZoneAtCell(i))
        {
            // 5.552 (ZONEPVT): p is inverted from the zone table's rhoG(p)
            // at the cell's gas inventory density (clamped at the table ends)
            p[i] = zoneTablePressure(i);
            continue;
        }
        const double ag = 1.0 - alpha_[i];
        // a section with no gas volume has no meaningful pressure
        p[i] = ag > 1e-12 ? gasMass_[i] * cfg_.fluid.gasR
                            * sectionTemperature(i) / (ag * dxs_[i])
                          : 0.0;
    }
    return p;
}

// 5.483 (REALEOS): the gas-phase mole fractions of the cell's last flash (the
// declared feed until one is written). The last component closes by 1 - sum.
std::vector<double> TwoFluidPipe::realGasCellY(int i) const
{
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    std::vector<double> y(nc, 0.0);
    if (static_cast<int>(compY_.size()) == nc - 1 && i >= 0 && i < n_)
    {
        double s = 0.0;
        for (int k = 0; k < nc - 1; ++k)
        {
            y[k] = compY_[k][i];
            s += y[k];
        }
        y[nc - 1] = std::max(1.0 - s, 0.0);
        return y;
    }
    return cfg_.compositionZ0;
}

// 5.483 (REALEOS): the density-driven Peng-Robinson closure. The EOS is the
// published PR (1976) form p = RT/(v - b) - a(T)/(v(v+b) + b(v-b)) evaluated
// at the molar volume v = M(y)/rho of the stated gas composition, with a(T), b
// from cf::pvt::mixtureParameters - the single source the flash derives its
// roots and fugacities from, so the pressure and the flash cannot disagree on
// the EOS. dp/drho is the exact isothermal derivative of the same expression.
void TwoFluidPipe::realGasState(const std::vector<double>& y, double T,
                                double rho, double& p, double& dpdrho) const
{
    const int nc = static_cast<int>(cfg_.compositionNames.size());
    if (!(T > 0.0))
        cfFatal("twoFluid: composition realGas: non-positive section"
                " temperature");
    if (!(rho > 0.0) || !std::isfinite(rho))
        cfFatal("twoFluid: composition realGas: gas density must be positive"
                " and finite");
    pvt::Mixture mix;
    for (int k = 0; k < nc; ++k)
        mix.add(pvt::requireComponent(cfg_.compositionNames[k]), 1.0);
    mix.setFractions(y);
    // p only enters the dimensionless A, B this density-driven closure does
    // not read; mixtureParameters validates p > 0, so pass the ideal estimate
    const double pEst = rho * cfg_.fluid.gasR * T;
    const pvt::PengRobinsonParams prm
        = pvt::mixtureParameters(mix, T, pEst > 0.0 ? pEst : 1.0);
    const double v = mix.molarMass() / rho; // m3/mol
    const double b = prm.bMix;
    if (!(v > b))
        cfFatal("twoFluid: composition realGas: gas molar volume is below the"
                " PR co-volume (rhoG " + std::to_string(rho) + " kg/m3) -"
                " reduce dt");
    const double RT = pvt::kGasConstant * T;
    const double vmb = v - b;
    const double D = v * (v + b) + b * (v - b);
    p = RT / vmb - prm.aMix / D;
    // dp/dv = -RT/(v-b)^2 + a(2v + 2b)/D^2 and drho/dv = -rho/v
    const double dpdv = -RT / (vmb * vmb)
                      + prm.aMix * (2.0 * v + 2.0 * b) / (D * D);
    dpdrho = -(v / rho) * dpdv;
    if (!std::isfinite(p) || !std::isfinite(dpdrho))
        cfFatal("twoFluid: composition realGas: non-finite PR pressure in a"
                " cell");
}

// 5.483 (REALEOS): the cell gas pressure and its exact derivatives w.r.t. the
// per-area gas mass and the gas share ag = 1 - alpha. dp/drho is the PR
// isothermal derivative at the state; drho/dm = 1/(ag dx) and
// drho/dalpha = rho/ag, so dpdm = dpdrho/(ag dx) and dpda = dpdrho rho/ag -
// the ideal-gas columns m gasR T/(ag^2 dx) and gasR T/(ag dx) with gasR T
// replaced by dp/drho.
double TwoFluidPipe::realGasPressureAg(int i, double mass, double ag,
                                       double& dpdm, double& dpda) const
{
    dpdm = 0.0;
    dpda = 0.0;
    const double T = sectionTemperature(i);
    if (!(ag > 1e-12)) return 0.0; // a gas-free section has no pressure
    if (!(mass > 0.0))
    {
        // empty gas share: p -> 0 with the dilute limit dp/drho = RT/M(y)
        const std::vector<double> y = realGasCellY(i);
        const int nc = static_cast<int>(cfg_.compositionNames.size());
        pvt::Mixture mix;
        for (int k = 0; k < nc; ++k)
            mix.add(pvt::requireComponent(cfg_.compositionNames[k]), 1.0);
        mix.setFractions(y);
        dpdm = (pvt::kGasConstant * T / mix.molarMass()) / (ag * dxs_[i]);
        return 0.0;
    }
    const double rho = mass / (ag * dxs_[i]);
    double p = 0.0, dpdrho = 0.0;
    realGasState(realGasCellY(i), T, rho, p, dpdrho);
    dpdm = dpdrho / (ag * dxs_[i]);
    dpda = dpdrho * rho / ag;
    if (!(p > 0.0))
        cfFatal("twoFluid: composition realGas: PR pressure is not positive"
                " in cell " + std::to_string(i) + " (rhoG "
                + std::to_string(rho) + " kg/m3) - reduce dt");
    return p;
}

// 5.517 (EOSCPL): the cell's current feed composition vector z - the
// transported composition the per-cell flash is evaluated on (the closed last
// component takes 1 - sum), the declared compositionZ0 until the arrays are
// sized.
std::vector<double> TwoFluidPipe::realGasFeedZ(int i) const
{
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    std::vector<double> z(nc, 0.0);
    if (static_cast<int>(compZ_.size()) == nc - 1 && i >= 0 && i < n_)
    {
        double s = 0.0;
        for (int k = 0; k < nc - 1; ++k)
        {
            z[k] = compZ_[k][i];
            s += z[k];
        }
        z[nc - 1] = std::max(0.0, 1.0 - s);
        return z;
    }
    return cfg_.compositionZ0;
}

// 5.517 (EOSCPL): the per-cell coupled flash fixed point at a stated gas
// mass density rho:
//   p_k = p_PR(rho, T, y_k)
//   (beta, x, y_{k+1}, rhoL, rhoG, ML, MV) = flash(z, T, p_k)
// iterated until max |y_{k+1} - y_k| <= compositionCoupledTol. The accepted
// state re-prices p = p_PR(rho, T, y) at the accepted y and refreshes the
// flash at that pressure, so the reported pressure sits exactly on the PR
// isotherm at the reported gas composition; the fixed-point residual of the
// refreshed flash is checked against the tolerance. Not converged within
// compositionCoupledMaxIter flashes is loud (no silent stale composition).
TwoFluidPipe::CoupledFlashState TwoFluidPipe::coupledFlashAtRho(
    int i, const std::vector<double>& z, double T, double rho,
    std::vector<double> yInit) const
{
    CoupledFlashState st;
    const int nc = static_cast<int>(cfg_.compositionNames.size());
    if (!(rho > 0.0) || !std::isfinite(rho))
        cfFatal("twoFluid: composition coupledFlash: gas density must be"
                " positive and finite in cell " + std::to_string(i));
    if (static_cast<int>(yInit.size()) != nc) yInit = z;
    double sy = 0.0;
    for (double v : yInit) sy += v;
    if (!(sy > 0.0))
    {
        yInit = z;
    }
    else
    {
        for (double& v : yInit) v /= sy;
    }
    pvt::Mixture feed;
    for (int k = 0; k < nc; ++k)
        feed.add(pvt::requireComponent(cfg_.compositionNames[k]), z[k]);

    std::vector<double> y = yInit;
    double p = 0.0;
    pvt::FlashResult fr;
    double res = 1.0;
    int iter = 0;
    bool converged = false;
    while (iter < cfg_.compositionCoupledMaxIter)
    {
        double dpdrho = 0.0;
        realGasState(y, T, rho, p, dpdrho);
        if (!(p > 0.0))
            cfFatal("twoFluid: composition coupledFlash: PR pressure is not"
                    " positive in cell " + std::to_string(i) + " (rhoG "
                    + std::to_string(rho) + " kg/m3) - reduce dt");
        fr = pvt::tpFlash(feed, T, p);
        ++iter;
        if (!(fr.liquidMassDensity > 0.0) || !(fr.vapourMassDensity > 0.0))
            cfFatal("twoFluid: composition coupledFlash: non-positive phase"
                    " density in cell " + std::to_string(i));
        res = 0.0;
        for (int k = 0; k < nc; ++k)
            res = std::max(res, std::fabs(fr.vapourComposition[k] - y[k]));
        y = fr.vapourComposition;
        if (res <= cfg_.compositionCoupledTol)
        {
            converged = true;
            break;
        }
    }
    if (!converged)
        cfFatal("twoFluid: composition coupledFlash did not converge in cell "
                + std::to_string(i) + " within "
                + std::to_string(cfg_.compositionCoupledMaxIter)
                + " flashes (last max |dy| = " + std::to_string(res) + ")");

    // re-price p = p_PR(rho, T, y) at the accepted y and refresh the flash
    // at that pressure so the reported state belongs to one EOS point
    {
        double dpdrho = 0.0;
        realGasState(y, T, rho, p, dpdrho);
        if (!(p > 0.0))
            cfFatal("twoFluid: composition coupledFlash: PR pressure is not"
                    " positive in cell " + std::to_string(i) + " (rhoG "
                    + std::to_string(rho) + " kg/m3) - reduce dt");
        fr = pvt::tpFlash(feed, T, p);
        if (!(fr.liquidMassDensity > 0.0) || !(fr.vapourMassDensity > 0.0))
            cfFatal("twoFluid: composition coupledFlash: non-positive phase"
                    " density in cell " + std::to_string(i));
        double res2 = 0.0;
        for (int k = 0; k < nc; ++k)
            res2 = std::max(res2, std::fabs(fr.vapourComposition[k] - y[k]));
        if (res2 > 10.0 * std::max(cfg_.compositionCoupledTol, 1.0e-12))
            cfFatal("twoFluid: composition coupledFlash: fixed-point residual "
                    + std::to_string(res2) + " in cell " + std::to_string(i)
                    + " exceeds the tolerance after re-pricing");
    }

    st.p = p;
    st.beta = fr.vaporFraction;
    st.rhoL = fr.liquidMassDensity;
    st.rhoG = fr.vapourMassDensity;
    st.liquidMolarMass = fr.liquidMolarMass;
    st.vapourMolarMass = fr.vapourMolarMass;
    st.iterations = iter;
    st.y = y;
    return st;
}

TwoFluidPipe::CoupledFlashState TwoFluidPipe::coupledFlashAt(
    int i, const std::vector<double>& z, double T, double mass,
    double ag) const
{
    CoupledFlashState st;
    if (!(ag > 1e-12) || !(mass > 0.0)) return st; // gas-free: no state
    const double rho = mass / (ag * dxs_[i]);
    return coupledFlashAtRho(i, z, T, rho, realGasCellY(i));
}

// 5.517 (EOSCPL): the coupled real-gas pressure p(mass, ag) = p_PR(rho, T,
// y*(rho)) with rho = mass/(ag dx) and y*(rho) the flash fixed point, plus
// its total derivatives w.r.t. the per-area gas mass and the gas share. The
// density derivative is a central difference of the coupled map (the flash
// fixed point resolved at each probe with a warm start from the converged y),
// so it carries the composition response dy/drho the frozen-y slope omits;
// dpdm = dpdrho/(ag dx), dpda = dpdrho rho/ag as in realGasPressureAg.
double TwoFluidPipe::coupledRealGasPressureAg(int i, double mass, double ag,
                                              double& dpdm, double& dpda) const
{
    dpdm = 0.0;
    dpda = 0.0;
    const double T = sectionTemperature(i);
    if (!(ag > 1e-12)) return 0.0;
    const std::vector<double> z = realGasFeedZ(i);
    if (!(mass > 0.0))
    {
        // empty gas share: p -> 0 with the dilute limit dp/drho = RT/M(y)
        const std::vector<double> y = realGasCellY(i);
        const int nc = static_cast<int>(cfg_.compositionNames.size());
        pvt::Mixture mix;
        for (int k = 0; k < nc; ++k)
            mix.add(pvt::requireComponent(cfg_.compositionNames[k]), 1.0);
        mix.setFractions(y);
        dpdm = (pvt::kGasConstant * T / mix.molarMass()) / (ag * dxs_[i]);
        return 0.0;
    }
    const double rho = mass / (ag * dxs_[i]);
    const CoupledFlashState st = coupledFlashAtRho(i, z, T, rho, realGasCellY(i));
    if (!(st.p > 0.0))
        cfFatal("twoFluid: composition coupledFlash: PR pressure is not"
                " positive in cell " + std::to_string(i) + " (rhoG "
                + std::to_string(rho) + " kg/m3) - reduce dt");
    const double h = 1.0e-6;
    const double rhoP = rho * (1.0 + h);
    const double rhoM = rho * (1.0 - h);
    const CoupledFlashState sp = coupledFlashAtRho(i, z, T, rhoP, st.y);
    const CoupledFlashState sm = coupledFlashAtRho(i, z, T, rhoM, st.y);
    if (!(sp.p > 0.0) || !(sm.p > 0.0))
        cfFatal("twoFluid: composition coupledFlash: non-positive PR pressure"
                " on a derivative probe in cell " + std::to_string(i));
    const double dpdrho = (sp.p - sm.p) / (rhoP - rhoM);
    if (!std::isfinite(dpdrho))
        cfFatal("twoFluid: composition coupledFlash: non-finite coupled"
                " derivative in cell " + std::to_string(i));
    dpdm = dpdrho / (ag * dxs_[i]);
    dpda = dpdrho * rho / ag;
    return st.p;
}

// 5.518 (BLACKOIL): the declared stream priced at the cell's section
// temperature through the published T-dependent correlations (the
// blackOilAtTemperature helper of the pvt layer).
pvt::BlackOilFluid TwoFluidPipe::blackOilAtCellT(int i) const
{
    return pvt::blackOilAtTemperature(cfg_.blackOilFluid, sectionTemperature(i));
}

// 5.518 (BLACKOIL): invert the black-oil gas EOS at the cell temperature,
// rhoGas(p) = p M_g / (z(p) R T) with z the DAK deviation factor, for the
// pressure at the inventory density rho. Fixed point on
// p = rho R T z(p) / M_g (contractive: z varies slowly with p), then the
// residual |rhoGas(p) - rho|/rho is asserted and dp/drho = 1/(drhoGas/dp) is
// a central difference of the same correlation map.
double TwoFluidPipe::blackOilPressureFromRho(int i, double rho,
                                             double& dpdrho) const
{
    return blackOilPressureFromRhoAtT(i, rho, sectionTemperature(i), dpdrho);
}

// 5.694: the same inversion at an explicit temperature, so the fullyCoupled
// block can price p(alpha, mG, T) and its dT column at its Newton iterate.
double TwoFluidPipe::blackOilPressureFromRhoAtT(int i, double rho, double T,
                                                double& dpdrho) const
{
    dpdrho = 0.0;
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("twoFluid: blackOil: non-positive temperature in cell "
                + std::to_string(i));
    if (!(rho > 0.0) || !std::isfinite(rho))
        cfFatal("twoFluid: blackOil: gas density must be positive and finite"
                " in cell " + std::to_string(i));
    const pvt::BlackOilFluid fl = pvt::blackOilAtTemperature(
        cfg_.blackOilFluid, T);
    // M_air = 28.9647 g/mol, the constant the black-oil layer uses
    const double mGas = fl.gasGravity * 0.0289647;
    const double RT = pvt::kGasConstant * fl.temperature;
    double p = rho * RT / mGas; // ideal seed, z = 1
    bool converged = false;
    for (int it = 1; it <= cfg_.blackOilMaxIter; ++it)
    {
        const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, p);
        const double pn = rho * RT * st.z / mGas;
        if (!(pn > 0.0) || !std::isfinite(pn))
            cfFatal("twoFluid: blackOil: non-positive inverted pressure in"
                    " cell " + std::to_string(i));
        if (std::fabs(pn - p) <= cfg_.blackOilTol * std::max(pn, 1.0))
        {
            p = pn;
            converged = true;
            break;
        }
        p = pn;
    }
    if (!converged)
        cfFatal("twoFluid: blackOil: gas EOS inversion did not converge in"
                " cell " + std::to_string(i) + " within "
                + std::to_string(cfg_.blackOilMaxIter) + " iterations");
    const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, p);
    if (!(st.rhoGas > 0.0)
        || std::fabs(st.rhoGas - rho) > 1e-9 * std::max(rho, 1e-12))
        cfFatal("twoFluid: blackOil: inverted pressure residual too large in"
                " cell " + std::to_string(i) + " (rho "
                + std::to_string(rho) + ", rhoGas " + std::to_string(st.rhoGas)
                + ")");
    const double hp = 1.0e-6 * p;
    const pvt::BlackOilState sp = pvt::evaluateBlackOil(fl, p + hp);
    const pvt::BlackOilState sm = pvt::evaluateBlackOil(fl, p - hp);
    const double slope = (sp.rhoGas - sm.rhoGas) / (2.0 * hp);
    if (!(slope > 0.0) || !std::isfinite(slope))
        cfFatal("twoFluid: blackOil: drhoGas/dp is not positive in cell "
                + std::to_string(i));
    dpdrho = 1.0 / slope;
    return p;
}

// 5.518 (BLACKOIL): the cell gas pressure and its derivatives wrt the
// per-area gas mass and the gas share. A gas-free cell has no pressure; an
// empty gas share keeps the dilute ideal limit dp/drho = R T / M_g (z -> 1).
double TwoFluidPipe::blackOilPressureAg(int i, double mass, double ag,
                                        double& dpdm, double& dpda) const
{
    return blackOilPressureAgAtT(i, mass, ag, sectionTemperature(i),
                                 dpdm, dpda);
}

double TwoFluidPipe::blackOilPressureAgAtT(int i, double mass, double ag,
                                           double T, double& dpdm,
                                           double& dpda) const
{
    dpdm = 0.0;
    dpda = 0.0;
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("twoFluid: blackOil: non-positive temperature in cell "
                + std::to_string(i));
    if (!(ag > 1e-12)) return 0.0;
    if (!(mass > 0.0))
    {
        const pvt::BlackOilFluid fl = pvt::blackOilAtTemperature(
            cfg_.blackOilFluid, T);
        const double mGas = fl.gasGravity * 0.0289647;
        dpdm = (pvt::kGasConstant * fl.temperature / mGas) / (ag * dxs_[i]);
        return 0.0;
    }
    const double rho = mass / (ag * dxs_[i]);
    double dpdrho = 0.0;
    const double p = blackOilPressureFromRhoAtT(i, rho, T, dpdrho);
    dpdm = dpdrho / (ag * dxs_[i]);
    dpda = dpdrho * rho / ag;
    return p;
}

// 5.518 (BLACKOIL): the volume-weighted live-oil/water liquid density of the
// cell's black-oil state (blackOilLiquid: reservoir oil at Bo mixed with the
// water leg at the declared water cut). Priced from the cell's own pressure;
// a gas-free cell falls back to the p -> 0 state (stock-tank-ish liquid).
double TwoFluidPipe::blackOilLiquidDensity(int i) const
{
    if (!cfg_.blackOilOn || i < 0 || i >= n_) return cfg_.fluid.rhoL;
    if (static_cast<int>(alpha_.size()) != n_
        || static_cast<int>(gasMass_.size()) != n_)
        return cfg_.fluid.rhoL;
    const double ag = 1.0 - alpha_[i];
    double dpdm = 0.0, dpda = 0.0;
    double p = 0.0;
    if (ag > 1e-12 && gasMass_[i] > 0.0)
        p = blackOilPressureAg(i, gasMass_[i], ag, dpdm, dpda);
    const pvt::BlackOilFluid fl = blackOilAtCellT(i);
    const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, p);
    double rhoL = cfg_.fluid.rhoL, muL = cfg_.fluid.muL;
    pvt::blackOilLiquid(fl, st, rhoL, muL);
    return rhoL > 0.0 ? rhoL : cfg_.fluid.rhoL;
}

// 5.520 (BLACKVISC): the per-cell black-oil viscosity cache. The priced
// state is the same one cellBlackOilState reports: the pressure inverted
// from the cell's gas inventory density and the correlation state at the
// cell's section temperature. The cache is keyed on the cell's (alpha,
// gasMass) signature, so it refreshes exactly when the state that prices the
// state moves and never serves a stale viscosity inside a solver iteration.
void TwoFluidPipe::updateBlackOilViscosity(int i) const
{
    if (i < 0 || i >= n_) return;
    if (static_cast<int>(alpha_.size()) != n_
        || static_cast<int>(gasMass_.size()) != n_
        || static_cast<int>(boMuL_.size()) != n_)
        return;
    if (boCacheValid_[i]
        && boCacheAlpha_[i] == alpha_[i]
        && boCacheMass_[i] == gasMass_[i])
        return;
    const double ag = 1.0 - alpha_[i];
    double p = 0.0;
    if (ag > 1e-12 && gasMass_[i] > 0.0)
    {
        double dpdm = 0.0, dpda = 0.0;
        p = blackOilPressureAg(i, gasMass_[i], ag, dpdm, dpda);
    }
    const pvt::BlackOilFluid fl = blackOilAtCellT(i);
    const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, p);
    double rhoL = cfg_.fluid.rhoL, muL = cfg_.fluid.muL;
    pvt::blackOilLiquid(fl, st, rhoL, muL);
    boMuL_[i] = (muL > 0.0 && std::isfinite(muL)) ? muL : cfg_.fluid.muL;
    boMuGas_[i] = (st.muGas > 0.0 && std::isfinite(st.muGas))
                      ? st.muGas : cfg_.fluid.muG;
    boCacheAlpha_[i] = alpha_[i];
    boCacheMass_[i] = gasMass_[i];
    boCacheValid_[i] = 1;
}

double TwoFluidPipe::blackOilLiquidViscosity(int i) const
{
    if (!cfg_.blackOilOn || !cfg_.blackOilViscosityFeedback)
        return cfg_.fluid.muL;
    if (i < 0 || i >= n_) return cfg_.fluid.muL;
    updateBlackOilViscosity(i);
    if (static_cast<int>(boMuL_.size()) != n_) return cfg_.fluid.muL;
    return boMuL_[i] > 0.0 ? boMuL_[i] : cfg_.fluid.muL;
}

double TwoFluidPipe::blackOilGasViscosity(int i) const
{
    if (!cfg_.blackOilOn || !cfg_.blackOilViscosityFeedback)
        return cfg_.fluid.muG;
    if (i < 0 || i >= n_) return cfg_.fluid.muG;
    updateBlackOilViscosity(i);
    if (static_cast<int>(boMuGas_.size()) != n_) return cfg_.fluid.muG;
    return boMuGas_[i] > 0.0 ? boMuGas_[i] : cfg_.fluid.muG;
}

// 5.520 (BLACKVISC): the gas-phase viscosity every friction/drag closure
// reads. Exactly the declared fluid.muG unless the black-oil feedback is on,
// so the undeclared path is bit-for-bit the old read.
double TwoFluidPipe::gasViscosityAt(int i) const
{
    // 5.552 (ZONEPVT): the tabulated zone's muG(p) prices the gas viscosity
    if (tableZoneAtCell(i)) return zoneTableMuGAt(i);
    if (!cfg_.blackOilOn || !cfg_.blackOilViscosityFeedback)
        return cfg_.fluid.muG;
    return blackOilGasViscosity(i);
}

// 5.518 (BLACKOIL): the black-oil PVT state of a cell for the report and the
// independent checker: pressure inverted from the gas inventory density and
// the full correlation state (Bo, Rs, Bg, pb, Z, freeGas, oil/gas/water
// densities and viscosities, volume-weighted liquid density/viscosity) at the
// cell's section temperature.
TwoFluidPipe::CellBlackOilState TwoFluidPipe::cellBlackOilState(int i) const
{
    CellBlackOilState r;
    if (!cfg_.blackOilOn || i < 0 || i >= n_) return r;
    r.on = true;
    const double ag = 1.0 - alpha_[i];
    r.rhoG = ag > 1e-12 ? gasMass_[i] / (ag * dxs_[i]) : 0.0;
    double dpdm = 0.0, dpda = 0.0;
    r.p = ag > 1e-12 ? blackOilPressureAg(i, gasMass_[i], ag, dpdm, dpda)
                     : 0.0;
    const pvt::BlackOilFluid fl = blackOilAtCellT(i);
    const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, r.p);
    r.bo = st.bo;
    r.rs = st.rs;
    r.bg = st.bg;
    r.pb = st.pb;
    r.z = st.z;
    r.freeGas = st.freeGas;
    r.rhoOil = st.rhoOil;
    r.rhoWater = st.rhoWater;
    r.muOil = st.muOil;
    r.muGas = st.muGas;
    pvt::blackOilLiquid(fl, st, r.rhoL, r.muL);
    return r;
}

// 5.518 (BLACKOIL): the solution-gas point exchange. The per-cell free gas
// inventory relaxes towards the equilibrium free-gas MASS fraction of the
// stream at the cell's black-oil state,
//   wV_eq = freeGas(p) * rhoGasStd / blackOilMassPerOilSm3,
// with the same implicit-Euler point update and frozen-rhoL conservation the
// 5.451 mass transfer uses:
//   mG_new = (mG + (dt/tau) wV_eq mTotal) / (1 + dt/tau)
//   alpha_new = alpha - (mG_new - mG) / (rhoL dx)
// so dissolved gas is liberated below the bubble point and re-dissolved
// above it while the cell's total mass is invariant to the last bit. The
// report is priced on demand from the post-exchange inventory.
void TwoFluidPipe::blackOilStep(double dt)
{
    if (!cfg_.blackOilOn || !(cfg_.blackOilRelaxation > 0.0)) return;
    // 5.694: the fullyCoupled block already priced and committed the
    // solution-gas exchange; the split point step must not double-count it.
    if (cfg_.sixEquationOn && cfg_.sixEquation.fullyCoupled) return;
    const double r = dt / cfg_.blackOilRelaxation;
    const double w = r / (1.0 + r);
    const std::vector<double> p = cellPressure();
    for (int i = 0; i < n_; ++i)
    {
        const pvt::BlackOilFluid fl = blackOilAtCellT(i);
        const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, p[i]);
        double rhoL = cfg_.fluid.rhoL, muL = cfg_.fluid.muL;
        pvt::blackOilLiquid(fl, st, rhoL, muL);
        if (!(rhoL > 0.0))
            cfFatal("twoFluid: blackOil: non-positive liquid density in cell"
                    " " + std::to_string(i));
        // standard-condition gas mass density (same constant as the layer)
        const double mGas = fl.gasGravity * 0.0289647;
        const double rhoGasStd
            = 101325.0 * mGas / (pvt::kGasConstant * 288.15);
        const double massPerOil = pvt::blackOilMassPerOilSm3(fl);
        if (!(massPerOil > 0.0))
            cfFatal("twoFluid: blackOil: non-positive stream mass per oil sm3"
                    " in cell " + std::to_string(i));
        const double wVeq = st.freeGas * rhoGasStd / massPerOil;
        const double mTotal = gasMass_[i] + rhoL * alpha_[i] * dxs_[i];
        const double mGEq = wVeq * mTotal;
        const double dM = (mGEq - gasMass_[i]) * w;
        gasMass_[i] += dM;
        alpha_[i] -= dM / (rhoL * dxs_[i]);
    }
}

double TwoFluidPipe::cellGasDensity(int i) const
{
    const double ag = 1.0 - alpha_[i];
    return eosOn() && ag > 1e-12 ? gasMass_[i] / (ag * dxs_[i])
                                 : cfg_.fluid.rhoG;
}

// 5.552 (ZONEPVT): per-section tabulated two-phase PVT helpers. The table of
// the zone covering section i is priced at the section's own gas inventory
// density: rhoG = mG / ((1 - alpha) dx), p = rhoG^{-1}(rhoG) piecewise linear
// with the end nodes clamped. Outside a tabulated zone every helper falls back
// to the declared fluid constants, so an undeclared deck is bit-identical.
bool TwoFluidPipe::tableZoneAtCell(int i) const
{
    if (i < 0 || i >= n_) return false;
    if (static_cast<int>(fluidZoneOf_.size()) != n_
        || static_cast<int>(alpha_.size()) != n_
        || static_cast<int>(gasMass_.size()) != n_
        || static_cast<int>(dxs_.size()) != n_)
        return false;
    const int zi = fluidZoneOf_[i];
    if (zi < 0 || zi >= static_cast<int>(cfg_.fluidZones.size())) return false;
    return cfg_.fluidZones[zi].tabulated;
}

double TwoFluidPipe::zoneTablePressure(int i) const
{
    if (!tableZoneAtCell(i)) return 0.0;
    const double ag = 1.0 - alpha_[i];
    if (!(ag > 1e-12) || !(gasMass_[i] > 0.0)) return 0.0;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    const double rho = gasMass_[i] / (ag * dxs_[i]);
    return twoFluidZoneTableInvert(zn.tabP, zn.tabRhoG, rho, nullptr);
}

double TwoFluidPipe::zoneTableDpDrho(int i) const
{
    if (!tableZoneAtCell(i)) return 0.0;
    const double ag = 1.0 - alpha_[i];
    if (!(ag > 1e-12) || !(gasMass_[i] > 0.0)) return 0.0;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    const double rho = gasMass_[i] / (ag * dxs_[i]);
    double dpdrho = 0.0;
    twoFluidZoneTableInvert(zn.tabP, zn.tabRhoG, rho, &dpdrho);
    return dpdrho;
}

double TwoFluidPipe::zoneTableRhoLAt(int i) const
{
    if (!tableZoneAtCell(i)) return cfg_.fluid.rhoL;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    return twoFluidZoneTableValue(zn.tabP, zn.tabRhoL,
                                  zoneTablePressure(i));
}

double TwoFluidPipe::zoneTableMuLAt(int i) const
{
    if (!tableZoneAtCell(i)) return cfg_.fluid.muL;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    return twoFluidZoneTableValue(zn.tabP, zn.tabMuL,
                                  zoneTablePressure(i));
}

double TwoFluidPipe::zoneTableMuGAt(int i) const
{
    if (!tableZoneAtCell(i)) return cfg_.fluid.muG;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    return twoFluidZoneTableValue(zn.tabP, zn.tabMuG,
                                  zoneTablePressure(i));
}

double TwoFluidPipe::zoneTableRhoGAtPressure(int i, double p) const
{
    if (!tableZoneAtCell(i)) return cfg_.fluid.rhoG;
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    return twoFluidZoneTableValue(zn.tabP, zn.tabRhoG, p);
}

double TwoFluidPipe::zoneLiquidRhoAt(int i) const
{
    return tableZoneAtCell(i) ? zoneTableRhoLAt(i) : cfg_.fluid.rhoL;
}

bool TwoFluidPipe::tabulatedFluidZonesOn() const
{
    for (const TwoFluidFluidZone& zn : cfg_.fluidZones)
        if (zn.tabulated) return true;
    return false;
}

TwoFluidPipe::CellTabulatedPvt TwoFluidPipe::cellTabulatedPvt(int i) const
{
    CellTabulatedPvt r;
    if (!tableZoneAtCell(i)) return r;
    r.on = true;
    r.p = zoneTablePressure(i);
    const TwoFluidFluidZone& zn = cfg_.fluidZones[fluidZoneOf_[i]];
    r.rhoG = twoFluidZoneTableValue(zn.tabP, zn.tabRhoG, r.p);
    r.rhoL = twoFluidZoneTableValue(zn.tabP, zn.tabRhoL, r.p);
    r.muL = twoFluidZoneTableValue(zn.tabP, zn.tabMuL, r.p);
    r.muG = twoFluidZoneTableValue(zn.tabP, zn.tabMuG, r.p);
    return r;
}

// 5.483 (REALEOS): the fixed-pressure boundary ghost density is the PR vapour
// root at the boundary (p, T, zInlet) instead of p/(gasR T).
double TwoFluidPipe::realGasDensityAt(const std::vector<double>& y, double T,
                                      double p) const
{
    const int nc = static_cast<int>(cfg_.compositionNames.size());
    if (!(p > 0.0))
        cfFatal("twoFluid: composition realGas: boundary ghost needs a"
                " positive pressure");
    pvt::Mixture mix;
    for (int k = 0; k < nc; ++k)
        mix.add(pvt::requireComponent(cfg_.compositionNames[k]), 1.0);
    mix.setFractions(y);
    const pvt::EosState st
        = pvt::pengRobinsonState(mix, T, p, pvt::RootPreference::Vapor);
    if (!(st.massDensity > 0.0))
        cfFatal("twoFluid: composition realGas: PR ghost density is not"
                " positive");
    return st.massDensity;
}

double TwoFluidPipe::ghostGasDensity(const TwoFluidBoundary& b, int cell) const
{
    if (!eosOn()) return cfg_.fluid.rhoG;
    const double T = b.temperature > 0 ? b.temperature : cfg_.temperature0;
    if (cfg_.blackOilOn)
    {
        // 5.518 (BLACKOIL): the boundary ghost carries the black-oil gas
        // density at the boundary pressure and temperature
        if (!(b.pressure > 0.0)) return cfg_.fluid.rhoG;
        const pvt::BlackOilFluid fl
            = pvt::blackOilAtTemperature(cfg_.blackOilFluid, T);
        const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, b.pressure);
        return st.rhoGas > 0.0 ? st.rhoGas : cfg_.fluid.rhoG;
    }
    if (tableZoneAtCell(cell))
    {
        // 5.552 (ZONEPVT): a pressure-boundary ghost carries the zone table
        // rhoG(p_boundary) clamped at the table ends; a sealed end declares no
        // pressure (its face flux is identically zero, so the ghost density
        // is never weighed) and keeps the adjacent cell's own density
        if (b.pressure > 0.0) return zoneTableRhoGAtPressure(cell, b.pressure);
        return cellGasDensity(cell);
    }
    if (realGasOn())
    {
        // a sealed end declares no pressure (its face flux is identically
        // zero, so the ghost density is never weighed): the declared reference
        // density prices it, as it does through the ideal-gas gasDensityOf(0)
        if (!(b.pressure > 0.0)) return cfg_.fluid.rhoG;
        // the ghost carries the adjacent section's gas-phase composition (its
        // last flash's y), the upwind interior state the pressure boundary
        // extrapolates - not the liquid-carried feed zInlet, which can sit in
        // the single-phase liquid region where it has no vapour root
        return realGasDensityAt(realGasCellY(cell), T, b.pressure);
    }
    return gasDensityOf(b.pressure, T);
}

// Emulsion mixing viscosity (G8): the transported water cut prices the
// Newtonian liquid share of the wall law. Both laws are exactly muL at
// phi = 0, so a dry line - and the whole standing suite, which never
// declares emulsion{} - reads the old number verbatim.
//
// 5.531 (EMULRHEO): the opt-in rheology sub-block adds the precipitated
// solid fraction to the dispersed fraction for the Krieger-Dougherty
// exponent (phi_eff = phi_d + solid); without it the arithmetic below is
// exactly the 5.526 expression.
double TwoFluidPipe::emulsionDispersedFraction(int i) const
{
    const double phi = std::min(std::max(water_[i], 0.0), 1.0);
    if (cfg_.emulsion.inversion && phi >= cfg_.emulsion.inversionWaterCut)
        return 1.0 - phi;
    return phi;
}

double TwoFluidPipe::emulsionEffectiveDispersed(int i) const
{
    const double phid = emulsionDispersedFraction(i);
    if (!emulsionRheologyOn() || !cfg_.emulsion.rheology.solidsOn)
        return phid;
    return phid + solid_[i];
}

double TwoFluidPipe::emulsionYieldStressAt(int i) const
{
    if (!emulsionRheologyOn()) return 0.0;
    const TwoFluidEmulsionRheology& r = cfg_.emulsion.rheology;
    if (!(r.yieldStress > 0)) return 0.0;
    const double phie = emulsionEffectiveDispersed(i);
    if (!(phie > r.yieldThreshold)) return 0.0;
    const double x = (phie - r.yieldThreshold)
                   / (cfg_.emulsion.packingLimit - r.yieldThreshold);
    return r.yieldStress * std::pow(x, r.yieldExponent);
}

bool TwoFluidPipe::staticYieldOn() const
{
    if (cfg_.fluid.yieldStress > 0) return true;
    if (!emulsionRheologyOn()) return false;
    return cfg_.emulsion.rheology.yieldStress > 0
        || cfg_.emulsion.rheology.elasticOn;
}

double TwoFluidPipe::liquidViscosityAt(int i) const
{
    const TwoFluidFluid& f = cfg_.fluid;
    // 5.520 (BLACKVISC): with the black-oil feedback the cell's live-oil /
    // water mixing viscosity is the base the emulsion law (refused together
    // with the feedback) would have modified.
    if (cfg_.blackOilOn && cfg_.blackOilViscosityFeedback)
        return blackOilLiquidViscosity(i);
    // 5.552 (ZONEPVT): the tabulated zone's muL(p) is the oil viscosity the
    // wall law and the emulsion base law read (the declared muL otherwise)
    const double muL0 = tableZoneAtCell(i) ? zoneTableMuLAt(i) : f.muL;
    if (!cfg_.emulsionOn) return muL0;
    const double phi = std::min(std::max(water_[i], 0.0), 1.0);
    // 5.526 (EMULINV): continuous/dispersed phase assignment. Without
    // inversion (or below its declared water cut) oil is continuous and water
    // is the dispersed phase; at/above the cut the types swap. With no
    // inversion declared this is exactly mu_c = muL, mu_d = muWater,
    // phi_d = phi - the pre-5.526 path bit for bit.
    const TwoFluidEmulsion& em = cfg_.emulsion;
    double muC = muL0, muD = em.muWater, phiD = phi;
    if (em.inversion && phi >= em.inversionWaterCut)
    {
        muC = em.muWater;
        muD = muL0;
        phiD = 1.0 - phi;
    }
    // 5.531 (EMULRHEO): precipitated solids join the dispersed fraction
    // in the Krieger-Dougherty exponent (only when the closure is on, so
    // the old declarations never touch this branch).
    if (emulsionRheologyOn() && em.rheology.solidsOn)
        phiD += solid_[i];
    (void)muD;
    if (em.model == 1) // brinkman/Einstein: continuous (1 + 2.5 phi_dispersed)
        return muC * (1.0 + 2.5 * phiD);
    if (em.model == 2)
        // richardson: log-linear product mu_c^(1-phi_d) mu_d^phi_d; symmetric
        // in the two liquids, so inversion leaves the number invariant
        return std::pow(muC, 1.0 - phiD) * std::pow(muD, phiD);
    // 5.526: kriegerDougherty concentrated suspension law
    if (!(phiD < em.packingLimit))
        cfFatal("twoFluid: emulsion kriegerDougherty reached a dispersed"
                " volume fraction " + std::to_string(phiD) + " at or above"
                " packingLimit " + std::to_string(em.packingLimit)
                + " (section " + std::to_string(i) + ")");
    return muC * std::pow(1.0 - phiD / em.packingLimit,
                          -em.intrinsicViscosity * em.packingLimit);
}

// 5.410 (T3): separated-layer (stratified) closure for near-horizontal
// sections. Opt-in through closure stratified{}; with the key absent every
// function below is never called, so the standing suite is bit-for-bit.
//
// Geometry. A liquid area fraction a sits at the bottom of the circular bore as
// a circular segment: the wetted central angle beta solves beta - sin beta =
// 2 pi a on (0, 2 pi), giving A_L = a A, A_G = (1 - a) A, wetted arcs
// S_L = beta D / 2 and S_G = (2 pi - beta) D / 2, and a flat interface whose
// chord is S_i = D sin(beta / 2). The hydraulic diameters D_L = 4 A_L / S_L and
// D_G = 4 A_G / S_G are what each layer's own friction law is priced on.
//
// Momentum. Both layers share ONE axial pressure gradient (the section is
// horizontal, so there is no hydrostatic difference along x): the liquid is
// pushed by that gradient and dragged forward by the interface shear while its
// own wall shear resists; the gas is pushed by the same gradient and resisted
// by BOTH its wall shear and the interface (it is the phase doing the dragging).
// Requiring the two balances to agree on the gradient, subject to the
// incompressible mixture constraint alpha uL + (1 - alpha) uG = vM, is ONE
// scalar equation for uL. Its residual gl - gu is increasing in uL (a faster
// liquid lifts the liquid-side gradient and, through a slower gas, lowers the
// gas-side one), so a bracketed bisection converges to the bracket.
// The solved pair then serves two purposes at once: uG - uL is the drift the
// holdup equation transports with, and the common gradient is the wall loss -
// which is why one solve moves the holdup AND the pressure drop together,
// instead of one tuning knob per symptom.
//
// Regime. No root inside uL in [0, vM] means the liquid cannot be dragged to any
// speed compatible with a slower gas: that section is not stratified and keeps
// the existing closure. The same fallback covers an empty or a full section, a
// zero mixture velocity, and a section steeper than the declared angle
// tolerance. khLimit > 0 adds a Kelvin-Helmholtz-style cut on
// F^2 = rhoG uG^2 / ((rhoL - rhoG) g D), the dimensionless group the classical
// criterion is written with; the published criterion CURVE is deliberately not
// reproduced (its tabulated constants cannot be verified under the same rule
// tests/benchmarks/wasp10bar.tsv follows), so the cut is a declared indicator
// and the regime call rests on the existence of the layer solution.
double TwoFluidPipe::stratBore(int i) const
{
    // the same bore ownership cellFriction uses (5.98 / 5.227 / 5.272 family)
    const bool fb = (cfg_.waxOn && cfg_.wax.feedback)
                 || (cfg_.freezeoutOn && cfg_.freezeout.feedback)
                 || (cfg_.sandOn && cfg_.sand.feedback)
                 || cfg_.blockageOn || cfg_.hydraulicFeedbackOn
                 || cfg_.hydrateDepositOn || cfg_.waxDepositOn
                 || cfg_.scaleDepositOn;
    return fb ? dEff_[i] : diameter_;
}

double TwoFluidPipe::stratRelRough(int i) const
{
    const bool depositFb = depositFeedbackOn();
    return depositFb ? depositRoughnessM() / stratBore(i) : relrough_[i];
}

bool TwoFluidPipe::stratifiedSolve(int i, double vM,
                                   double& us, double& grad) const
{
    constexpr double pi = 3.14159265358979323846;
    if (i < 0 || i >= n_ || !cfg_.closure.stratified) return false;
    const double vm = std::abs(vM);
    if (!(vm > 0.0)) return false;
    if (std::abs(sinT_[i])
        > std::sin(cfg_.closure.stratAngleDeg * pi / 180.0)) return false;
    const double a = alpha_[i];
    if (a < 1e-4 || a > 1.0 - 1e-4) return false;
    const double d = stratBore(i);
    if (!(d > 0.0)) return false;

    // circular-segment geometry: beta - sin beta = 2 pi a on (0, 2 pi)
    const double target = 2.0 * pi * a;
    double lo = 0.0, hi = 2.0 * pi;
    // 32 halvings put the arc on (0, 2 pi) inside 1.5e-9 rad, which is 14
    // orders below the printed readings it feeds
    for (int k = 0; k < 32; ++k)
    {
        const double mid = 0.5 * (lo + hi);
        if (mid - std::sin(mid) < target) lo = mid; else hi = mid;
    }
    const double beta = 0.5 * (lo + hi);
    const double area = 0.25 * pi * d * d;
    const double al = a * area, ag = (1.0 - a) * area;
    const double sl = 0.5 * beta * d, sg = 0.5 * (2.0 * pi - beta) * d;
    const double si = d * std::sin(0.5 * beta);
    const double dl = 4.0 * al / sl, dg = 4.0 * ag / sg;

    const double rhol = liquidRhoCell(i), rhog = cellGasDensity(i);
    const double mul = liquidViscosityAt(i), mug = gasViscosityAt(i);
    const double rr = stratRelRough(i);
    const double ifac = cfg_.closure.stratInterfaceFactor;
    const double waveC = cfg_.closure.stratWaveCoupling;
    const double waveOn = cfg_.closure.stratWaveOnset;

    // gradients the two layers demand for a trial liquid velocity
    auto grads = [&](double ul, double& gl, double& gu) -> double
    {
        const double ug = (vm - a * ul) / (1.0 - a);
        // 5.415 (W2): the liquid layer is a film with a FREE SURFACE, not a
        // second wall. The closed-duct law on the layer hydraulic diameter is
        // kept as the default (liquidFriction churchill); the film law prices
        // the same wall on the layer thickness instead, which is ~20% lower at
        // the WASP 4.14a state and is what lets that run's gradient enter the
        // published correlation band.
        double fl = 0.0;
        if (cfg_.closure.stratLiquidFriction == 1)
        {
            const double delta = al / sl;
            const double reD = rhol * ul * delta / mul;
            if (reD > 0.0)
            {
                // laminar film: tau = 3 mu u / delta  ->  f = 24 / Re_delta
                // turbulent film: tau / (rho u^2) = 0.0225 (nu / (u delta))^(1/4)
                //                 ->  f = 0.18 Re_delta^(-1/4)
                fl = std::max(24.0 / reD, 0.18 * std::pow(reD, -0.25));
            }
        }
        else
        {
            fl = churchillFriction(rhol * ul * dl / mul, rr);
        }
        const double tl = fl * 0.125 * rhol * ul * ul;
        const double tg = churchillFriction(rhog * ug * dg / mug, rr)
                        * 0.125 * rhog * ug * ug;
        const double du = ug - ul;
        // 5.410 (T3): the interface is smooth at the declared factor until the
        // gas shear lifts waves off the layer; past the onset the same factor
        // is amplified by F^2, the group the classical criterion is written in
        double fac = ifac;
        if (waveC > 0.0)
        {
            const double den = (rhol - rhog) * kGravity * d;
            const double f2 = den > 0.0 ? rhog * ug * ug / den : 0.0;
            const double over = f2 - waveOn;
            if (over > 0.0) fac *= 1.0 + waveC * over;
        }
        const double ti = churchillFriction(rhog * std::abs(du) * d / mug, rr)
                        * fac * 0.125 * rhog * du * du;
        gl = (tl * sl - ti * si) / al;
        gu = (tg * sg + ti * si) / ag;
        return ug;
    };

    double gl = 0.0, gu = 0.0;
    grads(0.0, gl, gu);
    const double r0 = gl - gu;
    grads(vm, gl, gu);
    const double r1 = gl - gu;
    // r0 must be negative (an undriven layer cannot balance a moving gas) and
    // r1 positive (at no slip the liquid demands more gradient than the gas
    // can supply); otherwise there is no stratified state at this holdup
    if (!(r0 < 0.0) || !(r1 > 0.0)) return false;
    double blo = 0.0, bhi = vm;
    // 32 halvings bracket uL to 2.3e-10 of vM: the residual it leaves is
    // three orders below the last printed digit of dpdz
    for (int k = 0; k < 32; ++k)
    {
        const double mid = 0.5 * (blo + bhi);
        grads(mid, gl, gu);
        if (gl - gu > 0.0) bhi = mid; else blo = mid;
    }
    const double ul = 0.5 * (blo + bhi);
    const double ug = grads(ul, gl, gu);
    if (cfg_.closure.stratFLimit > 0.0)
    {
        const double den = (rhol - rhog) * kGravity * d;
        const double f2 = den > 0.0 ? rhog * ug * ug / den
                                    : std::numeric_limits<double>::infinity();
        if (!(f2 <= cfg_.closure.stratFLimit)) return false;
    }
    us = ug - ul;
    grad = 0.5 * (gl + gu);
    return us >= 0.0 && grad > 0.0;
}

void TwoFluidPipe::refreshStratified()
{
    if (!cfg_.closure.stratified)
    {
        stratActive_ = false;
        stratLiveCells_ = 0;
        return;
    }
    if ((int)stratSlip_.size() != n_)
    {
        stratSlip_.assign(n_, 0.0);
        stratGrad_.assign(n_, 0.0);
        stratLive_.assign(n_, 0);
    }
    int live = 0;
    double mx = 0.0, sum = 0.0;
    for (int i = 0; i < n_; ++i)
    {
        double us = 0.0, gr = 0.0;
        const bool ok = stratifiedSolve(i, vM_, us, gr);
        stratLive_[i] = ok ? 1 : 0;
        stratSlip_[i] = ok ? us : 0.0;
        stratGrad_[i] = ok ? gr : 0.0;
        if (ok) { ++live; mx = std::max(mx, us); sum += gr; }
    }
    stratLiveCells_ = live;
    stratMaxSlip_ = live ? mx : 0.0;
    stratMeanGrad_ = live ? sum / live : 0.0;
    stratActive_ = live > 0;
}

double TwoFluidPipe::cellFriction(int i, double vM) const
{
    // homogeneous Churchill law on mixture properties; |dp| per cell
    const TwoFluidFluid& f = cfg_.fluid;
    const double a = alpha_[i];
    const double rho = mixtureRhoCell(i);
    const double v = std::abs(vM);
    if (v == 0) return 0.0;

    // 5.410 (T3): a live layer section prices its wall loss on the two layer
    // balances solved at this section's own holdup and this velocity, not on
    // the mixture kinetic energy. Untouched when the closure is off (the flag
    // is false for every standing case) or where no layer solution exists.
    if (cfg_.closure.stratified)
    {
        double us = 0.0, gr = 0.0;
        if (stratifiedSolve(i, vM, us, gr)) return gr * dxs_[i];
    }
    // 5.98 (D2 increment 3): with feedback off, d == diameter_ and
    // rr == relrough_[i] EXACTLY, so every expression below is the old law
    // verbatim. With feedback on the deposit sets both the wall diameter and
    // the exposed roughness; the thin-layer approximation leaves area() and
    // the transport faces at the declared bore.
    // 5.227/5.228: a blockage layer or bore wear also moves the wall
    // diameter; the exposed roughness stays the wax deposit's only when a
    // deposit feedback owns the wall, otherwise the pipe's own roughness.
    // 5.272/5.273/5.275: the three new deposition layers move it the same way.
    const bool depositFb = depositFeedbackOn();
    const bool fb = depositFb || cfg_.blockageOn || cfg_.hydraulicFeedbackOn
                 || cfg_.hydrateDepositOn || cfg_.waxDepositOn
                 || cfg_.scaleDepositOn;
    const double d = fb ? dEff_[i] : diameter_;
    const double rr = depositFb ? depositRoughnessM() / d
                                : relrough_[i];
    const bool emRheo = emulsionRheologyOn();
    if (f.flowIndex <= 0 && !(f.yieldStress > 0) && !emRheo)
    {
        // 5.75/5.77: the undeclared branch is the old law verbatim -- the
        // whole standing two-fluid suite is its bit-for-bit witness. With
        // emulsion{} the liquid share is the mixing law on the water cut
        // (exactly muL at phi = 0 and when undeclared, so this stays it).
        const double mu = a * liquidViscosityAt(i) + (1.0 - a) * gasViscosityAt(i);
        const double re = rho * v * d / mu;
        const double fr = churchillFriction(re, rr)
                        * (dxs_[i] / d) * 0.5 * rho * v * v;
        return fr;
    }
    // 5.75 (A5): a declared power-law liquid shares the wall with the gas.
    // The liquid's share of the wall stress is Metzner-Reed in its own wall
    // rate (K' = K ((3n+1)/4n)^n, so alpha = 1 reads back the exact
    // single-phase power-law pipe law) and the gas share stays Newtonian;
    // the apparent mixture viscosity tau_w/gamma drives the same Churchill
    // blend, whose laminar member f = 64/Re reads back exactly
    // (4 dx/d) tau_w -- the same identity the undeclared branch has always
    // had, now with a rate-dependent viscosity.
    // 5.77: the liquid share also carries the static wall stress tau_0.
    // As v -> 0+ the apparent viscosity tau_w/gamma diverges, so the
    // laminar member tends to (4 dx/d) (alpha tau_0) from ABOVE -- the
    // moving-wall law's q = 0 limit is exactly the distributed threshold
    // the held row replaces, the same shape 5.49 gave the lumped row.
    const double gamma = 8.0 * v / d;
    double tau;
    if (f.flowIndex > 0)
    {
        const double kp = f.consistency * std::pow(
            (3.0 * f.flowIndex + 1.0) / (4.0 * f.flowIndex), f.flowIndex);
        tau = a * kp * std::pow(gamma, f.flowIndex)
            + (1.0 - a) * gasViscosityAt(i) * gamma;
    }
    else
    {
        // Newtonian liquid with a yield stress (Bingham-style): keep the
        // muL gamma share, add tau_0 below. flowIndex > 0 with tau_0 = 0
        // keeps the 5.75 expression verbatim. The muL share reads the
        // emulsion law when declared (exactly muL otherwise).
        tau = a * liquidViscosityAt(i) * gamma + (1.0 - a) * gasViscosityAt(i) * gamma;
    }
    if (f.yieldStress > 0) tau += a * f.yieldStress;
    // 5.531 (EMULRHEO): the emulsion yield stress and the frozen Maxwell
    // elastic stress join the liquid share of the wall stress. With the
    // closure off neither term is read, so the pre-5.531 expression above
    // stands bit for bit.
    if (emRheo)
    {
        tau += a * emulsionYieldStressAt(i);
        if (cfg_.emulsion.rheology.elasticOn) tau += a * elastic_[i];
    }
    const double muEff = tau / gamma;
    const double re = rho * v * d / muEff;
    if ((f.yieldStress > 0 || emRheo) && re < 1e-9)
    {
        // 5.77: churchillFriction clamps Re at 1e-12. A yielded fluid's
        // mu_eff = tau_w/gamma diverges as v -> 0, so Re ~ v^2 dives
        // below that clamp and the frozen f = 64/1e-12 makes the wall
        // loss vanish with v^2 -- losing the very threshold the static
        // wall is made of. In that neighbourhood the laminar member IS
        // the whole law, and its exact identity (4 dx/d) tau_w is finite
        // and independent of v. Above it the normal Churchill blend is
        // bit-for-bit what 5.75 already used.
        return 4.0 * (dxs_[i] / d) * tau;
    }
    const double fr = churchillFriction(re, rr)
                    * (dxs_[i] / d) * 0.5 * rho * v * v;
    return fr;
}

std::vector<double> TwoFluidPipe::cellPressureLosses(double vM) const
{
    // signed pressure loss per cell: friction (odd in vM) + gravity head
    std::vector<double> loss(n_);
    for (int i = 0; i < n_; ++i)
    {
        const double grav = mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
        loss[i] = (vM >= 0 ? cellFriction(i, vM) : -cellFriction(i, vM)) + grav;
    }
    return loss;
}

// 5.77 (A5 increment 3): the distributed static wall. The single-phase row
// of 5.49 holds 4 tau_0 L / d; here only the LIQUID share of each cell's
// wall can yield, and each section contributes its own arc length, so the
// threshold is a sum over the frozen holdup field rather than a geometry
// constant. It is still geometry + holdup only: neither n nor K enters.
double TwoFluidPipe::gravityHeadPa() const
{
    double sum = 0;
    for (int i = 0; i < n_; ++i)
        sum += mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
    return sum;
}

double TwoFluidPipe::yieldThresholdPa() const
{
    const bool emRheo = emulsionRheologyOn();
    if (!(cfg_.fluid.yieldStress > 0) && !emRheo) return 0.0;
    double sum = 0;
    const bool fb = layerFeedbackOn();
    for (int i = 0; i < n_; ++i)
    {
        double tau = cfg_.fluid.yieldStress;
        // 5.531 (EMULRHEO): the emulsion yield stress and the frozen
        // elastic stress are part of the static wall; with the closure off
        // tau stays the declared fluid yieldStress bit for bit
        if (emRheo)
            tau += emulsionYieldStressAt(i)
                 + (cfg_.emulsion.rheology.elasticOn ? elastic_[i] : 0.0);
        sum += 4.0 * dxs_[i] / (fb ? dEff_[i] : diameter_) * alpha_[i]
             * tau;
    }
    return sum;
}

void TwoFluidPipe::latchStaticHold(double dpDrive)
{
    driveLatch_ = dpDrive - gravityHeadPa();
    const double thr = yieldThresholdPa();
    if (!(thr > 0))
    {
        held_ = false;
        return;
    }
    // 5.49: decide once, from the state the step STARTS in, so the drive a
    // held pipe sees cannot flip the row while the same solve is moving the
    // node pressures. A column already held stays held until the drive
    // exceeds the wall; a moving column is NOT held here -- it parks on the
    // crossing witness and this latch takes over on the next step.
    held_ = (vMOld_ == 0.0 || held_)
         && std::abs(driveLatch_) <= thr;
}

double TwoFluidPipe::restResidualPa(double dt, double dpDrive) const
{
    // the exact u -> 0 limit of momentumResidual on the branch vMOld_
    // came from: friction does not vanish, it tends to the SIGNED
    // distributed threshold (the wall law is not a function at rest).
    double rhoBar = 0;
    double slipInertia = 0;
    for (int i = 0; i < n_; ++i)
    {
        rhoBar += mixtureRhoCell(i);
        slipInertia += alpha_[i] * (1.0 - alpha_[i])
                     * (cellGasDensity(i) - zoneLiquidRhoAt(i)) * sDotOld_[i]
                     * dxs_[i];
    }
    rhoBar /= n_;
    const double fr = std::copysign(yieldThresholdPa(), vMOld_);
    return rhoBar * length_ * (0.0 - vMOld_) / dt
         - slipInertia + fr + gravityHeadPa() - dpDrive;
}

bool TwoFluidPipe::yieldCrossing(double dt, double u, double dpDrive) const
{
    if (!staticYieldOn() || vMOld_ == 0.0) return false;
    const double drive = dpDrive - gravityHeadPa();
    if (std::abs(drive) > yieldThresholdPa()) return false;
    // 5.49's crossing, stated on the residual: on the old branch friction
    // is bounded below by the threshold, so a sub-threshold drive leaves
    // no root once the old velocity is small enough. The plain witness
    // (an iterate that went through zero) is kept for the network Newton,
    // whose unknown really can change sign.
    if (u * vMOld_ <= 0.0) return true;
    const double r0 = restResidualPa(dt, dpDrive);
    return vMOld_ > 0 ? r0 >= 0.0 : r0 <= 0.0;
}

// ---- 5.736 (TFVALVE): the concentrated pipe valve -------------------------

void TwoFluidPipe::noteStep(double dt)
{
    stepDt_ = dt;
    // price the K the step runs under: the interval midpoint, the same
    // rule applySchedule uses for the inlet rate points. The network
    // Newton evaluates the residual BEFORE the pipes march, so the
    // network's step() calls this again before solveNetwork -- idempotent.
    valveKThis_ = cfg_.valve.on ? valveKValue(t_ + 0.5 * dt) : 0.0;
    if (!cfg_.valve.on || !cfg_.valve.journal) return;
    const double tEval = t_ + 0.5 * dt;
    int ph = 0;
    const char* ps = "open";
    if (cfg_.valve.eventsOn)
    {
        // table phase: the sign of the segment slope at tEval; the flat
        // hold segments (and the leading/trailing hold) are "hold"
        const std::vector<double>& ts = cfg_.valve.eventT;
        const std::size_t hi = static_cast<std::size_t>(
            std::upper_bound(ts.begin(), ts.end(), tEval) - ts.begin());
        const std::size_t lo = hi > 0 ? hi - 1 : 0;
        const double d =
            (lo + 1 < ts.size() && ts[lo + 1] > ts[lo])
                ? (cfg_.valve.eventK[lo + 1] - cfg_.valve.eventK[lo])
                : 0.0;
        ph = d < 0 ? 1 : (d > 0 ? 3 : 4);
        ps = d < 0 ? "rampClose" : (d > 0 ? "rampOpen" : "hold");
    }
    else
    {
        ps = valvePhaseOf(tEval);
        ph = ps == std::string("open")     ? 0
             : ps == std::string("rampClose") ? 1
             : ps == std::string("closed")    ? 2
                                              : 3;
    }
    if (ph != valvePhaseLast_)
    {
        TwoFluidValveRecord r;
        r.pipe = cfg_.pipes.empty() ? std::string("pipe")
                                    : cfg_.pipes[0].name;
        r.phase = ps;
        r.t = tEval;
        r.kv = valveKThis_;
        valveJournal_.push_back(r);
        valvePhaseLast_ = ph;
    }
}

double TwoFluidPipe::valveKValue(double t) const
{
    const TwoFluidValve& v = cfg_.valve;
    return v.eventsOn ? eventTableAt(v.eventT, v.eventK, t)
                      : valveKAt(0.0, v.closedK, v.closeStart, v.closeEnd,
                                 v.openStart, v.openEnd, t);
}

const char* TwoFluidPipe::valvePhaseOf(double t) const
{
    const TwoFluidValve& v = cfg_.valve;
    if (v.closeStart < 0 || t < v.closeStart) return "open";
    if (t < v.closeEnd) return "rampClose";
    if (v.openStart < 0 || t < v.openStart) return "closed";
    if (t < v.openEnd) return "rampOpen";
    return "open";
}

double TwoFluidPipe::mixtureDensity() const
{
    double rhoBar = 0;
    for (int i = 0; i < n_; ++i) rhoBar += mixtureRhoCell(i);
    return n_ > 0 ? rhoBar / n_ : 0.0;
}

double TwoFluidPipe::momentumScale(double dt) const
{
    double rhoBar = 0;
    for (int i = 0; i < n_; ++i) rhoBar += mixtureRhoCell(i);
    rhoBar /= n_;
    double gravSum = 0;
    for (int i = 0; i < n_; ++i)
        gravSum += mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
    return rhoBar * length_ * (std::abs(vMOld_) + 1.0) / dt
         + std::abs(gravSum) + 1.0;
}

double TwoFluidPipe::momentumResidual(double dt, double u,
                                      double dpDrive) const
{
    // implicit Euler on the mixture momentum with the holdup frozen at
    // the old time level; the dynamic closure adds the lagged slip
    // inertia alpha alpha_g (rhoG - rhoL) ds/dt of the two phase
    // momenta (it vanishes at steady state). vM is a velocity, so the
    // inertia of the column is its mass per unit area rho_m L (not
    // divided by the area - that would be the volumetric-flow-rate form)
    double rhoBar = 0;
    for (int i = 0; i < n_; ++i) rhoBar += mixtureRhoCell(i);
    rhoBar /= n_;
    const double inertia = rhoBar * length_;
    double gravSum = 0;
    double slipInertia = 0;
    for (int i = 0; i < n_; ++i)
    {
        gravSum += mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
        slipInertia += alpha_[i] * (1.0 - alpha_[i])
                     * (cellGasDensity(i) - zoneLiquidRhoAt(i)) * sDotOld_[i]
                     * dxs_[i];
    }
    double fr = 0;
    if (u == 0.0 && staticYieldOn())
    {
        // 5.77: the u -> 0 limit of the yielded wall law is the SIGNED
        // distributed threshold, not zero -- the same convention 5.49's
        // frictionDp(q = 0, drive) uses. The held row replaces this
        // equation altogether, so the value only feeds Newton's stencil
        // at the rest point. With zero declaration the branch is not
        // entered and the old fr = 0 stands bit for bit.
        fr = std::copysign(yieldThresholdPa(), dpDrive - gravSum);
    }
    else
    {
        for (int i = 0; i < n_; ++i)
            fr += (u >= 0 ? cellFriction(i, u) : -cellFriction(i, u));
    }
    double res = inertia * (u - vMOld_) / dt - slipInertia + fr + gravSum
               - dpDrive;
    // 5.736 (TFVALVE): the concentrated form loss K(t) * rho * |u| * u / 2
    // (q = A u, the same account the network transient charges as
    // kv * rho * |q| * q / (2 A^2)), evaluated on the step's interval
    // midpoint like applySchedule. K is 0 outside every ramp, so an
    // undeclared valve leaves the residual bit for bit; the K term is
    // monotone in u, so it cannot break the Newton's monotone guard.
    if (cfg_.valve.on && valveKThis_ != 0.0)
        res += valveKThis_ * rhoBar * std::abs(u) * u / 2.0;
    // 5.551 (FEEDSRC): the distributed feed momentum enters as an extra
    // driving pressure (same sign convention as dpDrive), evaluated from the
    // declared feed rates and velocities (state independent).
    if (cfg_.distFeedOn && feedMomentumSource_ != 0.0)
        res -= feedMomentumSource_;
    return res;
}

void TwoFluidPipe::momentumSolve(double dt)
{
    const TwoFluidBoundary& in = cfg_.inlet;
    const TwoFluidBoundary& out = cfg_.outlet;

    // 5.227: a standing bridging plug beats the pump - the line is held at
    // rest (vM = 0) for every step the bridge stands, whatever the boundary
    // type. Undeclared (or unbridged) this branch is not even entered.
    if (cfg_.blockageOn && blocked_)
    {
        clearStaticHold();
        vM_ = 0.0;
        return;
    }

    if (in.type == TwoFluidBoundary::Type::phaseRates)
    {
        // a rate boundary imposes the velocity: no static wall to ask
        clearStaticHold();
        vM_ = in.vsl + in.vsg;
        return;
    }
    if (in.type == TwoFluidBoundary::Type::sealed)
    {
        // sealed both ends: the mixture volume flux vanishes identically
        clearStaticHold();
        vM_ = 0.0;
        return;
    }

    const double dpDrive = in.pressure - out.pressure;
    // 5.551 (FEEDSRC): the distributed feed momentum adds to the driving
    // pressure seen by the static-hold latch, the crossing witness and the
    // Newton scale; momentumResidual subtracts the same source term. Without
    // a declared feed momentum source drive == dpDrive bit for bit.
    double feedDrive = 0.0;
    if (cfg_.distFeedOn) feedDrive = feedMomentumSource_;
    const double drive = dpDrive + feedDrive;
    // 5.77: latch the held set once from the step's starting state. The
    // held row is `u = 0`, NOT an inversion of the moving-wall law: at
    // u -> 0+ that law tends to the threshold from above, so a
    // sub-threshold drive would otherwise be answered by an equal reverse
    // flow (the exact error 5.49 refused in the lumped row).
    latchStaticHold(drive);
    if (held_)
    {
        vM_ = 0.0;
        return;
    }
    // 5.77: if the moving branch has no root left, stop BEFORE asking a
    // Newton whose central difference would straddle the threshold jump
    // (5.49's frictionSlope note). Otherwise the iterate oscillates just
    // above rest forever instead of parking.
    if (yieldCrossing(dt, vMOld_, drive))
    {
        vM_ = 0.0;
        return;
    }
    auto residual = [&](double u)
    {
        return momentumResidual(dt, u, dpDrive);
    };

    double u = vMOld_;
    const double scale = momentumScale(dt) + std::abs(drive);
    for (int it = 0; it < 60; ++it)
    {
        const double r = residual(u);
        if (std::abs(r) <= 1e-12 * scale) break;
        const double h = std::max(1e-6 * std::max(std::abs(u), 1e-3), 1e-12);
        double slope;
        if (std::abs(u) <= h && staticYieldOn())
        {
            // 5.77: stay on ONE side of rest. The yielded wall law is
            // continuous on each side but jumps across u = 0, so a
            // centred stencil would put the threshold jump itself into
            // the quotient (5.49's frictionSlope note). With the rest
            // value above, this quotient is the true viscous slope.
            const double u2 = u + (u >= 0 ? h : -h);
            slope = (residual(u2) - r) / (u2 - u);
        }
        else
        {
            slope = (residual(u + h) - residual(u - h)) / (2.0 * h);
        }
        if (!(slope > 0))
            cfFatal("twoFluid: non-monotone momentum residual");
        u -= r / slope;
    }
    if (!std::isfinite(u)) cfFatal("twoFluid: momentum solve diverged");
    // 5.77: a moving column whose iterate crossed zero under a
    // sub-threshold drive stops this step; the next step's latch sees
    // vMOld_ == 0 and takes it onto the held branch.
    vM_ = yieldCrossing(dt, u, dpDrive) ? 0.0 : u;
}

// 5.429 (T31): per-cell interfacial drag coefficient C (kg/m4). With no drag law
// it is the constant `interfacialDrag` -- every standing case, bit for bit. With
// `dragLaw schillerNaumann` it becomes the drag on a dispersion of inclusions of
// `dropletDiameter`,
//     C_i = (3/8) C_D(Re) rhoC alphaD / d_b,   Re = rhoC |du| d_b / muC,
//     C_D = 24/Re (1 + 0.15 Re^0.687) for Re < 1000, else the Newtonian plateau
//           0.44,
// so the exchange rises with slip Reynolds number (Stokes-linear at low Re,
// form-quadratic at high) and with the interfacial area concentration (disperse
// volume fraction over droplet size) instead of one calibrated constant. The
// continuous-phase density/viscosity default to the liquid when gas is disperse
// (bubbly) and the gas when liquid is disperse (droplet/mist).
double TwoFluidPipe::interfacialDragC(int i, double absSlip, double alphaGas) const
{
    const TwoFluidClosure& cl = cfg_.closure;
    if (cl.dragLawModel == 0) return cl.interfacialDrag;
    const bool gasDisperse = cl.dragDispersePhase == 0;
    const double rhoC = cl.dragRefDensity > 0.0
        ? cl.dragRefDensity
        : (gasDisperse ? zoneLiquidRhoAt(i) : cellGasDensity(i));
    const double muC = cl.dragRefViscosity > 0.0
        ? cl.dragRefViscosity
        : (gasDisperse ? liquidViscosityAt(i) : gasViscosityAt(i));
    const double alphaD = gasDisperse ? alphaGas : (1.0 - alphaGas);
    const double db = cl.dropletDiameter;
    if (!(rhoC > 0.0) || !(muC > 0.0) || !(db > 0.0) || !(alphaD > 0.0))
        return cl.interfacialDrag; // degenerate: fall to the constant secant, non-zero
    const double re = rhoC * absSlip * db / muC;
    const double cd = (cl.dragLawModel == 1)
        ? (re <= 0.0 ? 0.0
                     : (re < 1000.0 ? 24.0 / re * (1.0 + 0.15 * std::pow(re, 0.687))
                                    : 0.44))
        : 0.44;
    const double c = 0.375 * cd * rhoC * alphaD / db;
    return c > 0.0 ? c : cl.interfacialDrag;
}

namespace
{
// 5.485 (LIVECL): analytic df/dRe of the Churchill (1977) friction factor,
// written on the same intermediates as churchillFriction so the chain rule is
// exact at every branch; the clamp Re >= 1e-12 matches the value routine.
double churchillFrictionDeriv(double reynolds, double relativeRoughness)
{
    const double re = std::max(reynolds, 1e-12);
    const double r7 = std::pow(7.0 / re, 0.9);
    const double a1 = r7 + 0.27 * relativeRoughness;
    if (a1 <= 0) cfFatal("churchillFriction: invalid Re/roughness combination");
    const double c = 2.457 * std::log(1.0 / a1);
    const double a = std::pow(c, 16.0);
    const double b = std::pow(37530.0 / re, 16.0);
    const double da1 = -0.9 * r7 / re;
    const double dc = -2.457 * da1 / a1;
    const double da = 16.0 * std::pow(c, 15.0) * dc;
    const double db = -16.0 * b / re;
    const double g = std::pow(a + b, -1.5);
    const double dg = -1.5 * std::pow(a + b, -2.5) * (da + db);
    const double r8 = std::pow(8.0 / re, 12.0);
    const double s = r8 + g;
    const double ds = -12.0 * r8 / re + dg;
    return (churchillFriction(re, relativeRoughness) / (12.0 * s)) * ds;
}
} // namespace

// 5.485 (LIVECL): the live wall-friction gradient and its slopes. Same law and
// bore/roughness ownership as the frozen secants in assembleImplicitPV and
// sixEquationMomentumSolve (deposit/blockage/wear bore, deposit roughness),
// differentiated exactly:
//     F(u) = f(Re) * 0.5 * rho * u |u| / d,   Re = rho |u| d / mu,
//     dF/du    = 0.5 rho |u| / d * (Re f'(Re) + 2 f(Re)),
//     dF/drho  = 0.5 u |u| / d * (f(Re) + Re f'(Re)),
// with the laminar limit F -> 32 mu u / d^2 and dF/drho -> 0 as u -> 0.
void TwoFluidPipe::phaseFrictionAndSlopes(int i, double rho, double mu,
                                          double u, double& force,
                                          double& dfdu, double& dfdrho) const
{
    force = 0.0;
    dfdu = 0.0;
    dfdrho = 0.0;
    if (!(rho > 0.0) || !(mu > 0.0)) return;
    const bool depositFb = depositFeedbackOn();
    const bool fb = layerFeedbackOn();
    const double d = fb ? dEff_[i] : diameter_;
    const double rr = depositFb ? depositRoughnessM() / d : relrough_[i];
    const double v = std::abs(u);
    if (v == 0.0)
    {
        dfdu = mu > 0.0 ? 32.0 * mu / (d * d) : 0.0;
        return;
    }
    const double re = rho * v * d / mu;
    const double f = churchillFriction(re, rr);
    const double dfdre = churchillFrictionDeriv(re, rr);
    force = f * 0.5 * rho * v * u / d;
    dfdu = 0.5 * rho * v / d * (re * dfdre + 2.0 * f);
    dfdrho = 0.5 * u * v / d * (f + re * dfdre);
}

// 5.485 (LIVECL): interfacial drag coefficient with its slopes, on the same
// law as interfacialDragC (constant, or Schiller-Naumann disperse-inclusion
// with the plateau 0.44): the value routine above stays bit-for-bit and calls
// into the same algebra. rhoGas is the live gas inventory density so the
// liquid-disperse branch prices the continuous-phase density at the iterate
// rather than at the committed state; the derivative w.r.t. the gas share
// combines the disperse-fraction term with the density chain in the caller.
double TwoFluidPipe::interfacialDragSlopes(int i, double absSlip,
                                           double alphaGas, double rhoGas,
                                           double& dCdSlip, double& dCdAlpha,
                                           double& dCdrhoGas) const
{
    dCdSlip = 0.0;
    dCdAlpha = 0.0;
    dCdrhoGas = 0.0;
    const TwoFluidClosure& cl = cfg_.closure;
    if (cl.dragLawModel == 0) return cl.interfacialDrag;
    const bool gasDisperse = cl.dragDispersePhase == 0;
    const bool refRho = cl.dragRefDensity > 0.0;
    const double rhoC = refRho ? cl.dragRefDensity
                               : (gasDisperse ? zoneLiquidRhoAt(i) : rhoGas);
    const double muC = cl.dragRefViscosity > 0.0
        ? cl.dragRefViscosity
        : (gasDisperse ? liquidViscosityAt(i) : gasViscosityAt(i));
    const double alphaD = gasDisperse ? alphaGas : (1.0 - alphaGas);
    const double db = cl.dropletDiameter;
    if (!(rhoC > 0.0) || !(muC > 0.0) || !(db > 0.0) || !(alphaD > 0.0))
        return cl.interfacialDrag;
    const double re = rhoC * absSlip * db / muC;
    double cd = 0.0, dcddre = 0.0;
    if (cl.dragLawModel == 1)
    {
        if (re > 0.0 && re < 1000.0)
        {
            cd = 24.0 / re * (1.0 + 0.15 * std::pow(re, 0.687));
            dcddre = 24.0 * (-1.0 / (re * re)
                             - 0.15 * 0.313 * std::pow(re, -1.313));
        }
        else if (re >= 1000.0)
        {
            cd = 0.44;
        }
    }
    else
    {
        cd = 0.44;
    }
    const double c = 0.375 * cd * rhoC * alphaD / db;
    if (!(c > 0.0)) return cl.interfacialDrag;
    if (absSlip > 0.0)
        dCdSlip = 0.375 * alphaD / db * rhoC * dcddre * re / absSlip;
    const double dCdAlphaD = 0.375 * cd * rhoC / db;
    dCdAlpha = gasDisperse ? dCdAlphaD : -dCdAlphaD;
    if (!gasDisperse && !refRho)
        dCdrhoGas = 0.375 * alphaD / db * (cd + dcddre * re);
    return c;
}

void TwoFluidPipe::slipStep(double dt)
{
    // 5.546 (PTHMOM): the phaseThermal wall boiling/condensation mass flux
    // (phaseGain_, the previous step's gam) carries the donor phase's
    // momentum into the slip row. Undeclared / false keeps ptMom false and
    // every expression below on its pre-5.546 path byte for byte.
    const bool ptMom = cfg_.thermalOn && cfg_.thermal.phaseThermalOn
                    && cfg_.thermal.phaseThermalMomentum
                    && static_cast<int>(phaseGain_.size()) == n_;
    if (cfg_.closure.model == 3)
    {
        // full gas momentum per section (the distributed pressure momentum
        // form): alpha_g rhoG dx dvG/dt = alpha_g dp (the gas share of the
        // mixture row, whose alpha_g fr part cancels the proportional gas
        // wall split) - alpha_g rhoG g sinT dx - sigma dx. Substituting
        // vG = vM + alpha s and expanding the material acceleration
        // dvG/dt = aM + alpha ds/dt + vG dvG/dx gives
        //   ds/dt = [(rho_m - rhoG)(g sinT + aM) - rhoG vG dvG/dx
        //            - sigma/alpha_g]/(alpha rhoG)
        // with sigma = C s|s| semi-implicit through the origin secant. At
        // a uniform steady state the convective term vanishes identically
        // (steady fluxes are uniform, so rhoG and vG are), leaving the
        // terminal slip s* = sign(R) sqrt(alpha_g |R| / C) with
        // R = (rho_m - rhoG)(g sinT + aM). Buoyancy, the mixture
        // acceleration and the gas convection drive the slip; wall
        // friction rides the pressure.
        const double aM = (vM_ - vMOld_) / dt;
        std::vector<double> old = slip_;
        for (int i = 0; i < n_; ++i)
        {
            const double a = alpha_[i];
            const double ag = 1.0 - a;
            if (a <= 1e-12 || ag <= 1e-12)
            {
                // single-phase cell: no interface, no drag, no slip
                slip_[i] = 0.0;
                sDotOld_[i] = -old[i] / dt;
                continue;
            }
            // per-section gas density: with the EOS the drive and the drag
            // denominator are section-local
            const double rhoG = cellGasDensity(i);
            // gas convective acceleration vG dvG/dx: forward difference
            // along the flow (vM cancels in the difference), zero gradient
            // at the outlet face - the same face convention as the outlet
            // fluxes
            double conv = 0.0;
            if (i + 1 < n_)
            {
                const double vGi = vM_ + a * old[i];
                const double vGj = vM_ + alpha_[i + 1] * old[i + 1];
                conv = vGi * (vGj - vGi) / dxs_[i];
            }
            const double r = (mixtureRhoCell(i) - rhoG)
                           * (kGravity * sinT_[i] + aM)
                           - rhoG * conv;
            double rate = interfacialDragC(i, std::abs(old[i]), ag)
                        * std::abs(old[i]) / (ag * a * rhoG);
            // 5.546 (PTHMOM): the wall phase-change source in the vM-fixed
            // full gas-momentum arm. Evaporation (gam > 0) delivers liquid
            // momentum to the gas, condensation (gam < 0) gas momentum to
            // the liquid; the receiving phase's acceleration rewrites on the
            // slip (vG = vM + a s, vL = vM - ag s) as the damping
            // |gam|/(dx a ag rho_recv) in the origin-secant denominator.
            const double gam = ptMom ? phaseGain_[i] : 0.0;
            if (gam != 0.0)
            {
                const double rhoRecv = gam > 0.0 ? rhoG
                                                 : compositionLiquidDensity(i);
                rate += std::abs(gam) / (dxs_[i] * a * ag * rhoRecv);
            }
            slip_[i] = (old[i] / dt + r / (a * rhoG))
                     / (1.0 / dt + rate);
            sDotOld_[i] = (slip_[i] - old[i]) / dt;
        }
        return;
    }
    if (cfg_.closure.model != 2) return;

    // reduced two-momentum slip ODE per section (holdup frozen):
    //   K_s ds/dt = (1/rhoG - 1/rhoL)(rho_m du/dt + loss/dx) - D sigma,
    // sigma = C s |s| the interfacial drag. The drag is semi-implicit as
    // the secant through the origin, which is unconditionally stable and
    // lands exactly on the terminal slip s* = sign(R) sqrt(|R|/(C D)).
    const double aM = (vM_ - vMOld_) / dt;
    std::vector<double> old = slip_;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double ag = 1.0 - a;
        if (a <= 1e-12 || ag <= 1e-12)
        {
            // single-phase cell: no interface, no drag, no slip
            slip_[i] = 0.0;
            sDotOld_[i] = -old[i] / dt;
            continue;
        }
        // per-section gas density: with the EOS the slip inertia factor,
        // drive and drag denominator are section-local
        const double rhoG = cellGasDensity(i);
        const double rhoLiq = compositionLiquidDensity(i);
        const double invRhoDiff = 1.0 / rhoG - 1.0 / rhoLiq;
        const double drho = rhoG - rhoLiq;
        const double ks = 1.0 + a * ag * drho * drho / (rhoLiq * rhoG);
        const double loss = (vM_ >= 0 ? cellFriction(i, vM_)
                                      : -cellFriction(i, vM_))
                          + mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
        const double drive = invRhoDiff
                           * (mixtureRhoCell(i) * aM + loss / dxs_[i]);
        const double d = 1.0 / (rhoLiq * a) + 1.0 / (rhoG * ag);
        double rate = interfacialDragC(i, std::abs(old[i]), ag)
                    * std::abs(old[i]) * d / ks;
        // 5.546 (PTHMOM): the wall phase-change source in the reduced
        // two-momentum slip ODE. Evaporation (gam > 0) carries liquid
        // momentum into the gas (receiving mass ag rhoG), condensation
        // (gam < 0) gas momentum into the liquid (receiving mass a rhoL);
        // the recipient acceleration -|gam| s/(dx m_recv) enters the
        // implicit slip row as the damping |gam|/(dx m_recv), leaving the
        // mixture momentum row untouched (the two phase sources cancel).
        const double gam = ptMom ? phaseGain_[i] : 0.0;
        if (gam != 0.0)
        {
            const double mRecv = gam > 0.0 ? ag * rhoG : a * rhoLiq;
            rate += std::abs(gam) / (dxs_[i] * mRecv);
        }
        slip_[i] = (old[i] / dt + drive / ks) / (1.0 / dt + rate);
        sDotOld_[i] = (slip_[i] - old[i]) / dt;
    }
}

// 5.402: one implicit-Euler step of the oil/water slip sW = vW - vO, the reduced
// two-momentum form of the gas/liquid slip applied to the two liquids (the
// shared dp/dx eliminated, so no new pressure row is introduced):
//   K_W dsW/dt = (1/rhoW - 1/rhoO)(rho_m du/dt + loss/dx) - D_W C_W sW|sW|
// with alpha_o = alpha(1 - fw), alpha_w = alpha fw,
//   D_W = 1/(rhoO alpha_o) + 1/(rhoW alpha_w),
//   K_W = 1 + alpha_o alpha_w (rhoW - rhoO)^2 / (rhoO rhoW alpha^2).
// The drag is the same origin secant as slipStep: unconditionally stable, and it
// lands on the terminal slip sW* = sign(R) sqrt(|R| / (C_W D_W)). A cell holding
// only one of the two liquids has no oil/water interface, so its slip is reset
// rather than left to a division by zero.
void TwoFluidPipe::waterSlipStep(double dt)
{
    if (!cfg_.waterPhaseOn) return;
    const double rhoW = cfg_.waterPhase.rhoWater;
    const double aM = (vM_ - vMOld_) / dt;
    std::vector<double> old = waterSlip_;
    for (int i = 0; i < n_; ++i)
    {
        // 5.552 (ZONEPVT): the oil density is the zone table rhoL at the cell
        // pressure inside a tabulated zone, the declared fluid.rhoL elsewhere
        const double rhoO = zoneLiquidRhoAt(i);
        const double a = alpha_[i];
        const double fw = std::min(std::max(water_[i], 0.0), 1.0);
        const double ao = a * (1.0 - fw);
        const double aw = a * fw;
        if (ao <= 1e-12 || aw <= 1e-12)
        {
            waterSlip_[i] = 0.0;
            continue;
        }
        const double drho = rhoW - rhoO;
        const double kw = 1.0 + (ao * aw / (a * a)) * drho * drho / (rhoO * rhoW);
        const double loss = (vM_ >= 0 ? cellFriction(i, vM_)
                                      : -cellFriction(i, vM_))
                          + mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
        const double drive = (1.0 / rhoW - 1.0 / rhoO)
                           * (mixtureRhoCell(i) * aM + loss / dxs_[i]);
        const double d = 1.0 / (rhoO * ao) + 1.0 / (rhoW * aw);
        const double rate = cfg_.waterPhase.interfacialDrag * std::abs(old[i])
                          * d / kw;
        waterSlip_[i] = (old[i] / dt + drive / kw) / (1.0 / dt + rate);
    }
}

// 5.532 (WATMOMP): independent water-phase momentum. Opt-in replacement for
// the reduced oil/water slip ODE above: the water phase carries its own
// velocity state vW (waterVel_) and marches its own implicit-Euler momentum
// row per section,
//   rhoW dvW/dt = -dp/dx - rhoW g sinT - rW(vW) + (C_W |sW| / aw)(vO - vW)
// with the oil velocity fixed by the mixture volume constraint
//   a vL = aw vW + ao vO  =>  vO - vW = (a/ao)(vL - vW),
// the local driving pressure gradient -dp/dx taken from the same mixture
// momentum balance the reduced split used (R = mixtureRhoCell * aM +
// (fr + grav dx)/dx, whose arc sum is dpDrive at convergence), the water wall
// resistance rW the signed Churchill gradient priced on the water's own old
// velocity, the declared muWater and the same bore/roughness ownership
// cellFriction uses, and the oil/water drag linearised through the origin
// secant C_W |sW_old| so it is unconditionally stable (the same secant the
// closure slip row has always used). Substituting vO - vW through the volume
// constraint leaves the scalar implicit row
//   (rhoW/dt + K) vW_new = (rhoW/dt) vW_old + R - rhoW g sinT - rW + K vL,
//   K = C_W |sW_old| (a/ao) / aw.
// The oil keeps the closure liquid velocity vL minus the water share, so the
// split re-weights to the closure flux exactly, and waterSlip_ is set to the
// update's vW - vO for the transport split / face-flux machinery. A cell with
// only one of the two liquids has no oil/water interface: its water rides the
// liquid velocity and its slip is zero.
void TwoFluidPipe::waterMomentumStep(double dt)
{
    if (!(cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum)) return;
    const double rhoW = cfg_.waterPhase.rhoWater;
    const double muW = cfg_.waterPhase.muWater;
    const double C = cfg_.waterPhase.interfacialDrag;
    const double aM = (vM_ - vMOld_) / dt;
    const bool depositFb = depositFeedbackOn();
    const bool fb = layerFeedbackOn();
    waterMomVmOld_ = vMOld_;
    waterMomVmNew_ = vM_;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double fw = std::min(std::max(water_[i], 0.0), 1.0);
        const double aw = a * fw;
        const double ao = a - aw;
        const double vL = a > 1e-12
                        ? liquidFlux(a, slipClosure() ? slip_[i] : 0.0, i) / a
                        : vM_;
        waterMomL_[i] = vL;
        if (aw <= 1e-12 || ao <= 1e-12)
        {
            waterVel_[i] = vL;
            waterSlip_[i] = 0.0;
            waterMomP_[i] = 0.0;
            waterMomF_[i] = 0.0;
            continue;
        }
        const double loss = (vM_ >= 0 ? cellFriction(i, vM_)
                                      : -cellFriction(i, vM_))
                          + mixtureRhoCell(i) * kGravity * sinT_[i] * dxs_[i];
        const double R = mixtureRhoCell(i) * aM + loss / dxs_[i];
        const double d = fb ? dEff_[i] : diameter_;
        const double rr = depositFb ? depositRoughnessM() / d : relrough_[i];
        const double vwOld = waterVel_[i];
        const double vabs = std::abs(vwOld);
        double rW = 0.0;
        if (vabs > 0.0)
            rW = churchillFriction(rhoW * vabs * d / muW, rr)
               * 0.5 * rhoW * vabs * vwOld / d;
        const double sOld = waterSlip_[i];
        const double K = C * std::abs(sOld) * (a / ao) / aw;
        const double m = rhoW / dt;
        const double rhs = m * vwOld + R - rhoW * kGravity * sinT_[i] - rW
                         + K * vL;
        const double vwNew = rhs / (m + K);
        waterVel_[i] = vwNew;
        const double vO = (a * vL - aw * vwNew) / ao;
        waterSlip_[i] = vwNew - vO;
        waterMomP_[i] = R;
        waterMomF_[i] = rW;
    }
}

// 5.229 (H1b): one implicit-Euler step of the DISTRIBUTED two-phase momentum
// rows that replace the lumped mixture row when sixEquation{} is declared.
// Per cell i (holdup and EOS density frozen at the old time level):
//   ag rhoG duG/dt = -ag dp/dx - ag rhoG g sinT - ag rG - K (uG - uL)
//   a  rhoL duL/dt = -a  dp/dx - a  rhoL g sinT - a  rL  + K (uG - uL)
// with the cell-centred pressure gradient taken from the section's own EOS
// pressures (face pressures are the neighbour averages; a boundary face
// carries the adjacent cell's pressure, so the imposed end level adds no
// spurious gradient), and the SIGNED per-phase wall resistance r_k =
// churchillFriction(Re_k, rr) 0.5 rho_k u_k |u_k| / d lagged at the old
// phase velocity - the same Churchill law and the same d/rr ownership as
// cellFriction, priced on each phase's own Reynolds number with the liquid
// share read through liquidViscosityAt (exactly muL when emulsion is off).
// The interfacial drag is the dynamic closure's own pricing K = C|uG-uL|
// linearised semi-implicit through the origin secant (unconditionally
// stable, the same identity the closure slip row has always used). The 2x2
// solve is exact; a single-phase cell carries no interface (K = 0) and
// marches its surviving row, the absent phase riding along - the exact
// limit of the general solve as the vanished phase's mass goes to zero.
// The slip state and its lagged rate ride the phase difference, and the
// mixture velocity the transport reads is the arc-weighted mass-weighted
// average of the phase velocities (a uniform phase field reads back that
// field exactly).
void TwoFluidPipe::sixEquationMomentumSolve(double dt)
{
    const std::vector<double> p = cellPressure();
    std::vector<double> oldG = uG_, oldL = uL_;
    // 5.522 (SIXEQCONV): upwind conservative flux gradient of u^2/2 per
    // phase. F = u_donor^2/2 with the donor chosen by the sign of the
    // face-mean velocity and zero-gradient end ghosts, so a uniform phase
    // velocity convects nothing; the cell acceleration u du/dx enters the
    // momentum rows as -conv with the pressure gradient, gravity, friction
    // and drag. Undeclared, the arrays stay empty and every expression below
    // keeps its pre-5.522 form verbatim.
    const bool convOn = cfg_.sixEquation.convection;
    const int tvdLim = cfg_.sixEquation.limiter;
    std::vector<double> convG, convL;
    if (convOn)
    {
        auto flux = [](double ul, double ur) -> double
        {
            return 0.5 * (ul + ur) >= 0.0 ? 0.5 * ul * ul : 0.5 * ur * ur;
        };
        auto grad = [&](const std::vector<double>& u)
        {
            std::vector<double> g(n_, 0.0);
            if (tvdLim <= 0)
            {
                for (int i = 0; i < n_; ++i)
                {
                    const double fl = i == 0 ? 0.5 * u[0] * u[0]
                                             : flux(u[i - 1], u[i]);
                    const double fr = i == n_ - 1 ? 0.5 * u[n_ - 1] * u[n_ - 1]
                                                  : flux(u[i], u[i + 1]);
                    g[i] = (fr - fl) / dxs_[i];
                }
                return g;
            }
            // 5.543 (P0-1): MUSCL/TVD face reconstruction of the phase
            // velocity before the upwind u^2/2 flux. Interior faces take the
            // limited extrapolated state from the upwind side (the sign of
            // the face-mean of the two reconstructed states selects the
            // donor). 5.547: the boundary cells take the linear-extrapolation
            // ghost (2 q_0 - q_1 / 2 q_{n-1} - q_{n-2}) as their outer
            // neighbour, so their limited slope is the one-sided difference
            // and the boundary faces use the extrapolated face velocity
            // 0.5 (u[0] - 0.5 s_0)^2 / 0.5 (u[n-1] + 0.5 s_{n-1})^2.
            std::vector<double> slope(n_, 0.0);
            for (int i = 0; i < n_; ++i)
            {
                const double ul = i == 0
                    ? (n_ > 1 ? 2.0 * u[0] - u[1] : u[0]) : u[i - 1];
                const double ur = i == n_ - 1
                    ? (n_ > 1 ? 2.0 * u[n_ - 1] - u[n_ - 2] : u[n_ - 1])
                    : u[i + 1];
                slope[i] = tvdLimitedSlope(tvdLim, ul, u[i], ur);
            }
            auto faceFlux = [&](int j) -> double
            {
                if (j == 0)
                {
                    const double v0 = u[0] - 0.5 * slope[0];
                    return 0.5 * v0 * v0;
                }
                if (j == n_)
                {
                    const double vn = u[n_ - 1] + 0.5 * slope[n_ - 1];
                    return 0.5 * vn * vn;
                }
                const double uL = u[j - 1] + 0.5 * slope[j - 1];
                const double uR = u[j] - 0.5 * slope[j];
                const double donor = 0.5 * (uL + uR) >= 0.0 ? uL : uR;
                return 0.5 * donor * donor;
            };
            for (int i = 0; i < n_; ++i)
                g[i] = (faceFlux(i + 1) - faceFlux(i)) / dxs_[i];
            return g;
        };
        convG = grad(oldG);
        convL = grad(oldL);
    }
    // 5.545 (INTERMOM, P0-1): cross-phase momentum flux on the explicit
    // arm. The interphase mass transfer carries the donor phase's momentum:
    // evaporation (Gamma > 0) moves liquid momentum into the gas at the old
    // liquid velocity, condensation (Gamma < 0) moves gas momentum into the
    // liquid at the old gas velocity. The source is priced at the old-time
    // state (the same Gamma formula the massTransfer step relaxes) and
    // enters the 2x2 right-hand side as bG += Gamma uD, bL -= Gamma uD -
    // equal and opposite, so the mixture momentum is untouched. Degenerate
    // cells have no interface and carry no exchange.
    const bool mtMomExp = cfg_.sixEquation.interphaseMomentum
                       && cfg_.massTransferOn && !cfg_.massTransferImplicit;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double ag = 1.0 - a;
        const double rhoG = cellGasDensity(i);
        const double rhoL = compositionLiquidDensity(i);
        const double pFaceL = i == 0 ? p[0] : 0.5 * (p[i - 1] + p[i]);
        const double pFaceR = i == n_ - 1 ? p[n_ - 1]
                                          : 0.5 * (p[i] + p[i + 1]);
        const double dpdx = (pFaceR - pFaceL) / dxs_[i];
        // the same bore and roughness ownership cellFriction uses (5.98 /
        // 5.227 / 5.228): a deposit, blockage or wear layer moves the wall
        const bool depositFb = depositFeedbackOn();
        const bool fb = layerFeedbackOn();
        const double d = fb ? dEff_[i] : diameter_;
        const double rr = depositFb ? depositRoughnessM() / d
                                    : relrough_[i];
        // signed resistance gradient (Pa/m), odd in the phase velocity
        auto phaseFriction = [&](double rho, double mu, double u)
        {
            const double v = std::abs(u);
            if (v == 0) return 0.0;
            const double re = rho * v * d / mu;
            return churchillFriction(re, rr) * 0.5 * rho * v * u / d;
        };
        const double rG = phaseFriction(rhoG, gasViscosityAt(i), oldG[i]);
        const double rL = phaseFriction(rhoL, liquidViscosityAt(i), oldL[i]);
        const double grav = kGravity * sinT_[i];
        const double accG = convOn ? convG[i] : 0.0;
        const double accL = convOn ? convL[i] : 0.0;
        if (a <= 1e-12)
        {
            // gas-only cell: no interface, the gas marches its own row and
            // the absent liquid rides along (the K -> general-solve limit)
            uG_[i] = convOn
                ? oldG[i] + dt * (-dpdx - rhoG * grav - rG - rhoG * accG)
                               / rhoG
                : oldG[i] + dt * (-dpdx - rhoG * grav - rG) / rhoG;
            uL_[i] = uG_[i];
        }
        else if (ag <= 1e-12)
        {
            uL_[i] = convOn
                ? oldL[i] + dt * (-dpdx - rhoL * grav - rL - rhoL * accL)
                               / rhoL
                : oldL[i] + dt * (-dpdx - rhoL * grav - rL) / rhoL;
            uG_[i] = uL_[i];
        }
        else
        {
            const double mG = ag * rhoG / dt;
            const double mL = a * rhoL / dt;
            const double K = interfacialDragC(i, std::abs(oldG[i] - oldL[i]), ag)
                           * std::abs(oldG[i] - oldL[i]);
            double bG = mG * oldG[i] - ag * (dpdx + rhoG * grav + rG);
            double bL = mL * oldL[i] - a * (dpdx + rhoL * grav + rL);
            if (convOn)
            {
                bG -= ag * rhoG * accG;
                bL -= a * rhoL * accL;
            }
            if (mtMomExp)
            {
                const double m = gasMass_[i];
                const double gamma
                    = (compWV_[i] * (m + rhoL * a * dxs_[i]) - m)
                      / cfg_.massTransferTau;
                const double uD = gamma > 0.0 ? oldL[i] : oldG[i];
                bG += gamma * uD;
                bL -= gamma * uD;
            }
            const double det = mG * mL + K * (mG + mL);
            uG_[i] = ((mL + K) * bG + K * bL) / det;
            uL_[i] = (K * bG + (mG + K) * bL) / det;
        }
        const double sNew = uG_[i] - uL_[i];
        sDotOld_[i] = (sNew - slip_[i]) / dt;
        slip_[i] = sNew;
    }
    vM_ = mixtureVelocityFromPhases();
}

// 5.229 (H1b): the mixture velocity the transport reads, as the arc-weighted
// mass-weighted average of the phase velocities (total phase momentum per
// unit area over total phase mass per unit area along the chain). A uniform
// phase field reads back that field; a uniform mixture velocity with equal
// phase velocities reads back itself.
double TwoFluidPipe::mixtureVelocityFromPhases() const
{
    double mom = 0, mass = 0;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double ag = 1.0 - a;
        const double rhoG = cellGasDensity(i);
        const double rhoL = compositionLiquidDensity(i);
        mom += (ag * rhoG * uG_[i] + a * rhoL * uL_[i]) * dxs_[i];
        mass += (ag * rhoG + a * rhoL) * dxs_[i];
    }
    return mass > 0 ? mom / mass : 0.0;
}

// 5.433 (T35 increment A): the fully-implicit main pressure-velocity
// (-holdup-mass) system. One block row per cell for the four unknowns
// X_i = [uG, uL, alpha, gasMass]_i, the implicit-Euler form of exactly the
// physics sixEquationMomentumSolve + transportStep perform explicitly:
//   R1: (m/dx)(uG-uG0) + dt[ ag dpdx + (m/dx) g sinT + ag cG uG + K(uG-uL)]
//   R2: (a rhoL)(uL-uL0) + dt[ a dpdx + a rhoL g sinT + a cL uL + K(uL-uG)]
//   R3: alpha - alpha0 + (dt/dx)(F_{i+1/2} - F_{i-1/2})
//   R4: m - m0 + dt(GM_{i+1/2} - GM_{i-1/2})
// The pressure stays the OLD-time ideal-gas closure (the task's premise):
// dpdx is a known per-step forcing from pLag(Xold) through the same face
// template as the explicit row (face = neighbour average, boundary face =
// adjacent cell). Pricing it with the new p would inject the acoustic
// stiffness dt*c/dx into the Newton system and re-impose the acoustic CFL
// the implicit arm is meant to lift (measured: the coarse arm diverges).
// The implicit coupling is the velocity responding to that gradient and the
// holdup / gas-mass transport riding the NEW velocity - one block-
// tridiagonal solve (this is what solveBlockTridiagonal was landed for).
// The nonlinear coefficients that make the explicit flux non-smooth - the
// Godunov BRANCH of the quadratic drift flux, the upwind SIDE of the gas
// mass flux, the mixture velocity (a global mass-weighted chain average,
// keeping it out of the linearisation preserves strict tridiagonality), the
// face slip, the drag K and the friction secants cG/cL - are all FROZEN at
// Xc (the previous Newton iterate); the residual is then smooth in the
// unknowns and the analytic J below is its exact derivative at Xc == X.
// This is the quasi-Newton (frozen-coefficient) form the increment-3 probe
// showed the naive implicit-alpha lacks; with the LF flux there is no
// branch to flip inside a residual at all, and the driver starts COLD from
// Xold (the warm-up's overshoot at CFL > 1 is a worse basin, measured).
// Degenerate cells carry the exact limits of the explicit rows: no liquid
// (alpha <= 1e-12 at Xc) replaces R2 by uL - uG = 0; no gas replaces R1 by
// uG - uL = 0 and R4 by mG = 0 (the sealed-gas limit of the explicit
// guard). The gas share is regularised at 1e-8 inside this path only (the
// explicit 1e-12 thresholds stay verbatim); the inertia mass carries a
// 1e-12*rhoG*dx floor so a dry cell keeps a nonsingular momentum row.
void TwoFluidPipe::assembleImplicitPV(double dt,
                                      const std::vector<double>& X,
                                      const std::vector<double>& Xold,
                                      const std::vector<double>& Xc,
                                      std::vector<double>& R,
                                      BlockTridiagonal& J,
                                      std::vector<double>& dvR,
                                      std::vector<double>& dvX,
                                      bool saddle,
                                      bool live) const
{
    const TwoFluidFluid& f = cfg_.fluid;
    const int n = n_;
    R.assign(4 * n, 0.0);
    J = BlockTridiagonal(n, 4);
    J.setZero();

    static constexpr double kAgFloor = 1e-8;   // implicit-path gas-share floor
    static constexpr double kDegFloor = 1e-12; // explicit-path degeneracy floor
    const double mFloor = 1e-12 * f.rhoG;      // per-unit-area inertia floor

    // ---- per-cell state at the new iterate X (regularised) ----
    std::vector<double> aX(n), agX(n), mX(n), rhoX(n);
    for (int i = 0; i < n; ++i)
    {
        aX[i] = X[4 * i + 2];
        mX[i] = X[4 * i + 3];
        agX[i] = std::max(1.0 - aX[i], kAgFloor);
        rhoX[i] = mX[i] / (agX[i] * dxs_[i]);
    }

    // 5.523 (SIXEQCONVC): phase self-advection in the implicit block rows.
    // The same upwind conservative flux gradient of u^2/2 the explicit arm
    // uses (5.522), with the donor side FROZEN at Xc (its upwind branch is
    // held at the old iterate exactly as the holdup/gas-mass flux branches):
    // the flux value is 0.5 u_donor(X)^2 so the residual is smooth in X and
    // dl/ds/dr are its exact derivatives w.r.t. u_{i-1}, u_i, u_{i+1}
    // (zero-gradient end ghosts keep a uniform phase velocity convecting
    // nothing). Undeclared, the arrays stay empty and every row below keeps
    // its pre-5.523 form verbatim.
    const bool convOn = cfg_.sixEquation.convection;
    // 5.544 (P0-1): the TVD limiter on the implicitPV arm. The limited slopes
    // are reconstructed from the lagged coefficient state Xc = Xold (the same
    // old-time lag every upwind/LF branch of the block-Newton scheme already
    // carries) and enter the residual as constant face offsets, so every row
    // stays smooth in X and the analytic Jacobian is its exact derivative
    // w.r.t. X. The new-time cell values still ride the reconstructed faces
    // (face = X_cell +- 0.5*slope(Xc)), so the high-order face states are
    // consistent with the implicit update. tvdLim == 0 keeps every line below
    // on its pre-5.544 path byte for byte.
    const int tvdLim = cfg_.sixEquation.limiter;
    const std::vector<double>& Xrec = Xc;
    std::vector<double> recG, recL, recA, slG, slL, slA;
    if (tvdLim > 0)
    {
        recG.resize(n);
        recL.resize(n);
        recA.resize(n);
        for (int i = 0; i < n; ++i)
        {
            recG[i] = Xrec[4 * i + 0];
            recL[i] = Xrec[4 * i + 1];
            recA[i] = Xrec[4 * i + 2];
        }
        auto slopesOf = [&](const std::vector<double>& q)
        {
            std::vector<double> sl(n, 0.0);
            for (int i = 0; i < n; ++i)
            {
                // 5.547: linear-extrapolation ghost at the boundary cells
                // (r == 1 -> phi(1) == 1 for every limiter, i.e. the
                // one-sided cell difference) so the boundary faces reconstruct
                // like the interior ones instead of collapsing to cell values.
                const double qL = i == 0
                    ? (n > 1 ? 2.0 * q[0] - q[1] : q[0]) : q[i - 1];
                const double qR = i == n - 1
                    ? (n > 1 ? 2.0 * q[n - 1] - q[n - 2] : q[n - 1])
                    : q[i + 1];
                sl[i] = tvdLimitedSlope(tvdLim, qL, q[i], qR);
            }
            return sl;
        };
        slG = slopesOf(recG);
        slL = slopesOf(recL);
        slA = slopesOf(recA);
    }
    std::vector<double> cvG, cvGL, cvGS, cvGR, cvL, cvLL, cvLS, cvLR;
    if (convOn)
    {
        std::vector<double> xg(n), xl(n), cg(n), cl(n);
        for (int i = 0; i < n; ++i)
        {
            xg[i] = X[4 * i + 0];
            xl[i] = X[4 * i + 1];
            cg[i] = Xc[4 * i + 0];
            cl[i] = Xc[4 * i + 1];
        }
        auto buildConv = [&](const std::vector<double>& xv,
                             const std::vector<double>& xc,
                             const std::vector<double>& xr,
                             const std::vector<double>& sl,
                             std::vector<double>& c,
                             std::vector<double>& dl,
                             std::vector<double>& ds,
                             std::vector<double>& dr)
        {
            c.assign(n, 0.0);
            dl.assign(n, 0.0);
            ds.assign(n, 0.0);
            dr.assign(n, 0.0);
            if (tvdLim <= 0)
            {
                for (int i = 0; i < n; ++i)
                {
                    const double dx = dxs_[i];
                    const double xi = xv[i];
                    // left face: ghost at i = 0 (donor is the cell itself)
                    if (i == 0)
                    {
                        c[i] -= 0.5 * xi * xi / dx;
                        ds[i] -= xi / dx;
                    }
                    else if (0.5 * (xc[i - 1] + xc[i]) >= 0.0)
                    {
                        c[i] -= 0.5 * xv[i - 1] * xv[i - 1] / dx;
                        dl[i] -= xv[i - 1] / dx;
                    }
                    else
                    {
                        c[i] -= 0.5 * xi * xi / dx;
                        ds[i] -= xi / dx;
                    }
                    // right face: ghost at i = n-1 (donor is the cell itself)
                    if (i == n - 1)
                    {
                        c[i] += 0.5 * xi * xi / dx;
                        ds[i] += xi / dx;
                    }
                    else if (0.5 * (xc[i] + xc[i + 1]) >= 0.0)
                    {
                        c[i] += 0.5 * xi * xi / dx;
                        ds[i] += xi / dx;
                    }
                    else
                    {
                        c[i] += 0.5 * xv[i + 1] * xv[i + 1] / dx;
                        dr[i] += xv[i + 1] / dx;
                    }
                }
                return;
            }
            // 5.544: MUSCL/TVD face states with the slopes lagged at Xrec
            // (= Xc = Xold). Interior face j between cells j-1 and j:
            // u_L = xv[j-1] + 0.5 s, u_R = xv[j] - 0.5 s; the donor sign is
            // the face mean of the lagged Xrec state, and the flux value is
            // 0.5 u_donor(X)^2 with the offset constant (so d(flux)/dX is
            // u_donor(X) as written). 5.547: the boundary faces use the same
            // limited extrapolation of the boundary cell (offset -+0.5 sl),
            // not the zero-gradient cell value.
            for (int i = 0; i < n; ++i)
            {
                const double dx = dxs_[i];
                const double xi = xv[i];
                if (i == 0)
                {
                    const double val = xi - 0.5 * sl[0];
                    c[i] -= 0.5 * val * val / dx;
                    ds[i] -= val / dx;
                }
                else
                {
                    const double meanC
                        = 0.5 * ((xr[i - 1] + 0.5 * sl[i - 1])
                                 + (xr[i] - 0.5 * sl[i]));
                    if (meanC >= 0.0)
                    {
                        const double val = xv[i - 1] + 0.5 * sl[i - 1];
                        c[i] -= 0.5 * val * val / dx;
                        dl[i] -= val / dx;
                    }
                    else
                    {
                        const double val = xi - 0.5 * sl[i];
                        c[i] -= 0.5 * val * val / dx;
                        ds[i] -= val / dx;
                    }
                }
                if (i == n - 1)
                {
                    const double val = xi + 0.5 * sl[n - 1];
                    c[i] += 0.5 * val * val / dx;
                    ds[i] += val / dx;
                }
                else
                {
                    const double meanC
                        = 0.5 * ((xr[i] + 0.5 * sl[i])
                                 + (xr[i + 1] - 0.5 * sl[i + 1]));
                    if (meanC >= 0.0)
                    {
                        const double val = xi + 0.5 * sl[i];
                        c[i] += 0.5 * val * val / dx;
                        ds[i] += val / dx;
                    }
                    else
                    {
                        const double val = xv[i + 1] - 0.5 * sl[i + 1];
                        c[i] += 0.5 * val * val / dx;
                        dr[i] += val / dx;
                    }
                }
            }
        };
        buildConv(xg, cg, recG, slG, cvG, cvGL, cvGS, cvGR);
        buildConv(xl, cl, recL, slL, cvL, cvLL, cvLS, cvLR);
    }

    // ---- the pressure gradient: LAGGED (old-time) or LIVE (saddle point) ----
    // 5.433 (T35): the lagged task keeps the pressure an old-time ideal-gas
    // closure (p = mG_old gasR T / (ag_old dx)); the implicit coupling is the
    // velocity and the holdup/gas-mass transport, not the acoustic wave.
    // J1 (5.449): the saddle arm instead prices dpdx from the LIVE iterate
    // p(alpha, mG) = mG gasR T / (ag dx) and carries the exact pressure-
    // derivative columns into the momentum rows, so the acoustic stiffness
    // (dt c/dx, c = sqrt(gasR T)) sits INSIDE the Newton system - the earlier
    // coarse-dt divergence of the naive new-p variant was the inconsistent
    // Jacobian (new-p residual, no pressure columns), not the stiffness: with
    // the columns the residual and its derivative agree and the damped Newton
    // on the frozen-coefficient problem converges at acoustic CFL > 1.
    std::vector<double> pS(n), dpda(n, 0.0), dpdm(n, 0.0);
    if (saddle)
    {
        for (int i = 0; i < n; ++i)
        {
            if (cfg_.blackOilOn)
            {
                // 5.518 (BLACKOIL): live black-oil pressure p(mG, alpha) and
                // its dp/drho columns (dg/dp inverted gas EOS)
                pS[i] = blackOilPressureAg(i, mX[i], agX[i], dpdm[i], dpda[i]);
                if (!(1.0 - aX[i] > kAgFloor)) dpda[i] = 0.0;
                continue;
            }
            if (cfg_.compositionRealGas)
            {
                // 5.483 (REALEOS): the live pressure p(mG, alpha) is the PR
                // law at the frozen flash gas composition y_i; the columns
                // carry its exact isothermal derivative dp/drho in place of
                // gasR T (dpdm = dpdrho/(ag dx), dpda = dpdrho rho/ag)
                // 5.517 (EOSCPL): with coupledFlash the pressure and its
                // columns are the total derivatives of the coupled map
                // p_PR(rho, T, y*(rho)); 5.549 resolves the route per section
                if (coupledFlashAtCell(i))
                    pS[i] = coupledRealGasPressureAg(i, mX[i], agX[i],
                                                     dpdm[i], dpda[i]);
                else
                    pS[i] = realGasPressureAg(i, mX[i], agX[i], dpdm[i], dpda[i]);
                // d p / d alpha vanishes where the gas share sits on the floor
                // (the same regularisation convention as the ideal columns)
                if (!(1.0 - aX[i] > kAgFloor)) dpda[i] = 0.0;
                continue;
            }
            pS[i] = mX[i] * f.gasR * sectionTemperature(i)
                  / (agX[i] * dxs_[i]);
            // d p / d alpha vanishes where the gas share sits on the floor
            // (the same regularisation convention as the dag multiplier below)
            if (1.0 - aX[i] > kAgFloor)
                dpda[i] = mX[i] * f.gasR * sectionTemperature(i)
                        / (agX[i] * agX[i] * dxs_[i]);
            dpdm[i] = f.gasR * sectionTemperature(i) / (agX[i] * dxs_[i]);
        }
    }
    else
    {
        for (int i = 0; i < n; ++i)
        {
            const double ag0 = std::max(1.0 - Xold[4 * i + 2], kAgFloor);
            if (cfg_.blackOilOn)
            {
                double dm0 = 0.0, da0 = 0.0;
                pS[i] = blackOilPressureAg(i, Xold[4 * i + 3], ag0, dm0, da0);
                continue;
            }
            if (cfg_.compositionRealGas)
            {
                double dm0 = 0.0, da0 = 0.0;
                if (coupledFlashAtCell(i))
                    pS[i] = coupledRealGasPressureAg(i, Xold[4 * i + 3], ag0,
                                                     dm0, da0);
                else
                    pS[i] = realGasPressureAg(i, Xold[4 * i + 3], ag0, dm0, da0);
                continue;
            }
            pS[i] = Xold[4 * i + 3] * f.gasR * sectionTemperature(i)
                    / (ag0 * dxs_[i]);
        }
    }
    // face pressure template (identical stencil to the explicit row)
    std::vector<double> dpdx(n);
    std::vector<double> Pf(n + 1);
    for (int j = 0; j <= n; ++j)
        Pf[j] = j == 0 ? pS[0]
              : (j == n ? pS[n - 1] : 0.5 * (pS[j - 1] + pS[j]));
    for (int i = 0; i < n; ++i)
        dpdx[i] = (Pf[i + 1] - Pf[i]) / dxs_[i];
    // d dpdx_i / d state_k through the face stencil (zero columns in the
    // lagged mode: dpda/dpdm are identically 0 there). The boundary faces
    // carry the single adjacent cell, interior faces the neighbour average -
    // exactly the Pf template above.
    auto dPfA = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpda[0] : 0.0;
        if (j == n) return k == n - 1 ? dpda[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpda[j - 1] : 0.0)
             + (k == j ? 0.5 * dpda[j] : 0.0);
    };
    auto dPfM = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpdm[0] : 0.0;
        if (j == n) return k == n - 1 ? dpdm[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpdm[j - 1] : 0.0)
             + (k == j ? 0.5 * dpdm[j] : 0.0);
    };
    auto dpdxA = [&](int i, int k) -> double
    { return (dPfA(i + 1, k) - dPfA(i, k)) / dxs_[i]; };
    auto dpdxM = [&](int i, int k) -> double
    { return (dPfM(i + 1, k) - dPfM(i, k)) / dxs_[i]; };

    // ---- frozen coefficients at Xc ----
    std::vector<double> aC(n), mC(n), uGC(n), uLC(n), slipC(n);
    std::vector<bool> noLiq(n), noGas(n);
    double mom = 0.0, mass = 0.0;
    for (int i = 0; i < n; ++i)
    {
        uGC[i] = Xc[4 * i + 0];
        uLC[i] = Xc[4 * i + 1];
        aC[i] = Xc[4 * i + 2];
        mC[i] = Xc[4 * i + 3];
        slipC[i] = uGC[i] - uLC[i];
        noLiq[i] = aC[i] <= kDegFloor;
        noGas[i] = 1.0 - aC[i] <= kDegFloor;
        // the explicit cellGasDensity convention (raw share, 1e-12 gate);
        // ag rhoG dx collapses to the per-area mass where the gate passes
        const double ag = 1.0 - aC[i];
        const double rg = ag > kDegFloor ? mC[i] / (ag * dxs_[i]) : f.rhoG;
        const double rlC = compositionLiquidDensity(i);
        mom += (ag * rg * uGC[i] + aC[i] * rlC * uLC[i]) * dxs_[i];
        mass += (ag * rg + aC[i] * rlC) * dxs_[i];
    }
    const double vMc = mass > 0 ? mom / mass : 0.0;

    // the mixture velocity the RESIDUAL carries: the same chain average
    // evaluated at the new iterate X (live - the rank-one column below
    // linearises its dependence on X for the Jacobian)
    double momX = 0.0, massX = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const double ag = 1.0 - aX[i];
        const double rg = ag > kDegFloor ? mX[i] / (ag * dxs_[i]) : f.rhoG;
        const double rlX = compositionLiquidDensity(i);
        momX += (ag * rg * X[4 * i + 0] + aX[i] * rlX * X[4 * i + 1])
              * dxs_[i];
        massX += (ag * rg + aX[i] * rlX) * dxs_[i];
    }
    const double vMtrue = massX > 0 ? momX / massX : 0.0;

    const bool depositFb = depositFeedbackOn();
    const bool fb = layerFeedbackOn();
    std::vector<double> Kc(n), cG(n), cL(n);
    for (int i = 0; i < n; ++i)
    {
        const double ag = 1.0 - aC[i];
        Kc[i] = interfacialDragC(i, std::abs(slipC[i]), ag)
              * std::abs(slipC[i]);
        const double d = fb ? dEff_[i] : diameter_;
        const double rr = depositFb ? depositRoughnessM() / d
                                    : relrough_[i];
        const double rg = ag > kDegFloor ? mC[i] / (ag * dxs_[i]) : f.rhoG;
        const double vg = std::abs(uGC[i]);
        cG[i] = vg == 0 ? 0.0
              : churchillFriction(rg * vg * d / gasViscosityAt(i), rr)
                  * 0.5 * rg * vg / d;
        const double vl = std::abs(uLC[i]);
        const double rlC = compositionLiquidDensity(i);
        cL[i] = vl == 0 ? 0.0
              : churchillFriction(rlC * vl * d / liquidViscosityAt(i), rr)
                  * 0.5 * rlC * vl / d;
    }

    // ---- face drift-flux coefficients and the implicit-path flux ----
    // (sixEquation forces the dynamic closure: f(a) = qa a^2 + qb a with
    //  qa = face slip, qb = vM - face slip. The explicit transport resolves
    //  this kinematic-wave flux with the entropy-Godunov selection - whose
    //  derivative is genuinely kinked at aL == aR, exactly where a uniform
    //  initial state sits, so no Newton direction from there is a descent
    //  direction for the exact residual (measured: the damped Newton
    //  stalls at the first coarse step). The implicit arm instead carries
    //  the smooth Lax-Friedrichs form of the SAME quadratic flux,
    //  F = (f(aL) + f(aR))/2 - lambda (aR - aL)/2,
    //  lambda = sqrt(f'(aL)^2 + f'(aR)^2) -
    //  consistent with the entropy flux at smooth states (the diffusion
    //  vanishes as aL -> aR) and first-order upwind-diffusive at shocks,
    //  the standard price for a Newton-solvable implicit holdup row. The
    //  face slip qa is frozen at Xc (the branch-free smoothness argument of
    //  the increment-2 probe); the mixture velocity enters live through the
    //  rank-one carrier below.)
    auto faceSlipC = [&](int j)
    {
        return j == 0 ? slipC[0]
             : (j == n ? slipC[n - 1]
                       : 0.5 * (slipC[j - 1] + slipC[j]));
    };
    std::vector<double> qaF(n + 1), qbF(n + 1);
    for (int j = 0; j <= n; ++j)
    {
        const double s = faceSlipC(j);
        qaF[j] = s;
        qbF[j] = vMc - s;
    }

    // F_j and its two state derivatives at the NEW iterate (smooth LF).
    // 5.544: with a limiter the interior faces use the MUSCL/TVD states
    // reconstructed from the lagged Xc slopes (clamped to [0,1]). 5.547: the
    // boundary faces are reconstructed too - the interior side extrapolates
    // the boundary cell to the face (inlet: aL stays the Dirichlet state and
    // aR = clamp(a[0] - 0.5 s_0); outlet: aL = aR = clamp(a[n-1] + 0.5
    // s_{n-1})). The slopes are constants, so dF/da_L and dF/da_R stay the
    // LF derivatives at the reconstructed face states attached to cells
    // j-1/j with unit chain rule (the outlet override dFL = fpL, dFR = 0 is
    // still exact because aL == aR there).
    auto faceAlpha = [&](int j, double& aL, double& aR)
    {
        if (j == 0)
        {
            aL = cfg_.inlet.alpha;
            aR = tvdLim > 0
                ? std::min(std::max(aX[0] - 0.5 * slA[0], 0.0), 1.0)
                : aX[0];
        }
        else if (j == n)
        {
            if (tvdLim > 0)
            {
                aL = std::min(std::max(aX[n - 1] + 0.5 * slA[n - 1], 0.0),
                              1.0);
                aR = aL;
            }
            else
            {
                aL = aX[n - 1];
                aR = aX[n - 1];
            }
        }
        else if (tvdLim > 0)
        {
            aL = std::min(std::max(aX[j - 1] + 0.5 * slA[j - 1], 0.0), 1.0);
            aR = std::min(std::max(aX[j] - 0.5 * slA[j], 0.0), 1.0);
        }
        else
        {
            aL = aX[j - 1];
            aR = aX[j];
        }
    };
    std::vector<double> Ff(n + 1), dFL(n + 1), dFR(n + 1);
    for (int j = 0; j <= n; ++j)
    {
        const double qa = qaF[j];
        const double qb = vMtrue - qa;
        double aL, aR;
        faceAlpha(j, aL, aR);
        const double fL = aL * (qb + qa * aL);
        const double fR = aR * (qb + qa * aR);
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        Ff[j] = 0.5 * (fL + fR) - 0.5 * lam * (aR - aL);
        // d lambda / d aL = 2 qa fpL / lam (and symmetric for aR)
        dFL[j] = 0.5 * fpL + 0.5 * lam - (qa * fpL / lam) * (aR - aL);
        dFR[j] = 0.5 * fpR - 0.5 * lam - (qa * fpR / lam) * (aR - aL);
        if (j == n)
        {
            // the outflow face's only state is cell n-1: aL == aR there,
            // the diffusion vanishes and F = f(a) exactly
            dFL[j] = fpL;
            dFR[j] = 0.0;
        }
        else if (j == 0)
        {
            // the inlet state is a boundary constant: no left column
            dFL[j] = 0.0;
        }
    }

    // ---- gas mass face fluxes: frozen upwind side, new density values ----
    // (sixEquation forces fixedPressure-family ends: gvol = vM - F on every
    //  face, the complement identity of the explicit transport)
    std::vector<double> gvolF(n + 1), rhoUpF(n + 1);
    std::vector<int> sideF(n + 1); // -1 inlet ghost, -2 outlet ghost
    // the same LF evaluation at the coefficient state Xc (frozen vMc).
    // 5.547: with a limiter the frozen side selector uses the same limited
    // reconstruction as faceAlpha (interior faces from the lagged Xc slopes
    // slA clamped to [0,1]; inlet/j == n boundary faces extrapolate the
    // boundary cell to the face), so the gas-mass upwind side is chosen from
    // the reconstructed face states the new-iterate Ff already carries.
    auto fFaceC = [&](int j) -> double
    {
        const double qa = qaF[j], qb = qbF[j];
        double aL, aR;
        if (j == 0)
        {
            aL = cfg_.inlet.alpha;
            aR = tvdLim > 0
                ? std::min(std::max(aC[0] - 0.5 * slA[0], 0.0), 1.0)
                : aC[0];
        }
        else if (j == n)
        {
            if (tvdLim > 0)
            {
                aL = std::min(std::max(aC[n - 1] + 0.5 * slA[n - 1], 0.0),
                              1.0);
                aR = aL;
            }
            else
            {
                aL = aC[n - 1];
                aR = aC[n - 1];
            }
        }
        else if (tvdLim > 0)
        {
            aL = std::min(std::max(aC[j - 1] + 0.5 * slA[j - 1], 0.0), 1.0);
            aR = std::min(std::max(aC[j] - 0.5 * slA[j], 0.0), 1.0);
        }
        else
        {
            aL = aC[j - 1];
            aR = aC[j];
        }
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR))
             - 0.5 * lam * (aR - aL);
    };
    for (int j = 0; j <= n; ++j)
    {
        gvolF[j] = vMtrue - Ff[j];
        const double gvolC = vMc - fFaceC(j);
        if (gvolC >= 0)
        {
            if (j == 0) { sideF[j] = -1; rhoUpF[j] = ghostGasDensity(cfg_.inlet, 0); }
            else { sideF[j] = j - 1; rhoUpF[j] = rhoX[j - 1]; }
        }
        else
        {
            if (j == n) { sideF[j] = -2; rhoUpF[j] = ghostGasDensity(cfg_.outlet, n_ - 1); }
            else { sideF[j] = j; rhoUpF[j] = rhoX[j]; }
        }
    }
    auto gmFace = [&](int j) { return rhoUpF[j] * gvolF[j]; };

    // ---- assemble the four rows per cell ----
    for (int i = 0; i < n; ++i)
    {
        const double uG = X[4 * i + 0], uL = X[4 * i + 1];
        const double a = aX[i], m = mX[i];
        const double ag = agX[i], dx = dxs_[i];
        // 5.483 (REALEOS): the liquid holdup inertia reads the flash liquid
        // density where the real-gas closure is on (declared rhoL off)
        const double rhoL = compositionLiquidDensity(i);
        const double uG0 = Xold[4 * i + 0], uL0 = Xold[4 * i + 1];
        const double a0 = Xold[4 * i + 2], m0 = Xold[4 * i + 3];
        const double dag = (1.0 - a > kAgFloor) ? -1.0 : 0.0;
        const double grav = kGravity * sinT_[i];
        const double mEff = std::max(m, mFloor * dx);

        // 5.487 (MTFULL): the implicit interphase mass-transfer source at the
        // iterate X, from the equilibrium vapour mass fraction wV of the last
        // committed flash:
        //   Gamma(a, m) = (wV (m + rhoL a dx) - m) / tau
        // which is exactly linear in (alpha, m), so its columns are exact:
        //   dGamma/dalpha = wV rhoL dx / tau,  dGamma/dm = (wV - 1) / tau.
        // The degenerate single-phase cells (noGas / noLiq replacement rows
        // from Xc) carry no transfer source (v1 boundary: the replacement row
        // pins the absent phase and has no flux balance to add Gamma to).
        const bool mtOn = cfg_.massTransferOn && cfg_.massTransferImplicit
                       && !noGas[i] && !noLiq[i];
        double mtGamma = 0.0, mtDgda = 0.0, mtDgdm = 0.0;
        if (mtOn)
        {
            const double wV = compWV_[i];
            const double tau = cfg_.massTransferTau;
            mtGamma = (wV * (m + rhoL * a * dx) - m) / tau;
            mtDgda = wV * rhoL * dx / tau;
            mtDgdm = (wV - 1.0) / tau;
        }

        // 5.485 (LIVECL): live closure resultants and their exact slopes at
        // the iterate X. The gas inventory density rhoX rides alpha and the
        // per-area gas mass; the liquid density is the declared/flash value
        // (composition-frozen). Both phases' wall friction and the interfacial
        // drag are priced here, and the exact resultant derivatives feed the
        // momentum columns below; the frozen path keeps the secants cG/cL/Kc
        // at Xc verbatim.
        double fgLive = 0.0, dfgdu = 0.0, dfgdrho = 0.0;
        double flLive = 0.0, dfldu = 0.0;
        double cDrag = 0.0, dDgdu = 0.0, dDgda = 0.0, dDgdm = 0.0;
        double dRhoDa = 0.0, dRhoDm = 0.0;
        if (live)
        {
            dRhoDa = (1.0 - a > kAgFloor) ? rhoX[i] / ag : 0.0;
            dRhoDm = 1.0 / (ag * dx);
            phaseFrictionAndSlopes(i, rhoX[i], gasViscosityAt(i), uG,
                                   fgLive, dfgdu, dfgdrho);
            double dflrho = 0.0;
            phaseFrictionAndSlopes(i, rhoL, liquidViscosityAt(i), uL,
                                   flLive, dfldu, dflrho);
            const double s = uG - uL;
            const double absS = std::abs(s);
            double dCdS = 0.0, dCdA = 0.0, dCdR = 0.0;
            cDrag = interfacialDragSlopes(i, absS, ag, rhoX[i],
                                          dCdS, dCdA, dCdR);
            // drag on the gas: Dg = C(absS, alpha, rhoG) absS s
            //   dDg/duG = 2 C absS + absS^2 dC/d|s|  (dDg/duL = -that)
            //   dDg/dalpha = (dC/dalpha + dC/drhoG drhoG/dalpha) absS s
            //   dDg/dmG = dC/drhoG /(ag dx) absS s
            dDgdu = 2.0 * cDrag * absS + absS * absS * dCdS;
            // alphaGas = 1 - alpha (dag carries the floored derivative), so
            // the direct share slope enters with dag; rhoG = m/(ag dx) adds
            // dRhoDa = +rhoG/ag where the floor is inactive
            const double dCda = dag * dCdA + dCdR * dRhoDa;
            const double dCdm = dCdR * dRhoDm;
            dDgda = dCda * absS * s;
            dDgdm = dCdm * absS * s;
        }

        // R1/R2 momentum rows (or the no-gas / no-liquid exact limits). In
        // the lagged mode dpdx is a known forcing per step, so these rows
        // carry no alpha/mG pressure-derivative columns (only the ag
        // multiplier on the known dpdx and the frozen wall-friction secant);
        // the saddle mode adds the exact live-pressure columns below. The
        // live mode replaces the frozen wall-friction/drag secants by the
        // resultants at X and their exact columns (saddle columns unchanged).
        if (noGas[i])
        {
            R[4 * i + 0] = uG - uL;
            J.D(i, 0, 0) = 1.0; J.D(i, 0, 1) = -1.0;
        }
        else if (live)
        {
            const double s = uG - uL;
            R[4 * i + 0] = mEff / dx * (uG - uG0)
                         + dt * (ag * dpdx[i] + mEff / dx * grav
                                 + ag * fgLive
                                 + cDrag * std::abs(s) * s);
            J.D(i, 0, 0) = mEff / dx + dt * (ag * dfgdu + dDgdu);
            J.D(i, 0, 1) = -dt * dDgdu;
            J.D(i, 0, 2) = dt * (dag * (dpdx[i] + fgLive)
                                 + ag * dfgdrho * dRhoDa + dDgda);
            J.D(i, 0, 3) = (uG - uG0) / dx
                         + dt * (grav / dx + ag * dfgdrho * dRhoDm + dDgdm);
            if (saddle)
            {
                // the live-pressure columns: ag * d dpdx / d state through
                // the same face stencil (the ag multiplier rides the row)
                J.D(i, 0, 2) += dt * ag * dpdxA(i, i);
                J.D(i, 0, 3) += dt * ag * dpdxM(i, i);
                if (i > 0)
                {
                    J.L(i, 0, 2) = dt * ag * dpdxA(i, i - 1);
                    J.L(i, 0, 3) = dt * ag * dpdxM(i, i - 1);
                }
                if (i + 1 < n)
                {
                    J.U(i, 0, 2) = dt * ag * dpdxA(i, i + 1);
                    J.U(i, 0, 3) = dt * ag * dpdxM(i, i + 1);
                }
            }
        }
        else
        {
            R[4 * i + 0] = mEff / dx * (uG - uG0)
                         + dt * (ag * dpdx[i] + mEff / dx * grav
                                 + ag * cG[i] * uG + Kc[i] * (uG - uL));
            J.D(i, 0, 0) = mEff / dx + dt * (ag * cG[i] + Kc[i]);
            J.D(i, 0, 1) = -dt * Kc[i];
            J.D(i, 0, 2) = dt * dag * (dpdx[i] + cG[i] * uG);
            J.D(i, 0, 3) = (uG - uG0) / dx + dt * grav / dx;
            if (saddle)
            {
                // the live-pressure columns: ag * d dpdx / d state through
                // the same face stencil (the ag multiplier rides the row)
                J.D(i, 0, 2) += dt * ag * dpdxA(i, i);
                J.D(i, 0, 3) += dt * ag * dpdxM(i, i);
                if (i > 0)
                {
                    J.L(i, 0, 2) = dt * ag * dpdxA(i, i - 1);
                    J.L(i, 0, 3) = dt * ag * dpdxM(i, i - 1);
                }
                if (i + 1 < n)
                {
                    J.U(i, 0, 2) = dt * ag * dpdxA(i, i + 1);
                    J.U(i, 0, 3) = dt * ag * dpdxM(i, i + 1);
                }
            }
        }
        // 5.523 (SIXEQCONVC): phase self-advection force in the gas row,
        // ag rhoG convG = (mEff/dx) convG (the same inertia-per-volume as
        // the explicit arm). Columns carry the neighbour velocity couplings
        // and the mG dependence of the coefficient.
        if (convOn && !noGas[i])
        {
            const double mc = mEff / dx;
            R[4 * i + 0] += dt * mc * cvG[i];
            J.D(i, 0, 0) += dt * mc * cvGS[i];
            if (i > 0) J.L(i, 0, 0) += dt * mc * cvGL[i];
            if (i + 1 < n) J.U(i, 0, 0) += dt * mc * cvGR[i];
            J.D(i, 0, 3) += dt * cvG[i] / dx;
        }
        // 5.487 (MTFULL): interphase momentum exchange. Mass crossing the
        // interface carries the donor's momentum: evaporation (Gamma > 0)
        // moves liquid momentum into the gas at uL, condensation (Gamma < 0)
        // moves gas momentum into the liquid at uG. The two sources are equal
        // and opposite, so the mixture momentum is untouched - only the
        // phase split responds. Columns carry both the Gamma dependence
        // (alpha, m) and the donor-velocity dependence (the donor branch is
        // the one the iterate's Gamma sign selects; a sign flip across zero
        // is the piecewise boundary of the source). 5.545 (INTERMOM): the
        // same exchange is selected by sixEquation interphaseMomentum too.
        const bool mtMomSrc = mtOn
            && (cfg_.massTransferMomentum
                || cfg_.sixEquation.interphaseMomentum);
        if (mtMomSrc)
        {
            const bool evap = mtGamma > 0.0;
            const double uD = evap ? uL : uG;
            const double sG = mtGamma * uD;
            R[4 * i + 0] -= dt * sG;
            if (!evap) J.D(i, 0, 0) -= dt * mtGamma;
            if (evap) J.D(i, 0, 1) -= dt * mtGamma;
            J.D(i, 0, 2) -= dt * uD * mtDgda;
            J.D(i, 0, 3) -= dt * uD * mtDgdm;
        }
        if (noLiq[i])
        {
            R[4 * i + 1] = uL - uG;
            J.D(i, 1, 0) = -1.0; J.D(i, 1, 1) = 1.0;
        }
        else if (live)
        {
            const double s = uG - uL;
            R[4 * i + 1] = a * rhoL * (uL - uL0)
                         + dt * (a * dpdx[i] + a * rhoL * grav
                                 + a * flLive
                                 - cDrag * std::abs(s) * s);
            J.D(i, 1, 0) = -dt * dDgdu;
            J.D(i, 1, 1) = a * rhoL + dt * (a * dfldu + dDgdu);
            J.D(i, 1, 2) = rhoL * (uL - uL0)
                         + dt * (dpdx[i] + rhoL * grav + flLive - dDgda);
            J.D(i, 1, 3) = -dt * dDgdm;
            if (saddle)
            {
                J.D(i, 1, 2) += dt * a * dpdxA(i, i);
                J.D(i, 1, 3) += dt * a * dpdxM(i, i);
                if (i > 0)
                {
                    J.L(i, 1, 2) = dt * a * dpdxA(i, i - 1);
                    J.L(i, 1, 3) = dt * a * dpdxM(i, i - 1);
                }
                if (i + 1 < n)
                {
                    J.U(i, 1, 2) = dt * a * dpdxA(i, i + 1);
                    J.U(i, 1, 3) = dt * a * dpdxM(i, i + 1);
                }
            }
        }
        else
        {
            R[4 * i + 1] = a * rhoL * (uL - uL0)
                         + dt * (a * dpdx[i] + a * rhoL * grav
                                 + a * cL[i] * uL + Kc[i] * (uL - uG));
            J.D(i, 1, 0) = -dt * Kc[i];
            J.D(i, 1, 1) = a * rhoL + dt * (a * cL[i] + Kc[i]);
            J.D(i, 1, 2) = rhoL * (uL - uL0)
                         + dt * (dpdx[i] + rhoL * grav + cL[i] * uL);
            J.D(i, 1, 3) = 0.0;
            if (saddle)
            {
                J.D(i, 1, 2) += dt * a * dpdxA(i, i);
                J.D(i, 1, 3) = dt * a * dpdxM(i, i);
                if (i > 0)
                {
                    J.L(i, 1, 2) = dt * a * dpdxA(i, i - 1);
                    J.L(i, 1, 3) = dt * a * dpdxM(i, i - 1);
                }
                if (i + 1 < n)
                {
                    J.U(i, 1, 2) = dt * a * dpdxA(i, i + 1);
                    J.U(i, 1, 3) = dt * a * dpdxM(i, i + 1);
                }
            }
        }

        // 5.523 (SIXEQCONVC): phase self-advection force in the liquid row,
        // a rhoL convL, with neighbour velocity columns and the alpha
        // dependence of the coefficient.
        if (convOn && !noLiq[i])
        {
            const double mc = a * rhoL;
            R[4 * i + 1] += dt * mc * cvL[i];
            J.D(i, 1, 1) += dt * mc * cvLS[i];
            if (i > 0) J.L(i, 1, 1) += dt * mc * cvLL[i];
            if (i + 1 < n) J.U(i, 1, 1) += dt * mc * cvLR[i];
            J.D(i, 1, 2) += dt * rhoL * cvL[i];
        }

        if (mtMomSrc)
        {
            const bool evap = mtGamma > 0.0;
            const double uD = evap ? uL : uG;
            const double sG = mtGamma * uD;
            R[4 * i + 1] += dt * sG;
            if (!evap) J.D(i, 1, 0) += dt * mtGamma;
            if (evap) J.D(i, 1, 1) += dt * mtGamma;
            J.D(i, 1, 2) += dt * uD * mtDgda;
            J.D(i, 1, 3) += dt * uD * mtDgdm;
        }

        // R3 holdup row: alpha - alpha0 + dt/dx (F_{i+1} - F_i)
        R[4 * i + 2] = a - a0 + dt / dx * (Ff[i + 1] - Ff[i]);
        J.D(i, 2, 2) = 1.0 + dt / dx * (dFL[i + 1] - dFR[i]);
        if (i > 0) J.L(i, 2, 2) = -dt / dx * dFL[i];
        if (i + 1 < n) J.U(i, 2, 2) = dt / dx * dFR[i + 1];

        // R4 gas-mass row: m - m0 + dt (GM_{i+1} - GM_i)
        R[4 * i + 3] = noGas[i] ? m
                                 : m - m0 + dt * (gmFace(i + 1) - gmFace(i));
        if (noGas[i])
        {
            J.D(i, 3, 3) = 1.0;
        }
        else
        {
            // d(GM_j)/d(alpha_k) = -rhoUp_j * dF_j/dalpha_k
            //                     + (side_j == k) * gvol_j * drho_k/dalpha
            // d(GM_j)/d(m_k)     = (side_j == k) * gvol_j / (ag_k dx_k)
            auto dgmA = [&](int j, int k) -> double
            {
                const double dF = (k == j) ? dFR[j]
                              : (k == j - 1 ? dFL[j] : 0.0);
                double v = -rhoUpF[j] * dF;
                if (sideF[j] == k)
                {
                    const double dra = (1.0 - aX[k] > kAgFloor)
                        ? mX[k] / (agX[k] * agX[k] * dxs_[k]) : 0.0;
                    v += gvolF[j] * dra;
                }
                return v;
            };
            auto dgmM = [&](int j, int k) -> double
            {
                return sideF[j] == k ? gvolF[j] / (agX[k] * dxs_[k]) : 0.0;
            };
            J.D(i, 3, 2) = dt * (dgmA(i + 1, i) - dgmA(i, i));
            J.D(i, 3, 3) = 1.0 + dt * (dgmM(i + 1, i) - dgmM(i, i));
            if (i > 0)
            {
                J.L(i, 3, 2) = dt * (dgmA(i + 1, i - 1) - dgmA(i, i - 1));
                J.L(i, 3, 3) = dt * (dgmM(i + 1, i - 1) - dgmM(i, i - 1));
            }
            if (i + 1 < n)
            {
                J.U(i, 3, 2) = dt * (dgmA(i + 1, i + 1) - dgmA(i, i + 1));
                J.U(i, 3, 3) = dt * (dgmM(i + 1, i + 1) - dgmM(i, i + 1));
            }
        }

        // 5.487 (MTFULL): the implicit transfer source in the two continuity
        // rows - Gamma into the gas inventory (R4) and its liquid volume out
        // of the holdup (R3, -Gamma/(rhoL dx)) - with the exact columns.
        if (mtOn)
        {
            R[4 * i + 2] += dt * mtGamma / (rhoL * dx);
            R[4 * i + 3] -= dt * mtGamma;
            J.D(i, 2, 2) += dt * mtDgda / (rhoL * dx);
            J.D(i, 2, 3) += dt * mtDgdm / (rhoL * dx);
            J.D(i, 3, 2) -= dt * mtDgda;
            J.D(i, 3, 3) -= dt * mtDgdm;
        }
    }

    // ---- the rank-one mixture-velocity coupling ----
    // dF_j/dvM is the holdup the frozen branch evaluates on; the gas-mass
    // flux follows gvol_j = vM - F_j. The row dvX is the analytic
    // derivative of the chain average vM = mom/mass at Xc: the gas term of
    // mom is exactly mG uG (ag rhoG dx collapses), so the uG column is the
    // frozen gas inventory and the alpha column the liquid film's.
    dvR.assign(4 * n, 0.0);
    dvX.assign(4 * n, 0.0);
    {
        std::vector<double> dFdvM(n + 1);
        for (int j = 0; j <= n; ++j)
        {
            const double qa = qaF[j];
            const double qb = vMtrue - qa;
            double aL, aR;
            faceAlpha(j, aL, aR);
            const double fpL = qb + 2.0 * qa * aL;
            const double fpR = qb + 2.0 * qa * aR;
            const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
            // d qb / d vM = 1 -> d fp / d vM = 1 on both sides
            const double dlam = (fpL + fpR) / lam;
            dFdvM[j] = 0.5 * (aL + aR) - 0.5 * dlam * (aR - aL);
        }
        for (int i = 0; i < n; ++i)
        {
            if (!noGas[i])
            {
                dvR[4 * i + 2]
                    = dt / dxs_[i] * (dFdvM[i + 1] - dFdvM[i]);
                dvR[4 * i + 3]
                    = dt * (rhoUpF[i + 1] * (1.0 - dFdvM[i + 1])
                           - rhoUpF[i] * (1.0 - dFdvM[i]));
            }
            // dvX is the derivative of the LIVE chain average vMtrue at the
            // current iterate X (not the frozen Xc), so that J + dvR dvX^T is
            // the exact Jacobian of the frozen problem G(X) = R(X; Xc) at X -
            // freezing it at Xc instead made the Newton direction lose the
            // descent property once X moved away from Xc within a Picard
            // cycle (measured: the coarse arm stalled at picard 1). The gas
            // share collapses to mG/dx where the density gate passes, which is
            // the whole-domain case away from a sealed single-phase cell.
            if (massX > 0.0)
            {
                const double d = dxs_[i];
                const double rlD = compositionLiquidDensity(i);
                dvX[4 * i + 0] = mX[i] / massX;
                dvX[4 * i + 1] = aX[i] * rlD * d / massX;
                dvX[4 * i + 2]
                    = rlD * d * (X[4 * i + 1] - vMtrue) / massX;
                dvX[4 * i + 3] = (X[4 * i + 0] - vMtrue) / massX;
            }
        }
    }
}

// 5.433 (T35 increment B): the damped block-Newton driver. Warm-started at
// the explicit step's own result, the driver runs a damped Newton on the
// frozen problem G(X) = R(X; Xold): the pressure gradient, the wall/drag
// secants and the upwind/flux branches are lagged one time level, and the
// unknown [uG, uL, alpha, mG] is solved as a coupled block-tridiagonal system
// (the velocity-implicit, transport-implicit OLGA-style step with the
// pressure kept an old-time ideal-gas closure). J plus the rank-one vM
// carrier is the exact derivative of G, so the Newton direction is a descent
// direction and the Armijo line search on the scaled residual infinity norm
// with realizability clipping (alpha in [0,1], gasMass >= 0) cannot stall.
// Convergence: the scaled residual or the scaled step under newtonTol; a
// singular pivot block, a stalled line search or an exhausted iteration
// budget is a loud refusal, never a silent fallback.
void TwoFluidPipe::sixEquationImplicitCorrect(double dt,
                                              const std::vector<double>& aOld,
                                              const std::vector<double>& mOld,
                                              const std::vector<double>& uGOld,
                                              const std::vector<double>& uLOld)
{
    const TwoFluidFluid& f = cfg_.fluid;
    const TwoFluidSixEquation& se = cfg_.sixEquation;
    const int n = n_;

    std::vector<double> Xold(4 * n), X(4 * n);
    for (int i = 0; i < n; ++i)
    {
        Xold[4 * i + 0] = uGOld[i];
        Xold[4 * i + 1] = uLOld[i];
        Xold[4 * i + 2] = aOld[i];
        Xold[4 * i + 3] = mOld[i];
        // 5.433 (T35): Newton starts from the OLD time level, not the
        // explicit warm-up: at CFL > 1 the explicit transport injects a
        // non-physical boundary spike (measured: the inlet cell's gas mass
        // triples through the ghost-density flux) and the correction has to
        // unwind it through the EOS stiffness, overshooting realizability.
        // The old state is realisable and smooth; the implicit solve lands
        // the step from there.
        X[4 * i + 0] = uGOld[i];
        X[4 * i + 1] = uLOld[i];
        X[4 * i + 2] = aOld[i];
        X[4 * i + 3] = mOld[i];
    }

    // update scales: velocities, holdup, gas mass per unit area
    double su = 1.0;
    for (int i = 0; i < n; ++i)
    {
        su = std::max(su, std::abs(X[4 * i + 0]));
        su = std::max(su, std::abs(X[4 * i + 1]));
    }
    const double dxMin = *std::min_element(dxs_.begin(), dxs_.end());
    const double sc[4] = {su, su, 1.0, std::max(1e-30, f.rhoG * dxMin)};

    // ---- damped Newton on the frozen problem G(X) = R(X; Xold) ----
    // 5.433 (T35): the pressure gradient and the wall/drag secants and the
    // upwind/flux branches are all lagged one time level (Xc = Xold), exactly
    // as the explicit path freezes its coefficients; the implicitness is the
    // simultaneous [uG, uL, alpha, mG] block solve - velocity responds to the
    // lagged pressure gradient and the lagged friction/drag, and the holdup
    // and gas-mass transport are advanced through the new velocity. With the
    // pressure lagged there is no acoustic stiffness in the system, so a
    // single linearly-implicit solve per step is the consistent scheme; the
    // earlier outer Picard re-freeze only mattered for the new-p variant and
    // oscillated on the coefficient drift here. J1 (5.449) saddlePoint mode
    // prices dpdx from the live iterate instead: the acoustic stiffness enters
    // the system, J carries the matching pressure columns so the residual and
    // its derivative stay consistent (the naive new-p divergence was the
    // missing columns), and the same Armijo Newton lifts the acoustic CFL -
    // the wall/drag secants and flux branches stay frozen at Xold on this
    // path too. J (plus the rank-one vM
    // carrier, whose dvX rides the live iterate) is the exact derivative of
    // G, so the Newton direction is a descent direction and the Armijo line
    // search on ||R(Xt; Xold)|| cannot stall.
    std::vector<double> R, Rt, dX, dvR, dvX, dvRt, dvXt, x0, y;
    BlockTridiagonal J, Jt;
    const std::vector<double> Xc = X;
    const bool saddle = se.saddlePoint;
    const bool live = se.liveClosures;
    assembleImplicitPV(dt, X, Xold, Xc, R, J, dvR, dvX, saddle, live);
    double S[4] = {1e-30, 1e-30, 1e-30, 1e-30};
    for (int i = 0; i < n; ++i)
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                S[r] = std::max(S[r], std::abs(J.D(i, r, c)) * sc[c]);
    auto normR = [&](const std::vector<double>& Rv)
    {
        double v = 0.0;
        for (int i = 0; i < n; ++i)
            for (int r = 0; r < 4; ++r)
                v = std::max(v, std::abs(Rv[4 * i + r]) / S[r]);
        return v;
    };
    bool conv = false;
    {
        for (int it = 0; it < se.newtonMaxIter; ++it)
        {
            std::vector<double> negR(4 * n);
            for (int k = 0; k < 4 * n; ++k) negR[k] = -R[k];
            const SolverReport rep = solveBlockTridiagonal(J, negR, x0);
            if (!rep.converged)
                cfFatal("twoFluid: implicitPV hit a singular pivot block - "
                        "reduce dt");
            if (!(rep.finalResidual <= 1e-6 * (rep.initialResidual + 1.0)))
                cfFatal("twoFluid: implicitPV block solve residual degraded - "
                        "reduce dt");
            const SolverReport rep2 = solveBlockTridiagonal(J, dvR, y);
            if (!rep2.converged)
                cfFatal("twoFluid: implicitPV rank-one column hit a singular "
                        "pivot block - reduce dt");
            double cy = 0.0, cx = 0.0;
            for (int k = 0; k < 4 * n; ++k)
            {
                cy += dvX[k] * y[k];
                cx += dvX[k] * x0[k];
            }
            const double denom = 1.0 + cy;
            if (std::abs(denom) < 1e-14)
                cfFatal("twoFluid: implicitPV rank-one update is singular - "
                        "reduce dt");
            dX.resize(4 * n);
            for (int k = 0; k < 4 * n; ++k)
                dX[k] = x0[k] - y[k] * cx / denom;

            const double phi0 = normR(R);
            // J2 (5.450): the solver's own noise floor. An exact discrete
            // steady state assembles a residual of pure roundoff; a relative
            // Armijo decrease is then unreachable by construction and the
            // line search would stall on a problem that is already solved.
            // Below the floor the iterate IS the Newton answer: accept it.
            const double phiFloor = 10.0 * se.newtonTol;
            if (phi0 <= phiFloor) { conv = true; break; }
            // Armijo backtracking on the frozen residual, realizability-
            // clipped: the coefficients stay at Xold along the whole trial
            // path, which is what makes the direction a descent direction
            double lam = 1.0;
            std::vector<double> Xt(4 * n);
            for (int ls = 0; ls < 6; ++ls)
            {
                for (int i = 0; i < n; ++i)
                {
                    for (int k = 0; k < 4; ++k)
                        Xt[4 * i + k] = X[4 * i + k] + lam * dX[4 * i + k];
                    // realizability: holdup kept off the singular void where
                    // rhoG = mG/(ag dx) diverges (the no-gas / no-liquid
                    // replacement rows take over only once the FROZEN share
                    // crosses the degeneracy floor, so the trial itself must
                    // stay in the regularised band)
                    Xt[4 * i + 2] = std::min(std::max(Xt[4 * i + 2], 1e-6),
                                             1.0 - 1e-6);
                    Xt[4 * i + 3] = std::max(Xt[4 * i + 3], 0.0);
                }
                assembleImplicitPV(dt, Xt, Xold, Xc, Rt, Jt, dvRt, dvXt,
                                   saddle, live);
                if (normR(Rt) <= (1.0 - 1e-4 * lam) * phi0
                    || normR(Rt) <= phiFloor) break;
                lam *= 0.5;
                if (ls == 5) lam = 0.0; // stall: no admissible decrease
            }
            if (lam == 0.0)
                cfFatal("twoFluid: implicitPV Newton stalled on the frozen "
                        "problem - reduce dt");
            double step = 0.0;
            for (int i = 0; i < n; ++i)
                for (int k = 0; k < 4; ++k)
                    step = std::max(step, std::abs(lam * dX[4 * i + k]) / sc[k]);
            X.swap(Xt);
            assembleImplicitPV(dt, X, Xold, Xc, R, J, dvR, dvX, saddle,
                               live);
            if (step < se.newtonTol || normR(R) < 10.0 * se.newtonTol)
            {
                conv = true;
                break;
            }
        }
    }
    if (!conv)
        cfFatal("twoFluid: implicitPV Newton not converged in "
                + std::to_string(se.newtonMaxIter) + " iterations - reduce dt");

    // commit the corrected state; the slip rides the phase difference and
    // the transport's face fluxes are recomputed on the committed fields
    for (int i = 0; i < n; ++i)
    {
        uG_[i] = X[4 * i + 0];
        uL_[i] = X[4 * i + 1];
        alpha_[i] = X[4 * i + 2];
        gasMass_[i] = X[4 * i + 3];
        const double sNew = uG_[i] - uL_[i];
        // the slip rate rides the OLD time level's slip, exactly as the
        // explicit row prices it (the warm-up's slip is an intermediate)
        sDotOld_[i] = (sNew - (uGOld[i] - uLOld[i])) / dt;
        slip_[i] = sNew;
    }
    vM_ = mixtureVelocityFromPhases();
    std::vector<double> slipOld(n);
    for (int i = 0; i < n; ++i) slipOld[i] = uGOld[i] - uLOld[i];
    recomputeImplicitFaceFluxes(slipOld, aOld);
    // 5.487 (MTFULL): the transfer the converged step actually booked (the
    // same Gamma the Newton residual carried, evaluated at the committed
    // state; zero in the degenerate single-phase cells the source skipped),
    // handed to thermalStep's latent-heat source.
    if (cfg_.massTransferOn && cfg_.massTransferImplicit)
        for (int i = 0; i < n; ++i)
        {
            const double a0 = aOld[i];
            const bool deg = a0 <= 1e-12 || 1.0 - a0 <= 1e-12;
            if (deg)
            {
                massTransferDelta_[i] = 0.0;
                continue;
            }
            const double rhoL = compositionLiquidDensity(i);
            const double wV = compWV_[i];
            const double m = gasMass_[i];
            const double a = alpha_[i];
            const double gamma
                = (wV * (m + rhoL * a * dxs_[i]) - m) / cfg_.massTransferTau;
            massTransferDelta_[i] = dt * gamma;
        }
}

// 5.548 (FULLCPL, P0-1): the fully-coupled five-row block Newton. The same
// quasi-Newton structure as assembleImplicitPV - the upwind/LF/limiter
// branches, the wall/drag secants (or their liveClosures resultants) and the
// face slip are frozen at Xc, the new-time cell values ride the frozen
// branches, and the analytic Jacobian is the exact derivative of that
// frozen residual - extended with the section temperature T as a FIFTH
// unknown per cell and the energy row R5 alongside R1-R4:
//   R5_i = cap_i (T_i - T0_i)/dt + kw_i (T_i - tw_i)
//          + sum_faces k_phase (T_dn - T_up) + L Gamma_i area
// with cap = area dx (alpha rhoL cL + (1-alpha) rhoG cG), kw the wall
// conductance per cell, k_phase = area rho_phase c_phase |q_phase| the
// conservative receive-capacity phase-enthalpy flux on the step's OWN face
// volume fluxes (q_L = Ff the LF holdup flux, q_G = vM - Ff), the upwind
// donor frozen at Xc (liquid on the sign of fFaceC, gas on sideF), and the
// interphase transfer's latent heat L Gamma area. The pressure in the
// momentum rows is the LIVE ideal gas law p(alpha, mG, T) = mG gasR T /
// (ag dx): the residual carries its exact dp/dalpha, dp/dmG AND dp/dT
// columns through the same face-gradient stencil saddlePoint uses, so T
// feeds back on the pressure gradient inside the solve and the latent heat
// (through Gamma(alpha, mG)) feeds back on T in the same Newton system.
// The mixture velocity vM stays the global chain average: it enters as the
// exact rank-one update (dvR/dvX sized 5n; T does not enter vM).
// 5.734 (PTCPL): with thermal phaseThermal the block widens to W = 6
// unknowns [uG, uL, alpha, gasMass, Tl, Tg] per cell - the mixture energy
// row R5 splits into the two phase rows
//   R4_i = clCap (Tl - Tl0)/dt + a kw (Tl - tw) + kid (Tl - Tg)
//          + sum_faces k_liquid (Tl_dn - Tl_up)      (receive capacity)
//   R5_i = cgCap (Tg - Tg0)/dt + (1-a) kw (Tg - tw) + kid (Tg - Tl)
//          + sum_faces k_gas (Tg_dn - Tg_up)         (receive capacity)
// with clCap = area dx a rhoL cL, cgCap = area dx ag rhoGcap cG (rhoGcap =
// m/(ag dx), the block's own gas-density carrier - cgCap = area m cG for
// ag > floor, so the gas capacity is holdup-independent), kid = h_i
// 6a(1-a)/d_i area dx the implicit interphase exchange and kw the wall
// conductance split a kw / (1-a) kw - the same closures the split 2n solve
// prices, now implicit. No latent term: the split 2n solve books none
// either - the wall phase change rides the holdup/gas-mass rows through
// the frozen gam (freezePhaseChangeSources, entering R2/R3 exactly like
// the mass-transfer source) and is reported through phaseHeat_ after the
// commit. The pressure law rides the capacity-weighted mixture temperature
// Tm = wL Tl + wG Tg with the weights frozen at Xc, so the momentum rows'
// dp/dT column splits into the dp/dTl / dp/dTg columns through the same
// face stencil.
void TwoFluidPipe::assembleFullyCoupled(double dt,
                                        const std::vector<double>& X,
                                        const std::vector<double>& Xold,
                                        const std::vector<double>& Xc,
                                        std::vector<double>& R,
                                        BlockTridiagonal& J,
                                        std::vector<double>& dvR,
                                        std::vector<double>& dvX,
                                        bool live) const
{
    const TwoFluidFluid& f = cfg_.fluid;
    const int n = n_;
    // 5.734 (PTCPL): W = 6 on the phaseThermal arm, 5 otherwise - the
    // single-temperature block stays byte-identical.
    const bool phBlock = cfg_.thermalOn && cfg_.thermal.phaseThermalOn;
    const int W = phBlock ? 6 : 5;
    R.assign(W * n, 0.0);
    J = BlockTridiagonal(n, W);
    J.setZero();

    static constexpr double kAgFloor = 1e-8;   // implicit-path gas-share floor
    static constexpr double kDegFloor = 1e-12; // explicit-path degeneracy floor
    const double mFloor = 1e-12 * f.rhoG;      // per-unit-area inertia floor
    const double area = M_PI * diameter_ * diameter_ / 4.0;

    // 5.734: the frozen capacity weights the mixture temperature riding the
    // pressure law uses (the same averaging the split 2n solve reports
    // through T_, evaluated at the frozen Xc state).
    std::vector<double> wLX(n, 0.5), wGX(n, 0.5);
    if (phBlock)
    {
        for (int i = 0; i < n; ++i)
        {
            const double aC = Xc[W * i + 2];
            const double mC = Xc[W * i + 3];
            const double agC = std::max(1.0 - aC, kAgFloor);
            const double clW = area * dxs_[i] * aC * f.rhoL * f.cL;
            const double rhoGC = mC > 0.0 ? mC / (agC * dxs_[i]) : f.rhoG;
            const double cgW = area * dxs_[i] * agC * rhoGC * f.cG;
            const double den = clW + cgW;
            wLX[i] = den > 0.0 ? clW / den : 0.5;
            wGX[i] = 1.0 - wLX[i];
        }
    }

    // ---- per-cell state at the new iterate X (regularised) ----
    std::vector<double> aX(n), agX(n), mX(n), rhoX(n), TX(n);
    std::vector<double> TlX(n), TgX(n);
    for (int i = 0; i < n; ++i)
    {
        aX[i] = X[W * i + 2];
        mX[i] = X[W * i + 3];
        if (phBlock)
        {
            TlX[i] = X[W * i + 4];
            TgX[i] = X[W * i + 5];
            TX[i] = wLX[i] * TlX[i] + wGX[i] * TgX[i];
        }
        else
            TX[i] = X[W * i + 4];
        agX[i] = std::max(1.0 - aX[i], kAgFloor);
        rhoX[i] = mX[i] / (agX[i] * dxs_[i]);
    }

    // 5.544/5.547 limiter on the five-row arm: identical to assembleImplicitPV
    // (limited slopes from the lagged coefficient state Xc, boundary faces
    // reconstructed from the linear-extrapolation ghost).
    const bool convOn = cfg_.sixEquation.convection;
    const int tvdLim = cfg_.sixEquation.limiter;
    const std::vector<double>& Xrec = Xc;
    std::vector<double> recG, recL, recA, slG, slL, slA;
    if (tvdLim > 0)
    {
        recG.resize(n);
        recL.resize(n);
        recA.resize(n);
        for (int i = 0; i < n; ++i)
        {
            recG[i] = Xrec[W * i + 0];
            recL[i] = Xrec[W * i + 1];
            recA[i] = Xrec[W * i + 2];
        }
        auto slopesOf = [&](const std::vector<double>& q)
        {
            std::vector<double> sl(n, 0.0);
            for (int i = 0; i < n; ++i)
            {
                const double qL = i == 0
                    ? (n > 1 ? 2.0 * q[0] - q[1] : q[0]) : q[i - 1];
                const double qR = i == n - 1
                    ? (n > 1 ? 2.0 * q[n - 1] - q[n - 2] : q[n - 1])
                    : q[i + 1];
                sl[i] = tvdLimitedSlope(tvdLim, qL, q[i], qR);
            }
            return sl;
        };
        slG = slopesOf(recG);
        slL = slopesOf(recL);
        slA = slopesOf(recA);
    }
    std::vector<double> cvG, cvGL, cvGS, cvGR, cvL, cvLL, cvLS, cvLR;
    if (convOn)
    {
        std::vector<double> xg(n), xl(n), cg(n), cl(n);
        for (int i = 0; i < n; ++i)
        {
            xg[i] = X[W * i + 0];
            xl[i] = X[W * i + 1];
            cg[i] = Xc[W * i + 0];
            cl[i] = Xc[W * i + 1];
        }
        auto buildConv = [&](const std::vector<double>& xv,
                             const std::vector<double>& xc,
                             const std::vector<double>& xr,
                             const std::vector<double>& sl,
                             std::vector<double>& c,
                             std::vector<double>& dl,
                             std::vector<double>& ds,
                             std::vector<double>& dr)
        {
            c.assign(n, 0.0);
            dl.assign(n, 0.0);
            ds.assign(n, 0.0);
            dr.assign(n, 0.0);
            if (tvdLim <= 0)
            {
                for (int i = 0; i < n; ++i)
                {
                    const double dx = dxs_[i];
                    const double xi = xv[i];
                    if (i == 0)
                    {
                        c[i] -= 0.5 * xi * xi / dx;
                        ds[i] -= xi / dx;
                    }
                    else if (0.5 * (xc[i - 1] + xc[i]) >= 0.0)
                    {
                        c[i] -= 0.5 * xv[i - 1] * xv[i - 1] / dx;
                        dl[i] -= xv[i - 1] / dx;
                    }
                    else
                    {
                        c[i] -= 0.5 * xi * xi / dx;
                        ds[i] -= xi / dx;
                    }
                    if (i == n - 1)
                    {
                        c[i] += 0.5 * xi * xi / dx;
                        ds[i] += xi / dx;
                    }
                    else if (0.5 * (xc[i] + xc[i + 1]) >= 0.0)
                    {
                        c[i] += 0.5 * xi * xi / dx;
                        ds[i] += xi / dx;
                    }
                    else
                    {
                        c[i] += 0.5 * xv[i + 1] * xv[i + 1] / dx;
                        dr[i] += xv[i + 1] / dx;
                    }
                }
                return;
            }
            for (int i = 0; i < n; ++i)
            {
                const double dx = dxs_[i];
                const double xi = xv[i];
                if (i == 0)
                {
                    const double val = xi - 0.5 * sl[0];
                    c[i] -= 0.5 * val * val / dx;
                    ds[i] -= val / dx;
                }
                else
                {
                    const double meanC
                        = 0.5 * ((xr[i - 1] + 0.5 * sl[i - 1])
                                 + (xr[i] - 0.5 * sl[i]));
                    if (meanC >= 0.0)
                    {
                        const double val = xv[i - 1] + 0.5 * sl[i - 1];
                        c[i] -= 0.5 * val * val / dx;
                        dl[i] -= val / dx;
                    }
                    else
                    {
                        const double val = xi - 0.5 * sl[i];
                        c[i] -= 0.5 * val * val / dx;
                        ds[i] -= val / dx;
                    }
                }
                if (i == n - 1)
                {
                    const double val = xi + 0.5 * sl[n - 1];
                    c[i] += 0.5 * val * val / dx;
                    ds[i] += val / dx;
                }
                else
                {
                    const double meanC
                        = 0.5 * ((xr[i] + 0.5 * sl[i])
                                 + (xr[i + 1] - 0.5 * sl[i + 1]));
                    if (meanC >= 0.0)
                    {
                        const double val = xi + 0.5 * sl[i];
                        c[i] += 0.5 * val * val / dx;
                        ds[i] += val / dx;
                    }
                    else
                    {
                        const double val = xv[i + 1] - 0.5 * sl[i + 1];
                        c[i] += 0.5 * val * val / dx;
                        dr[i] += val / dx;
                    }
                }
            }
        };
        buildConv(xg, cg, recG, slG, cvG, cvGL, cvGS, cvGR);
        buildConv(xl, cl, recL, slL, cvL, cvLL, cvLS, cvLR);
    }

    // ---- the LIVE EOS pressure p(alpha, mG, T) and its exact columns ----
    // Ideal gas is the default closure. With composition{ eos pengRobinson; }
    // the cell pressure is the same PR(state y, T, rhoG) the transient
    // realGasState/realGasPressureAg path uses, evaluated here at the block's
    // own TX (and agX/mX): dp/drho is the exact isothermal derivative
    // realGasState returns, dpdm = dpdrho/(ag dx), dpda = dpdrho*rho/ag, and
    // dpdT is the central difference of the same PR state in T (h = 1e-5 T).
    // 5.697: coupledFlash uses the coupled fixed-point PR pressure; fluidZones
    // feed the per-cell PR closure; no zone-table pressure falls back to the
    // ideal-gas formula.
    std::vector<double> pS(n), dpda(n, 0.0), dpdm(n, 0.0), dpdT(n, 0.0);
    if (cfg_.blackOilOn)
    {
        // 5.694: black-oil gas EOS inversion at the block's own
        // (mG, alpha, T): p = rhoGas^{-1}(rhoG, T), dp/dm and dp/dalpha from
        // the inverted dp/drho, dp/dT by a central difference of the same
        // inversion at the block's TX.
        for (int i = 0; i < n; ++i)
        {
            double dmd = 0.0, dda = 0.0;
            pS[i] = blackOilPressureAgAtT(i, mX[i], agX[i], TX[i],
                                          dmd, dda);
            dpdm[i] = dmd;
            if (1.0 - aX[i] > kAgFloor) dpda[i] = dda;
            const double h = 1e-5 * TX[i];
            double t1 = 0.0, t2 = 0.0, dTmp = 0.0;
            const double pP = blackOilPressureAgAtT(i, mX[i], agX[i],
                                                    TX[i] + h, t1, dTmp);
            const double pM = blackOilPressureAgAtT(i, mX[i], agX[i],
                                                    TX[i] - h, t2, dTmp);
            dpdT[i] = (pP - pM) / (2.0 * h);
        }
    }
    else if (cfg_.compositionRealGas)
    {
        for (int i = 0; i < n; ++i)
        {
            const double ag = agX[i];
            const std::vector<double> y = realGasCellY(i);
            if (!(mX[i] > 0.0))
            {
                // empty gas share: p -> 0 with dpdm = (R/M) T/(ag dx)
                const int nc = static_cast<int>(cfg_.compositionNames.size());
                pvt::Mixture mix;
                for (int k = 0; k < nc; ++k)
                    mix.add(pvt::requireComponent(cfg_.compositionNames[k]),
                            1.0);
                mix.setFractions(y);
                const double Rm = pvt::kGasConstant / mix.molarMass();
                dpdm[i] = Rm * TX[i] / (ag * dxs_[i]);
                dpdT[i] = mX[i] * Rm / (ag * dxs_[i]);
                continue;
            }
            const double rho = mX[i] / (ag * dxs_[i]);
            if (coupledFlashAtCell(i))
            {
                // 5.697: price the live coupled flash fixed point
                // p = p_PR(rho, T, y*(rho,T)) at the block iterate. Both
                // derivatives are central differences of the same coupled
                // map (the density probes warm-start from the accepted y),
                // so the composition response dy/drho and dy/dT is carried.
                const std::vector<double> z = realGasFeedZ(i);
                const CoupledFlashState st = coupledFlashAtRho(
                    i, z, TX[i], rho, y);
                if (!(st.p > 0.0))
                    cfFatal("twoFluid: composition coupledFlash: PR pressure"
                            " is not positive in cell " + std::to_string(i));
                pS[i] = st.p;
                const double h = 1.0e-6;
                const double rhoP = rho * (1.0 + h);
                const double rhoM = rho * (1.0 - h);
                const CoupledFlashState sp = coupledFlashAtRho(
                    i, z, TX[i], rhoP, st.y);
                const CoupledFlashState sm = coupledFlashAtRho(
                    i, z, TX[i], rhoM, st.y);
                if (!(sp.p > 0.0) || !(sm.p > 0.0))
                    cfFatal("twoFluid: composition coupledFlash: non-positive"
                            " PR pressure on a density probe in cell "
                            + std::to_string(i));
                const double dpdrho = (sp.p - sm.p) / (rhoP - rhoM);
                dpdm[i] = dpdrho / (ag * dxs_[i]);
                if (1.0 - aX[i] > kAgFloor) dpda[i] = dpdrho * rho / ag;
                const double hT = 1e-5 * TX[i];
                const CoupledFlashState sTp = coupledFlashAtRho(
                    i, z, TX[i] + hT, rho, st.y);
                const CoupledFlashState sTm = coupledFlashAtRho(
                    i, z, TX[i] - hT, rho, st.y);
                dpdT[i] = (sTp.p - sTm.p) / (2.0 * hT);
            }
            else
            {
                double p = 0.0, dpdrho = 0.0;
                realGasState(y, TX[i], rho, p, dpdrho);
                pS[i] = p;
                dpdm[i] = dpdrho / (ag * dxs_[i]);
                if (1.0 - aX[i] > kAgFloor) dpda[i] = dpdrho * rho / ag;
                const double h = 1e-5 * TX[i];
                double pP = 0.0, pM = 0.0, dTmp = 0.0;
                realGasState(y, TX[i] + h, rho, pP, dTmp);
                realGasState(y, TX[i] - h, rho, pM, dTmp);
                dpdT[i] = (pP - pM) / (2.0 * h);
            }
        }
    }
    else
    {
        for (int i = 0; i < n; ++i)
        {
            pS[i] = mX[i] * f.gasR * TX[i] / (agX[i] * dxs_[i]);
            if (1.0 - aX[i] > kAgFloor)
                dpda[i] = mX[i] * f.gasR * TX[i]
                        / (agX[i] * agX[i] * dxs_[i]);
            dpdm[i] = f.gasR * TX[i] / (agX[i] * dxs_[i]);
            dpdT[i] = mX[i] * f.gasR / (agX[i] * dxs_[i]);
        }
    }
    std::vector<double> dpdx(n);
    std::vector<double> Pf(n + 1);
    for (int j = 0; j <= n; ++j)
        Pf[j] = j == 0 ? pS[0]
              : (j == n ? pS[n - 1] : 0.5 * (pS[j - 1] + pS[j]));
    for (int i = 0; i < n; ++i)
        dpdx[i] = (Pf[i + 1] - Pf[i]) / dxs_[i];
    auto dPfA = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpda[0] : 0.0;
        if (j == n) return k == n - 1 ? dpda[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpda[j - 1] : 0.0)
             + (k == j ? 0.5 * dpda[j] : 0.0);
    };
    auto dPfM = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpdm[0] : 0.0;
        if (j == n) return k == n - 1 ? dpdm[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpdm[j - 1] : 0.0)
             + (k == j ? 0.5 * dpdm[j] : 0.0);
    };
    auto dPfT = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpdT[0] : 0.0;
        if (j == n) return k == n - 1 ? dpdT[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpdT[j - 1] : 0.0)
             + (k == j ? 0.5 * dpdT[j] : 0.0);
    };
    auto dpdxA = [&](int i, int k) -> double
    { return (dPfA(i + 1, k) - dPfA(i, k)) / dxs_[i]; };
    auto dpdxM = [&](int i, int k) -> double
    { return (dPfM(i + 1, k) - dPfM(i, k)) / dxs_[i]; };
    auto dpdxT = [&](int i, int k) -> double
    { return (dPfT(i + 1, k) - dPfT(i, k)) / dxs_[i]; };

    // 5.734: the six-row arm splits the momentum rows' dp/dT column into
    // the frozen-weight phase columns dp/dTl = wL dp/dTm and
    // dp/dTg = wG dp/dTm through the same face stencil.
    std::vector<double> dpdTl, dpdTg;
    if (phBlock)
    {
        dpdTl.resize(n);
        dpdTg.resize(n);
        for (int i = 0; i < n; ++i)
        {
            dpdTl[i] = dpdT[i] * wLX[i];
            dpdTg[i] = dpdT[i] * wGX[i];
        }
    }
    auto dPfTl = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpdTl[0] : 0.0;
        if (j == n) return k == n - 1 ? dpdTl[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpdTl[j - 1] : 0.0)
             + (k == j ? 0.5 * dpdTl[j] : 0.0);
    };
    auto dPfTg = [&](int j, int k) -> double
    {
        if (j == 0) return k == 0 ? dpdTg[0] : 0.0;
        if (j == n) return k == n - 1 ? dpdTg[n - 1] : 0.0;
        return (k == j - 1 ? 0.5 * dpdTg[j - 1] : 0.0)
             + (k == j ? 0.5 * dpdTg[j] : 0.0);
    };
    auto dpdxTl = [&](int i, int k) -> double
    { return (dPfTl(i + 1, k) - dPfTl(i, k)) / dxs_[i]; };
    auto dpdxTg = [&](int i, int k) -> double
    { return (dPfTg(i + 1, k) - dPfTg(i, k)) / dxs_[i]; };

    // ---- frozen coefficients at Xc ----
    std::vector<double> aC(n), mC(n), uGC(n), uLC(n), TC(n), slipC(n);
    std::vector<bool> noLiq(n), noGas(n);
    // 5.694: blackOil prices its frozen liquid density and equilibrium gas
    // fraction at Xc itself. The split closures read the stored member state
    // (which the pre-step explicit predictor has already moved); inside this
    // block the frozen Xc state is the only coherent lag.
    std::vector<double> boRhoL(n, 0.0), boWv(n, 0.0);
    if (cfg_.blackOilOn)
    {
        for (int i = 0; i < n; ++i)
        {
            const double agC = 1.0 - Xc[W * i + 2];
            const double mC0 = Xc[W * i + 3];
            const double TC0 = Xc[W * i + 4];
            double pOld = 0.0;
            if (agC > 1e-12 && mC0 > 0.0)
            {
                double dmd = 0.0, dda = 0.0;
                pOld = blackOilPressureAgAtT(i, mC0, agC, TC0, dmd, dda);
            }
            const pvt::BlackOilFluid fl = pvt::blackOilAtTemperature(
                cfg_.blackOilFluid, TC0);
            const pvt::BlackOilState st = pvt::evaluateBlackOil(fl, pOld);
            double rhoL = cfg_.fluid.rhoL, muL = cfg_.fluid.muL;
            pvt::blackOilLiquid(fl, st, rhoL, muL);
            if (!(rhoL > 0.0))
                cfFatal("twoFluid: blackOil: non-positive liquid density in"
                        " cell " + std::to_string(i));
            boRhoL[i] = rhoL;
            if (cfg_.blackOilRelaxation > 0.0)
            {
                const double mGas = fl.gasGravity * 0.0289647;
                const double rhoGasStd
                    = 101325.0 * mGas / (pvt::kGasConstant * 288.15);
                const double massPerOil = pvt::blackOilMassPerOilSm3(fl);
                if (!(massPerOil > 0.0))
                    cfFatal("twoFluid: blackOil: non-positive stream mass per"
                            " oil sm3 in cell " + std::to_string(i));
                boWv[i] = st.freeGas * rhoGasStd / massPerOil;
            }
        }
    }
    double mom = 0.0, mass = 0.0;
    for (int i = 0; i < n; ++i)
    {
        uGC[i] = Xc[W * i + 0];
        uLC[i] = Xc[W * i + 1];
        aC[i] = Xc[W * i + 2];
        mC[i] = Xc[W * i + 3];
        TC[i] = Xc[W * i + 4];
        slipC[i] = uGC[i] - uLC[i];
        noLiq[i] = aC[i] <= kDegFloor;
        noGas[i] = 1.0 - aC[i] <= kDegFloor;
        const double ag = 1.0 - aC[i];
        const double rg = ag > kDegFloor ? mC[i] / (ag * dxs_[i]) : f.rhoG;
        const double rlC = cfg_.blackOilOn ? boRhoL[i]
                                            : compositionLiquidDensity(i);
        mom += (ag * rg * uGC[i] + aC[i] * rlC * uLC[i]) * dxs_[i];
        mass += (ag * rg + aC[i] * rlC) * dxs_[i];
    }
    const double vMc = mass > 0 ? mom / mass : 0.0;

    double momX = 0.0, massX = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const double ag = 1.0 - aX[i];
        const double rg = ag > kDegFloor ? mX[i] / (ag * dxs_[i]) : f.rhoG;
        const double rlX = cfg_.blackOilOn ? boRhoL[i]
                                            : compositionLiquidDensity(i);
        momX += (ag * rg * X[W * i + 0] + aX[i] * rlX * X[W * i + 1])
              * dxs_[i];
        massX += (ag * rg + aX[i] * rlX) * dxs_[i];
    }
    const double vMtrue = massX > 0 ? momX / massX : 0.0;

    const bool depositFb = depositFeedbackOn();
    const bool fb = layerFeedbackOn();
    std::vector<double> Kc(n), cG(n), cL(n);
    for (int i = 0; i < n; ++i)
    {
        const double ag = 1.0 - aC[i];
        Kc[i] = interfacialDragC(i, std::abs(slipC[i]), ag)
              * std::abs(slipC[i]);
        const double d = fb ? dEff_[i] : diameter_;
        const double rr = depositFb ? depositRoughnessM() / d
                                    : relrough_[i];
        const double rg = ag > kDegFloor ? mC[i] / (ag * dxs_[i]) : f.rhoG;
        const double vg = std::abs(uGC[i]);
        cG[i] = vg == 0 ? 0.0
              : churchillFriction(rg * vg * d / gasViscosityAt(i), rr)
                  * 0.5 * rg * vg / d;
        const double vl = std::abs(uLC[i]);
        const double rlC = cfg_.blackOilOn ? boRhoL[i]
                                            : compositionLiquidDensity(i);
        cL[i] = vl == 0 ? 0.0
              : churchillFriction(rlC * vl * d / liquidViscosityAt(i), rr)
                  * 0.5 * rlC * vl / d;
    }

    auto faceSlipC = [&](int j)
    {
        return j == 0 ? slipC[0]
             : (j == n ? slipC[n - 1]
                       : 0.5 * (slipC[j - 1] + slipC[j]));
    };
    std::vector<double> qaF(n + 1), qbF(n + 1);
    for (int j = 0; j <= n; ++j)
    {
        const double s = faceSlipC(j);
        qaF[j] = s;
        qbF[j] = vMc - s;
    }

    auto faceAlpha = [&](int j, double& aL, double& aR)
    {
        if (j == 0)
        {
            aL = cfg_.inlet.alpha;
            aR = tvdLim > 0
                ? std::min(std::max(aX[0] - 0.5 * slA[0], 0.0), 1.0)
                : aX[0];
        }
        else if (j == n)
        {
            if (tvdLim > 0)
            {
                aL = std::min(std::max(aX[n - 1] + 0.5 * slA[n - 1], 0.0),
                              1.0);
                aR = aL;
            }
            else
            {
                aL = aX[n - 1];
                aR = aX[n - 1];
            }
        }
        else if (tvdLim > 0)
        {
            aL = std::min(std::max(aX[j - 1] + 0.5 * slA[j - 1], 0.0), 1.0);
            aR = std::min(std::max(aX[j] - 0.5 * slA[j], 0.0), 1.0);
        }
        else
        {
            aL = aX[j - 1];
            aR = aX[j];
        }
    };
    std::vector<double> Ff(n + 1), dFL(n + 1), dFR(n + 1);
    for (int j = 0; j <= n; ++j)
    {
        const double qa = qaF[j];
        const double qb = vMtrue - qa;
        double aL, aR;
        faceAlpha(j, aL, aR);
        const double fL = aL * (qb + qa * aL);
        const double fR = aR * (qb + qa * aR);
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        Ff[j] = 0.5 * (fL + fR) - 0.5 * lam * (aR - aL);
        dFL[j] = 0.5 * fpL + 0.5 * lam - (qa * fpL / lam) * (aR - aL);
        dFR[j] = 0.5 * fpR - 0.5 * lam - (qa * fpR / lam) * (aR - aL);
        if (j == n)
        {
            dFL[j] = fpL;
            dFR[j] = 0.0;
        }
        else if (j == 0)
        {
            dFL[j] = 0.0;
        }
    }
    // dF_j/dvM at the live iterate's vMtrue (the rank-one carrier column)
    std::vector<double> dFdvM(n + 1);
    for (int j = 0; j <= n; ++j)
    {
        const double qa = qaF[j];
        const double qb = vMtrue - qa;
        double aL, aR;
        faceAlpha(j, aL, aR);
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        const double dlam = (fpL + fpR) / lam;
        dFdvM[j] = 0.5 * (aL + aR) - 0.5 * dlam * (aR - aL);
    }

    std::vector<double> gvolF(n + 1), rhoUpF(n + 1);
    std::vector<int> sideF(n + 1);
    auto fFaceC = [&](int j) -> double
    {
        const double qa = qaF[j], qb = qbF[j];
        double aL, aR;
        if (j == 0)
        {
            aL = cfg_.inlet.alpha;
            aR = tvdLim > 0
                ? std::min(std::max(aC[0] - 0.5 * slA[0], 0.0), 1.0)
                : aC[0];
        }
        else if (j == n)
        {
            if (tvdLim > 0)
            {
                aL = std::min(std::max(aC[n - 1] + 0.5 * slA[n - 1], 0.0),
                              1.0);
                aR = aL;
            }
            else
            {
                aL = aC[n - 1];
                aR = aC[n - 1];
            }
        }
        else if (tvdLim > 0)
        {
            aL = std::min(std::max(aC[j - 1] + 0.5 * slA[j - 1], 0.0), 1.0);
            aR = std::min(std::max(aC[j] - 0.5 * slA[j], 0.0), 1.0);
        }
        else
        {
            aL = aC[j - 1];
            aR = aC[j];
        }
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR))
             - 0.5 * lam * (aR - aL);
    };
    for (int j = 0; j <= n; ++j)
    {
        gvolF[j] = vMtrue - Ff[j];
        const double gvolC = vMc - fFaceC(j);
        if (gvolC >= 0)
        {
            if (j == 0) { sideF[j] = -1; rhoUpF[j] = ghostGasDensity(cfg_.inlet, 0); }
            else { sideF[j] = j - 1; rhoUpF[j] = rhoX[j - 1]; }
        }
        else
        {
            if (j == n) { sideF[j] = -2; rhoUpF[j] = ghostGasDensity(cfg_.outlet, n_ - 1); }
            else { sideF[j] = j; rhoUpF[j] = rhoX[j]; }
        }
    }
    auto gmFace = [&](int j) { return rhoUpF[j] * gvolF[j]; };

    // ---- 5.548 (FULLCPL): energy-face enthalpy transport coefficients ----
    // The conservative receive-capacity phase-enthalpy flux on the step's
    // OWN face volume fluxes: liquid on Ff[j], gas on gvolF[j]. The upwind
    // donor of each phase is frozen at Xc (liquid on the sign of fFaceC,
    // gas on sideF); the coefficient k = area rho c |q| and the donor's gas
    // density ride the live X, with their derivatives written into row 5's
    // J0 (holding vM fixed: the vM part is the separate dvR column below).
    const double rhoLE = f.rhoL;
    const double cLE = f.cL, cGE = f.cG;
    std::vector<double> kLf(n + 1, 0.0), kGf(n + 1, 0.0);
    std::vector<double> sgnLf(n + 1, 0.0), sgnGf(n + 1, 0.0);
    std::vector<double> kLdal(n + 1, 0.0), kLdar(n + 1, 0.0);
    std::vector<double> kGdal(n + 1, 0.0), kGdar(n + 1, 0.0);
    std::vector<double> kGdml(n + 1, 0.0), kGdmr(n + 1, 0.0);
    std::vector<double> kL_dvM(n + 1, 0.0), kG_dvM(n + 1, 0.0);
    std::vector<bool> sideLleft(n + 1, true), sideGleft(n + 1, true);
    for (int j = 0; j <= n; ++j)
    {
        const double qLC = fFaceC(j);
        sideLleft[j] = qLC >= 0.0;
        sideGleft[j] = (sideF[j] == -1)
                    || (j > 0 && sideF[j] == j - 1);
        // liquid enthalpy capacity flux
        const double qL = Ff[j];
        sgnLf[j] = qL > 0.0 ? 1.0 : (qL < 0.0 ? -1.0 : 0.0);
        kLf[j] = area * rhoLE * cLE * std::abs(qL);
        kLdal[j] = area * rhoLE * cLE * sgnLf[j] * dFL[j];
        kLdar[j] = area * rhoLE * cLE * sgnLf[j] * dFR[j];
        kL_dvM[j] = area * rhoLE * cLE * sgnLf[j] * dFdvM[j];
        // gas enthalpy capacity flux (donor density live, upwind side frozen)
        const double qG = gvolF[j];
        const int dG = sideF[j];
        double rhoUp = f.rhoG;
        double drhoDa = 0.0, drhoDm = 0.0;
        if (dG == -1) rhoUp = ghostGasDensity(cfg_.inlet, 0);
        else if (dG == -2) rhoUp = ghostGasDensity(cfg_.outlet, n - 1);
        else if (dG >= 0 && dG < n)
        {
            rhoUp = rhoX[dG];
            if (1.0 - aX[dG] > kAgFloor) drhoDa = rhoX[dG] / agX[dG];
            drhoDm = 1.0 / (agX[dG] * dxs_[dG]);
        }
        sgnGf[j] = qG > 0.0 ? 1.0 : (qG < 0.0 ? -1.0 : 0.0);
        kGf[j] = area * cGE * rhoUp * std::abs(qG);
        const double absQG = std::abs(qG);
        kGdal[j] = area * cGE
                 * (rhoUp * sgnGf[j] * (-dFL[j])
                    + ((dG == j - 1 && j > 0) ? absQG * drhoDa : 0.0));
        kGdar[j] = area * cGE
                 * (rhoUp * sgnGf[j] * (-dFR[j])
                    + ((dG == j && j < n) ? absQG * drhoDa : 0.0));
        kGdml[j] = (dG == j - 1 && j > 0)
                 ? area * cGE * absQG * drhoDm : 0.0;
        kGdmr[j] = (dG == j && j < n)
                 ? area * cGE * absQG * drhoDm : 0.0;
        kG_dvM[j] = area * cGE * rhoUp * sgnGf[j] * (1.0 - dFdvM[j]);
    }
    std::vector<double> dvR5(n, 0.0);
    std::vector<double> dvR6(n, 0.0); // 5.734: gas-row rank-one carrier

    // ---- assemble the five rows per cell ----
    for (int i = 0; i < n; ++i)
    {
        const double uG = X[W * i + 0], uL = X[W * i + 1];
        const double a = aX[i], m = mX[i], T = TX[i];
        // 5.734: the six-row arm's phase temperatures at the iterate
        const double Tl = phBlock ? TlX[i] : 0.0;
        const double Tg = phBlock ? TgX[i] : 0.0;
        const double ag = agX[i], dx = dxs_[i];
        const double rhoL = cfg_.blackOilOn ? boRhoL[i]
                                            : compositionLiquidDensity(i);
        const double uG0 = Xold[W * i + 0], uL0 = Xold[W * i + 1];
        const double a0 = Xold[W * i + 2], m0 = Xold[W * i + 3];
        const double T0 = Xold[W * i + 4];
        const double Tl0 = phBlock ? Xold[W * i + 4] : 0.0;
        const double Tg0 = phBlock ? Xold[W * i + 5] : 0.0;
        const double dag = (1.0 - a > kAgFloor) ? -1.0 : 0.0;
        const double grav = kGravity * sinT_[i];
        const double mEff = std::max(m, mFloor * dx);

        // 5.691: the fullyCoupled block owns the transfer source on BOTH
        // massTransfer implicit arms. With implicit true the rate is the
        // declared Gamma = (mEq - m)/tau; with implicit false the same
        // fractional point update is priced in the block with tauEff =
        // tau + dt so dt*Gamma equals w*(mEq-m), w=dt/(tau+dt), and its
        // latent heat stays in the same Newton row (massTransferStep skips
        // fullyCoupled, so the source is never counted twice).
        const bool mtOn = cfg_.massTransferOn
                       && (cfg_.massTransferImplicit
                           || (cfg_.sixEquationOn
                               && cfg_.sixEquation.fullyCoupled))
                       && !noGas[i] && !noLiq[i];
        double mtGamma = 0.0, mtDgda = 0.0, mtDgdm = 0.0;
        if (mtOn)
        {
            const double wV = compWV_[i];
            const double tau = cfg_.massTransferImplicit
                                   ? cfg_.massTransferTau
                                   : cfg_.massTransferTau + dt;
            mtGamma = (wV * (m + rhoL * a * dx) - m) / tau;
            mtDgda = wV * rhoL * dx / tau;
            mtDgdm = (wV - 1.0) / tau;
        }

        // 5.694: black-oil solution-gas point exchange at tauEff=relax+dt
        const bool boOn = cfg_.blackOilOn
                       && cfg_.blackOilRelaxation > 0.0
                       && !noGas[i] && !noLiq[i];
        double boGamma = 0.0, boDgda = 0.0, boDgdm = 0.0;
        if (boOn)
        {
            const double tau = cfg_.blackOilRelaxation + dt;
            const double wV = boWv[i];
            boGamma = (wV * (m + rhoL * a * dx) - m) / tau;
            boDgda = wV * rhoL * dx / tau;
            boDgdm = (wV - 1.0) / tau;
        }

        double fgLive = 0.0, dfgdu = 0.0, dfgdrho = 0.0;
        double flLive = 0.0, dfldu = 0.0;
        double cDrag = 0.0, dDgdu = 0.0, dDgda = 0.0, dDgdm = 0.0;
        double dRhoDa = 0.0, dRhoDm = 0.0;
        if (live)
        {
            dRhoDa = (1.0 - a > kAgFloor) ? rhoX[i] / ag : 0.0;
            dRhoDm = 1.0 / (ag * dx);
            phaseFrictionAndSlopes(i, rhoX[i], gasViscosityAt(i), uG,
                                   fgLive, dfgdu, dfgdrho);
            double dflrho = 0.0;
            phaseFrictionAndSlopes(i, rhoL, liquidViscosityAt(i), uL,
                                   flLive, dfldu, dflrho);
            const double s = uG - uL;
            const double absS = std::abs(s);
            double dCdS = 0.0, dCdA = 0.0, dCdR = 0.0;
            cDrag = interfacialDragSlopes(i, absS, ag, rhoX[i],
                                          dCdS, dCdA, dCdR);
            dDgdu = 2.0 * cDrag * absS + absS * absS * dCdS;
            const double dCda = dag * dCdA + dCdR * dRhoDa;
            const double dCdm = dCdR * dRhoDm;
            dDgda = dCda * absS * s;
            dDgdm = dCdm * absS * s;
        }

        if (noGas[i])
        {
            R[W * i + 0] = uG - uL;
            J.D(i, 0, 0) = 1.0; J.D(i, 0, 1) = -1.0;
        }
        else if (live)
        {
            const double s = uG - uL;
            R[W * i + 0] = mEff / dx * (uG - uG0)
                         + dt * (ag * dpdx[i] + mEff / dx * grav
                                 + ag * fgLive
                                 + cDrag * std::abs(s) * s);
            J.D(i, 0, 0) = mEff / dx + dt * (ag * dfgdu + dDgdu);
            J.D(i, 0, 1) = -dt * dDgdu;
            J.D(i, 0, 2) = dt * (dag * (dpdx[i] + fgLive)
                                 + ag * dfgdrho * dRhoDa + dDgda);
            J.D(i, 0, 3) = (uG - uG0) / dx
                         + dt * (grav / dx + ag * dfgdrho * dRhoDm + dDgdm);
            // the live-pressure columns: ag * d dpdx / d state through the
            // same face stencil (5.548 adds the temperature column dpdT;
            // 5.734 splits it into the phase columns on the six-row arm)
            J.D(i, 0, 2) += dt * ag * dpdxA(i, i);
            J.D(i, 0, 3) += dt * ag * dpdxM(i, i);
            if (phBlock)
            {
                J.D(i, 0, 4) += dt * ag * dpdxTl(i, i);
                J.D(i, 0, 5) += dt * ag * dpdxTg(i, i);
            }
            else
                J.D(i, 0, 4) += dt * ag * dpdxT(i, i);
            if (i > 0)
            {
                J.L(i, 0, 2) = dt * ag * dpdxA(i, i - 1);
                J.L(i, 0, 3) = dt * ag * dpdxM(i, i - 1);
                if (phBlock)
                {
                    J.L(i, 0, 4) = dt * ag * dpdxTl(i, i - 1);
                    J.L(i, 0, 5) = dt * ag * dpdxTg(i, i - 1);
                }
                else
                    J.L(i, 0, 4) = dt * ag * dpdxT(i, i - 1);
            }
            if (i + 1 < n)
            {
                J.U(i, 0, 2) = dt * ag * dpdxA(i, i + 1);
                J.U(i, 0, 3) = dt * ag * dpdxM(i, i + 1);
                if (phBlock)
                {
                    J.U(i, 0, 4) = dt * ag * dpdxTl(i, i + 1);
                    J.U(i, 0, 5) = dt * ag * dpdxTg(i, i + 1);
                }
                else
                    J.U(i, 0, 4) = dt * ag * dpdxT(i, i + 1);
            }
        }
        else
        {
            R[W * i + 0] = mEff / dx * (uG - uG0)
                         + dt * (ag * dpdx[i] + mEff / dx * grav
                                 + ag * cG[i] * uG + Kc[i] * (uG - uL));
            J.D(i, 0, 0) = mEff / dx + dt * (ag * cG[i] + Kc[i]);
            J.D(i, 0, 1) = -dt * Kc[i];
            J.D(i, 0, 2) = dt * dag * (dpdx[i] + cG[i] * uG);
            J.D(i, 0, 3) = (uG - uG0) / dx + dt * grav / dx;
            J.D(i, 0, 2) += dt * ag * dpdxA(i, i);
            J.D(i, 0, 3) += dt * ag * dpdxM(i, i);
            if (phBlock)
            {
                J.D(i, 0, 4) += dt * ag * dpdxTl(i, i);
                J.D(i, 0, 5) += dt * ag * dpdxTg(i, i);
            }
            else
                J.D(i, 0, 4) += dt * ag * dpdxT(i, i);
            if (i > 0)
            {
                J.L(i, 0, 2) = dt * ag * dpdxA(i, i - 1);
                J.L(i, 0, 3) = dt * ag * dpdxM(i, i - 1);
                if (phBlock)
                {
                    J.L(i, 0, 4) = dt * ag * dpdxTl(i, i - 1);
                    J.L(i, 0, 5) = dt * ag * dpdxTg(i, i - 1);
                }
                else
                    J.L(i, 0, 4) = dt * ag * dpdxT(i, i - 1);
            }
            if (i + 1 < n)
            {
                J.U(i, 0, 2) = dt * ag * dpdxA(i, i + 1);
                J.U(i, 0, 3) = dt * ag * dpdxM(i, i + 1);
                if (phBlock)
                {
                    J.U(i, 0, 4) = dt * ag * dpdxTl(i, i + 1);
                    J.U(i, 0, 5) = dt * ag * dpdxTg(i, i + 1);
                }
                else
                    J.U(i, 0, 4) = dt * ag * dpdxT(i, i + 1);
            }
        }
        if (convOn && !noGas[i])
        {
            const double mc = mEff / dx;
            R[W * i + 0] += dt * mc * cvG[i];
            J.D(i, 0, 0) += dt * mc * cvGS[i];
            if (i > 0) J.L(i, 0, 0) += dt * mc * cvGL[i];
            if (i + 1 < n) J.U(i, 0, 0) += dt * mc * cvGR[i];
            J.D(i, 0, 3) += dt * cvG[i] / dx;
        }
        const bool mtMomSrc = mtOn
            && (cfg_.massTransferMomentum
                || cfg_.sixEquation.interphaseMomentum);
        if (mtMomSrc)
        {
            const bool evap = mtGamma > 0.0;
            const double uD = evap ? uL : uG;
            const double sG = mtGamma * uD;
            R[W * i + 0] -= dt * sG;
            if (!evap) J.D(i, 0, 0) -= dt * mtGamma;
            if (evap) J.D(i, 0, 1) -= dt * mtGamma;
            J.D(i, 0, 2) -= dt * uD * mtDgda;
            J.D(i, 0, 3) -= dt * uD * mtDgdm;
        }
        if (noLiq[i])
        {
            R[W * i + 1] = uL - uG;
            J.D(i, 1, 0) = -1.0; J.D(i, 1, 1) = 1.0;
        }
        else if (live)
        {
            const double s = uG - uL;
            R[W * i + 1] = a * rhoL * (uL - uL0)
                         + dt * (a * dpdx[i] + a * rhoL * grav
                                 + a * flLive
                                 - cDrag * std::abs(s) * s);
            J.D(i, 1, 0) = -dt * dDgdu;
            J.D(i, 1, 1) = a * rhoL + dt * (a * dfldu + dDgdu);
            J.D(i, 1, 2) = rhoL * (uL - uL0)
                         + dt * (dpdx[i] + rhoL * grav + flLive - dDgda);
            J.D(i, 1, 3) = -dt * dDgdm;
            J.D(i, 1, 2) += dt * a * dpdxA(i, i);
            J.D(i, 1, 3) += dt * a * dpdxM(i, i);
            if (phBlock)
            {
                J.D(i, 1, 4) += dt * a * dpdxTl(i, i);
                J.D(i, 1, 5) += dt * a * dpdxTg(i, i);
            }
            else
                J.D(i, 1, 4) += dt * a * dpdxT(i, i);
            if (i > 0)
            {
                J.L(i, 1, 2) = dt * a * dpdxA(i, i - 1);
                J.L(i, 1, 3) = dt * a * dpdxM(i, i - 1);
                if (phBlock)
                {
                    J.L(i, 1, 4) = dt * a * dpdxTl(i, i - 1);
                    J.L(i, 1, 5) = dt * a * dpdxTg(i, i - 1);
                }
                else
                    J.L(i, 1, 4) = dt * a * dpdxT(i, i - 1);
            }
            if (i + 1 < n)
            {
                J.U(i, 1, 2) = dt * a * dpdxA(i, i + 1);
                J.U(i, 1, 3) = dt * a * dpdxM(i, i + 1);
                if (phBlock)
                {
                    J.U(i, 1, 4) = dt * a * dpdxTl(i, i + 1);
                    J.U(i, 1, 5) = dt * a * dpdxTg(i, i + 1);
                }
                else
                    J.U(i, 1, 4) = dt * a * dpdxT(i, i + 1);
            }
        }
        else
        {
            R[W * i + 1] = a * rhoL * (uL - uL0)
                         + dt * (a * dpdx[i] + a * rhoL * grav
                                 + a * cL[i] * uL + Kc[i] * (uL - uG));
            J.D(i, 1, 0) = -dt * Kc[i];
            J.D(i, 1, 1) = a * rhoL + dt * (a * cL[i] + Kc[i]);
            J.D(i, 1, 2) = rhoL * (uL - uL0)
                         + dt * (dpdx[i] + rhoL * grav + cL[i] * uL);
            J.D(i, 1, 3) = 0.0;
            J.D(i, 1, 2) += dt * a * dpdxA(i, i);
            J.D(i, 1, 3) = dt * a * dpdxM(i, i);
            if (phBlock)
            {
                J.D(i, 1, 4) += dt * a * dpdxTl(i, i);
                J.D(i, 1, 5) += dt * a * dpdxTg(i, i);
            }
            else
                J.D(i, 1, 4) += dt * a * dpdxT(i, i);
            if (i > 0)
            {
                J.L(i, 1, 2) = dt * a * dpdxA(i, i - 1);
                J.L(i, 1, 3) = dt * a * dpdxM(i, i - 1);
                if (phBlock)
                {
                    J.L(i, 1, 4) = dt * a * dpdxTl(i, i - 1);
                    J.L(i, 1, 5) = dt * a * dpdxTg(i, i - 1);
                }
                else
                    J.L(i, 1, 4) = dt * a * dpdxT(i, i - 1);
            }
            if (i + 1 < n)
            {
                J.U(i, 1, 2) = dt * a * dpdxA(i, i + 1);
                J.U(i, 1, 3) = dt * a * dpdxM(i, i + 1);
                if (phBlock)
                {
                    J.U(i, 1, 4) = dt * a * dpdxTl(i, i + 1);
                    J.U(i, 1, 5) = dt * a * dpdxTg(i, i + 1);
                }
                else
                    J.U(i, 1, 4) = dt * a * dpdxT(i, i + 1);
            }
        }
        if (convOn && !noLiq[i])
        {
            const double mc = a * rhoL;
            R[W * i + 1] += dt * mc * cvL[i];
            J.D(i, 1, 1) += dt * mc * cvLS[i];
            if (i > 0) J.L(i, 1, 1) += dt * mc * cvLL[i];
            if (i + 1 < n) J.U(i, 1, 1) += dt * mc * cvLR[i];
            J.D(i, 1, 2) += dt * rhoL * cvL[i];
        }
        if (mtMomSrc)
        {
            const bool evap = mtGamma > 0.0;
            const double uD = evap ? uL : uG;
            const double sG = mtGamma * uD;
            R[W * i + 1] += dt * sG;
            if (!evap) J.D(i, 1, 0) += dt * mtGamma;
            if (evap) J.D(i, 1, 1) += dt * mtGamma;
            J.D(i, 1, 2) += dt * uD * mtDgda;
            J.D(i, 1, 3) += dt * uD * mtDgdm;
        }

        // R3 holdup row
        R[W * i + 2] = a - a0 + dt / dx * (Ff[i + 1] - Ff[i]);
        J.D(i, 2, 2) = 1.0 + dt / dx * (dFL[i + 1] - dFR[i]);
        if (i > 0) J.L(i, 2, 2) = -dt / dx * dFL[i];
        if (i + 1 < n) J.U(i, 2, 2) = dt / dx * dFR[i + 1];

        // R4 gas-mass row
        R[W * i + 3] = noGas[i] ? m
                                 : m - m0 + dt * (gmFace(i + 1) - gmFace(i));
        if (noGas[i])
        {
            J.D(i, 3, 3) = 1.0;
        }
        else
        {
            auto dgmA = [&](int j, int k) -> double
            {
                const double dF = (k == j) ? dFR[j]
                              : (k == j - 1 ? dFL[j] : 0.0);
                double v = -rhoUpF[j] * dF;
                if (sideF[j] == k)
                {
                    const double dra = (1.0 - aX[k] > kAgFloor)
                        ? mX[k] / (agX[k] * agX[k] * dxs_[k]) : 0.0;
                    v += gvolF[j] * dra;
                }
                return v;
            };
            auto dgmM = [&](int j, int k) -> double
            {
                return sideF[j] == k ? gvolF[j] / (agX[k] * dxs_[k]) : 0.0;
            };
            J.D(i, 3, 2) = dt * (dgmA(i + 1, i) - dgmA(i, i));
            J.D(i, 3, 3) = 1.0 + dt * (dgmM(i + 1, i) - dgmM(i, i));
            if (i > 0)
            {
                J.L(i, 3, 2) = dt * (dgmA(i + 1, i - 1) - dgmA(i, i - 1));
                J.L(i, 3, 3) = dt * (dgmM(i + 1, i - 1) - dgmM(i, i - 1));
            }
            if (i + 1 < n)
            {
                J.U(i, 3, 2) = dt * (dgmA(i + 1, i + 1) - dgmA(i, i + 1));
                J.U(i, 3, 3) = dt * (dgmM(i + 1, i + 1) - dgmM(i, i + 1));
            }
        }
        if (mtOn)
        {
            R[W * i + 2] += dt * mtGamma / (rhoL * dx);
            R[W * i + 3] -= dt * mtGamma;
            J.D(i, 2, 2) += dt * mtDgda / (rhoL * dx);
            J.D(i, 2, 3) += dt * mtDgdm / (rhoL * dx);
            J.D(i, 3, 2) -= dt * mtDgda;
            J.D(i, 3, 3) -= dt * mtDgdm;
        }
        if (boOn)
        {
            R[W * i + 2] += dt * boGamma / (rhoL * dx);
            R[W * i + 3] -= dt * boGamma;
            J.D(i, 2, 2) += dt * boDgda / (rhoL * dx);
            J.D(i, 2, 3) += dt * boDgdm / (rhoL * dx);
            J.D(i, 3, 2) -= dt * boDgda;
            J.D(i, 3, 3) -= dt * boDgdm;
        }
        // 5.696: frozen hydrate gas sink in R4 and latent sources in R5
        if (cfg_.hydrateOn
            && static_cast<int>(fcpHydrateDh_.size()) == n_)
        {
            const double sink = cfg_.hydrate.gasContent * aC[i]
                              * fcpHydrateDh_[i] * dx;
            R[W * i + 3] += sink;
        }

        // 5.734 (PTCPL): the frozen wall phase-change gam on the six-row
        // arm (the same linearisation freezePhaseChangeSources priced at
        // the step's start state) enters the holdup row as the
        // liquid-equivalent volume transfer and the gas-mass row as the
        // vapour source - the split stage-1 update, now implicit in the
        // block. Cells the freeze skipped (no gas share, no phase change)
        // carry 0/0 and source nothing.
        if (phBlock && (fcpGam0_[i] != 0.0 || fcpGam1_[i] != 0.0))
        {
            const double gam = fcpGam0_[i] + fcpGam1_[i] * a;
            R[W * i + 2] += dt * gam / (rhoL * dx);
            R[W * i + 3] -= dt * gam;
            J.D(i, 2, 2) += dt * fcpGam1_[i] / (rhoL * dx);
            J.D(i, 3, 2) -= dt * fcpGam1_[i];
        }

        const double agRaw = 1.0 - a;
        const double rhoGcap = agRaw > kDegFloor ? m / (agRaw * dx) : f.rhoG;
        const double tw = cfg_.formationOn ? formT_[i][0]
                                           : wallTemperatureAt(i, t_ + dt);
        const double kw = wallConductancePerLength(i) * dx;
        if (phBlock)
        {
            // ---- 5.734: the two phase-energy rows ----
            // R4 liquid / R5 gas: own capacity storage, holdup-weighted
            // wall conductance a kw / (1-a) kw, implicit interphase
            // exchange kid, own receive-capacity phase-enthalpy advection
            // on the two adjacent faces. No latent source: the split 2n
            // solve books none either - the wall phase change is the gam
            // above plus the post-commit phaseHeat_ report.
            auto addPhaseFace = [&](int j, bool gas)
            {
                const bool left = gas ? sideGleft[j] : sideLleft[j];
                const int up = left ? j - 1 : j;
                const int dn = left ? j : j - 1;
                if (dn != i) return;
                const int row = gas ? 5 : 4;
                const bool upIn = up >= 0 && up < n;
                const double Tup = upIn
                    ? (gas ? TgX[up] : TlX[up])
                    : (up < 0 ? cfg_.inlet.temperature
                              : cfg_.outlet.temperature);
                const double dT = (gas ? Tg : Tl) - Tup;
                const double k = gas ? kGf[j] : kLf[j];
                R[W * i + row] += k * dT;
                J.D(i, row, row) += k;
                if (upIn && up != i)
                {
                    if (up == i - 1) J.L(i, row, row) -= k;
                    else if (up == i + 1) J.U(i, row, row) -= k;
                }
                auto addCol = [&](int kc, int col, double val)
                {
                    if (val == 0.0 || kc < 0 || kc >= n) return;
                    if (kc == i) J.D(i, row, col) += val;
                    else if (kc == i - 1) J.L(i, row, col) += val;
                    else if (kc == i + 1) J.U(i, row, col) += val;
                };
                if (gas)
                {
                    addCol(j - 1, 2, kGdal[j] * dT);
                    addCol(j, 2, kGdar[j] * dT);
                    addCol(j - 1, 3, kGdml[j] * dT);
                    addCol(j, 3, kGdmr[j] * dT);
                    dvR6[i] += kG_dvM[j] * dT;
                }
                else
                {
                    addCol(j - 1, 2, kLdal[j] * dT);
                    addCol(j, 2, kLdar[j] * dT);
                    dvR5[i] += kL_dvM[j] * dT;
                }
            };
            const double kid = cfg_.thermal.interphaseHtc
                             * (6.0 * a * agRaw
                                / cfg_.thermal.interfacialDiameter)
                             * area * dx;
            const double dkidDa = cfg_.thermal.interphaseHtc
                * (6.0 * (1.0 - 2.0 * a)
                   / cfg_.thermal.interfacialDiameter) * area * dx;
            const double clCap = area * dx * a * rhoL * f.cL;
            if (clCap <= 0.0)
            {
                // capacity pin, the same convention the 2n solve's cl == 0
                // arm uses (the phase temperature holds its old value)
                R[W * i + 4] = Tl - Tl0;
                J.D(i, 4, 4) = 1.0;
            }
            else
            {
                const double gwl = a * kw;
                R[W * i + 4] = clCap / dt * (Tl - Tl0)
                             + gwl * (Tl - tw) + kid * (Tl - Tg);
                J.D(i, 4, 4) = clCap / dt + gwl + kid;
                J.D(i, 4, 5) = -kid;
                J.D(i, 4, 2) = area * dx * rhoL * f.cL / dt * (Tl - Tl0)
                             + kw * (Tl - tw) + dkidDa * (Tl - Tg);
                addPhaseFace(i, false);
                addPhaseFace(i + 1, false);
            }
            const double cgCap = area * dx * agRaw * rhoGcap * f.cG;
            if (cgCap <= 0.0)
            {
                // empty gas share: pin (mirrors the 2n solve's cg == 0 arm)
                R[W * i + 5] = Tg - Tg0;
                J.D(i, 5, 5) = 1.0;
            }
            else
            {
                const double gwg = agRaw * kw;
                R[W * i + 5] = cgCap / dt * (Tg - Tg0)
                             + gwg * (Tg - tw) + kid * (Tg - Tl);
                J.D(i, 5, 5) = cgCap / dt + gwg + kid;
                J.D(i, 5, 4) = -kid;
                // cgCap = area m cG for agRaw > floor (the block's own
                // gas-density carrier): no alpha column on the storage,
                // the wall/interphase terms carry d/da; the degenerate
                // fallback rhoGcap = rhoG keeps its alpha column.
                J.D(i, 5, 2) = -kw * (Tg - tw) + dkidDa * (Tg - Tl);
                if (agRaw <= kDegFloor)
                    J.D(i, 5, 2) += -area * dx * f.rhoG * f.cG / dt
                                  * (Tg - Tg0);
                J.D(i, 5, 3) = area * f.cG / dt * (Tg - Tg0);
                addPhaseFace(i, true);
                addPhaseFace(i + 1, true);
            }
        }
        else
        {
            // R5 energy row: capacity storage + wall exchange + latent heat
            const double cap = area * dx
                             * (a * rhoL * f.cL + agRaw * rhoGcap * f.cG);
            R[W * i + 4] = cap / dt * (T - T0) + kw * (T - tw);
            J.D(i, 4, 4) = cap / dt + kw;
            if (agRaw > kDegFloor)
            {
                J.D(i, 4, 2) = area * dx * rhoL * f.cL / dt * (T - T0);
                J.D(i, 4, 3) = area * f.cG / dt * (T - T0);
            }
            else
            {
                J.D(i, 4, 2)
                    = area * dx * (rhoL * f.cL - f.rhoG * f.cG) / dt
                    * (T - T0);
            }
            if (mtOn && cfg_.massTransferLatentHeat > 0.0)
            {
                const double L = cfg_.massTransferLatentHeat;
                R[W * i + 4] += L * mtGamma * area;
                J.D(i, 4, 2) += L * mtDgda * area;
                J.D(i, 4, 3) += L * mtDgdm * area;
            }
            // 5.679 (K4 FEEDCPL): the distributed feed arrives at its
            // declared temperature - the same conductance feedHeatK_ (W/K)
            // to T_inj that thermalStep adds to the default energy row
            // (5.551 FEEDSRC), now on the coupled energy residual with its
            // exact T diagonal column.
            if (cfg_.distFeedOn && !feedHeatK_.empty()
                && feedHeatK_[i] > 0.0)
            {
                R[W * i + 4] += feedHeatK_[i] * T - feedHeatW_[i];
                J.D(i, 4, 4) += feedHeatK_[i];
            }
            if (cfg_.hydrateOn
                && static_cast<int>(fcpHydrateDh_.size()) == n_)
                R[W * i + 4] -= cfg_.hydrate.latentHeat * aC[i]
                              * fcpHydrateDh_[i] * area * dx / dt;
            if (cfg_.waxOn && static_cast<int>(fcpWaxDw_.size()) == n_)
                R[W * i + 4] -= cfg_.wax.latentHeat * aC[i]
                              * fcpWaxDw_[i] * area * dx / dt;
            if (cfg_.freezeoutOn
                && static_cast<int>(fcpFreezeDw_.size()) == n_)
                R[W * i + 4] -= cfg_.freezeout.latentHeat * aC[i]
                              * fcpFreezeDw_[i] * area * dx / dt;
            // receiver-capacity phase enthalpy advection on the two
            // adjacent faces (only the downstream cell receives; the
            // donor's capacity loss is its own outflux)
            auto addEnergyFace = [&](int j, bool gas, double k,
                                     double dLeft, double dMLeft,
                                     double dRight, double dMRight,
                                     double dvM)
            {
                const bool left = gas ? sideGleft[j] : sideLleft[j];
                const int up = left ? j - 1 : j;
                const int dn = left ? j : j - 1;
                if (dn != i) return;
                const bool upIn = up >= 0 && up < n;
                const double Tup = upIn
                    ? TX[up]
                    : (up < 0 ? cfg_.inlet.temperature
                              : cfg_.outlet.temperature);
                const double dT = T - Tup;
                R[W * i + 4] += k * dT;
                J.D(i, 4, 4) += k;
                if (upIn && up != i)
                {
                    if (up == i - 1) J.L(i, 4, 4) -= k;
                    else if (up == i + 1) J.U(i, 4, 4) -= k;
                }
                auto addCol = [&](int kc, int col, double val)
                {
                    if (val == 0.0 || kc < 0 || kc >= n) return;
                    if (kc == i) J.D(i, 4, col) += val;
                    else if (kc == i - 1) J.L(i, 4, col) += val;
                    else if (kc == i + 1) J.U(i, 4, col) += val;
                };
                addCol(j - 1, 2, dLeft * dT);
                addCol(j - 1, 3, dMLeft * dT);
                addCol(j, 2, dRight * dT);
                addCol(j, 3, dMRight * dT);
                dvR5[i] += dvM * dT;
            };
            // left face j = i, right face j = i + 1
            addEnergyFace(i, false, kLf[i], kLdal[i], 0.0, kLdar[i], 0.0,
                          kL_dvM[i]);
            addEnergyFace(i, true, kGf[i], kGdal[i], kGdml[i], kGdar[i],
                          kGdmr[i], kG_dvM[i]);
            addEnergyFace(i + 1, false, kLf[i + 1], kLdal[i + 1], 0.0,
                          kLdar[i + 1], 0.0, kL_dvM[i + 1]);
            addEnergyFace(i + 1, true, kGf[i + 1], kGdal[i + 1],
                          kGdml[i + 1], kGdar[i + 1], kGdmr[i + 1],
                          kG_dvM[i + 1]);
        }
    }

    // ---- the rank-one mixture-velocity coupling ----
    dvR.assign(W * n, 0.0);
    dvX.assign(W * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        if (!noGas[i])
        {
            dvR[W * i + 2]
                = dt / dxs_[i] * (dFdvM[i + 1] - dFdvM[i]);
            dvR[W * i + 3]
                = dt * (rhoUpF[i + 1] * (1.0 - dFdvM[i + 1])
                       - rhoUpF[i] * (1.0 - dFdvM[i]));
        }
        dvR[W * i + 4] = dvR5[i];
        if (phBlock) dvR[W * i + 5] = dvR6[i];
        if (massX > 0.0)
        {
            const double d = dxs_[i];
            const double rlD = cfg_.blackOilOn ? boRhoL[i]
                                                : compositionLiquidDensity(i);
            dvX[W * i + 0] = mX[i] / massX;
            dvX[W * i + 1] = aX[i] * rlD * d / massX;
            dvX[W * i + 2] = rlD * d * (X[W * i + 1] - vMtrue) / massX;
            dvX[W * i + 3] = (X[W * i + 0] - vMtrue) / massX;
            dvX[W * i + 4] = 0.0; // vM does not depend on T
            if (phBlock) dvX[W * i + 5] = 0.0;
        }
    }
}

// 5.734 (PTCPL): freeze the wall boiling/condensation linearisation for the
// six-row phaseThermal block. The saturation pair is read at the step's
// start cell pressures - the block's own EOS state p(gasMass_, alpha_),
// the same pressure the pressure law solves for (the split stage-1 keeps
// the hydraulic nodePressure() reconstruction, which carries no EOS
// compression and would freeze a stale tsat on the implicitPV arm); the
// curve / eos / declared constant route prices it (the flash route is a
// composition arm the block rejects), then per cell
//   gam = fcpGam0_ + fcpGam1_ * alpha
// with the dt capacity caps the split stage-1 prices - the comparisons
// c1 (tw - tsatB) > rhoL dx/dt and c2 (tsatD - tw) > rhoG dx/dt are
// holdup-independent, so the branch cannot flip inside the Newton loop, and
// the cells without a gas share carry 0/0 (the gas-mass row is pinned
// there). Called from step() at the old committed state - the same point
// freezeFullyCoupledReactions prices its sources, so the frozen state is
// the Xc the assembler freezes its other secants at. The assembler reads
// fcpGam0_/fcpGam1_ in the holdup/gas-mass rows; the driver's post-commit
// phase report replays the same linearisation on the committed alpha, so
// the reported latent heat is exactly the source the block booked.
void TwoFluidPipe::freezePhaseChangeSources(double dt)
{
    const TwoFluidThermal& th = cfg_.thermal;
    const int n = n_;
    std::vector<double> tsB(n, th.saturationTemperature);
    std::vector<double> tsD(n, th.saturationTemperature);
    if (th.saturationCurveOn)
    {
        const std::vector<double> pc = cellPressure();
        const std::vector<double>& cp = th.saturationCurveP;
        const std::vector<double>& ct = th.saturationCurveT;
        for (int i = 0; i < n; ++i)
        {
            const double x = pc[i];
            if (!(x > cp.front())) continue;
            if (x >= cp.back())
            {
                tsB[i] = ct.back();
                tsD[i] = ct.back();
                continue;
            }
            std::size_t k = 1;
            while (k + 1 < cp.size() && cp[k] < x) ++k;
            const double w = (x - cp[k - 1]) / (cp[k] - cp[k - 1]);
            tsB[i] = ct[k - 1] + w * (ct[k] - ct[k - 1]);
            tsD[i] = tsB[i];
        }
    }
    else if (th.saturationEosOn)
    {
        const std::vector<double> pc = cellPressure();
        for (int i = 0; i < n; ++i)
        {
            const double x = pc[i];
            tsB[i] = prSaturationTemperature(x, th.satEosTc, th.satEosPc,
                                             th.satEosOmega, i);
            tsD[i] = tsB[i];
        }
    }
    fcpGam0_.assign(n, 0.0);
    fcpGam1_.assign(n, 0.0);
    const double area = M_PI * diameter_ * diameter_ / 4.0;
    const double wallPerLen = M_PI * diameter_;
    for (int i = 0; i < n; ++i)
    {
        const double tw = cfg_.formationOn ? formT_[i][0]
                                           : wallTemperatureAt(i, t_ + dt);
        const double a = alpha_[i];
        if (tw > tsB[i] && a > 0.0)
        {
            // boiling: gam = c1 (tw - tsB) a, capped at rhoL dx / dt (the
            // cap comparison is holdup-independent, so the frozen branch
            // cannot flip inside the Newton loop)
            const double c1 = th.boilingHtc * wallPerLen * dxs_[i]
                            / (th.latentHeat * area);
            const double capR = compositionLiquidDensity(i) * dxs_[i] / dt;
            fcpGam1_[i] = c1 * (tw - tsB[i]) > capR
                        ? capR : c1 * (tw - tsB[i]);
        }
        else if (tw < tsD[i] && a < 1.0 && 1.0 - a > 1e-12)
        {
            // condensation: gam = -c2 (tsatD - tw) (1 - a), capped at
            // -rhoG dx / dt (holdup-independent, same argument)
            const double c2 = th.condensationHtc * wallPerLen * dxs_[i]
                            / (th.latentHeat * area);
            const double capR = cellGasDensity(i) * dxs_[i] / dt;
            const double k = c2 * (tsD[i] - tw);
            if (k > capR)
            {
                fcpGam0_[i] = -capR;
                fcpGam1_[i] = capR;
            }
            else
            {
                fcpGam0_[i] = -k;
                fcpGam1_[i] = k;
            }
        }
    }
}

// 5.548 (FULLCPL, P0-1): the five-row damped block-Newton driver. Same
// protocol as sixEquationImplicitCorrect (cold start from Xold, frozen
// coefficients at Xc = Xold, exact Newton on that frozen residual, Armijo
// backtracking on the scaled residual infinity norm, Sherman-Morrison for
// the rank-one vM column, loud refusal on singular pivots / stalls /
// exhausted budget), with the fifth unknown T and its positivity guard on
// trial points (T clamped to 1e-3 K). On convergence it commits
// uG_/uL_/alpha_/gasMass_/T_, the slip state, vM_, the step's face fluxes,
// the transfer delta and the wall-heat report; the split thermalStep is
// skipped for this deck (the energy row already advanced T).
// 5.734 (PTCPL): with thermal phaseThermal the block is the six-row arm
// (W = 6, unknowns [uG, uL, alpha, gasMass, Tl, Tg]): freezePhaseChangeSources
// prices the wall boiling/condensation linearisation first, TlOld/TgOld carry
// the old-time phase temperatures, both phase temperatures get the 1e-3 K
// positivity guard, and the commit fills Tl_/Tg_/T_ (the capacity-weighted
// mixture temperature the readers report), the phase gam report and the
// split wall-heat report.
void TwoFluidPipe::sixEquationFullyCoupledCorrect(
    double dt,
    const std::vector<double>& aOld,
    const std::vector<double>& mOld,
    const std::vector<double>& uGOld,
    const std::vector<double>& uLOld,
    const std::vector<double>& TOld,
    const std::vector<double>& TlOld,
    const std::vector<double>& TgOld)
{
    // 5.692: the five-row block prices the same wall conductance
    // wallConductancePerLength() thermalStep uses; refresh htc_ from the
    // current (post-transport) state and hold it frozen as the step's wall
    // secant.
    if (cfg_.thermal.htcOn) refreshFilmCoefficients();
    const TwoFluidFluid& f = cfg_.fluid;
    const TwoFluidSixEquation& se = cfg_.sixEquation;
    const int n = n_;
    const bool phBlock = cfg_.thermalOn && cfg_.thermal.phaseThermalOn;
    const int W = phBlock ? 6 : 5;

    std::vector<double> Xold(W * n), X(W * n);
    for (int i = 0; i < n; ++i)
    {
        Xold[W * i + 0] = uGOld[i];
        Xold[W * i + 1] = uLOld[i];
        Xold[W * i + 2] = aOld[i];
        Xold[W * i + 3] = mOld[i];
        if (phBlock)
        {
            Xold[W * i + 4] = TlOld[i];
            Xold[W * i + 5] = TgOld[i];
        }
        else
            Xold[W * i + 4] = TOld[i];
    }
    X = Xold;

    double su = 1.0, sT = 1.0, sTl = 1.0, sTg = 1.0;
    for (int i = 0; i < n; ++i)
    {
        su = std::max(su, std::abs(X[W * i + 0]));
        su = std::max(su, std::abs(X[W * i + 1]));
        if (phBlock)
        {
            sTl = std::max(sTl, std::abs(X[W * i + 4]));
            sTg = std::max(sTg, std::abs(X[W * i + 5]));
        }
        else
            sT = std::max(sT, std::abs(X[W * i + 4]));
    }
    const double dxMin = *std::min_element(dxs_.begin(), dxs_.end());
    std::vector<double> sc(W);
    if (phBlock)
        sc = {su, su, 1.0, std::max(1e-30, f.rhoG * dxMin), sTl, sTg};
    else
        sc = {su, su, 1.0, std::max(1e-30, f.rhoG * dxMin), sT};

    std::vector<double> R, Rt, dX, dvR, dvX, dvRt, dvXt, x0, y;
    BlockTridiagonal J, Jt;
    const std::vector<double> Xc = X;
    const bool live = se.liveClosures;
    assembleFullyCoupled(dt, X, Xold, Xc, R, J, dvR, dvX, live);
    std::vector<double> S(W, 1e-30);
    for (int i = 0; i < n; ++i)
        for (int r = 0; r < W; ++r)
            for (int c = 0; c < W; ++c)
                S[r] = std::max(S[r], std::abs(J.D(i, r, c)) * sc[c]);
    auto normR = [&](const std::vector<double>& Rv)
    {
        double v = 0.0;
        for (int i = 0; i < n; ++i)
            for (int r = 0; r < W; ++r)
                v = std::max(v, std::abs(Rv[W * i + r]) / S[r]);
        return v;
    };
    bool conv = false;
    {
        for (int it = 0; it < se.newtonMaxIter; ++it)
        {
            std::vector<double> negR(W * n);
            for (int k = 0; k < W * n; ++k) negR[k] = -R[k];
            const SolverReport rep = solveBlockTridiagonal(J, negR, x0);
            if (!rep.converged)
                cfFatal("twoFluid: fullyCoupled hit a singular pivot block - "
                        "reduce dt");
            if (!(rep.finalResidual <= 1e-6 * (rep.initialResidual + 1.0)))
                cfFatal("twoFluid: fullyCoupled block solve residual degraded"
                        " - reduce dt");
            const SolverReport rep2 = solveBlockTridiagonal(J, dvR, y);
            if (!rep2.converged)
                cfFatal("twoFluid: fullyCoupled rank-one column hit a"
                        " singular pivot block - reduce dt");
            double cy = 0.0, cx = 0.0;
            for (int k = 0; k < W * n; ++k)
            {
                cy += dvX[k] * y[k];
                cx += dvX[k] * x0[k];
            }
            const double denom = 1.0 + cy;
            if (std::abs(denom) < 1e-14)
                cfFatal("twoFluid: fullyCoupled rank-one update is singular -"
                        " reduce dt");
            dX.resize(W * n);
            for (int k = 0; k < W * n; ++k)
                dX[k] = x0[k] - y[k] * cx / denom;

            const double phi0 = normR(R);
            const double phiFloor = 10.0 * se.newtonTol;
            if (phi0 <= phiFloor) { conv = true; break; }
            double lam = 1.0;
            std::vector<double> Xt(W * n);
            for (int ls = 0; ls < 6; ++ls)
            {
                for (int i = 0; i < n; ++i)
                {
                    for (int k = 0; k < W; ++k)
                        Xt[W * i + k] = X[W * i + k] + lam * dX[W * i + k];
                    Xt[W * i + 2] = std::min(std::max(Xt[W * i + 2], 1e-6),
                                             1.0 - 1e-6);
                    Xt[W * i + 3] = std::max(Xt[W * i + 3], 0.0);
                    Xt[W * i + 4] = std::max(Xt[W * i + 4], 1e-3);
                    // 5.734: both phase temperatures get the positivity
                    // guard on the six-row arm
                    if (phBlock)
                        Xt[W * i + 5] = std::max(Xt[W * i + 5], 1e-3);
                }
                assembleFullyCoupled(dt, Xt, Xold, Xc, Rt, Jt, dvRt, dvXt,
                                     live);
                if (normR(Rt) <= (1.0 - 1e-4 * lam) * phi0
                    || normR(Rt) <= phiFloor) break;
                lam *= 0.5;
                if (ls == 5) lam = 0.0;
            }
            if (lam == 0.0)
                cfFatal("twoFluid: fullyCoupled Newton stalled on the frozen"
                        " problem - reduce dt");
            double step = 0.0;
            for (int i = 0; i < n; ++i)
                for (int k = 0; k < W; ++k)
                    step = std::max(step, std::abs(lam * dX[W * i + k])
                                          / sc[k]);
            X.swap(Xt);
            assembleFullyCoupled(dt, X, Xold, Xc, R, J, dvR, dvX, live);
            if (step < se.newtonTol || normR(R) < 10.0 * se.newtonTol)
            {
                conv = true;
                break;
            }
        }
    }
    if (!conv)
        cfFatal("twoFluid: fullyCoupled Newton not converged in "
                + std::to_string(se.newtonMaxIter) + " iterations - reduce dt");

    for (int i = 0; i < n; ++i)
    {
        uG_[i] = X[W * i + 0];
        uL_[i] = X[W * i + 1];
        alpha_[i] = X[W * i + 2];
        gasMass_[i] = X[W * i + 3];
        if (phBlock)
        {
            // 5.734: the committed phase temperatures and the mixture
            // temperature the readers report - the same capacity-weighted
            // mean the split 2n solve fills (cellGasDensity convention).
            Tl_[i] = X[W * i + 4];
            Tg_[i] = X[W * i + 5];
            const double areaC = M_PI * diameter_ * diameter_ / 4.0;
            const double cl = areaC * dxs_[i] * alpha_[i] * f.rhoL * f.cL;
            const double cg = areaC * dxs_[i] * (1.0 - alpha_[i])
                            * cellGasDensity(i) * f.cG;
            const double den = cl + cg;
            T_[i] = den > 0.0
                ? (cl * Tl_[i] + cg * Tg_[i]) / den
                : 0.5 * (Tl_[i] + Tg_[i]);
        }
        else
            T_[i] = X[W * i + 4];
        const double sNew = uG_[i] - uL_[i];
        sDotOld_[i] = (sNew - (uGOld[i] - uLOld[i])) / dt;
        slip_[i] = sNew;
    }
    vM_ = mixtureVelocityFromPhases();
    std::vector<double> slipOld(n);
    for (int i = 0; i < n; ++i) slipOld[i] = uGOld[i] - uLOld[i];
    recomputeImplicitFaceFluxes(slipOld, aOld);
    if (cfg_.massTransferOn
        && (cfg_.massTransferImplicit
            || (cfg_.sixEquationOn && cfg_.sixEquation.fullyCoupled)))
        for (int i = 0; i < n; ++i)
        {
            const double a0 = aOld[i];
            const bool deg = a0 <= 1e-12 || 1.0 - a0 <= 1e-12;
            if (deg)
            {
                massTransferDelta_[i] = 0.0;
                continue;
            }
            const double rhoL = compositionLiquidDensity(i);
            const double wV = compWV_[i];
            const double m = gasMass_[i];
            const double a = alpha_[i];
            const double tau = cfg_.massTransferImplicit
                                   ? cfg_.massTransferTau
                                   : cfg_.massTransferTau + dt;
            const double gamma
                = (wV * (m + rhoL * a * dxs_[i]) - m) / tau;
            massTransferDelta_[i] = dt * gamma;
        }
    // 5.734: the wall phase-change report on the committed state - the same
    // frozen gam linearisation the holdup/gas-mass rows priced (branch and
    // caps frozen at the step's start state), so the reported latent heat is
    // exactly the source the block booked.
    if (phBlock)
    {
        if (static_cast<int>(phaseGain_.size()) != n_)
            phaseGain_.assign(n_, 0.0);
        if (static_cast<int>(phaseHeat_.size()) != n_)
            phaseHeat_.assign(n_, 0.0);
        phaseHeatRate_ = 0.0;
        const double areaR = M_PI * diameter_ * diameter_ / 4.0;
        for (int i = 0; i < n; ++i)
        {
            const double gam = fcpGam0_[i] + fcpGam1_[i] * alpha_[i];
            phaseGain_[i] = gam;
            phaseHeat_[i] = cfg_.thermal.latentHeat * gam * areaR;
            phaseHeatRate_ += phaseHeat_[i];
        }
    }
    // the wall-heat report thermalStep used to fill, and the ambient wall
    // temperature stamp (both computed from the committed state)
    wallHeatRate_ = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const double tw = cfg_.formationOn ? formT_[i][0]
                                           : wallTemperatureAt(i, t_ + dt);
        if (cfg_.ambientScheduleOn) wallTUsed_[i] = tw;
        if (phBlock)
        {
            // 5.734: the split sensible report the phaseThermalStep stage 3
            // fills (plus the signed latent wall heat)
            const double kw = wallConductancePerLength(i) * dxs_[i];
            wallHeatRate_ += alpha_[i] * kw * (tw - Tl_[i])
                           + (1.0 - alpha_[i]) * kw * (tw - Tg_[i])
                           + phaseHeat_[i];
        }
        else
            wallHeatRate_ += wallConductancePerLength(i) * dxs_[i]
                           * (tw - T_[i]);
    }
}

// 5.433 (T35): the committed implicit state's own face fluxes, the same
// slip-closure template transportStep builds (sixEquation forces the dynamic
// closure, so F = s a^2 + (vM - s) a Godunov between the neighbour holdups
// and G = vM - F on every face. The implicit arm transports the holdup and
// the gas mass with the smooth Lax-Friedrichs form of the same quadratic
// drift-flux (assembleImplicitPV's Ff), so the reported face flux is that LF
// flux on the committed fields - the conservation budget the Newton closed is
// then exactly the one the report re-derives, and the F + G = vM identity
// holds on the corrected fields, not the warm-up ones.
void TwoFluidPipe::recomputeImplicitFaceFluxes(const std::vector<double>& slipOld,
                                               const std::vector<double>& aOld)
{
    std::vector<double> flux(n_ + 1), gvol(n_ + 1);
    // 5.544: with a TVD limiter the reported face flux is the same limited
    // reconstruction the Newton holdup row booked (interior faces rebuilt
    // from the lagged old-time slopes of aOld, clamped to [0,1]). 5.547: the
    // boundary faces are reconstructed the same way (inlet: aR = clamp(a[0]
    // - 0.5 s_0); outlet: aL = aR = clamp(a[n-1] + 0.5 s_{n-1})), so the
    // conservation budget the solver closed is the one the report re-derives.
    const int tvdLim = cfg_.sixEquation.limiter;
    std::vector<double> slA;
    if (tvdLim > 0)
    {
        slA.assign(n_, 0.0);
        for (int i = 0; i < n_; ++i)
        {
            const double aL = i == 0
                ? (n_ > 1 ? 2.0 * aOld[0] - aOld[1] : aOld[0]) : aOld[i - 1];
            const double aR = i == n_ - 1
                ? (n_ > 1 ? 2.0 * aOld[n_ - 1] - aOld[n_ - 2]
                          : aOld[n_ - 1]) : aOld[i + 1];
            slA[i] = tvdLimitedSlope(tvdLim, aL, aOld[i], aR);
        }
    }
    auto faceSlip = [&](int j)
    {
        return j == 0 ? slipOld[0]
             : (j == n_ ? slipOld[n_ - 1]
                        : 0.5 * (slipOld[j - 1] + slipOld[j]));
    };
    auto lf = [&](int j) -> double
    {
        const double qa = faceSlip(j);
        const double qb = vM_ - qa;
        double aL, aR;
        if (j == 0)
        {
            aL = cfg_.inlet.alpha;
            aR = tvdLim > 0
                ? std::min(std::max(alpha_[0] - 0.5 * slA[0], 0.0), 1.0)
                : alpha_[0];
        }
        else if (j == n_)
        {
            if (tvdLim > 0)
            {
                aL = std::min(std::max(alpha_[n_ - 1] + 0.5 * slA[n_ - 1],
                                       0.0), 1.0);
                aR = aL;
            }
            else
            {
                aL = alpha_[n_ - 1];
                aR = alpha_[n_ - 1];
            }
        }
        else if (tvdLim > 0)
        {
            aL = std::min(std::max(alpha_[j - 1] + 0.5 * slA[j - 1], 0.0), 1.0);
            aR = std::min(std::max(alpha_[j] - 0.5 * slA[j], 0.0), 1.0);
        }
        else
        {
            aL = alpha_[j - 1];
            aR = alpha_[j];
        }
        const double fL = aL * (qb + qa * aL);
        const double fR = aR * (qb + qa * aR);
        const double fpL = qb + 2.0 * qa * aL;
        const double fpR = qb + 2.0 * qa * aR;
        const double lam = std::sqrt(fpL * fpL + fpR * fpR + 1e-30);
        return 0.5 * (fL + fR) - 0.5 * lam * (aR - aL);
    };
    for (int j = 0; j <= n_; ++j)
    {
        flux[j] = lf(j);
        gvol[j] = vM_ - flux[j];
    }
    liquidFaceFlux_ = flux;
    gasFaceFlux_ = gvol;
}

// 5.433 (T35 increment C): the content riders transported implicitly on the
// committed state. Each rider's content q = alpha*c is advanced by the
// scalar (m = 1) implicit upwind solve of
//   dq/dt + d(H (q/s))/dx = 0
// over one dt with the committed carrier face flux H (the liquid flux F for
// the cut / hydrate / wax / inhibitor / sand / composition riders, the gas
// volume flux G for the droplets riding the gas with share s = 1 - alpha)
// and the content fraction evaluated at the NEW time level. The upwind side
// is chosen by the sign of H, so every off-diagonal is non-positive while
// the diagonal stays >= 1: an M-matrix, monotone without any Courant bound.
// A constant cut is preserved up to the Newton residual (the committed
// holdup rode the very same face fluxes through R3), and the boundary faces
// mirror the explicit transport's exact rules: the inlet carries the
// declared inflow composition on inflow and the cell's own content on
// backflow; the open outlet always upwinds the interior (zero-gradient) -
// except the droplets, which enter at the outlet composition on backflow
// exactly as the explicit dflux rule does.
void TwoFluidPipe::implicitContentTransport(
    double dt, const std::vector<double>& aOld, const ContentRiders& cr)
{
    const int n = n_;
    const TwoFluidBoundary& in = cfg_.inlet;
    const TwoFluidBoundary& out = cfg_.outlet;
    static constexpr double kTol = 1e-9;
    static constexpr double kAgFloor = 1e-8; // matches assembleImplicitPV
    const std::vector<double>& F = liquidFaceFlux_;
    const std::vector<double>& G = gasFaceFlux_;

    // the carrier shares of the committed holdup
    std::vector<double> liquid(n), gas(n);
    for (int i = 0; i < n; ++i)
    {
        liquid[i] = alpha_[i];
        gas[i] = std::max(1.0 - alpha_[i], kAgFloor);
    }

    std::vector<double> qOld(n);
    // one scalar implicit upwind solve for one content rider
    auto solve = [&](const std::vector<double>& cOld, double cIn, double cOut,
                     bool outBoundary, const std::vector<double>& s,
                     const std::vector<double>& H, std::vector<double>& q)
    {
        for (int i = 0; i < n; ++i) qOld[i] = aOld[i] * cOld[i];
        BlockTridiagonal A(n, 1);
        std::vector<double> b(n);
        for (int i = 0; i < n; ++i)
        {
            const double k = dt / dxs_[i];
            const double Hl = H[i], Hr = H[i + 1];
            double diag = 1.0, lower = 0.0, upper = 0.0;
            double rhs = qOld[i];
            // left face: inflow carries the boundary content (known),
            // backflow upwinds the cell's own new-time content (column)
            if (i == 0)
            {
                if (Hl >= 0) rhs += k * Hl * cIn;
                else diag -= k * Hl / s[0];
            }
            else
            {
                if (Hl >= 0) lower = -k * Hl / s[i - 1];
                else diag -= k * Hl / s[i];
            }
            // right face
            if (i + 1 == n)
            {
                if (outBoundary && Hr < 0) rhs -= k * Hr * cOut;
                else diag += k * Hr / s[i];
            }
            else if (Hr >= 0) diag += k * Hr / s[i];
            else upper = k * Hr / s[i + 1];
            A.D(i, 0, 0) = diag;
            if (i > 0) A.L(i, 0, 0) = lower;
            if (i + 1 < n) A.U(i, 0, 0) = upper;
            b[i] = rhs;
        }
        std::vector<double> x;
        const SolverReport rep = solveBlockTridiagonal(A, b, x);
        if (!rep.converged)
            cfFatal("twoFluid: implicitPV content transport hit a singular "
                    "pivot block - reduce dt");
        q = x;
    };

    // read the solved contents back as fractions of the committed holdup,
    // clamped to [0, alpha] with the sand's excess settling into the bed
    auto finish = [&](const std::vector<double>& q, std::vector<double>& c,
                      bool toBed)
    {
        for (int i = 0; i < n; ++i)
        {
            double v = q[i];
            if (!(v > 0.0)) v = 0.0;
            const double a = alpha_[i];
            if (v > a)
            {
                const double excess = v - a;
                if (toBed)
                {
                    bed_[i] += excess;
                    sandClampToBed_ += excess;
                }
                v = a;
            }
            c[i] = a > kTol ? v / a : 0.0;
        }
    };

    std::vector<double> q;
    // the water cut rides the liquid flux
    solve(cr.water, in.waterFraction, 0.0, false, liquid, F, q);
    finish(q, water_, false);
    if (cfg_.hydrateOn)
    {
        solve(cr.hydrate, in.hydrateFraction, 0.0, false, liquid, F, q);
        finish(q, hydrate_, false);
    }
    if (cfg_.waxOn)
    {
        solve(cr.wax, in.waxDepositFraction, 0.0, false, liquid, F, q);
        finish(q, wax_, false);
    }
    if (cfg_.inhibitorOn)
    {
        solve(cr.inhibitor, in.inhibitorFraction, 0.0, false, liquid, F, q);
        finish(q, inhibitor_, false);
    }
    if (cfg_.sandOn)
    {
        solve(cr.sand, in.sandFraction, 0.0, false, liquid, F, q);
        finish(q, sandFrac_, true);
    }
    if (cfg_.entrainmentOn)
    {
        // the droplets ride the gas volume flux: q vG = G q/(1 - alpha), the
        // explicit rule's boundary ghosts carried at the boundary holdup
        const double dIn = in.alpha * in.entrainedFraction
                         / std::max(1.0 - in.alpha, kAgFloor);
        const double dOut = out.alpha * out.entrainedFraction
                          / std::max(1.0 - out.alpha, kAgFloor);
        solve(cr.entrained, dIn, dOut, true, gas, G, q);
        finish(q, entrained_, false);
    }
    for (size_t k = 0; k < compZ_.size(); ++k)
    {
        solve(cr.compZ[k], in.zInlet[k], 0.0, false, liquid, F, q);
        finish(q, compZ_[k], false);
    }
}

// 5.689: the explicit Godunov holdup signal speed max|dF/dalpha| over all
// faces, shared by the hard CFL guard and the opt-in adaptive step scheduler.
double TwoFluidPipe::holdupWaveSpeed() const
{
    double qa = 0, qb = 0, qc = 0;
    if (!slipClosure()) fluxCoeffs(qa, qb, qc);
    auto faceSlipAt = [&](int j)
    {
        return j == 0 ? slip_[0]
             : (j == n_ ? slip_[n_ - 1]
                        : 0.5 * (slip_[j - 1] + slip_[j]));
    };
    auto faceDriftAt = [&](int j) -> double
    {
        if (cfg_.closure.stratified)
        {
            const int l = j == 0 ? 0 : j - 1;
            const int r = j == n_ ? n_ - 1 : j;
            const bool pl = stratLiveAt(l), pr = stratLiveAt(r);
            if (pl && pr) return 0.5 * (stratSlip_[l] + stratSlip_[r]);
            if (pl) return stratSlip_[l];
            if (pr) return stratSlip_[r];
        }
        const double sinFace =
            j == 0 ? sinT_[0]
                   : (j == n_ ? sinT_[n_ - 1]
                              : 0.5 * (sinT_[j - 1] + sinT_[j]));
        const double base = cfg_.closure.model == 0
                                ? cfg_.closure.slipVelocity
                                : cfg_.closure.driftVelocity;
        return base * sinFace;
    };
    auto liquidCoeffsAt = [&](int j, double& fqa, double& fqb, double& fqc)
    {
        const double d = faceDriftAt(j);
        if (cfg_.closure.model == 0)
        {
            fqa = d;
            fqb = vM_ - d;
            fqc = 0.0;
        }
        else
        {
            fqa = 0.0;
            fqb = cfg_.closure.c0 * vM_ + d;
            fqc = vM_ * (1.0 - cfg_.closure.c0) - d;
        }
    };
    const bool faceLocal = !slipClosure()
                    && (cfg_.closure.gravitySlip || stratActive_);
    double cmax = 0.0;
    if (slipClosure())
    {
        for (int j = 0; j <= n_; ++j)
        {
            const double s = faceSlipAt(j);
            cmax = std::max(cmax, std::max(std::abs(vM_ - s),
                                           std::abs(vM_ + s)));
        }
    }
    else if (faceLocal)
    {
        for (int j = 0; j <= n_; ++j)
        {
            double fqa, fqb, fqc;
            liquidCoeffsAt(j, fqa, fqb, fqc);
            cmax = std::max(cmax, std::max(std::abs(fqb),
                                           std::abs(2.0 * fqa + fqb)));
        }
    }
    else
    {
        cmax = std::max(std::abs(qb), std::abs(2.0 * qa + qb));
    }
    if (cfg_.entrainmentOn)
        for (int i = 0; i < n_; ++i)
            cmax = std::max(cmax,
                            std::abs(gasVelocity(alpha_[i],
                                                 slipClosure()
                                                     ? slip_[i]
                                                     : 0.0, i)));
    return cmax;
}

double TwoFluidPipe::cflTimeStep(double cfl, double dtMin,
                                 double dtMax) const
{
    if (!(cfl > 0.0)) cfFatal("twoFluid: cflTimeStep needs cfl > 0");
    if (!(dtMax > 0.0)) cfFatal("twoFluid: cflTimeStep needs dtMax > 0");
    if (dtMin < 0.0 || dtMin > dtMax)
        cfFatal("twoFluid: cflTimeStep needs 0 <= dtMin <= dtMax");
    if (cfg_.sixEquation.implicitPV) return dtMax;
    const double c = holdupWaveSpeed();
    const double dxMin = dxs_.empty() ? 1.0
        : *std::min_element(dxs_.begin(), dxs_.end());
    double dt = c > 1e-300 ? cfl * dxMin / c : dtMax;
    dt = std::min(std::max(dt, dtMin), dtMax);
    return dt;
}

void TwoFluidPipe::transportStep(double dt)
{
    if (cfg_.closure.stratified) refreshStratified();   // 5.410 (T3)
    double qa = 0, qb = 0, qc = 0;
    if (!slipClosure()) fluxCoeffs(qa, qb, qc);

    // per-face slip of the dynamic closure (ghost slip at the open
    // boundaries, cell pair average inside); unused by the algebraic
    // closures
    auto faceSlip = [&](int j)
    {
        return j == 0 ? slip_[0]
             : (j == n_ ? slip_[n_ - 1]
                        : 0.5 * (slip_[j - 1] + slip_[j]));
    };

    // closure gravitySlip (shut-in-safe algebraic variant): the drift is
    // projected by the local inclination, so the wallis/zuber coefficients
    // become face-local - the face takes the average sinT of its two
    // sections, a boundary face the adjacent section. Without the key the
    // shared unprojected coefficients above stay bit-for-bit.
    auto faceDrift = [&](int j) -> double
    {
        // 5.410 (T3): over a layer face the drift is the solved slip of the
        // live sections around it; a face with no live section falls through
        // to the historical projection below.
        if (cfg_.closure.stratified)
        {
            const int l = j == 0 ? 0 : j - 1;
            const int r = j == n_ ? n_ - 1 : j;
            const bool pl = stratLiveAt(l), pr = stratLiveAt(r);
            if (pl && pr) return 0.5 * (stratSlip_[l] + stratSlip_[r]);
            if (pl) return stratSlip_[l];
            if (pr) return stratSlip_[r];
        }
        const double sinFace =
            j == 0 ? sinT_[0]
                   : (j == n_ ? sinT_[n_ - 1]
                              : 0.5 * (sinT_[j - 1] + sinT_[j]));
        const double base = cfg_.closure.model == 0
                                ? cfg_.closure.slipVelocity
                                : cfg_.closure.driftVelocity;
        return base * sinFace;
    };
    auto liquidCoeffsAt = [&](int j, double& fqa, double& fqb, double& fqc)
    {
        const double d = faceDrift(j);
        if (cfg_.closure.model == 0) // wallis: vG = vM + alpha*d
        {
            fqa = d;
            fqb = vM_ - d;
            fqc = 0.0;
        }
        else // zuber: vG = C0 vM + d
        {
            fqa = 0.0;
            fqb = cfg_.closure.c0 * vM_ + d;
            fqc = vM_ * (1.0 - cfg_.closure.c0) - d;
        }
    };
    const bool faceLocal = !slipClosure()
                    && (cfg_.closure.gravitySlip || stratActive_);

    // CFL guard for the explicit Godunov transport (monotone under
    // dt * max|F'| / dx <= 1). The signal speed is shared with the opt-in
    // adaptive time-step scheduler (cflTimeStep below).
    const double cmax = holdupWaveSpeed();
    const double dxMin = *std::min_element(dxs_.begin(), dxs_.end());
    // 5.433 (T35): with implicitPV the kinematic-wave Courant bound is the
    // very thing the block Newton lifts - the warm-up transports past it and
    // the corrector lands the implicit state; the guard stays verbatim
    // (fatal) on every undeclared path.
    if (!cfg_.sixEquation.implicitPV
        && dt * cmax / dxMin > 1.0 + 1e-12)
        cfFatal("twoFluid: CFL violated (dt * |dF/dalpha| / dx = "
                + std::to_string(dt * cmax / dxMin)
                + ") - reduce dt");

    const TwoFluidBoundary& in = cfg_.inlet;
    const TwoFluidBoundary& out = cfg_.outlet;
    // 5.543 (P0-1): opt-in MUSCL/TVD reconstruction of the holdup faces
    // before the Godunov solve. Cell slopes use the limited neighbour-ratio
    // form; 5.547: boundary cells use the linear-extrapolation ghost
    // (2 q_0 - q_1 / 2 q_{n-1} - q_{n-2}), so the boundary faces also take
    // the extrapolated face states (inlet: exterior stays the Dirichlet
    // alpha, interior a[0] - 0.5 s_0; outlet: a[n-1] + 0.5 s_{n-1}). Clamped
    // to [0,1] so a reconstructed state stays a valid holdup. limiter == 0
    // leaves every face state exactly alpha_[j-1]/alpha_[j] (byte-identical
    // path).
    const int tvdLim = cfg_.sixEquation.limiter;
    std::vector<double> alphaSlope;
    if (tvdLim > 0)
    {
        alphaSlope.assign(n_, 0.0);
        for (int i = 0; i < n_; ++i)
        {
            const double aL = i == 0
                ? (n_ > 1 ? 2.0 * alpha_[0] - alpha_[1] : alpha_[0])
                : alpha_[i - 1];
            const double aR = i == n_ - 1
                ? (n_ > 1 ? 2.0 * alpha_[n_ - 1] - alpha_[n_ - 2]
                          : alpha_[n_ - 1])
                : alpha_[i + 1];
            alphaSlope[i] = tvdLimitedSlope(tvdLim, aL, alpha_[i], aR);
        }
    }
    auto faceAlphaL = [&](int j) -> double
    {
        if (tvdLim <= 0) return alpha_[j - 1];
        return std::min(std::max(alpha_[j - 1] + 0.5 * alphaSlope[j - 1],
                                 0.0), 1.0);
    };
    auto faceAlphaR = [&](int j) -> double
    {
        if (tvdLim <= 0) return alpha_[j];
        return std::min(std::max(alpha_[j] - 0.5 * alphaSlope[j], 0.0), 1.0);
    };
    std::vector<double> flux(n_ + 1), wflux(n_ + 1);
    // 5.402: the oil/water relative (drift) flux of the water volume, per face
    std::vector<double> driftFlux(n_ + 1, 0.0);
    std::vector<double> hflux(n_ + 1, 0.0);
    std::vector<double> wxf(n_ + 1, 0.0); // 5.97: deposited-wax content flux
    std::vector<double> iflux(n_ + 1, 0.0); // inhibitor content flux
    std::vector<double> sflux(n_ + 1, 0.0); // G10: suspended sand content flux
    // G1: content flux alpha*z_k per transported component (empty when no
    // composition{} feed was declared - every loop below then no-ops)
    std::vector<std::vector<double>> zflux;
    if (cfg_.compositionOn)
        zflux.assign(compZ_.size(), std::vector<double>(n_ + 1, 0.0));
    std::vector<double> gvol(n_ + 1, 0.0), gmflux(n_ + 1, 0.0);
    std::vector<double> dflux(n_ + 1, 0.0); // entrained droplet content flux
    // 5.550 (GASCOMP): gas-phase component mass flux mG*Y_k on the faces and
    // the boundary inflow mass fractions (converted from the boundary zInlet
    // mole fractions); empty unless the tracer is declared.
    std::vector<std::vector<double>> gmyflux;
    std::vector<double> inGasYm, outGasYm;
    if (cfg_.compositionGasPhase)
    {
        gmyflux.assign(gasY_.size(), std::vector<double>(n_ + 1, 0.0));
        const std::vector<double> M
            = twoFluidComponentMolarMasses(cfg_.compositionNames);
        twoFluidMoleToMass(in.zInlet, M, inGasYm);
        twoFluidMoleToMass(out.zInlet, M, outGasYm);
    }

    for (int j = 0; j <= n_; ++j)
    {
        if (j == 0)
        {
            if (in.type == TwoFluidBoundary::Type::sealed) flux[0] = 0;
            else if (in.type == TwoFluidBoundary::Type::phaseRates)
                flux[0] = in.vsl; // injected liquid superficial velocity
            else
            {
                // 5.547: interior side of the inlet face is the limited
                // extrapolation of cell 0 towards the face (the exterior
                // stays the Dirichlet inlet holdup).
                const double aR0 = tvdLim > 0
                    ? std::min(std::max(alpha_[0] - 0.5 * alphaSlope[0], 0.0),
                               1.0)
                    : alpha_[0];
                if (slipClosure())
                {
                    const double s = faceSlip(0);
                    flux[0] = godunovQuadratic(s, vM_ - s, 0.0, in.alpha, aR0);
                }
                else if (faceLocal)
                {
                    double fqa, fqb, fqc;
                    liquidCoeffsAt(0, fqa, fqb, fqc);
                    flux[0] = godunovQuadratic(fqa, fqb, fqc, in.alpha, aR0);
                }
                else
                    flux[0] = godunovQuadratic(qa, qb, qc, in.alpha, aR0);
            }
        }
        else if (j == n_)
        {
            if (out.type == TwoFluidBoundary::Type::sealed) flux[n_] = 0;
            else if (out.type == TwoFluidBoundary::Type::phaseRates)
                flux[n_] = out.vsl; // junction-imposed split (supplied
                                    // branch fed through its outlet)
            else
            {
                // 5.547: outlet face uses the limited extrapolation of cell
                // n-1 (zero-gradient exterior, the same face state).
                const double aN = tvdLim > 0
                    ? std::min(std::max(alpha_[n_ - 1]
                                        + 0.5 * alphaSlope[n_ - 1], 0.0), 1.0)
                    : alpha_[n_ - 1];
                flux[n_] = liquidFlux(aN, faceSlip(n_), n_ - 1);
            }
        }
        else
        {
            const double aL = faceAlphaL(j);
            const double aR = faceAlphaR(j);
            if (slipClosure())
            {
                const double s = faceSlip(j);
                flux[j] = godunovQuadratic(s, vM_ - s, 0.0, aL, aR);
            }
            else if (faceLocal)
            {
                double fqa, fqb, fqc;
                liquidCoeffsAt(j, fqa, fqb, fqc);
                flux[j] = godunovQuadratic(fqa, fqb, fqc, aL, aR);
            }
            else
            {
                flux[j] = godunovQuadratic(qa, qb, qc, aL, aR);
            }
        }

        // water cut rides the liquid flux, upwinded on the flux direction
        if (flux[j] == 0) wflux[j] = 0;
        else if (j == 0)
        {
            if (in.type == TwoFluidBoundary::Type::phaseRates)
                wflux[0] = in.waterFraction * flux[0];
            else
                wflux[0] = (flux[0] >= 0 ? in.waterFraction : water_[0])
                         * flux[0];
        }
        else if (j == n_)
        {
            if (out.type == TwoFluidBoundary::Type::phaseRates)
                wflux[n_] = out.waterFraction * flux[n_];
            else
                wflux[n_] = water_[n_ - 1] * flux[n_];
        }
        else
        {
            wflux[j] = (flux[j] >= 0 ? water_[j - 1] : water_[j]) * flux[j];
        }

        // 5.402: with an independent water phase the cut also DRIFTS relative to
        // the oil. The water volume crosses the face at vW = vL + (1 - fw) sW, so
        // its flux is the passive term above plus alpha fw (1 - fw) sW; the oil
        // flux is whatever the liquid flux leaves over, which keeps
        // alpha_o vO + alpha_w vW = alpha vL exact and leaves the holdup equation
        // seeing the flux it always saw. At sW = 0 the addition is zero and the
        // face flux is the passive-cut flux token for token.
        // The drift is a relative flux of its OWN: it upwinds on its own sign, not
        // on the liquid flux sign, because a circulating column (sealed ends give
        // the liquid and the gas opposite face fluxes with a zero mixture velocity)
        // has the two disagree, and upwinding against the transport direction turns
        // the term anti-diffusive and overshoots the cut bound. The mobility
        // fw (1 - fw) vanishes at both ends, so the flux cannot carry water out of
        // a dry cell nor push the cut past the holdup on its own; the explicit
        // step still needs dt |sW| < dx and the limiter below enforces it.
        // Boundary faces keep the imposed composition with no drift: the incoming
        // liquid arrives undeveloped, and the model has no slip state to carry in.
        if (cfg_.waterPhaseOn && j > 0 && j < n_)
        {
            auto mobil = [&](int i)
            {
                const double f = std::min(std::max(water_[i], 0.0), 1.0);
                return alpha_[i] * f * (1.0 - f) * waterSlip_[i];
            };
            const double dL = mobil(j - 1);
            const double dR = mobil(j);
            driftFlux[j] = dL >= 0 ? dL : dR;
        }

        // 5.97 (D2): the deposited-wax fraction rides the liquid flux beside
        // the water cut and hydrate, same upwind rule. The inflow composition
        // carries waxDepositFraction (distinct from the thermodynamic z).
        if (cfg_.waxOn)
        {
            if (flux[j] == 0) wxf[j] = 0;
            else if (j == 0)
            {
                if (in.type == TwoFluidBoundary::Type::phaseRates)
                    wxf[0] = in.waxDepositFraction * flux[0];
                else
                    wxf[0] = (flux[0] >= 0 ? in.waxDepositFraction : wax_[0])
                           * flux[0];
            }
            else if (j == n_)
            {
                if (out.type == TwoFluidBoundary::Type::phaseRates)
                    wxf[n_] = out.waxDepositFraction * flux[n_];
                else
                    wxf[n_] = wax_[n_ - 1] * flux[n_];
            }
            else
            {
                wxf[j] = (flux[j] >= 0 ? wax_[j - 1] : wax_[j]) * flux[j];
            }
        }

        // the inhibitor fraction rides the liquid flux with the same
        // upwind rule as the water cut (inflow composition carries
        // inhibitorFraction); placed before the hydrate section, whose
        // `continue` would otherwise skip it on a hydrate-free line
        if (cfg_.inhibitorOn)
        {
            if (flux[j] == 0) iflux[j] = 0;
            else if (j == 0)
            {
                if (in.type == TwoFluidBoundary::Type::phaseRates)
                    iflux[0] = in.inhibitorFraction * flux[0];
                else
                    iflux[0] = (flux[0] >= 0 ? in.inhibitorFraction
                                             : inhibitor_[0]) * flux[0];
            }
            else if (j == n_)
            {
                if (out.type == TwoFluidBoundary::Type::phaseRates)
                    iflux[n_] = out.inhibitorFraction * flux[n_];
                else
                    iflux[n_] = inhibitor_[n_ - 1] * flux[n_];
            }
            else
            {
                iflux[j] = (flux[j] >= 0 ? inhibitor_[j - 1]
                                         : inhibitor_[j]) * flux[j];
            }
        }

        // G10: the suspended sand fraction rides the liquid flux with the
        // same upwind rule as the water cut (inflow composition carries
        // sandFraction); the bed is static and never enters the flux
        if (cfg_.sandOn)
        {
            if (flux[j] == 0) sflux[j] = 0;
            else if (j == 0)
            {
                if (in.type == TwoFluidBoundary::Type::phaseRates)
                    sflux[0] = in.sandFraction * flux[0];
                else
                    sflux[0] = (flux[0] >= 0 ? in.sandFraction
                                             : sandFrac_[0]) * flux[0];
            }
            else if (j == n_)
            {
                if (out.type == TwoFluidBoundary::Type::phaseRates)
                    sflux[n_] = out.sandFraction * flux[n_];
                else
                    sflux[n_] = sandFrac_[n_ - 1] * flux[n_];
            }
            else
            {
                sflux[j] = (flux[j] >= 0 ? sandFrac_[j - 1]
                                         : sandFrac_[j]) * flux[j];
            }
        }

        // G1: every transported mole fraction rides the liquid flux with
        // the same upwind rule as the sand content (the inflow composition
        // carries zInlet); the closed last fraction needs no flux
        for (size_t k = 0; k < zflux.size(); ++k)
        {
            if (flux[j] == 0) { zflux[k][j] = 0; continue; }
            if (j == 0)
            {
                if (in.type == TwoFluidBoundary::Type::phaseRates)
                    zflux[k][0] = in.zInlet[k] * flux[0];
                else
                    zflux[k][0] = (flux[0] >= 0 ? in.zInlet[k]
                                                : compZ_[k][0]) * flux[0];
            }
            else if (j == n_)
            {
                if (out.type == TwoFluidBoundary::Type::phaseRates)
                    zflux[k][n_] = out.zInlet[k] * flux[n_];
                else
                    zflux[k][n_] = compZ_[k][n_ - 1] * flux[n_];
            }
            else
            {
                zflux[k][j] = (flux[j] >= 0 ? compZ_[k][j - 1]
                                            : compZ_[k][j]) * flux[j];
            }
        }

        // hydrate fraction rides the liquid flux beside the water cut,
        // same upwind rule (the inflow composition carries hydrateFraction)
        if (!cfg_.hydrateOn) continue;
        if (flux[j] == 0) hflux[j] = 0;
        else if (j == 0)
        {
            if (in.type == TwoFluidBoundary::Type::phaseRates)
                hflux[0] = in.hydrateFraction * flux[0];
            else
                hflux[0] = (flux[0] >= 0 ? in.hydrateFraction : hydrate_[0])
                         * flux[0];
        }
        else if (j == n_)
        {
            if (out.type == TwoFluidBoundary::Type::phaseRates)
                hflux[n_] = out.hydrateFraction * flux[n_];
            else
                hflux[n_] = hydrate_[n_ - 1] * flux[n_];
        }
        else
        {
            hflux[j] = (flux[j] >= 0 ? hydrate_[j - 1] : hydrate_[j])
                     * flux[j];
        }
    }

    // gas volume flux per face. The gas inventory is the pipe volume
    // minus the liquid volume, so the gas transport equation is the
    // exact complement of the liquid one and its consistent face flux is
    // G = vM - F - NOT an independent Riemann solve of the mirrored
    // quadratic: the mirror G(a) = vM - F(a) is pointwise exact for every
    // closure, but the Godunov branch selection of the mirrored
    // quadratic does not mirror the liquid one (the qa == 0 linear leg
    // upwinds the opposite state, the rising/falling jumps swap the
    // shock and rarefaction branches), so an independent solve breaks
    // F + G = vM on every non-uniform face - the gas volume flux then
    // exceeds or falls short of the mixture flux, over/under-sweeps gas
    // at each front and drifts the EOS gas pressure. Interior faces and
    // a fixed-pressure inlet therefore take the one-line identity below.
    // The imposed faces keep their exact imposed values, which satisfy
    // the same identity by construction (verified per boundary): a
    // phaseRates inlet carries vM = vsl + vsg, so in.vsg IS vM - vsl
    // (kept verbatim rather than re-derived, which would round it off
    // the imposed rate by one ulp); a phaseRates outlet receives the
    // junction split from the pipe's own flux functions at the mixed
    // holdup, where liquidFluxAt + gasVolumeFluxAt = vM holds for every
    // closure; a sealed pipe carries vM = 0 with F = 0, so the identity
    // answers 0 there verbatim; an open outlet keeps the pointwise
    // closure, where gasVolumeFlux == vM - liquidFlux holds identically.
    // The volume flux exists regardless of the EOS (the thermal step
    // advects gas enthalpy with it); with the EOS the mass flux upwinds
    // the density from the side the volume flux comes from: the injected
    // reference density at a rate boundary, the ghost density at a
    // pressure boundary, the cell density inside.
    for (int j = 0; j <= n_; ++j)
    {
        if (j == 0 && in.type == TwoFluidBoundary::Type::phaseRates)
            gvol[0] = in.vsg; // the injected rate, the identity verbatim
        else if (j == n_
                 && out.type == TwoFluidBoundary::Type::phaseRates)
            gvol[n_] = out.vsg; // junction-imposed split, F + G = vM
        else if (j == n_
                 && out.type != TwoFluidBoundary::Type::sealed)
            // 5.547: with a limiter the outlet liquid flux F carries the
            // reconstructed face holdup, so the gas volume flux must keep the
            // pointwise identity G = vM - F on that same face (using the
            // unreconstructed cell value there breaks G = vM - F and feeds
            // the fixed-pressure outlet back through the holdup).
            gvol[n_] = tvdLim > 0
                ? vM_ - flux[n_]
                : gasVolumeFlux(alpha_[n_ - 1], faceSlip(n_), n_ - 1);
        else
            gvol[j] = vM_ - flux[j]; // interior + fixedPressure inlet
                                     // + sealed faces (vM = 0, F = 0)

        if (eosOn())
        {
            // rate-type faces inject the boundary's gas density: the
            // fluid reference rhoG, or the junction mix (rhoGInjected)
            const double rhoIn0 = cfg_.inlet.rhoGInjected > 0
                                      ? cfg_.inlet.rhoGInjected
                                      : cfg_.fluid.rhoG;
            const double rhoInN = cfg_.outlet.rhoGInjected > 0
                                      ? cfg_.outlet.rhoGInjected
                                      : cfg_.fluid.rhoG;
            const double rhoUp =
                gvol[j] >= 0
                    ? (j == 0
                           ? (in.type == TwoFluidBoundary::Type::phaseRates
                                  ? rhoIn0
                                  : ghostGasDensity(in, 0))
                           : j == n_ ? cellGasDensity(n_ - 1)
                                     : cellGasDensity(j - 1))
                    : (j == n_ ? (out.type == TwoFluidBoundary::Type::phaseRates
                                      ? rhoInN
                                      : ghostGasDensity(out, n_ - 1))
                               : cellGasDensity(j));
            gmflux[j] = rhoUp * gvol[j];
        }
    }

    // 5.530 (THCONS): opt-in independent three-phase volume conservation.
    // The default 5.402 split transports one liquid flux F and lets the water
    // cut ride it plus a drift correction, so the oil is the residual of F and
    // the gas holdup is the complement of the liquid holdup. With
    // threePhaseConservation true the three phase-volume fluxes are built from
    // each phase's OWN face velocity and upwinded on its own holdup:
    //   alpha_f = (aL+aR)/2, fw_f = (fwL+fwR)/2,
    //   d_f = (dL+dR)/2 (slip closure) or the declared algebraic drift,
    //   sW_f = (sWL+sWR)/2,
    //   vL_f = vM - (1-alpha_f) d_f,  vG_f = vM + alpha_f d_f,
    //   vW_f = vL_f + (1-fw_f) sW_f,  vO_f = vL_f - fw_f sW_f,
    //   F_k^raw = alpha_k^{upwind on sign(v_k_f)} v_k_f,
    // the sum of the three raw fluxes is projected onto the mixture volume
    // flux by a common correction distributed over the face phase fractions,
    //   delta = vM - sum_k F_k^raw,  F_k = F_k^raw + alpha_k_face delta,
    // so sum_k F_k = vM on every interior face. The boundary faces keep the
    // already-built boundary phase supplies (their sum is vM there too:
    // imposed vsl+vsg, the sealed zero, or the closure identity F+G=vM), hence
    // sum_k alpha_k stays exactly one and every phase obeys its own
    // conservative divergence. The liquid total F_o+F_w feeds the existing
    // holdup row and F_w the existing water row, so the state updates below are
    // the three independent phase updates; the gas mass flux (when EOS) is
    // re-upwinded on the new gas volume flux.
    if (cfg_.waterPhaseOn && cfg_.waterPhase.threePhaseConservation)
    {
        faceOilFlux_.assign(static_cast<std::size_t>(n_ + 1), 0.0);
        faceWaterFlux_.assign(static_cast<std::size_t>(n_ + 1), 0.0);
        faceGasPhaseFlux_.assign(static_cast<std::size_t>(n_ + 1), 0.0);
        for (int j : {0, n_})
        {
            faceWaterFlux_[j] = wflux[j];
            faceGasPhaseFlux_[j] = gvol[j];
            faceOilFlux_[j] = flux[j] - wflux[j];
        }
        auto cellDrift = [&](int i) -> double
        {
            if (slipClosure()) return slip_[i];
            return cfg_.closure.model == 0 ? cfg_.closure.slipVelocity
                                           : cfg_.closure.driftVelocity;
        };
        for (int j = 1; j < n_; ++j)
        {
            const double aL = alpha_[j - 1], aR = alpha_[j];
            const double fwL = std::min(std::max(water_[j - 1], 0.0), 1.0);
            const double fwR = std::min(std::max(water_[j], 0.0), 1.0);
            const double af = 0.5 * (aL + aR);
            const double fwf = 0.5 * (fwL + fwR);
            const double df = 0.5 * (cellDrift(j - 1) + cellDrift(j));
            const double sWf = 0.5 * (waterSlip_[j - 1] + waterSlip_[j]);
            const double vLf = vM_ - (1.0 - af) * df;
            const double vGf = vM_ + af * df;
            const double vWf = vLf + (1.0 - fwf) * sWf;
            const double vOf = vLf - fwf * sWf;
            const double wL = aL * fwL, wR = aR * fwR;
            const double oL = aL * (1.0 - fwL), oR = aR * (1.0 - fwR);
            const double gL = 1.0 - aL, gR = 1.0 - aR;
            const double rawG = (vGf >= 0.0 ? gL : gR) * vGf;
            const double rawW = (vWf >= 0.0 ? wL : wR) * vWf;
            const double rawO = (vOf >= 0.0 ? oL : oR) * vOf;
            const double delta = vM_ - (rawG + rawW + rawO);
            faceGasPhaseFlux_[j] = rawG + 0.5 * (gL + gR) * delta;
            faceWaterFlux_[j] = rawW + 0.5 * (wL + wR) * delta;
            faceOilFlux_[j] = rawO + 0.5 * (oL + oR) * delta;
        }
        for (int j = 0; j <= n_; ++j)
        {
            wflux[j] = faceWaterFlux_[j];
            gvol[j] = faceGasPhaseFlux_[j];
            flux[j] = faceOilFlux_[j] + faceWaterFlux_[j];
        }
        if (eosOn())
        {
            const double rhoIn0 = cfg_.inlet.rhoGInjected > 0
                                      ? cfg_.inlet.rhoGInjected
                                      : cfg_.fluid.rhoG;
            const double rhoInN = cfg_.outlet.rhoGInjected > 0
                                      ? cfg_.outlet.rhoGInjected
                                      : cfg_.fluid.rhoG;
            for (int j = 0; j <= n_; ++j)
            {
                const double rhoUp =
                    gvol[j] >= 0
                        ? (j == 0
                               ? (in.type == TwoFluidBoundary::Type::phaseRates
                                      ? rhoIn0
                                      : ghostGasDensity(in, 0))
                               : j == n_ ? cellGasDensity(n_ - 1)
                                         : cellGasDensity(j - 1))
                        : (j == n_
                               ? (out.type == TwoFluidBoundary::Type::phaseRates
                                      ? rhoInN
                                      : ghostGasDensity(out, n_ - 1))
                               : cellGasDensity(j));
                gmflux[j] = rhoUp * gvol[j];
            }
        }
    }

    // 5.550 (GASCOMP): upwind the gas-phase mass fractions on the final gas
    // mass flux with the same boundary rule the liquid zflux follows (rate
    // faces impose the boundary zInlet converted to mass fractions; other
    // faces upwind the gas direction, the outlet non-rate face taking the
    // outlet-side cell). Zero flux carries zero content.
    if (cfg_.compositionGasPhase)
    {
        for (int j = 0; j <= n_; ++j)
            for (std::size_t k = 0; k < gmyflux.size(); ++k)
            {
                if (gmflux[j] == 0.0) { gmyflux[k][j] = 0.0; continue; }
                if (j == 0)
                {
                    if (in.type == TwoFluidBoundary::Type::phaseRates)
                        gmyflux[k][0] = inGasYm[k] * gmflux[0];
                    else
                        gmyflux[k][0] = (gmflux[0] >= 0 ? inGasYm[k]
                                                        : gasY_[k][0])
                                      * gmflux[0];
                }
                else if (j == n_)
                {
                    if (out.type == TwoFluidBoundary::Type::phaseRates)
                        gmyflux[k][n_] = outGasYm[k] * gmflux[n_];
                    else
                        gmyflux[k][n_] = gasY_[k][n_ - 1] * gmflux[n_];
                }
                else
                {
                    gmyflux[k][j] = (gmflux[j] >= 0 ? gasY_[k][j - 1]
                                                    : gasY_[k][j])
                                  * gmflux[j];
                }
            }
    }

    // entrained droplets ride the gas at its velocity: the droplet content
    // flux qd vG (qd = alpha d) upwinds on the GAS direction (droplets go
    // where the gas goes), the film flux F - qd vG completes the liquid
    // flux F so film + droplet + gas still carry the mixture velocity; rate
    // faces impose the inflow composition's share of the liquid rate
    // instead (the injected liquid arrives entrainedFraction entrained)
    if (cfg_.entrainmentOn)
    {
        for (int j = 0; j <= n_; ++j)
        {
            if (j == 0)
            {
                if (in.type == TwoFluidBoundary::Type::phaseRates)
                    dflux[0] = in.entrainedFraction * flux[0];
                else if (in.type != TwoFluidBoundary::Type::sealed)
                    dflux[0] = gvol[0] > 0
                        ? in.alpha * in.entrainedFraction
                              * gasVelocity(in.alpha, faceSlip(0))
                        : (gvol[0] < 0
                               ? alpha_[0] * entrained_[0]
                                     * gasVelocity(alpha_[0], faceSlip(0))
                               : 0.0);
            }
            else if (j == n_)
            {
                if (out.type == TwoFluidBoundary::Type::phaseRates)
                    dflux[n_] = out.entrainedFraction * flux[n_];
                else if (out.type != TwoFluidBoundary::Type::sealed)
                    dflux[n_] = gvol[n_] < 0
                        ? out.alpha * out.entrainedFraction
                              * gasVelocity(out.alpha, faceSlip(n_))
                        : (gvol[n_] > 0
                               ? alpha_[n_ - 1] * entrained_[n_ - 1]
                                     * gasVelocity(alpha_[n_ - 1],
                                                   faceSlip(n_))
                               : 0.0);
            }
            else if (gvol[j] > 0)
            {
                dflux[j] = alpha_[j - 1] * entrained_[j - 1]
                         * gasVelocity(alpha_[j - 1], faceSlip(j));
            }
            else if (gvol[j] < 0)
            {
                dflux[j] = alpha_[j] * entrained_[j]
                         * gasVelocity(alpha_[j], faceSlip(j));
            }
        }
    }
    // 5.402: fold the drift into the water content flux. One scale factor
    // multiplies every face flux, so the exchange stays conservative (the total
    // water volume is untouched by the limiter) while it caps what a cell may
    // trade in a step at half the water it holds / half the oil room it has -
    // the explicit monotonicity condition on the mobility alpha fw (1 - fw).
    // Without the cap a drift faster than the grid Courant number empties a cell
    // or overshoots the holdup and the transport bound check below fires.
    // 5.530 (THCONS): the independent phase fluxes above already carry their own
    // volume-constraint projection; the 5.402 drift limiter does not apply.
    if (cfg_.waterPhaseOn && !cfg_.waterPhase.threePhaseConservation)
    {
        double scale = 1.0;
        for (int i = 0; i < n_; ++i)
        {
            const double g = std::abs(driftFlux[i]) + std::abs(driftFlux[i + 1]);
            if (g == 0.0) continue;
            const double fw = std::min(std::max(water_[i], 0.0), 1.0);
            const double room
                = alpha_[i] * std::min(fw, 1.0 - fw) * 0.5 * dxs_[i] / dt;
            scale = std::min(scale, room / g);
        }
        for (int j = 0; j <= n_; ++j) wflux[j] += scale * driftFlux[j];
    }

    liquidFaceFlux_ = flux;
    gasFaceFlux_ = gvol;

    static constexpr double kTol = 1e-9;
    for (int i = 0; i < n_; ++i)
    {
        const double aNew = alpha_[i] + dt / dxs_[i] * (flux[i] - flux[i + 1]);
        // 5.433 (T35): under implicitPV the warm-up may overshoot the
        // realizability bounds (that is the CFL it is allowed to cross); the
        // overshoot rides the warm-up values and the block Newton lands the
        // final field. Every other path keeps the loud refusal verbatim.
        if (!cfg_.sixEquation.implicitPV
            && (aNew < -kTol || aNew > 1.0 + kTol))
            cfFatal("twoFluid: holdup left [0,1] - reduce dt");
        const double afOld = alpha_[i] * water_[i];
        const double ahOld = cfg_.hydrateOn ? alpha_[i] * hydrate_[i] : 0.0;
        const double awOld = cfg_.waxOn ? alpha_[i] * wax_[i] : 0.0;
        const double aentOld
            = cfg_.entrainmentOn ? alpha_[i] * entrained_[i] : 0.0;
        const double aiOld = cfg_.inhibitorOn
                                 ? alpha_[i] * inhibitor_[i] : 0.0;
        const double asOld = cfg_.sandOn ? alpha_[i] * sandFrac_[i] : 0.0;
        const double aOld = alpha_[i]; // G1: pre-transport holdup for the
                                       // composition contents
        double afNew = afOld + dt / dxs_[i] * (wflux[i] - wflux[i + 1]);
        const double aCap = std::max(aNew, 0.0);
        // 5.433 (T35): same warm-up relaxation as the holdup guard above
        if (!cfg_.sixEquation.implicitPV
            && (afNew < -kTol || afNew > aCap + kTol))
            cfFatal("twoFluid: water cut left [0, holdup] - reduce dt");
        alpha_[i] = std::min(std::max(aNew, 0.0), 1.0);
        afNew = std::min(std::max(afNew, 0.0), aCap);
        water_[i] = aCap > kTol ? afNew / aCap : 0.0;
        if (cfg_.hydrateOn)
        {
            // hydrate rides the liquid with the same upwind rule and the
            // same clamp semantics as the water cut (ahOld was taken
            // against the pre-transport holdup, beside afOld)
            double ahNew = ahOld
                         + dt / dxs_[i] * (hflux[i] - hflux[i + 1]);
            ahNew = std::min(std::max(ahNew, 0.0), aCap);
            hydrate_[i] = aCap > kTol ? ahNew / aCap : 0.0;
        }
        if (cfg_.waxOn)
        {
            // 5.97: the deposited-wax content alpha*w rides the liquid with
            // the same upwind rule and clamp semantics as water / hydrate
            // (awOld was captured against the pre-transport holdup, beside
            // afOld / ahOld).
            double awNew = awOld + dt / dxs_[i] * (wxf[i] - wxf[i + 1]);
            awNew = std::min(std::max(awNew, 0.0), aCap);
            wax_[i] = aCap > kTol ? awNew / aCap : 0.0;
        }
        if (cfg_.entrainmentOn)
        {
            // the droplet content rides its own flux with the same clamp
            // semantics (aentOld against the pre-transport holdup); the
            // film content alpha (1 - d) then follows by linearity
            double aentNew = aentOld
                           + dt / dxs_[i] * (dflux[i] - dflux[i + 1]);
            aentNew = std::min(std::max(aentNew, 0.0), aCap);
            entrained_[i] = aCap > kTol ? aentNew / aCap : 0.0;
        }
        if (cfg_.inhibitorOn)
        {
            // the inhibitor content alpha*c rides the liquid with the same
            // upwind rule and clamp semantics as the water cut
            double aiNew = aiOld + dt / dxs_[i] * (iflux[i] - iflux[i + 1]);
            aiNew = std::min(std::max(aiNew, 0.0), aCap);
            inhibitor_[i] = aCap > kTol ? aiNew / aCap : 0.0;
        }
        if (cfg_.sandOn)
        {
            // the suspended sand content alpha*S rides the liquid with the
            // upwind rule. The bath can hold at most aCap of sand, and sand
            // cannot be suspended into nothing: the previous clamp
            // min(max(asNew,0), aCap) SILENTLY DROPPED the mass that did not
            // fit, so a step that over-filled a cell lost sand out of the
            // alpha*S + B inventory with nothing said. The excess now settles
            // into that cell's bed, which is where a physically over-full
            // suspension puts it, and the deficit is refused like the water
            // cut's own negative transient (a negative content means dt is
            // too large for this dx, not a state to clamp).
            double asNew = asOld + dt / dxs_[i] * (sflux[i] - sflux[i + 1]);
            // 5.433 (T35): same warm-up relaxation as the holdup guard
            if (!cfg_.sixEquation.implicitPV && asNew < -kTol)
                cfFatal("twoFluid: suspended sand content went negative at cell "
                        + std::to_string(i) + " (asNew "
                        + std::to_string(asNew) + " m3/m3) - reduce dt or the "
                        "erodeRate: the clamp that used to swallow this hid the "
                        "loss, not the violation");
            if (aCap <= kTol)
            {
                // no liquid left in this cell: `asNew / aCap` was written as a
                // hard zero, so every grain the cell still carried disappeared
                // from the alpha*S + B inventory. Dry sand settles: it goes to
                // the bed and the readout says how much.
                if (asNew > 0.0) sandClampToBed_ += asNew;
                bed_[i] += std::max(asNew, 0.0);
                sandFrac_[i] = 0.0;
            }
            else
            {
                if (asNew > aCap)
                {
                    const double excess = asNew - aCap;
                    bed_[i] += excess;
                    sandClampToBed_ += excess;
                    asNew = aCap;
                }
                sandFrac_[i] = asNew / aCap;
            }
        }
        for (size_t k = 0; k < compZ_.size(); ++k)
        {
            // G1: the content alpha*z_k rides the liquid with the same
            // upwind rule and clamp semantics as the sand fraction; the
            // closed fraction 1 - sum stays in [0,1] because the upwind
            // update is a convex combination of cell and inflow states
            // (all of which carry normalised feeds)
            const double azOld = aOld * compZ_[k][i];
            double azNew = azOld + dt / dxs_[i] * (zflux[k][i]
                                                   - zflux[k][i + 1]);
            azNew = std::min(std::max(azNew, 0.0), aCap);
            compZ_[k][i] = aCap > kTol ? azNew / aCap : 0.0;
        }
        if (eosOn())
        {
            // gas mass continuity on the per-unit-area inventory
            // rhoG (1 - alpha) dx: the mass-flux divergence changes it
            // directly (no dx factor); upwinding keeps it non-negative
            const double agNew = 1.0 - alpha_[i];
            const double mGOldT = gasMass_[i]; // 5.550 pre-divergence content
            const double numer
                = gasMass_[i] - dt * (gmflux[i + 1] - gmflux[i]);
            const double trace = kTol
                * (tableZoneAtCell(i) ? cellGasDensity(i)
                                        : cfg_.fluid.rhoG) * dxs_[i];
            // 5.433 (T35): under implicitPV the warm-up may drive the gas
            // inventory through the realizability bounds (the same CFL it is
            // allowed to cross); the values ride to the Newton start and the
            // corrected state lands them. Other paths keep the refusals.
            if (!cfg_.sixEquation.implicitPV)
            {
                if (agNew <= 1e-12 && numer > trace)
                    cfFatal("twoFluid: gas sealed in a closing cell - reduce dt");
                if (numer < -trace)
                    cfFatal("twoFluid: gas mass went negative - reduce dt");
            }
            gasMass_[i] = std::max(numer, 0.0);
            // 5.550 (GASCOMP): gas-phase component mass content mG*Y_k moves
            // with the same gas mass flux divergence, clamped to [0, mG_new]
            // (bounded by the upwind convex combination of normalised states).
            if (cfg_.compositionGasPhase)
            {
                for (std::size_t k = 0; k < gasY_.size(); ++k)
                {
                    double cNew = mGOldT * gasY_[k][i]
                                + dt * (gmyflux[k][i] - gmyflux[k][i + 1]);
                    cNew = std::min(std::max(cNew, 0.0), gasMass_[i]);
                    gasY_[k][i] = gasMass_[i] > kTol
                                      ? cNew / gasMass_[i]
                                      : gasY_[k][i];
                }
            }
        }
    }
}

// 5.519 (DISTFEED): inject the declared distributed feed sources into the
// post-transport cell inventories. The feed is an explicit source split after
// the transport (and under implicitPV after the corrected implicit content
// pass): the liquid adds dt*sL of holdup carrying its water cut, its declared
// mole fractions (composition{}) and no other liquid-carried rider (those
// dilute with the pre-feed liquid), while the gas adds dt*sG of inventory
// mass. The liquid rate is per unit area (pre-divided by the nominal bore
// area and covered length in the constructor); the gas inventory gasMass_ is
// per unit area and per cell (rhoG ag dx), so its cell share carries dx too.
void TwoFluidPipe::distFeedStep(double dt)
{
    if (!cfg_.distFeedOn) return;
    static constexpr double kTol = 1e-9;
    for (int i = 0; i < n_; ++i)
    {
        const double sL = feedLiquid_[i];
        const double sG = feedGas_[i];
        if (sL > 0.0)
        {
            const double aOld = alpha_[i];
            const double aNew = aOld + dt * sL;
            if (aNew > 1.0 + kTol)
                cfFatal("twoFluid: feed overfilled section " + std::to_string(i)
                        + " (holdup " + std::to_string(aNew)
                        + ") - reduce dt or liquidRate");
            const double aCap = std::max(aNew, 0.0);
            // water content alpha*w mixes with the injected water cut
            const double wNew = aOld * water_[i] + dt * sL * feedWater_[i];
            // composition content alpha*z mixes with the injected z
            if (cfg_.compositionOn)
                for (std::size_t k = 0; k < feedZ_.size(); ++k)
                {
                    const double zNew = aOld * compZ_[k][i]
                                      + dt * sL * feedZ_[k][i];
                    compZ_[k][i] = aCap > kTol ? zNew / aCap : 0.0;
                }
            // the other liquid-carried riders carry nothing in the feed:
            // their content is kept and their fraction dilutes
            if (cfg_.hydrateOn)
                hydrate_[i] = aCap > kTol ? aOld * hydrate_[i] / aCap : 0.0;
            if (cfg_.waxOn)
                wax_[i] = aCap > kTol ? aOld * wax_[i] / aCap : 0.0;
            if (cfg_.inhibitorOn)
                inhibitor_[i] = aCap > kTol
                                    ? aOld * inhibitor_[i] / aCap : 0.0;
            if (cfg_.sandOn)
                sandFrac_[i] = aCap > kTol
                                   ? aOld * sandFrac_[i] / aCap : 0.0;
            if (cfg_.entrainmentOn)
                entrained_[i] = aCap > kTol
                                    ? aOld * entrained_[i] / aCap : 0.0;
            water_[i] = aCap > kTol ? wNew / aCap : 0.0;
            alpha_[i] = std::min(aNew, 1.0);
        }
        if (sG > 0.0)
            gasMass_[i] += dt * sG;
    }
}

void TwoFluidPipe::gasLiftStep(double dt)
{
    if (!cfg_.gasLiftOn) return;
    const TwoFluidGasLift& gl = cfg_.gasLift;
    const std::vector<double> pCell = cellPressure();
    const double pt = pCell[gasLiftCell_];
    if (!(pt > 0.0))
        cfFatal("twoFluid: gasLift needs a positive tubing pressure at"
                " section " + std::to_string(gasLiftCell_));
    const GasLiftValve valve{gl.domePressure, gl.areaRatio,
                             gl.springPressure, gl.portArea,
                             gl.dischargeCoeff, gl.kappa};
    const GasLiftValveThresholds th = gasLiftValveThresholds(valve, pt);
    const double cVol = cfg_.fluid.gasR * gl.casingTemperature
                      / gl.casingVolume; // Pa per kg
    auto rateAt = [&](double p, bool& choked) -> double
    {
        choked = false;
        if (!(p > pt)) return 0.0;
        const double rhoUp = p / (cfg_.fluid.gasR * gl.casingTemperature);
        const GasLiftValveFlow fl = gasLiftValveFlow(valve, p, rhoUp, pt);
        choked = fl.choked;
        return fl.massRate;
    };
    // implicit Euler on the casing mass balance:
    //   V_c/(gasR T_c) (Pc_new - Pc_old) = dt (supply - mdot(Pc_new, Pt)).
    // Its residual is strictly increasing in Pc_new (mdot is non-decreasing),
    // so a bracketed bisection to 1e-12 relative has a unique root.
    auto solveOpen = [&](double pOld, double& pOut, double& rateOut,
                         bool& chokedOut) -> void
    {
        auto residual = [&](double p, double& r, bool& c) -> double
        {
            r = rateAt(p, c);
            return p - pOld - dt * cVol * (gl.supplyRate - r);
        };
        double lo = 0.0;
        double rHi = 0.0;
        bool cHi = false;
        double hi = std::max(pOld + dt * cVol * gl.supplyRate, pt) + 1.0;
        double gHi = residual(hi, rHi, cHi);
        int grow = 0;
        while (gHi < 0.0 && grow++ < 200)
        {
            hi *= 2.0;
            gHi = residual(hi, rHi, cHi);
        }
        if (!(gHi >= 0.0))
            cfFatal("twoFluid: gasLift casing pressure root has no upper"
                    " bracket");
        for (int it = 0; it < 200; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            double rM = 0.0;
            bool cM = false;
            const double gM = residual(mid, rM, cM);
            if (gM > 0.0) hi = mid;
            else lo = mid;
            if (hi - lo <= 1e-12 * std::max(1.0, hi)) break;
        }
        pOut = 0.5 * (lo + hi);
        rateOut = rateAt(pOut, chokedOut);
    };
    const double pOld = gasLiftPc_;
    double pNew = pOld;
    double rate = 0.0;
    bool choked = false;
    if (!gasLiftOpen_)
    {
        const double pTry = pOld + dt * cVol * gl.supplyRate;
        if (pTry >= th.openingPressure)
        {
            solveOpen(pOld, pNew, rate, choked);
            gasLiftOpen_ = true;
        }
        else
        {
            pNew = pTry;
            rate = 0.0;
            choked = false;
            gasLiftOpen_ = false;
        }
    }
    else
    {
        solveOpen(pOld, pNew, rate, choked);
        // one-step hysteresis: an open valve closes only when its own open
        // solution falls to the closing pressure, and only while the spread
        // is non-negative (with Pvo < Pvc the port "runs open").
        if (pNew <= th.closingPressure
            && th.openingPressure >= th.closingPressure)
        {
            gasLiftOpen_ = false;
            pNew = pOld + dt * cVol * gl.supplyRate;
            rate = 0.0;
            choked = false;
        }
    }
    gasLiftPc_ = pNew;
    gasLiftRate_ = rate;
    gasLiftChoked_ = choked;
    if (rate > 0.0)
    {
        const double area = 0.25 * M_PI * diameter_ * diameter_;
        gasMass_[gasLiftCell_] += dt * rate / area;
        gasLiftCum_ += dt * rate;
    }
}

void TwoFluidPipe::entrainmentStep(double dt)
{
    if (!cfg_.entrainmentOn) return;
    static constexpr double kTol = 1e-9;
    const TwoFluidEntrainment& en = cfg_.entrainment;
    for (int i = 0; i < n_; ++i)
    {
        if (alpha_[i] <= kTol) continue; // no liquid: nothing to split
        // the equilibrium fraction reads the closure gas velocity of the
        // just-transported state; implicit Euler on the linear relaxation
        // dd/dt = (E_eq(vG) - d) / relaxTime
        const double a = alpha_[i];
        const double s = slipClosure() ? slip_[i] : 0.0;
        const double vG = gasVelocity(a, s, i);
        double eEq;
        if (en.law == 1)
        {
            // 5.564 (ENTRAINWAVE): Ishii-Mishima droplet entrainment with an
            // optional Kelvin-Helmholtz wave-inception gate; see TwoFluid.h
            const double jG = (1.0 - a) * vG;
            const double jL = liquidFlux(a, s, i);
            const double rhoG = cellGasDensity(i);
            const double rhoL = compositionLiquidDensity(i);
            const double muL = liquidViscosityAt(i);
            bool waveOk = true;
            if (en.waveInception)
            {
                const double drho = rhoL - rhoG;
                if (!(drho > 0.0) || !(rhoG > 0.0))
                    waveOk = false;
                else
                {
                    const double uKH = std::pow(4.0 * 9.81 * en.surfaceTension
                                                * drho / (rhoG * rhoG), 0.25);
                    const double vL = a > 1e-12 ? jL / a : 0.0;
                    waveOk = std::abs(vG - vL) > uKH;
                }
            }
            eEq = 0.0;
            if (waveOk && jG > 0.0 && jL > 0.0 && muL > 0.0 && rhoG > 0.0
                && rhoL > 0.0 && diameter_ > 0.0)
            {
                const double we = rhoG * jG * jG * diameter_
                                / en.surfaceTension;
                const double reL = rhoL * jL * diameter_ / muL;
                eEq = std::tanh(7.25e-7 * std::pow(we, 1.25)
                                * std::pow(reL, 0.25));
                eEq = std::min(std::max(eEq, 0.0), 1.0);
            }
        }
        else
        {
            eEq = std::min(std::max((vG - en.vCrit) / en.vRef, 0.0), 1.0);
        }
        entrained_[i] += (eEq - entrained_[i]) * dt / (en.relaxTime + dt);
    }
}

// 5.696: fullyCoupled hydrate/wax/freezeout sources. At the start of the
// step (before the warm-up/transport moves any member state) freeze the local
// reaction increments from the old committed state; the five-row block then
// carries the hydrate gas sink in R4 and the latent release/absorption in R5,
// and after the block the increments are added to the transported stores.
void TwoFluidPipe::freezeFullyCoupledReactions(double dt)
{
    fcpHydrateDh_.assign(n_, 0.0);
    fcpWaxDw_.assign(n_, 0.0);
    fcpFreezeDw_.assign(n_, 0.0);
    if (cfg_.hydrateOn)
    {
        static constexpr double kTol = 1e-9;
        const TwoFluidHydrate& hy = cfg_.hydrate;
        const std::vector<double> p = cellPressure();
        for (int i = 0; i < n_; ++i)
        {
            const double ag = 1.0 - alpha_[i];
            if (ag <= 1e-12)
                cfFatal("twoFluid: hydrate kinetics needs gas volume in every"
                        " cell - keep a gas-bearing holdup");
            const double dT = equilibriumTemperatureInhibited(p[i], i)
                            - sectionTemperature(i);
            const double hOld = hydrate_[i];
            const double total = water_[i] + hOld;
            double hNew;
            if (dT >= 0)
            {
                hNew = (hOld / dt + hy.growthRate * dT * total)
                     / (1.0 / dt + hy.growthRate * dT);
                const double trace = kTol
                    * (tableZoneAtCell(i) ? cellGasDensity(i)
                                          : cfg_.fluid.rhoG) * dxs_[i];
                const double dhMax = (gasMass_[i] - trace)
                                   / (hy.gasContent * alpha_[i] * dxs_[i]);
                hNew = std::min(hNew, hOld + std::max(dhMax, 0.0));
            }
            else
            {
                hNew = hOld / (1.0 + dt * hy.dissociationRate * (-dT));
            }
            hNew = std::min(std::max(hNew, 0.0), total);
            const double dh = hNew - hOld;
            fcpHydrateDh_[i] = dh;
            hydrateDelta_[i] = alpha_[i] * dh;
        }
    }
    if (cfg_.waxOn)
    {
        const TwoFluidWax& wx = cfg_.wax;
        for (int i = 0; i < n_; ++i)
        {
            const double xSat = wx.activity
                ? pvt::coutinhoWaxSaturationMoleFraction(
                      sectionTemperature(i), wx.meltingTemperature,
                      wx.fusionEnthalpy, wx.deltaWax, wx.deltaOil, wx.vWax)
                : pvt::waxSaturationMoleFraction(
                      sectionTemperature(i), wx.meltingTemperature,
                      wx.fusionEnthalpy);
            const double drive = wx.waxFraction - xSat;
            const double wEq = std::max(drive, 0.0);
            const double k = drive > 0 ? wx.growthRate : wx.dissolutionRate;
            const double wNew = std::min(
                std::max((wax_[i] / dt + k * wEq) / (1.0 / dt + k), 0.0),
                wx.waxFraction);
            const double dw = wNew - wax_[i];
            fcpWaxDw_[i] = dw;
            waxDelta_[i] = alpha_[i] * dw;
        }
    }
    if (cfg_.freezeoutOn)
    {
        const TwoFluidFreezeout& fr = cfg_.freezeout;
        for (int i = 0; i < n_; ++i)
        {
            const double drive = fr.dissolvedFraction
                - pvt::waxSaturationMoleFraction(
                      sectionTemperature(i), fr.meltingTemperature,
                      fr.fusionEnthalpy);
            const double wEq = std::max(drive, 0.0);
            const double k = drive > 0 ? fr.growthRate : fr.dissolutionRate;
            const double wNew = std::min(
                std::max((freeze_[i] / dt + k * wEq) / (1.0 / dt + k), 0.0),
                fr.dissolvedFraction);
            const double dw = wNew - freeze_[i];
            fcpFreezeDw_[i] = dw;
            freezeDelta_[i] = alpha_[i] * dw;
        }
    }
}

void TwoFluidPipe::applyFrozenReactionStores()
{
    for (int i = 0; i < n_; ++i)
    {
        if (cfg_.hydrateOn && static_cast<int>(fcpHydrateDh_.size()) == n_)
        {
            const double dh = fcpHydrateDh_[i];
            water_[i] = std::min(std::max(water_[i] - dh, 0.0), 1.0);
            hydrate_[i] = std::min(std::max(hydrate_[i] + dh, 0.0), 1.0);
        }
        if (cfg_.waxOn && static_cast<int>(fcpWaxDw_.size()) == n_)
            wax_[i] = std::min(std::max(wax_[i] + fcpWaxDw_[i], 0.0),
                               cfg_.wax.waxFraction);
        if (cfg_.freezeoutOn
            && static_cast<int>(fcpFreezeDw_.size()) == n_)
            freeze_[i] = std::min(
                std::max(freeze_[i] + fcpFreezeDw_[i], 0.0),
                cfg_.freezeout.dissolvedFraction);
    }
}

void TwoFluidPipe::hydrateStep(double dt)
{
    if (!cfg_.hydrateOn) return;
    static constexpr double kTol = 1e-9;
    const TwoFluidHydrate& hy = cfg_.hydrate;
    // the subcooling uses the just-transported state: the EOS pressure of
    // the transported gas inventory and the current section temperature
    const std::vector<double> p = cellPressure();
    for (int i = 0; i < n_; ++i)
    {
        const double ag = 1.0 - alpha_[i];
        if (ag <= 1e-12)
            cfFatal("twoFluid: hydrate kinetics needs gas volume in every"
                    " cell - keep a gas-bearing holdup");
        // with inhibitor{} the equilibrium line is depressed at the local
        // transported fraction - the Hammerschmidt linear term, or the
        // rigorous activity root when inhibitorEquilibrium{} is declared
        // (5.163); without, the declared curve verbatim (exactly the old
        // difference)
        const double dT = equilibriumTemperatureInhibited(p[i], i)
                        - sectionTemperature(i);
        const double hOld = hydrate_[i];
        // hydrate-able slurry material: free water plus existing hydrate
        // (oil is inert); the growth law converges to the full conversion
        const double total = water_[i] + hOld;
        double hNew;
        if (dT >= 0)
        {
            // implicit Euler on dh/dt = kg dT (total - h)
            hNew = (hOld / dt + hy.growthRate * dT * total)
                 / (1.0 / dt + hy.growthRate * dT);
            // gas availability: gasContent kg per m3 of hydrate off the EOS
            // inventory, capped so the mass stays non-negative
            const double trace = kTol
                * (tableZoneAtCell(i) ? cellGasDensity(i)
                                        : cfg_.fluid.rhoG) * dxs_[i];
            const double dhMax = (gasMass_[i] - trace)
                               / (hy.gasContent * alpha_[i] * dxs_[i]);
            hNew = std::min(hNew, hOld + std::max(dhMax, 0.0));
        }
        else
        {
            // implicit Euler on dh/dt = -kd |dT| h
            hNew = hOld / (1.0 + dt * hy.dissociationRate * (-dT));
        }
        hNew = std::min(std::max(hNew, 0.0), total);
        const double dh = hNew - hOld;
        // 1:1 volume move between free water and hydrate (the
        // volume-preserving convention of the network kernel)
        water_[i] = std::min(std::max(total - hNew, 0.0), 1.0);
        hydrate_[i] = hNew;
        // stoichiometric gas mass sink on the per-area EOS inventory
        // (reappears on dissociation)
        gasMass_[i] -= hy.gasContent * alpha_[i] * dh * dxs_[i];
        // hydrate volume change per bulk m3: the latent-heat source the
        // thermal step consumes (positive = release)
        hydrateDelta_[i] = alpha_[i] * dh;
    }
}

// G10: sand / cuttings exchange between the suspended load (rides the
// liquid, transported in transportStep) and the static bed. One-sided
// switch on the mixture velocity: below the declared critical velocity the
// suspended fraction settles across half the bore (rate vt/(D/2), implicit
// Euler), above it the bed erodes at erodeRate (vM/uCrit - 1) (implicit
// Euler). The cell's total sand volume alpha*S + B changes only by
// transport; both sides are exactly reproducible closed forms.
void TwoFluidPipe::sandStep(double dt)
{
    if (!cfg_.sandOn) return;
    const TwoFluidSand& sd = cfg_.sand;
    const double vM = vM_;
    if (vM < sd.criticalVelocity)
    {
        const double k = sd.terminalVelocity / (0.5 * diameter_);
        for (int i = 0; i < n_; ++i)
        {
            const double sNew = sandFrac_[i] / (1.0 + dt * k);
            bed_[i] += alpha_[i] * (sandFrac_[i] - sNew);
            sandFrac_[i] = sNew;
        }
    }
    else if (sd.erodeRate > 0)
    {
        const double k = sd.erodeRate * (vM / sd.criticalVelocity - 1.0);
        const double kEps = 1e-12;
        for (int i = 0; i < n_; ++i)
        {
            const double bRelaxed = bed_[i] / (1.0 + dt * k);
            if (alpha_[i] <= kEps)
            {
                // no liquid to suspend into: the bed keeps the sand rather
                // than silently dropping it
                continue;
            }
            const double eroded = bed_[i] - bRelaxed;
            const double capacity = alpha_[i] * std::max(0.0, 1.0 - sandFrac_[i]);
            const double moved = std::min(eroded, capacity);
            sandFrac_[i] += moved / alpha_[i];
            bed_[i] -= moved; // whatever the suspension cannot take stays put
        }
    }
}

void TwoFluidPipe::compositionStep(double)
{
    if (!cfg_.compositionOn) return;
    // 5.550 (GASCOMP): publish the transported gas-phase mass fractions as the
    // EOS gas mole fractions y before the pressure closure is priced.
    if (cfg_.compositionGasPhase && cfg_.compositionRealGas)
    {
        const int ncG = static_cast<int>(cfg_.compositionNames.size());
        const std::vector<double> M
            = twoFluidComponentMolarMasses(cfg_.compositionNames);
        std::vector<double> Ym(ncG, 0.0), ym;
        for (int i = 0; i < n_; ++i)
        {
            double s = 0.0;
            for (int k = 0; k < ncG - 1; ++k)
            {
                Ym[k] = gasY_[k][i];
                s += Ym[k];
            }
            Ym[ncG - 1] = std::max(0.0, 1.0 - s);
            twoFluidMassToMole(Ym, M, ym);
            for (int k = 0; k < ncG - 1; ++k) compY_[k][i] = ym[k];
        }
    }
    // G1: per-cell PR flash of the transported feed at the cell's own
    // (T, p) - the transient counterpart of the steady liveFlash (5.121).
    // Pure diagnostic: the result lands in compBeta_/compRhoL_/compRhoG_
    // for the report and the cellVaporFraction() accessor; the momentum,
    // holdup and density fields never read it.
    // 5.549 (TFLZONE): the coupled route is resolved per section (a fluidZones
    // zone override or the case-level composition.coupledFlash). The lagged
    // pressure field is only needed when at least one section runs the lagged
    // closure, so an all-coupled deck keeps the pre-5.549 allocation exactly.
    bool anyLagged = false;
    for (int i = 0; i < n_; ++i)
        if (!coupledFlashAtCell(i)) { anyLagged = true; break; }
    const std::vector<double> p = (eosOn() && anyLagged)
                                      ? cellPressure()
                                      : std::vector<double>();
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    std::vector<double> z(nc, 0.0);
    for (int i = 0; i < n_; ++i)
    {
        const bool coupled = coupledFlashAtCell(i);
        double s = 0.0;
        for (int k = 0; k < nc - 1; ++k)
        {
            z[k] = compZ_[k][i];
            s += z[k];
        }
        z[nc - 1] = std::max(0.0, 1.0 - s); // closed fraction
        // flash pressure: the cell's EOS pressure where available, else
        // the declared fixedPressure reference (5.143)
        double pi = flashPRef_;
        CoupledFlashState cst;
        bool haveCoupled = false;
        if (coupled)
        {
            // 5.517 (EOSCPL): solve the per-cell flash-pressure loop to its
            // fixed point at the cell's gas inventory density, so the
            // reported pressure, flash phase split and gas composition all
            // belong to one EOS state (instead of lagging y one step)
            const double ag = 1.0 - alpha_[i];
            if (ag > 1e-12 && gasMass_[i] > 0.0)
            {
                cst = coupledFlashAt(i, z, sectionTemperature(i),
                                     gasMass_[i], ag);
                if (!(cst.p > 0.0)
                    || static_cast<int>(cst.y.size()) != nc)
                    cfFatal("twoFluid: composition coupledFlash: no coupled"
                            " state in cell " + std::to_string(i));
                pi = cst.p;
                haveCoupled = true;
            }
        }
        else if (eosOn() && p[i] > 0)
        {
            pi = p[i];
        }
        if (!(pi > 0))
            cfFatal("twoFluid: composition flash: no pressure in cell "
                    + std::to_string(i) + " (liquid-full cell with no"
                    " fixedPressure reference) - reduce dt or declare a"
                    " fixedPressure boundary");
        pvt::Mixture feed;
        for (int k = 0; k < nc; ++k)
            feed.add(pvt::requireComponent(cfg_.compositionNames[k]), z[k]);
        // 5.458 (C1): the three-phase route. Everything this branch writes is a
        // NEW array except compBeta_/compRhoL_/compRhoG_, which keep their meaning
        // (vapour mole fraction, PR liquid and vapour mass densities - now of the
        // HYDROCARBON liquid). No water partition is invented: without an
        // activityModels{} block the primitive's documented degenerate route returns
        // the two-phase answer exactly, so betaW is identically zero there.
        if (cfg_.compositionThreePhase)
        {
            const pvt::ThreePhaseControls tpc; // library defaults, no case keys
            const pvt::ThreePhaseResult tr = pvt::threePhaseFlash(
                feed, static_cast<std::size_t>(cfg_.compositionWaterIndex),
                sectionTemperature(i), pi,
                cfg_.compositionActivityOn ? &cfg_.compositionActivity : nullptr, tpc);
            const std::size_t wi = static_cast<std::size_t>(cfg_.compositionWaterIndex);
            if (std::fabs(tr.betaV + tr.betaO + tr.betaW - 1.0) > 1.0e-9)
                cfFatal("twoFluid: composition threePhase: phase amounts do not"
                        " close in cell " + std::to_string(i));
            if (!(tr.liquidMassDensity > 0.0) || !(tr.vapourMassDensity > 0.0))
                cfFatal("twoFluid: composition threePhase: non-positive phase"
                        " density in cell " + std::to_string(i));
            compBeta_[i] = tr.betaV;
            compBetaO_[i] = tr.betaO;
            compBetaW_[i] = tr.betaW;
            compWvap_[i]  = tr.y.size()  == static_cast<std::size_t>(nc) ? tr.y[wi] : 0.0;
            compWoil_[i]  = tr.xO.size() == static_cast<std::size_t>(nc) ? tr.xO[wi] : 0.0;
            compWaqua_[i] = tr.xW.size() == static_cast<std::size_t>(nc) ? tr.xW[wi] : 0.0;
            compBalance_[i] = tr.balanceResidual;
            compRhoL_[i] = tr.liquidMassDensity;
            compRhoG_[i] = tr.vapourMassDensity;
            if (cfg_.massTransferOn)
            {
                // the vapour MASS fraction of the whole three-phase inventory: the
                // aqueous liquid counts in the denominator now, which is the point
                // of resolving it at all
                const double mTot = tr.betaV * tr.vapourMolarMass
                                  + tr.betaO * tr.liquidMolarMass
                                  + tr.betaW * tr.aqueousMolarMass;
                if (!(mTot > 0.0))
                    cfFatal("twoFluid: composition threePhase: zero phase mass in"
                            " cell " + std::to_string(i));
                compWV_[i] = tr.betaV * tr.vapourMolarMass / mTot;
            }
            if (cfg_.compositionFlashFeedback)
            {
                // 5.431's no-slip mixture density, now priced over ALL the phases the
                // cell resolved: the free aqueous liquid carries real volume, so
                // ignoring it would make a resolved water partition invisible to the
                // gravity and inertia terms and the whole arm decorative. The term is
                // added only when the cell actually resolved an aqueous phase, so the
                // degenerate (no activity model) route reproduces 5.431 bit for bit.
                const double beta = tr.betaV;
                const double wWater = tr.betaW;
                const double mOil = (1.0 - beta - wWater);
                const double mL = mOil * tr.liquidMolarMass;
                const double mV = beta * tr.vapourMolarMass;
                const double mtot = mL + mV;
                if (!(mtot > 0.0))
                    cfFatal("twoFluid: composition threePhase feedback: zero phase"
                            " mass in cell " + std::to_string(i));
                double specVol = mL / mtot / tr.liquidMassDensity
                               + mV / mtot / tr.vapourMassDensity;
                if (wWater > 0.0)
                {
                    if (!(tr.aqueousMassDensity > 0.0))
                        cfFatal("twoFluid: composition threePhase: an aqueous phase"
                                " was resolved in cell " + std::to_string(i)
                                + " without a positive mass density");
                    const double mW = tr.betaW * tr.aqueousMolarMass;
                    specVol = (mL / tr.liquidMassDensity + mV / tr.vapourMassDensity
                               + mW / tr.aqueousMassDensity)
                            / (mtot + mW);
                }
                compRhoMix_[i] = specVol > 0.0 ? 1.0 / specVol : 0.0;
            }
            continue;
        }
        pvt::FlashResult fr;
        if (haveCoupled)
        {
            // 5.517 (EOSCPL): the flash state already solved at the coupled
            // pressure (coupledFlashAt refreshed it at the accepted y)
            fr.vaporFraction = cst.beta;
            fr.liquidMassDensity = cst.rhoL;
            fr.vapourMassDensity = cst.rhoG;
            fr.liquidMolarMass = cst.liquidMolarMass;
            fr.vapourMolarMass = cst.vapourMolarMass;
            fr.vapourComposition = cst.y;
        }
        else
        {
            fr = pvt::tpFlash(feed, sectionTemperature(i), pi);
        }
        // the steady liveFlash precedent (5.121) prices the returned
        // state without rejecting an unconverged RR iterate; the result
        // here is diagnostic-only, so do the same
        if (!(fr.liquidMassDensity > 0.0) || !(fr.vapourMassDensity > 0.0))
            cfFatal("twoFluid: composition flash: non-positive phase"
                    " density in cell " + std::to_string(i));
        compBeta_[i] = fr.vaporFraction;
        compRhoL_[i] = fr.liquidMassDensity;
        compRhoG_[i] = fr.vapourMassDensity;
        // 5.483 (REALEOS): the gas-phase mole fractions of this flash price
        // the next step's cell pressure closure - one EOS lag per step, the
        // same freezing philosophy as the VARDEN 3D closure (single-phase
        // flashes return y = z, the flash's incipient-vapour convention)
        if (cfg_.compositionRealGas && !cfg_.compositionGasPhase)
            for (int k = 0; k < nc - 1; ++k)
                compY_[k][i] = fr.vapourComposition[k];
        // J3 (5.451): the same mole->mass reweighting the 5.431 feedback
        // uses, kept for the mass-transfer closure to consume
        if (cfg_.massTransferOn)
        {
            const double beta = fr.vaporFraction;
            const double mtot = (1.0 - beta) * fr.liquidMolarMass
                              + beta * fr.vapourMolarMass;
            if (!(mtot > 0.0))
                cfFatal("twoFluid: massTransfer: zero phase mass in cell"
                        " " + std::to_string(i));
            compWV_[i] = beta * fr.vapourMolarMass / mtot;
        }
        // 5.431 (T33): when feedback is on, form the no-slip homogeneous
        // mixture density the SAME way the tested steady liveFlash does
        // (5.194): beta is a MOLE vapour fraction, so weight each phase by
        // (moles x molar mass) to get mass fractions, then combine specific
        // volumes. Single-phase collapses to the one PR root. This is a
        // reweighting of the conserved phase inventories - it never writes
        // gasMass_, so it cannot trip the gas-mass guard.
        if (cfg_.compositionFlashFeedback)
        {
            const double beta = fr.vaporFraction;
            const double mL = (1.0 - beta) * fr.liquidMolarMass;
            const double mV = beta * fr.vapourMolarMass;
            const double mtot = mL + mV;
            if (!(mtot > 0.0))
                cfFatal("twoFluid: composition flash feedback: zero phase"
                        " mass in cell " + std::to_string(i));
            const double wL = mL / mtot;
            const double wV = mV / mtot;
            const double specVol = wL / fr.liquidMassDensity
                                 + wV / fr.vapourMassDensity;
            compRhoMix_[i] = specVol > 0.0 ? 1.0 / specVol : 0.0;
        }
    }
}

// J3 (5.451): the flash -> holdup / interphase mass transfer closure. The
// per-cell flash (compositionStep, run first on the step's committed state)
// priced the equilibrium vapour MASS fraction wV of this cell's total
// inventory; the gas inventory relaxes to mG_eq = wV * mTotal with an
// implicit Euler point update on Gamma = (mG_eq - mG)/tau:
//   mG_new = (mG_old + (dt/tau) mG_eq) / (1 + dt/tau)
// and the transferred mass moves the holdup by its LIQUID volume exactly,
//   alpha_new = alpha_old - (mG_new - mG_old) / (rhoL dx),
// so the cell's total mass is invariant to the last bit and alpha stays in
// [0, 1] for any dt (mG_eq in [0, mTotal] by construction: wV is a mass
// fraction). The new mG re-prices the EOS pressure, which is the next
// step's flash input - the closed loop the batch asked for. The
// linearisation is implicit in mG and one step lagged in mG_eq, the same
// freezing philosophy as the friction/drag secants; the transferred mass
// carries no rider composition and no momentum (v1 boundary, like the
// 5.186 hydrate sink).
void TwoFluidPipe::massTransferStep(double dt)
{
    if (!cfg_.massTransferOn) return;
    // 5.487 (MTFULL): with implicit true the six-equation block-Newton rows
    // (assembleImplicitPV R3/R4) own the transfer; the fractional point update
    // must not run again and double-count it. The per-cell delta is filled
    // there after the converged commit (for the latent-heat rider).
    if (cfg_.massTransferImplicit) return;
    // 5.691: the fullyCoupled block already priced and committed the transfer
    // (including latent heat); the split point update must not double-count.
    if (cfg_.sixEquationOn && cfg_.sixEquation.fullyCoupled) return;
    const double r = dt / cfg_.massTransferTau;
    const double w = r / (1.0 + r);
    for (int i = 0; i < n_; ++i)
    {
        // 5.483 (REALEOS): the exchange prices the liquid holdup at the
        // cell's own flash liquid density (declared rhoL when realGas off)
        const double rhoL = compositionLiquidDensity(i);
        const double mTotal = gasMass_[i] + rhoL * alpha_[i] * dxs_[i];
        const double mGEq = compWV_[i] * mTotal;
        const double dM = (mGEq - gasMass_[i]) * w;
        // 5.487: the transferred mass this step, positive into the gas
        massTransferDelta_[i] = dM;
        gasMass_[i] += dM;
        alpha_[i] -= dM / (rhoL * dxs_[i]);
    }
}

std::vector<double> TwoFluidPipe::cellComposition(int k) const
{
    if (!cfg_.compositionOn) return {};
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    if (k < 0 || k >= nc)
        cfFatal("twoFluid: cellComposition: component index out of range");
    if (k < nc - 1) return compZ_[k];
    std::vector<double> out(n_, 0.0); // the closed fraction
    for (int i = 0; i < n_; ++i)
    {
        double s = 0.0;
        for (int j = 0; j < nc - 1; ++j) s += compZ_[j][i];
        out[i] = 1.0 - s;
    }
    return out;
}

// 5.483 (REALEOS): the transient real-gas cell state (actual gas density and
// the liquid density the closure prices) reported for the independent check.
TwoFluidPipe::CellRealGasState TwoFluidPipe::cellRealGasState(int i) const
{
    CellRealGasState r;
    if (!realGasOn() || i < 0 || i >= n_) return r;
    const double ag = 1.0 - alpha_[i];
    r.rhoG = ag > 1e-12 ? gasMass_[i] / (ag * dxs_[i]) : 0.0;
    r.rhoL = compositionLiquidDensity(i);
    return r;
}

std::vector<double> TwoFluidPipe::cellGasComposition(int k) const
{
    if (!compositionRealGas()) return {};
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    if (k < 0 || k >= nc)
        cfFatal("twoFluid: cellGasComposition: component index out of range");
    if (k < nc - 1) return compY_[k];
    std::vector<double> out(n_, 0.0); // the closed fraction
    for (int i = 0; i < n_; ++i)
    {
        double s = 0.0;
        for (int j = 0; j < nc - 1; ++j) s += compY_[j][i];
        out[i] = 1.0 - s;
    }
    return out;
}

// 5.549 (TFLZONE): the coupled-flash route actually in force in section i.
// A fluidZones{} zone covering the section can override the case-level
// composition.coupledFlash (true = coupled fixed point, false = lagged PR
// closure); every other section inherits the declared switch. Outside
// composition eos pengRobinson no cell runs the coupled route.
std::vector<double> TwoFluidPipe::cellGasMassComposition(int k) const
{
    if (!compositionGasPhaseOn()) return {};
    const int nc = static_cast<int>(cfg_.compositionZ0.size());
    if (k < 0 || k >= nc)
        cfFatal("twoFluid: cellGasMassComposition: component index out of range");
    if (k < nc - 1) return gasY_[k];
    std::vector<double> out(n_, 0.0); // the closed fraction
    for (int i = 0; i < n_; ++i)
    {
        double s = 0.0;
        for (int j = 0; j < nc - 1; ++j) s += gasY_[j][i];
        out[i] = std::max(0.0, 1.0 - s);
    }
    return out;
}

bool TwoFluidPipe::coupledFlashAtCell(int i) const
{
    if (!cfg_.compositionOn || !cfg_.compositionRealGas) return false;
    if (i >= 0 && i < n_
        && static_cast<int>(fluidZoneOf_.size()) == n_)
    {
        const int zi = fluidZoneOf_[i];
        if (zi >= 0 && zi < static_cast<int>(cfg_.fluidZones.size())
            && cfg_.fluidZones[zi].coupledFlash >= 0)
            return cfg_.fluidZones[zi].coupledFlash == 1;
    }
    return cfg_.compositionCoupledFlash;
}

bool TwoFluidPipe::compositionCoupledActive() const
{
    if (!cfg_.compositionOn || !cfg_.compositionRealGas) return false;
    if (cfg_.compositionCoupledFlash) return true;
    for (const TwoFluidFluidZone& zn : cfg_.fluidZones)
        if (zn.coupledFlash == 1) return true;
    return false;
}

void TwoFluidPipe::waxStep(double dt)
{
    if (!cfg_.waxOn) return;
    const TwoFluidWax& wx = cfg_.wax;
    // The LOCAL reaction is per section on its own current temperature;
    // convection of the deposited fraction happens in transportStep (5.97).
    // The dissolved wax is a per-cell store: total wax z (the declared
    // fraction) splits into dissolved c and deposited w, c + w = z. The
    // van't Hoff equilibrium leaves c = min(z, x_sat(T)) dissolved, so the
    // equilibrium deposit is
    //   w_eq = max(0, z - x_sat(T))
    // and the cell relaxes to it at first order:
    //   dw/dt = -k (w - w_eq),  k = growthRate if w < w_eq (precipitation),
    //                                dissolutionRate otherwise.
    // Implicit Euler keeps w in [0, w_eq] <= z unconditionally and is exactly
    // reproducible by a checker using nothing but exp and the two declared
    // constants: w_new = (w/dt + k w_eq) / (1/dt + k).
    for (int i = 0; i < n_; ++i)
    {
        // The saturation arm: default is the ideal van't Hoff line, bit for
        // bit the 5.96 path. wax{ activity yes; } switches to the Coutinho
        // regular-solution form (x_sat / gamma_wax, gamma_wax >= 1), so the
        // equilibrium deposit w_eq = max(0, z - x_sat) grows. The priced
        // x_sat rides in waxSat_ for the gated report column.
        const double xSat = wx.activity
            ? pvt::coutinhoWaxSaturationMoleFraction(
                  sectionTemperature(i), wx.meltingTemperature,
                  wx.fusionEnthalpy, wx.deltaWax, wx.deltaOil, wx.vWax)
            : pvt::waxSaturationMoleFraction(
                  sectionTemperature(i), wx.meltingTemperature,
                  wx.fusionEnthalpy);
        waxSat_[i] = xSat;
        const double drive = wx.waxFraction - xSat;
        const double wEq = std::max(drive, 0.0);
        const double k = drive > 0 ? wx.growthRate : wx.dissolutionRate;
        const double wNew = std::min(
            std::max((wax_[i] / dt + k * wEq) / (1.0 / dt + k), 0.0),
            wx.waxFraction);
        const double dw = wNew - wax_[i];
        wax_[i] = wNew;
        // precipitation (dw > 0) releases latent heat per m3 of liquid wax;
        // dissolution absorbs it. The thermal step consumes this source.
        waxDelta_[i] = alpha_[i] * dw;
    }
}

// 5.474 (F3): generic freezeout / ice precipitation. Three stages per
// section on its own current temperature, the waxStep (5.96) recursion:
//   1. solubility   x_sat(T) = exp[-(dHf/R)(1/T - 1/Tf)]  (declared Tf/dHf)
//   2. supersaturation  S = z / x_sat,  w_eq = max(0, z - x_sat)
//   3. deposition   dw/dt = -k(w - w_eq), implicit Euler
//                   w_new = (w/dt + k w_eq)/(1/dt + k), clamped to [0, z]
// Precipitation (dw > 0) releases latentHeat per m3 of solid; the thermal
// step consumes freezeDelta_ exactly as it consumes waxDelta_.
void TwoFluidPipe::freezeoutStep(double dt)
{
    if (!cfg_.freezeoutOn) return;
    const TwoFluidFreezeout& fr = cfg_.freezeout;
    for (int i = 0; i < n_; ++i)
    {
        const double xSat = pvt::waxSaturationMoleFraction(
            sectionTemperature(i), fr.meltingTemperature, fr.fusionEnthalpy);
        freezeSat_[i] = xSat;
        // S = z / x_sat: > 1 supersaturated, < 1 undersaturated (x_sat > 0
        // by construction of exp; guard the underflow at T -> 0 anyway)
        freezeSup_[i] = xSat > 0 ? fr.dissolvedFraction / xSat : 0.0;
        const double drive = fr.dissolvedFraction - xSat;
        const double wEq = std::max(drive, 0.0);
        const double k = drive > 0 ? fr.growthRate : fr.dissolutionRate;
        const double wNew = std::min(
            std::max((freeze_[i] / dt + k * wEq) / (1.0 / dt + k), 0.0),
            fr.dissolvedFraction);
        const double dw = wNew - freeze_[i];
        freeze_[i] = wNew;
        freezeDelta_[i] = alpha_[i] * dw;
    }
}

// 5.98/5.99: one owner for the thin-layer diameter. The deposit that shrinks
// the wall-shear bore is the TOTAL of every depositing species (wax +
// asphaltene + scale); with only wax declared this is exactly the 5.98
// behavior, bit for bit. 5.227: with blockage{} the hydrate layer runs here
// and is charged linearly on top (d_eff = d_deposit - 2 * delta).
void TwoFluidPipe::refreshDepositDiameter(double dt)
{
    const bool waxFb = cfg_.waxOn && cfg_.wax.feedback;
    const bool freezeFb = cfg_.freezeoutOn && cfg_.freezeout.feedback;
    const bool sandFb = cfg_.sandOn && cfg_.sand.feedback;
    // 5.272/5.273/5.275: the three new deposition layers run here (they need
    // the step's dt for their growth laws) and charge the bore linearly on
    // the same channel as the 5.227 blockage layer.
    const bool layerFb = cfg_.hydrateDepositOn || cfg_.waxDepositOn
                      || cfg_.scaleDepositOn;
    if (!waxFb && !freezeFb && !sandFb && !cfg_.blockageOn
        && !cfg_.hydraulicFeedbackOn && !layerFb)
        return;
    // (cfg_.blockageOn already gates the 5.411 plug: plug{} lives inside it)
    if (cfg_.blockageOn) hydrateBlockageStep(dt);
    // 5.411 (T4): the plug rides the same owner as the 5.227 layer because it
    // consumes the same dEff_ channel - the area occlusion simply adds to the
    // deposit term below instead of subtracting a thickness from the bore.
    if (cfg_.blockageOn && cfg_.blockage.plug.on) hydratePlugStep(dt);
    if (cfg_.blockageOn && cfg_.blockage.plug.on
        && cfg_.blockage.plug.propagate) plugPropagateStep(dt);
    if (cfg_.hydrateDepositOn) hydrateDepositStep(dt);
    if (cfg_.waxDepositOn) waxDepositStep(dt);
    if (cfg_.scaleDepositOn) scaleDepositStep(dt);
    for (int i = 0; i < n_; ++i)
    {
        const double w = (cfg_.waxOn ? wax_[i] : 0.0)
            + (freezeFb ? freeze_[i] : 0.0)
            + (cfg_.asphalteneOn ? asph_[i] : 0.0)
            + (cfg_.scaleOn ? scale_[i] : 0.0)
            + (sandFb ? bed_[i] : 0.0)
            + (cfg_.blockageOn && cfg_.blockage.plug.on ? plug_[i] : 0.0);
        dEff_[i] = diameter_ * std::sqrt(std::max(1.0 - w, 1e-12));
        const double layer = (cfg_.blockageOn ? blockage_[i] : 0.0)
            + (cfg_.hydrateDepositOn ? hydDep_[i] : 0.0)
            + (cfg_.waxDepositOn ? waxDep_[i] : 0.0)
            + (cfg_.scaleDepositOn ? scaleDep_[i] : 0.0);
        if (layer > 0.0)
            dEff_[i] = std::max(dEff_[i] - 2.0 * layer, 1e-12);
    }
}

// 5.227: hydrate blockage. The wall layer obeys the declared deposition /
// erosion balance, implicit Euler exactly as the wax/scale relaxations:
//   delta_new = (delta_old / dt + depositionRate * h) / (1 / dt + erosionRate)
// (erosionRate = 0 degenerates to the pure accumulation delta + dt*dep*h).
// The layer cannot eat more than the bore: it is clamped below D/2 so the
// linear charge keeps d_eff positive. The bridging arm is a latch on the
// FINAL hydrate field of the step: where any section reaches the packing
// fraction the line plugs (vM = 0 on the spot and held by momentumSolve
// for every step the bridge stands); dissociation back below the limit
// releases it.
// 5.411 (T4): plug-level hydrate blockage. See TwoFluidPlug in the header for
// the lifecycle; the implementation notes that matter are:
//
//   * The plug exchanges volume ONLY with the transported slurry term
//     alpha * hydrate of the same section, and the exchange is one subtraction
//     applied to both fields, so plug + alpha * hydrate is invariant to the
//     rounding of the clamp. That is what the checker reads as the budget.
//   * The deciding shear is evaluated on the CURRENT narrowed bore and the
//     area-corrected velocity, both lagged one step (they come from
//     dEff_/plug_ as the previous refresh left them). Lagging is what keeps the
//     relaxation stable: an implicit treatment would need the friction
//     derivative through the plug law.
//   * Growth saturates at maxFraction and erosion at zero; neither branch can
//     create or destroy mass, so with the hydrate kinetics switched off the
//     section budgets sit still unless the flow moves them.
void TwoFluidPipe::hydratePlugStep(double dt)
{
    if (dt <= 0) return;
    const TwoFluidPlug& pg = cfg_.blockage.plug;
    for (int i = 0; i < n_; ++i)
    {
        // wall shear the throat feels: narrowed bore, area-corrected velocity
        const double phi = plug_[i];
        const double open = std::max(1.0 - phi, 1e-9);
        const double d = std::max(diameter_ * std::sqrt(open), 1e-12);
        const double v = std::abs(vM_) / open;
        const double rho = mixtureRhoCell(i);
        const double mu = alpha_[i] * liquidViscosityAt(i)
                        + (1.0 - alpha_[i]) * gasViscosityAt(i);
        const double tau = v > 0.0 && rho > 0.0
            ? churchillFriction(rho * v * d / mu, relrough_[i])
              * 0.125 * rho * v * v
            : 0.0;
        plugShear_[i] = tau;
        const double ratio = tau / pg.criticalShear;
        // 5.411: the failure latch with a depth band. Consolidation runs at the
        // declared rate while the plug holds (it does NOT taper off as the
        // threshold is approached - that is what parked the plug at exactly the
        // marginal size); once the throat shear reaches criticalShear the plug
        // lets go at shearBreak and keeps letting go until its occlusion has
        // fallen to releaseFraction of the depth it had at the burst, which is
        // the re-solidification condition.
        if (!plugFailing_[i] && ratio >= 1.0) {
            plugFailing_[i] = 1;
            plugFailDepth_[i] = phi;
        } else if (plugFailing_[i] && phi <= pg.releaseFraction * plugFailDepth_[i]) {
            plugFailing_[i] = 0;
            plugFailDepth_[i] = 0.0;
        }
        // the slurry inventory of the section (volume fraction of the bore)
        double hy = std::max(alpha_[i] * hydrate_[i], 0.0);
        double dphi = 0.0;
        if (plugFailing_[i]) dphi = -pg.shearBreak * phi * dt;
        else dphi = pg.cohesionGrowth * hy * (1.0 - phi) * dt;
        // one subtraction feeds both sides: whatever the plug gains the slurry
        // loses, and the clamp only trims the transfer, never the sum
        if (dphi > 0.0) dphi = std::min(std::min(dphi, hy), pg.maxFraction - phi);
        else if (dphi < 0.0) dphi = -std::min(-dphi, phi);
        else continue;
        const double newPhi = phi + dphi;
        if (newPhi < 0.0 || newPhi > 1.0) continue;   // never taken, guards
        hy -= dphi;
        plug_[i] = newPhi;
        hydrate_[i] = alpha_[i] > 1e-12 ? hy / alpha_[i] : 0.0;
        if (alpha_[i] <= 1e-12 && dphi < 0.0) hydrate_[i] = 0.0;
    }
}

double TwoFluidPipe::plugMoved() const { return plugTravel_; }

// 5.456 (J8): a plug that has filled its section is a solid piston, and the
// 5.411 lifecycle left it exactly where it formed. This step lets it let go.
//
// DETACHMENT: a cell whose occlusion reaches `detachFraction` releases a
// full-bore lump of length phi * dx and its own bore opens again - the ledger
// unit of the lump is therefore the same metre-of-solid the per-cell occlusion
// is measured in.
//
// MOBILIZATION: the piston balance dp * pi D^2/4 = tau * pi D L priced on the
// plug's OWN length, i.e. dp_mob = 4 criticalShear L / D, using the same
// `criticalShear` the burst latch already carries (no new strength parameter).
// dp is the reported EOS pressure of the cell behind the lump minus the cell
// ahead of it. Short of the balance the plug does not move at all and the line
// keeps loading it; that stall, not a smooth creep, is the behaviour a blocked
// flowline actually shows.
//
// EXTRUSION: past the balance the plug advances at vM_. Behind a full-bore
// piston the fluid has no other cross-section to go through, so the column and
// the plug move together - the mixture velocity IS the plug velocity, and the
// checker reads it off the reported (vsl + vsg).
//
// EXCHANGE: while it travels the lump scavenges `gatherRate` of the occlusion
// of the cell its front stands in and returns `dissolveRate` of itself to the
// slurry of the cell at its rear (or to that cell's wall occlusion where there
// is no liquid to carry it). Every leg moves the same inventory between the
// per-cell occlusion, the travelling lumps and the 5.411 slurry, so
// sum((plug + alpha * hydrate) dx) + sum(lump length) is invariant.
void TwoFluidPipe::plugPropagateStep(double dt)
{
    if (dt <= 0) return;
    const TwoFluidPlug& pg = cfg_.blockage.plug;
    const double total = length_;
    const std::vector<double> p = cellPressure();
    auto cellAt = [&](double arc)
    {
        int idx = 0;
        double acc = 0.0;
        for (int i = 0; i < n_; ++i)
        {
            acc += dxs_[i];
            idx = i;
            if (arc < acc) return i;
        }
        return idx;
    };
    for (int i = 0; i < n_; ++i)
    {
        if (plug_[i] < pg.detachFraction) continue;
        double endArc = 0.0;
        for (int j = 0; j <= i; ++j) endArc += dxs_[j];
        TwoFluidPlugTraveller t;
        t.front = endArc;
        t.volume = plug_[i] * dxs_[i];
        t.active = true;
        t.fromCell = i;
        plug_[i] = 0.0;
        plugFailing_[i] = 0;
        plugFailDepth_[i] = 0.0;
        bool placed = false;
        for (std::size_t k = 0; k < plugTravellers_.size(); ++k)
            if (!plugTravellers_[k].active)
            {
                plugTravellers_[k] = t;
                placed = true;
                break;
            }
        if (!placed) plugTravellers_.push_back(t);
    }
    for (std::size_t k = 0; k < plugTravellers_.size(); ++k)
    {
        TwoFluidPlugTraveller& t = plugTravellers_[k];
        if (!t.active) continue;
        t.gathered = 0.0;
        t.dissolved = 0.0;
        double rear = t.front - t.volume;
        if (rear < 0.0) rear = 0.0;
        const int ri = cellAt(rear);
        const int fi = cellAt(t.front);
        // the drive is read from the cell holding the rear face to the cell just
        // DOWNSTREAM of the front face: a piston shorter than the grid step
        // cannot feel a sub-grid differential, and the cells it stands in are
        // open bore (detaching emptied them), so the first cell ahead of it is
        // the shortest span the model can honestly price the push over
        const int di = std::min(fi + 1, n_ - 1);
        t.dp = p[ri] - p[di];
        t.dpMob = 4.0 * pg.criticalShear * t.volume
                / std::max(1e-12, diameter_);
        t.mobilized = t.dp >= t.dpMob;
        t.speed = t.mobilized ? vM_ : 0.0;
        // the two exchange legs are booked on the cells the lump occupied
        // DURING the step, so the ledger cells are the ones just priced
        if (pg.gatherRate > 0.0 && fi != ri && plug_[fi] > 0.0)
        {
            double g = std::min(pg.gatherRate * plug_[fi] * dxs_[fi] * dt,
                                plug_[fi] * dxs_[fi]);
            if (g > 0.0)
            {
                plug_[fi] -= g / dxs_[fi];
                t.volume += g;
                t.gathered = g;
                t.gSum += g;
            }
        }
        if (pg.dissolveRate > 0.0 && t.volume > 0.0)
        {
            double d = std::min(pg.dissolveRate * t.volume * dt, t.volume);
            if (d > 0.0)
            {
                if (alpha_[ri] > 1e-12)
                    hydrate_[ri] += d / (alpha_[ri] * dxs_[ri]);
                else
                    plug_[ri] += d / dxs_[ri];
                t.volume -= d;
                t.dissolved = d;
                t.dSum += d;
            }
        }
        double adv = t.speed * dt;
        if (t.front + adv > total) adv = total - t.front;   // parked at the exit
        if (adv < 0.0) adv = 0.0;
        t.front += adv;
        plugTravel_ += adv;   // the ledger pays out advance, never piston length
        if (t.front < t.volume) t.front = t.volume;    // cannot leave upstream
        if (t.volume <= 1e-14)
        {
            t.active = false;
            t.volume = 0.0;
            t.speed = 0.0;
            t.mobilized = false;
        }
    }
}

double TwoFluidPipe::plugMax() const
{
    double m = 0.0;
    for (int i = 0; i < n_; ++i) m = std::max(m, plug_[i]);
    return m;
}

double TwoFluidPipe::plugVolume() const
{
    if (n_ <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n_; ++i) sum += plug_[i];
    return sum / n_;
}

double TwoFluidPipe::plugMaxShear() const
{
    double m = 0.0;
    for (int i = 0; i < n_; ++i) m = std::max(m, plugShear_[i]);
    return m;
}

int TwoFluidPipe::plugFailingCount() const
{
    int k = 0;
    for (int i = 0; i < n_; ++i) if (plugFailing_[i]) ++k;
    return k;
}

double TwoFluidPipe::plugBudget() const
{
    if (n_ <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n_; ++i) sum += plug_[i] + alpha_[i] * hydrate_[i];
    return sum / n_;
}

void TwoFluidPipe::hydrateBlockageStep(double dt)
{
    if (dt <= 0) return;
    const TwoFluidBlockage& bk = cfg_.blockage;
    const double deltaMax = 0.5 * diameter_ * (1.0 - 1e-9);
    bool bridged = false;
    for (int i = 0; i < n_; ++i)
    {
        double d = (blockage_[i] / dt + bk.depositionRate * hydrate_[i])
                 / (1.0 / dt + bk.erosionRate);
        d = std::min(std::max(d, 0.0), deltaMax);
        blockage_[i] = d;
        if (hydrate_[i] >= bk.packingFraction) bridged = true;
    }
    if (bridged) vM_ = 0.0; // the step that forms the bridge ends plugged
    blocked_ = bridged;
}

// 5.228: erosion / corrosion hydraulic feedback. The bore GROWS where the
// risk is live: the section's own API RP 14E limit (the 5.187 law, priced
// on this frame's mixture density) is crossed by |vM|, or the declared H2S
// fraction at the highest section EOS pressure sits on the sour side of the
// published 0.5 psia = 3447 Pa line. The growth is the declared explicit
// accumulation (rate * dt per step), so the checker re-derives every frame
// from the reported state. Applied on top of the deposit diameter.
void TwoFluidPipe::erosionCorrosionFeedbackStep(double dt)
{
    if (!cfg_.hydraulicFeedbackOn) return;
    const TwoFluidHydraulicFeedback& fb = cfg_.hydraulicFeedback;
    const std::vector<double> p = cellPressure();
    double pmax = 0.0;
    for (int i = 0; i < n_; ++i) pmax = std::max(pmax, p[i]);
    const bool sour = fb.h2sFraction * pmax >= 3447.0; // 0.5 psia
    for (int i = 0; i < n_; ++i)
    {
        const double rhoM = mixtureRhoCell(i);
        const double rhoLb = rhoM / 16.0184634;
        const double velim = rhoLb > 0.0
            ? 0.3048 * fb.erosionC / std::sqrt(rhoLb) : 0.0;
        const double ratio = velim > 0.0 ? std::fabs(vM_) / velim : 0.0;
        wear_[i] += dt * (fb.erosionRate * (ratio > 1.0 ? 1.0 : 0.0)
                        + fb.corrosionRate * (sour ? 1.0 : 0.0));
        dEff_[i] += wear_[i];
    }
}

// 5.272: hydrate KINETICS DEPOSITION. The wall layer is grown by the
// deposition kinetics on the subcooling the hydrate{} step reads (the same
// inhibited equilibrium line), with the saturating first-order law
//   d delta/dt = growthRate * max(dTsub, 0) * (1 - delta/deltaMax)
// advanced by its EXACT exponential solution over the step,
//   delta_n = deltaMax - (deltaMax - delta_{n-1}) * exp(-k_n dt/deltaMax)
// so the discrete recursion carries the analytical growth curve delta(t) =
// deltaMax (1 - exp(-k t/deltaMax)) for a constant drive, and for a varying
// one the closed form deltaMax (1 - exp(-dt sum k_m/deltaMax)). No drive, no
// growth: the layer is exactly frozen (the inert-declaration witness).
void TwoFluidPipe::hydrateDepositStep(double dt)
{
    if (dt <= 0) return;
    const TwoFluidHydrateDeposit& hd = cfg_.hydrateDeposit;
    const std::vector<double> p = cellPressure();
    const double dMax = hd.deltaMax;
    for (int i = 0; i < n_; ++i)
    {
        const double dts = equilibriumTemperatureInhibited(p[i], i)
                         - sectionTemperature(i);
        const double k = hd.growthRate * (dts > 0.0 ? dts : 0.0);
        if (k <= 0.0) continue;
        hydDep_[i] = dMax - (dMax - hydDep_[i]) * std::exp(-k * dt / dMax);
    }
}

// 5.273: wax BP DEPOSITION PROFILE. The equilibrium thickness at a section
// is the saturable thickness times the clamped temperature drive
//   drive_i = clamp((Tf - T_i)/(Tf - Tref), 0, 1)
// and the layer relaxes to it by the wax/scale implicit-Euler idiom
//   delta_n = (delta_{n-1} + dt growthRate delta_eq,n)/(1 + dt growthRate).
// In a cooling line the drive is monotonic along the flow, so the deposition
// profile is monotonic; with Tf at or below every section temperature the
// drive is exactly 0 and the layer never moves (the no-source twin).
void TwoFluidPipe::waxDepositStep(double dt)
{
    if (dt < 0) return; // dt = 0 (the constructor seed) records the drive
                        // and leaves the layer untouched
    const TwoFluidWaxDeposit& wd = cfg_.waxDeposit;
    const double span = wd.meltingTemperature - wd.referenceTemperature;
    for (int i = 0; i < n_; ++i)
    {
        waxT_[i] = sectionTemperature(i); // the temperature the drive was
                                          // priced at (reported as wT)
        const double drive = std::min(
            std::max((wd.meltingTemperature - waxT_[i]) / span, 0.0), 1.0);
        waxDrv_[i] = drive; // the drive the frame reports
        const double eq = wd.deltaMax * drive;
        waxDep_[i] = (waxDep_[i] + dt * wd.growthRate * eq)
                   / (1.0 + dt * wd.growthRate);
    }
}

// 5.274: asphaltene AFT TITRATION. The cumulative titrant volume rides the
// clock (V += rate dt) and the deposited fraction is the declared two-knee
// curve: flat 0 below the onset volume, the linear ramp between the knees,
// the plateau above. Pure readout - no field moves.
void TwoFluidPipe::titrationStep(double dt)
{
    if (!cfg_.asphalteneTitrationOn || dt <= 0) return;
    const TwoFluidAsphalteneTitration& at = cfg_.asphalteneTitration;
    titrV_ += at.titrantRate * dt;
    const double f = std::min(
        std::max((titrV_ - at.onsetVolume)
               / (at.completionVolume - at.onsetVolume), 0.0), 1.0);
    titrW_ = at.depositFraction * f;
}

// 5.275: scale DEPOSITION PROFILE. The saturation ratio rides the section's
// own hydraulic pressure (the 5.99 asphaltene precedent: the cell-centre
// average of the node profile) through the declared Oddo-Tomson-type
// solubility
//   Ksp_i = Ksp exp(kappa (p_i - pRef)),  Omega_i = IAP / Ksp_i
// so the equilibrium layer deltaMax clamp(Omega_i - 1, 0, 1) is a profile
// along the line (the friction drop raises the drive downstream); the layer
// relaxes by the same implicit-Euler idiom. At thermodynamic equilibrium
// (IAP == Ksp, kappa == 0) every Omega is exactly 1, the equilibrium layer
// is exactly 0 and the run is the passive twin.
void TwoFluidPipe::scaleDepositStep(double dt)
{
    if (dt < 0) return; // dt = 0 (the constructor seed) records the ratio
    const TwoFluidScaleDeposit& sd = cfg_.scaleDeposit;
    const double iap = cfg_.scale.calciumActivity
                     * cfg_.scale.carbonateActivity;
    const std::vector<double> pF = nodePressure();
    for (int i = 0; i < n_; ++i)
    {
        const double p = 0.5 * (pF[i] + pF[i + 1]);
        scaleP_[i] = p; // the section pressure the frame reports
        const double ksp = cfg_.scale.solubilityProduct * std::exp(
            sd.pressureCoefficient * (p - sd.referencePressure));
        const double omega = ksp > 0.0 ? iap / ksp : 0.0;
        scaleOm_[i] = omega; // the ratio the frame reports
        const double eq = sd.deltaMax * std::min(std::max(omega - 1.0, 0.0),
                                                 1.0);
        scaleDep_[i] = (scaleDep_[i] + dt * sd.growthRate * eq)
                     / (1.0 + dt * sd.growthRate);
    }
}

// 5.276: the incipient-suspension critical velocity - the closed-form grain
// force balance at the section's own mixture density.
double TwoFluidPipe::sandTransportVelocity(int i) const
{
    const TwoFluidSandTransport& st = cfg_.sandTransport;
    const double rhoM = mixtureRhoCell(i);
    if (!(rhoM > 0.0) || !(st.particleDensity > rhoM)) return 0.0;
    return std::sqrt(4.0 * kGravity * st.grainDiameter
                   * (st.particleDensity - rhoM)
                   / (3.0 * st.dragCoefficient * rhoM));
}

// 5.276: sand TRANSPORT CRITERION. Where the mixture velocity stays below
// the section's own critical velocity the suspended fraction settles by the
// implicit-Euler decay S_new = S/(1 + dt settlingRate) and the bed takes
// exactly what the suspension loses (S + B conserved per cell, both fields
// local - this criterion model does not transport); at or above the
// threshold the criterion says fully transported and the exchange is silent.
void TwoFluidPipe::sandTransportStep(double dt)
{
    if (!cfg_.sandTransportOn || dt <= 0) return;
    const double k = cfg_.sandTransport.settlingRate;
    for (int i = 0; i < n_; ++i)
    {
        if (std::fabs(vM_) >= sandTransportVelocity(i)) continue;
        const double sNew = stSand_[i] / (1.0 + dt * k);
        stBed_[i] += stSand_[i] - sNew;
        stSand_[i] = sNew;
    }
}

// 5.278: sand PRODUCTION RATE. The reservoir hands sand to the line through
// the declared drawdown law, priced on each section's own hydraulic pressure
// (the cell-centre average of the node profile, the 5.275 scaleDeposit
// precedent): drawdown_i = max(0, p_res - p_i - dp_crit), m''_i = Js times
// the drawdown per unit arc, rate = sum m''_i dx_i ascending, and the
// cumulative mass integrates the frame's own rate by explicit Euler. Pure
// readout: no field consumes the release, so the undeclared twin is
// byte-identical. maxSeg ties go to the lowest index (strict-greater scan).
void TwoFluidPipe::sandProductionStep(double dt)
{
    if (!cfg_.sandProductionOn) return;
    const TwoFluidSandProduction& sp = cfg_.sandProduction;
    const std::vector<double> pF = nodePressure();
    double rate = 0.0;
    int maxSeg = 0;
    double maxM = -1.0; // m'' >= 0, so the first section always takes it
    for (int i = 0; i < n_; ++i)
    {
        const double p = 0.5 * (pF[i] + pF[i + 1]);
        spP_[i] = p; // the section pressure the frame reports
        const double drawdown = std::max(
            0.0, sp.reservoirPressure - p - sp.drawdownCritical);
        const double m = sp.productivity * drawdown;
        if (m > maxM) { maxM = m; maxSeg = i; }
        rate += m * dxs_[i];
    }
    spRate_ = rate;
    spMaxSeg_ = maxSeg;
    if (dt > 0.0) spCum_ += rate * dt;
}

// 5.277: synthetic periodic slug train statistics. Fronts are born at the
// inlet every `period` of the kernel's own clock and travel at the declared
// constant velocity; the probe counts every passage. The detection reads the
// accumulated t_ against the accumulated arrival clock, so an independent
// re-derivation replicates the two sums and the count exactly.
void TwoFluidPipe::slugStatsStep()
{
    if (!cfg_.slugStatsOn) return;
    while (t_ >= slugStatNext_)
    {
        if (slugStatCount_ == 0) slugStatFirst_ = t_;
        slugStatLast_ = t_;
        ++slugStatCount_;
        slugStatNext_ += cfg_.slugStats.period;
    }
}

// 5.99: asphaltene onset. The equilibrium comes from the local cell-centre
// hydraulic pressure against the DECLARED AOP; the kinetics are the same
// implicit-Euler first-order relaxation waxStep uses. No latent heat, no
// transport, no junction mixing (wall-bound local field).
void TwoFluidPipe::asphalteneStep(double dt)
{
    if (!cfg_.asphalteneOn) return;
    const TwoFluidAsphaltene& az = cfg_.asphaltene;
    const std::vector<double> pF = nodePressure();
    for (int i = 0; i < n_; ++i)
    {
        const double p = 0.5 * (pF[i] + pF[i + 1]);
        const double drive = az.onsetWidth > 0
            ? (az.onsetPressure - p) / az.onsetWidth
            : (az.onsetPressure - p > 0 ? 1.0 : 0.0);
        const double aEq = az.asphalteneFraction
            * std::min(std::max(drive, 0.0), 1.0);
        const double k = asph_[i] < aEq ? az.growthRate
                                        : az.dissolutionRate;
        asph_[i] = std::min(
            std::max((asph_[i] / dt + k * aEq) / (1.0 / dt + k), 0.0),
            az.asphalteneFraction);
    }
}

// 5.99: CaCO3 scale. Omega = IAP/Ksp from the DECLARED brine chemistry; the
// deposited fraction relaxes toward z_s * clamp(Omega - 1, 0, 1) with the
// same implicit-Euler relaxation. No latent heat, no transport.
void TwoFluidPipe::scaleStep(double dt)
{
    if (!cfg_.scaleOn) return;
    const TwoFluidScale& sc = cfg_.scale;
    if (sc.model == 1)
    {
        // 5.515 (CALCITEKIN): PWP surface rate on the full wall area of the
        // cell (pi D dx * areaFactor) converted to deposit volume fraction
        // with the declared molar volume:
        //   ds/dt = -40 areaFactor Vm net / D,  net in mmol cm^-2 s^-1
        // (40 = 1e-3 mmol->mol * 1e4 cm^-2->m^-2 * 4/pi from Vcell = pi D^2 dx/4).
        // Explicit Euler against the [0, z_s] clamp; net > 0 dissolves.
        const double geom = 40.0 * sc.areaFactor * sc.molarVolume / diameter_;
        for (int i = 0; i < n_; ++i)
        {
            const double T = sectionTemperature(i);
            if (!(T >= 278.15 && T <= 333.15))
                cfFatal("twoFluid: scale model pwp temperature is outside"
                        " the Plummer-Wigley-Parkhurst (1978) range"
                        " [278.15, 333.15] K (5-60 C)");
            double si = 0.0;
            const double net = calcitePwpNetRate(sc, T, si);
            scaleSI_[i] = si;
            scaleRate_[i] = net;
            scale_[i] = std::min(
                std::max(scale_[i] - dt * geom * net, 0.0),
                sc.scaleFraction);
        }
        return;
    }
    const double omega = sc.calciumActivity * sc.carbonateActivity
                       / sc.solubilityProduct;
    const double sEq = sc.scaleFraction * std::min(
        std::max(omega - 1.0, 0.0), 1.0);
    for (int i = 0; i < n_; ++i)
    {
        const double k = scale_[i] < sEq ? sc.growthRate
                                         : sc.dissolutionRate;
        scale_[i] = std::min(
            std::max((scale_[i] / dt + k * sEq) / (1.0 / dt + k), 0.0),
            sc.scaleFraction);
    }
}

void TwoFluidPipe::applySchedule(double dt)
{
    const std::vector<TwoFluidSchedulePoint>& sch = cfg_.inlet.schedule;
    if (sch.empty()) return;
    // the last point whose time the step interval [t_, t_ + dt] covers
    // governs; evaluation at the interval midpoint keeps that decision
    // exact even though the accumulated t_ drifts by ~1e-12 after a
    // thousand additions (a point at an exact step boundary would
    // otherwise fire a step late)
    const double tEval = t_ + 0.5 * dt;
    std::size_t k = 0;
    while (k + 1 < sch.size() && sch[k + 1].t <= tEval) ++k;
    if (sch[k].t <= tEval)
    {
        cfg_.inlet.vsl = sch[k].vsl;
        cfg_.inlet.vsg = sch[k].vsg;
    }
}

void TwoFluidPipe::step(double dt)
{
    if (!(dt > 0)) cfFatal("twoFluid: dt must be positive");
    noteStep(dt); // 5.736 (TFVALVE): record the step clock and freeze K(t)
    applySchedule(dt);
    // junction branches have their mixture velocity imposed by the
    // network's coupled Newton (externalMomentum_ is a one-shot flag)
    // 5.229 (H1b): with sixEquation{} the distributed per-cell phase rows
    // own the momentum and the slip state rides the phase velocities
    // directly - the lumped row and the slip relaxation are skipped; the
    // undeclared path below is untouched verbatim
    // 5.433 (T35 increment B): with sixEquation implicitPV the explicit
    // momentum + transport pair runs as the warm-up, then the corrected
    // [uG, uL, alpha, gasMass] block-Newton replaces the step's core state;
    // undeclared, the explicit step is byte-identical
    const bool pv = cfg_.sixEquationOn && cfg_.sixEquation.implicitPV;
    const bool fcp = pv && cfg_.sixEquation.fullyCoupled;
    std::vector<double> pvAOld, pvMOld, pvGOld, pvLOld, pvTOld;
    std::vector<double> pvTlOld, pvTgOld; // 5.734: six-row arm's old temps
    ContentRiders pvRiders;
    if (pv)
    {
        pvAOld = alpha_;
        pvMOld = gasMass_;
        pvGOld = uG_;
        pvLOld = uL_;
        // 5.548 (FULLCPL): the energy unknown starts from the old section
        // temperature (the same old time level the other four unknowns use)
        if (fcp)
        {
            pvTOld = T_;
            // 5.734 (PTCPL): the six-row arm starts from the old phase
            // temperatures
            if (cfg_.thermalOn && cfg_.thermal.phaseThermalOn)
            {
                pvTlOld = Tl_;
                pvTgOld = Tg_;
            }
        }
        // 5.433 (T35 increment C): the content riders restart their implicit
        // transport from the OLD-time content, not the warm-up's
        pvRiders.water = water_;
        if (cfg_.hydrateOn) pvRiders.hydrate = hydrate_;
        if (cfg_.waxOn) pvRiders.wax = wax_;
        if (cfg_.entrainmentOn) pvRiders.entrained = entrained_;
        if (cfg_.inhibitorOn) pvRiders.inhibitor = inhibitor_;
        if (cfg_.sandOn) pvRiders.sand = sandFrac_;
        if (cfg_.compositionOn) pvRiders.compZ = compZ_;
    }
    if (fcp && (cfg_.hydrateOn || cfg_.waxOn || cfg_.freezeoutOn))
        freezeFullyCoupledReactions(dt);
    // 5.734 (PTCPL): freeze the wall phase-change linearisation at the old
    // committed state - the same point freezeFullyCoupledReactions prices
    // its sources, so the frozen state is the Xc the assembler freezes its
    // other secants at.
    if (fcp && cfg_.thermalOn && cfg_.thermal.phaseThermalOn)
        freezePhaseChangeSources(dt);
    if (cfg_.sixEquationOn) sixEquationMomentumSolve(dt);
    else
    {
        if (externalMomentum_) externalMomentum_ = false;
        else momentumSolve(dt);
        slipStep(dt);
        if (cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum)
            waterMomentumStep(dt); // 5.532: independent water momentum
        else
            waterSlipStep(dt); // 5.402: rides the same step's vM and holdup
    }
    transportStep(dt);
    if (pv)
    {
        if (fcp)
            sixEquationFullyCoupledCorrect(dt, pvAOld, pvMOld, pvGOld,
                                           pvLOld, pvTOld, pvTlOld,
                                           pvTgOld);
        else
            sixEquationImplicitCorrect(dt, pvAOld, pvMOld, pvGOld, pvLOld);
        implicitContentTransport(dt, pvAOld, pvRiders);
        if (fcp && (cfg_.hydrateOn || cfg_.waxOn || cfg_.freezeoutOn))
            applyFrozenReactionStores();
    }
    distFeedStep(dt); // 5.519 (DISTFEED): explicit source after the transport
    gasLiftStep(dt); // 5.527 (GLTRANS): casing + IPO valve gas injection
    terrainSlugStep(dt);
    purgeWaveStep(dt); // O3 (5.162): the blowdown front rides the final field
    entrainmentStep(dt);
    if (!fcp) hydrateStep(dt);
    sandStep(dt);
    if (!fcp) waxStep(dt);
    if (!fcp) freezeoutStep(dt); // 5.474 (F3): generic freezeout / ice precipitation
    asphalteneStep(dt);
    scaleStep(dt);
    refreshDepositDiameter(dt);
    erosionCorrosionFeedbackStep(dt); // 5.228: bore growth rides the final state
    titrationStep(dt); // 5.274: the titration clock rides the step (readout)
    sandTransportStep(dt); // 5.276: the criterion exchange rides the final vM
    sandProductionStep(dt); // 5.278: the production readout rides the final
                            // pressure profile (report only)
    compositionStep(dt); // G1: per-cell PR flash diagnostics (reads only)
    massTransferStep(dt); // J3 (5.451): rides the step's final flash
    // 5.517 (EOSCPL): the point exchange moved the cell's gas inventory after
    // the coupled flash priced it; refresh the coupled state so the reported
    // frame (p, beta, rhoL, y, rG) is one EOS point at the post-transfer
    // inventory. The next step re-flashes at its own start anyway, so this
    // touches only the reported state, not the trajectory.
    if (compositionCoupledActive() && cfg_.massTransferOn
        && !cfg_.massTransferImplicit)
        compositionStep(dt);
    // 5.518 (BLACKOIL): solution-gas exchange (opt-in blackOil{ relaxation })
    blackOilStep(dt);
    // 5.548 (FULLCPL): the block Newton already committed T (the coupled
    // energy row replaces the lagged single-temperature thermalStep solve);
    // the wall-heat report is filled by the driver.
    if (!fcp) thermalStep(dt);
    else if (cfg_.formationOn)
    {
        // 5.695: march the radial rock with the committed coupled T, then
        // report the wall exchange at the new rock top node.
        formationStep(dt);
        wallHeatRate_ = 0.0;
        // 5.734: the phaseThermal arm reports the split sensible exchange
        // (plus the signed latent wall heat), which is the exact negative
        // of the rock's latent-aware intake, so the formation ledger
        // (intake = storage + far + latent) closes.
        const bool phStep = cfg_.thermalOn && cfg_.thermal.phaseThermalOn;
        for (int i = 0; i < n_; ++i)
        {
            if (phStep)
            {
                const double kw = wallConductancePerLength(i) * dxs_[i];
                wallHeatRate_ += alpha_[i] * kw * (formT_[i][0] - Tl_[i])
                               + (1.0 - alpha_[i]) * kw
                               * (formT_[i][0] - Tg_[i]) + phaseHeat_[i];
            }
            else
                wallHeatRate_ += wallConductancePerLength(i) * dxs_[i]
                               * (formT_[i][0] - T_[i]);
        }
    }
    emulsionRheologyStep(dt); // 5.531: rides the new T and vM
    slugTrackStep(dt); // O2 (5.161): rides the step's final holdup field
    slugCaptureStep(dt); // 5.533 (SLUGCAP): field-coupled slug capture
    piggingStep(dt); // E6 (5.176): reduced pig rides the final holdup field
    acousticsStep(dt); // E7c (5.183): linear acoustic layer (report-only)
    vMOld_ = vM_;
    t_ += dt;
    slugStatsStep(); // 5.277: passages on the step's end time (readout)
}

double TwoFluidPipe::wallTemperature(int i) const
{
    return wallTemperatureAt(i, t_);
}

// 5.230: with ambientSchedule{} the ambient level is the piecewise-linear
// interpolation of the declared (times, ambientT) at the evaluation time:
// the constant model's wall IS the ambient, the geothermal model keeps its
// per-section depth offset on top of the moving surface level. Without the
// schedule the time argument is ignored and the old expression returns
// verbatim (bit-identical history).
double TwoFluidPipe::wallTemperatureAt(int i, double t) const
{
    const TwoFluidThermal& th = cfg_.thermal;
    if (!cfg_.ambientScheduleOn)
    {
        if (th.wallModel == 0) return th.wallTemperature;
        const double depth = th.inletDepth - centerDrop_[i];
        return th.surfaceTemperature + th.geothermalGradient * depth;
    }
    const double amb = ambientAtTime(t);
    if (th.wallModel == 0) return amb;
    const double depth = th.inletDepth - centerDrop_[i];
    return amb + th.geothermalGradient * depth;
}

// 5.230: the declared schedule, held (clamped) outside the time window.
// The segment is the last point at or before t; the value is the exact
// linear blend on it.
double TwoFluidPipe::ambientAtTime(double t) const
{
    const std::vector<double>& ts = cfg_.ambientSchedule.times;
    const std::vector<double>& tv = cfg_.ambientSchedule.ambientT;
    if (t <= ts.front()) return tv.front();
    if (t >= ts.back()) return tv.back();
    std::size_t k = 0;
    while (k + 1 < ts.size() - 1 && ts[k + 1] <= t) ++k;
    const double f = (t - ts[k]) / (ts[k + 1] - ts[k]);
    return tv[k] + f * (tv[k + 1] - tv[k]);
}

// 5.521 (HTC): single-phase Nusselt number. Below Re = 2300 the fully
// developed laminar constant-wall-temperature value Nu = 3.66 (Incropera &
// DeWitt, Fundamentals of Heat and Mass Transfer, ch. 8; Cengel, Heat
// Transfer, ch. 8); above Re = 3000 the Gnielinski correlation (Gnielinski,
// Int. Chem. Eng. 16 (1976) 359; Incropera & DeWitt; Cengel)
//   Nu = (f/8)(Re - 1000) Pr / (1 + 12.7 sqrt(f/8)(Pr^(2/3) - 1)),
//   f = (0.79 ln Re - 1.64)^-2;
// the band between is bridged linearly from 3.66 to Gnielinski at Re = 3000.
// Re <= 0 or Pr <= 0 has no convective reading: the laminar limit 3.66.
double TwoFluidPipe::htcNusselt(double re, double pr)
{
    if (!(re > 0.0) || !(pr > 0.0)) return 3.66;
    auto gnielinski = [&](double r) -> double
    {
        const double lr = 0.79 * std::log(r) - 1.64;
        const double f = 1.0 / (lr * lr);
        return (f / 8.0) * (r - 1000.0) * pr
             / (1.0 + 12.7 * std::sqrt(f / 8.0)
                        * (std::pow(pr, 2.0 / 3.0) - 1.0));
    };
    if (re <= 2300.0) return 3.66;
    if (re >= 3000.0) return gnielinski(re);
    const double w = (re - 2300.0) / 700.0;
    return 3.66 + w * (gnielinski(3000.0) - 3.66);
}

double TwoFluidPipe::cellFilmCoefficient(int i)
{
    const TwoFluidFluid& f = cfg_.fluid;
    const TwoFluidThermal& th = cfg_.thermal;
    const double a = std::min(std::max(alpha_[i], 0.0), 1.0);
    // phase centre velocities: the six-equation rows own uG/uL directly;
    // otherwise the closure's slip laws (the same functions the transport and
    // the report use) give the phase speeds behind the superficial fluxes.
    double uG, uL;
    if (cfg_.sixEquationOn)
    {
        uG = uG_[i];
        uL = uL_[i];
    }
    else
    {
        const double s = slip_[i];
        uG = gasVelocity(a, s, i);
        uL = a > 1e-12 ? liquidFlux(a, s, i) / a : 0.0;
    }
    const double muL = liquidViscosityAt(i);
    const double muG = gasViscosityAt(i);
    const double rhoL = compositionLiquidDensity(i);
    const double rhoG = cellGasDensity(i);
    auto hOf = [&](double rho, double mu, double cp, double k,
                   double u) -> double
    {
        if (!(k > 0.0) || !(mu > 0.0) || !(cp > 0.0) || !(rho > 0.0))
            return 0.0;
        const double re = rho * std::abs(u) * diameter_ / mu;
        const double pr = mu * cp / k;
        return htcNusselt(re, pr) * k / diameter_;
    };
    const double hL = hOf(rhoL, muL, f.cL, th.liquidConductivity, uL);
    const double hG = hOf(rhoG, muG, f.cG, th.gasConductivity, uG);
    // 5.567 (HTCREG): `pattern map` resolves the film law per section from
    // the standing Mukherjee & Brill (1983) map, read on the same local
    // superficial fluxes the report emits: stratified -> stratified film,
    // annular/mist -> annular film, slug and bubble -> mixed.
    int pattern = th.htcPattern;
    if (pattern == 5)
    {
        const double vslC = cfg_.sixEquationOn ? a * uL
                                               : liquidFlux(a, slip_[i], i);
        const double vsgC = (1.0 - a) * uG;
        const double sT = std::min(std::max(sinT_[i], -1.0), 1.0);
        const double theta = std::asin(sT);
        const MukherjeeBrillPattern mp = mukherjeeBrillPattern(
            vslC, vsgC, rhoL, th.htcSurfaceTension, muL, theta);
        int fp = 0;
        if (mp.regime == 0) fp = 1;
        else if (mp.regime == 1) fp = 2;
        if (i < static_cast<int>(htcMapRegime_.size()))
        {
            htcMapRegime_[i] = mp.regime;
            htcMapPattern_[i] = fp;
        }
        pattern = fp;
    }
    if (pattern == 0)
        return a * hL + (1.0 - a) * hG;
    // 5.562 (HTCPHASE): boiling (Rohsenow) / condensation (Nusselt) films.
    // Both are priced from the local mixture state with the declared
    // temperature difference; see TwoFluid.h for the closed forms.
    if (pattern == 3)
    {
        double hb = 0.0;
        const double dT = th.htcTempDifference;
        const double hfg = th.htcLatentHeat;
        const double sigma = th.htcSurfaceTension;
        const double Cs = th.htcContactCoefficient;
        const double n = th.htcPrandtlExponent;
        const double rhoV = cellGasDensity(i);
        const double drho = rhoL - rhoV;
        if (th.liquidConductivity > 0.0 && muL > 0.0 && f.cL > 0.0
            && rhoL > 0.0 && hfg > 0.0 && sigma > 0.0 && Cs > 0.0
            && n > 0.0 && dT > 0.0 && drho > 0.0)
        {
            const double pr = muL * f.cL / th.liquidConductivity;
            const double bracket
                = f.cL * dT / (Cs * hfg * std::pow(pr, n));
            const double q = muL * hfg * std::sqrt(9.81 * drho / sigma)
                           * bracket * bracket * bracket;
            hb = q / dT;
        }
        return a * hb + (1.0 - a) * hG;
    }
    if (pattern == 4)
    {
        double hc = 0.0;
        const double dT = th.htcTempDifference;
        const double hfg = th.htcLatentHeat;
        const double rhoV = cellGasDensity(i);
        const double drho = rhoL - rhoV;
        if (th.liquidConductivity > 0.0 && muL > 0.0 && f.cL > 0.0
            && rhoL > 0.0 && hfg > 0.0 && dT > 0.0 && drho > 0.0
            && diameter_ > 0.0)
        {
            const double kL = th.liquidConductivity;
            const double hfgp = hfg + 0.68 * f.cL * dT;
            hc = 0.729 * std::pow(9.81 * rhoL * drho * hfgp
                                  * kL * kL * kL
                                  / (muL * dT * diameter_), 0.25);
        }
        return (1.0 - a) * hc + a * hL;
    }
    // 5.528 (HTFILM): flow-pattern film models (stratified layer / annular
    // film). The geometry is exact for the circular bore and the phase
    // properties are the same ones the mixed law reads.
    const double R = 0.5 * diameter_;
    const double kL = th.liquidConductivity;
    const double kG = th.gasConductivity;
    const bool okL = kL > 0.0 && muL > 0.0 && rhoL > 0.0;
    const bool okG = kG > 0.0 && muG > 0.0 && f.cG > 0.0 && rhoG > 0.0;
    if (pattern == 1)
    {
        // smooth stratified layers: liquid in the bottom circular segment
        if (!(a > 0.0)) return hG;
        if (a >= 1.0) return okL ? hL : 0.0;
        double lo = 0.0;
        double hi = M_PI;
        for (int it = 0; it < 100; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            const double frac
                = (mid - std::sin(mid) * std::cos(mid)) / M_PI;
            if (frac < a) lo = mid;
            else hi = mid;
        }
        const double ang = 0.5 * (lo + hi);
        const double depth = R * (1.0 - std::cos(ang));
        const double pL = 2.0 * R * ang;
        const double pG = 2.0 * R * (M_PI - ang);
        const double width = 2.0 * R * std::sin(ang);
        double gL = 0.0;
        if (okL && depth > 0.0) gL = kL * pL / depth;
        double gG = 0.0;
        const double areaG = M_PI * R * R * (1.0 - a);
        const double perG = pG + width;
        if (okG && areaG > 0.0 && perG > 0.0)
        {
            const double dh = 4.0 * areaG / perG;
            const double re = rhoG * std::abs(uG) * dh / muG;
            const double pr = muG * f.cG / kG;
            gG = htcNusselt(re, pr) * kG / dh * pG;
        }
        return (gL + gG) / (M_PI * diameter_);
    }
    // annular: uniform liquid film around the wall, gas core inside
    if (!(a > 0.0)) return hG;
    if (a >= 1.0) return okL ? hL : 0.0;
    const double ri = R * std::sqrt(1.0 - a);
    const double dc = 2.0 * ri;
    double gFilm = 0.0;
    if (okL && ri > 0.0 && ri < R)
        gFilm = 2.0 * M_PI * kL / std::log(R / ri);
    double gCore = 0.0;
    if (okG && dc > 0.0)
    {
        const double re = rhoG * std::abs(uG) * dc / muG;
        const double pr = muG * f.cG / kG;
        gCore = htcNusselt(re, pr) * kG / dc * 2.0 * M_PI * ri;
    }
    const double gTot = gFilm > 0.0 && gCore > 0.0
        ? 1.0 / (1.0 / gFilm + 1.0 / gCore) : gFilm + gCore;
    return gTot / (M_PI * diameter_);
}

double TwoFluidPipe::wallConductancePerLength(int i) const
{
    const TwoFluidThermal& th = cfg_.thermal;
    if (!th.htcOn) return th.wallHeatTransfer;
    const double gFilm = htc_[i] * M_PI * diameter_;
    if (!(gFilm > 0.0)) return 0.0;
    if (!(th.wallHeatTransfer > 0.0)) return gFilm;
    return 1.0 / (1.0 / gFilm + 1.0 / th.wallHeatTransfer);
}

// 5.531 (EMULRHEO): per-step update of the two state variables of the
// opt-in emulsion constitutive closure, operator-split after the thermal
// solve (so T_new is the frame the report shows) and after the momentum
// solve (so vM_ is the velocity the step actually reached):
//   solids:  s_new = (s_old + dt rate s_eq(T_new)) / (1 + dt rate),
//            s_eq(T) = clamp(slope (onset - T), 0, cap);
//            reaches packingLimit -> loud cfFatal, never a clamp
//   elastic: tau_e_new = (tau_e_old + G gamma_new dt)/(1 + dt/lambda),
//            gamma = 8 |vM| / d on the same effective bore cellFriction uses
// The wall friction of the step that is ending used the OLD state (frozen
// tau_e, old s), so a checker can replay the momentum residual with the
// previous frame's columns. Undeclared / disabled: no-op.
void TwoFluidPipe::emulsionRheologyStep(double dt)
{
    if (!emulsionRheologyOn()) return;
    const TwoFluidEmulsionRheology& r = cfg_.emulsion.rheology;
    if (r.solidsOn)
    {
        for (int i = 0; i < n_; ++i)
        {
            const double drive = r.solidSlope * (r.solidOnset - T_[i]);
            const double seq = std::min(std::max(drive, 0.0), r.solidCap);
            const double sNew = (solid_[i] + dt * r.solidRate * seq)
                              / (1.0 + dt * r.solidRate);
            if (!(emulsionDispersedFraction(i) + sNew
                  < cfg_.emulsion.packingLimit))
                cfFatal("twoFluid: emulsion rheology solids reached the"
                        " packingLimit (section " + std::to_string(i)
                        + ", effective dispersed fraction "
                        + std::to_string(emulsionDispersedFraction(i) + sNew)
                        + ")");
            solid_[i] = sNew;
        }
    }
    if (r.elasticOn)
    {
        const bool fb = depositFeedbackOn() || cfg_.blockageOn
                     || cfg_.hydraulicFeedbackOn || cfg_.hydrateDepositOn
                     || cfg_.waxDepositOn || cfg_.scaleDepositOn;
        for (int i = 0; i < n_; ++i)
        {
            const double d = fb ? dEff_[i] : diameter_;
            const double gamma = 8.0 * std::abs(vM_) / d;
            elastic_[i] = (elastic_[i]
                           + r.elasticModulus * gamma * dt)
                        / (1.0 + dt / r.relaxationTime);
        }
    }
}

// 5.566 (TSATEOS): pure-component Peng-Robinson saturation temperature at a
// given pressure, from the fugacity equality ln phi_L = ln phi_V of the PVT
// kernel (cf::pvt::pureVaporPressure). p_sat(T) is strictly increasing below
// Tc, so p_sat(T) = p is solved by bisection in T. A pressure at or above Pc
// has no subcritical saturation temperature and is refused loudly.
double prSaturationTemperature(double p, double Tc, double Pc, double omega,
                               int cell)
{
    if (!(p > 0.0) || !std::isfinite(p))
        cfFatal("twoFluid: phaseThermal saturationEos needs a positive finite"
                " cell pressure (cell " + std::to_string(cell) + ")");
    if (!(p < Pc))
        cfFatal("twoFluid: phaseThermal saturationEos cell pressure "
                + std::to_string(p) + " Pa is not below criticalPressure "
                + std::to_string(Pc) + " Pa: no subcritical Tsat(p) (cell "
                + std::to_string(cell) + ")");
    cf::pvt::Component comp;
    comp.Tc = Tc;
    comp.Pc = Pc;
    comp.acentric = omega;
    auto psat = [&](double T) { return cf::pvt::pureVaporPressure(comp, T); };
    double hi = Tc * (1.0 - 1.0e-8);
    double lo = 0.5 * Tc;
    int guard = 0;
    while (psat(lo) > p && guard++ < 24) lo *= 0.5;
    if (psat(lo) > p)
        cfFatal("twoFluid: phaseThermal saturationEos cell pressure "
                + std::to_string(p) + " Pa is below the PR saturation curve"
                " down to T = " + std::to_string(lo) + " K (cell "
                + std::to_string(cell) + ")");
    for (int it = 0; it < 120; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (psat(mid) > p) hi = mid;
        else lo = mid;
        if (hi - lo <= 1.0e-11 * Tc) break;
    }
    return 0.5 * (lo + hi);
}

// 5.568 (PHASEFLASH): bubble and dew temperatures of a multicomponent feed
// at pressure p from the 5.517 PVT flash (cf::pvt::tpFlash). At fixed p the
// flash leaves the single-phase liquid region at the bubble point (beta = 0)
// and enters the single-phase vapour region at the dew point (beta = 1); the
// two boundaries bracket the phase-change interval. The T bracket comes from
// the pure-component PR saturation temperatures of the declared components
// (bubble and dew lie inside the smallest/largest pure Tsat for a mixture),
// widened and checked against the flash's single-phase labels.
struct FlashSaturationT
{
    double bubble = 0.0; // K
    double dew = 0.0;    // K
};

FlashSaturationT flashSaturationTemperatures(
    const std::vector<std::string>& names,
    const std::vector<double>& z, double p, int cell)
{
    if (!(p > 0.0) || !std::isfinite(p))
        cfFatal("twoFluid: phaseThermal saturationFlash needs a positive"
                " finite cell pressure (cell " + std::to_string(cell) + ")");
    pvt::Mixture feed;
    for (std::size_t k = 0; k < names.size(); ++k)
        feed.add(pvt::requireComponent(names[k]), z[k]);
    double tmin = 1.0e300, tmax = 0.0;
    for (const std::string& nm : names)
    {
        const pvt::Component c = pvt::requireComponent(nm);
        if (!(p < c.Pc))
            cfFatal("twoFluid: phaseThermal saturationFlash cell pressure "
                    + std::to_string(p) + " Pa is not below criticalPressure"
                    " of component '" + nm + "' (cell "
                    + std::to_string(cell) + ")");
        auto psat = [&](double T) { return pvt::pureVaporPressure(c, T); };
        double hi = c.Tc * (1.0 - 1.0e-8);
        double lo = 0.5 * c.Tc;
        int guard = 0;
        while (psat(lo) > p && guard++ < 24) lo *= 0.5;
        if (psat(lo) > p)
            cfFatal("twoFluid: phaseThermal saturationFlash cell pressure "
                    + std::to_string(p) + " Pa is below the PR saturation"
                    " curve of component '" + nm + "' (cell "
                    + std::to_string(cell) + ")");
        for (int it = 0; it < 100; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            if (psat(mid) > p) hi = mid;
            else lo = mid;
            if (hi - lo <= 1.0e-11 * c.Tc) break;
        }
        const double ts = 0.5 * (lo + hi);
        tmin = std::min(tmin, ts);
        tmax = std::max(tmax, ts);
    }
    auto flashAt = [&](double T) { return pvt::tpFlash(feed, T, p); };
    auto isLiq = [&](const pvt::FlashResult& fr)
    { return fr.singlePhase && fr.vaporFraction < 0.5; };
    auto isVap = [&](const pvt::FlashResult& fr)
    { return fr.singlePhase && fr.vaporFraction > 0.5; };
    const double lo0 = 0.5 * tmin;
    const double hi0 = 1.5 * tmax;
    double loB = lo0, hiB = hi0;
    for (int k = 0; k < 30 && !isLiq(flashAt(loB)); ++k) loB *= 0.7;
    for (int k = 0; k < 30 && isLiq(flashAt(hiB)); ++k) hiB *= 1.3;
    if (!isLiq(flashAt(loB)) || isLiq(flashAt(hiB)))
        cfFatal("twoFluid: phaseThermal saturationFlash cannot bracket the"
                " bubble point (cell " + std::to_string(cell) + ")");
    for (int it = 0; it < 80 && hiB - loB > 1.0e-7; ++it)
    {
        const double mid = 0.5 * (loB + hiB);
        if (isLiq(flashAt(mid))) loB = mid;
        else hiB = mid;
    }
    double loD = lo0, hiD = hi0;
    for (int k = 0; k < 30 && isVap(flashAt(loD)); ++k) loD *= 0.7;
    for (int k = 0; k < 30 && !isVap(flashAt(hiD)); ++k) hiD *= 1.3;
    if (isVap(flashAt(loD)) || !isVap(flashAt(hiD)))
        cfFatal("twoFluid: phaseThermal saturationFlash cannot bracket the"
                " dew point (cell " + std::to_string(cell) + ")");
    for (int it = 0; it < 80 && hiD - loD > 1.0e-7; ++it)
    {
        const double mid = 0.5 * (loD + hiD);
        if (isVap(flashAt(mid))) hiD = mid;
        else loD = mid;
    }
    FlashSaturationT out;
    out.bubble = 0.5 * (loB + hiB);
    out.dew = 0.5 * (loD + hiD);
    return out;
}

// 5.534 (THPHASE): phase thermal non-equilibrium + wall boiling/condensation.
// See TwoFluidThermal for the declared model. The step runs in three stages:
//   1. wall phase change on the current holdup state: boiling/condensation
//      wall heat q_pc, mass flux gam, holdup update alpha -= gam dt/(rhoL dx);
//   2. one implicit Euler solve on the 2n phase temperatures (own capacity,
//      own upwind phase-flux advection, holdup-weighted wall conductance,
//      implicit interphase exchange K = h_i a_i A dx);
//   3. mixture temperature T = (C_l T_l + C_g T_g)/(C_l + C_g) and the wall
//      heat report (sensible split + latent q_pc).
void TwoFluidPipe::phaseThermalStep(double dt)
{
    const TwoFluidFluid& f = cfg_.fluid;
    const TwoFluidThermal& th = cfg_.thermal;
    const double area = M_PI * diameter_ * diameter_ / 4.0;
    const double wallPerLen = M_PI * diameter_;
    if (static_cast<int>(Tl_.size()) != n_) Tl_.assign(n_, cfg_.temperature0);
    if (static_cast<int>(Tg_.size()) != n_) Tg_.assign(n_, cfg_.temperature0);
    if (static_cast<int>(phaseGain_.size()) != n_) phaseGain_.assign(n_, 0.0);
    if (static_cast<int>(phaseHeat_.size()) != n_) phaseHeat_.assign(n_, 0.0);

    // ---- 1. wall boiling / condensation driven by the wall temperature
    phaseHeatRate_ = 0.0;
    // 5.563 (TSATPRES): the saturation temperature is either the declared
    // constant or the piecewise-linear saturationCurve at the cell pressure.
    std::vector<double> tsatCell(n_, th.saturationTemperature);
    std::vector<double> tsatCellD(n_, th.saturationTemperature);
    if (th.saturationCurveOn)
    {
        const std::vector<double> pn = nodePressure();
        const std::vector<double>& cp = th.saturationCurveP;
        const std::vector<double>& ct = th.saturationCurveT;
        for (int i = 0; i < n_; ++i)
        {
            const double x = 0.5 * (pn[i] + pn[i + 1]);
            if (!(x > cp.front()))
            { tsatCell[i] = ct.front(); tsatCellD[i] = ct.front(); continue; }
            if (x >= cp.back())
            { tsatCell[i] = ct.back(); tsatCellD[i] = ct.back(); continue; }
            std::size_t k = 1;
            while (k + 1 < cp.size() && cp[k] < x) ++k;
            const double w = (x - cp[k - 1]) / (cp[k] - cp[k - 1]);
            tsatCell[i] = ct[k - 1] + w * (ct[k] - ct[k - 1]);
            tsatCellD[i] = tsatCell[i];
        }
    }
    else if (th.saturationEosOn)
    {
        const std::vector<double> pn = nodePressure();
        for (int i = 0; i < n_; ++i)
        {
            const double x = 0.5 * (pn[i] + pn[i + 1]);
            tsatCell[i] = prSaturationTemperature(x, th.satEosTc,
                                                  th.satEosPc, th.satEosOmega, i);
            tsatCellD[i] = tsatCell[i];
        }
    }
    else if (th.phaseThermalSaturationFlash)
    {
        // 5.568 (PHASEFLASH): bubble and dew temperatures from the 5.517
        // per-cell flash of the transported liquid-carried composition at
        // the cell pressure.
        if (static_cast<int>(phaseTsatB_.size()) != n_)
            phaseTsatB_.assign(n_, 0.0);
        if (static_cast<int>(phaseTsatD_.size()) != n_)
            phaseTsatD_.assign(n_, 0.0);
        const std::vector<double> pn = nodePressure();
        const int nc = static_cast<int>(cfg_.compositionNames.size());
        std::vector<double> z(nc, 0.0);
        for (int i = 0; i < n_; ++i)
        {
            double s = 0.0;
            for (int k = 0; k < nc - 1; ++k)
            {
                z[k] = k < static_cast<int>(compZ_.size()) ? compZ_[k][i] : 0.0;
                s += z[k];
            }
            z[nc - 1] = std::max(0.0, 1.0 - s);
            const double x = 0.5 * (pn[i] + pn[i + 1]);
            const FlashSaturationT ts = flashSaturationTemperatures(
                cfg_.compositionNames, z, x, i);
            phaseTsatB_[i] = ts.bubble;
            phaseTsatD_[i] = ts.dew;
            tsatCell[i] = ts.bubble;
            tsatCellD[i] = ts.dew;
        }
    }
    std::vector<double> tw(n_, 0.0);
    for (int i = 0; i < n_; ++i)
    {
        const double w = cfg_.formationOn ? formT_[i][0]
                                          : wallTemperatureAt(i, t_ + dt);
        tw[i] = w;
        if (cfg_.ambientScheduleOn) wallTUsed_[i] = w;
        const double rhoL = compositionLiquidDensity(i);
        const double a = alpha_[i];
        const double tsatB = tsatCell[i];
        const double tsatD = tsatCellD[i];
        double gam = 0.0;
        if (w > tsatB && a > 0.0)
        {
            const double q = th.boilingHtc * wallPerLen * dxs_[i] * a
                           * (w - tsatB);
            gam = q / (th.latentHeat * area);
            const double cap = rhoL * a * dxs_[i] / dt;
            if (gam > cap) gam = cap;
        }
        else if (w < tsatD && a < 1.0)
        {
            const double q = th.condensationHtc * wallPerLen * dxs_[i]
                           * (1.0 - a) * (tsatD - w);
            gam = -q / (th.latentHeat * area);
            const double rhoG = cellGasDensity(i);
            const double cap = rhoG * (1.0 - a) * dxs_[i] / dt;
            if (-gam > cap) gam = -cap;
        }
        phaseGain_[i] = gam;
        phaseHeat_[i] = th.latentHeat * gam * area;
        phaseHeatRate_ += phaseHeat_[i];
        // liquid-equivalent volume transfer: the same convention the
        // fractional mass-transfer exchange uses (alpha -= dM/(rhoL dx))
        alpha_[i] = a - gam * dt / (rhoL * dxs_[i]);
        if (alpha_[i] < 0.0) alpha_[i] = 0.0;
        if (alpha_[i] > 1.0) alpha_[i] = 1.0;
    }

    // ---- 2. implicit two-temperature solve (dense 2n system)
    const int m = 2 * n_;
    std::vector<std::vector<double>> mat(m, std::vector<double>(m, 0.0));
    std::vector<double> rhs(m, 0.0);
    std::vector<double> cl(n_, 0.0), cg(n_, 0.0);
    for (int i = 0; i < n_; ++i)
    {
        const double kw = wallConductancePerLength(i) * dxs_[i];
        const double a = alpha_[i];
        const double rhoL = compositionLiquidDensity(i);
        const double rhoG = cellGasDensity(i);
        cl[i] = area * dxs_[i] * a * rhoL * f.cL;
        cg[i] = area * dxs_[i] * (1.0 - a) * rhoG * f.cG;
        const double kid = th.interphaseHtc * (6.0 * a * (1.0 - a)
                          / th.interfacialDiameter) * area * dxs_[i];
        const int rl = 2 * i, rg = 2 * i + 1;
        if (cl[i] > 0.0)
        {
            const double gwl = a * kw;
            mat[rl][rl] += cl[i] / dt + gwl + kid;
            mat[rl][rg] -= kid;
            rhs[rl] += cl[i] / dt * Tl_[i] + gwl * tw[i];
        }
        else
        {
            mat[rl][rl] = 1.0;
            rhs[rl] = Tl_[i];
        }
        if (cg[i] > 0.0)
        {
            const double gwg = (1.0 - a) * kw;
            mat[rg][rg] += cg[i] / dt + gwg + kid;
            mat[rg][rl] -= kid;
            rhs[rg] += cg[i] / dt * Tg_[i] + gwg * tw[i];
        }
        else
        {
            mat[rg][rg] = 1.0;
            rhs[rg] = Tg_[i];
        }
    }
    // phase enthalpy advection on each phase's own face flux, same
    // conservative receive-capacity upwind form as the mixture solve
    inletHeatRate_ = 0.0;
    for (int j = 0; j <= n_; ++j)
    {
        const double kl = area * f.rhoL * f.cL
                        * std::abs(liquidFaceFlux_[j]);
        const double kg = area * f.rhoG * f.cG
                        * std::abs(gasFaceFlux_[j]);
        const double tbL = j == 0 ? cfg_.inlet.temperature
                                  : cfg_.outlet.temperature;
        auto addFace = [&](int phase, double q, double k, double tb)
        {
            if (q == 0.0) return;
            const int up = q > 0 ? j - 1 : j;
            const int dn = q > 0 ? j : j - 1;
            if (dn < 0 || dn >= n_) return;
            if (phase == 0 && cl[dn] <= 0.0) return;
            if (phase == 1 && cg[dn] <= 0.0) return;
            const int rdn = 2 * dn + phase;
            if (up >= 0 && up < n_) mat[rdn][2 * up + phase] -= k;
            else rhs[rdn] += k * tb;
            mat[rdn][rdn] += k;
        };
        addFace(0, liquidFaceFlux_[j], kl, tbL);
        addFace(1, gasFaceFlux_[j], kg, tbL);
        // boundary inflow enthalpy bookkeeping (same as the mixture solve)
        if (j == 0)
        {
            if (liquidFaceFlux_[j] > 0)
                inletHeatRate_ += kl * cfg_.inlet.temperature;
            if (gasFaceFlux_[j] > 0)
                inletHeatRate_ += kg * cfg_.inlet.temperature;
        }
        else if (j == n_)
        {
            if (liquidFaceFlux_[j] < 0)
                inletHeatRate_ += kl * cfg_.outlet.temperature;
            if (gasFaceFlux_[j] < 0)
                inletHeatRate_ += kg * cfg_.outlet.temperature;
        }
    }
    detail::solveDenseLinear(mat, rhs);
    for (int i = 0; i < n_; ++i)
    {
        Tl_[i] = rhs[2 * i];
        Tg_[i] = rhs[2 * i + 1];
        const double den = cl[i] + cg[i];
        T_[i] = den > 0.0
            ? (cl[i] * Tl_[i] + cg[i] * Tg_[i]) / den
            : 0.5 * (Tl_[i] + Tg_[i]);
    }

    // ---- 3. wall heat report: sensible split + signed latent wall heat
    wallHeatRate_ = 0.0;
    for (int i = 0; i < n_; ++i)
    {
        const double kw = wallConductancePerLength(i) * dxs_[i];
        const double a = alpha_[i];
        wallHeatRate_ += a * kw * (tw[i] - Tl_[i])
                       + (1.0 - a) * kw * (tw[i] - Tg_[i])
                       + phaseHeat_[i];
    }

    // 5.734 (PTCPL): with formation{} the rock march runs after the split
    // solve (the single-temperature thermalStep already pairs the two) -
    // the rock node 0 sees the holdup-weighted effective fluid temperature
    // and the wall phase change's latent flux (both booked inside
    // formationStep), then the wall-heat report is restated at the new rock
    // top so the formation ledger (intake = storage + far + latent) closes
    // exactly.
    if (cfg_.formationOn)
    {
        formationStep(dt);
        wallHeatRate_ = 0.0;
        for (int i = 0; i < n_; ++i)
        {
            const double kw = wallConductancePerLength(i) * dxs_[i];
            const double a = alpha_[i];
            wallHeatRate_ += a * kw * (formT_[i][0] - Tl_[i])
                           + (1.0 - a) * kw * (formT_[i][0] - Tg_[i])
                           + phaseHeat_[i];
        }
    }
}

// 5.692: refresh the opt-in flow-regime film coefficients from the current
// holdup/phase state. Called by thermalStep (split thermal solve) and by the
// fullyCoupled block before its Newton loop, where the coefficients are held
// frozen as wall-exchange secants (like drag/friction) for the step.
void TwoFluidPipe::refreshFilmCoefficients()
{
    const TwoFluidThermal& th = cfg_.thermal;
    if (!th.htcOn) return;
    if (static_cast<int>(htc_.size()) != n_) htc_.assign(n_, 0.0);
    if (static_cast<int>(htcMapRegime_.size()) != n_)
        htcMapRegime_.assign(n_, 0);
    if (static_cast<int>(htcMapPattern_.size()) != n_)
        htcMapPattern_.assign(n_, 0);
    for (int i = 0; i < n_; ++i) htc_[i] = cellFilmCoefficient(i);
}

void TwoFluidPipe::thermalStep(double dt)
{
    if (!cfg_.thermalOn) return;
    const TwoFluidFluid& f = cfg_.fluid;
    const TwoFluidThermal& th = cfg_.thermal;
    const double area = M_PI * diameter_ * diameter_ / 4.0;

    // 5.521 (HTC): the opt-in flow-regime film coefficient. Computed once
    // per step from the step's own holdup/phase state (the transport result
    // this thermal solve sees), then held for the source and the reported
    // wall exchange below. Undeclared, htc_ stays empty and every wall
    // conductance is wallHeatTransfer verbatim.
    if (th.htcOn) refreshFilmCoefficients();

    // 5.534 (THPHASE): opt-in two-temperature non-equilibrium with wall
    // boiling/condensation; leaves the 5.521/5.528 single-temperature
    // solve below untouched when not declared.
    if (th.phaseThermalOn)
    {
        phaseThermalStep(dt);
        return;
    }

    // implicit Euler on the section temperatures. The phase enthalpies ride
    // the phase volume fluxes of this step's transport - with slip the
    // liquid no longer moves at the mixture velocity, so a mixture-rhoc * vM
    // weighting would over-drag the liquid capacity against the slip - and
    // each phase upwinds its temperature on its own flux direction. The gas
    // density upwinds like the mass flux does (injected reference density at
    // a rate boundary, ghost density at a pressure boundary, cell density
    // inside).
    std::vector<std::vector<double>> mat(n_, std::vector<double>(n_, 0.0));
    std::vector<double> rhs(n_, 0.0);
    for (int i = 0; i < n_; ++i)
    {
        const double cap = area * dxs_[i]
                         * (alpha_[i] * compositionLiquidDensity(i) * f.cL
                            + (1.0 - alpha_[i]) * cellGasDensity(i) * f.cG);
        const double kw = wallConductancePerLength(i) * dxs_[i];
        // 5.230: the implicit source is evaluated at the step's END time;
        // without a schedule the expression ignores t (bit-identical)
        const double tw = cfg_.formationOn ? formT_[i][0]
                                           : wallTemperatureAt(i, t_ + dt);
        if (cfg_.ambientScheduleOn) wallTUsed_[i] = wallTemperatureAt(i, t_ + dt);
        mat[i][i] = cap / dt + kw;
        rhs[i] = cap / dt * T_[i] + kw * tw;
        if (cfg_.hydrateOn)
        {
            // hydrate formation releases its latent heat into the section
            // (dissociation absorbs it), J/s over the cell bulk volume
            rhs[i] += cfg_.hydrate.latentHeat * hydrateDelta_[i] * area
                    * dxs_[i] / dt;
        }
        if (cfg_.waxOn)
        {
            // wax precipitation releases its latent heat into the section
            // (dissolution absorbs it), J/s over the cell bulk volume
            rhs[i] += cfg_.wax.latentHeat * waxDelta_[i] * area
                    * dxs_[i] / dt;
        }
        if (cfg_.freezeoutOn)
        {
            // 5.474 (F3): freezeout precipitation releases its latent heat
            // (dissolution absorbs it), the same source structure
            rhs[i] += cfg_.freezeout.latentHeat * freezeDelta_[i] * area
                    * dxs_[i] / dt;
        }
        if (cfg_.massTransferOn && cfg_.massTransferLatentHeat > 0.0
            && static_cast<int>(massTransferDelta_.size()) == n_)
        {
            // 5.487 (MTFULL): the transferred mass's enthalpy. delta is the
            // per-area gas mass gained by the transfer this step (kg/m2), so
            // delta * area is the cell's transferred mass (kg); evaporation
            // (delta > 0) absorbs latentHeat * dm, condensation releases it
            rhs[i] -= cfg_.massTransferLatentHeat * massTransferDelta_[i]
                    * area / dt;
        }
        if (cfg_.distFeedOn && !feedHeatK_.empty() && feedHeatK_[i] > 0.0)
        {
            // 5.551 (FEEDSRC): the injected feed mass arrives at the declared
            // feed temperature - a conductance feedHeatK_ (W/K) to that
            // reservoir on the cell's capacity row (rhs = K*T_inj), so the
            // implicit update keeps T_new between old/wall/feed temperatures.
            mat[i][i] += feedHeatK_[i];
            rhs[i] += feedHeatW_[i];
        }
    }

    // rate-type faces inject the boundary's gas density: the fluid
    // reference rhoG, or the junction mix (rhoGInjected)
    auto injectedRhoG = [&](const TwoFluidBoundary& b) -> double
    {
        return b.rhoGInjected > 0 ? b.rhoGInjected : f.rhoG;
    };
    auto gasRho = [&](int j) -> double
    {
        if (!eosOn()) return f.rhoG;
        const double q = gasFaceFlux_[j];
        if (q > 0)
            return j == 0
                ? (cfg_.inlet.type == TwoFluidBoundary::Type::phaseRates
                       ? injectedRhoG(cfg_.inlet)
                       : ghostGasDensity(cfg_.inlet, 0))
                : j == n_ ? cellGasDensity(n_ - 1) : cellGasDensity(j - 1);
        if (q < 0)
            return j == n_
                ? (cfg_.outlet.type == TwoFluidBoundary::Type::phaseRates
                       ? injectedRhoG(cfg_.outlet)
                       : ghostGasDensity(cfg_.outlet, n_ - 1))
                : cellGasDensity(j);
        return 0.0;
    };
    // one face-phase contribution: implicit upwinding on the phase's own
    // flux direction, assembled in the conservative receive-capacity form:
    // the receiver's diagonal takes +k (the arrived mass joins the cell's
    // capacity before it exchanges heat), the donor takes nothing (its
    // capacity loss IS the outflux - it cancels against the capacity update
    // C_new = C_old + dt(in - out)), so diag - |off| = cap/dt + kw exactly
    // and the max principle holds unconditionally: every temperature stays
    // within [min(T_old, T_wall), max(T_old, T_wall, T_boundary)] - also
    // under persistent countercurrent slip at shut-in, where the historical
    // donor-drain form closed the row-sum margin and let temperatures
    // overshoot any physical bound (5.131). A boundary receive also adds +k
    // to the diagonal; a boundary drain (backflow out through an open
    // boundary) still assembles nothing.
    auto faceTerm = [&](int j, double q, double k)
    {
        if (q == 0) return;
        const int up = q > 0 ? j - 1 : j;
        const int dn = q > 0 ? j : j - 1;
        const bool upIn = up >= 0 && up < n_;
        const bool dnIn = dn >= 0 && dn < n_;
        if (dnIn)
        {
            if (upIn) mat[dn][up] -= k;
            else
                // boundary receive: arrived capacity joins the cell
                rhs[dn] += k * (j == 0 ? cfg_.inlet.temperature
                                       : cfg_.outlet.temperature);
            mat[dn][dn] += k;
        }
    };

    inletHeatRate_ = 0;
    // 5.483 (REALEOS): the liquid capacity flux upwinds the EOS liquid density
    // on the liquid flux direction (the declared rhoL when realGas is off)
    auto liqRho = [&](int j) -> double
    {
        if (!realGasOn())
        {
            // 5.552 (ZONEPVT): a deck with tabulated zones upwinds each
            // section's tabulated rhoL on the liquid flux direction
            if (!tabulatedFluidZonesOn()) return f.rhoL;
            const double q = liquidFaceFlux_[j];
            if (q > 0)
            {
                if (j == 0) return zoneLiquidRhoAt(0);
                return j == n_ ? zoneLiquidRhoAt(n_ - 1)
                               : zoneLiquidRhoAt(j - 1);
            }
            if (q < 0)
                return j == n_ ? zoneLiquidRhoAt(n_ - 1)
                               : zoneLiquidRhoAt(j);
            return f.rhoL;
        }
        const double q = liquidFaceFlux_[j];
        if (q > 0)
        {
            if (j == 0) return compositionLiquidDensity(0);
            return j == n_ ? compositionLiquidDensity(n_ - 1)
                           : compositionLiquidDensity(j - 1);
        }
        if (q < 0)
            return j == n_ ? compositionLiquidDensity(n_ - 1)
                           : compositionLiquidDensity(j);
        return f.rhoL;
    };
    for (int j = 0; j <= n_; ++j)
    {
        const double kl = area * liqRho(j) * f.cL
                        * std::abs(liquidFaceFlux_[j]);
        const double kg = area * gasRho(j) * f.cG
                        * std::abs(gasFaceFlux_[j]);
        faceTerm(j, liquidFaceFlux_[j], kl);
        faceTerm(j, gasFaceFlux_[j], kg);
        if (j == 0)
        {
            if (liquidFaceFlux_[j] > 0)
                inletHeatRate_ += kl * cfg_.inlet.temperature;
            if (gasFaceFlux_[j] > 0)
                inletHeatRate_ += kg * cfg_.inlet.temperature;
        }
        else if (j == n_)
        {
            if (liquidFaceFlux_[j] < 0)
                inletHeatRate_ += kl * cfg_.outlet.temperature;
            if (gasFaceFlux_[j] < 0)
                inletHeatRate_ += kg * cfg_.outlet.temperature;
        }
    }
    detail::solveDenseLinear(mat, rhs);
    for (int i = 0; i < n_; ++i) T_[i] = rhs[i];

    // march the radial rock with the new fluid temperatures, then report the
    // wall exchange at the end-of-step wall temperature so the formation
    // energy balance (intake = storage + far-field rejection) closes exactly
    if (cfg_.formationOn) formationStep(dt);

    wallHeatRate_ = 0;
    for (int i = 0; i < n_; ++i)
    {
        const double tw = cfg_.formationOn ? formT_[i][0]
                                           : wallTemperatureAt(i, t_ + dt);
        wallHeatRate_ += wallConductancePerLength(i) * dxs_[i]
                       * (tw - T_[i]);
    }
}

void TwoFluidPipe::formationStep(double dt)
{
    const TwoFluidFormation& fm = cfg_.formation;
    const int M = fm.shells;
    formHeatRate_ = 0;
    formIntakeRate_ = 0;
    formStorageRate_ = 0;
    // 5.84: on the semi-infinite path the outer field answers the whole
    // well's recorded flux history through the E1/Duhamel kernel. The rise is
    // shared by every section, while each section keeps its own geothermal
    // far-field offset. The Dirichlet path never evaluates the kernel.
    const bool semi = fm.semiInfinite;
    formFarRise_ = semi
        ? lineSourceRise(t_, formQHist_, formTHist_, fm.outerRadius,
                         fm.conductivity / fm.rhoC, fm.conductivity)
        : 0.0;
    for (int i = 0; i < n_; ++i)
    {
        const double kw = wallConductancePerLength(i) * dxs_[i];
        const double te = semi
            ? wallTemperatureAt(i, t_ + dt) + formFarRise_
            : wallTemperatureAt(i, t_ + dt);
        const std::vector<double>& g = formG_[i];
        const std::vector<double>& c = formC_[i];
        std::vector<double>& tf = formT_[i];
        // 5.734 (PTCPL): with phaseThermal the two phase temperatures meet
        // the rock through their split wall conductances a kw / (1-a) kw;
        // their exact total is kw (Teff - tf0) with the holdup-weighted
        // effective fluid temperature, and the wall phase change books its
        // latent flux on the rock node 0 as well, so the ledger
        // intake = storage + far + latent closes.
        double tfIn = T_[i];
        double latentIn = 0.0;
        if (cfg_.thermalOn && cfg_.thermal.phaseThermalOn
            && static_cast<int>(Tl_.size()) == n_)
        {
            tfIn = alpha_[i] * Tl_[i] + (1.0 - alpha_[i]) * Tg_[i];
            if (static_cast<int>(phaseHeat_.size()) == n_)
                latentIn = phaseHeat_[i];
        }
        // implicit Euler on the M unknown nodes; node M is the far field.
        // Node 0 is the wall: film exchange with the new fluid temperature
        // plus conduction to node 1. The last node conducts to the Dirichlet
        // far field. Internal faces telescope, so the section balance closes.
        std::vector<std::vector<double>> a(M, std::vector<double>(M, 0.0));
        std::vector<double> b(M, 0.0);
        for (int j = 0; j < M; ++j)
        {
            double diag = c[j] / dt;
            double rhs = c[j] / dt * tf[j];
            if (j == 0)
            {
                diag += kw + g[0];
                rhs += kw * tfIn - latentIn;
            }
            else
            {
                diag += g[j - 1] + g[j];
                a[j][j - 1] -= g[j - 1];
            }
            if (j < M - 1)
                a[j][j + 1] -= g[j];
            else
                rhs += g[M - 1] * te;
            a[j][j] = diag;
            b[j] = rhs;
        }
        detail::solveDenseLinear(a, b);
        for (int j = 0; j < M; ++j)
        {
            formStorageRate_ += c[j] * (b[j] - tf[j]) / dt;
            tf[j] = b[j];
        }
        tf[M] = te;
        // 5.734: the latent-aware intake (the wall phase change's latent
        // flux crosses the same wall - boiling draws it from the rock)
        formIntakeRate_ += kw * (tfIn - tf[0]) - latentIn;
        formHeatRate_ += g[M - 1] * (tf[M - 1] - te);
    }
    if (semi)
    {
        // Record the step-average far-field flux per metre of well. F(0) = 0
        // guarantees this entry cannot influence the rise of this same step.
        formTHist_.push_back(t_);
        formQHist_.push_back(formHeatRate_ / length_);
    }
}

std::vector<double> TwoFluidPipe::formationProfile(int i) const
{
    if (!cfg_.formationOn || i < 0 || i >= n_) return {};
    return formT_[i];
}

double TwoFluidPipe::pressureDrop() const
{
    const std::vector<double> p = nodePressure();
    return p.front() - p.back();
}

std::vector<double> TwoFluidPipe::nodePressure() const
{
    const std::vector<double> loss = cellPressureLosses(vM_);
    std::vector<double> p(n_ + 1, 0.0);
    if (cfg_.inlet.type == TwoFluidBoundary::Type::fixedPressure)
    {
        p[0] = cfg_.inlet.pressure;
        for (int i = 0; i < n_; ++i) p[i + 1] = p[i] - loss[i];
    }
    else
    {
        // rate-driven or sealed: gauge pressure relative to the outlet
        p[n_] = cfg_.outlet.type == TwoFluidBoundary::Type::fixedPressure
                    ? cfg_.outlet.pressure
                    : 0.0;
        for (int i = n_ - 1; i >= 0; --i) p[i] = p[i + 1] + loss[i];
    }
    return p;
}

std::vector<double> TwoFluidPipe::cellWater() const { return water_; }

// 5.402: the two liquids' own velocities behind the transport split. vL is the
// closure's liquid transport velocity (the superficial liquid flux divided by the
// holdup that carries it); the water takes (1 - fw) sW of drift off it and the
// oil gives up fw sW, so the pair re-weights back to exactly vL.
std::vector<double> TwoFluidPipe::cellWaterPhaseVelocity() const
{
    std::vector<double> v(static_cast<std::size_t>(n_), 0.0);
    if (!cfg_.waterPhaseOn) return v;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double fw = std::min(std::max(water_[i], 0.0), 1.0);
        const double vL = a > 1e-12
                        ? liquidFlux(a, slipClosure() ? slip_[i] : 0.0, i) / a
                        : vM_;
        v[static_cast<std::size_t>(i)] = vL + (1.0 - fw) * waterSlip_[i];
    }
    return v;
}

std::vector<double> TwoFluidPipe::cellOilPhaseVelocity() const
{
    std::vector<double> v(static_cast<std::size_t>(n_), 0.0);
    if (!cfg_.waterPhaseOn) return v;
    for (int i = 0; i < n_; ++i)
    {
        const double a = alpha_[i];
        const double fw = std::min(std::max(water_[i], 0.0), 1.0);
        const double vL = a > 1e-12
                        ? liquidFlux(a, slipClosure() ? slip_[i] : 0.0, i) / a
                        : vM_;
        v[static_cast<std::size_t>(i)] = vL - fw * waterSlip_[i];
    }
    return v;
}

std::vector<double> TwoFluidPipe::cellWaterLayerHoldup() const
{
    std::vector<double> v(static_cast<std::size_t>(n_), 0.0);
    if (!cfg_.waterPhaseOn) return v;
    for (int i = 0; i < n_; ++i)
    {
        const double fw = std::min(std::max(water_[i], 0.0), 1.0);
        v[static_cast<std::size_t>(i)] = alpha_[i] * fw;
    }
    return v;
}

std::vector<double> TwoFluidPipe::cellVsl() const
{
    // superficial liquid velocity = liquid volume flux per unit area
    std::vector<double> v(n_);
    for (int i = 0; i < n_; ++i)
        v[i] = liquidFlux(alpha_[i], slip_[i], i);
    return v;
}

std::vector<double> TwoFluidPipe::cellVsg() const
{
    std::vector<double> v(n_);
    for (int i = 0; i < n_; ++i)
        v[i] = (1.0 - alpha_[i]) * gasVelocity(alpha_[i], slip_[i], i);
    return v;
}

std::vector<TwoFluidSlugBody> TwoFluidPipe::slugRuns(double alphaThreshold,
                                                     double minLength) const
{
    std::vector<TwoFluidSlugBody> out;
    bool inRun = false;
    double rear = 0, len = 0, inv = 0, x = 0;
    auto closeRun = [&]()
    {
        if (inRun && len >= minLength)
            out.push_back({rear, rear + len, len, inv});
        inRun = false;
    };
    for (int i = 0; i < n_; ++i)
    {
        if (alpha_[i] >= alphaThreshold)
        {
            if (!inRun)
            {
                inRun = true;
                rear = x;
                len = 0;
                inv = 0;
            }
            len += dxs_[i];
            inv += alpha_[i] * dxs_[i];
        }
        else
        {
            closeRun();
        }
        x += dxs_[i];
    }
    closeRun();
    return out;
}

std::vector<TwoFluidSlugBody> TwoFluidPipe::slugBodies() const
{
    if (!cfg_.slugOn) return {};
    return slugRuns(cfg_.slug.alphaThreshold, cfg_.slug.minLength);
}

double TwoFluidPipe::bendiksenFrontVelocity(int frontCell) const
{
    // E7b (5.182): Bendiksen (1984) translational velocity, priced at the
    // cell holding the front face. v_front = C0 v_m + V_d with V_d either
    // the declared constant or the default drift law
    //   V_d = 0.35 sin(theta) sqrt(g D (rhoL - rhoG)/rhoL),
    // Bendiksen's turbulent-branch coefficient with the density-corrected
    // Taylor-bubble nose form (see TwoFluidSlugTracking for the full
    // citation and applicability boundary). The declared densities are
    // used (not the EOS per-cell gas densities) and the density difference
    // is clamped at zero so a mis-ordered declaration can never reach the
    // sqrt (the loader rejects it loudly anyway).
    const TwoFluidSlugTracking& st = cfg_.slugTracking;
    double vd = st.bendiksenVd;
    if (!st.bendiksenVdDeclared)
    {
        const double dr = std::max(cfg_.fluid.rhoL - cfg_.fluid.rhoG, 0.0);
        vd = 0.35 * sinT_[frontCell]
           * std::sqrt(kGravity * diameter_ * dr / cfg_.fluid.rhoL);
    }
    return st.bendiksenC0 * vM_ + vd;
}

std::vector<int> TwoFluidPipe::cellZones() const
{
    // E7b (5.182): the SLUG/FILM partition. A cell is SLUG (1) when its
    // centre lies inside [xR, xF] of a live tracked slug object, FILM (0)
    // otherwise - the zone boundaries ride the moving tracked faces frame
    // by frame. Diagnostic only: read-only over the tracking state, no
    // write-back to the holdup field.
    std::vector<int> z(n_, 0);
    if (!cfg_.slugTrackingOn || !cfg_.slugTracking.zoning) return z;
    double acc = 0;
    for (int i = 0; i < n_; ++i)
    {
        const double centre = acc + 0.5 * dxs_[i];
        for (const TwoFluidSlugTrack& o : slugTracks_)
            if (centre >= o.xR && centre <= o.xF) { z[i] = 1; break; }
        acc += dxs_[i];
    }
    return z;
}

std::vector<TwoFluidTerrainDip> TwoFluidPipe::terrainDips() const
{
    std::vector<TwoFluidTerrainDip> out;
    if (!cfg_.terrainOn || n_ < 3) return out;

    // elevation of every cell face above the chain inlet, the polyline the
    // dips are read from; face f sits at the upstream end of cell f, so face
    // n is the outlet. angleDeg is positive uphill, so elevation accumulates
    // +dx sinT along the chain (the same sign as centerDrop_)
    std::vector<double> z(n_ + 1, 0.0);
    std::vector<double> arc(n_ + 1, 0.0);
    for (int i = 0; i < n_; ++i)
    {
        z[i + 1] = z[i] + dxs_[i] * sinT_[i];
        arc[i + 1] = arc[i] + dxs_[i];
    }
    auto isCrest = [&](int f)
    {
        return f > 0 && f < n_ && z[f] > z[f - 1] && z[f] > z[f + 1];
    };

    const double rhoL = cfg_.fluid.rhoL;
    for (int fd = 1; fd < n_; ++fd)
    {
        // a dip is a strict local minimum of the elevation polyline
        if (!(z[fd] < z[fd - 1] && z[fd] < z[fd + 1])) continue;

        // basin bounds: nearest crest uphill on each side, else the chain end
        int up = 0;
        for (int f = fd - 1; f >= 1; --f)
            if (isCrest(f)) { up = f; break; }
        int dn = n_;
        for (int f = fd + 1; f < n_; ++f)
            if (isCrest(f)) { dn = f; break; }

        // the pool spills over the LOWER bounding crest
        const double zSpill = std::min(z[up], z[dn]);
        const double depth = zSpill - z[fd];
        if (depth < cfg_.terrain.minDepth) continue;

        double inv = 0, cap = 0, len = 0;
        for (int i = up; i < dn; ++i)
        {
            inv += alpha_[i] * dxs_[i];
            len += dxs_[i];
            // arc fraction of this cell submerged below the spill level: the
            // cell elevation runs linearly from z[i] to z[i+1]
            const double dz = z[i + 1] - z[i];
            double frac;
            if (std::abs(dz) < 1e-14)
                frac = (z[i] <= zSpill) ? 1.0 : 0.0;
            else
                frac = std::min(1.0, std::max(
                    0.0, (zSpill - std::min(z[i], z[i + 1])) / std::abs(dz)));
            cap += dxs_[i] * frac;
        }

        TwoFluidTerrainDip d;
        d.position = arc[fd];
        d.depth = depth;
        d.basinLength = len;
        d.inventory = inv;
        d.capacity = cap;
        d.fill = (cap > 1e-14) ? inv / cap : 0.0;
        d.head = rhoL * kGravity * depth;
        d.slugReady = d.fill >= 1.0;
        d.dipFace = fd;
        d.basinStart = up;
        d.basinEnd = dn;
        out.push_back(d);
    }
    return out;
}

std::vector<TwoFluidTerrainSlug> TwoFluidPipe::terrainSlugs() const
{
    return terrainSlugs_;
}

void TwoFluidPipe::terrainSlugStep(double dt)
{
    const double us = cfg_.terrain.slugVelocity;
    if (!cfg_.terrainOn || us <= 0 || n_ < 3) return;
    const double rhoL = cfg_.fluid.rhoL;

    // The terrain overlay moves liquid only: the captured lump and the
    // discharge redistribution are booked on the liquid side (inventory /
    // s.volume), and the gas already in the touched cells stays there.
    // gasMass_ is the continuity state the gas-flux step advances; this
    // overlay has no gas source to book a rescaling against, so the inventory
    // is left untouched - the same mass-closure idiom as purgeWaveStep.
    // Holding the gas density fixed here would scale gas mass by the ag
    // ratio without a booked transfer; the gas flux step rebalances the two
    // pockets afterwards, and the sealed-equilibrium witness still holds.
    auto setHoldup = [&](int i, double aNew)
    {
        alpha_[i] = aNew;
    };

    std::vector<TwoFluidTerrainDip> dips = terrainDips();
    if (terrainSlugs_.size() != dips.size())
        terrainSlugs_.assign(dips.size(), TwoFluidTerrainSlug{});

    double totalArc = 0;
    for (int i = 0; i < n_; ++i) totalArc += dxs_[i];

    for (std::size_t k = 0; k < dips.size(); ++k)
    {
        TwoFluidTerrainSlug& s = terrainSlugs_[k];
        const TwoFluidTerrainDip& d = dips[k];
        if (!s.active)
        {
            // initiation: the basin has reached its spill point (increment 1's
            // fill >= 1). The excess above the geometric spill capacity bridges
            // the pipe and is swept into a coherent lump; the basin is drawn
            // down to exactly capacity (proportional drawdown keeps its shape).
            if (d.fill >= 1.0 && d.inventory > d.capacity)
            {
                const double invBefore = d.inventory;
                const double excess = invBefore - d.capacity;
                const double factor = d.capacity / invBefore;
                for (int i = d.basinStart; i < d.basinEnd; ++i)
                    setHoldup(i, alpha_[i] * factor);
                s.active = true;
                s.volume = excess;
                s.front = d.position;
                s.capturedFrom = invBefore;
                s.velocity = us;
                // 5.455: a fresh lump has not run either velocity law or either
                // exchange leg yet - clear the previous lump's diagnostics so a
                // reused slot cannot report a stale law
                s.advective = 0.0;
                s.drift = 0.0;
                s.xViscosity = 0.0;
                s.calcFront = 0.0;
                s.picked = 0.0;
                s.deposited = 0.0;
                s.sweepAlpha = 0.0;
                s.sweepVelocity = 0.0;
                s.pickSum = 0.0;
                s.depSum = 0.0;
                if (cfg_.terrain.dynamicUs)
                    s.capPressure = cellPressure()[d.dipFace];
            }
        }
        else
        {
            double u = us;
            if (cfg_.terrain.dynamicUs)
            {
                // G2 gas-cap feedback: the cap pressure behind the lump
                // relaxes (implicit Euler) towards the EOS pressure of the
                // cell at the slug rear, and the travel velocity is the
                // energy-balance ejection value against the front's EOS
                // pressure plus the hydrostatic head still to be lifted
                // over the terrain ahead.
                std::vector<double> z(n_ + 1, 0.0);
                for (int i = 0; i < n_; ++i)
                    z[i + 1] = z[i] + dxs_[i] * sinT_[i];
                auto zAt = [&](double arcPos)
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (arcPos <= acc)
                        {
                            const double f = (arcPos - (acc - dxs_[i]))
                                           / dxs_[i];
                            return z[i] + f * (z[i + 1] - z[i]);
                        }
                    }
                    return z[n_];
                };
                const std::vector<double> pCell = cellPressure();
                double rear = s.front - s.volume;
                if (rear < 0) rear = 0;
                int ri = 0;
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (rear < acc) { ri = i; break; }
                        ri = i;
                    }
                }
                int fi = n_ - 1;
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (s.front < acc) { fi = i; break; }
                        fi = i;
                    }
                }
                const double pRear = pCell[ri];
                const double pFront = pCell[fi]
                    + rhoL * kGravity
                    * std::max(0.0, zAt(s.front) - z[d.dipFace]);
                const double tau = cfg_.terrain.gasCapTime;
                s.capPressure = (s.capPressure / dt + pRear / tau)
                              / (1.0 / dt + 1.0 / tau);
                u = std::sqrt(2.0 * std::max(s.capPressure - pFront, 0.0)
                              / rhoL);
                if (cfg_.terrain.maxSlugVelocity > 0)
                    u = std::min(u, cfg_.terrain.maxSlugVelocity);
                s.velocity = u;
                // the pre-travel position the reported us/pcap were computed
                // at (the report's "front" is this plus u*dt); independent
                // checkers re-derive the relation from this value to land
                // on the same cell and elevation the kernel sampled
                s.calcFront = s.front;
            }
            else if (cfg_.terrain.migrate == 1)
            {
                // 5.455 (J7): MECHANISTIC migration velocity, the slug-body law
                // of Per (1997) / Torres et al. TNS-v2,
                //   u_s = C0 u_M + u_j,
                //   u_j = driftCo sqrt(g (rhoL - rhoG) D / rhoL) sin(theta) x_v,
                // replacing the declared constant. u_M is the model's own
                // mixture velocity (this solver carries one per section, so the
                // arc-weighted body mean IS u_M); the pocket quantities rhoG and
                // mu_L are sampled at the REAR cell, where the pocket is, and
                // the inclination at the FRONT cell, the lift the lump still has
                // to pay for -- the same sampling the gas-cap arm above uses.
                // x_v is the Williams (1994) viscosity retardation with the
                // Nickens/Song consolidated-brine clamp on mu_eff, and sigma is
                // DECLARED because the two-fluid kernel holds no surface
                // tension of its own. `driftAngle full` keeps sin(theta) := 1,
                // which is the Dranfield-Topper horizontal value rather than
                // letting the kernel claim it knows the regime.
                const double rhoL = std::max(1.0, cfg_.fluid.rhoL);
                double rear = s.front - s.volume;
                if (rear < 0) rear = 0;
                int ri = 0;
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (rear < acc) { ri = i; break; }
                        ri = i;
                    }
                }
                int fi = n_ - 1;
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (s.front < acc) { fi = i; break; }
                        fi = i;
                    }
                }
                const double rhoG = std::max(0.0, cellGasDensity(ri));
                const double muL = std::max(0.0, liquidViscosityAt(ri));
                const double muW = 1.0e-3, sigW = 7.5e-3;
                // the retardation is a statement about a liquid THICKER than
                // water, so it is applied to the clamped effective viscosity
                // and switches off when that clamp drops it below mu_w
                double muEff = muL;
                if (cfg_.terrain.sigma > 0.0)
                    muEff = std::min(muL, 5.86e-4 * std::pow(
                                    cfg_.terrain.sigma / sigW, -1.034));
                double xv = 1.0;
                if (muEff > muW)
                    xv = std::max(0.0, 1.0 - 0.0042 * (muEff / muW - 1.0));
                s.advective = cfg_.terrain.driftC0 * vM_;
                s.drift = cfg_.terrain.driftCo
                    * std::sqrt(std::max(0.0, kGravity * (rhoL - rhoG)
                                         * diameter_ / rhoL))
                    * (cfg_.terrain.driftFull ? 1.0 : sinT_[fi]) * xv;
                s.xViscosity = xv;
                u = s.advective + s.drift;
                if (cfg_.terrain.maxSlugVelocity > 0)
                    u = std::min(u, cfg_.terrain.maxSlugVelocity);
                s.velocity = u;
                s.calcFront = s.front;
            }
            // exchange: the lump sweeps film in at its front and sheds it at a
            // declared first-order rate at its rear (5.455). Both legs write
            // liquid only, and each litre crosses between a cell and the lump,
            // so sum(alpha dx) + sum(active volume) stays exactly constant.
            s.picked = 0.0;
            s.deposited = 0.0;
            s.sweepAlpha = 0.0;
            s.sweepVelocity = 0.0;
            if (cfg_.terrain.exchange)
            {
                int fi = n_ - 1;
                {
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (s.front < acc) { fi = i; break; }
                        fi = i;
                    }
                }
                const double aF = alpha_[fi];
                double uL = 0.0;
                if (aF > 1e-9)
                    uL = liquidFlux(aF, slip_[fi], fi) / aF;
                s.sweepAlpha = aF;      // the values the law was evaluated on
                s.sweepVelocity = uL;
                double take = std::max(0.0, (u - uL) * aF) * dt;
                take = std::min(take, std::max(0.0, aF - cfg_.terrain.filmFloor)
                                    * dxs_[fi]);
                if (take > 0.0)
                {
                    setHoldup(fi, aF - take / dxs_[fi]);
                    s.volume += take;
                    s.picked = take;
                    s.pickSum += take;
                }
                double give = cfg_.terrain.depositRate * s.volume * dt;
                give = std::min(give, s.volume);
                if (give > 0.0)
                {
                    double rear = s.front - s.volume;
                    if (rear < 0) rear = 0;
                    int ri = 0;
                    double acc = 0;
                    for (int i = 0; i < n_; ++i)
                    {
                        acc += dxs_[i];
                        if (rear < acc) { ri = i; break; }
                        ri = i;
                    }
                    const double room = (1.0 - alpha_[ri]) * dxs_[ri];
                    give = std::min(give, room);
                    if (give > 0.0)
                    {
                        setHoldup(ri, alpha_[ri] + give / dxs_[ri]);
                        s.volume -= give;
                        s.deposited = give;
                        s.depSum += give;
                    }
                }
            }
            // kinematic travel at the (declared or gas-driven) velocity
            s.front += u * dt;
            if (s.front >= totalArc)
            {
                // discharge into the downstream reach's available holdup
                // capacity (1 - alpha) dx: alpha_i += V (1 - alpha_i) / avail,
                // which keeps alpha in [0, 1] and adds exactly V to
                // sum(alpha dx). V is capped at avail: an EOS-crushed
                // downstream gas pocket can offer less capacity than the
                // lump, and the remainder then holds at the outlet (the
                // lump stays active, conserving its volume) until the
                // transport frees space. With V <= avail (the incompressible
                // witness of increment 2) this is the old discharge verbatim.
                const int start = d.dipFace;
                double avail = 0;
                for (int i = start; i < n_; ++i)
                    avail += (1.0 - alpha_[i]) * dxs_[i];
                if (avail > 1e-14)
                {
                    const double V = std::min(s.volume, avail);
                    for (int i = start; i < n_; ++i)
                        setHoldup(i, alpha_[i]
                                     + V * (1.0 - alpha_[i]) / avail);
                    s.volume -= V;
                    if (s.volume <= 1e-14)
                    {
                        s.active = false;
                        s.volume = 0;
                        ++terrainDeposits_;
                    }
                    s.front = totalArc;
                }
                else
                {
                    // no available downstream capacity yet: hold the lump at
                    // the outlet (conserve its volume) until the transport
                    // frees space, rather than silently dropping the liquid
                    s.front = totalArc;
                }
            }
        }
    }
}

void TwoFluidPipe::slugTrackStep(double dt)
{
    if (!cfg_.slugTrackingOn) return;
    const TwoFluidSlugTracking& st = cfg_.slugTracking;
    const double totalArc = length_;
    const double evT = t_ + dt;

    // cell containing the arc position (a face position rides the cell to
    // its right; the outlet end rides the last cell)
    auto cellAt = [&](double x)
    {
        double acc = 0;
        for (int i = 0; i < n_; ++i)
        {
            if (x < acc + dxs_[i]) return i;
            acc += dxs_[i];
        }
        return n_ - 1;
    };
    // local liquid transport velocity at the section: the closure's phase
    // velocity vsl/alpha (the superficial flux divided by the holdup that
    // carries it); the mixture velocity where there is no liquid to price
    auto liquidVelocity = [&](int i)
    {
        const double a = alpha_[i];
        if (a <= 1e-9) return vM_;
        return liquidFlux(a, slip_[i], i) / a;
    };
    // field re-estimate of the inventory inside [xR, xF] clipped to the
    // domain; partial cells weigh in by their overlap fraction, so growth
    // and shrinkage emerge from the holdup the transport just solved
    auto inventory = [&](double xR, double xF)
    {
        const double lo = std::max(0.0, xR), hi = std::min(totalArc, xF);
        if (hi <= lo) return 0.0;
        double inv = 0, acc = 0;
        for (int i = 0; i < n_; ++i)
        {
            const double o = std::min(hi, acc + dxs_[i]) - std::max(lo, acc);
            if (o > 0) inv += alpha_[i] * o;
            acc += dxs_[i];
        }
        return inv;
    };
    // elevation of the chain at an arc position (the gasCap head term,
    // the 5.142 zAt verbatim on this pipe's own polyline)
    auto zAt = [&](double pos)
    {
        double acc = 0, z = 0;
        if (pos <= 0) return 0.0;
        for (int i = 0; i < n_; ++i)
        {
            const double z1 = z + dxs_[i] * sinT_[i];
            if (pos <= acc + dxs_[i])
                return z + (pos - acc) / dxs_[i] * (z1 - z);
            acc += dxs_[i];
            z = z1;
        }
        return z;
    };

    std::vector<double> pCell; // EOS profile, fetched once for gasCap mode

    // 1. advance: fronts at the migration velocity, rears at the local
    // liquid velocity; the front pins at the outlet while the rear drains
    // through it, the rear never passes the front (a drained slug
    // collapses onto its face and rides it out)
    for (auto& o : slugTracks_)
    {
        if (st.frontMode == 1)
        {
            // E7b (5.182): the Bendiksen closure prices the front at the
            // cell holding it; the reported uF is the effective value
            o.uF = bendiksenFrontVelocity(cellAt(o.xF));
        }
        else if (st.velocityMode == 0)
        {
            o.uF = st.slugVelocity;
        }
        else
        {
            if (pCell.empty()) pCell = cellPressure();
            const int ri = cellAt(o.xR), fi = cellAt(o.xF);
            const double tau = st.gasCapTime;
            o.capPressure = (o.capPressure / dt + pCell[ri] / tau)
                          / (1.0 / dt + 1.0 / tau);
            const double rhoL = cfg_.fluid.rhoL;
            const double pFront = pCell[fi]
                + rhoL * kGravity * std::max(0.0, zAt(o.xF) - zAt(o.xR));
            double u = std::sqrt(2.0 * std::max(o.capPressure - pFront, 0.0)
                                 / rhoL);
            if (st.maxSlugVelocity > 0) u = std::min(u, st.maxSlugVelocity);
            o.uF = u;
        }
        o.uR = liquidVelocity(cellAt(o.xR));
        o.xF += o.uF * dt;
        o.xR += o.uR * dt;
        if (o.xR < 0) o.xR = 0;
        if (o.xF > totalArc) o.xF = totalArc;
        if (o.xR > o.xF) o.xR = o.xF;
        if (o.xR < totalArc) o.inv = inventory(o.xR, o.xF);
        // discharge bookkeeping: while the span covers the outlet, the
        // liquid flux through the outlet face leaves with the slug
        if (o.xF >= totalArc && o.xR < totalArc)
            o.outVol += liquidFlux(alpha_[n_ - 1], slip_[n_ - 1], n_ - 1) * dt;
    }

    // 2. retire: the rear crossed the domain end, OUT
    for (std::size_t k = 0; k < slugTracks_.size();)
    {
        const TwoFluidSlugTrack& o = slugTracks_[k];
        if (o.xR >= totalArc)
        {
            TwoFluidSlugTrackEvent e;
            e.t = evT;
            e.id = o.id;
            e.kind = 3;
            e.xR = o.xR;
            e.xF = o.xF;
            e.inv = o.inv;
            e.uF = o.uF;
            e.uR = o.uR;
            e.outVol = o.outVol;
            e.duration = evT - o.tBorn;
            slugTrackJournal_.push_back(e);
            slugTracks_.erase(slugTracks_.begin() + k);
        }
        else
        {
            ++k;
        }
    }

    // 3. merge: sorted in flow order, the trailing front reaching the
    // leading rear coalesces the pair fully - volumes add, the leader's
    // front and the trailer's rear survive, the trailer keeps the id
    std::sort(slugTracks_.begin(), slugTracks_.end(),
              [](const TwoFluidSlugTrack& a, const TwoFluidSlugTrack& b)
              { return a.xR < b.xR; });
    for (std::size_t k = 0; k + 1 < slugTracks_.size();)
    {
        if (slugTracks_[k + 1].xR <= slugTracks_[k].xF)
        {
            TwoFluidSlugTrack& a = slugTracks_[k];
            const TwoFluidSlugTrack& b = slugTracks_[k + 1];
            TwoFluidSlugTrackEvent e;
            e.t = evT;
            e.id = a.id;
            e.kind = 2;
            e.xR = a.xR;
            e.xF = std::max(a.xF, b.xF);
            e.inv = a.inv + b.inv;
            e.uF = b.uF;
            e.uR = a.uR;
            slugTrackJournal_.push_back(e);
            a.xF = e.xF;
            a.inv = e.inv;
            a.uF = e.uF;
            a.outVol += b.outVol;
            slugTracks_.erase(slugTracks_.begin() + k + 1);
            // stay on k: the survivor may absorb the next object too
        }
        else
        {
            ++k;
        }
    }

    // 4. generate: a maximal run the scan finds that no object overlaps is
    // born as a new tracked slug, at the exact faces the statistics report
    const std::vector<TwoFluidSlugBody> runs =
        slugRuns(st.alphaThreshold, st.minLength);
    for (const TwoFluidSlugBody& r : runs)
    {
        bool tracked = false;
        for (const auto& o : slugTracks_)
            if (r.front > o.xR && r.rear < o.xF) { tracked = true; break; }
        if (tracked) continue;
        TwoFluidSlugTrack o;
        o.id = slugTrackNextId_++;
        o.xR = r.rear;
        o.xF = r.front;
        o.inv = r.inventory;
        o.tBorn = evT;
        o.uR = liquidVelocity(cellAt(o.xR));
        if (st.frontMode == 1)
        {
            // E7b (5.182): the Bendiksen value at birth (the front's cell)
            o.uF = bendiksenFrontVelocity(cellAt(o.xF));
        }
        else if (st.velocityMode == 0)
        {
            o.uF = st.slugVelocity;
        }
        else
        {
            if (pCell.empty()) pCell = cellPressure();
            o.capPressure = pCell[cellAt(o.xR)];
            o.uF = 0; // at birth the front sits on the field face; the
                      // ejection velocity is solved from the next step on
        }
        slugTracks_.push_back(o);
        TwoFluidSlugTrackEvent e;
        e.t = evT;
        e.id = o.id;
        e.kind = 1;
        e.xR = o.xR;
        e.xF = o.xF;
        e.inv = o.inv;
        e.uF = o.uF;
        e.uR = o.uR;
        slugTrackJournal_.push_back(e);
    }
}

void TwoFluidPipe::slugCaptureStep(double dt)
{
    if (!cfg_.slugCaptureOn) return;
    const TwoFluidSlugCapture& sc = cfg_.slugCapture;
    const double thr = sc.alphaThreshold;
    const double evT = t_ + dt;

    std::vector<double> cen(n_);
    double totalArc = 0;
    for (int i = 0; i < n_; ++i)
    {
        cen[i] = totalArc + 0.5 * dxs_[i];
        totalArc += dxs_[i];
    }

    // Sub-cell body scan over the final holdup field: maximal runs of cells
    // with alpha >= alphaThreshold; the faces sit on the linear threshold
    // crossing between the neighbouring cell centres (domain ends snap to
    // the faces), the inventory is the piecewise-constant field integral
    // over [xR, xF]. Read-only: the holdup field is never modified.
    struct CapBody
    {
        int l = 0, r = 0;
        double xR = 0, xF = 0, length = 0, inv = 0, holdup = 0;
    };
    auto scan = [&]()
    {
        std::vector<CapBody> out;
        int i = 0;
        while (i < n_)
        {
            if (alpha_[i] < thr) { ++i; continue; }
            const int l = i;
            while (i + 1 < n_ && alpha_[i + 1] >= thr) ++i;
            const int r = i;
            CapBody b;
            b.l = l;
            b.r = r;
            if (l == 0)
            {
                // inlet-touching rear: extrapolate the linear profile of
                // the first two cells up to the threshold crossing, clipped
                // at the inlet face (a flat or falling profile holds it)
                if (n_ >= 2 && alpha_[1] > alpha_[0])
                {
                    const double slope = (alpha_[1] - alpha_[0])
                                       / (cen[1] - cen[0]);
                    const double x = cen[0] + (thr - alpha_[0]) / slope;
                    b.xR = std::min(std::max(x, 0.0), cen[0]);
                }
                else b.xR = 0.0;
            }
            else
            {
                const double f = (alpha_[l] - thr)
                               / (alpha_[l] - alpha_[l - 1]);
                b.xR = cen[l] - f * (cen[l] - cen[l - 1]);
            }
            if (r == n_ - 1)
            {
                // outlet-touching front: extrapolate the last two centres'
                // profile to the crossing, clipped at the outlet face
                if (n_ >= 2 && alpha_[n_ - 2] > alpha_[n_ - 1])
                {
                    const double slope = (alpha_[n_ - 1] - alpha_[n_ - 2])
                                       / (cen[n_ - 1] - cen[n_ - 2]);
                    const double x = cen[n_ - 1]
                                   + (thr - alpha_[n_ - 1]) / slope;
                    b.xF = std::min(std::max(x, cen[n_ - 1]), totalArc);
                }
                else b.xF = totalArc;
            }
            else
            {
                const double f = (alpha_[r] - thr)
                               / (alpha_[r] - alpha_[r + 1]);
                b.xF = cen[r] + f * (cen[r + 1] - cen[r]);
            }
            b.length = b.xF - b.xR;
            double inv = 0, acc = 0;
            for (int k = 0; k < n_; ++k)
            {
                const double o = std::min(b.xF, acc + dxs_[k])
                               - std::max(b.xR, acc);
                if (o > 0) inv += alpha_[k] * o;
                acc += dxs_[k];
            }
            b.inv = inv;
            b.holdup = b.length > 0 ? inv / b.length : 0.0;
            out.push_back(b);
            ++i;
        }
        return out;
    };

    // Capture ledger: bodies are matched to the live objects by span overlap
    // in flow order; unmatched bodies INIT, multi-object bodies MERGE (the
    // lowest id survives, discharge/capture/shed accumulators add), matched
    // bodies update their faces, emergent speeds and capture/shed sweeps.
    const double outFlux = liquidFlux(alpha_[n_ - 1], slip_[n_ - 1], n_ - 1);
    auto emit = [&](int kind, const TwoFluidSlugCap& o, double duration)
    {
        TwoFluidSlugCapEvent e;
        e.t = evT;
        e.id = o.id;
        e.kind = kind;
        e.xR = o.xR;
        e.xF = o.xF;
        e.length = o.length;
        e.inv = o.inv;
        e.holdup = o.holdup;
        e.uF = o.uF;
        e.uR = o.uR;
        e.captured = o.captured;
        e.shed = o.shed;
        e.outVol = kind == 3 ? o.outVol : 0.0;
        e.duration = duration;
        slugCapJournal_.push_back(e);
    };

    std::vector<TwoFluidSlugCap> next;
    std::vector<char> used(slugCaps_.size(), 0);
    for (const CapBody& b : scan())
    {
        if (b.length < sc.minLength) continue;
        // film holdups the moving faces sweep: the cell just ahead of the
        // front and just behind the rear (a domain end has no film cell)
        const double aAhead = b.r < n_ - 1 ? alpha_[b.r + 1] : 0.0;
        const double aBehind = b.l > 0 ? alpha_[b.l - 1] : 0.0;
        std::vector<int> hits;
        for (std::size_t k = 0; k < slugCaps_.size(); ++k)
            if (!used[k] && b.xR < slugCaps_[k].xF
                && b.xF > slugCaps_[k].xR)
                hits.push_back(static_cast<int>(k));
        const bool atOut = b.r == n_ - 1;
        if (hits.empty())
        {
            TwoFluidSlugCap o;
            o.id = slugCapNextId_++;
            o.xR = b.xR;
            o.xF = b.xF;
            o.length = b.length;
            o.inv = b.inv;
            o.holdup = b.holdup;
            o.tBorn = evT;
            o.atOutlet = atOut;
            if (atOut) o.outVol += outFlux * dt;
            next.push_back(o);
            emit(1, o, 0.0);
            continue;
        }
        int surv = hits[0];
        double oldXR = slugCaps_[hits[0]].xR;
        double oldXF = slugCaps_[hits[0]].xF;
        for (int k : hits)
        {
            if (slugCaps_[k].id < slugCaps_[surv].id) surv = k;
            oldXR = std::min(oldXR, slugCaps_[k].xR);
            oldXF = std::max(oldXF, slugCaps_[k].xF);
        }
        TwoFluidSlugCap o = slugCaps_[surv];
        for (int k : hits)
        {
            used[k] = 1;
            if (k == surv) continue;
            o.outVol += slugCaps_[k].outVol;
            o.captured += slugCaps_[k].captured;
            o.shed += slugCaps_[k].shed;
            o.atOutlet = o.atOutlet || slugCaps_[k].atOutlet;
        }
        // the emergent speeds and sweeps price the new span against the
        // union of the matched spans (the trailing rear and the leading
        // front), so a merge does not report the absorbed front's jump
        o.uF = (b.xF - oldXF) / dt;
        o.uR = (b.xR - oldXR) / dt;
        o.captured += std::max(b.xF - oldXF, 0.0) * aAhead;
        o.shed += std::max(b.xR - oldXR, 0.0) * aBehind;
        o.xR = b.xR;
        o.xF = b.xF;
        o.length = b.length;
        o.inv = b.inv;
        o.holdup = b.holdup;
        o.atOutlet = o.atOutlet || atOut;
        if (atOut) o.outVol += outFlux * dt;
        next.push_back(o);
        if (hits.size() > 1) emit(2, o, 0.0);
    }
    // Objects no body holds have left the field: OUT when they ever reached
    // the outlet, DISSOLVE otherwise.
    for (std::size_t k = 0; k < slugCaps_.size(); ++k)
    {
        if (used[k]) continue;
        emit(slugCaps_[k].atOutlet ? 3 : 4, slugCaps_[k],
             evT - slugCaps_[k].tBorn);
    }
    slugCaps_.swap(next);
}

void TwoFluidPipe::purgeWaveStep(double dt)
{
    if (!cfg_.purgeWaveOn) return;
    const TwoFluidPurgeWave& pw = cfg_.purgeWave;
    const double rhoL = cfg_.fluid.rhoL;
    const double evT = t_ + dt;
    const double start = pw.riserStart;
    const double end = pw.riserEnd > 0 ? pw.riserEnd : length_;

    // The purge front moves liquid only: the displaced liquid volume is
    // booked to outVol, and the gas already in the swept cell stays there.
    // gasMass_ is the continuity state the gas-flux step advances (see the
    // gas-mass continuity in the transient step); this overlay has no gas
    // source to book a rescaling against, so the inventory is left untouched.
    // Rescaling it by ag_new/ag_old would hold the gas density (and the EOS
    // pressure) fixed but manufacture unbooked gas mass as the gas volume
    // grows, and would suppress the cap blowdown the slug cycle is witnessed
    // on. The gas thins into the vacated volume; the flux steps rebalance it
    // on refill.

    // window cells: those whose centre lies inside [start, end]; the base
    // cell (the gas-cap pocket) is the first window cell
    int i0 = -1, i1 = -1;
    double acc = 0;
    for (int i = 0; i < n_; ++i)
    {
        const double centre = acc + 0.5 * dxs_[i];
        if (centre >= start && centre <= end)
        {
            if (i0 < 0) i0 = i;
            i1 = i;
        }
        acc += dxs_[i];
    }

    // the COMPLETE frame reports the completion, the next frame returns to
    // accumulation (the front position is cleared with the idle phase)
    if (purgeState_.phase == 3)
    {
        purgeState_.phase = 0;
        purgeState_.xWave = 0;
        purgeState_.uWave = 0;
    }

    // 1. cap relaxation: the 5.142 implicit-Euler idiom on an independent
    // state, targeting the EOS pressure of the riser-base cell
    const std::vector<double> pCell = cellPressure();
    const double pBase = pCell[i0];
    if (!purgeInit_)
    {
        purgeState_.capPressure = pBase;
        purgeInit_ = true;
    }
    const double tau = pw.gasCapTime;
    purgeState_.capPressure = (purgeState_.capPressure / dt + pBase / tau)
                            / (1.0 / dt + 1.0 / tau);
    purgeState_.basePressure = pBase;

    // 2. column head and continuity over the window
    double head = 0;
    bool continuous = true;
    for (int i = i0; i <= i1; ++i)
    {
        head += alpha_[i] * dxs_[i] * sinT_[i];
        if (alpha_[i] < pw.continuityAlpha) continuous = false;
    }
    purgeState_.head = head;

    // 3. trigger: the cap can no longer support the static head of a
    // continuous column -> a purge front is born at the riser base
    bool active = purgeState_.phase == 1 || purgeState_.phase == 2;
    if (!active && continuous && head > 0
        && (pw.maxCycles <= 0 || purgeState_.cycles < pw.maxCycles)
        && purgeState_.capPressure
           < pw.triggerFactor * rhoL * kGravity * head)
    {
        active = true;
        purgeState_.phase = 1;
        purgeState_.xWave = start;
        purgeHeadAtTrigger_ = head;
        purgeCycleOutStart_ = purgeState_.outVol;
        purgeCycleStartT_ = evT;
        TwoFluidPurgeEvent e;
        e.t = evT;
        e.kind = 1;
        e.xWave = start;
        e.head = head;
        e.capPressure = purgeState_.capPressure;
        purgeJournal_.push_back(e);
    }
    else if (purgeState_.phase == 1)
    {
        purgeState_.phase = 2;
    }

    if (!active) return;

    // 4. propagate: the front rides the declared constant, or the
    // energy-balance value of the imbalance priced with the column head at
    // the blowdown instant (the mass being driven down) and the LIVE cap
    // pressure resisting it
    double u = pw.uWave;
    if (pw.waveMode == 0)
        u = std::sqrt(2.0 * std::max(pw.triggerFactor * rhoL * kGravity
                                         * purgeHeadAtTrigger_
                                     - purgeState_.capPressure,
                                     0.0) / rhoL);
    purgeState_.uWave = u;
    purgeState_.xWave += u * dt;
    if (purgeState_.xWave > end) purgeState_.xWave = end;

    // 5. purge: every window cell the front has passed (cell centre below
    // the front) relaxes to the residual holdup - the wall film value the
    // blowing gas sustains, held in both directions against the transport
    // drain. The net displaced liquid leaves through the riser top into
    // the out accumulator (the flow pulse)
    acc = 0;
    for (int i = i0; i <= i1; ++i)
    {
        const double centre = acc + 0.5 * dxs_[i];
        if (centre <= purgeState_.xWave && alpha_[i] != pw.alphaResidual)
        {
            purgeState_.outVol += (alpha_[i] - pw.alphaResidual) * dxs_[i];
            alpha_[i] = pw.alphaResidual;
        }
        acc += dxs_[i];
    }

    // 6. complete: the front crossed the riser top, the column is blown
    // dry, the cycle counter grows and accumulation resumes
    if (purgeState_.xWave >= end)
    {
        purgeState_.phase = 3;
        ++purgeState_.cycles;
        TwoFluidPurgeEvent e;
        e.t = evT;
        e.kind = 2;
        e.xWave = purgeState_.xWave;
        e.head = head;
        e.capPressure = purgeState_.capPressure;
        e.cycle = purgeState_.cycles;
        e.outVol = purgeState_.outVol - purgeCycleOutStart_;
        e.duration = evT - purgeCycleStartT_;
        e.period = purgeLastCompleteT_ > 0 ? evT - purgeLastCompleteT_ : 0.0;
        purgeLastCompleteT_ = evT;
        purgeJournal_.push_back(e);
    }
}

void TwoFluidPipe::piggingStep(double dt)
{
    if (!cfg_.piggingOn || !pigState_.launched || pigState_.arrived) return;
    const TwoFluidPigging& pg = cfg_.pigging;
    const double end = pg.endX > 0 ? pg.endX : length_;
    const double evT = t_ + dt;

    // swept-liquid inventory over [x0, x1] of the step's final holdup field;
    // partial cells weigh in by their overlap fraction, exactly the idiom
    // slugTrackStep uses. H is a diagnosed volume (per m2 of bore), not a
    // write-back to alpha_.
    auto swept = [&](double x0, double x1)
    {
        const double lo = std::max(0.0, x0), hi = std::min(length_, x1);
        if (hi <= lo) return 0.0;
        double inv = 0, acc = 0;
        for (int i = 0; i < n_; ++i)
        {
            const double o = std::min(hi, acc + dxs_[i]) - std::max(lo, acc);
            if (o > 0) inv += alpha_[i] * o;
            acc += dxs_[i];
        }
        return inv;
    };

    // a growing front chokes the pig: v = u0 (1 - beta clamp(H/C, 0, 1)).
    const double choke = pg.frontCapacity > 0
        ? std::min(1.0, std::max(0.0, pigState_.holdupFront
                                 / pg.frontCapacity)) : 0.0;
    const double v = pg.pigVelocity * (1.0 - pg.blockage * choke);
    const double x0 = pigState_.x;
    double x1 = x0 + v * dt;
    if (x1 > end) x1 = end;

    pigState_.holdupFront += pg.pushEfficiency * swept(x0, x1);
    pigState_.x = x1;
    pigState_.v = v;

    if (x1 >= end)
    {
        // arrival: the whole piled front is released; freeze the pig (the
        // state line thereafter reads v = 0, event NONE) and journal the
        // ARRIVE with the velocity that carried it to the end arc.
        pigState_.outVol = pigState_.holdupFront;
        pigState_.arrived = true;
        pigState_.v = 0.0;
        TwoFluidPigEvent e;
        e.t = evT;
        e.kind = 1;
        e.x = x1;
        e.v = v;
        e.holdupFront = pigState_.holdupFront;
        e.outVol = pigState_.outVol;
        pigJournal_.push_back(e);
    }
}

// E7c (5.183): one explicit staggered step of the linear acoustic state.
// The pair (p', u') solves the linearized Euler acoustics of a quiescent
// duct (LeVeque ch. 9): dp'/dt = -rho a^2 du'/dx, du'/dt = -(1/rho) dp'/dx.
// Discretization: u lives on faces, p in cells; the u rows update FIRST on
// the current p, then the p rows update on the NEW u - the symplectic
// (leapfrog) pairing that is neutrally stable for a dt/dx <= 1, unlike
// forward Euler on both rows which amplifies every mode. The open end is
// pressure-release (ghost p' = 0, its face updates on the half control
// volume next to the boundary), the closed end pins u' = 0 (a rate or
// sealed boundary imposes its velocity, so acoustically it is a wall).
// No write-back: the mean state (momentum, holdup, gas mass) is untouched,
// the acoustic layer is superposed reporting only - with one exception:
// 5.229 (H1b) sixEquation{} + writeBack superposes the face velocity onto
// the distributed phase momenta after the step (see below); without the
// six-equation declaration this row is byte-identical to the report-only
// layer it always was.
void TwoFluidPipe::acousticsStep(double dt)
{
    if (!cfg_.acousticsOn) return;
    // 5.454 (J6): the finite-amplitude arm replaces the linear update of the
    // (p', u') pair with the barotropic isentropic system of the same mixture;
    // the two arms share the staggered template and the write-back tail below,
    // so undeclared (nonlinear false - every existing case) the dispatcher is
    // one branch and the linear body runs verbatim.
    // 5.524 (J6i): nonlinear + implicit uses the implicit-midpoint block
    // Newton on the same coupled (u, rho) barotropic system; undeclared
    // (implicit false) keeps the explicit finite-amplitude arm verbatim.
    if (cfg_.acoustics.nonlinear)
    {
        if (cfg_.acoustics.implicitTime) acousticsStepNonlinearImplicit(dt);
        else acousticsStepNonlinear(dt);
    }
    else acousticsStepLinear(dt);
    // 5.229 (H1b): two-way coupling. With sixEquation{} + writeBack the
    // acoustic face velocity superposes onto BOTH phase momenta - the cell
    // takes the average of its two face velocities, weighted by the phase
    // fractions it carries (the gas rides (1 - alpha), the liquid alpha) -
    // the slip state rides along and the mixture velocity is re-derived
    // from the fed-back phase state. Guarded by sixEquationOn, so the
    // acoustics-only (report-only) path stays byte-identical.
    if (cfg_.sixEquationOn && cfg_.sixEquation.writeBack)
    {
        for (int i = 0; i < n_; ++i)
        {
            const double up = 0.5 * (uA_[i] + uA_[i + 1]);
            uG_[i] += up * (1.0 - alpha_[i]);
            uL_[i] += up * alpha_[i];
            slip_[i] = uG_[i] - uL_[i];
        }
        vM_ = mixtureVelocityFromPhases();
        // 5.688 (P0): pressure-relief mass flow at the open end written back
        // into the mean phase inventories (gas mass and liquid holdup).
        if (cfg_.acoustics.reliefWriteBack)
        {
            const bool inletVent = cfg_.acoustics.openAtInlet;
            const int ventFace = inletVent ? 0 : n_;
            const double uOut = inletVent ? -uA_[ventFace] : uA_[ventFace];
            if (uOut > 0.0 && n_ > 0)
            {
                const int c = inletVent ? 0 : n_ - 1;
                const double alpha = std::max(std::min(alpha_[c], 1.0), 0.0);
                const double rhoG = cellGasDensity(c);
                const double dFrac = std::min(uOut * dt / dxs_[c], 1.0);
                const double dmG = dt * rhoG * (1.0 - alpha) * uOut;
                gasMass_[c] = std::max(gasMass_[c] - dmG, 0.0);
                alpha_[c] = std::max(alpha * (1.0 - dFrac), 0.0);
                if (alpha_[c] > 1.0) alpha_[c] = 1.0;
            }
        }
    }
}

void TwoFluidPipe::acousticsStepLinear(double dt)
{
    const TwoFluidAcoustics& ac = cfg_.acoustics;

    // per-cell wave speed and inertia. Default twoPhase path: Wood's
    // homogeneous-mixture sound speed (A. B. Wood, "A Textbook of Sound",
    // 1930; the standard uniform-equilibrium compressibility rule),
    //   1 / (rho_m a^2) = alphaL / (rhoL aL^2) + alphaG / (rhoG aG^2),
    // with aG^2 = gasR T the EOS-exact gas derivative and rho_m the cell's
    // mixture density (the acoustic rows themselves carry rho_m as inertia,
    // not rhoG). aL is the DECLARED liquid sound speed; absent one the liquid
    // is taken incompressible (aL -> inf, zero compliance) - the kernel
    // invents no liquid EOS. A pure-gas cell therefore gives exactly
    // sqrt(gasR T), so an all-gas line keeps the original EOS wave speed.
    // Applicability boundary: Wood assumes uniform PRESSURE equilibrium - both
    // phases compress under the same dp with no interphase mass/heat exchange
    // and no slip, so it prices the mixture's effective bulk modulus; it is
    // the right wave speed for a bubbly/dispersed homogeneous mixture and it
    // degenerates correctly (alphaG -> 0 gives aL, alphaL -> 0 gives aG).
    // The legacy pure-gas-everywhere path is still selectable as aModel eos;
    // aModel wood is the same mixture law but requires a declared aL; a
    // declared soundSpeed replaces any model wholesale.
    // 5.484 (REALAC): with composition eos pengRobinson the gas term aG^2 is
    // the PR isothermal derivative dp/drho at the cell's gas inventory density
    // (acousticGasSpeed2) and the liquid compliance reads the flash liquid
    // density (compositionLiquidDensity), the same prices the mean state uses;
    // with the real-gas closure off both are the declared gasR T / rhoL bit
    // for bit, so every existing acoustic deck is unchanged.
    std::vector<double> a2(n_), rho(n_);
    double aMax = 0.0, dxMin = 1e300;
    for (int i = 0; i < n_; ++i)
    {
        double a;
        if (ac.soundSpeed > 0) a = ac.soundSpeed;
        else if (ac.aModel == "wood")
        {
            const double gasShare = 1.0 - alpha_[i];
            const double aG2 = acousticGasSpeed2(i);
            const double rhoG = cellGasDensity(i);
            const double rhoL = compositionLiquidDensity(i);
            // the compliance sum; the degenerate single-phase cells
            // drop the vanishing phase's term by its alpha weight
            const double compliance
                = alpha_[i] / (rhoL * ac.liquidSoundSpeed
                               * ac.liquidSoundSpeed)
                + (gasShare > 0 ? gasShare / (rhoG * aG2) : 0.0);
            a = std::sqrt(1.0 / (compliance * mixtureRhoCell(i)));
        }
        else if (ac.aModel == "twoPhase")
        {
            // Same Wood compliance, but the liquid speed is optional: absent
            // a declaration the liquid is incompressible (zero compliance),
            // which needs no property table. Pure gas then degenerates to the
            // EOS derivative exactly; two-phase cells get the mixture speed a
            // depressurization wave actually rides, not the pure-gas speed.
            const double gasShare = 1.0 - alpha_[i];
            const double aG2 = acousticGasSpeed2(i);
            const double rhoG = cellGasDensity(i);
            if (!(gasShare > 0))
            {
                // liquid-only cell: the incompressible limit has no finite
                // speed, so the declared aL is the only honest answer
                if (!(ac.liquidSoundSpeed > 0))
                    cfFatal("twoFluid: acoustics twoPhase reached a"
                            " liquid-only cell (alpha = 1): declare"
                            " liquidSoundSpeed for a finite liquid wave"
                            " speed");
                a = ac.liquidSoundSpeed;
            }
            else
            {
                const double rhoL = compositionLiquidDensity(i);
                const double liquidCompliance = ac.liquidSoundSpeed > 0
                    ? alpha_[i] / (rhoL * ac.liquidSoundSpeed
                                   * ac.liquidSoundSpeed)
                    : 0.0;
                const double compliance = liquidCompliance + gasShare / (rhoG * aG2);
                a = std::sqrt(1.0 / (compliance * mixtureRhoCell(i)));
            }
        }
        else a = std::sqrt(acousticGasSpeed2(i)); // eos legacy
        a2[i] = a * a;
        rho[i] = mixtureRhoCell(i);
        if (a > aMax) aMax = a;
        if (dxs_[i] < dxMin) dxMin = dxs_[i];
    }

    std::vector<double> uNew(n_ + 1, 0.0);
    std::vector<double> pNew(n_, 0.0);

    // 5.565 (PHASEVOL): the wall phase-change volumetric source qV [1/s] of
    // the linear acoustic continuity equation. Boiling (gam > 0) moves mass
    // gam/dx per mixture volume from liquid to vapour, adding net volume
    // (1/rhoG - 1/rhoL) gam/dx; the pressure source is rho a^2 qV [Pa/s].
    const bool phaseVolSrc
        = cfg_.thermalOn && cfg_.thermal.phaseThermalOn
          && cfg_.thermal.phaseThermalVolumeSource
          && static_cast<int>(phaseGain_.size()) == n_;
    std::vector<double> srcP(n_, 0.0);
    if (phaseVolSrc)
    {
        for (int i = 0; i < n_; ++i)
        {
            const double gam = phaseGain_[i];
            if (gam == 0.0) continue;
            const double rhoG = cellGasDensity(i);
            const double rhoL = compositionLiquidDensity(i);
            if (!(rhoG > 0.0) || !(rhoL > 0.0)) continue;
            srcP[i] = rho[i] * a2[i] * (gam / dxs_[i])
                    * (1.0 / rhoG - 1.0 / rhoL);
        }
    }

    if (ac.implicitTime)
    {
        // 5.432 (T34): implicit-in-time acoustic pressure. One step of the
        // linear acoustic system (du/dt = -E0 p, dp/dt = -F0 u, E0/F0 the
        // staggered gradient/divergence with the SAME cell/face stencils the
        // explicit leapfrog below uses) taken with the implicit midpoint rule.
        // It is a symplectic (energy-preserving for the linear system) and
        // unconditionally STABLE update: eliminating u gives the SPD tridiagonal
        // Helmholtz (I + q K) p_new = (I - q K) p_old - dt F0 u_old, with
        // (K p)_i = ccoef_i [ H_i (p_i - p_{i-1}) + H_{i+1} (p_i - p_{i+1}) ]
        // (q absorbed into ccoef/H). q K is positive semidefinite and the
        // matrix is strictly diagonally dominant with unit-based diagonal, so
        // a Thomas sweep needs no pivoting and no CFL cap: H (the half-dt face
        // momentum coefficient) collapses exactly as the explicit stencil below
        // does -- wall face H = 0 (u' fixed at 0), vent face uses the half
        // control volume with the outside pressure perturbation at 0.
        std::vector<double> H(n_ + 1, 0.0); // (dt/2)/(rho_f dx_f) per face
        for (int j = 1; j < n_; ++j)
        {
            const double rf = 0.5 * (rho[j - 1] + rho[j]);
            const double df = 0.5 * (dxs_[j - 1] + dxs_[j]);
            H[j] = 0.5 * dt / (rf * df);
        }
        if (ac.sealedCavity)
        {
            // 5.454 (J6): openEnd none - both faces are hard walls, so neither
            // gets the half-control-volume vent coefficient (the matrix keeps
            // its strictly dominant unit diagonal: it is I + K, K positive
            // semi-definite, so the Neumann cavity is still invertible)
        }
        else if (ac.openAtInlet)
            H[0] = 0.5 * dt / (rho[0] * 0.5 * dxs_[0]);      // inlet vents
        else
            H[n_] = 0.5 * dt / (rho[n_ - 1] * 0.5 * dxs_[n_ - 1]); // outlet vents
        std::vector<double> lo(n_, 0.0), di(n_, 0.0), up(n_, 0.0), rhs(n_, 0.0);
        for (int i = 0; i < n_; ++i)
        {
            const double ccoef = rho[i] * a2[i] * 0.5 * dt / dxs_[i];
            const double aL = ccoef * H[i];
            const double aR = ccoef * H[i + 1];
            const double pL = i > 0 ? pA_[i - 1] : 0.0;   // vent ghost p' = 0
            const double pR = i < n_ - 1 ? pA_[i + 1] : 0.0;
            di[i] = 1.0 + aL + aR;
            lo[i] = -aL;   // (I + K) off-diagonal entries are NEGATIVE
            up[i] = -aR;   // (K p)_i = (aL+aR) p_i - aL p_{i-1} - aR p_{i+1}
            // (I - qK) p_old |_i - dt F0 u_old |_i  (dt F0 = 2 ccoef div)
            rhs[i] = pA_[i] - (aL * (pA_[i] - pL) + aR * (pA_[i] - pR))
                   - 2.0 * ccoef * (uA_[i + 1] - uA_[i]);
            if (phaseVolSrc) rhs[i] += dt * srcP[i];
        }
        // Thomas sweep (diag-dominant SPD, no pivoting needed).
        std::vector<double> cp(n_, 0.0), dp(n_, 0.0);
        cp[0] = up[0] / di[0];
        dp[0] = rhs[0] / di[0];
        for (int i = 1; i < n_; ++i)
        {
            const double denom = di[i] - lo[i] * cp[i - 1];
            cp[i] = up[i] / denom;
            dp[i] = (rhs[i] - lo[i] * dp[i - 1]) / denom;
        }
        pNew[n_ - 1] = dp[n_ - 1];
        for (int i = n_ - 2; i >= 0; --i)
            pNew[i] = dp[i] - cp[i] * pNew[i + 1];
        // face velocities on the midpoint (p_new + p_old) gradient
        for (int j = 1; j < n_; ++j)
        {
            const double pbar = (pNew[j] + pA_[j]) - (pNew[j - 1] + pA_[j - 1]);
            uNew[j] = uA_[j] - H[j] * pbar;
        }
        const double pbar0 = (pNew[0] + pA_[0]) - 0.0; // ghost vent p' = 0
        const double pbarN = 0.0 - (pNew[n_ - 1] + pA_[n_ - 1]);
        if (ac.sealedCavity)
        {
            uNew[0] = 0.0; // 5.454: both ends hard walls
            uNew[n_] = 0.0;
        }
        else if (ac.openAtInlet)
        {
            uNew[0] = uA_[0] - H[0] * pbar0;
            uNew[n_] = 0.0; // outlet hard wall
        }
        else
        {
            uNew[0] = 0.0;  // inlet hard wall
            uNew[n_] = uA_[n_] - H[n_] * pbarN;
        }
    }
    else
    {
        // explicit staggered leapfrog (5.183): the acoustic CFL bound is
        // explicit and loud - a violation is a refusal, not a silent wobble.
        const double cflNow = aMax * dt / dxMin;
        if (cflNow > ac.cfl)
        {
            std::ostringstream os;
            os << std::setprecision(6) << cflNow;
            cfFatal("twoFluid: acoustic CFL violated - a_max dt / dx_min = "
                    + os.str() + " exceeds the declared bound "
                    + std::to_string(ac.cfl) + " - reduce dt");
        }
        // interior faces: centred momentum over the two half cells
        for (int j = 1; j < n_; ++j)
        {
            const double rf = 0.5 * (rho[j - 1] + rho[j]);
            const double df = 0.5 * (dxs_[j - 1] + dxs_[j]);
            uNew[j] = uA_[j] - dt * (pA_[j] - pA_[j - 1]) / (rf * df);
        }
        if (ac.sealedCavity)
        {
            // 5.454 (J6): openEnd none - the cavity keeps both ends pinned
            uNew[0] = 0.0;
            uNew[n_] = 0.0;
        }
        else if (ac.openAtInlet)
        {
            // inlet vents: ghost p' = 0 left of face 0 (half control volume)
            uNew[0] = uA_[0]
                    - dt * (0.0 - pA_[0]) / (rho[0] * 0.5 * dxs_[0]);
            uNew[n_] = 0.0; // outlet end is the hard wall
        }
        else
        {
            // outlet vents: ghost p' = 0 right of face n (half control volume)
            uNew[n_] = uA_[n_]
                    - dt * (0.0 - pA_[n_ - 1]) / (rho[n_ - 1] * 0.5 * dxs_[n_ - 1]);
            uNew[0] = 0.0; // inlet end is the hard wall
        }
        // cell pressures on the NEW face velocities (the symplectic pairing)
        for (int i = 0; i < n_; ++i)
        {
            pNew[i] = pA_[i]
                    - rho[i] * a2[i] * dt / dxs_[i] * (uNew[i + 1] - uNew[i]);
            if (phaseVolSrc) pNew[i] += dt * srcP[i];
        }
    }
    uA_.swap(uNew);
    pA_.swap(pNew);
}

// 5.454 (J6): take the per-cell barotropic anchor from the mean state and seed
// the acoustic density from the declared initialGauge. The closure and its
// consistency with the linear arm's Wood speed are derived in TwoFluidAcousticBaro
// (TwoFluid.h); nothing here invents a property - every constant is read off the
// cell's own mean alpha, its own gas mass (through cellPressure/mixtureRhoCell),
// the declared gasR and the DECLARED liquid sound speed (absent: an
// incompressible liquid, zero compliance, exactly as the linear arm assumes).
void TwoFluidPipe::seedAcousticBaro()
{
    const TwoFluidAcoustics& ac = cfg_.acoustics;
    const std::vector<double> pMean = cellPressure();
    acBaro_.assign(n_, TwoFluidAcousticBaro());
    rhoA_.assign(n_, 0.0);
    pTA_.assign(n_, 0.0);
    aA_.assign(n_, 0.0);
    std::vector<double> uCell(n_, 0.0);
    const bool traveling = ac.pulseMode == "traveling";
    const bool ventIn = ac.openAtInlet && !ac.sealedCavity;
    const bool ventOut = !ac.openAtInlet && !ac.sealedCavity;
    double xc = 0.0; // cell-centre arc position, accumulated from the sections
    for (int i = 0; i < n_; ++i)
    {
        const double aG2 = cfg_.fluid.gasR * sectionTemperature(i);
        const double pbar = pMean[i];
        const double rhoBar = mixtureRhoCell(i);
        if (!(pbar > 0.0) || !(rhoBar > 0.0))
            cfFatal("twoFluid: acoustics nonlinear needs a positive cell"
                    " pressure and mixture density to anchor the barotropic"
                    " law on (section " + std::to_string(i) + ") - a"
                    " liquid-only cell has no EOS pressure");
        TwoFluidAcousticBaro b;
        b.pbar = pbar;
        b.rho0 = rhoBar;
        if (ac.aModel == "eos")
        {
            // the legacy pure-gas-everywhere path: p = gasR T rho on every
            // cell, the density law linear, the only nonlinearity left being
            // the advective transport (which the linear arm drops wholesale)
            b.C1 = 0.0;
            b.C2 = aG2;
        }
        else
        {
            const double rl = liquidRhoCell(i);
            const double x = alpha_[i] * rl / rhoBar; // LIQUID mass fraction
            b.C2 = (1.0 - x) * aG2;                   // = alphaG pbar / rhoBar
            if (ac.liquidSoundSpeed > 0.0)
                b.C1 = x / (rl * rl * ac.liquidSoundSpeed
                            * ac.liquidSoundSpeed);
        }
        if (!(b.C1 > 0.0 || b.C2 > 0.0))
            cfFatal("twoFluid: acoustics nonlinear reached a cell with no"
                    " compliance (alpha = 1 with no liquidSoundSpeed): declare"
                    " liquidSoundSpeed for a finite liquid wave speed");
        b.E = 1.0 / rhoBar + b.C1 * pbar - b.C2 / pbar;
        b.a0 = std::sqrt(1.0
                         / (rhoBar * rhoBar * (b.C1 + b.C2 / (pbar * pbar))));
        acBaro_[i] = b;
        // the starting ABSOLUTE pressure: the uniform declared overpressure
        // (5.183 behaviour, and what every existing deck declares), or the
        // Gaussian of pulseWidth - a uniform perturbation of a static line is an
        // equilibrium of the nonlinear system, so the profile is what gives the
        // finite-amplitude arm a wave to run at all
        double p0 = pbar + ac.initialGauge;
        if (ac.pulseWidth > 0.0)
        {
            const double sig = ac.pulseWidth * length_;
            const double q = (xc + 0.5 * dxs_[i] - ac.pulseCentre * length_)
                           / sig;
            p0 = pbar + ac.initialGauge * std::exp(-q * q);
        }
        // a state the closure cannot price: the parcel would sit at or below
        // vacuum. Loud refusal at the seed, not a clamped profile.
        if (!(p0 > 0.0))
            cfFatal("twoFluid: acoustics nonlinear cannot price the starting"
                    " state of section " + std::to_string(i) + " - the"
                    " perturbation is deeper than the cell's absolute"
                    " pressure (" + std::to_string(pbar) + " Pa), so the"
                    " parcel would sit at or below vacuum; reduce the"
                    " amplitude");
        // v(p) = E - C1 p + C2 / p, inverted for the seed density
        rhoA_[i] = 1.0 / (b.E - b.C1 * p0 + b.C2 / p0);
        // and priced back to the report pair so the t = 0 frame is complete
        pTA_[i] = p0;
        aA_[i] = std::sqrt(p0 * p0
                           / (rhoA_[i] * rhoA_[i]
                              * (b.C1 * p0 * p0 + b.C2)));
        if (traveling)
            uCell[i] = std::sqrt(b.C2) * std::log(p0 / pbar);
        xc += dxs_[i];
    }
    pA_.assign(n_, ac.initialGauge);
    uA_.assign(n_ + 1, 0.0);
    // the reported perturbation rides the profile the arm actually started on
    // (uniform when pulseWidth is undeclared, so the 5.183 seed is unchanged)
    for (int i = 0; i < n_; ++i) pA_[i] = pTA_[i] - pMean[i];
    if (traveling)
    {
        // the right-going simple wave of the SAME law: rho c = p/sqrt(C2), so
        // int dp/(rho c) = sqrt(C2) ln(p/pbar) - seeded on the faces as the mean
        // of the two adjacent cells, and pinned to 0 on a hard wall (the wall
        // condition, which the profile respects because it is away from it)
        for (int j = 1; j < n_; ++j)
            uA_[j] = 0.5 * (uCell[j - 1] + uCell[j]);
        if (!ventIn) uA_[0] = 0.0; else uA_[0] = uCell[0];
        if (!ventOut) uA_[n_] = 0.0; else uA_[n_] = uCell[n_ - 1];
    }
}

// 5.454 (J6): one finite-amplitude acoustic step on the staggered template the
// linear arm uses (faces carry velocity, cells carry the thermodynamic state;
// the u rows go first on the current p, the cell rows then on the NEW u - the
// same symplectic pairing, now applied to the mass instead of the perturbation
// pressure). The system solved is the barotropic isentropic 1D set
//   du/dt = -(1/rho_f) dp/dx - u du/dx
//   drho/dt = -d(rho u)/dx,  p = P(rho) from the cell's anchored law
// which is what "finite amplitude" means here: the wave speed and the inertia
// are the LIVE ones, and the transport is advected by the wave itself, so a
// compression outruns a rarefaction and the front steepens. The mass rows are
// written in conservative flux form with an upwind density, so on a closed
// cavity (openEnd none) the arc-integral of rho is invariant to round-off -
// the linear layer, which integrates a perturbation, has no such invariant.
// Stability is explicit and loud, checked on the LIVE speeds: nonlinear +
// implicit is refused at parse time rather than downgraded here.
void TwoFluidPipe::acousticsStepNonlinear(double dt)
{
    const TwoFluidAcoustics& ac = cfg_.acoustics;
    const int n = n_;
    if (acBaro_.empty()) seedAcousticBaro();

    // p = P(rho) and c^2 = dp/drho, in closed form (the quadratic in p); the
    // two roots are picked numerically stably so a deep rarefaction does not
    // cancel: for D < 0 the large root is 2 C2 / (sqrt(disc) - D).
    auto price = [this, n](const std::vector<double>& r)
    {
        for (int i = 0; i < n; ++i)
        {
            const TwoFluidAcousticBaro& b = acBaro_[i];
            const double D = b.E - 1.0 / r[i];
            double p;
            if (b.C1 > 0.0)
            {
                const double disc = std::sqrt(D * D + 4.0 * b.C1 * b.C2);
                // the two forms of the same positive root, chosen so a deep
                // rarefaction (D large negative) never cancels
                p = D >= 0.0 ? 0.5 * (D + disc) / b.C1
                             : 2.0 * b.C2 / (disc - D);
            }
            else
            {
                // p = C2 / (1/rho - E): the parcel is at or past the volume it
                // would occupy with no gas left at all
                if (!(D < 0.0))
                    cfFatal("twoFluid: acoustics nonlinear compressed section "
                            + std::to_string(i) + " past the gas-free limit"
                            " (the parcel's gas volume vanished) - reduce the"
                            " amplitude or the step");
                p = -b.C2 / D;
            }
            if (!(p > 0.0))
                cfFatal("twoFluid: acoustics nonlinear rarefied section "
                        + std::to_string(i) + " to a non-positive absolute"
                          " pressure (vacuum) - the arm refuses instead of"
                          " clamping; reduce initialGauge or the step");
            pTA_[i] = p;
            aA_[i] = std::sqrt(p * p
                               / (r[i] * r[i] * (b.C1 * p * p + b.C2)));
        }
    };
    price(rhoA_);

    // the CFL bound is the same declared number the explicit linear arm uses,
    // now evaluated on the live speeds (a crest may run well above the anchor a)
    double aMax = 0.0, dxMin = 1e300;
    for (int i = 0; i < n; ++i)
    {
        if (aA_[i] > aMax) aMax = aA_[i];
        if (dxs_[i] < dxMin) dxMin = dxs_[i];
    }
    const double cflNow = aMax * dt / dxMin;
    if (cflNow > ac.cfl)
    {
        std::ostringstream os;
        os << std::setprecision(6) << cflNow;
        cfFatal("twoFluid: nonlinear acoustic CFL violated - a_max dt /"
                " dx_min = " + os.str() + " exceeds the declared bound "
                + std::to_string(ac.cfl) + " - reduce dt");
    }

    const bool ventIn = ac.openAtInlet && !ac.sealedCavity;
    const bool ventOut = !ac.openAtInlet && !ac.sealedCavity;

    // ---- u rows on the interior faces (both neighbour faces exist) ----
    std::vector<double> uNew(n + 1, 0.0);
    for (int j = 1; j < n; ++j)
    {
        const double rf = 0.5 * (rhoA_[j - 1] + rhoA_[j]);
        const double df = 0.5 * (dxs_[j - 1] + dxs_[j]);
        double dudt = -(pTA_[j] - pTA_[j - 1]) / (rf * df);
        // centred advection over the face-to-face distance X_{j+1} - X_{j-1}
        dudt -= uA_[j] * (uA_[j + 1] - uA_[j - 1])
              / (dxs_[j - 1] + dxs_[j]);
        uNew[j] = uA_[j] + dt * dudt;
    }
    // ---- the end faces ----
    // A hard wall pins u' = 0 (no flux, nothing to advect). The release face
    // updates on the HALF control volume against the anchor state outside
    // (p_ghost = pbar, i.e. p' = 0 - the same pressure-release condition the
    // linear arm imposes), with the advection taken upwind: inflow comes from
    // an ambient at rest, outflow is fed by the interior face.
    if (ventIn)
    {
        const double rg = 0.5 * (acBaro_[0].rho0 + rhoA_[0]);
        double dudt = -(acBaro_[0].pbar - pTA_[0]) / (rg * 0.5 * dxs_[0]);
        dudt -= uA_[0] * (uA_[0] > 0.0 ? uA_[0] : uA_[0] - uA_[1]) / dxs_[0];
        uNew[0] = uA_[0] + dt * dudt;
    }
    if (ventOut)
    {
        const double rg = 0.5 * (acBaro_[n - 1].rho0 + rhoA_[n - 1]);
        double dudt
            = -(acBaro_[n - 1].pbar - pTA_[n - 1]) / (rg * 0.5 * dxs_[n - 1]);
        dudt -= uA_[n] * (uA_[n] > 0.0 ? uA_[n] - uA_[n - 1] : uA_[n])
              / dxs_[n - 1];
        uNew[n] = uA_[n] + dt * dudt;
    }

    // ---- cell mass rows: conservative, upwind density ----
    std::vector<double> mf(n + 1, 0.0);
    for (int j = 1; j < n; ++j)
        mf[j] = uNew[j] * (uNew[j] > 0.0 ? rhoA_[j - 1] : rhoA_[j]);
    mf[0] = ventIn
                ? uNew[0] * (uNew[0] > 0.0 ? acBaro_[0].rho0 : rhoA_[0]) : 0.0;
    mf[n] = ventOut
                ? uNew[n] * (uNew[n] > 0.0 ? rhoA_[n - 1] : acBaro_[n - 1].rho0)
                : 0.0;
    std::vector<double> rhoNew(n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        rhoNew[i] = rhoA_[i] - dt / dxs_[i] * (mf[i + 1] - mf[i]);
        if (!(rhoNew[i] > 0.0))
            cfFatal("twoFluid: acoustics nonlinear emptied section "
                    + std::to_string(i) + " (a non-positive acoustic density)"
                      " - reduce the amplitude or the step");
    }
    rhoA_.swap(rhoNew);
    price(rhoA_);

    // pA keeps its meaning for the reader: the perturbation off the MEAN state
    // the step left behind (identical to the anchor baseline while the mean is
    // static, which is the regime this layer is for).
    const std::vector<double> pMean = cellPressure();
    for (int i = 0; i < n; ++i) pA_[i] = pTA_[i] - pMean[i];
    uA_.swap(uNew);
}


// 5.524 (J6i): implicit-midpoint step of the finite-amplitude barotropic
// acoustics. The explicit arm of 5.454 is a symplectic Euler (u on old p, rho
// on new u) and refuses any dt whose LIVE wave speed violates the CFL bound.
// Here the same staggered semi-discrete system
//   du/dt = -(p_j - p_{j-1})/(rho_f df) - u_j (u_{j+1}-u_{j-1})/(dx_{j-1}+dx_j)
//   drho/dt = -(mf_{j+1} - mf_j)/dx,   mf_j = u_j rho_up,   p = P(rho)
// is advanced by the implicit midpoint rule X_new = X_old + dt R(0.5(X_old+X_new))
// with P and the inertia priced at the midpoint. The unknowns are interleaved
// per block [u_j, rho_j] (last block [u_n, 0]); every face momentum row
// couples to blocks j-1, j, j+1 and every cell mass row to blocks i-1, i, i+1,
// so the exact Jacobian is block tridiagonal with 2x2 blocks and freezes the
// upwind branches at the iterate (piecewise-smooth boundaries only). A damped
// Newton solves it with an Armijo line search on the scaled residual; there is
// no CFL cap. On a closed cavity the conservative mass rows keep the arc
// integral of rho invariant to round-off, exactly as the explicit arm does.
void TwoFluidPipe::acousticsStepNonlinearImplicit(double dt)
{
    const TwoFluidAcoustics& ac = cfg_.acoustics;
    const int n = n_;
    if (acBaro_.empty()) seedAcousticBaro();
    const bool ventIn = ac.openAtInlet && !ac.sealedCavity;
    const bool ventOut = !ac.openAtInlet && !ac.sealedCavity;

    // barotropic price of a density: p and c^2 = dp/drho, without touching the
    // report arrays (the midpoint state is a trial quantity, not a committed
    // state). Same closed-form roots as the explicit arm's price lambda.
    auto priceCell = [this](int i, double r, double& p, double& c2) -> bool
    {
        const TwoFluidAcousticBaro& b = acBaro_[i];
        if (!(r > 0.0)) return false;
        const double D = b.E - 1.0 / r;
        if (b.C1 > 0.0)
        {
            const double disc = std::sqrt(D * D + 4.0 * b.C1 * b.C2);
            p = D >= 0.0 ? 0.5 * (D + disc) / b.C1
                         : 2.0 * b.C2 / (disc - D);
        }
        else
        {
            if (!(D < 0.0)) return false;
            p = -b.C2 / D;
        }
        if (!(p > 0.0)) return false;
        c2 = p * p / (r * r * (b.C1 * p * p + b.C2));
        return c2 > 0.0 && std::isfinite(c2);
    };

    // interleaved unknowns: block j = (u face j, rho cell j); block n's second
    // slot is a pinned dummy (the last face has no cell)
    std::vector<double> X(2 * (n + 1), 0.0);
    for (int j = 0; j <= n; ++j) X[2 * j + 0] = uA_[j];
    for (int i = 0; i < n; ++i) X[2 * i + 1] = rhoA_[i];

    std::vector<double> um(n + 1), rm(n), pm(n), c2m(n);

    auto assemble = [&](const std::vector<double>& Xv,
                        std::vector<double>& H,
                        BlockTridiagonal* Jp) -> bool
    {
        H.assign(2 * (n + 1), 0.0);
        if (Jp) Jp->setZero();
        for (int j = 0; j <= n; ++j)
            um[j] = 0.5 * (uA_[j] + Xv[2 * j + 0]);
        for (int i = 0; i < n; ++i)
        {
            rm[i] = 0.5 * (rhoA_[i] + Xv[2 * i + 1]);
            if (!priceCell(i, rm[i], pm[i], c2m[i])) return false;
        }
        auto add = [&](int rb, int rc, int cb, int cc, double v)
        {
            if (!Jp || v == 0.0) return;
            if (cb == rb) Jp->D(rb, rc, cc) += v;
            else if (cb == rb - 1) Jp->L(rb, rc, cc) += v;
            else if (cb == rb + 1) Jp->U(rb, rc, cc) += v;
            else cfFatal("twoFluid: acoustics nonlinear implicit Jacobian "
                         "stencil out of range");
        };

        // ---- momentum rows: face j owns row (2j + 0) ----
        for (int j = 0; j <= n; ++j)
        {
            const int row = 2 * j;
            if ((j == 0 && !ventIn) || (j == n && !ventOut))
            {
                // hard wall: u_new = 0 (the old face velocity is 0 too)
                H[row] = Xv[row];
                add(j, 0, j, 0, 1.0);
                continue;
            }
            if (j == 0)
            {
                // vent inlet: pressure release on the half control volume
                // against the anchor ghost, upwind advection as 5.454
                const double rg = 0.5 * (acBaro_[0].rho0 + rm[0]);
                const double B = 1.0 / (rg * 0.5 * dxs_[0]);
                const double pbar = acBaro_[0].pbar;
                const double press = -(pbar - pm[0]) * B;
                const double u0 = um[0], u1 = um[1];
                const bool pos = u0 > 0.0;
                const double adv = pos ? u0 * u0 / dxs_[0]
                                       : u0 * (u0 - u1) / dxs_[0];
                const double f = press - adv;
                H[row] = Xv[row] - uA_[0] - dt * f;
                add(j, 0, j, 0, 1.0);
                const double dfdu0 = -(pos ? 2.0 * u0 / dxs_[0]
                                           : (2.0 * u0 - u1) / dxs_[0]);
                const double dfdu1 = pos ? 0.0 : u0 / dxs_[0];
                const double dfdr0 = B * c2m[0]
                                   + (pbar - pm[0]) * 0.5 * B / rg;
                add(j, 0, j, 0, -dt * 0.5 * dfdu0);
                add(j, 0, j + 1, 0, -dt * 0.5 * dfdu1);
                add(j, 0, j, 1, -dt * 0.5 * dfdr0);
                continue;
            }
            if (j == n)
            {
                // vent outlet: symmetric (ghost anchor on the right)
                const double rg = 0.5 * (acBaro_[n - 1].rho0 + rm[n - 1]);
                const double B = 1.0 / (rg * 0.5 * dxs_[n - 1]);
                const double pbar = acBaro_[n - 1].pbar;
                const double press = -(pbar - pm[n - 1]) * B;
                const double un = um[n], up = um[n - 1];
                const bool pos = un > 0.0;
                const double adv = pos ? un * (un - up) / dxs_[n - 1]
                                       : un * un / dxs_[n - 1];
                const double f = press - adv;
                H[row] = Xv[row] - uA_[n] - dt * f;
                add(j, 0, j, 0, 1.0);
                const double dfdun = -(pos ? (2.0 * un - up) / dxs_[n - 1]
                                           : 2.0 * un / dxs_[n - 1]);
                const double dfdup = pos ? un / dxs_[n - 1] : 0.0;
                const double dfdr = B * c2m[n - 1]
                                  + (pbar - pm[n - 1]) * 0.5 * B / rg;
                add(j, 0, j, 0, -dt * 0.5 * dfdun);
                add(j, 0, j - 1, 0, -dt * 0.5 * dfdup);
                add(j, 0, j - 1, 1, -dt * 0.5 * dfdr);
                continue;
            }
            // interior face: centred pressure gradient on the midpoint
            // density and centred advection over the face-to-face distance
            const double dxsum = dxs_[j - 1] + dxs_[j];
            const double rf = 0.5 * (rm[j - 1] + rm[j]);
            const double df = 0.5 * dxsum;
            const double diff = pm[j] - pm[j - 1];
            const double press = -diff / (rf * df);
            const double adv = um[j] * (um[j + 1] - um[j - 1]) / dxsum;
            const double f = press - adv;
            H[row] = Xv[row] - uA_[j] - dt * f;
            add(j, 0, j, 0, 1.0);
            const double dfdumS = -(um[j + 1] - um[j - 1]) / dxsum;
            const double dfdumR = -um[j] / dxsum;
            const double dfdumL = um[j] / dxsum;
            add(j, 0, j, 0, -dt * 0.5 * dfdumS);
            add(j, 0, j + 1, 0, -dt * 0.5 * dfdumR);
            add(j, 0, j - 1, 0, -dt * 0.5 * dfdumL);
            const double dfdrmL = c2m[j - 1] / (rf * df)
                                + diff / (rf * rf * df) * 0.5;
            const double dfdrmR = -c2m[j] / (rf * df)
                                + diff / (rf * rf * df) * 0.5;
            add(j, 0, j - 1, 1, -dt * 0.5 * dfdrmL);
            add(j, 0, j, 1, -dt * 0.5 * dfdrmR);
        }

        // ---- mass rows: cell i owns row (2i + 1) ----
        // face mass flux and its derivatives w.r.t. um_j and the upwind rm
        // (rcell < 0 means the density is a fixed anchor/wall -> no column)
        auto massFlux = [&](int j, double& mf, double& dud, double& dr,
                            int& rcell)
        {
            if (j == 0)
            {
                if (!ventIn) { mf = 0.0; dud = 0.0; dr = 0.0; rcell = -2;
                               return; }
                const double u = um[0];
                if (u > 0.0)
                {
                    mf = u * acBaro_[0].rho0;
                    dud = acBaro_[0].rho0;
                    dr = 0.0;
                    rcell = -1;
                }
                else
                {
                    mf = u * rm[0];
                    dud = rm[0];
                    dr = u;
                    rcell = 0;
                }
            }
            else if (j == n)
            {
                if (!ventOut) { mf = 0.0; dud = 0.0; dr = 0.0; rcell = -2;
                                return; }
                const double u = um[n];
                if (u > 0.0)
                {
                    mf = u * rm[n - 1];
                    dud = rm[n - 1];
                    dr = u;
                    rcell = n - 1;
                }
                else
                {
                    mf = u * acBaro_[n - 1].rho0;
                    dud = acBaro_[n - 1].rho0;
                    dr = 0.0;
                    rcell = -1;
                }
            }
            else
            {
                const double u = um[j];
                if (u > 0.0)
                {
                    mf = u * rm[j - 1];
                    dud = rm[j - 1];
                    dr = u;
                    rcell = j - 1;
                }
                else
                {
                    mf = u * rm[j];
                    dud = rm[j];
                    dr = u;
                    rcell = j;
                }
            }
        };
        for (int i = 0; i < n; ++i)
        {
            double mfL, dudL, drL, mfR, dudR, drR;
            int rcL = -2, rcR = -2;
            massFlux(i, mfL, dudL, drL, rcL);
            massFlux(i + 1, mfR, dudR, drR, rcR);
            const double coeff = dt / dxs_[i];
            const int row = 2 * i + 1;
            H[row] = Xv[row] - rhoA_[i] + coeff * (mfR - mfL);
            add(i, 1, i, 1, 1.0);
            add(i, 1, i + 1, 0, coeff * 0.5 * dudR);
            if (rcR >= 0) add(i, 1, rcR, 1, coeff * 0.5 * drR);
            add(i, 1, i, 0, -coeff * 0.5 * dudL);
            if (rcL >= 0) add(i, 1, rcL, 1, -coeff * 0.5 * drL);
        }
        // pinned dummy slot of the last block
        H[2 * n + 1] = Xv[2 * n + 1];
        add(n, 1, n, 1, 1.0);
        return true;
    };

    double su = 1.0, sr = 1.0;
    for (int j = 0; j <= n; ++j) su = std::max(su, std::abs(uA_[j]));
    for (int i = 0; i < n; ++i) sr = std::max(sr, std::abs(rhoA_[i]));
    auto normH = [&](const std::vector<double>& Hv) -> double
    {
        double v = 0.0;
        for (int i = 0; i < n; ++i)
        {
            v = std::max(v, std::abs(Hv[2 * i + 0]) / su);
            v = std::max(v, std::abs(Hv[2 * i + 1]) / sr);
        }
        v = std::max(v, std::abs(Hv[2 * n + 0]) / su);
        v = std::max(v, std::abs(Hv[2 * n + 1]) / sr);
        return v;
    };

    BlockTridiagonal J(n + 1, 2);
    std::vector<double> H, Ht, negH(2 * (n + 1)), dX;
    const double tol = 1e-12;
    const int maxIter = 30;
    bool ok = false;
    for (int it = 0; it < maxIter; ++it)
    {
        if (!assemble(X, H, &J))
            cfFatal("twoFluid: acoustics nonlinear implicit midpoint lost a "
                    "priceable state - reduce dt");
        const double phi = normH(H);
        if (phi <= tol) { ok = true; break; }
        for (int k = 0; k < 2 * (n + 1); ++k) negH[k] = -H[k];
        const SolverReport rep = solveBlockTridiagonal(J, negH, dX);
        if (!rep.converged)
            cfFatal("twoFluid: acoustics nonlinear implicit Newton hit a "
                    "singular block - reduce dt");
        double lam = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 12; ++ls)
        {
            std::vector<double> Xt(2 * (n + 1));
            for (int k = 0; k < 2 * (n + 1); ++k)
                Xt[k] = X[k] + lam * dX[k];
            if (assemble(Xt, Ht, nullptr)
                && (normH(Ht) <= (1.0 - 1e-4 * lam) * phi
                    || normH(Ht) <= tol))
            {
                X.swap(Xt);
                accepted = true;
                break;
            }
            lam *= 0.5;
        }
        if (!accepted)
            cfFatal("twoFluid: acoustics nonlinear implicit Newton line "
                    "search stalled on the midpoint residual - reduce dt");
    }
    if (!ok)
    {
        if (assemble(X, H, nullptr) && normH(H) <= tol) ok = true;
    }
    if (!ok)
        cfFatal("twoFluid: acoustics nonlinear implicit Newton not converged "
                "in " + std::to_string(maxIter) + " iterations - reduce dt");

    // commit the converged state; price the new densities through the same
    // closed-form closure (same refusal messages as the explicit arm)
    std::vector<double> uNew(n + 1, 0.0), rhoNew(n, 0.0);
    for (int j = 0; j <= n; ++j) uNew[j] = X[2 * j + 0];
    if (!ventIn) uNew[0] = 0.0;
    if (!ventOut) uNew[n] = 0.0;
    for (int i = 0; i < n; ++i)
    {
        rhoNew[i] = X[2 * i + 1];
        if (!(rhoNew[i] > 0.0))
            cfFatal("twoFluid: acoustics nonlinear implicit emptied section "
                    + std::to_string(i) + " (a non-positive acoustic density)"
                      " - reduce the amplitude or the step");
        const TwoFluidAcousticBaro& b = acBaro_[i];
        const double D = b.E - 1.0 / rhoNew[i];
        double p;
        if (b.C1 > 0.0)
        {
            const double disc = std::sqrt(D * D + 4.0 * b.C1 * b.C2);
            p = D >= 0.0 ? 0.5 * (D + disc) / b.C1
                         : 2.0 * b.C2 / (disc - D);
        }
        else
        {
            if (!(D < 0.0))
                cfFatal("twoFluid: acoustics nonlinear implicit compressed "
                        "section " + std::to_string(i) + " past the gas-free"
                        " limit (the parcel's gas volume vanished) - reduce"
                        " the amplitude or the step");
            p = -b.C2 / D;
        }
        if (!(p > 0.0))
            cfFatal("twoFluid: acoustics nonlinear implicit rarefied section "
                    + std::to_string(i) + " to a non-positive absolute"
                      " pressure (vacuum) - the arm refuses instead of"
                      " clamping; reduce initialGauge or the step");
        pTA_[i] = p;
        aA_[i] = std::sqrt(p * p
                           / (rhoNew[i] * rhoNew[i]
                              * (b.C1 * p * p + b.C2)));
    }
    const std::vector<double> pMean = cellPressure();
    for (int i = 0; i < n; ++i) pA_[i] = pTA_[i] - pMean[i];
    uA_.swap(uNew);
    rhoA_.swap(rhoNew);
}

namespace
{

TwoFluidBoundary loadTwoFluidBoundary(const Dictionary& d)
{
    TwoFluidBoundary b;
    const std::string type = d.getWord("type");
    if (type == "sealed") b.type = TwoFluidBoundary::Type::sealed;
    else if (type == "phaseRates")
        b.type = TwoFluidBoundary::Type::phaseRates;
    else if (type == "fixedPressure")
        b.type = TwoFluidBoundary::Type::fixedPressure;
    else cfFatal("twoFluid: unknown boundary type '" + type + "'");
    b.vsl = d.getScalarOr("vsl", 0.0);
    b.vsg = d.getScalarOr("vsg", 0.0);
    if (d.has("schedule"))
    {
        const Dictionary& sd = d.getDict("schedule");
        for (const std::string& name : sd.keys())
        {
            const Dictionary& pd = sd.getDict(name);
            TwoFluidSchedulePoint pt;
            pt.t = pd.getScalar("t");
            // missing keys hold the previous rate (the scalar rates
            // before the first point)
            pt.vsl = pd.getScalarOr("vsl", b.vsl);
            pt.vsg = pd.getScalarOr("vsg", b.vsg);
            b.schedule.push_back(pt);
        }
        std::sort(b.schedule.begin(), b.schedule.end(),
                  [](const TwoFluidSchedulePoint& x,
                     const TwoFluidSchedulePoint& y) { return x.t < y.t; });
        for (std::size_t k = 0; k < b.schedule.size(); ++k)
        {
            if (!(b.schedule[k].t > 0))
                cfFatal("twoFluid: schedule points need t > 0 (the scalar"
                        " rates govern at t = 0)");
            if (k && !(b.schedule[k - 1].t < b.schedule[k].t))
                cfFatal("twoFluid: schedule points need distinct times");
        }
    }
    // Increment 5.405 (T5, §11): the named shut-in / start-up primitives on an
    // imposed inlet. The rate schedule here is piecewise CONSTANT (a point
    // takes over and holds, the scalar rates govern before the first point), so
    // a ramped close is the DECLARED staircase of `steps` points -- never an
    // interpolator sneaking a shape in. With no ramp the primitive is exactly
    // the `schedule { stop { t; vsl 0; vsg 0; } }` point the case would have
    // written by hand, which is the anchor the checker grades.
    if (d.has("shutIn") || d.has("startup"))
    {
        if (d.has("schedule"))
            cfFatal("twoFluid: boundary declares both the shutIn/startup"
                    " primitive and a schedule block: one table prices the"
                    " inlet");
        if (b.type != TwoFluidBoundary::Type::phaseRates)
            cfFatal("twoFluid: shutIn/startup price an imposed inlet rate: the"
                    " boundary type must be phaseRates");
        if (d.has("startup"))
        {
            const Dictionary& su = d.getDict("startup");
            const double at = su.getScalar("at");
            if (!(at > 0))
                cfFatal("twoFluid: startup needs at > 0 (the scalar rates"
                        " govern at t = 0)");
            TwoFluidSchedulePoint pt;
            pt.t = at;
            pt.vsl = su.getScalarOr("vsl", b.vsl);
            pt.vsg = su.getScalarOr("vsg", b.vsg);
            b.schedule.push_back(pt);
        }
        if (d.has("shutIn"))
        {
            const Dictionary& si = d.getDict("shutIn");
            const double at = si.getScalar("at");
            const double ramp = si.getScalarOr("ramp", 0.0);
            if (!(at > 0) || !(ramp >= 0) || !std::isfinite(ramp))
                cfFatal("twoFluid: shutIn at is a positive time and ramp a"
                        " non-negative duration");
            const double steps = si.getScalarOr("steps", ramp > 0 ? 10.0 : 1.0);
            const int n = static_cast<int>(steps + 0.5);
            if (!(n >= 1) || std::abs(steps - static_cast<double>(n)) > 1e-9)
                cfFatal("twoFluid: shutIn steps must be a whole number >= 1");
            const double vsl0 = b.vsl, vsg0 = b.vsg;
            for (int j = 1; j <= n; ++j)
            {
                const double f = static_cast<double>(j) / static_cast<double>(n);
                TwoFluidSchedulePoint pt;
                pt.t = at + ramp * f;
                pt.vsl = vsl0 * (1.0 - f);
                pt.vsg = vsg0 * (1.0 - f);
                b.schedule.push_back(pt);
            }
        }
        std::sort(b.schedule.begin(), b.schedule.end(),
                  [](const TwoFluidSchedulePoint& x,
                     const TwoFluidSchedulePoint& y) { return x.t < y.t; });
        for (std::size_t k = 0; k < b.schedule.size(); ++k)
        {
            if (!(b.schedule[k].t > 0))
                cfFatal("twoFluid: schedule points need t > 0 (the scalar"
                        " rates govern at t = 0)");
            if (k && !(b.schedule[k - 1].t < b.schedule[k].t))
                cfFatal("twoFluid: schedule points need distinct times");
        }
    }
    b.pressure = d.getScalarOr("p", 0.0);
    b.alpha = d.getScalarOr("alpha", 0.0);
    b.waterFraction = d.getScalarOr("waterFraction", 0.0);
    b.hydrateFraction = d.getScalarOr("hydrateFraction", 0.0);
    b.waxDepositFraction = d.getScalarOr("waxDepositFraction", 0.0);
    b.entrainedFraction = d.getScalarOr("entrainedFraction", 0.0);
    b.inhibitorFraction = d.getScalarOr("inhibitorFraction", 0.0);
    b.sandFraction = d.getScalarOr("sandFraction", 0.0);
    if (d.has("zInlet")) b.zInlet = d.getScalarList("zInlet"); // G1
    b.temperature = d.getScalarOr("temperature", 0.0);
    return b;
}

// 5.549 (TFLZONE): load one transient fluid zone's PVT dictionary: its
// composition vector mapped onto the case's declared component order and, as
// of 5.552 (ZONEPVT), an optional two-phase tabulated PVT table:
//   fluid pvt { pressure ( p0 p1 ... ); rhoL ( ... ); rhoG ( ... );
//               muL ( ... ); muG ( ... ); compositional? { ... } }
// The compositional block is the pre-5.552 path (a complete, normalised
// mole-fraction vector; tabulated/blackoil/constant/liveFlash refused loudly).
// The two-phase table prices the zone's cells at their own inventory pressure
// (p inverted from rhoG(p), rhoL/muL/muG looked up at p): all five lists are
// required together, of equal length >= 2, pressures positive and strictly
// ascending, rho/mu positive finite, rhoG strictly ascending and rhoL > rhoG
// at every node. A tabulated zone without a compositional block inherits the
// case's declared compositionZ0 (the composition tracer still exists; the
// table replaces the phase properties and the pressure closure).
static void loadTwoFluidZoneFile(const std::string& zoneName,
                                 const std::string& path,
                                 const TwoFluidCase& c,
                                 TwoFluidFluidZone& zone)
{
    auto bad = [&](const std::string& what) -> void
    {
        cfFatal("twoFluid: fluidZones zone '" + zoneName + "' file '" + path
                + "' " + what);
    };
    Dictionary zfile;
    try
    {
        zfile = Dictionary::parseFile(path);
    }
    catch (const std::exception& e)
    {
        cfFatal("twoFluid: fluidZones zone '" + zoneName + "' file '" + path
                + "': " + e.what());
    }
    if (!zfile.has("fluid")) bad("has no fluid block");
    const Dictionary& fd = zfile.getDict("fluid");
    if (fd.has("blackoil"))
        bad("declares blackoil: a transient zone needs a compositional or a"
            " two-phase tabulated fluid pvt");
    if (!fd.has("pvt"))
        bad("needs a fluid pvt block (fluid pvt { compositional { composition"
            " {...} } } or fluid pvt { pressure; rhoL; rhoG; muL; muG; })");
    const Dictionary& pd = fd.getDict("pvt");
    if (pd.has("rho") || pd.has("mu"))
        bad("declares a tabulated rho/mu PVT: the transient two-fluid flash"
            " needs a compositional or a two-phase tabulated fluid pvt; a"
            " single-phase table cannot price the per-cell flash");
    for (const std::string& key : pd.keys())
        if (key != "pressure" && key != "temperature" && key != "compositional"
            && key != "rhoL" && key != "rhoG" && key != "muL" && key != "muG")
            bad("fluid pvt declares key '" + key
                + "' (only pressure, temperature, compositional, rhoL, rhoG,"
                  " muL and muG are read for a transient zone)");

    const bool hasRL = pd.has("rhoL"), hasRG = pd.has("rhoG");
    const bool hasML = pd.has("muL"), hasMG = pd.has("muG");
    if (hasRL || hasRG || hasML || hasMG)
    {
        if (!(hasRL && hasRG && hasML && hasMG))
            bad("declares a partial two-phase PVT table: rhoL, rhoG, muL and"
                " muG are required together (with pressure)");
        auto readList = [&](const char* key) -> std::vector<double>
        {
            const Dictionary::Node& node = pd.find(key);
            if (node.kind != Dictionary::Kind::list)
                bad(std::string(key) + " must be a numeric list");
            return pd.getScalarList(key);
        };
        if (!pd.has("pressure")) bad("a two-phase PVT table needs pressure");
        if (pd.find("pressure").kind != Dictionary::Kind::list)
            bad("pressure must be a numeric list");
        zone.tabP = pd.getScalarList("pressure");
        zone.tabRhoL = readList("rhoL");
        zone.tabRhoG = readList("rhoG");
        zone.tabMuL = readList("muL");
        zone.tabMuG = readList("muG");
        const std::size_t np = zone.tabP.size();
        if (np < 2) bad("a two-phase PVT table needs at least two pressure"
                        " nodes");
        auto sameLen = [&](const std::vector<double>& v, const char* key)
        {
            if (v.size() != np)
                bad(std::string(key) + " needs one value per pressure node");
        };
        sameLen(zone.tabRhoL, "rhoL");
        sameLen(zone.tabRhoG, "rhoG");
        sameLen(zone.tabMuL, "muL");
        sameLen(zone.tabMuG, "muG");
        for (std::size_t i = 0; i < np; ++i)
        {
            const double p = zone.tabP[i];
            if (!std::isfinite(p) || !(p > 0.0))
                bad("two-phase PVT table pressures must be positive and"
                    " finite");
            if (i > 0 && !(p > zone.tabP[i - 1]))
                bad("two-phase PVT table pressures must strictly ascend");
        }
        auto positive = [&](const std::vector<double>& v, const char* key)
        {
            for (const double x : v)
                if (!std::isfinite(x) || !(x > 0.0))
                    bad(std::string(key) + " values must be positive and"
                        " finite");
        };
        positive(zone.tabRhoL, "rhoL");
        positive(zone.tabRhoG, "rhoG");
        positive(zone.tabMuL, "muL");
        positive(zone.tabMuG, "muG");
        for (std::size_t i = 1; i < np; ++i)
            if (!(zone.tabRhoG[i] > zone.tabRhoG[i - 1]))
                bad("two-phase PVT table rhoG must strictly ascend with"
                    " pressure (the density-to-pressure inversion)");
        for (std::size_t i = 0; i < np; ++i)
            if (!(zone.tabRhoL[i] > zone.tabRhoG[i]))
                bad("two-phase PVT table rhoL must exceed rhoG at every"
                    " pressure node");
        zone.tabulated = true;
        if (c.compositionRealGas)
            bad("declares a tabulated two-phase PVT table together with case"
                " composition eos pengRobinson: one pressure closure per cell");
    }

    const bool hasComp = pd.has("compositional");
    if (!hasComp)
    {
        if (zone.tabulated)
        {
            // a tabulated zone prices the phase properties and pressure; the
            // composition tracer inherits the case-level feed composition
            zone.z = c.compositionZ0;
            return;
        }
        bad("needs a fluid pvt compositional block");
    }
    const Dictionary& comp = pd.getDict("compositional");
    for (const std::string& key : comp.keys())
    {
        if (key == "composition" || key == "temperature" || key == "phase")
            continue;
        if (key == "liveFlash")
            bad("declares liveFlash: a zone supplies a composition vector for"
                " the transient flash, not a per-station table flash");
        bad("compositional declares key '" + key + "' (only composition,"
            " temperature and phase are read for a transient zone)");
    }
    if (!comp.has("composition"))
        bad("compositional needs a composition block");
    const Dictionary& cd = comp.getDict("composition");
    const std::size_t nc = c.compositionNames.size();
    std::vector<double> z(nc, 0.0);
    std::vector<int> seen(nc, 0);
    double sum = 0.0;
    for (const std::string& key : cd.keys())
    {
        const Dictionary::Node& node = cd.find(key);
        if (node.kind != Dictionary::Kind::scalar)
            bad("composition entry '" + key
                + "' must be a mole fraction number");
        pvt::requireComponent(key);
        if (!std::isfinite(node.scalar) || !(node.scalar >= 0.0))
            bad("entry '" + key
                + "' has a negative or non-finite mole fraction");
        int idx = -1;
        for (std::size_t k = 0; k < nc; ++k)
            if (c.compositionNames[k] == key)
            {
                idx = static_cast<int>(k);
                break;
            }
        if (idx < 0)
            bad("component '" + key
                + "' is not one of the case composition components");
        if (seen[idx])
            bad("declares component '" + key + "' twice");
        z[idx] = node.scalar;
        seen[idx] = 1;
        sum += node.scalar;
    }
    for (std::size_t k = 0; k < nc; ++k)
        if (!seen[k])
            bad("is missing component '" + c.compositionNames[k] + "'");
    if (std::fabs(sum - 1.0) > 1e-8)
        bad("mole fractions must sum to 1 within 1e-8");
    for (double& v : z) v /= sum;
    zone.z = z;
}

// the physics blocks shared by the serial case and the branch network:
// fluid / closure / initial / thermal / hydrate
void loadTwoFluidCommon(const Dictionary& caseDict, TwoFluidCase& c)
{
    if (!caseDict.has("fluid")) cfFatal("twoFluid: case has no fluid{} block");
    const Dictionary& fd = caseDict.getDict("fluid");
    c.fluid.rhoL = fd.getScalar("rhoL");
    c.fluid.rhoG = fd.getScalar("rhoG");
    c.fluid.muL = fd.getScalar("muL");
    c.fluid.muG = fd.getScalar("muG");
    c.fluid.cL = fd.getScalarOr("cL", 0.0);
    c.fluid.cG = fd.getScalarOr("cG", 0.0);
    c.fluid.gasR = fd.getScalarOr("gasR", 0.0);
    // 5.75 / 5.77 (A5): the liquid phase may declare a power-law rheology
    // and/or a yield stress. The declarations that would be silently
    // ignored are refused instead -- the worst kind of silent number is
    // one the file seems to ask for. A zero declaration is the undeclared
    // law verbatim (the held set is empty and the wall keeps its old
    // Churchill expression bit for bit).
    c.fluid.flowIndex = fd.getScalarOr("flowIndex", 0.0);
    c.fluid.consistency = fd.getScalarOr("consistency", 0.0);
    c.fluid.yieldStress = fd.getScalarOr("yieldStress", 0.0);
    if (c.fluid.flowIndex < 0)
        cfFatal("twoFluid: fluid has a negative flowIndex (0 means a"
                " Newtonian liquid)");
    if (c.fluid.flowIndex > 0 && !(c.fluid.consistency > 0))
        cfFatal("twoFluid: fluid declares a flowIndex without a positive"
                " consistency: at n != 1 the fluid's muL is not the same"
                " quantity as K (Pa.s^n)");
    if (c.fluid.flowIndex == 0 && fd.has("consistency"))
        cfFatal("twoFluid: fluid declares a consistency without a"
                " flowIndex: without n the consistency is not a quantity"
                " the wall law reads");
    if (c.fluid.yieldStress < 0)
        cfFatal("twoFluid: fluid has a negative yieldStress: the static"
                " wall cannot hold less than zero (a negative threshold"
                " would make the held set empty)");

    if (!caseDict.has("closure"))
        cfFatal("twoFluid: case has no closure{} block");
    const Dictionary& cd = caseDict.getDict("closure");
    const std::string model = cd.getWordOr("model", "wallis");
    if (model == "wallis") c.closure.model = 0;
    else if (model == "zuber") c.closure.model = 1;
    else if (model == "dynamic") c.closure.model = 2;
    else if (model == "full") c.closure.model = 3;
    else cfFatal("twoFluid: unknown closure model '" + model + "'");
    c.closure.slipVelocity = cd.getScalarOr("slipVelocity", 0.0);
    c.closure.c0 = cd.getScalarOr("C0", 1.0);
    c.closure.driftVelocity = cd.getScalarOr("driftVelocity", 0.0);
    c.closure.interfacialDrag = cd.getScalarOr("interfacialDrag", 0.0);
    // 5.429 (T31): optional Re/morphology-dependent interfacial drag law. Absent
    // (every standing case) the constant `interfacialDrag` C is used bit for bit.
    {
        const std::string dl = cd.getWordOr("dragLaw", "none");
        if (dl == "none") c.closure.dragLawModel = 0;
        else if (dl == "schillerNaumann" || dl == "sn") c.closure.dragLawModel = 1;
        else
            cfFatal("twoFluid: closure dragLaw '" + dl + "' is not one of none /"
                    " schillerNaumann -- a drag correlation that is not implemented"
                      " must not be accepted, or the case reports a drag it did not"
                        " solve");
        c.closure.dropletDiameter = cd.getScalarOr("dropletDiameter", 0.0);
        c.closure.dragRefDensity = cd.getScalarOr("dragRefDensity", 0.0);
        c.closure.dragRefViscosity = cd.getScalarOr("dragRefViscosity", 0.0);
        c.closure.dragDispersePhase =
            (cd.getWordOr("dragDispersePhase", "gas") == "liquid") ? 1 : 0;
        if (c.closure.dragLawModel != 0)
        {
            if (!(c.closure.dropletDiameter > 0.0))
                cfFatal("twoFluid: closure dragLaw needs a positive dropletDiameter:"
                        " the form-drag length sets both Re and the area"
                          " concentration; without it there is no physical drag");
            if (c.closure.dragRefDensity < 0.0 || c.closure.dragRefViscosity < 0.0)
                cfFatal("twoFluid: closure dragRefDensity / dragRefViscosity must be"
                        " non-negative (0 selects the continuous-phase property)");
        }
    }
    // shut-in-safe algebraic variant (opt-in): gravity-projected drift +
    // conservative receive-capacity thermal assembly. Default false keeps
    // the historical scheme bit-for-bit (all standing checkers).
    c.closure.gravitySlip = cd.has("gravitySlip") && cd.getBool("gravitySlip");
    // the projection is meaningful only where an inclination exists; on a
    // horizontal algebraic-closure line it degenerates the drift to zero,
    // which is exactly the shut-in-safe intent, so no refusal - but a
    // gravitySlip declaration alongside a dynamic/full closure is a
    // category error: those closures already drive slip from buoyancy
    if (c.closure.gravitySlip && (c.closure.model == 2 || c.closure.model == 3))
        cfFatal("twoFluid: closure gravitySlip belongs to the algebraic"
                " closures (wallis/zuber); the dynamic/full closures"
                " already drive the slip from buoyancy");

    // 5.410 (T3): separated-layer closure (opt-in). It replaces the algebraic
    // drift AND the homogeneous wall loss on the sections where a layer
    // solution exists, so it belongs to the algebraic closures for the same
    // reason gravitySlip does: models 2 and 3 already transport a slip state,
    // and a third slip would have to be reconciled with it.
    // 5.415 (W2): the layer closure is now the DEFAULT on near-horizontal
    // sections of the algebraic closures, because the standing default (zero
    // slip on a horizontal pipe, so alpha == lambdaL) is not a model of
    // stratified flow -- it is the absence of one, and it is what put every
    // WASP holdup 74-80% below the measurement (5.404, group E). Three forms:
    //
    //   stratified off;              -> the old path, bit for bit
    //   stratified { ... }           -> the layer closure with the declared keys
    //   (key absent)                 -> the layer closure with the calibrated
    //                                    defaults, on the algebraic closures
    //
    // The auto form never refuses: a fluid whose liquid is not heavier than its
    // gas, or a dynamic/full closure that already transports its own slip, keeps
    // the old path silently instead of turning a default into a fatal.
    bool stratDeclared = false;
    bool stratOff = false;
    if (cd.has("stratified"))
    {
        const Dictionary::Node& node = cd.find("stratified");
        if (node.kind == Dictionary::Kind::word)
        {
            if (node.word == "off") stratOff = true;
            else if (node.word == "auto") stratDeclared = false;
            else
                cfFatal("twoFluid: closure stratified must be a block, 'off' or"
                        " 'auto', got '" + node.word + "'");
        }
        else if (node.kind != Dictionary::Kind::block)
        {
            cfFatal("twoFluid: closure stratified must be a block, 'off' or 'auto'");
        }
        else
        {
            const Dictionary& sd = cd.getDict("stratified");
            c.closure.stratified = true;
            stratDeclared = true;
            c.closure.stratAngleDeg = sd.getScalarOr("angleToleranceDeg", 15.0);
            c.closure.stratInterfaceFactor = sd.getScalarOr("interfaceFactor", 1.0);
            c.closure.stratWaveCoupling = sd.getScalarOr("waveCoupling", 0.0);
            c.closure.stratWaveOnset = sd.getScalarOr("waveOnset", 0.0);
            c.closure.stratFLimit = sd.getScalarOr("khLimit", 0.0);
            const std::string lf = sd.getWordOr("liquidFriction", "churchill");
            if (lf == "churchill") c.closure.stratLiquidFriction = 0;
            else if (lf == "film") c.closure.stratLiquidFriction = 1;
            else
                cfFatal("twoFluid: closure stratified liquidFriction must be"
                        " churchill or film, got '" + lf + "'");
            if (c.closure.stratWaveCoupling < 0.0)
                cfFatal("twoFluid: closure stratified waveCoupling must be >= 0"
                        " (0 keeps the interface at its declared constant factor)");
            if (c.closure.stratWaveOnset < 0.0)
                cfFatal("twoFluid: closure stratified waveOnset must be >= 0"
                        " (it is a threshold on F^2, a non-negative group)");
            if (c.closure.stratWaveCoupling > 0.0 && !(c.fluid.rhoL > c.fluid.rhoG))
                cfFatal("twoFluid: closure stratified waveCoupling prices waves on"
                        " the density difference (rhoL - rhoG); a fluid where the"
                        " liquid is not heavier than the gas has no such group");
            if (!(c.closure.stratAngleDeg > 0.0 && c.closure.stratAngleDeg <= 90.0))
                cfFatal("twoFluid: closure stratified angleToleranceDeg must be in"
                        " (0, 90]: it is the inclination band the layer solution is"
                        " allowed to claim");
            if (!(c.closure.stratInterfaceFactor >= 1.0))
                cfFatal("twoFluid: closure stratified interfaceFactor must be"
                        " >= 1: the value 1 is the smooth interface, and a smaller"
                        " one would price the interface shear below its own"
                        " smooth-wall estimate, which the model has no basis for");
            if (c.closure.stratFLimit < 0.0)
                cfFatal("twoFluid: closure stratified khLimit must be >= 0"
                        " (0 disables the stability cut)");
            if (c.closure.model == 2 || c.closure.model == 3)
                cfFatal("twoFluid: closure stratified belongs to the algebraic"
                        " closures (wallis/zuber); the dynamic/full closures"
                        " already transport a slip state");
        }
    }

    // The auto form: no key at all, an algebraic closure, and a liquid heavier
    // than its gas. The numbers are the ones calibrated against the WASP 10
    // bar(g) runs (5.415): the film law on the liquid layer plus the Andritsos
    // wave amplification with its onset re-set after the friction law changed.
    if (!stratDeclared && !stratOff
        && (c.closure.model == 0 || c.closure.model == 1)
        && c.fluid.rhoL > c.fluid.rhoG)
    {
        c.closure.stratified = true;
        c.closure.stratAngleDeg = 15.0;
        c.closure.stratInterfaceFactor = 1.0;
        c.closure.stratWaveCoupling = 25.0;
        c.closure.stratWaveOnset = 0.07;
        c.closure.stratFLimit = 0.0;
        c.closure.stratLiquidFriction = 1;
    }

    if (!caseDict.has("initial"))
        cfFatal("twoFluid: case has no initial{} block");
    const Dictionary& id = caseDict.getDict("initial");
    c.alpha0 = id.getScalarOr("alpha", 0.0);
    c.water0 = id.getScalarOr("water", 0.0);
    c.temperature0 = id.getScalarOr("temperature", 300.0);
    // 5.77: optional starting velocity of a pressure-driven pipe
    c.vm0 = id.getScalarOr("vm", 0.0);
    if (c.alpha0 < 0 || c.alpha0 > 1 || c.water0 < 0 || c.water0 > 1)
        cfFatal("twoFluid: initial alpha/water must be in [0,1]");
    if (id.has("fills"))
    {
        const Dictionary& fills = id.getDict("fills");
        for (const std::string& name : fills.keys())
        {
            const Dictionary& f = fills.getDict(name);
            TwoFluidFill fill;
            fill.from = f.getScalar("from");
            fill.to = f.getScalar("to");
            fill.alpha = f.getScalar("alpha");
            // J2 (5.450): optional gas density for the block (0 = fluid rhoG)
            fill.gas = f.getScalarOr("gas", 0.0);
            c.fills.push_back(fill);
        }
    }

    if (caseDict.has("thermal"))
    {
        c.thermalOn = true;
        const Dictionary& th = caseDict.getDict("thermal");
        c.thermal.wallHeatTransfer = th.getScalar("wallHeatTransfer");
        const std::string wm = th.getWordOr("wallModel", "constant");
        if (wm == "constant") c.thermal.wallModel = 0;
        else if (wm == "geothermal") c.thermal.wallModel = 1;
        else cfFatal("twoFluid: unknown thermal wallModel '" + wm + "'");
        c.thermal.wallTemperature = th.getScalarOr("wallTemperature", 0.0);
        c.thermal.surfaceTemperature
            = th.getScalarOr("surfaceTemperature", 0.0);
        c.thermal.geothermalGradient
            = th.getScalarOr("gradient", 0.0);
        c.thermal.inletDepth = th.getScalarOr("inletDepth", 0.0);
        if (c.thermal.wallHeatTransfer < 0)
            cfFatal("twoFluid: negative wallHeatTransfer");
        // 5.521 (HTC): opt-in flow-regime wall film coefficient. The block
        // is enabled by default when declared; `enabled no` keeps the
        // pre-5.521 wall exchange byte for byte.
        if (th.has("htc"))
        {
            const Dictionary& hd = th.getDict("htc");
            for (const std::string& k : hd.keys())
                if (k != "enabled" && k != "liquidConductivity"
                    && k != "gasConductivity" && k != "pattern"
                    && k != "latentHeat" && k != "surfaceTension"
                    && k != "contactCoefficient" && k != "prandtlExponent"
                    && k != "wallSuperheat" && k != "subcooling")
                    cfFatal("twoFluid: thermal htc declares unknown key '"
                            + k + "': the block is enabled,"
                              " liquidConductivity, gasConductivity,"
                              " pattern, latentHeat, surfaceTension,"
                              " contactCoefficient, prandtlExponent,"
                              " wallSuperheat, subcooling");
            const std::string en = hd.getWordOr("enabled", "yes");
            if (en == "yes") c.thermal.htcOn = true;
            else if (en == "no") c.thermal.htcOn = false;
            else cfFatal("twoFluid: thermal htc enabled must be yes or no");
            // 5.528 (HTFILM): opt-in flow-pattern film model; `mixed` is
            // the 5.521 phase-weighted law and the default.
            if (hd.has("pattern"))
            {
                const std::string pat = hd.getWord("pattern");
                if (pat == "mixed") c.thermal.htcPattern = 0;
                else if (pat == "stratified") c.thermal.htcPattern = 1;
                else if (pat == "annular") c.thermal.htcPattern = 2;
                else if (pat == "boiling") c.thermal.htcPattern = 3;
                else if (pat == "condensation") c.thermal.htcPattern = 4;
                else if (pat == "map") c.thermal.htcPattern = 5;
                else cfFatal("twoFluid: thermal htc pattern must be mixed,"
                             " stratified, annular, boiling or condensation"
                             " (got '" + pat + "'); 'map' selects the"
                             " per-cell Mukherjee-Brill flow-pattern map");
            }
            // 5.562 (HTCPHASE): keys of the phase-change patterns. The
            // boiling deck carries latentHeat, surfaceTension,
            // contactCoefficient, prandtlExponent, wallSuperheat; the
            // condensation deck latentHeat and subcooling. Each must be
            // declared on its own pattern only and be positive finite.
            {
                auto positiveKey = [&](const char* key) -> double
                {
                    if (!hd.has(key))
                        cfFatal("twoFluid: thermal htc pattern needs '" + std::string(key)
                                + "'");
                    const double v = hd.getScalar(key);
                    if (!(v > 0.0) || !std::isfinite(v))
                        cfFatal("twoFluid: thermal htc '" + std::string(key)
                                + "' must be positive and finite");
                    return v;
                };
                if (c.thermal.htcPattern == 3)
                {
                    if (hd.has("subcooling"))
                        cfFatal("twoFluid: thermal htc subcooling belongs to"
                                " pattern condensation, not boiling (use"
                                " wallSuperheat)");
                    c.thermal.htcLatentHeat = positiveKey("latentHeat");
                    c.thermal.htcSurfaceTension = positiveKey("surfaceTension");
                    c.thermal.htcContactCoefficient
                        = positiveKey("contactCoefficient");
                    c.thermal.htcPrandtlExponent
                        = positiveKey("prandtlExponent");
                    c.thermal.htcTempDifference = positiveKey("wallSuperheat");
                }
                else if (c.thermal.htcPattern == 4)
                {
                    if (hd.has("surfaceTension") || hd.has("contactCoefficient")
                        || hd.has("prandtlExponent") || hd.has("wallSuperheat"))
                        cfFatal("twoFluid: thermal htc surfaceTension/"
                                "contactCoefficient/prandtlExponent/"
                                "wallSuperheat belong to pattern boiling,"
                                " not condensation (use subcooling)");
                    c.thermal.htcLatentHeat = positiveKey("latentHeat");
                    c.thermal.htcTempDifference = positiveKey("subcooling");
                }
                else if (c.thermal.htcPattern == 5)
                {
                    // 5.567 (HTCREG): the map needs the surface tension for
                    // the MB transition groups; the phase-change keys stay
                    // reserved for boiling/condensation.
                    for (const char* key : {"latentHeat", "contactCoefficient",
                                            "prandtlExponent",
                                            "wallSuperheat", "subcooling"})
                        if (hd.has(key))
                            cfFatal("twoFluid: thermal htc '" + std::string(key)
                                    + "' needs pattern boiling or condensation");
                    c.thermal.htcSurfaceTension = positiveKey("surfaceTension");
                }
                else
                {
                    for (const char* key : {"latentHeat", "surfaceTension",
                                            "contactCoefficient",
                                            "prandtlExponent",
                                            "wallSuperheat", "subcooling"})
                        if (hd.has(key))
                            cfFatal("twoFluid: thermal htc '" + std::string(key)
                                    + "' needs pattern boiling or condensation");
                }
            }
            if (c.thermal.htcOn)
            {
                c.thermal.liquidConductivity
                    = hd.getScalar("liquidConductivity");
                c.thermal.gasConductivity
                    = hd.getScalar("gasConductivity");
            }
        }
        // 5.534 (THPHASE): opt-in phase thermal non-equilibrium + wall
        // boiling/condensation sub-block. `enable false` keeps the single-
        // temperature path byte for byte.
        if (th.has("phaseThermal"))
        {
            const Dictionary& pd = th.getDict("phaseThermal");
            static const char* kPthKeys[] = {
                "enable", "saturationTemperature", "saturationCurve",
                "saturationEos",
                "latentHeat",
                "boilingHtc", "condensationHtc", "interphaseHtc",
                "interfacialDiameter", "initialLiquidTemperature",
                "initialGasTemperature", "momentum", "volumeSource",
                "saturationFlash"};
            for (const std::string& k : pd.keys())
            {
                bool known = false;
                for (const char* w : kPthKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: thermal phaseThermal declares unknown"
                            " key '" + k + "'");
            }
            const std::string en = pd.getWordOr("enable", "true");
            if (en == "true") c.thermal.phaseThermalOn = true;
            else if (en == "false") c.thermal.phaseThermalOn = false;
            else cfFatal("twoFluid: phaseThermal enable must be true or"
                         " false");
            if (c.thermal.phaseThermalOn)
            {
                auto need = [&](const char* key) -> double
                {
                    if (!pd.has(key))
                        cfFatal("twoFluid: phaseThermal needs " +
                                std::string(key));
                    return pd.getScalar(key);
                };
                // 5.563 (TSATPRES) + 5.566 (TSATEOS): constant Tsat, the
                // saturationCurve table or the PR saturationEos -- exactly
                // one of the three.
                if (pd.has("saturationFlash"))
                {
                    const Dictionary::Node& fn = pd.find("saturationFlash");
                    if (fn.kind != Dictionary::Kind::word)
                        cfFatal("twoFluid: phaseThermal saturationFlash must"
                                " be true or false");
                    const std::string w = fn.word;
                    if (w == "true" || w == "on" || w == "yes")
                        c.thermal.phaseThermalSaturationFlash = true;
                    else if (w == "false" || w == "off" || w == "no")
                        c.thermal.phaseThermalSaturationFlash = false;
                    else cfFatal("twoFluid: phaseThermal saturationFlash must"
                                 " be true or false, got '" + w + "'");
                }
                const bool hasConst = pd.has("saturationTemperature");
                const bool hasCurve = pd.has("saturationCurve");
                const bool hasEos = pd.has("saturationEos");
                if (c.thermal.phaseThermalSaturationFlash
                    && (hasConst || hasCurve || hasEos))
                    cfFatal("twoFluid: phaseThermal declares saturationFlash"
                            " together with saturationTemperature,"
                            " saturationCurve or saturationEos: declare one");
                if (hasConst && hasCurve)
                    cfFatal("twoFluid: phaseThermal declares both"
                            " saturationTemperature and saturationCurve:"
                            " declare one");
                if (hasEos && (hasConst || hasCurve))
                    cfFatal("twoFluid: phaseThermal declares saturationEos"
                            " together with saturationTemperature or"
                            " saturationCurve: declare one");
                if (!hasConst && !hasCurve && !hasEos
                    && !c.thermal.phaseThermalSaturationFlash)
                    cfFatal("twoFluid: phaseThermal needs saturationTemperature"
                            " or saturationCurve (or saturationEos)");
                if (hasCurve)
                {
                    const Dictionary& cd = pd.getDict("saturationCurve");
                    for (const std::string& k : cd.keys())
                        if (k != "pressure" && k != "temperature")
                            cfFatal("twoFluid: phaseThermal saturationCurve"
                                    " declares unknown key '" + k + "'");
                    if (!cd.has("pressure"))
                        cfFatal("twoFluid: phaseThermal saturationCurve needs"
                                " pressure");
                    if (!cd.has("temperature"))
                        cfFatal("twoFluid: phaseThermal saturationCurve needs"
                                " temperature");
                    std::vector<double> cp = cd.getScalarList("pressure");
                    std::vector<double> ct = cd.getScalarList("temperature");
                    if (cp.size() != ct.size())
                        cfFatal("twoFluid: phaseThermal saturationCurve"
                                " pressure and temperature need the same"
                                " number of points (" + std::to_string(cp.size())
                                + " vs " + std::to_string(ct.size()) + ")");
                    if (cp.size() < 2)
                        cfFatal("twoFluid: phaseThermal saturationCurve needs"
                                " at least two points");
                    for (std::size_t k = 0; k < cp.size(); ++k)
                    {
                        if (!std::isfinite(cp[k]) || !std::isfinite(ct[k]))
                            cfFatal("twoFluid: phaseThermal saturationCurve"
                                    " values must be finite");
                        if (!(ct[k] > 0.0))
                            cfFatal("twoFluid: phaseThermal saturationCurve"
                                    " temperature must be positive");
                        if (k > 0 && !(cp[k] > cp[k - 1]))
                            cfFatal("twoFluid: phaseThermal saturationCurve"
                                    " pressure must be strictly increasing"
                                    " (point " + std::to_string(k) + ")");
                    }

                    c.thermal.saturationCurveOn = true;
                    c.thermal.saturationCurveP = cp;
                    c.thermal.saturationCurveT = ct;
                    c.thermal.saturationTemperature = ct[0];
                }
                else if (hasEos)
                {
                    const Dictionary& ed = pd.getDict("saturationEos");
                    for (const std::string& k : ed.keys())
                        if (k != "criticalTemperature" && k != "criticalPressure"
                            && k != "acentricFactor")
                            cfFatal("twoFluid: phaseThermal saturationEos"
                                    " declares unknown key '" + k + "'");
                    if (!ed.has("criticalTemperature"))
                        cfFatal("twoFluid: phaseThermal saturationEos needs"
                                " criticalTemperature");
                    if (!ed.has("criticalPressure"))
                        cfFatal("twoFluid: phaseThermal saturationEos needs"
                                " criticalPressure");
                    if (!ed.has("acentricFactor"))
                        cfFatal("twoFluid: phaseThermal saturationEos needs"
                                " acentricFactor");
                    const double tc = ed.getScalar("criticalTemperature");
                    const double pc = ed.getScalar("criticalPressure");
                    const double om = ed.getScalar("acentricFactor");
                    if (!std::isfinite(tc) || !(tc > 0.0))
                        cfFatal("twoFluid: phaseThermal saturationEos"
                                " criticalTemperature must be positive and"
                                " finite");
                    if (!std::isfinite(pc) || !(pc > 0.0))
                        cfFatal("twoFluid: phaseThermal saturationEos"
                                " criticalPressure must be positive and"
                                " finite");
                    if (!std::isfinite(om) || om < -1.0 || om > 1.0)
                        cfFatal("twoFluid: phaseThermal saturationEos"
                                " acentricFactor must be finite and in"
                                " [-1, 1]");
                    c.thermal.saturationEosOn = true;
                    c.thermal.satEosTc = tc;
                    c.thermal.satEosPc = pc;
                    c.thermal.satEosOmega = om;
                    c.thermal.saturationTemperature = tc;
                }
                else if (!c.thermal.phaseThermalSaturationFlash)
                {
                    c.thermal.saturationTemperature
                        = need("saturationTemperature");
                }
                c.thermal.latentHeat = need("latentHeat");
                c.thermal.boilingHtc = need("boilingHtc");
                c.thermal.condensationHtc = need("condensationHtc");
                c.thermal.interphaseHtc = need("interphaseHtc");
                c.thermal.interfacialDiameter = need("interfacialDiameter");
                if (!c.thermal.phaseThermalSaturationFlash
                    && !(c.thermal.saturationTemperature > 0.0))
                    cfFatal("twoFluid: phaseThermal saturationTemperature"
                            " must be positive");
                if (!(c.thermal.latentHeat > 0.0))
                    cfFatal("twoFluid: phaseThermal latentHeat must be"
                            " positive");
                if (!(c.thermal.boilingHtc > 0.0))
                    cfFatal("twoFluid: phaseThermal boilingHtc must be"
                            " positive");
                if (!(c.thermal.condensationHtc > 0.0))
                    cfFatal("twoFluid: phaseThermal condensationHtc must be"
                            " positive");
                if (!(c.thermal.interphaseHtc > 0.0))
                    cfFatal("twoFluid: phaseThermal interphaseHtc must be"
                            " positive");
                if (!(c.thermal.interfacialDiameter > 0.0))
                    cfFatal("twoFluid: phaseThermal interfacialDiameter must"
                            " be positive");
                c.thermal.initialLiquidTemperature
                    = pd.has("initialLiquidTemperature")
                          ? pd.getScalar("initialLiquidTemperature")
                          : c.temperature0;
                c.thermal.initialGasTemperature
                    = pd.has("initialGasTemperature")
                          ? pd.getScalar("initialGasTemperature")
                          : c.temperature0;
                if (!(c.thermal.initialLiquidTemperature > 0.0))
                    cfFatal("twoFluid: phaseThermal initialLiquidTemperature"
                            " must be positive");
                if (!(c.thermal.initialGasTemperature > 0.0))
                    cfFatal("twoFluid: phaseThermal initialGasTemperature"
                            " must be positive");
            }
            // 5.546 (PTHMOM): phase-change momentum coupling of the wall
            // boiling/condensation mass flux on the two-fluid slip closure.
            // Same word parsing as the other switches; enable false leaves
            // nothing to carry, and the algebraic closures have no slip
            // momentum row to receive the donor-momentum exchange.
            c.thermal.phaseThermalMomentum = false;
            if (pd.has("momentum"))
            {
                const std::string w = pd.getWord("momentum");
                if (w == "true") c.thermal.phaseThermalMomentum = true;
                else if (w == "false")
                    c.thermal.phaseThermalMomentum = false;
                else cfFatal("twoFluid: phaseThermal momentum must be true"
                             " or false");
            }
            if (c.thermal.phaseThermalMomentum && !c.thermal.phaseThermalOn)
                cfFatal("twoFluid: phaseThermal momentum needs enable true:"
                        " the phase-change mass flux it couples is only"
                        " produced by the enabled wall boiling/condensation");
            if (c.thermal.phaseThermalMomentum
                && !(c.closure.model == 2 || c.closure.model == 3))
                cfFatal("twoFluid: phaseThermal momentum needs closure model"
                        " dynamic or full: the wallis/zuber slip is"
                        " algebraic and carries no slip momentum row");
            // 5.565 (PHASEVOL): the wall phase-change volume source feeding
            // the linear acoustic pressure equation (same word parsing as
            // momentum; the cross gates against acoustics{} are in the
            // acoustics block below, after that block is parsed).
            c.thermal.phaseThermalVolumeSource = false;
            if (pd.has("volumeSource"))
            {
                const std::string w = pd.getWord("volumeSource");
                if (w == "true") c.thermal.phaseThermalVolumeSource = true;
                else if (w == "false")
                    c.thermal.phaseThermalVolumeSource = false;
                else cfFatal("twoFluid: phaseThermal volumeSource must be"
                             " true or false");
            }
            if (c.thermal.phaseThermalVolumeSource
                && !c.thermal.phaseThermalOn)
                cfFatal("twoFluid: phaseThermal volumeSource needs enable"
                        " true: the wall phase-change mass flux it turns"
                        " into a volume source is only produced by the"
                        " enabled wall boiling/condensation");
        }
    }

    if (caseDict.has("formation"))
    {
        c.formationOn = true;
        const Dictionary& fm = caseDict.getDict("formation");
        c.formation.conductivity = fm.getScalar("conductivity");
        c.formation.outerRadius = fm.getScalar("outerRadius");
        c.formation.rhoC = fm.getScalar("rhoC");
        c.formation.shells = static_cast<int>(fm.getScalar("shells"));
        const std::string si = fm.getWordOr("semiInfinite", "no");
        if (si == "yes") c.formation.semiInfinite = true;
        else if (si != "no")
            cfFatal("twoFluid: formation semiInfinite must be 'yes' or 'no'"
                    " (got '" + si + "')");
    }

    if (caseDict.has("hydrate"))
    {
        c.hydrateOn = true;
        const Dictionary& hd = caseDict.getDict("hydrate");
        c.hydrate.curveA = hd.getScalar("curveA");
        c.hydrate.curveB = hd.getScalar("curveB");
        c.hydrate.growthRate = hd.getScalar("growthRate");
        c.hydrate.dissociationRate = hd.getScalar("dissociationRate");
        c.hydrate.gasContent = hd.getScalar("gasContent");
        c.hydrate.latentHeat = hd.getScalar("latentHeat");
        c.hydrate.initial = hd.getScalarOr("initial", 0.0);
    }

    if (caseDict.has("wax"))
    {
        c.waxOn = true;
        const Dictionary& wd = caseDict.getDict("wax");
        // Tf / dHf default to the n-C24H50 NIST constants; the rates and
        // wax fraction are case declarations (no built-in rate table).
        c.wax.meltingTemperature
            = wd.getScalarOr("meltingTemperature", 323.75);
        c.wax.fusionEnthalpy = wd.getScalarOr("fusionEnthalpy", 54890.0);
        c.wax.waxFraction = wd.getScalarOr("waxFraction", 0.0);
        c.wax.growthRate = wd.getScalarOr("growthRate", 0.0);
        c.wax.dissolutionRate = wd.getScalarOr("dissolutionRate", 0.0);
        c.wax.latentHeat = wd.getScalarOr("latentHeat", 0.0);
        c.wax.initial = wd.getScalarOr("initial", 0.0);
        // 5.98: both keys are absent by default -> the old hydraulic path.
        c.wax.feedback = wd.has("feedback") && wd.getBool("feedback");
        c.wax.depositRoughness = wd.getScalarOr("depositRoughness", 0.0);
        // Coutinho activity arm: absent -> the ideal van't Hoff path, bit
        // for bit. With activity yes the three SI parameters become
        // mandatory (validated with the other wax inputs below).
        c.wax.activity = wd.has("activity") && wd.getBool("activity");
        c.wax.deltaWax = wd.getScalarOr("waxSolubilityParameter", 0.0);
        c.wax.deltaOil = wd.getScalarOr("oilSolubilityParameter", 0.0);
        c.wax.vWax = wd.getScalarOr("waxMolarVolume", 0.0);
    }

    if (caseDict.has("freezeout"))
    {
        // 5.474 (F3): generic freezeout / ice precipitation. The two
        // thermodynamic constants default to water ice (NIST / CRC) so the
        // block can be declared with only the dissolved fraction and rates;
        // every other key is a case declaration (there is no built-in rate
        // table for an arbitrary species).
        c.freezeoutOn = true;
        const Dictionary& fd = caseDict.getDict("freezeout");
        for (const std::string& k : fd.keys())
            if (k != "meltingTemperature" && k != "fusionEnthalpy"
                && k != "dissolvedFraction" && k != "growthRate"
                && k != "dissolutionRate" && k != "latentHeat"
                && k != "initial" && k != "feedback"
                && k != "depositRoughness")
                cfFatal("twoFluid: freezeout declares unknown key '" + k
                        + "': the block is meltingTemperature,"
                          " fusionEnthalpy, dissolvedFraction, growthRate,"
                          " dissolutionRate, latentHeat, initial, feedback,"
                          " depositRoughness");
        c.freezeout.meltingTemperature
            = fd.getScalarOr("meltingTemperature", 273.15);
        c.freezeout.fusionEnthalpy
            = fd.getScalarOr("fusionEnthalpy", 6007.0);
        c.freezeout.dissolvedFraction
            = fd.getScalarOr("dissolvedFraction", 0.0);
        c.freezeout.growthRate = fd.getScalarOr("growthRate", 0.0);
        c.freezeout.dissolutionRate
            = fd.getScalarOr("dissolutionRate", 0.0);
        c.freezeout.latentHeat = fd.getScalarOr("latentHeat", 0.0);
        c.freezeout.initial = fd.getScalarOr("initial", 0.0);
        c.freezeout.feedback = fd.has("feedback") && fd.getBool("feedback");
        c.freezeout.depositRoughness
            = fd.getScalarOr("depositRoughness", 0.0);
    }

    if (caseDict.has("asphaltene"))
    {
        // 5.99: the AOP / width / fraction / rates are all case declarations
        // (an experimental onset, not a kernel correlation).
        c.asphalteneOn = true;
        const Dictionary& ad = caseDict.getDict("asphaltene");
        c.asphaltene.onsetPressure = ad.getScalar("onsetPressure");
        c.asphaltene.onsetWidth = ad.getScalarOr("onsetWidth", 0.0);
        c.asphaltene.asphalteneFraction
            = ad.getScalarOr("asphalteneFraction", 0.0);
        c.asphaltene.growthRate = ad.getScalarOr("growthRate", 0.0);
        c.asphaltene.dissolutionRate
            = ad.getScalarOr("dissolutionRate", 0.0);
        c.asphaltene.initial = ad.getScalarOr("initial", 0.0);
    }

    if (caseDict.has("scale"))
    {
        // 5.99: brine chemistry is declared; Ksp defaults to calcite at
        // 25 C (log Ksp = -8.480, Plummer & Busenberg 1982).
        // 5.515: optional model pwp selects the calcite kinetic rate law
        // (default model declared keeps the 5.99 relaxation bit for bit).
        c.scaleOn = true;
        const Dictionary& sd = caseDict.getDict("scale");
        const std::string scaleModel = sd.getWordOr("model", "declared");
        if (scaleModel == "pwp")
        {
            c.scale.model = 1;
            if (sd.has("solubilityProduct"))
                cfFatal("twoFluid: scale model pwp computes Ksp(T) from"
                        " Plummer & Busenberg (1982); remove"
                        " solubilityProduct");
            if (sd.has("growthRate") || sd.has("dissolutionRate"))
                cfFatal("twoFluid: scale model pwp uses the Plummer-Wigley-"
                        "Parkhurst rate law; remove growthRate/dissolutionRate");
            static const char* kScalePwpKeys[] = {
                "model", "calciumActivity", "carbonateActivity",
                "scaleFraction", "initial", "pH", "co2Activity",
                "waterActivity", "areaFactor", "molarVolume"};
            for (const std::string& k : sd.keys())
            {
                bool known = false;
                for (const char* w : kScalePwpKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: scale model pwp declares unknown key '"
                            + k + "' (model, calciumActivity,"
                            " carbonateActivity, scaleFraction, initial, pH,"
                            " co2Activity, waterActivity, areaFactor,"
                            " molarVolume)");
            }
            if (!sd.has("pH"))
                cfFatal("twoFluid: scale model pwp needs pH");
            if (!sd.has("co2Activity"))
                cfFatal("twoFluid: scale model pwp needs co2Activity");
        }
        else if (scaleModel != "declared")
            cfFatal("twoFluid: scale model must be declared or pwp");
        c.scale.calciumActivity = sd.getScalarOr("calciumActivity", 0.0);
        c.scale.carbonateActivity
            = sd.getScalarOr("carbonateActivity", 0.0);
        c.scale.solubilityProduct
            = sd.getScalarOr("solubilityProduct", 3.311e-9);
        c.scale.scaleFraction = sd.getScalarOr("scaleFraction", 0.0);
        c.scale.growthRate = sd.getScalarOr("growthRate", 0.0);
        c.scale.dissolutionRate = sd.getScalarOr("dissolutionRate", 0.0);
        c.scale.initial = sd.getScalarOr("initial", 0.0);
        if (c.scale.model == 1)
        {
            c.scale.pH = sd.getScalar("pH");
            c.scale.co2Activity = sd.getScalar("co2Activity");
            c.scale.waterActivity = sd.getScalarOr("waterActivity", 1.0);
            c.scale.areaFactor = sd.getScalarOr("areaFactor", 1.0);
            c.scale.molarVolume = sd.getScalarOr("molarVolume", 3.693e-5);
        }
    }

    if (caseDict.has("entrainment"))
    {
        c.entrainmentOn = true;
        const Dictionary& ed = caseDict.getDict("entrainment");
        static const char* kEntKeys[] = {
            "vCrit", "vRef", "relaxTime", "initial", "law",
            "surfaceTension", "waveInception"};
        for (const std::string& k : ed.keys())
        {
            bool known = false;
            for (const char* w : kEntKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: entrainment declares unknown key '"
                        + k + "'");
        }
        c.entrainment.vCrit = ed.getScalarOr("vCrit", 0.0);
        c.entrainment.vRef = ed.getScalarOr("vRef", 1.0);
        c.entrainment.relaxTime = ed.getScalarOr("relaxTime", 0.0);
        c.entrainment.initial = ed.getScalarOr("initial", 0.0);
        if (ed.has("law"))
        {
            const std::string lw = ed.getWord("law");
            if (lw == "linear") c.entrainment.law = 0;
            else if (lw == "ishiiMishima") c.entrainment.law = 1;
            else cfFatal("twoFluid: entrainment law must be linear or"
                         " ishiiMishima (got '" + lw + "')");
        }
        if (c.entrainment.law == 1)
        {
            if (!ed.has("surfaceTension"))
                cfFatal("twoFluid: entrainment law ishiiMishima needs"
                        " surfaceTension");
            c.entrainment.surfaceTension = ed.getScalar("surfaceTension");
            if (!(c.entrainment.surfaceTension > 0.0)
                || !std::isfinite(c.entrainment.surfaceTension))
                cfFatal("twoFluid: entrainment surfaceTension must be"
                        " positive and finite");
            if (ed.has("waveInception"))
            {
                const std::string w = ed.getWord("waveInception");
                if (w == "yes" || w == "true")
                    c.entrainment.waveInception = true;
                else if (w == "no" || w == "false")
                    c.entrainment.waveInception = false;
                else
                    cfFatal("twoFluid: entrainment waveInception must be yes"
                            " or no");
            }
        }
        else
        {
            if (ed.has("surfaceTension"))
                cfFatal("twoFluid: entrainment surfaceTension belongs to"
                        " law ishiiMishima");
            if (ed.has("waveInception"))
                cfFatal("twoFluid: entrainment waveInception belongs to"
                        " law ishiiMishima");
        }
    }

    // 5.402 (P2-OLGA): free water as a phase of its own. Both densities and the
    // oil/water drag are required whenever the block is declared: without a drag
    // the slip ODE integrates without bound, and without a water density there is
    // no composition to weight the liquid by. A neutrally buoyant declaration
    // (rhoWater == rhoL) is legal and degenerates to zero drive.
    if (caseDict.has("waterPhase"))
    {
        c.waterPhaseOn = true;
        const Dictionary& wd = caseDict.getDict("waterPhase");
        if (wd.has("enable"))
        {
            const std::string w = wd.getWord("enable");
            if (w == "true") c.waterPhaseOn = true;
            else if (w == "false") c.waterPhaseOn = false;
            else cfFatal("twoFluid: waterPhase enable must be true or false");
        }
        if (!c.waterPhaseOn) cfFatal("twoFluid: waterPhase declares enable false;"
                                    " drop the block instead (the keys below are"
                                    " not read on a disabled declaration, so a"
                                    " re-enabled file would carry a typo)");
        c.waterPhase.rhoWater = wd.getScalar("rhoWater");
        c.waterPhase.interfacialDrag = wd.getScalar("interfacialDrag");
        if (!(c.waterPhase.rhoWater > 0.0))
            cfFatal("twoFluid: waterPhase rhoWater must be a positive density");
        if (!(c.waterPhase.interfacialDrag > 0.0))
            cfFatal("twoFluid: waterPhase interfacialDrag must be positive: it is"
                    " the only thing that bounds the oil/water slip");
        // 5.530 (THCONS): opt-in independent oil/water/gas conservation. The
        // default false is the 5.402 reduced split untouched; true selects the
        // three phase-volume fluxes built in the transport step below.
        if (wd.has("threePhaseConservation"))
        {
            const Dictionary::Node& n = wd.find("threePhaseConservation");
            if (n.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: waterPhase threePhaseConservation must be"
                        " true or false");
            const std::string w = n.word;
            if (w == "true") c.waterPhase.threePhaseConservation = true;
            else if (w == "false")
                c.waterPhase.threePhaseConservation = false;
            else
                cfFatal("twoFluid: waterPhase threePhaseConservation must be"
                        " true or false");
            if (c.waterPhase.threePhaseConservation)
            {
                if (c.closure.model == 1)
                    cfFatal("twoFluid: waterPhase threePhaseConservation"
                            " supports wallis and dynamic/full closures"
                            " (zuber is not supported)");
                if (c.closure.gravitySlip || c.closure.stratified)
                    cfFatal("twoFluid: waterPhase threePhaseConservation needs"
                            " the plain closure drift (gravitySlip and"
                            " stratified are not supported)");
                for (const char* block : {"composition", "hydrate", "wax",
                                          "inhibitor", "sand", "entrainment"})
                    if (caseDict.has(block))
                        cfFatal(std::string("twoFluid: waterPhase"
                                            " threePhaseConservation cannot be"
                                            " combined with ") + block
                                + "{} (its content flux rides the closure"
                                  " liquid flux, not the three phase fluxes)");
            }
        }
        // 5.532 (WATMOMP): opt-in independent water-phase momentum. Default
        // false is the 5.402 reduced oil/water slip ODE untouched; true needs
        // muWater for the water's own Churchill wall friction.
        if (wd.has("waterMomentum"))
        {
            const Dictionary::Node& n = wd.find("waterMomentum");
            if (n.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: waterPhase waterMomentum must be true or"
                        " false");
            const std::string w = n.word;
            if (w == "true") c.waterPhase.waterMomentum = true;
            else if (w == "false") c.waterPhase.waterMomentum = false;
            else
                cfFatal("twoFluid: waterPhase waterMomentum must be true or"
                        " false");
        }
        if (wd.has("muWater"))
        {
            c.waterPhase.muWater = wd.getScalar("muWater");
            if (!(c.waterPhase.muWater > 0.0))
                cfFatal("twoFluid: waterPhase muWater must be a positive"
                        " viscosity");
        }
        if (c.waterPhase.waterMomentum && !wd.has("muWater"))
            cfFatal("twoFluid: waterPhase waterMomentum needs a positive"
                    " muWater (the water wall-friction viscosity)");
        if (caseDict.has("sixEquation"))
            cfFatal("twoFluid: waterPhase cannot be combined with sixEquation: the"
                    " distributed liquid row already owns the phase velocities"
                    " this split derives from");
        if (!(c.water0 > 0.0))
        {
            // the feed composition lives in boundaries{inlet{...}} (the
            // boundary struct is loaded later in this parse), so the raw
            // dictionary is the only place to read it from here
            double inletWater = 0.0;
            const Dictionary* inlet = nullptr;
            if (caseDict.has("boundaries")
                && caseDict.getDict("boundaries").has("inlet"))
                inlet = &caseDict.getDict("boundaries").getDict("inlet");
            else if (caseDict.has("inlet"))
                inlet = &caseDict.getDict("inlet");
            if (inlet && inlet->has("waterFraction"))
                inletWater = inlet->getScalar("waterFraction");
            if (!(inletWater > 0.0))
                cfFatal("twoFluid: waterPhase declares a separate water phase but"
                        " neither the initial nor the inflowing liquid holds any"
                        " water to separate");
        }
    }

    if (caseDict.has("emulsion"))
    {
        c.emulsionOn = true;
        const Dictionary& ed = caseDict.getDict("emulsion");
        for (const std::string& key : ed.keys())
            if (key != "model" && key != "muWater" && key != "inversion"
                && key != "inversionWaterCut" && key != "packingLimit"
                && key != "intrinsicViscosity" && key != "rheology")
                cfFatal("twoFluid: emulsion declares unknown key '" + key
                        + "' (model, muWater, inversion, inversionWaterCut,"
                          " packingLimit, intrinsicViscosity, rheology)");
        const std::string m = ed.getWord("model");
        if (m == "brinkman") c.emulsion.model = 1;
        else if (m == "richardson") c.emulsion.model = 2;
        else if (m == "kriegerDougherty") c.emulsion.model = 3;
        else cfFatal("twoFluid: unknown emulsion model '" + m + "'");
        c.emulsion.muWater = ed.getScalar("muWater");
        if (ed.has("inversion"))
        {
            const Dictionary::Node& n = ed.find("inversion");
            if (n.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: emulsion inversion must be true or false");
            const std::string w = n.word;
            if (w == "true") c.emulsion.inversion = true;
            else if (w == "false") c.emulsion.inversion = false;
            else cfFatal("twoFluid: emulsion inversion must be true or false");
        }
        if (ed.has("inversionWaterCut"))
        {
            const Dictionary::Node& n = ed.find("inversionWaterCut");
            if (n.kind != Dictionary::Kind::scalar)
                cfFatal("twoFluid: emulsion inversionWaterCut must be a number");
            c.emulsion.inversionWaterCut = n.scalar;
            if (!c.emulsion.inversion)
                cfFatal("twoFluid: emulsion inversionWaterCut is only read with"
                        " inversion true");
            if (!(c.emulsion.inversionWaterCut > 0.0
                  && c.emulsion.inversionWaterCut < 1.0))
                cfFatal("twoFluid: emulsion inversionWaterCut must lie in (0, 1)");
        }
        if (c.emulsion.inversion && !ed.has("inversionWaterCut"))
            cfFatal("twoFluid: emulsion inversion true needs inversionWaterCut"
                    " (the threshold is a declared system property)");
        auto newKey = [&](const char* key, double& out, const char* modelName)
        {
            if (!ed.has(key)) return;
            const Dictionary::Node& n = ed.find(key);
            if (n.kind != Dictionary::Kind::scalar)
                cfFatal(std::string("twoFluid: emulsion ") + key
                        + " must be a number");
            out = n.scalar;
            if (c.emulsion.model != 3)
                cfFatal(std::string("twoFluid: emulsion ") + key
                        + " is only read with model " + modelName);
        };
        newKey("packingLimit", c.emulsion.packingLimit, "kriegerDougherty");
        newKey("intrinsicViscosity", c.emulsion.intrinsicViscosity,
               "kriegerDougherty");
        if (c.emulsion.model == 3)
        {
            if (!ed.has("packingLimit"))
                cfFatal("twoFluid: emulsion kriegerDougherty needs packingLimit"
                        " (phi_max in (0, 1])");
            if (!ed.has("intrinsicViscosity"))
                cfFatal("twoFluid: emulsion kriegerDougherty needs"
                        " intrinsicViscosity ([eta] > 0)");
            if (!(c.emulsion.packingLimit > 0.0
                  && c.emulsion.packingLimit <= 1.0))
                cfFatal("twoFluid: emulsion packingLimit must lie in (0, 1]");
            if (!(c.emulsion.intrinsicViscosity > 0.0))
                cfFatal("twoFluid: emulsion intrinsicViscosity must be positive");
        }
        // 5.531 (EMULRHEO): opt-in complete emulsion constitutive closure.
        // Parsed and validated even with `enable false` so a re-enabled file
        // cannot carry a typo; without the block `rheology.on` stays false and
        // the 5.526 path above is untouched.
        if (ed.has("rheology"))
        {
            const Dictionary& rd = ed.getDict("rheology");
            TwoFluidEmulsionRheology& r = c.emulsion.rheology;
            for (const std::string& key : rd.keys())
                if (key != "enable" && key != "yieldStress"
                    && key != "yieldThreshold" && key != "yieldExponent"
                    && key != "elasticModulus" && key != "relaxationTime"
                    && key != "solids")
                    cfFatal("twoFluid: emulsion rheology declares unknown key '"
                            + key + "' (enable, yieldStress, yieldThreshold,"
                              " yieldExponent, elasticModulus, relaxationTime,"
                              " solids)");
            r.on = true;
            if (rd.has("enable"))
            {
                const Dictionary::Node& n = rd.find("enable");
                if (n.kind != Dictionary::Kind::word)
                    cfFatal("twoFluid: emulsion rheology enable must be true"
                            " or false");
                if (n.word == "true") r.on = true;
                else if (n.word == "false") r.on = false;
                else cfFatal("twoFluid: emulsion rheology enable must be true"
                             " or false");
            }
            if (c.emulsion.model != 3)
                cfFatal("twoFluid: emulsion rheology needs model"
                        " kriegerDougherty (packingLimit)");
            auto rkey = [&](const char* key, double& out) -> bool
            {
                if (!rd.has(key)) return false;
                const Dictionary::Node& n = rd.find(key);
                if (n.kind != Dictionary::Kind::scalar)
                    cfFatal(std::string("twoFluid: emulsion rheology ") + key
                            + " must be a number");
                if (!std::isfinite(n.scalar))
                    cfFatal(std::string("twoFluid: emulsion rheology ") + key
                            + " must be finite");
                out = n.scalar;
                return true;
            };
            bool anyYield = false;
            {
                bool hy = rkey("yieldStress", r.yieldStress);
                bool ht = rkey("yieldThreshold", r.yieldThreshold);
                bool he = rkey("yieldExponent", r.yieldExponent);
                anyYield = hy || ht || he;
                if (anyYield && !(hy && ht && he))
                    cfFatal("twoFluid: emulsion rheology yield needs"
                            " yieldStress, yieldThreshold and yieldExponent");
                if (anyYield)
                {
                    if (!(r.yieldStress > 0))
                        cfFatal("twoFluid: emulsion rheology yieldStress must"
                                " be positive");
                    if (!(r.yieldThreshold >= 0.0
                          && r.yieldThreshold < c.emulsion.packingLimit))
                        cfFatal("twoFluid: emulsion rheology yieldThreshold"
                                " must lie in [0, packingLimit)");
                    if (!(r.yieldExponent > 0))
                        cfFatal("twoFluid: emulsion rheology yieldExponent"
                                " must be positive");
                }
            }
            bool anyElastic = false;
            {
                bool hm = rkey("elasticModulus", r.elasticModulus);
                bool hr = rkey("relaxationTime", r.relaxationTime);
                anyElastic = hm || hr;
                if (anyElastic && !(hm && hr))
                    cfFatal("twoFluid: emulsion rheology viscoelastic needs"
                            " elasticModulus and relaxationTime");
                if (anyElastic)
                {
                    if (!(r.elasticModulus > 0))
                        cfFatal("twoFluid: emulsion rheology elasticModulus"
                                " must be positive");
                    if (!(r.relaxationTime > 0))
                        cfFatal("twoFluid: emulsion rheology relaxationTime"
                                " must be positive");
                    r.elasticOn = true;
                }
            }
            if (rd.has("solids"))
            {
                const Dictionary& sd = rd.getDict("solids");
                for (const std::string& key : sd.keys())
                    if (key != "onset" && key != "slope" && key != "cap"
                        && key != "rate" && key != "initial")
                        cfFatal("twoFluid: emulsion rheology solids declares"
                                " unknown key '" + key + "' (onset, slope,"
                                " cap, rate, initial)");
                auto skey = [&](const char* key, double& out, bool req)
                {
                    if (!sd.has(key))
                    {
                        if (req)
                            cfFatal(std::string("twoFluid: emulsion rheology"
                                                " solids needs ") + key);
                        return;
                    }
                    const Dictionary::Node& n = sd.find(key);
                    if (n.kind != Dictionary::Kind::scalar)
                        cfFatal(std::string("twoFluid: emulsion rheology"
                                            " solids ") + key
                                + " must be a number");
                    if (!std::isfinite(n.scalar))
                        cfFatal(std::string("twoFluid: emulsion rheology"
                                            " solids ") + key
                                + " must be finite");
                    out = n.scalar;
                };
                skey("onset", r.solidOnset, true);
                skey("slope", r.solidSlope, true);
                skey("cap", r.solidCap, true);
                skey("rate", r.solidRate, true);
                r.solidInitial = 0.0;
                skey("initial", r.solidInitial, false);
                if (!(r.solidSlope > 0))
                    cfFatal("twoFluid: emulsion rheology solids slope must be"
                            " positive");
                if (!(r.solidCap > 0
                      && r.solidCap < c.emulsion.packingLimit))
                    cfFatal("twoFluid: emulsion rheology solids cap must lie"
                            " in (0, packingLimit)");
                if (!(r.solidRate > 0))
                    cfFatal("twoFluid: emulsion rheology solids rate must be"
                            " positive");
                if (!(r.solidInitial >= 0 && r.solidInitial <= r.solidCap))
                    cfFatal("twoFluid: emulsion rheology solids initial must"
                            " lie in [0, cap]");
                if (!c.thermalOn)
                    cfFatal("twoFluid: emulsion rheology solids needs a"
                            " thermal{} block (it prices the section"
                            " temperature)");
                r.solidsOn = true;
            }
            if (!anyYield && !anyElastic && !r.solidsOn)
                cfFatal("twoFluid: emulsion rheology declares no model"
                        " (yieldStress/yieldThreshold/yieldExponent,"
                        " elasticModulus/relaxationTime or solids{})");
        }
    }

    if (caseDict.has("inhibitor"))
    {
        c.inhibitorOn = true;
        const Dictionary& id = caseDict.getDict("inhibitor");
        c.inhibitor.kDepression = id.getScalar("kDepression");
        c.inhibitor.initial = id.getScalarOr("initial", 0.0);
    }

    // O4 (5.163): rigorous inhibitor phase equilibrium (opt-in). The
    // activity constant is required whenever the block is declared (also
    // when disabled, so a re-enabled file cannot silently carry a typo);
    // enable false keeps the Hammerschmidt path of inhibitor{}.
    if (caseDict.has("inhibitorEquilibrium"))
    {
        const Dictionary& ied = caseDict.getDict("inhibitorEquilibrium");
        c.inhibitorEquilibriumOn = true;
        if (ied.has("enable"))
        {
            const std::string w = ied.getWord("enable");
            if (w == "true") c.inhibitorEquilibriumOn = true;
            else if (w == "false") c.inhibitorEquilibriumOn = false;
            else cfFatal("twoFluid: inhibitorEquilibrium enable must be"
                         " true or false");
        }
        c.inhibitorEquilibrium.activityK = ied.getScalar("activityK");
        if (ied.has("basis"))
        {
            const std::string b = ied.getWord("basis");
            if (b == "liquid") c.inhibitorEquilibrium.basisWater = false;
            else if (b == "water") c.inhibitorEquilibrium.basisWater = true;
            else cfFatal("twoFluid: unknown inhibitorEquilibrium basis '"
                         + b + "' (liquid or water)");
        }
    }

    if (caseDict.has("sand"))
    {
        c.sandOn = true;
        const Dictionary& sd = caseDict.getDict("sand");
        c.sand.terminalVelocity = sd.getScalar("terminalVelocity");
        c.sand.criticalVelocity = sd.getScalar("criticalVelocity");
        c.sand.erodeRate = sd.getScalarOr("erodeRate", 0.0);
        c.sand.initial = sd.getScalarOr("initial", 0.0);
        c.sand.bedInitial = sd.getScalarOr("bedInitial", 0.0);
        if (sd.has("feedback"))
        {
            const std::string w = sd.getWord("feedback");
            if (w == "true") c.sand.feedback = true;
            else if (w == "false") c.sand.feedback = false;
            else cfFatal("twoFluid: sand feedback must be true or false");
        }
    }

    // 5.518 (BLACKOIL): opt-in transient black-oil closure. The block carries
    // the pvt::BlackOilFluid stream (correlations priced per cell at the
    // section temperature) and the optional solution-gas relaxation time.
    // Unknown keys are loud: a misspelt stream property must not silently
    // leave its default.
    if (caseDict.has("blackOil"))
    {
        c.blackOilOn = true;
        const Dictionary& bo = caseDict.getDict("blackOil");
        for (const std::string& key : bo.keys())
        {
            if (key != "gasGravity" && key != "oilDensityStd"
                && key != "gorStd" && key != "waterCut"
                && key != "waterDensity" && key != "waterViscosity"
                && key != "surfaceTension" && key != "relaxation"
                && key != "viscosityFeedback")
                cfFatal("twoFluid: blackOil declares unknown key '" + key
                        + "' (gasGravity, oilDensityStd, gorStd, waterCut,"
                        " waterDensity, waterViscosity, surfaceTension,"
                        " relaxation, viscosityFeedback)");
        }
        c.blackOilFluid.gasGravity = bo.getScalarOr("gasGravity", 0.65);
        c.blackOilFluid.oilDensityStd = bo.getScalarOr("oilDensityStd", 850.0);
        c.blackOilFluid.gorStd = bo.getScalarOr("gorStd", 0.0);
        c.blackOilFluid.waterCut = bo.getScalarOr("waterCut", 0.0);
        c.blackOilFluid.waterDensity = bo.getScalarOr("waterDensity", 1000.0);
        c.blackOilFluid.waterViscosity = bo.getScalarOr("waterViscosity", 1e-3);
        c.blackOilFluid.surfaceTension = bo.getScalarOr("surfaceTension", 0.03);
        // the temperature is priced per cell through blackOilAtTemperature;
        // the struct datum is the 300 K default of the pvt layer
        c.blackOilFluid.temperature = 300.0;
        c.blackOilRelaxation = bo.getScalarOr("relaxation", 0.0);
        // 5.520 (BLACKVISC): opt-in viscosity feedback into the wall
        // friction / drag closures; default false keeps the declared
        // fluid.muL/muG as the priced viscosities (5.518 behaviour verbatim).
        if (bo.has("viscosityFeedback"))
        {
            const std::string w = bo.getWord("viscosityFeedback");
            if (w == "true") c.blackOilViscosityFeedback = true;
            else if (w == "false") c.blackOilViscosityFeedback = false;
            else
                cfFatal("twoFluid: blackOil viscosityFeedback must be true or"
                        " false");
        }
        if (!(c.blackOilFluid.gasGravity > 0.0)
            || !std::isfinite(c.blackOilFluid.gasGravity))
            cfFatal("twoFluid: blackOil gasGravity must be positive and finite");
        if (!(c.blackOilFluid.oilDensityStd > 0.0)
            || !std::isfinite(c.blackOilFluid.oilDensityStd))
            cfFatal("twoFluid: blackOil oilDensityStd must be positive and"
                    " finite");
        if (!(c.blackOilFluid.gorStd >= 0.0) || !std::isfinite(c.blackOilFluid.gorStd))
            cfFatal("twoFluid: blackOil gorStd must be non-negative and finite");
        if (!(c.blackOilFluid.waterCut >= 0.0)
            || !(c.blackOilFluid.waterCut < 1.0))
            cfFatal("twoFluid: blackOil waterCut must lie in [0, 1)");
        if (!(c.blackOilFluid.waterDensity > 0.0)
            || !std::isfinite(c.blackOilFluid.waterDensity))
            cfFatal("twoFluid: blackOil waterDensity must be positive and"
                    " finite");
        if (!(c.blackOilFluid.waterViscosity > 0.0)
            || !std::isfinite(c.blackOilFluid.waterViscosity))
            cfFatal("twoFluid: blackOil waterViscosity must be positive and"
                    " finite");
        if (!(c.blackOilFluid.surfaceTension >= 0.0)
            || !std::isfinite(c.blackOilFluid.surfaceTension))
            cfFatal("twoFluid: blackOil surfaceTension must be non-negative"
                    " and finite");
        if (!(c.blackOilRelaxation >= 0.0) || !std::isfinite(c.blackOilRelaxation))
            cfFatal("twoFluid: blackOil relaxation must be non-negative and"
                    " finite (0 disables the solution-gas exchange)");
    }

    if (caseDict.has("composition"))
    {
        // G1: named feed components, each with its mole fraction. Loud on
        // unknown names (requireComponent), count outside 2..8, negative
        // fractions and sums further than 1e-8 from 1; within that
        // tolerance the feed is auto-normalised to exactly 1 (documented
        // in TwoFluid.h).
        c.compositionOn = true;
        const Dictionary& cd = caseDict.getDict("composition");
        // 5.431 (T33): opt-in flash -> equation feedback. Not a component, so
        // it must be consumed here and skipped by the mole-fraction loop below.
        if (cd.has("flashFeedback"))
        {
            const Dictionary::Node& fb = cd.find("flashFeedback");
            if (fb.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: composition flashFeedback wants true or false");
            const std::string w = fb.word;
            if (w == "true" || w == "on" || w == "yes") c.compositionFlashFeedback = true;
            else if (w == "false" || w == "off" || w == "no") c.compositionFlashFeedback = false;
            else cfFatal("twoFluid: composition flashFeedback wants true or false, got '" + w + "'");
        }
        // 5.458 (C1): the three-phase switches are options, not components. The
        // aqueous component is named by `waterComponent`, deliberately NOT `water`:
        // a feed is allowed to declare a component called water, and a key that
        // meant both would make `composition { water 0.1; }` unreadable.
        if (cd.has("threePhase"))
        {
            const Dictionary::Node& tp = cd.find("threePhase");
            if (tp.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: composition threePhase wants true or false");
            const std::string w = tp.word;
            if (w == "true" || w == "on" || w == "yes") c.compositionThreePhase = true;
            else if (w == "false" || w == "off" || w == "no") c.compositionThreePhase = false;
            else cfFatal("twoFluid: composition threePhase wants true or false, got '" + w + "'");
        }
        if (cd.has("waterComponent"))
            c.compositionWater = cd.getWord("waterComponent");
        // 5.483 (REALEOS): the gas-phase EOS of the transient closure.
        // `ideal` (default) keeps p = rhoG gasR T; `pengRobinson` prices the
        // cell pressure from the gas density, the section temperature and the
        // gas-phase mole fractions of the last flash with the PR kernel.
        if (cd.has("eos"))
        {
            const Dictionary::Node& en = cd.find("eos");
            if (en.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: composition eos wants a word (ideal or"
                        " pengRobinson)");
            const std::string w = en.word;
            if (w == "ideal") c.compositionRealGas = false;
            else if (w == "pengRobinson") c.compositionRealGas = true;
            else
                cfFatal("twoFluid: composition eos '" + w + "' is not"
                        " recognised (ideal or pengRobinson)");
        }
        // 5.517 (EOSCPL): close the per-cell flash-pressure loop to its fixed
        // point instead of lagging the flash gas composition one step
        if (cd.has("coupledFlash"))
        {
            const Dictionary::Node& cf = cd.find("coupledFlash");
            if (cf.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: composition coupledFlash wants true or false");
            const std::string w = cf.word;
            if (w == "true" || w == "on" || w == "yes") c.compositionCoupledFlash = true;
            else if (w == "false" || w == "off" || w == "no") c.compositionCoupledFlash = false;
            else cfFatal("twoFluid: composition coupledFlash wants true or false, got '" + w + "'");
        }
        // 5.550 (GASCOMP): independent gas-phase composition tracer.
        if (cd.has("gasComposition"))
        {
            const Dictionary::Node& gc = cd.find("gasComposition");
            if (gc.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: composition gasComposition wants true or false");
            const std::string w = gc.word;
            if (w == "true" || w == "on" || w == "yes")
                c.compositionGasPhase = true;
            else if (w == "false" || w == "off" || w == "no")
                c.compositionGasPhase = false;
            else
                cfFatal("twoFluid: composition gasComposition wants true or false,"
                        " got '" + w + "'");
        }
        double sum = 0;
        for (const std::string& key : cd.keys())
        {
            // options, not components (5.431 / 5.458 / 5.483 / 5.516 / 5.517
            // / 5.550)
            if (key == "flashFeedback" || key == "threePhase"
                || key == "waterComponent" || key == "eos"
                || key == "coupledFlash" || key == "zones"
                || key == "gasComposition") continue;
            const Dictionary::Node& node = cd.find(key);
            if (node.kind != Dictionary::Kind::scalar)
                cfFatal("twoFluid: composition entry '" + key + "' must be"
                        " a mole fraction number");
            pvt::requireComponent(key); // unknown names are loud
            if (!(node.scalar >= 0))
                cfFatal("twoFluid: composition entry '" + key + "' has a"
                        " negative mole fraction");
            c.compositionNames.push_back(key);
            c.compositionZ0.push_back(node.scalar);
            sum += node.scalar;
        }
        if (c.compositionNames.size() < 2)
            cfFatal("twoFluid: composition needs at least 2 components");
        if (c.compositionNames.size() > 8)
            cfFatal("twoFluid: composition supports at most 8 components");
        if (std::fabs(sum - 1.0) > 1e-8)
            cfFatal("twoFluid: composition mole fractions must sum to 1"
                    " within 1e-8");
        for (double& z : c.compositionZ0) z /= sum;

        // 5.516 (FLUIDZONE): optional initial fluid zones along the line.
        // Nested block `zones { <name> { from m; to m; <comp> frac; ... } }`.
        // Each zone names a COMPLETE mole-fraction vector over the declared
        // components (same 2..8 set, non-negative, sum within 1e-8 of 1,
        // auto-normalised) and a metric range [from, to] using the same
        // cell-centre convention as initial.fills. Loud refusals here:
        // unknown keys/components, missing components, negative or non-scalar
        // entries, from > to and touching/overlapping ranges; the "covers no
        // section" / double-claim check waits for the constructor where the
        // section centres are known.
        if (cd.has("zones"))
        {
            const Dictionary& zd = cd.getDict("zones");
            if (zd.size() == 0)
                cfFatal("twoFluid: composition zones declares no zone");
            const std::size_t nc = c.compositionNames.size();
            for (const std::string& zname : zd.keys())
            {
                const Dictionary& z = zd.getDict(zname);
                for (const std::string& key : z.keys())
                {
                    bool known = key == "from" || key == "to";
                    for (const std::string& cn : c.compositionNames)
                        if (cn == key) { known = true; break; }
                    if (!known)
                        cfFatal("twoFluid: composition zone '" + zname
                                + "' declares unknown key '" + key
                                + "' (from, to or a declared component)");
                }
                if (!z.has("from") || !z.has("to"))
                    cfFatal("twoFluid: composition zone '" + zname
                            + "' needs from and to (metres along the pipe)");
                if (z.find("from").kind != Dictionary::Kind::scalar
                    || z.find("to").kind != Dictionary::Kind::scalar)
                    cfFatal("twoFluid: composition zone '" + zname
                            + "' from/to must be numbers (metres)");
                TwoFluidZone zone;
                zone.name = zname;
                zone.from = z.getScalar("from");
                zone.to = z.getScalar("to");
                if (!std::isfinite(zone.from) || !std::isfinite(zone.to)
                    || zone.from < 0 || zone.to < zone.from)
                    cfFatal("twoFluid: composition zone '" + zname
                            + "' needs 0 <= from <= to (metres)");
                zone.z.assign(nc, 0.0);
                double zsum = 0;
                for (std::size_t k = 0; k < nc; ++k)
                {
                    const std::string& cn = c.compositionNames[k];
                    if (!z.has(cn))
                        cfFatal("twoFluid: composition zone '" + zname
                                + "' is missing component '" + cn + "'");
                    const Dictionary::Node& zn = z.find(cn);
                    if (zn.kind != Dictionary::Kind::scalar)
                        cfFatal("twoFluid: composition zone '" + zname
                                + "' entry '" + cn
                                + "' must be a mole fraction number");
                    if (!std::isfinite(zn.scalar) || !(zn.scalar >= 0))
                        cfFatal("twoFluid: composition zone '" + zname
                                + "' entry '" + cn
                                + "' has a negative mole fraction");
                    zone.z[k] = zn.scalar;
                    zsum += zn.scalar;
                }
                if (std::fabs(zsum - 1.0) > 1e-8)
                    cfFatal("twoFluid: composition zone '" + zname
                            + "' mole fractions must sum to 1 within 1e-8");
                for (double& zz : zone.z) zz /= zsum;
                c.compositionZones.push_back(zone);
            }
            for (std::size_t a = 0; a < c.compositionZones.size(); ++a)
                for (std::size_t b = a + 1; b < c.compositionZones.size(); ++b)
                {
                    const TwoFluidZone& za = c.compositionZones[a];
                    const TwoFluidZone& zb = c.compositionZones[b];
                    // touching endpoints are allowed (a shared boundary is
                    // harmless: the constructor still rejects any section
                    // centre claimed by two zones)
                    if (za.from < zb.to && zb.from < za.to)
                        cfFatal("twoFluid: composition zones '" + za.name
                                + "' and '" + zb.name + "' overlap");
                }
        }

        // 5.458 (C1): resolve the aqueous component and, when the case carries one,
        // load the activity model the liquid-liquid leg needs. An absent
        // activityModels{} is NOT an error: the decomposition's documented
        // degenerate route returns the two-phase answer exactly, which is what
        // makes `threePhase true` alone a provable no-op.
        if (c.compositionThreePhase)
        {
            if (c.compositionWater.empty())
                cfFatal("twoFluid: composition threePhase needs waterComponent <name>");
            for (std::size_t k = 0; k < c.compositionNames.size(); ++k)
                if (c.compositionNames[k] == c.compositionWater)
                    c.compositionWaterIndex = static_cast<int>(k);
            if (c.compositionWaterIndex < 0)
                cfFatal("twoFluid: composition waterComponent '" + c.compositionWater
                        + "' is not one of the declared components");
            if (caseDict.has("activityModels"))
            {
                pvt::Mixture mix;
                for (std::size_t k = 0; k < c.compositionNames.size(); ++k)
                    mix.add(pvt::requireComponent(c.compositionNames[k]),
                            c.compositionZ0[k]);
                c.compositionActivity
                    = pvt::loadActivityModels(caseDict.getDict("activityModels"), mix);
                c.compositionActivityOn = true;
            }
        }
        else if (!c.compositionWater.empty())
            cfFatal("twoFluid: composition waterComponent is only read with"
                    " threePhase true");
    }

    // 5.549 (TFLZONE): transient fluid zones mapped from PVT dictionary files.
    // `fluidZones { <name> { from m; to m; file "zone.dict"; coupledFlash?; } }`
    // reuses the steady fluidZones{} file convention (fluid pvt compositional
    // composition): each zone's file supplies the complete, normalised
    // mole-fraction vector over the case's composition components, and the
    // zone may override the per-cell coupled/lagged flash route. Loud refusals
    // here: the block without composition{}, blackOil{} or composition.zones,
    // an empty / non-block / unknown-keyed / overlapping zone, missing or
    // non-scalar from/to, reversed or negative range, missing / non-word /
    // empty file, a file that is unreadable, fluid-less, blackoil, constant,
    // tabulated, liveFlash or missing/mismatched/unnormalised components, and
    // coupledFlash true without composition eos pengRobinson. Coverage and
    // double-claim wait for the constructor where the section centres are known.
    if (caseDict.has("fluidZones"))
    {
        if (!c.compositionOn)
            cfFatal("twoFluid: fluidZones needs composition{}: a zone file"
                    " supplies a composition vector for the per-cell flash");
        if (c.blackOilOn)
            cfFatal("twoFluid: fluidZones conflicts with blackOil{}: one"
                    " transient fluid model per deck");
        if (!c.compositionZones.empty())
            cfFatal("twoFluid: fluidZones conflicts with composition zones:"
                    " both claim the initial per-section composition");
        const Dictionary& fz = caseDict.getDict("fluidZones");
        if (fz.size() == 0)
            cfFatal("twoFluid: fluidZones declares no zone");
        for (const std::string& zname : fz.keys())
        {
            if (fz.find(zname).kind != Dictionary::Kind::block)
                cfFatal("twoFluid: fluidZones entry '" + zname
                        + "' must be a block (from, to, file, coupledFlash)");
            const Dictionary& z = fz.getDict(zname);
            for (const std::string& key : z.keys())
            {
                if (key == "from" || key == "to" || key == "file"
                    || key == "coupledFlash")
                    continue;
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' declares unknown key '" + key
                        + "' (from, to, file, coupledFlash)");
            }
            if (!z.has("from") || !z.has("to"))
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' needs from and to (metres along the pipe)");
            if (z.find("from").kind != Dictionary::Kind::scalar
                || z.find("to").kind != Dictionary::Kind::scalar)
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' from/to must be numbers (metres)");
            TwoFluidFluidZone zone;
            zone.name = zname;
            zone.from = z.getScalar("from");
            zone.to = z.getScalar("to");
            if (!std::isfinite(zone.from) || !std::isfinite(zone.to)
                || zone.from < 0 || zone.to < zone.from)
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' needs 0 <= from <= to (metres)");
            if (!z.has("file"))
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' needs file (a dictionary carrying fluid pvt"
                        " compositional)");
            const Dictionary::Node& fn = z.find("file");
            if (fn.kind != Dictionary::Kind::word)
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' file must be a quoted path");
            zone.file = fn.word;
            if (zone.file.empty())
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' file must be a non-empty path");
            if (z.has("coupledFlash"))
            {
                const Dictionary::Node& cn = z.find("coupledFlash");
                if (cn.kind != Dictionary::Kind::word)
                    cfFatal("twoFluid: fluidZones zone '" + zname
                            + "' coupledFlash wants true or false");
                const std::string w = cn.word;
                if (w == "true" || w == "on" || w == "yes")
                    zone.coupledFlash = 1;
                else if (w == "false" || w == "off" || w == "no")
                    zone.coupledFlash = 0;
                else
                    cfFatal("twoFluid: fluidZones zone '" + zname
                            + "' coupledFlash wants true or false, got '"
                            + w + "'");
            }
            if (zone.coupledFlash == 1 && !c.compositionRealGas)
                cfFatal("twoFluid: fluidZones zone '" + zname
                        + "' coupledFlash true needs composition eos"
                        " pengRobinson: the fixed point closes the PR pressure"
                        " against the per-cell flash");
            loadTwoFluidZoneFile(zname, zone.file, c, zone);
            c.fluidZones.push_back(zone);
        }
        for (std::size_t a = 0; a < c.fluidZones.size(); ++a)
            for (std::size_t b = a + 1; b < c.fluidZones.size(); ++b)
            {
                const TwoFluidFluidZone& za = c.fluidZones[a];
                const TwoFluidFluidZone& zb = c.fluidZones[b];
                if (za.from < zb.to && zb.from < za.to)
                    cfFatal("twoFluid: fluidZones zones '" + za.name
                            + "' and '" + zb.name + "' overlap");
            }
    }

    // 5.519 (DISTFEED): distributed feed sources along the line.
    // `feed { <name> { from m; to m; liquidRate?; gasRate?; waterFraction?;
    // <comp> frac ... } }`. Every section whose centre lies in [from, to]
    // receives the source split by length. Loud refusals here: empty block,
    // unknown keys (from/to, liquidRate, gasRate, waterFraction or a declared
    // component), missing from/to, non-scalar or out-of-range values, negative
    // rates, waterFraction outside [0,1], gasRate without the gas EOS, an
    // incomplete or unnormalised component vector when composition{} is
    // declared, component keys when it is not, and overlapping metric ranges.
    // Coverage / double-claim waits for the constructor where the centres are
    // known.
    if (caseDict.has("feed"))
    {
        c.distFeedOn = true;
        const Dictionary& fdDict = caseDict.getDict("feed");
        if (fdDict.size() == 0)
            cfFatal("twoFluid: feed declares no source");
        const std::size_t nc = c.compositionNames.size();
        for (const std::string& fname : fdDict.keys())
        {
            const Dictionary& f = fdDict.getDict(fname);
            for (const std::string& key : f.keys())
            {
                bool known = key == "from" || key == "to"
                          || key == "liquidRate" || key == "gasRate"
                          || key == "waterFraction" || key == "liquidVelocity"
                          || key == "gasVelocity" || key == "temperature";
                if (c.compositionOn)
                    for (const std::string& cn : c.compositionNames)
                        if (cn == key) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' declares unknown key '" + key
                            + "' (from, to, liquidRate, gasRate,"
                              " waterFraction, liquidVelocity, gasVelocity,"
                              " temperature or a declared component)");
            }
            if (!f.has("from") || !f.has("to"))
                cfFatal("twoFluid: feed source '" + fname
                        + "' needs from and to (metres along the pipe)");
            if (f.find("from").kind != Dictionary::Kind::scalar
                || f.find("to").kind != Dictionary::Kind::scalar)
                cfFatal("twoFluid: feed source '" + fname
                        + "' from/to must be numbers (metres)");
            TwoFluidDistFeed src;
            src.name = fname;
            src.from = f.getScalar("from");
            src.to = f.getScalar("to");
            if (!std::isfinite(src.from) || !std::isfinite(src.to)
                || src.from < 0 || src.to < src.from)
                cfFatal("twoFluid: feed source '" + fname
                        + "' needs 0 <= from <= to (metres)");
            if (!f.has("liquidRate") && !f.has("gasRate"))
                cfFatal("twoFluid: feed source '" + fname
                        + "' needs liquidRate and/or gasRate");
            auto rateOf = [&](const char* key, double& out) {
                if (!f.has(key)) return;
                const Dictionary::Node& n = f.find(key);
                if (n.kind != Dictionary::Kind::scalar)
                    cfFatal("twoFluid: feed source '" + fname + "' " + key
                            + " must be a number");
                if (!std::isfinite(n.scalar) || n.scalar < 0)
                    cfFatal("twoFluid: feed source '" + fname + "' " + key
                            + " must be non-negative and finite");
                out = n.scalar;
            };
            rateOf("liquidRate", src.liquidRate);
            rateOf("gasRate", src.gasRate);
            if (f.has("waterFraction"))
            {
                const Dictionary::Node& n = f.find("waterFraction");
                if (n.kind != Dictionary::Kind::scalar)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' waterFraction must be a number");
                if (!std::isfinite(n.scalar) || n.scalar < 0 || n.scalar > 1)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' waterFraction must lie in [0, 1]");
                src.waterFraction = n.scalar;
            }
            // 5.551 (FEEDSRC): optional distributed momentum/energy sources.
            // liquidVelocity/gasVelocity are the axial velocities (m/s) the
            // injected liquid/gas mass carries into the lumped mixture
            // momentum row; temperature (K) is the injection temperature of
            // the fed mass entering the thermal solve.
            auto velOf = [&](const char* key, double& out, bool& decl) {
                if (!f.has(key)) return;
                const Dictionary::Node& n = f.find(key);
                if (n.kind != Dictionary::Kind::scalar)
                    cfFatal("twoFluid: feed source '" + fname + "' " + key
                            + " must be a number (m/s)");
                if (!std::isfinite(n.scalar))
                    cfFatal("twoFluid: feed source '" + fname + "' " + key
                            + " must be finite");
                out = n.scalar;
                decl = true;
            };
            velOf("liquidVelocity", src.liquidVelocity,
                  src.liquidVelocityDeclared);
            velOf("gasVelocity", src.gasVelocity, src.gasVelocityDeclared);
            if (src.liquidVelocity != 0.0 && !(src.liquidRate > 0.0))
                cfFatal("twoFluid: feed source '" + fname
                        + "' liquidVelocity needs a positive liquidRate");
            if (src.gasVelocity != 0.0 && !(src.gasRate > 0.0))
                cfFatal("twoFluid: feed source '" + fname
                        + "' gasVelocity needs a positive gasRate");
            if (f.has("temperature"))
            {
                const Dictionary::Node& n = f.find("temperature");
                if (n.kind != Dictionary::Kind::scalar)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' temperature must be a number (K)");
                if (!std::isfinite(n.scalar) || !(n.scalar > 0.0))
                    cfFatal("twoFluid: feed source '" + fname
                            + "' temperature must be positive and finite (K)");
                src.temperature = n.scalar;
                src.temperatureDeclared = true;
            }
            if (src.temperatureDeclared)
            {
                if (!c.thermalOn)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' temperature needs thermal{}: the injected"
                              " mass enters the thermal solve");
                if (c.thermal.phaseThermalOn)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' temperature conflicts with thermal"
                              " phaseThermal: the two-temperature solve has"
                              " no feed source row");
            }
            if (src.gasRate > 0 && !(c.fluid.gasR > 0))
                cfFatal("twoFluid: feed source '" + fname + "' gasRate needs"
                        " the gas EOS (fluid gasR > 0): the closure prices a"
                        " gas inventory");
            if (c.compositionOn)
            {
                src.z.assign(nc, 0.0);
                double zsum = 0;
                for (std::size_t k = 0; k < nc; ++k)
                {
                    const std::string& cn = c.compositionNames[k];
                    if (!f.has(cn))
                        cfFatal("twoFluid: feed source '" + fname
                                + "' is missing component '" + cn + "'");
                    const Dictionary::Node& zn = f.find(cn);
                    if (zn.kind != Dictionary::Kind::scalar)
                        cfFatal("twoFluid: feed source '" + fname
                                + "' entry '" + cn
                                + "' must be a mole fraction number");
                    if (!std::isfinite(zn.scalar) || !(zn.scalar >= 0))
                        cfFatal("twoFluid: feed source '" + fname
                                + "' entry '" + cn
                                + "' has a negative mole fraction");
                    src.z[k] = zn.scalar;
                    zsum += zn.scalar;
                }
                if (std::fabs(zsum - 1.0) > 1e-8)
                    cfFatal("twoFluid: feed source '" + fname
                            + "' mole fractions must sum to 1 within 1e-8");
                for (double& zz : src.z) zz /= zsum;
            }
            c.distFeeds.push_back(src);
        }
        for (std::size_t a = 0; a < c.distFeeds.size(); ++a)
            for (std::size_t b = a + 1; b < c.distFeeds.size(); ++b)
            {
                const TwoFluidDistFeed& za = c.distFeeds[a];
                const TwoFluidDistFeed& zb = c.distFeeds[b];
                if (za.from < zb.to && zb.from < za.to)
                    cfFatal("twoFluid: feed sources '" + za.name + "' and '"
                            + zb.name + "' overlap");
            }
    }

    // 5.527 (GLTRANS): transient gas lift on a serial wellbore - one lumped
    // casing volume feeding a 5.89 IPO valve at `at` that injects gas mass
    // into the containing cell. Every key is read loudly; undeclared keeps
    // every existing output byte for byte.
    if (caseDict.has("gasLift"))
    {
        const Dictionary& gd = caseDict.getDict("gasLift");
        static const char* kLiftKeys[] = {"at", "casingVolume",
                                          "casingTemperature",
                                          "casingPressure", "supplyRate",
                                          "domePressure", "areaRatio",
                                          "springPressure", "portArea",
                                          "dischargeCoeff", "kappa"};
        for (const std::string& key : gd.keys())
        {
            bool known = false;
            for (const char* w : kLiftKeys)
                if (key == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: gasLift declares unknown key '" + key
                        + "' (at, casingVolume, casingTemperature,"
                          " casingPressure, supplyRate, domePressure,"
                          " areaRatio, springPressure, portArea,"
                          " dischargeCoeff, kappa)");
        }
        auto readScalar = [&](const char* key, bool required,
                              double& out) -> void
        {
            if (!gd.has(key))
            {
                if (required)
                    cfFatal(std::string("twoFluid: gasLift needs ")
                            + key);
                return;
            }
            const Dictionary::Node& n = gd.find(key);
            if (n.kind != Dictionary::Kind::scalar)
                cfFatal(std::string("twoFluid: gasLift ") + key
                        + " must be a number");
            if (!std::isfinite(n.scalar))
                cfFatal(std::string("twoFluid: gasLift ") + key
                        + " must be finite");
            out = n.scalar;
        };
        TwoFluidGasLift gl;
        readScalar("at", true, gl.at);
        readScalar("casingVolume", true, gl.casingVolume);
        readScalar("casingTemperature", true, gl.casingTemperature);
        readScalar("casingPressure", true, gl.casingPressure);
        readScalar("supplyRate", true, gl.supplyRate);
        readScalar("domePressure", true, gl.domePressure);
        readScalar("areaRatio", true, gl.areaRatio);
        readScalar("springPressure", false, gl.springPressure);
        readScalar("portArea", true, gl.portArea);
        readScalar("dischargeCoeff", true, gl.dischargeCoeff);
        readScalar("kappa", true, gl.kappa);
        if (!(gl.at >= 0.0))
            cfFatal("twoFluid: gasLift at must be non-negative (metres"
                    " along the pipe)");
        if (!(gl.casingVolume > 0.0))
            cfFatal("twoFluid: gasLift casingVolume must be positive");
        if (!(gl.casingTemperature > 0.0))
            cfFatal("twoFluid: gasLift casingTemperature must be positive");
        if (!(gl.casingPressure > 0.0))
            cfFatal("twoFluid: gasLift casingPressure must be positive"
                    " (absolute)");
        if (!(gl.supplyRate >= 0.0))
            cfFatal("twoFluid: gasLift supplyRate must be non-negative");
        if (!(gl.domePressure > 0.0))
            cfFatal("twoFluid: gasLift domePressure must be positive"
                    " (absolute)");
        if (!(gl.areaRatio > 0.0 && gl.areaRatio < 1.0))
            cfFatal("twoFluid: gasLift areaRatio must lie in (0, 1)");
        if (!(gl.springPressure >= 0.0))
            cfFatal("twoFluid: gasLift springPressure must be non-negative");
        if (!(gl.portArea > 0.0))
            cfFatal("twoFluid: gasLift portArea must be positive");
        if (!(gl.dischargeCoeff > 0.0 && gl.dischargeCoeff <= 1.0))
            cfFatal("twoFluid: gasLift dischargeCoeff must lie in (0, 1]");
        if (!(gl.kappa > 1.0))
            cfFatal("twoFluid: gasLift kappa must exceed 1");
        if (!(c.fluid.gasR > 0.0))
            cfFatal("twoFluid: gasLift needs the gas EOS (fluid gasR > 0)");
        c.gasLiftOn = true;
        c.gasLift = gl;
    }

    // J3 (5.451): the flash -> holdup closure. Every key read loudly; it
    // consumes the per-cell PR flash, so a composition{} feed is required.
    if (caseDict.has("massTransfer"))
    {
        const Dictionary& md = caseDict.getDict("massTransfer");
        static const char* kMassKeys[] = {"relaxation", "implicit",
                                          "latentHeat", "momentum"};
        for (const std::string& k : md.keys())
        {
            bool known = false;
            for (const char* w : kMassKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: massTransfer declares unknown key '" + k
                        + "' (relaxation, implicit, latentHeat, momentum)");
        }
        c.massTransferOn = true;
        c.massTransferTau = md.getScalar("relaxation");
        if (!(c.massTransferTau > 0.0))
            cfFatal("twoFluid: massTransfer relaxation needs a positive"
                    " relaxation time");
        // 5.487 (MTFULL): the three complete-closure keys, each opt-in and
        // each only altering the deck that names it
        c.massTransferImplicit = false;
        if (md.has("implicit"))
        {
            const std::string w = md.getWord("implicit");
            if (w == "true") c.massTransferImplicit = true;
            else if (w == "false") c.massTransferImplicit = false;
            else cfFatal("twoFluid: massTransfer implicit must be true or"
                         " false");
        }
        c.massTransferLatentHeat = 0.0;
        if (md.has("latentHeat"))
        {
            c.massTransferLatentHeat = md.getScalar("latentHeat");
            if (!(c.massTransferLatentHeat > 0.0))
                cfFatal("twoFluid: massTransfer latentHeat needs a positive"
                        " specific enthalpy (J/kg)");
            if (!c.thermalOn)
                cfFatal("twoFluid: massTransfer latentHeat needs thermal{}:"
                        " the latent heat enters the section temperature"
                        " equation");
        }
        c.massTransferMomentum = false;
        if (md.has("momentum"))
        {
            const std::string w = md.getWord("momentum");
            if (w == "true") c.massTransferMomentum = true;
            else if (w == "false") c.massTransferMomentum = false;
            else cfFatal("twoFluid: massTransfer momentum must be true or"
                         " false");
        }
        if (c.massTransferMomentum && !c.massTransferImplicit)
            cfFatal("twoFluid: massTransfer momentum needs implicit true:"
                    " the phase momentum exchange enters the Newton rows");
        if (!c.compositionOn)
            cfFatal("twoFluid: massTransfer closes the composition flash"
                    " loop: declare a composition{} feed");
        if (c.networkMode)
            cfFatal("twoFluid: massTransfer is a serial-row feature: the"
                    " branch network row carries no comp report columns for"
                    " the closed loop yet");
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: massTransfer re-prices the EOS pressure with"
                    " the transferred mass: declare the gas EOS (gasR)");
    }

    if (caseDict.has("slug"))
    {
        c.slugOn = true;
        const Dictionary& sd = caseDict.getDict("slug");
        c.slug.alphaThreshold = sd.getScalarOr("alphaThreshold", 0.5);
        c.slug.minLength = sd.getScalarOr("minLength", 0.0);
        if (c.slug.alphaThreshold <= 0 || c.slug.alphaThreshold >= 1)
            cfFatal("twoFluid: slug alphaThreshold must be in (0, 1)");
        if (c.slug.minLength < 0)
            cfFatal("twoFluid: negative slug minLength");
    }

    if (caseDict.has("terrain"))
    {
        c.terrainOn = true;
        const Dictionary& td = caseDict.getDict("terrain");
        c.terrain.minDepth = td.getScalarOr("minDepth", 0.0);
        if (c.terrain.minDepth < 0)
            cfFatal("twoFluid: negative terrain minDepth");
        c.terrain.slugVelocity = td.getScalarOr("slugVelocity", 0.0);
        if (c.terrain.slugVelocity < 0)
            cfFatal("twoFluid: negative terrain slugVelocity");
        if (td.has("dynamicUs"))
        {
            const std::string w = td.getWord("dynamicUs");
            if (w == "true") c.terrain.dynamicUs = true;
            else if (w == "false") c.terrain.dynamicUs = false;
            else cfFatal("twoFluid: terrain dynamicUs must be true or false");
        }
        c.terrain.gasCapTime = td.getScalarOr("gasCapTime", 0.0);
        c.terrain.maxSlugVelocity = td.getScalarOr("maxSlugVelocity", 0.0);
        // 5.455 (J7): the migration-velocity law and the front/rear exchange.
        if (td.has("migrate"))
        {
            const std::string w = td.getWord("migrate");
            if (w == "kinematic") c.terrain.migrate = 0;
            else if (w == "mechanistic") c.terrain.migrate = 1;
            else cfFatal("twoFluid: unknown terrain migrate '" + w
                         + "' (kinematic or mechanistic)");
        }
        c.terrain.driftC0 = td.getScalarOr("driftC0", 1.2);
        c.terrain.driftCo = td.getScalarOr("driftCo", 0.35);
        if (td.has("driftAngle"))
        {
            const std::string w = td.getWord("driftAngle");
            if (w == "incline") c.terrain.driftFull = false;
            else if (w == "full") c.terrain.driftFull = true;
            else cfFatal("twoFluid: unknown terrain driftAngle '" + w
                         + "' (incline or full)");
        }
        c.terrain.sigma = td.getScalarOr("sigma", 0.0);
        if (td.has("exchange"))
        {
            const std::string w = td.getWord("exchange");
            if (w == "true") c.terrain.exchange = true;
            else if (w == "false") c.terrain.exchange = false;
            else cfFatal("twoFluid: terrain exchange must be true or false");
        }
        c.terrain.depositRate = td.getScalarOr("depositRate", 0.0);
        c.terrain.filmFloor = td.getScalarOr("filmFloor", 0.0);
        if (c.terrain.filmFloor < 0.0 || c.terrain.filmFloor >= 1.0)
            cfFatal("twoFluid: terrain filmFloor must be in [0, 1)");
        if (c.terrain.migrate == 1)
        {
            if (c.terrain.dynamicUs)
                cfFatal("twoFluid: terrain migrate mechanistic and dynamicUs are"
                        " two velocity laws - declare one");
            if (c.terrain.slugVelocity <= 0)
                cfFatal("twoFluid: terrain migrate mechanistic needs a positive"
                        " slugVelocity gate (the cycle switch; the mechanistic"
                        " law replaces its VALUE, not its role)");
            if (!(c.terrain.driftC0 > 0) || !(c.terrain.driftCo > 0))
                cfFatal("twoFluid: terrain driftC0/driftCo must be positive");
            if (c.terrain.sigma < 0)
                cfFatal("twoFluid: negative terrain sigma");
        }
        if (c.terrain.exchange && !(c.terrain.depositRate > 0))
            cfFatal("twoFluid: terrain exchange needs a positive depositRate"
                    " (the rear-shedding rate constant, 1/s) - the kernel"
                    " carries no deposition correlation to fall back on");
        if (c.terrain.dynamicUs)
        {
            if (c.terrain.slugVelocity <= 0)
                cfFatal("twoFluid: terrain dynamicUs needs a positive"
                        " slugVelocity gate (the cycle switch)");
            if (!(c.terrain.gasCapTime > 0))
                cfFatal("twoFluid: terrain dynamicUs needs a positive"
                        " gasCapTime");
            if (c.terrain.maxSlugVelocity < 0)
                cfFatal("twoFluid: negative terrain maxSlugVelocity");
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: terrain dynamicUs reads the gas-cap EOS"
                        " pressure but no gasR is declared");
        }
    }

    if (caseDict.has("slugTracking"))
    {
        // O2 (5.161): Lagrangian slug tracking. The block is opt-in and
        // enable false (or no block at all) leaves the run byte-identical.
        const Dictionary& sd = caseDict.getDict("slugTracking");
        bool enable = true;
        if (sd.has("enable"))
        {
            const std::string w = sd.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: slugTracking enable must be true or false");
        }
        c.slugTracking.alphaThreshold = sd.getScalarOr("alphaThreshold", 0.5);
        c.slugTracking.minLength = sd.getScalarOr("minLength", 0.0);
        if (c.slugTracking.alphaThreshold <= 0
            || c.slugTracking.alphaThreshold >= 1)
            cfFatal("twoFluid: slugTracking alphaThreshold must be in (0, 1)");
        if (c.slugTracking.minLength < 0)
            cfFatal("twoFluid: negative slugTracking minLength");
        const std::string mode = sd.getWordOr("velocityMode", "constant");
        if (mode == "constant") c.slugTracking.velocityMode = 0;
        else if (mode == "gasCap") c.slugTracking.velocityMode = 1;
        else cfFatal("twoFluid: unknown slugTracking velocityMode '" + mode
                     + "' (constant or gasCap)");
        // E7b (5.182): opt-in Bendiksen front closure. Declaring
        // frontClosure bendiksen replaces the declared velocityMode law
        // with v_front = C0 v_m + V_d (Bendiksen 1984, turbulent branch;
        // source and applicability in TwoFluidSlugTracking). The two laws
        // are mutually exclusive: any legacy front-velocity declaration
        // alongside bendiksen is rejected loudly, so a run either rides a
        // fully declared migration law or the closure, never a mixture.
        if (sd.has("frontClosure"))
        {
            const std::string fc = sd.getWord("frontClosure");
            if (fc == "bendiksen")
            {
                if (sd.has("velocityMode"))
                    cfFatal("twoFluid: slugTracking frontClosure bendiksen"
                            " is mutually exclusive with velocityMode (the"
                            " Bendiksen closure replaces the declared"
                            " migration law)");
                if (sd.has("slugVelocity"))
                    cfFatal("twoFluid: slugTracking frontClosure bendiksen"
                            " is mutually exclusive with slugVelocity");
                if (sd.has("gasCapTime"))
                    cfFatal("twoFluid: slugTracking frontClosure bendiksen"
                            " is mutually exclusive with gasCapTime (no"
                            " gas-cap state rides a Bendiksen front)");
                if (sd.has("maxSlugVelocity"))
                    cfFatal("twoFluid: slugTracking frontClosure bendiksen"
                            " is mutually exclusive with maxSlugVelocity"
                            " (the clamp belongs to the gasCap law)");
                c.slugTracking.bendiksenC0 = sd.getScalarOr("C0", 1.2);
                if (!(c.slugTracking.bendiksenC0 > 0))
                    cfFatal("twoFluid: slugTracking Bendiksen C0 must be"
                            " positive");
                if (sd.has("driftVelocity"))
                {
                    c.slugTracking.bendiksenVd
                        = sd.getScalarOr("driftVelocity", 0.0);
                    c.slugTracking.bendiksenVdDeclared = true;
                }
                if (!(c.fluid.rhoL > c.fluid.rhoG))
                    cfFatal("twoFluid: slugTracking Bendiksen drift needs"
                            " rhoL > rhoG");
                c.slugTracking.frontMode = 1;
            }
            else
                cfFatal("twoFluid: unknown slugTracking frontClosure '"
                        + fc + "' (bendiksen is the only closure this"
                               " build ships)");
        }
        c.slugTracking.slugVelocity = sd.getScalarOr("slugVelocity", 0.0);
        if (c.slugTracking.slugVelocity < 0)
            cfFatal("twoFluid: negative slugTracking slugVelocity");
        c.slugTracking.gasCapTime = sd.getScalarOr("gasCapTime", 0.0);
        c.slugTracking.maxSlugVelocity = sd.getScalarOr("maxSlugVelocity", 0.0);
        if (c.slugTracking.frontMode == 1)
        {
            // the Bendiksen closure owns the front; the legacy modes'
            // required declarations do not apply (and were rejected above
            // if present)
        }
        else if (c.slugTracking.velocityMode == 0)
        {
            if (!(c.slugTracking.slugVelocity > 0))
                cfFatal("twoFluid: slugTracking constant mode needs a"
                        " positive slugVelocity");
        }
        else
        {
            if (!(c.slugTracking.gasCapTime > 0))
                cfFatal("twoFluid: slugTracking gasCap mode needs a positive"
                        " gasCapTime (the cap-pressure relaxation)");
            if (c.slugTracking.maxSlugVelocity < 0)
                cfFatal("twoFluid: negative slugTracking maxSlugVelocity");
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: slugTracking gasCap mode reads the gas-cap"
                        " EOS pressure but no gasR is declared");
        }
        // E7b (5.182): opt-in SLUG/FILM cell partition, reported as a
        // `zone` key on every cell row. Purely diagnostic over the
        // tracking state; enable false keeps the whole block (zoning
        // included) inert and the run byte-identical.
        if (sd.has("zoning"))
        {
            const std::string zw = sd.getWord("zoning");
            if (zw == "true") c.slugTracking.zoning = true;
            else if (zw == "false") c.slugTracking.zoning = false;
            else cfFatal("twoFluid: slugTracking zoning must be true or"
                         " false");
        }
        // 5.474 (F1): opt-in SLUGCALC statistics output. The app accumulates
        // the event ledger (GEN/MERGE/OUT) into Mean Slug Volume/Length and
        // Frequency on a `slugStats` line; default off keeps every existing
        // report byte-identical. Declaring it while the block is disabled
        // would silently ask for statistics no march produces: refused.
        if (sd.has("statsOut"))
        {
            const std::string sw = sd.getWord("statsOut");
            if (sw == "true") c.slugTracking.statsOut = true;
            else if (sw == "false") c.slugTracking.statsOut = false;
            else cfFatal("twoFluid: slugTracking statsOut must be true or"
                         " false");
        }
        if (c.slugTracking.statsOut && !enable)
            cfFatal("twoFluid: slugTracking statsOut needs an enabled"
                    " slugTracking block (enable false produces no event"
                    " ledger to average)");
        c.slugTrackingOn = enable;
    }

    if (caseDict.has("slugCapture"))
    {
        // 5.533 (SLUGCAP): complete sub-cell slug capture. The block is
        // opt-in and enable false (or no block at all) leaves the run
        // byte-identical.
        const Dictionary& cd = caseDict.getDict("slugCapture");
        bool enable = true;
        if (cd.has("enable"))
        {
            const std::string w = cd.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: slugCapture enable must be true or false");
        }
        c.slugCapture.alphaThreshold = cd.getScalarOr("alphaThreshold", 0.5);
        c.slugCapture.minLength = cd.getScalarOr("minLength", 0.5);
        if (c.slugCapture.alphaThreshold <= 0.0
            || c.slugCapture.alphaThreshold >= 1.0)
            cfFatal("twoFluid: slugCapture alphaThreshold must be in (0, 1)");
        if (c.slugCapture.minLength < 0.0)
            cfFatal("twoFluid: negative slugCapture minLength");
        c.slugCaptureOn = enable;
    }

    if (caseDict.has("purgeWave"))
    {
        // O3 (5.162): the distributed riser purge (blowdown) wave. The
        // block is opt-in and enable false (or no block at all) leaves the
        // run byte-identical.
        const Dictionary& pd = caseDict.getDict("purgeWave");
        bool enable = true;
        if (pd.has("enable"))
        {
            const std::string w = pd.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: purgeWave enable must be true or false");
        }
        c.purgeWave.triggerFactor = pd.getScalarOr("triggerFactor", 1.0);
        if (!(c.purgeWave.triggerFactor > 0))
            cfFatal("twoFluid: purgeWave triggerFactor must be positive");
        c.purgeWave.continuityAlpha = pd.getScalarOr("continuityAlpha", 0.5);
        if (c.purgeWave.continuityAlpha <= 0
            || c.purgeWave.continuityAlpha >= 1)
            cfFatal("twoFluid: purgeWave continuityAlpha must be in (0, 1)");
        c.purgeWave.alphaResidual = pd.getScalarOr("alphaResidual", 0.05);
        if (c.purgeWave.alphaResidual < 0 || c.purgeWave.alphaResidual >= 1)
            cfFatal("twoFluid: purgeWave alphaResidual must be in [0, 1)");
        if (c.purgeWave.alphaResidual >= c.purgeWave.continuityAlpha)
            cfFatal("twoFluid: purgeWave alphaResidual must stay below"
                    " continuityAlpha (a blown-dry column must not"
                    " re-trigger as continuous)");
        const std::string mode = pd.getWordOr("waveMode", "closed");
        if (mode == "closed") c.purgeWave.waveMode = 0;
        else if (mode == "constant") c.purgeWave.waveMode = 1;
        else cfFatal("twoFluid: unknown purgeWave waveMode '" + mode
                     + "' (closed or constant)");
        c.purgeWave.uWave = pd.getScalarOr("uWave", 0.0);
        if (c.purgeWave.uWave < 0)
            cfFatal("twoFluid: negative purgeWave uWave");
        if (c.purgeWave.waveMode == 1 && !(c.purgeWave.uWave > 0))
            cfFatal("twoFluid: purgeWave constant mode needs a positive"
                    " uWave");
        c.purgeWave.gasCapTime = pd.getScalarOr("gasCapTime", 0.0);
        if (!(c.purgeWave.gasCapTime > 0))
            cfFatal("twoFluid: purgeWave needs a positive gasCapTime"
                    " (the cap-pressure relaxation)");
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: purgeWave reads the gas-cap EOS pressure"
                    " but no gasR is declared");
        c.purgeWave.maxCycles =
            static_cast<int>(pd.getScalarOr("maxCycles", 0.0));
        if (c.purgeWave.maxCycles < 0)
            cfFatal("twoFluid: negative purgeWave maxCycles");
        c.purgeWave.riserStart = pd.getScalarOr("riserStart", 0.0);
        c.purgeWave.riserEnd = pd.getScalarOr("riserEnd", 0.0);
        if (c.purgeWave.riserStart < 0)
            cfFatal("twoFluid: negative purgeWave riserStart");
        if (c.purgeWave.riserEnd < 0)
            cfFatal("twoFluid: negative purgeWave riserEnd");
        if (c.purgeWave.riserEnd > 0
            && c.purgeWave.riserEnd <= c.purgeWave.riserStart)
            cfFatal("twoFluid: purgeWave riserEnd must exceed riserStart");
        c.purgeWaveOn = enable;
    }

    if (caseDict.has("pigging"))
    {
        // E6 (5.176): reduced 1D pig tracking. The block is opt-in and
        // enable false (or no block at all) leaves the run byte-identical.
        const Dictionary& gd = caseDict.getDict("pigging");
        bool enable = true;
        if (gd.has("enable"))
        {
            const std::string w = gd.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: pigging enable must be true or false");
        }
        c.pigging.startX = gd.getScalarOr("startX", 0.0);
        c.pigging.endX = gd.getScalarOr("endX", 0.0);
        c.pigging.pigVelocity = gd.getScalarOr("pigVelocity", 0.0);
        c.pigging.blockage = gd.getScalarOr("blockage", 0.0);
        c.pigging.pushEfficiency = gd.getScalarOr("pushEfficiency", 0.0);
        c.pigging.frontCapacity = gd.getScalarOr("frontCapacity", 0.0);
        if (c.pigging.startX < 0)
            cfFatal("twoFluid: negative pigging startX");
        if (c.pigging.endX < 0)
            cfFatal("twoFluid: negative pigging endX");
        if (c.pigging.endX > 0 && c.pigging.endX <= c.pigging.startX)
            cfFatal("twoFluid: pigging endX must exceed startX");
        if (c.pigging.pigVelocity < 0)
            cfFatal("twoFluid: negative pigging pigVelocity");
        if (c.pigging.blockage < 0 || c.pigging.blockage >= 1.0)
            cfFatal("twoFluid: pigging blockage must be in [0, 1)");
        if (c.pigging.pushEfficiency < 0 || c.pigging.pushEfficiency > 1.0)
            cfFatal("twoFluid: pigging pushEfficiency must be in [0, 1]");
        if (!(c.pigging.frontCapacity > 0))
            cfFatal("twoFluid: pigging needs a positive frontCapacity");
        if (enable && !(c.pigging.pigVelocity > 0))
            cfFatal("twoFluid: pigging needs a positive pigVelocity");
        c.piggingOn = enable;
    }

    if (caseDict.has("acoustics"))
    {
        // E7c (5.183): linear along-the-line pressure-wave acoustics for
        // the EOS mode. The block is opt-in and enable false (or no block
        // at all) leaves the run byte-identical. Model, source and the
        // honest applicability boundary live in the TwoFluid.h class
        // documentation; the declared values are validated here, loudly.
        const Dictionary& ad = caseDict.getDict("acoustics");
        // every key read loudly: a typo in a wave-speed key would otherwise
        // buy a silently different acoustic medium
        static const char* kAcKeys[] = {"enable",  "initialGauge", "soundSpeed",
                                        "aModel",  "liquidSoundSpeed", "cfl",
                                        "openEnd", "implicit",
                                        "nonlinear", "pulseWidth",
                                        "pulseCentre", "pulseMode",
                                        "reliefWriteBack"};
        for (const std::string& k : ad.keys())
        {
            bool known = false;
            for (const char* w : kAcKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: acoustics declares unknown key '" + k
                        + "'");
        }
        bool enable = true;
        if (ad.has("enable"))
        {
            const std::string w = ad.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: acoustics enable must be true or"
                         " false");
        }
        c.acoustics.initialGauge = ad.getScalarOr("initialGauge", 0.0);
        // 5.454 (J6): the sign rule moved down into the enable guard, because a
        // NEGATIVE amplitude is legitimate as a rarefaction PULSE on the
        // nonlinear arm (and that deck is exactly where the linear layer's sign
        // symmetry fails); a negative UNIFORM perturbation is still nonsense.
        c.acoustics.soundSpeed = ad.getScalarOr("soundSpeed", 0.0);
        if (c.acoustics.soundSpeed < 0)
            cfFatal("twoFluid: acoustics soundSpeed must be positive"
                    " (0 selects the model path of aModel: the default"
                    " twoPhase Wood mixture speed, the legacy pure-gas"
                    " eos speed, or Wood's full mixture speed)");
        // wave-speed model: the default twoPhase rides Wood's mixture law
        // with an incompressible liquid when aL is not declared; "eos" is
        // the legacy pure-gas-everywhere path, "wood" the full mixture law
        // with a required declared aL. A declared word is read loudly;
        // unknown words are refused, not ignored.
        if (ad.has("aModel"))
        {
            const std::string w = ad.getWord("aModel");
            if (w == "eos") c.acoustics.aModel = "eos";
            else if (w == "wood") c.acoustics.aModel = "wood";
            else if (w == "twoPhase") c.acoustics.aModel = "twoPhase";
            else cfFatal("twoFluid: unknown acoustics aModel '" + w
                         + "' (twoPhase, eos or wood)");
        }
        if (ad.has("liquidSoundSpeed"))
        {
            c.acoustics.liquidSoundSpeed
                = ad.getScalarOr("liquidSoundSpeed", 0.0);
            if (!(c.acoustics.liquidSoundSpeed > 0))
                cfFatal("twoFluid: acoustics liquidSoundSpeed must be"
                        " positive (it is the LIQUID phase sound speed"
                        " aL of Wood's equation; the kernel invents no"
                        " liquid EOS to derive it)");
        }
        // the declared wholesale override and the full Wood mixture model
        // are mutually exclusive: soundSpeed replaces the wave speed
        // wholesale, aModel wood derives it - declaring both is a
        // contradiction, and a wood declaration without aL has nothing
        // to derive from (the liquid sound speed is not invented). The
        // default twoPhase model needs no aL (incompressible liquid) and
        // a declared soundSpeed simply overrides it.
        if (c.acoustics.aModel == "wood")
        {
            if (c.acoustics.soundSpeed > 0)
                cfFatal("twoFluid: acoustics soundSpeed and aModel wood"
                        " are mutually exclusive (a declared speed"
                        " replaces the wave speed wholesale; wood"
                        " derives it from the phase speeds)");
            if (!(c.acoustics.liquidSoundSpeed > 0))
                cfFatal("twoFluid: aModel wood needs a positive"
                        " liquidSoundSpeed (Wood's equation needs the"
                        " LIQUID phase sound speed aL; the kernel"
                        " invents no liquid EOS)");
        }
        c.acoustics.cfl = ad.getScalarOr("cfl", 0.5);
        if (c.acoustics.cfl <= 0 || c.acoustics.cfl > 0.5)
            cfFatal("twoFluid: acoustics cfl must be in (0, 0.5] (the"
                    " pressure-release end updates its face on a half"
                    " control volume, which halves the explicit"
                    " limit)");
        if (ad.has("openEnd"))
        {
            const std::string oe = ad.getWord("openEnd");
            if (oe == "outlet") c.acoustics.openAtInlet = false;
            else if (oe == "inlet") c.acoustics.openAtInlet = true;
            // 5.454 (J6): a closed acoustic cavity - both ends hard walls, no
            // vent, so the field reflects at both ends and its mass is conserved
            else if (oe == "none") c.acoustics.sealedCavity = true;
            else cfFatal("twoFluid: unknown acoustics openEnd '" + oe
                         + "' (outlet or inlet, or none for a closed"
                           " cavity)");
        }
        // 5.432 (T34): implicit-in-time acoustic pressure (default explicit).
        if (ad.has("implicit"))
        {
            const std::string w = ad.getWord("implicit");
            if (w == "true") c.acoustics.implicitTime = true;
            else if (w == "false") c.acoustics.implicitTime = false;
            else cfFatal("twoFluid: acoustics implicit must be true or false");
        }
        // 5.454 (J6): finite-amplitude (nonlinear) pressure wave. Default false
        // keeps the linear perturbation layer of 5.183/5.432 verbatim.
        if (ad.has("nonlinear"))
        {
            const std::string w = ad.getWord("nonlinear");
            if (w == "true") c.acoustics.nonlinear = true;
            else if (w == "false") c.acoustics.nonlinear = false;
            else cfFatal("twoFluid: acoustics nonlinear must be true or false");
        }
        // 5.454 (J6): the initial PULSE (fractions of the line, so the deck
        // stays grid-independent). A profile is a nonlinear-arm feature: the
        // linear arms of 5.183/5.432 seed a uniform field in the constructor and
        // this declaration must not change what they start from, so a pulse on a
        // linear deck is refused rather than quietly ignored.
        if (ad.has("pulseWidth"))
        {
            c.acoustics.pulseWidth = ad.getScalar("pulseWidth");
            if (!(c.acoustics.pulseWidth > 0.0))
                cfFatal("twoFluid: acoustics pulseWidth must be positive - it"
                        " is the Gaussian sigma as a FRACTION of the line"
                        " length (omit the key to keep the uniform"
                        " initialGauge of 5.183)");
        }
        if (ad.has("pulseCentre"))
        {
            c.acoustics.pulseCentre = ad.getScalar("pulseCentre");
            if (!(c.acoustics.pulseCentre >= 0.0
                  && c.acoustics.pulseCentre <= 1.0))
                cfFatal("twoFluid: acoustics pulseCentre must be a fraction of"
                        " the line length in [0, 1]");
        }
        if (ad.has("pulseMode"))
        {
            const std::string w = ad.getWord("pulseMode");
            if (w == "standing") c.acoustics.pulseMode = "standing";
            else if (w == "traveling") c.acoustics.pulseMode = "traveling";
            else cfFatal("twoFluid: unknown acoustics pulseMode '" + w
                         + "' (standing or traveling)");
        }
        if (ad.has("reliefWriteBack"))
        {
            const std::string w = ad.getWord("reliefWriteBack");
            if (w == "true") c.acoustics.reliefWriteBack = true;
            else if (w == "false") c.acoustics.reliefWriteBack = false;
            else cfFatal("twoFluid: acoustics reliefWriteBack must be true or false");
        }
        if (enable)
        {
            // the wave speed is the density derivative of the kernel's
            // own gas law; without the EOS there is no a to take
            if (!(c.fluid.gasR > 0) && !(c.acoustics.soundSpeed > 0))
                cfFatal("twoFluid: acoustics needs the gas EOS (fluid"
                        " gasR > 0) or a declared soundSpeed: the wave speed"
                        " is the EOS density derivative");
            // 5.454 (J6): a negative amplitude is only a state on a PROFILED
            // nonlinear deck (a rarefaction pulse whose own absolute pressure
            // stays positive - the seed guard prices that); a negative UNIFORM
            // perturbation would be a negative absolute pressure, and the
            // linear arms of 5.183/5.432 keep requiring a positive gauge
            const bool rarefactionPulse = c.acoustics.nonlinear
                                          && c.acoustics.pulseWidth > 0.0;
            if (rarefactionPulse)
            {
                if (c.acoustics.initialGauge == 0.0)
                    cfFatal("twoFluid: a profiled nonlinear pulse needs a"
                            " non-zero initialGauge (the profile is the"
                            " amplitude)");
            }
            else if (c.acoustics.initialGauge == 0.0)
                cfFatal("twoFluid: enabled acoustics needs a positive"
                        " initialGauge (the linear field vents from"
                        " it)");
            else if (c.acoustics.initialGauge < 0)
                cfFatal("twoFluid: acoustics initialGauge must be positive"
                        " (a negative gauge is a state only on a profiled"
                        " nonlinear deck - declare nonlinear true and a"
                        " pulseWidth)");
            // 5.454 (J6): the two arms are different time integrators of
            // different systems, and a combined declaration has no honest
            // implementation - refuse loudly instead of silently picking one.
            // The implicit midpoint of 5.432 eliminates u against CONSTANT E0 /
            // F0 (the linear system); the finite-amplitude system needs those
            // coefficients re-priced inside the solve, i.e. a Newton iteration
            // on the coupled (u, rho) block - a larger piece of engineering,
            // not a flag combination.
            // a declared constant speed has no amplitude dependence to resolve,
            // so the nonlinear arm would silently be the linear one plus
            // advection - the wave-speed model has to come from the mixture
            if (c.acoustics.nonlinear && c.acoustics.soundSpeed > 0)
                cfFatal("twoFluid: acoustics nonlinear needs a model-derived"
                        " wave speed - soundSpeed is a constant, which leaves"
                        " no amplitude dependence to price (declare aModel"
                        " twoPhase / eos / wood instead)");
            // the profile and the simple-wave velocity seed only exist on the
            // nonlinear arm: the linear arms keep their uniform constructor
            // seed byte for byte, so a pulse on a linear deck is refused rather
            // than quietly ignored
            if (!c.acoustics.nonlinear && c.acoustics.pulseWidth > 0.0)
                cfFatal("twoFluid: acoustics pulseWidth is a nonlinear-arm"
                        " feature - declare nonlinear true (the linear layer of"
                        " 5.183/5.432 always starts from the uniform"
                        " initialGauge)");
            if (c.acoustics.pulseMode == "traveling"
                && !(c.acoustics.pulseWidth > 0.0))
                cfFatal("twoFluid: acoustics pulseMode traveling seeds the"
                        " simple-wave velocity of a PROFILE - declare a"
                        " positive pulseWidth (a uniform perturbation with a"
                        " uniform velocity is not a traveling wave)");
        }
        c.acousticsOn = enable;
    }
    // 5.565 (PHASEVOL): the phase-change volume source is a term of the
    // linear acoustic pressure equation, so it needs that layer enabled and
    // on its linear arm (the barotropic nonlinear arm advances its own
    // (p, rho) state and carries no phase-change volume term). The declared
    // soundSpeed is what prices the wave speed: phaseThermal refuses the
    // fluid gasR EOS the model path would otherwise read.
    if (c.thermalOn && c.thermal.phaseThermalOn
        && c.thermal.phaseThermalVolumeSource)
    {
        if (!c.acousticsOn)
            cfFatal("twoFluid: phaseThermal volumeSource needs an enabled"
                    " acoustics{} block: the linear acoustic pressure"
                    " equation carries the volume source");
        if (c.acoustics.nonlinear)
            cfFatal("twoFluid: phaseThermal volumeSource is a linear-"
                    "acoustics source: the nonlinear barotropic arm has no"
                    " phase-change volume term");
        if (!(c.acoustics.soundSpeed > 0))
            cfFatal("twoFluid: phaseThermal volumeSource needs a declared"
                    " acoustics soundSpeed: phaseThermal forbids fluid gasR,"
                    " the EOS density derivative the model path would read");
    }
    // ---- 5.187 (F-class): the transient risk report -----------------------
    // Three read-only channels, the transient counterpart of the steady P22
    // `riskReport{}` (5.159). Every key is read loudly; nothing here writes a
    // model field, so declaring the block cannot move the hydraulics.
    if (caseDict.has("riskReport"))
    {
        const Dictionary& rr = caseDict.getDict("riskReport");
        static const char* kRiskKeys[] = {
            "erosionC", "hydrate", "corrosion",
            "hydrateLowK", "hydrateMediumK"};
        for (const std::string& k : rr.keys())
        {
            bool known = false;
            for (const char* w : kRiskKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: riskReport declares unknown key '" + k
                        + "': the report reads erosionC, the hydrate line,"
                          " the sour-gas fractions and their bands");
        }
        c.riskOn = true;
        c.risk.declared = true;
        if (rr.has("erosionC"))
        {
            c.risk.erosionC = rr.getScalar("erosionC");
            if (!(c.risk.erosionC > 0))
                cfFatal("twoFluid: riskReport erosionC must be positive: it"
                        " divides the API RP 14E velocity limit");
        }
        c.risk.hydrateLowK = rr.getScalarOr("hydrateLowK", 3.0);
        c.risk.hydrateMediumK = rr.getScalarOr("hydrateMediumK", 8.0);
        if (!(c.risk.hydrateLowK > 0)
            || !(c.risk.hydrateMediumK > c.risk.hydrateLowK))
            cfFatal("twoFluid: riskReport hydrate bands must be positive and"
                    " strictly ascending (low < medium)");
        if (rr.has("hydrate"))
        {
            const Dictionary& hb = rr.getDict("hydrate");
            static const char* kHydKeys[] = {"Tref", "pRef", "dH"};
            for (const std::string& k : hb.keys())
            {
                bool known = false;
                for (const char* w : kHydKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: riskReport hydrate declares unknown"
                            " key '" + k + "' (Tref, pRef, dH)");
            }
            c.risk.hydrateTref = hb.getScalar("Tref");
            c.risk.hydratePRef = hb.getScalar("pRef");
            c.risk.hydrateDH = hb.getScalar("dH");
            if (!(c.risk.hydrateTref > 0) || !(c.risk.hydratePRef > 0)
                || !(c.risk.hydrateDH > 0))
                cfFatal("twoFluid: riskReport hydrate Tref, pRef and dH must"
                        " all be positive (one dissociation curve)");
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: riskReport hydrate prices the dissociation"
                        " line at each section's own EOS pressure: declare the"
                        " gas EOS (fluid gasR > 0)");
            c.risk.hydrateOn = true;
        }
        if (rr.has("corrosion"))
        {
            const Dictionary& cb = rr.getDict("corrosion");
            static const char* kCorKeys[] = {"co2", "h2s", "co2Low", "co2High"};
            for (const std::string& k : cb.keys())
            {
                bool known = false;
                for (const char* w : kCorKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: riskReport corrosion declares unknown"
                            " key '" + k + "' (co2, h2s, co2Low, co2High)");
            }
            c.risk.co2Fraction = cb.getScalarOr("co2", 0.0);
            c.risk.h2sFraction = cb.getScalarOr("h2s", 0.0);
            if (!(c.risk.co2Fraction >= 0) || !(c.risk.co2Fraction <= 1)
                || !(c.risk.h2sFraction >= 0) || !(c.risk.h2sFraction <= 1))
                cfFatal("twoFluid: riskReport corrosion co2/h2s are gas-phase"
                        " mole fractions and must be in [0,1]");
            c.risk.co2LowPa = cb.getScalarOr("co2Low", 1e4);
            c.risk.co2HighPa = cb.getScalarOr("co2High", 1e5);
            if (!(c.risk.co2LowPa > 0)
                || !(c.risk.co2HighPa > c.risk.co2LowPa))
                cfFatal("twoFluid: riskReport corrosion CO2 bands must be"
                        " positive and strictly ascending (co2Low < co2High)");
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: riskReport corrosion prices the CO2/H2S"
                        " partial pressures at the highest section pressure:"
                        " declare the gas EOS (fluid gasR > 0)");
            c.risk.corrosionOn = true;
        }
    }

    // ---- 5.227 (F-class): hydrate blockage --------------------------------
    // The opt-in counterpart of the 5.186 non-blocking reading: a declared
    // blockage{} charges h to the bore (layer) and to the line (bridging
    // plug). Undeclared, no field moves.
    if (caseDict.has("blockage"))
    {
        const Dictionary& bk = caseDict.getDict("blockage");
        static const char* kBlockageKeys[] = {
            "packingFraction", "depositionRate", "erosionRate",
            "plug"};   // 5.411: plug{} is the blockage owner's plug lifecycle
        for (const std::string& k : bk.keys())
        {
            bool known = false;
            for (const char* w : kBlockageKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: blockage declares unknown key '" + k
                        + "' (packingFraction, depositionRate, erosionRate, plug)");
        }
        // 5.411 (T4): plug{} - the shear-controlled plug lifecycle. Every key
        // is read loudly; a plug without a critical shear has no failure
        // condition and would only ever grow, which is the 5.227 latch the
        // plug exists to replace.
        if (bk.has("plug"))
        {
            const Dictionary& pd = bk.getDict("plug");
            static const char* kPlugKeys[] = {
                "criticalShear", "cohesionGrowth", "shearBreak",
                "maxFraction", "releaseFraction",
                // 5.456 (J8): the propagation arm
                "propagate", "detachFraction", "gatherRate", "dissolveRate"};
            for (const std::string& k : pd.keys())
            {
                bool known = false;
                for (const char* w : kPlugKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("twoFluid: blockage plug declares unknown key '"
                            + k + "' (criticalShear, cohesionGrowth,"
                            " shearBreak, maxFraction, releaseFraction)");
            }
            c.blockage.plug.on = true;
            c.blockage.plug.criticalShear = pd.getScalarOr("criticalShear", 0.0);
            c.blockage.plug.cohesionGrowth = pd.getScalarOr("cohesionGrowth", 0.0);
            c.blockage.plug.shearBreak = pd.getScalarOr("shearBreak", 0.0);
            c.blockage.plug.maxFraction = pd.getScalarOr("maxFraction", 0.95);
            c.blockage.plug.releaseFraction
                = pd.getScalarOr("releaseFraction", 0.5);
            if (!(c.blockage.plug.releaseFraction > 0.0
                  && c.blockage.plug.releaseFraction < 1.0))
                cfFatal("twoFluid: blockage plug releaseFraction must sit in"
                        " (0, 1): it is how deep the burst is allowed to eat"
                        " into the occlusion the plug had when it let go, and a"
                        " value >= 1 means the plug never re-solidifies");
            if (!(c.blockage.plug.criticalShear > 0.0))
                cfFatal("twoFluid: blockage plug needs a positive criticalShear"
                        " (Pa): it is the only condition that can fail the plug,"
                        " without it the occlusion grows monotonically");
            if (!(c.blockage.plug.cohesionGrowth > 0.0))
                cfFatal("twoFluid: blockage plug needs a positive"
                        " cohesionGrowth (1/s per unit slurry hydrate fraction)");
            if (!(c.blockage.plug.shearBreak > 0.0))
                cfFatal("twoFluid: blockage plug needs a positive shearBreak"
                        " (1/s per unit excess shear): declaring a plug that"
                        " cannot fail is the 5.227 latch, not a plug");
            if (!(c.blockage.plug.maxFraction > 0.0
                  && c.blockage.plug.maxFraction < 1.0))
                cfFatal("twoFluid: blockage plug maxFraction must sit inside"
                        " (0, 1): at 1 the bore closes and the section has no"
                        " velocity to price shear with");
            // 5.456 (J8): the detached-piston arm. Opt-in; declaring it off (or
            // not at all) leaves the 5.411 lifecycle byte-identical.
            if (pd.has("propagate"))
            {
                const std::string w = pd.getWord("propagate");
                if (w == "true") c.blockage.plug.propagate = true;
                else if (w == "false") c.blockage.plug.propagate = false;
                else cfFatal("twoFluid: blockage plug propagate must be true"
                             " or false");
            }
            c.blockage.plug.detachFraction
                = pd.getScalarOr("detachFraction", 0.0);
            c.blockage.plug.gatherRate = pd.getScalarOr("gatherRate", 0.0);
            c.blockage.plug.dissolveRate = pd.getScalarOr("dissolveRate", 0.0);
            if (c.blockage.plug.propagate)
            {
                if (c.blockage.plug.detachFraction <= 0.0)
                    c.blockage.plug.detachFraction = c.blockage.plug.maxFraction;
                if (!(c.blockage.plug.detachFraction
                      <= c.blockage.plug.maxFraction))
                    cfFatal("twoFluid: blockage plug detachFraction cannot"
                            " exceed maxFraction - the occlusion is clamped at"
                            " maxFraction, so a deeper detach depth would"
                            " release a plug that can never form");
                if (!(c.blockage.plug.gatherRate >= 0.0)
                    || !(c.blockage.plug.dissolveRate >= 0.0))
                    cfFatal("twoFluid: blockage plug gatherRate/dissolveRate"
                            " must not be negative (0 keeps that leg inert)");
                // (the bore the piston balance is priced on is validated by the
                // pipe block itself, which is parsed after the feature blocks)
            }
            else if (pd.has("detachFraction") || pd.has("gatherRate")
                     || pd.has("dissolveRate"))
                cfFatal("twoFluid: blockage plug detachFraction/gatherRate/"
                        "dissolveRate belong to propagate true - the 5.411"
                        " stationary lifecycle has no travelling plug to"
                        " exchange with");
        }
        if (!c.hydrateOn)
            cfFatal("twoFluid: blockage{} charges the hydrate fraction to the"
                    " bore, but no hydrate{} is declared: the blockage would"
                    " act on nothing");
        c.blockageOn = true;
        c.blockage.packingFraction = bk.getScalarOr("packingFraction", 0.6);
        c.blockage.depositionRate = bk.getScalarOr("depositionRate", 0.0);
        c.blockage.erosionRate = bk.getScalarOr("erosionRate", 0.0);
        if (!(c.blockage.packingFraction > 0)
            || c.blockage.packingFraction > 1.0)
            cfFatal("twoFluid: blockage packingFraction must be in (0, 1]:"
                    " it is the bridging limit on the hydrate fraction");
        if (c.blockage.depositionRate < 0)
            cfFatal("twoFluid: negative blockage depositionRate: the layer"
                    " grows by deposition, stripping is the erosionRate");
        if (c.blockage.erosionRate < 0)
            cfFatal("twoFluid: negative blockage erosionRate");
    }

    // ---- 5.228 (F-class): erosion / corrosion hydraulic feedback ----------
    // The opt-in counterpart of the 5.187 read-only risk report: the risk
    // moves the bore. Undeclared, no diameter term reads a velocity.
    if (caseDict.has("hydraulicFeedback"))
    {
        const Dictionary& hf = caseDict.getDict("hydraulicFeedback");
        static const char* kFeedbackKeys[] = {
            "erosionC", "erosionRate", "h2s", "corrosionRate"};
        for (const std::string& k : hf.keys())
        {
            bool known = false;
            for (const char* w : kFeedbackKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: hydraulicFeedback declares unknown key '"
                        + k + "' (erosionC, erosionRate, h2s, corrosionRate)");
        }
        c.hydraulicFeedbackOn = true;
        c.hydraulicFeedback.erosionC = hf.getScalarOr("erosionC", 100.0);
        c.hydraulicFeedback.erosionRate
            = hf.getScalarOr("erosionRate", 0.0);
        c.hydraulicFeedback.h2sFraction = hf.getScalarOr("h2s", 0.0);
        c.hydraulicFeedback.corrosionRate
            = hf.getScalarOr("corrosionRate", 0.0);
        if (!(c.hydraulicFeedback.erosionC > 0))
            cfFatal("twoFluid: hydraulicFeedback erosionC must be positive:"
                    " it divides the API RP 14E velocity limit");
        if (c.hydraulicFeedback.erosionRate < 0)
            cfFatal("twoFluid: negative hydraulicFeedback erosionRate: wear"
                    " grows the bore, it cannot shrink it");
        if (c.hydraulicFeedback.corrosionRate < 0)
            cfFatal("twoFluid: negative hydraulicFeedback corrosionRate");
        if (!(c.hydraulicFeedback.h2sFraction >= 0)
            || !(c.hydraulicFeedback.h2sFraction <= 1))
            cfFatal("twoFluid: hydraulicFeedback h2s is a gas-phase mole"
                    " fraction and must be in [0,1]");
        if (c.hydraulicFeedback.corrosionRate > 0 && !(c.fluid.gasR > 0))
            cfFatal("twoFluid: hydraulicFeedback corrosion prices the H2S"
                    " partial pressure at the highest section EOS pressure:"
                    " declare the gas EOS (fluid gasR > 0)");
    }

    // ---- 5.230 (F-class): time-varying ambient temperature ----------------
    // The wall's ambient level follows a declared piecewise-linear schedule.
    // Undeclared, wallTemperature(i) is the constant/geothermal expression.
    if (caseDict.has("ambientSchedule"))
    {
        const Dictionary& as = caseDict.getDict("ambientSchedule");
        static const char* kScheduleKeys[] = {"times", "ambientT"};
        for (const std::string& k : as.keys())
        {
            bool known = false;
            for (const char* w : kScheduleKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: ambientSchedule declares unknown key '" + k
                        + "' (times, ambientT)");
        }
        if (!c.thermalOn)
            cfFatal("twoFluid: ambientSchedule{} moves the thermal wall, but"
                    " no thermal{} is declared: the schedule would feed"
                    " nothing");
        c.ambientScheduleOn = true;
        c.ambientSchedule.times = as.getScalarList("times");
        c.ambientSchedule.ambientT = as.getScalarList("ambientT");
        if (c.ambientSchedule.times.size()
            != c.ambientSchedule.ambientT.size())
            cfFatal("twoFluid: ambientSchedule times and ambientT need the"
                    " same length");
        if (c.ambientSchedule.times.size() < 2)
            cfFatal("twoFluid: ambientSchedule needs at least two points"
                    " (times, ambientT)");
        for (std::size_t k = 0; k < c.ambientSchedule.times.size(); ++k)
        {
            if (c.ambientSchedule.times[k] < 0)
                cfFatal("twoFluid: ambientSchedule times must be non-negative");
            if (k && !(c.ambientSchedule.times[k - 1]
                       < c.ambientSchedule.times[k]))
                cfFatal("twoFluid: ambientSchedule times must be strictly"
                        " ascending");
        }
    }

    // ---- 5.272 (F-class): hydrate kinetics deposition ---------------------
    // The subcooling-driven counterpart of the 5.227 fraction-driven layer.
    // Undeclared, no field moves: the passive twin is the 5.186/5.227 path.
    if (caseDict.has("hydrateDeposit"))
    {
        const Dictionary& hd = caseDict.getDict("hydrateDeposit");
        static const char* kHydrateDepositKeys[] = {"growthRate", "deltaMax"};
        for (const std::string& k : hd.keys())
        {
            bool known = false;
            for (const char* w : kHydrateDepositKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: hydrateDeposit declares unknown key '" + k
                        + "' (growthRate, deltaMax)");
        }
        if (!c.hydrateOn)
            cfFatal("twoFluid: hydrateDeposit{} grows a wall layer from the"
                    " hydrate subcooling but no hydrate{} is declared: the"
                    " equilibrium line would be missing");
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: hydrateDeposit prices the equilibrium line at"
                    " each section's EOS pressure: declare the gas EOS"
                    " (fluid gasR > 0)");
        c.hydrateDepositOn = true;
        c.hydrateDeposit.growthRate = hd.getScalarOr("growthRate", 0.0);
        c.hydrateDeposit.deltaMax = hd.getScalarOr("deltaMax", 0.0);
        if (c.hydrateDeposit.growthRate < 0)
            cfFatal("twoFluid: negative hydrateDeposit growthRate: the"
                    " kinetics grow the layer, stripping is not this law");
        if (!(c.hydrateDeposit.deltaMax > 0))
            cfFatal("twoFluid: hydrateDeposit needs a positive deltaMax"
                    " (the saturation layer thickness)");
    }

    // ---- 5.273 (F-class): wax BP deposition profile -----------------------
    // The wall-layer counterpart of the local 5.96 wax{} precipitation.
    if (caseDict.has("waxDeposit"))
    {
        const Dictionary& wd = caseDict.getDict("waxDeposit");
        static const char* kWaxDepositKeys[] = {
            "meltingTemperature", "referenceTemperature", "growthRate",
            "deltaMax"};
        for (const std::string& k : wd.keys())
        {
            bool known = false;
            for (const char* w : kWaxDepositKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: waxDeposit declares unknown key '" + k
                        + "' (meltingTemperature, referenceTemperature,"
                        " growthRate, deltaMax)");
        }
        if (!c.thermalOn)
            cfFatal("twoFluid: waxDeposit{} drives the deposition profile from"
                    " the section temperatures but no thermal{} is declared");
        c.waxDepositOn = true;
        c.waxDeposit.meltingTemperature
            = wd.getScalarOr("meltingTemperature", 0.0);
        c.waxDeposit.referenceTemperature
            = wd.getScalarOr("referenceTemperature", 0.0);
        c.waxDeposit.growthRate = wd.getScalarOr("growthRate", 0.0);
        c.waxDeposit.deltaMax = wd.getScalarOr("deltaMax", 0.0);
        if (!(c.waxDeposit.meltingTemperature > 0))
            cfFatal("twoFluid: waxDeposit needs a positive meltingTemperature");
        if (!(c.waxDeposit.meltingTemperature
              > c.waxDeposit.referenceTemperature))
            cfFatal("twoFluid: waxDeposit referenceTemperature must be below"
                    " meltingTemperature (the drive span would invert)");
        if (c.waxDeposit.growthRate < 0)
            cfFatal("twoFluid: negative waxDeposit growthRate");
        if (!(c.waxDeposit.deltaMax > 0))
            cfFatal("twoFluid: waxDeposit needs a positive deltaMax");
    }

    // ---- 5.274 (F-class): asphaltene AFT titration ------------------------
    // The lab titration curve on the clock: readout only, no field moves.
    if (caseDict.has("asphalteneTitration"))
    {
        const Dictionary& at = caseDict.getDict("asphalteneTitration");
        static const char* kTitrationKeys[] = {
            "titrantRate", "onsetVolume", "completionVolume",
            "depositFraction"};
        for (const std::string& k : at.keys())
        {
            bool known = false;
            for (const char* w : kTitrationKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: asphalteneTitration declares unknown key '"
                        + k + "' (titrantRate, onsetVolume, completionVolume,"
                        " depositFraction)");
        }
        c.asphalteneTitrationOn = true;
        c.asphalteneTitration.titrantRate
            = at.getScalarOr("titrantRate", 0.0);
        c.asphalteneTitration.onsetVolume
            = at.getScalarOr("onsetVolume", 0.0);
        c.asphalteneTitration.completionVolume
            = at.getScalarOr("completionVolume", 0.0);
        c.asphalteneTitration.depositFraction
            = at.getScalarOr("depositFraction", 0.0);
        if (c.asphalteneTitration.titrantRate < 0)
            cfFatal("twoFluid: negative asphalteneTitration titrantRate");
        if (!(c.asphalteneTitration.onsetVolume >= 0))
            cfFatal("twoFluid: negative asphalteneTitration onsetVolume");
        if (!(c.asphalteneTitration.completionVolume
              > c.asphalteneTitration.onsetVolume))
            cfFatal("twoFluid: asphalteneTitration completionVolume must be"
                    " above onsetVolume (the ramp would invert)");
        if (!(c.asphalteneTitration.depositFraction >= 0)
            || !(c.asphalteneTitration.depositFraction <= 1))
            cfFatal("twoFluid: asphalteneTitration depositFraction outside"
                    " [0,1]");
    }

    // ---- 5.275 (F-class): scale deposition profile ------------------------
    // The spatial counterpart of the uniform 5.99 scale{} relaxation.
    if (caseDict.has("scaleDeposit"))
    {
        const Dictionary& sd = caseDict.getDict("scaleDeposit");
        static const char* kScaleDepositKeys[] = {
            "growthRate", "deltaMax", "pressureCoefficient",
            "referencePressure"};
        for (const std::string& k : sd.keys())
        {
            bool known = false;
            for (const char* w : kScaleDepositKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: scaleDeposit declares unknown key '" + k
                        + "' (growthRate, deltaMax, pressureCoefficient,"
                        " referencePressure)");
        }
        if (!c.scaleOn)
            cfFatal("twoFluid: scaleDeposit{} prices the brine saturation"
                    " ratio but no scale{} is declared: the chemistry would"
                    " be missing");
        c.scaleDepositOn = true;
        c.scaleDeposit.growthRate = sd.getScalarOr("growthRate", 0.0);
        c.scaleDeposit.deltaMax = sd.getScalarOr("deltaMax", 0.0);
        c.scaleDeposit.pressureCoefficient
            = sd.getScalarOr("pressureCoefficient", 0.0);
        c.scaleDeposit.referencePressure
            = sd.getScalarOr("referencePressure", 0.0);
        if (c.scaleDeposit.growthRate < 0)
            cfFatal("twoFluid: negative scaleDeposit growthRate");
        if (!(c.scaleDeposit.deltaMax > 0))
            cfFatal("twoFluid: scaleDeposit needs a positive deltaMax");
        if (c.scaleDeposit.pressureCoefficient != 0.0
            && !(c.scaleDeposit.referencePressure > 0))
            cfFatal("twoFluid: a nonzero scaleDeposit pressureCoefficient"
                    " needs a positive referencePressure (the Ksp anchor)");
    }

    // ---- 5.276 (F-class): sand transport criterion ------------------------
    // The closed-form switch velocity replaces the declared sand{} one; the
    // two blocks own the same fields, so they are mutually exclusive.
    if (caseDict.has("sandTransport"))
    {
        const Dictionary& st = caseDict.getDict("sandTransport");
        static const char* kSandTransportKeys[] = {
            "grainDiameter", "particleDensity", "dragCoefficient",
            "settlingRate", "suspendedFraction"};
        for (const std::string& k : st.keys())
        {
            bool known = false;
            for (const char* w : kSandTransportKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: sandTransport declares unknown key '" + k
                        + "' (grainDiameter, particleDensity, dragCoefficient,"
                        " settlingRate, suspendedFraction)");
        }
        if (c.sandOn)
            cfFatal("twoFluid: sandTransport{} and sand{} both own the"
                    " suspended/bed exchange - declare one");
        c.sandTransportOn = true;
        c.sandTransport.grainDiameter
            = st.getScalarOr("grainDiameter", 0.0);
        c.sandTransport.particleDensity
            = st.getScalarOr("particleDensity", 0.0);
        c.sandTransport.dragCoefficient
            = st.getScalarOr("dragCoefficient", 0.0);
        c.sandTransport.settlingRate
            = st.getScalarOr("settlingRate", 0.0);
        c.sandTransport.suspendedFraction
            = st.getScalarOr("suspendedFraction", 0.0);
        if (!(c.sandTransport.grainDiameter > 0))
            cfFatal("twoFluid: sandTransport needs a positive grainDiameter");
        if (!(c.sandTransport.particleDensity > 0))
            cfFatal("twoFluid: sandTransport needs a positive"
                    " particleDensity");
        if (!(c.sandTransport.dragCoefficient > 0))
            cfFatal("twoFluid: sandTransport needs a positive dragCoefficient");
        if (c.sandTransport.settlingRate < 0)
            cfFatal("twoFluid: negative sandTransport settlingRate");
        if (!(c.sandTransport.suspendedFraction >= 0)
            || !(c.sandTransport.suspendedFraction < 1))
            cfFatal("twoFluid: sandTransport suspendedFraction outside [0,1)");
    }

    // ---- 5.277 (F-class): synthetic periodic slug statistics --------------
    // The statistics machinery validated against a synthetic train: readout
    // only, the declared fronts move no field.
    if (caseDict.has("slugStats"))
    {
        const Dictionary& ss = caseDict.getDict("slugStats");
        static const char* kSlugStatsKeys[] = {"period", "velocity", "probe"};
        for (const std::string& k : ss.keys())
        {
            bool known = false;
            for (const char* w : kSlugStatsKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: slugStats declares unknown key '" + k
                        + "' (period, velocity, probe)");
        }
        c.slugStatsOn = true;
        c.slugStats.period = ss.getScalarOr("period", 0.0);
        c.slugStats.velocity = ss.getScalarOr("velocity", 0.0);
        c.slugStats.probe = ss.getScalarOr("probe", 0.0);
        if (!(c.slugStats.period > 0))
            cfFatal("twoFluid: slugStats needs a positive period");
        if (!(c.slugStats.velocity > 0))
            cfFatal("twoFluid: slugStats needs a positive velocity");
        if (!(c.slugStats.probe >= 0))
            cfFatal("twoFluid: negative slugStats probe");
    }

    // ---- 5.278 (F-class): sand production rate -----------------------------
    // The drawdown-driven productivity face: readout only, no field moves.
    // It coexists with sand{} and sandTransport{} by design - this block
    // owns no suspended/bed field, those own no pressure profile.
    if (caseDict.has("sandProduction"))
    {
        const Dictionary& sp = caseDict.getDict("sandProduction");
        static const char* kSandProductionKeys[] = {
            "reservoirPressure", "drawdownCritical", "productivity"};
        for (const std::string& k : sp.keys())
        {
            bool known = false;
            for (const char* w : kSandProductionKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: sandProduction declares unknown key '" + k
                        + "' (reservoirPressure, drawdownCritical,"
                        " productivity)");
        }
        c.sandProductionOn = true;
        c.sandProduction.reservoirPressure
            = sp.getScalarOr("reservoirPressure", 0.0);
        c.sandProduction.drawdownCritical
            = sp.getScalarOr("drawdownCritical", 0.0);
        c.sandProduction.productivity
            = sp.getScalarOr("productivity", 0.0);
        if (!(c.sandProduction.reservoirPressure > 0))
            cfFatal("twoFluid: sandProduction needs a positive"
                    " reservoirPressure");
        if (c.sandProduction.drawdownCritical < 0)
            cfFatal("twoFluid: negative sandProduction drawdownCritical");
        if (!(c.sandProduction.productivity > 0))
            cfFatal("twoFluid: sandProduction needs a positive productivity");
    }
}

} // namespace

// ---- 5.736 (TFVALVE): the pipe-valve declaration loader --------------------
// The serial pipe{} block and the network pipes{} entries both use it. The
// keys mirror the network transient's (5.405): the shutIn/startup aliases
// write the same fields the raw valveClose/valveOpen keys write (an alias
// case marches to an identical solution), and the multi-segment
// valveSchedule table prices K(t) itself, mutually exclusive with the
// single-cycle keys.
void loadTwoFluidValve(const Dictionary& pd, const std::string& name,
                       TwoFluidValve& v)
{
    if (pd.has("shutIn") || pd.has("startup"))
    {
        if (pd.has("valveClose") || pd.has("valveOpen")
            || pd.has("valveSchedule"))
            cfFatal("twoFluid: pipe '" + name + "' declares both the"
                    " shutIn/startup primitive and the raw valveClose/"
                    "valveOpen/valveSchedule keys: one schedule prices"
                    " the valve");
        if (pd.has("shutIn"))
        {
            const Dictionary& si = pd.getDict("shutIn");
            const double at = si.getScalar("at");
            const double ramp = si.getScalarOr("ramp", 0.0);
            const double kk = si.getScalar("closedK");
            if (!(at >= 0) || !(ramp >= 0) || !std::isfinite(at)
                || !std::isfinite(ramp))
                cfFatal("twoFluid: pipe '" + name + "' shutIn at/ramp"
                        " are non-negative seconds (ramp 0 is the"
                        " instantaneous close)");
            if (!(kk > 0) || !std::isfinite(kk))
                cfFatal("twoFluid: pipe '" + name + "' shutIn closedK"
                        " must be a positive loss coefficient: a shut-in"
                          " that does not tighten the row is a knob, not"
                          " an event");
            v.closeStart = at;
            v.closeEnd = at + ramp;
            v.closedK = kk;
        }
        if (pd.has("startup"))
        {
            const Dictionary& su = pd.getDict("startup");
            const double at = su.getScalar("at");
            const double ramp = su.getScalarOr("ramp", 0.0);
            if (!(at >= 0) || !(ramp >= 0) || !std::isfinite(at)
                || !std::isfinite(ramp))
                cfFatal("twoFluid: pipe '" + name + "' startup at/ramp"
                        " are non-negative seconds");
            v.openStart = at;
            v.openEnd = at + ramp;
        }
        v.journal = true;
    }
    if (pd.has("valveClose"))
    {
        const Dictionary& vc = pd.getDict("valveClose");
        v.closeStart = vc.getScalar("start");
        v.closeEnd = vc.getScalar("end");
        v.closedK = vc.getScalar("closedK");
    }
    if (pd.has("valveOpen"))
    {
        const Dictionary& vo = pd.getDict("valveOpen");
        v.openStart = vo.getScalar("start");
        v.openEnd = vo.getScalar("end");
    }
    // The opt-in multi-segment valve schedule: one table prices K(t) for
    // the whole run, so the single-cycle keys cannot be declared beside it
    // -- two answers for one valve is not a schedule, it is a dispute.
    if (pd.has("valveSchedule"))
    {
        if (pd.has("valveClose") || pd.has("valveOpen"))
            cfFatal("twoFluid: pipe '" + name + "' declares both"
                    " valveSchedule and the single-cycle valveClose/"
                    "valveOpen keys: one schedule prices the valve");
        const Dictionary& vs = pd.getDict("valveSchedule");
        const Dictionary& ev = vs.getDict("events");
        if (ev.size() == 0)
            cfFatal("twoFluid: pipe '" + name + "' declares an empty"
                    " valveSchedule events table");
        for (const std::string& ek : ev.keys())
        {
            const Dictionary& pt = ev.getDict(ek);
            if (!pt.has("t") || !pt.has("k"))
                cfFatal("twoFluid: pipe '" + name + "' valveSchedule"
                        " event needs a `t` and a `k`");
            const double t = pt.getScalar("t");
            const double kk = pt.getScalar("k");
            if (!std::isfinite(t) || !std::isfinite(kk))
                cfFatal("twoFluid: pipe '" + name + "' valveSchedule"
                        " event values must be finite numbers");
            if (t < 0)
                cfFatal("twoFluid: pipe '" + name + "' valveSchedule"
                        " event time must be >= 0 (the march starts at"
                        " t = 0)");
            if (kk < 0)
                cfFatal("twoFluid: pipe '" + name + "' valveSchedule"
                        " event K must be >= 0");
            if (!v.eventT.empty() && t < v.eventT.back())
                cfFatal("twoFluid: pipe '" + name + "' valveSchedule"
                        " events must be in ascending time order (equal"
                          " times are a step)");
            v.eventT.push_back(t);
            v.eventK.push_back(kk);
        }
        v.eventsOn = true;
    }
    if (pd.has("valveJournal"))
        v.journal = true;
    if (v.closeStart < 0 && v.openStart >= 0)
        cfFatal("twoFluid: pipe '" + name
                + "' valveOpen needs a valveClose block");
    if (v.closedK <= 0 && v.closeStart >= 0)
        cfFatal("twoFluid: pipe '" + name
                + "' valveClose closedK must be positive: a valve that"
                  " does not tighten the row is a knob, not a valve");
    if (v.closeStart > v.closeEnd)
        cfFatal("twoFluid: pipe '" + name
                + "' valveClose start must be <= end");
    if (v.openStart >= 0)
    {
        if (v.openStart < v.closeEnd)
            cfFatal("twoFluid: pipe '" + name
                    + "' valveOpen must not start before valveClose ends");
        if (v.openStart > v.openEnd)
            cfFatal("twoFluid: pipe '" + name
                    + "' valveOpen start must be <= end");
    }
    if (v.eventsOn)
        v.on = true;
    else if (v.closeStart >= 0)
        v.on = true;
}

TwoFluidCase loadTwoFluidCase(const Dictionary& caseDict)
{
    TwoFluidCase c;
    loadTwoFluidCommon(caseDict, c);

    if (caseDict.has("pipe"))
    {
        const Dictionary& pd = caseDict.getDict("pipe");
        TwoFluidGeo g;
        g.name = pd.getWordOr("name", "pipe");
        g.length = pd.getScalar("length");
        g.diameter = pd.getScalar("diameter");
        if (pd.has("dInner"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares dInner: the "
                    "annulus section (5.73) is a steady-network declaration");
        if (pd.has("ductHeight"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares ductHeight: the "
                    "rectangular duct (5.80) is a steady-network declaration");
        if (pd.has("eccentricity"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares eccentricity: the "
                    "eccentric annulus (5.87) is a steady-network declaration");
        if (pd.has("flowPattern"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares flowPattern: the "
                    "writable flow-pattern dispatch (5.88) overrides the "
                    "Beggs-Brill map of the steady black-oil network; the "
                    "two-fluid row classifies its own regimes");
        if (pd.has("flowPatternMap"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares flowPatternMap: "
                    "the map-selection axis belongs to the steady black-oil "
                    "network; the two-fluid row classifies its own regimes");
        if (pd.has("liftDomePressure") || pd.has("liftAreaRatio")
            || pd.has("liftSpringPressure") || pd.has("liftDischargeCoeff")
            || pd.has("liftKappa"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares a lift valve: the "
                    "gas-lift valve (5.89) is a steady-network injection-string "
                    "element priced on node pressures; the two-fluid row moves "
                    "its own phases and has no bellows to open");
        if (pd.has("rodPlungerDiameter") || pd.has("rodStrokeLength")
            || pd.has("rodStrokesPerMinute") || pd.has("rodDiameter")
            || pd.has("rodLength") || pd.has("rodYoungModulus")
            || pd.has("rodDensity"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares a rod pump: the "
                    "subsurface rod pump (5.90) is a steady-network element "
                    "whose rate is its stroke times its barrel; the two-fluid "
                    "row moves its own phases through the bore and has no "
                    "polished rod to pull a card against");
        g.roughness = pd.getScalarOr("roughness", 0.0);
        g.angleDeg = pd.getScalarOr("angleDeg", 0.0);
        g.sections = static_cast<int>(pd.getScalarOr("sections", 50.0));
        loadTwoFluidValve(pd, g.name, c.valve); // 5.736 (TFVALVE)
        c.pipes.push_back(g);
    }
    else if (caseDict.has("pipes"))
    {
        // named sub-blocks in first-occurrence order form the serial chain
        const Dictionary& ps = caseDict.getDict("pipes");
        for (const std::string& k : ps.keys())
        {
            const Dictionary& pd = ps.getDict(k);
            TwoFluidGeo g;
            g.name = k;
            g.length = pd.getScalar("length");
            g.diameter = pd.getScalar("diameter");
            g.roughness = pd.getScalarOr("roughness", 0.0);
            g.angleDeg = pd.getScalarOr("angleDeg", 0.0);
            g.sections = static_cast<int>(pd.getScalarOr("sections", 50.0));
            loadTwoFluidValve(pd, g.name, c.valve); // 5.736 (TFVALVE)
            c.pipes.push_back(g);
        }
    }
    else
    {
        cfFatal("twoFluid: case has no pipe{} or pipes{} block");
    }

    if (!caseDict.has("boundaries"))
        cfFatal("twoFluid: case has no boundaries{} block");
    const Dictionary& bd = caseDict.getDict("boundaries");
    if (!bd.has("inlet") || !bd.has("outlet"))
        cfFatal("twoFluid: boundaries{} needs inlet{} and outlet{}");
    c.inlet = loadTwoFluidBoundary(bd.getDict("inlet"));
    c.outlet = loadTwoFluidBoundary(bd.getDict("outlet"));

    // 5.568 (PHASEFLASH): the multicomponent saturation route reads the
    // transported composition and the cell pressure profile, so it needs a
    // composition deck on the Peng-Robinson flash route and a fixedPressure
    // anchor.
    if (c.thermalOn && c.thermal.phaseThermalOn
        && c.thermal.phaseThermalSaturationFlash)
    {
        if (!c.compositionOn)
            cfFatal("twoFluid: thermal phaseThermal saturationFlash needs"
                    " composition{}: the bubble/dew temperatures come from"
                    " the per-cell flash");
        if (!c.compositionRealGas)
            cfFatal("twoFluid: thermal phaseThermal saturationFlash needs"
                    " composition{ eos pengRobinson; }: the bubble/dew"
                    " temperatures come from the 5.517 flash route");
        if (c.inlet.type != TwoFluidBoundary::Type::fixedPressure
            && c.outlet.type != TwoFluidBoundary::Type::fixedPressure)
            cfFatal("twoFluid: phaseThermal saturationFlash reads the cell"
                    " pressure profile: declare a fixedPressure inlet or"
                    " outlet");
    }

    if (c.outlet.schedule.size() > 0)
        cfFatal("twoFluid: rate schedules are only supported on the inlet");
    if (c.inlet.schedule.size() > 0
        && c.inlet.type != TwoFluidBoundary::Type::phaseRates)
        cfFatal("twoFluid: a rate schedule needs a phaseRates inlet");

    // ---- 5.229 (H1b): six-equation distributed phase momentum -----------
    // The lumped mixture row is replaced by per-cell phase rows driven on
    // the cell's own EOS pressure gradient; the drag pricing is the dynamic
    // closure's interfacialDrag. Every key is read loudly; the boundary and
    // closure combinations that would fight the distributed solve are
    // refused, not silently overridden.
    if (caseDict.has("sixEquation"))
    {
        const Dictionary& sd = caseDict.getDict("sixEquation");
        static const char* kSixKeys[] = {
            "enable", "writeBack", "uG0", "uL0",
            "implicitPV", "newtonTol", "newtonMaxIter", "saddlePoint",
            "liveClosures", "convection", "limiter", "interphaseMomentum",
            "fullyCoupled"};
        for (const std::string& k : sd.keys())
        {
            bool known = false;
            for (const char* w : kSixKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("twoFluid: sixEquation declares unknown key '" + k
                        + "' (enable, writeBack, uG0, uL0, implicitPV,"
                        + " newtonTol, newtonMaxIter, saddlePoint,"
                        + " liveClosures, convection, limiter,"
                        + " interphaseMomentum, fullyCoupled)");
        }
        bool enable = true;
        if (sd.has("enable"))
        {
            const std::string w = sd.getWord("enable");
            if (w == "true") enable = true;
            else if (w == "false") enable = false;
            else cfFatal("twoFluid: sixEquation enable must be true or"
                         " false");
        }
        c.sixEquation.writeBack = false;
        if (sd.has("writeBack"))
        {
            const std::string w = sd.getWord("writeBack");
            if (w == "true") c.sixEquation.writeBack = true;
            else if (w == "false") c.sixEquation.writeBack = false;
            else cfFatal("twoFluid: sixEquation writeBack must be true or"
                         " false");
        }
        // the initial slip is the difference of the two declared phase
        // velocities: declaring one without the other is a half condition
        const bool hasG = sd.has("uG0"), hasL = sd.has("uL0");
        if (hasG != hasL)
            cfFatal("twoFluid: sixEquation uG0 and uL0 come as a pair (the"
                    " initial slip is the difference of the two declared"
                    " phase velocities)");
        c.sixEquation.hasU0 = hasG;
        if (hasG)
        {
            c.sixEquation.uG0 = sd.getScalar("uG0");
            c.sixEquation.uL0 = sd.getScalar("uL0");
        }
        // 5.433 (T35 increment B): the fully-implicit pressure-velocity
        // correction and its Newton controls (same word parsing as
        // writeBack; the tolerances must be positive)
        c.sixEquation.implicitPV = false;
        if (sd.has("implicitPV"))
        {
            const std::string w = sd.getWord("implicitPV");
            if (w == "true") c.sixEquation.implicitPV = true;
            else if (w == "false") c.sixEquation.implicitPV = false;
            else cfFatal("twoFluid: sixEquation implicitPV must be true or"
                         " false");
        }
        c.sixEquation.newtonTol = 1e-8;
        if (sd.has("newtonTol"))
        {
            c.sixEquation.newtonTol = sd.getScalar("newtonTol");
            if (!(c.sixEquation.newtonTol > 0))
                cfFatal("twoFluid: sixEquation newtonTol needs a positive"
                        " Newton tolerance");
        }
        c.sixEquation.newtonMaxIter = 15;
        if (sd.has("newtonMaxIter"))
        {
            c.sixEquation.newtonMaxIter
                = static_cast<int>(sd.getScalar("newtonMaxIter"));
            if (c.sixEquation.newtonMaxIter < 1)
                cfFatal("twoFluid: sixEquation newtonMaxIter needs at least"
                        " 1 Newton iteration");
        }
        // J1 (5.449): the full pressure-velocity saddle point. Same word
        // parsing as implicitPV; it needs the implicit correction (the saddle
        // columns only exist inside the Newton system).
        c.sixEquation.saddlePoint = false;
        if (sd.has("saddlePoint"))
        {
            const std::string w = sd.getWord("saddlePoint");
            if (w == "true") c.sixEquation.saddlePoint = true;
            else if (w == "false") c.sixEquation.saddlePoint = false;
            else cfFatal("twoFluid: sixEquation saddlePoint must be true or"
                         " false");
        }
        if (!enable && c.sixEquation.saddlePoint)
            cfFatal("twoFluid: sixEquation saddlePoint needs the six-equation"
                    " rows: enable false leaves no phase momenta to couple"
                    " the pressure into");
        if (c.sixEquation.saddlePoint && !c.sixEquation.implicitPV)
            cfFatal("twoFluid: sixEquation saddlePoint needs implicitPV true:"
                    " the acoustic pressure columns enter the Newton system"
                    " that implicitPV builds");
        // 5.485 (LIVECL): live wall-friction / interfacial-drag resultants and
        // their exact columns. Same word parsing as saddlePoint; it needs the
        // implicit correction (the live columns live in the Newton matrix).
        c.sixEquation.liveClosures = false;
        if (sd.has("liveClosures"))
        {
            const std::string w = sd.getWord("liveClosures");
            if (w == "true") c.sixEquation.liveClosures = true;
            else if (w == "false") c.sixEquation.liveClosures = false;
            else cfFatal("twoFluid: sixEquation liveClosures must be true or"
                         " false");
        }
        if (!enable && c.sixEquation.liveClosures)
            cfFatal("twoFluid: sixEquation liveClosures needs the six-equation"
                    " rows: enable false leaves no phase momenta to carry the"
                    " live closures");
        if (c.sixEquation.liveClosures && !c.sixEquation.implicitPV)
            cfFatal("twoFluid: sixEquation liveClosures needs implicitPV true:"
                    " the live friction/drag columns enter the Newton system"
                    " that implicitPV builds");
        if (!enable && c.sixEquation.writeBack)
            cfFatal("twoFluid: sixEquation writeBack needs the six-equation"
                    " rows: enable false leaves no phase momenta to feed"
                    " back into");
        // 5.433 (T35): the implicit correction owns the step's phase state,
        // so the combinations that would rewrite it afterwards, or whose
        // face fluxes are not yet linearised into the block system, are
        // refused loudly (v1 boundary)
        if (!enable && c.sixEquation.implicitPV)
            cfFatal("twoFluid: sixEquation implicitPV needs the six-equation"
                    " rows: enable false leaves no phase state to correct");
        if (enable && c.sixEquation.implicitPV && c.sixEquation.writeBack)
            cfFatal("twoFluid: sixEquation implicitPV conflicts with"
                    " writeBack: the acoustic superposition would rewrite"
                    " the committed implicit state");
        // (waterPhase and closure stratified need no extra guard here: the
        // waterPhase block already refuses sixEquation, and stratified
        // already refuses the dynamic closure sixEquation requires)
        if (enable && c.sixEquation.writeBack && !c.acousticsOn)
            cfFatal("twoFluid: sixEquation writeBack needs an enabled"
                    " acoustics{} block: the write-back superposes the"
                    " acoustic face velocity");
        if (c.acoustics.reliefWriteBack)
        {
            if (!c.acousticsOn)
                cfFatal("twoFluid: acoustics reliefWriteBack needs an enabled"
                        " acoustics{} block");
            if (!enable || !c.sixEquation.writeBack)
                cfFatal("twoFluid: acoustics reliefWriteBack needs"
                        " sixEquation writeBack true (the relief mass flow is"
                        " written back with the acoustic two-way coupling)");
            if (c.acoustics.sealedCavity)
                cfFatal("twoFluid: acoustics reliefWriteBack needs an open"
                        " pressure-release end, not openEnd none");
        }
        // 5.522 (SIXEQCONV): phase self-advection in the explicit rows.
        // Same word parsing as writeBack; it is refused when the six rows
        // are off and when implicitPV owns the step (its block-Newton row
        // does not assemble the convective columns).
        c.sixEquation.convection = false;
        if (sd.has("convection"))
        {
            const std::string w = sd.getWord("convection");
            if (w == "true") c.sixEquation.convection = true;
            else if (w == "false") c.sixEquation.convection = false;
            else cfFatal("twoFluid: sixEquation convection must be true or"
                         " false");
        }
        if (!enable && c.sixEquation.convection)
            cfFatal("twoFluid: sixEquation convection needs the six-equation"
                    " rows: enable false leaves no phase momenta to convect");
        // 5.543 (P0-1): opt-in TVD limiter for the explicit holdup faces and
        // (with convection true) the phase-velocity self-advection.
        c.sixEquation.limiter = 0;
        if (sd.has("limiter"))
        {
            const std::string w = sd.getWord("limiter");
            if (w == "none" || w == "off") c.sixEquation.limiter = 0;
            else if (w == "minmod") c.sixEquation.limiter = 1;
            else if (w == "vanLeer") c.sixEquation.limiter = 2;
            else if (w == "MC" || w == "mc") c.sixEquation.limiter = 3;
            else if (w == "superbee") c.sixEquation.limiter = 4;
            else
                cfFatal("twoFluid: sixEquation limiter '" + w
                        + "' is not one of none, minmod, vanLeer, MC, "
                          "superbee");
        }
        if (!enable && c.sixEquation.limiter != 0)
            cfFatal("twoFluid: sixEquation limiter needs the six-equation"
                    " rows: enable false leaves no holdup or phase flux to"
                    " reconstruct");
        // 5.545 (INTERMOM, P0-1): cross-phase momentum flux selected at the
        // six-equation level. Same word parsing as the other switches.
        c.sixEquation.interphaseMomentum = false;
        if (sd.has("interphaseMomentum"))
        {
            const std::string w = sd.getWord("interphaseMomentum");
            if (w == "true") c.sixEquation.interphaseMomentum = true;
            else if (w == "false") c.sixEquation.interphaseMomentum = false;
            else cfFatal("twoFluid: sixEquation interphaseMomentum must be"
                         " true or false");
        }
        if (!enable && c.sixEquation.interphaseMomentum)
            cfFatal("twoFluid: sixEquation interphaseMomentum needs the"
                    " six-equation rows: enable false leaves no phase"
                    " momenta to exchange momentum between");
        if (c.sixEquation.interphaseMomentum)
        {
            if (!c.massTransferOn)
                cfFatal("twoFluid: sixEquation interphaseMomentum needs a"
                        " massTransfer{} block: the exchange carries the"
                        " momentum of its interphase mass source");
            if (c.massTransferMomentum)
                cfFatal("twoFluid: sixEquation interphaseMomentum and"
                        " massTransfer momentum both true select the same"
                        " donor-momentum exchange: declare one");
            if (c.sixEquation.implicitPV && !c.massTransferImplicit)
                cfFatal("twoFluid: sixEquation interphaseMomentum with"
                        " implicitPV needs massTransfer implicit true: the"
                        " block-Newton rows carry the implicit transfer"
                        " Gamma, the fractional arm has no Newton source");
        }
        // 5.548 (FULLCPL, P0-1): the five-row fully-coupled block Newton
        // ([uG, uL, alpha, gasMass, T]). Same word parsing as the other
        // switches; the combinations whose rows this arm does not assemble
        // are refused loudly (v1 boundary).
        c.sixEquation.fullyCoupled = false;
        if (sd.has("fullyCoupled"))
        {
            const std::string w = sd.getWord("fullyCoupled");
            if (w == "true") c.sixEquation.fullyCoupled = true;
            else if (w == "false") c.sixEquation.fullyCoupled = false;
            else cfFatal("twoFluid: sixEquation fullyCoupled must be true or"
                         " false");
        }
        if (!enable && c.sixEquation.fullyCoupled)
            cfFatal("twoFluid: sixEquation fullyCoupled needs the"
                    " six-equation rows: enable false leaves no phase"
                    " momenta to couple");
        if (c.sixEquation.fullyCoupled && !c.sixEquation.implicitPV)
            cfFatal("twoFluid: sixEquation fullyCoupled needs implicitPV"
                    " true: the five-row block Newton extends the implicitPV"
                    " block system");
        // 5.690: saddlePoint is redundant on the fullyCoupled arm (the
        // five-row block always prices the live p(alpha, mG, T) gradient
        // columns, the very thing saddlePoint asks the four-row arm to add).
        // Accepting true as a no-op keeps one meaning per flag and lets a
        // deck carry the same sixEquation{} block across both arms; false and
        // absent are unchanged.
        if (c.sixEquation.fullyCoupled && !c.thermalOn)
            cfFatal("twoFluid: sixEquation fullyCoupled needs thermal{}:"
                    " the energy row puts T in the block Newton");
        // 5.734 (PTCPL): phaseThermal joins the six-row block (W = 6 with
        // Tl/Tg as the 5th/6th unknowns) when the block arm is declared -
        // the thermal{} constructor gate enforces the arm's closure
        // requirements (gasR > 0, no composition/blackOil/massTransfer,
        // no reaction or momentum opt-ins). A sixEquation deck without
        // implicitPV still refuses below.
        if (c.sixEquation.fullyCoupled && c.thermal.phaseThermalOn
            && !c.sixEquation.implicitPV)
            cfFatal("twoFluid: sixEquation fullyCoupled conflicts with"
                    " thermal phaseThermal on the four-row arm: the"
                    " two-temperature split needs the six-row block"
                    " (implicitPV with fullyCoupled)");
        // 5.692: htc{} is accepted on fullyCoupled: the film coefficient is
        // refreshed from the post-transport state and held as the step's wall
        // secant (wallConductancePerLength), the same series resistance
        // thermalStep uses.
        // 5.695: formation{} is accepted on fullyCoupled. The rock top node
        // formT_[i][0] is held as the step's wall temperature during the
        // Newton solve (the same lagged top thermalStep's section solve sees),
        // and formationStep() marches the radial rock with the committed T
        // after the block, refreshing the wall-heat report at the new top.
        // 5.696: hydrate/wax/freezeout are accepted on fullyCoupled: their
        // local increments are frozen at the old committed state before the
        // warm-up, the hydrate gas sink enters R4 and latent release enters
        // R5, and the increments are added to the transported stores after
        // the block (the split local-reaction order, held lagged over Newton).
        // 5.694: blackOil{} is accepted on fullyCoupled: the block prices the
        // live black-oil inverted pressure p(alpha,mG,T) with exact dp/dm,
        // dp/dalpha and central-difference dp/dT columns; a positive
        // relaxation drives the solution-gas point exchange in the same block
        // with the frozen equilibrium gas fraction and tauEff=relax+dt.
        // 5.697: coupledFlash is accepted on fullyCoupled. Every coupled cell
        // prices p = p_PR(rho, T, y*(rho,T)) from the same coupledFlashAtRho
        // fixed point the split closure uses, with dp/dm, dp/dalpha and dp/dT
        // central differences of that coupled map (the warm-started flash
        // carries dy/drho and dy/dT). Laged PR cells and per-zone coupledFlash
        // overrides share the same per-cell branch (coupledFlashAtCell).
        // 5.691: non-implicit massTransfer is accepted on fullyCoupled: the
        // fractional point rate w*(mEq-m), w=dt/(tau+dt), is the same block
        // source with tauEff=tau+dt (exact alpha/mG columns + latent heat),
        // and massTransferStep skips the block-owned update.
        // 5.544 (P0-1): the limiter now also drives the implicitPV arm (the
        // limited slopes are frozen per Newton solve and refreshed in an
        // outer Picard loop); the explicit arm keeps its Godunov transport.
        if (enable)
        {
            // the phase rows drive on the cell's own pressure gradient:
            // without the gas law there is no p field to take a gradient of
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: sixEquation needs the gas EOS (fluid"
                        " gasR > 0): the phase rows drive on the cell"
                        " pressure gradient");
            // the drag pricing reuses the dynamic closure's K = C|uG-uL|
            // (interfacialDrag > 0 is already enforced for that closure)
            if (c.closure.model != 2)
                cfFatal("twoFluid: sixEquation reuses the dynamic closure"
                        " interfacialDrag K pricing: declare closure model"
                        " dynamic");
            // a rate boundary imposes the mixture velocity the six-equation
            // row derives from its own phase state; a sealed end pins it to
            // zero - both are the imposed-velocity family the distributed
            // solve replaces
            if (c.inlet.type == TwoFluidBoundary::Type::phaseRates
                || c.outlet.type == TwoFluidBoundary::Type::phaseRates)
                cfFatal("twoFluid: sixEquation conflicts with a phaseRates"
                        " boundary: the rate row imposes the mixture"
                        " velocity the phase rows own");
            if (c.inlet.type == TwoFluidBoundary::Type::sealed
                || c.outlet.type == TwoFluidBoundary::Type::sealed)
                cfFatal("twoFluid: sixEquation conflicts with a sealed"
                        " boundary: the same imposed-velocity family pins"
                        " the mixture row the phase rows derive");
        }
        c.sixEquationOn = enable;
    }

    // 5.487 (MTFULL): massTransfer implicit true lives in the six-equation
    // block-Newton rows, which are only built by sixEquation implicitPV; the
    // block is parsed before sixEquation{}, so the cross gate waits here.
    if (c.massTransferOn && c.massTransferImplicit
        && !(c.sixEquationOn && c.sixEquation.implicitPV))
        cfFatal("twoFluid: massTransfer implicit needs sixEquation"
                " implicitPV true: the transfer source enters the"
                " block-Newton rows implicitPV builds");

    // 5.517 (EOSCPL): coupledFlash closes the PR pressure against the flash
    // fixed point, so it has no meaning without the PR gas EOS.
    if (c.compositionCoupledFlash && !c.compositionRealGas)
        cfFatal("twoFluid: composition coupledFlash true needs eos"
                " pengRobinson: the fixed point closes the PR pressure"
                " against the per-cell flash");

    // 5.518 (BLACKOIL): the cross-block gates of blackOil{}. The closure
    // prices a gas inventory with the black-oil gas EOS and resolves its own
    // solution-gas exchange, so it needs the gas inventory path, cannot share
    // a cell with the composition flash, and the finite-amplitude acoustic
    // closure is calibrated on the ideal-gas p-V law.
    if (c.blackOilOn)
    {
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: blackOil needs the gas EOS (fluid gasR > 0):"
                    " the closure prices a gas inventory");
        if (c.compositionOn)
            cfFatal("twoFluid: blackOil conflicts with composition: one"
                    " transient fluid model per deck");
        // massTransfer{} requires composition{} (its own cross gate), which
        // this block already refuses; the solution-gas exchange is
        // blackOil{ relaxation tau; }.
        if (c.acousticsOn && c.acoustics.nonlinear)
            cfFatal("twoFluid: blackOil conflicts with acoustics nonlinear"
                    " true: the finite-amplitude barotropic closure is"
                    " calibrated on the ideal-gas p-V law yet - use the"
                    " linear acoustics arms (explicit or implicit)");
    }

    // 5.483 (REALEOS): the cross-block gates of composition{ eos pengRobinson; }.
    // The closure prices a gas inventory with the PR kernel and the last flash's
    // gas composition; the blocks below either have no gas inventory to price,
    // no PR liquid partition yet, or a compliance still derived from gasR T.
    if (c.compositionRealGas)
    {
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: composition eos pengRobinson needs the gas EOS"
                    " (fluid gasR > 0): the closure prices a gas inventory");
        if (c.compositionThreePhase)
            cfFatal("twoFluid: composition eos pengRobinson conflicts with"
                    " threePhase true: the aqueous partition is not priced by"
                    " the real-gas pressure closure yet");
        if (c.acousticsOn && c.acoustics.nonlinear)
            cfFatal("twoFluid: composition eos pengRobinson conflicts with"
                    " acoustics nonlinear true: the finite-amplitude"
                    " barotropic closure is calibrated on the ideal-gas p-V"
                    " law yet - use the linear acoustics arms (explicit or"
                    " implicit)");
    }

    // 5.550 (GASCOMP): the independent gas-phase tracer rides the default
    // transport step's gas mass flux and replaces the flash gas composition
    // in the PR pressure closure, so it has no gas inventory without the gas
    // EOS, no fixed point with coupledFlash (case-level or per-zone), and no
    // transport in the six-equation corrector (gas mass is not moved by the
    // default transport step there).
    if (c.compositionGasPhase)
    {
        if (!(c.fluid.gasR > 0))
            cfFatal("twoFluid: composition gasComposition needs the gas EOS"
                    " (fluid gasR > 0): the gas-phase tracer rides the gas"
                    " mass flux");
        if (c.compositionCoupledFlash)
            cfFatal("twoFluid: composition gasComposition conflicts with"
                    " coupledFlash: the independent gas composition replaces"
                    " the flash fixed-point gas composition");
        for (const TwoFluidFluidZone& zn : c.fluidZones)
            if (zn.coupledFlash == 1)
                cfFatal("twoFluid: composition gasComposition conflicts with"
                        " fluidZones zone '" + zn.name + "' coupledFlash true:"
                        " the independent gas composition replaces the flash"
                        " fixed-point gas composition");
        if (c.sixEquationOn)
            cfFatal("twoFluid: composition gasComposition conflicts with"
                    " sixEquation: the gas-phase tracer is transported by the"
                    " default transport step, not the six-equation corrector");
    }

    // 5.551 (FEEDSRC): the feed sources live on the default momentum/thermal
    // rows: the six-equation distributed phase rows and the fully-coupled
    // block energy row carry no feed source, and the sealed/rate inlet rows
    // impose vM directly and never read the lumped feed momentum.
    if (c.distFeedOn)
        for (const TwoFluidDistFeed& fd : c.distFeeds)
        {
            if (fd.liquidVelocityDeclared || fd.gasVelocityDeclared)
            {
                if (c.sixEquationOn)
                    cfFatal("twoFluid: feed source '" + fd.name
                            + "' momentum source conflicts with sixEquation:"
                              " the distributed phase rows do not read the"
                              " lumped feed momentum");
                if (c.inlet.type == TwoFluidBoundary::Type::sealed
                    || c.inlet.type == TwoFluidBoundary::Type::phaseRates)
                    cfFatal("twoFluid: feed source '" + fd.name
                            + "' momentum source needs a pressure-driven inlet"
                              " (fixedPressure): the sealed/rate momentum row"
                              " imposes vM");
            }
        }

        // 5.552 (ZONEPVT): cross gates for a zone that carries a tabulated
        // two-phase PVT table. The table prices the default transport /
        // momentum / thermal closures (pressure from rhoG(p), phase
        // densities/viscosities from p); the clauses below either price a
        // different closure or read the declared constants directly, so they
        // are refused loudly rather than silently bypassing the table.
        bool anyTabulatedZone = false;
        for (const TwoFluidFluidZone& zn : c.fluidZones)
            if (zn.tabulated) { anyTabulatedZone = true; break; }
        if (anyTabulatedZone)
        {
            if (!(c.fluid.gasR > 0))
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT needs"
                        " the gas EOS switch (fluid gasR > 0): the transient"
                        " gas inventory closure rides it");
            if (c.sixEquationOn)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with sixEquation{}: the six-equation"
                        " pressure columns are not wired to a zone table");
            if (c.acousticsOn)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with acoustics{}: the acoustic layer is"
                        " anchored on the declared gas constant");
            if (c.slugTrackingOn)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with slugTracking{}: the slug closures"
                        " price the declared densities");
            if (c.terrainOn)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with terrain{}: the terrain slug closures"
                        " price the declared densities");
            if (c.purgeWaveOn)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with purgeWave{}: the purge closure prices"
                        " the declared densities");
            if (c.compositionFlashFeedback)
                cfFatal("twoFluid: a tabulated fluidZones two-phase PVT"
                        " conflicts with composition flashFeedback true: the"
                        " flash mixture density would replace the table"
                        " mixture density");
            if (c.distFeedOn)
                for (const TwoFluidDistFeed& fd : c.distFeeds)
                    if (fd.liquidVelocityDeclared || fd.gasVelocityDeclared
                        || fd.temperatureDeclared)
                        cfFatal("twoFluid: feed source '" + fd.name
                                + "' momentum/energy source conflicts with a"
                                  " tabulated fluidZones two-phase PVT: the"
                                  " feed weights read the declared densities");
        }

    if (caseDict.has("zoneTracking"))
    {
        const Dictionary& zt = caseDict.getDict("zoneTracking");
        c.zoneTracking.enabled = true;
        c.zoneTracking.threshold = zt.getScalarOr("threshold", c.zoneTracking.threshold);
        if (!c.compositionOn)
            cfFatal("twoFluid: zoneTracking{} needs composition{} (transported component fields)");
        if (!(c.zoneTracking.threshold > 0) || !(c.zoneTracking.threshold < 1))
            cfFatal("twoFluid: zoneTracking threshold must be in (0,1)");
        if (c.compositionZones.empty() && c.fluidZones.empty())
            cfFatal("twoFluid: zoneTracking{} needs composition zones{} or fluidZones{}");
    }
    // 5.736 (TFVALVE) run gates, checked after the boundaries are loaded
    // (a valve throttles the lumped mixture momentum row, so it needs the
    // row to answer to a declared drive): no rate-driven inlet (the
    // boundary imposes the velocity, the valve cannot throttle it), no
    // both-sealed line (the flux vanishes already), and no sixEquation
    // (the distributed phase rows own the momentum and carry no
    // concentrated K account). The network branch carries per-pipe valves
    // instead and checks its far ends at construction.
    if (c.valve.on)
    {
        if (c.sixEquationOn)
            cfFatal("twoFluid: a pipe valve conflicts with sixEquation: the"
                    " distributed phase rows own the momentum and carry no"
                    " concentrated K account");
        if (c.inlet.type == TwoFluidBoundary::Type::phaseRates)
            cfFatal("twoFluid: a pipe valve conflicts with a rate inlet:"
                    " the boundary imposes the velocity, the valve cannot"
                    " throttle it");
        if (c.inlet.type == TwoFluidBoundary::Type::sealed
            && c.outlet.type == TwoFluidBoundary::Type::sealed)
            cfFatal("twoFluid: a pipe valve on a sealed line is redundant:"
                    " both ends are sealed and the flux vanishes already");
    }
    return c;
}

TwoFluidNetworkCase loadTwoFluidNetworkCase(const Dictionary& caseDict)
{
    // E7c (5.183): the acoustic layer is a serial-row feature - the
    // network report has no pA/aunode columns yet, so a network
    // declaration would run unreported physics. Loud, not silent.
    if (caseDict.has("acoustics"))
        cfFatal("twoFluid: acoustics is a serial-row feature; the branch"
                " network row carries no acoustic report columns yet");
    // 5.187: the risk report is a serial-row feature for the same reason - the
    // network frame has no `risk` columns, and a declaration that runs
    // unreported physics is refused rather than swallowed.
    if (caseDict.has("riskReport"))
        cfFatal("twoFluid: riskReport is a serial-row feature; the branch"
                " network row carries no risk report columns yet");
    // 5.227/5.228/5.230: same rule for the three opt-in blockage, wear and
    // ambient-schedule blocks - the network report carries no blk/wallT
    // columns, so a declaration there would run unreported physics.
    if (caseDict.has("blockage"))
        cfFatal("twoFluid: blockage is a serial-row feature; the branch"
                " network row carries no blockage report columns yet");
    if (caseDict.has("hydraulicFeedback"))
        cfFatal("twoFluid: hydraulicFeedback is a serial-row feature; the"
                " branch network row carries no wear report columns yet");
    if (caseDict.has("ambientSchedule"))
        cfFatal("twoFluid: ambientSchedule is a serial-row feature; the"
                " branch network row carries no wallT report columns yet");
    // 5.519 (DISTFEED): the distributed feed sources are a serial-row feature
    // - the network frame carries no feed report columns and the branch
    // coupling owns the pipe inventories.
    if (caseDict.has("feed"))
        cfFatal("twoFluid: feed is a serial-row feature; the branch network"
                " row carries no distributed-feed report columns yet");
    // 5.527 (GLTRANS): same rule for gasLift - the network frame carries no
    // gasLift columns and the junction Newton owns the branch inventories.
    if (caseDict.has("gasLift"))
        cfFatal("twoFluid: gasLift is a serial-row feature; the branch network"
                " row carries no gasLift report columns yet");
    // 5.229 (H1b): same rule for the six-equation block - the network frame
    // carries no uG/uL columns and the junction Newton owns the branch
    // velocity, so a declaration there would run unreported physics.
    if (caseDict.has("sixEquation"))
        cfFatal("twoFluid: sixEquation is a serial-row feature; the branch"
                " network row carries no phase velocity report columns yet");
    // 5.272-5.278: the flow-assurance family follows the same rule - the
    // network frame carries none of the new hdep/wdep/titration/sdep/vcrit/
    // slugstat/sandprod columns, so a declaration there would run
    // unreported physics.
    for (const char* block : {"hydrateDeposit", "waxDeposit",
                              "asphalteneTitration", "scaleDeposit",
                              "sandTransport", "slugStats",
                              "sandProduction", "freezeout"})
    {
        if (caseDict.has(block))
            cfFatal(std::string("twoFluid: ") + block
                    + " is a serial-row feature; the branch network row"
                      " carries no flow-assurance report columns for it yet");
    }
    TwoFluidNetworkCase nc;
    nc.perPipe.networkMode = true;
    loadTwoFluidCommon(caseDict, nc.perPipe);
    // 5.530 (THCONS): the three-phase conservation report columns (aO/aW/aG
    // and the per-face phase fluxes) exist only on the serial row.
    if (nc.perPipe.waterPhaseOn
        && nc.perPipe.waterPhase.threePhaseConservation)
        cfFatal("twoFluid: waterPhase threePhaseConservation is a serial-row"
                " feature; the branch network row carries no phase-flux"
                " report columns yet");
    // 5.531 (EMULRHEO): the emulsion constitutive report columns (tauY,
    // tauE, solid) exist only on the serial row.
    if (nc.perPipe.emulsionOn && nc.perPipe.emulsion.rheology.on)
        cfFatal("twoFluid: emulsion rheology is a serial-row feature; the"
                " branch network row carries no rheology report columns yet");
    // 5.532 (WATMOMP): the independent water-momentum report columns exist
    // only on the serial row.
    if (nc.perPipe.waterPhaseOn && nc.perPipe.waterPhase.waterMomentum)
        cfFatal("twoFluid: waterPhase waterMomentum is a serial-row feature;"
                " the branch network row carries no water-momentum report"
                " columns yet");
    // 5.533 (SLUGCAP): the slug-capture report columns and the capture
    // ledger exist only on the serial row.
    if (caseDict.has("slugCapture"))
        cfFatal("twoFluid: slugCapture is a serial-row feature; the branch"
                " network row carries no slug-capture report columns yet");
    // 5.534 (THPHASE): the phase-thermal report columns exist only on the
    // serial row.
    if (nc.perPipe.thermalOn && nc.perPipe.thermal.phaseThermalOn)
        cfFatal("twoFluid: thermal phaseThermal is a serial-row feature;"
                " the branch network row carries no phase-thermal report"
                " columns yet");

    if (!caseDict.has("network"))
        cfFatal("twoFluid: network case has no network{} block");
    const Dictionary& nd = caseDict.getDict("network");
    if (!nd.has("pipes")) cfFatal("twoFluid: network{} needs pipes{}");
    const Dictionary& ps = nd.getDict("pipes");
    for (const std::string& k : ps.keys())
    {
        const Dictionary& pd = ps.getDict(k);
        TwoFluidGeo g;
        g.name = k;
        g.length = pd.getScalar("length");
        g.diameter = pd.getScalar("diameter");
        if (pd.has("dInner"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares dInner: the "
                    "annulus section (5.73) is a steady-network declaration");
        if (pd.has("ductHeight"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares ductHeight: the "
                    "rectangular duct (5.80) is a steady-network declaration");
        if (pd.has("eccentricity"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares eccentricity: the "
                    "eccentric annulus (5.87) is a steady-network declaration");
        if (pd.has("flowPattern"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares flowPattern: the "
                    "writable flow-pattern dispatch (5.88) overrides the "
                    "Beggs-Brill map of the steady black-oil network; the "
                    "two-fluid row classifies its own regimes");
        if (pd.has("flowPatternMap"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares flowPatternMap: "
                    "the map-selection axis belongs to the steady black-oil "
                    "network; the two-fluid row classifies its own regimes");
        if (pd.has("liftDomePressure") || pd.has("liftAreaRatio")
            || pd.has("liftSpringPressure") || pd.has("liftDischargeCoeff")
            || pd.has("liftKappa"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares a lift valve: the "
                    "gas-lift valve (5.89) is a steady-network injection-string "
                    "element priced on node pressures; the two-fluid row moves "
                    "its own phases and has no bellows to open");
        if (pd.has("rodPlungerDiameter") || pd.has("rodStrokeLength")
            || pd.has("rodStrokesPerMinute") || pd.has("rodDiameter")
            || pd.has("rodLength") || pd.has("rodYoungModulus")
            || pd.has("rodDensity"))
            cfFatal("twoFluid: pipe '" + g.name + "' declares a rod pump: the "
                    "subsurface rod pump (5.90) is a steady-network element "
                    "whose rate is its stroke times its barrel; the two-fluid "
                    "row moves its own phases through the bore and has no "
                    "polished rod to pull a card against");
        g.roughness = pd.getScalarOr("roughness", 0.0);
        g.angleDeg = pd.getScalarOr("angleDeg", 0.0);
        g.sections = static_cast<int>(pd.getScalarOr("sections", 50.0));
        // 5.736 (TFVALVE): a per-pipe valve rides the same mixture momentum
        // row through the network Newton
        loadTwoFluidValve(pd, g.name, nc.valves[g.name]);
        if (!nc.valves[g.name].on) nc.valves.erase(g.name);
        nc.pipes.push_back(g);
    }
    if (!nd.has("junctions")) cfFatal("twoFluid: network{} needs junctions{}");
    const Dictionary& js = nd.getDict("junctions");
    for (const std::string& k : js.keys())
    {
        const Dictionary& jd = js.getDict(k);
        TwoFluidJunctionSpec s;
        s.name = k;
        s.ends = jd.getWordList("ends");
        if (s.ends.size() < 2)
            cfFatal("twoFluid: junction '" + k + "' needs at least two ends");
        nc.junctions.push_back(s);
    }
    if (nd.has("boundaries"))
    {
        const Dictionary& bd = nd.getDict("boundaries");
        for (const std::string& k : bd.keys())
        {
            if (k.rfind('.') == std::string::npos)
                cfFatal("twoFluid: network boundary key '" + k
                        + "' must be pipe.inlet or pipe.outlet");
            nc.boundaries[k] = loadTwoFluidBoundary(bd.getDict(k));
        }
    }
    for (const auto& entry : nc.boundaries)
        if (entry.second.schedule.size() > 0)
            cfFatal("twoFluid: rate schedules do not support network"
                    " junctions (boundary '" + entry.first + "')");

    // topology validation: every pipe joins one or two junctions (a span
    // carries none), that/those ends boundary-free, a single-junction
    // pipe's other end carrying a boundary; a rate-driven far end must
    // inject toward the junction; the dynamic/full closures do not
    // support junctions yet
    if (nc.perPipe.closure.model == 2 || nc.perPipe.closure.model == 3)
        cfFatal("twoFluid: the dynamic/full closures do not support"
                " junctions yet");
    std::map<std::string, char> junctionEnd; // "pipe.inlet" -> i/o
    for (const TwoFluidJunctionSpec& j : nc.junctions)
    {
        for (const std::string& ref : j.ends)
        {
            const auto dot = ref.rfind('.');
            if (dot == std::string::npos)
                cfFatal("twoFluid: junction end '" + ref
                        + "' must be pipe.inlet or pipe.outlet");
            const std::string p = ref.substr(0, dot);
            const std::string e = ref.substr(dot + 1);
            if (e != "inlet" && e != "outlet")
                cfFatal("twoFluid: junction end '" + ref + "' must end in"
                        " .inlet or .outlet");
            bool found = false;
            for (const TwoFluidGeo& g : nc.pipes) found |= g.name == p;
            if (!found)
                cfFatal("twoFluid: junction '" + j.name + "' references"
                        " unknown pipe '" + p + "'");
            const std::string key = p + "." + e;
            if (junctionEnd.count(key))
                cfFatal("twoFluid: pipe end '" + key + "' joins two"
                        " junctions");
            junctionEnd[key] = e == "outlet" ? 'o' : 'i';
        }
    }
    for (const TwoFluidGeo& g : nc.pipes)
    {
        const bool inJ = junctionEnd.count(g.name + ".inlet") > 0;
        const bool outJ = junctionEnd.count(g.name + ".outlet") > 0;
        if (!inJ && !outJ)
            cfFatal("twoFluid: pipe '" + g.name
                    + "' needs one or two junction ends");
        if (inJ && outJ) continue; // span between two junctions: both ends
                                   // boundary-free, driven by pJ at each
        const std::string farKey = g.name + (inJ ? ".outlet" : ".inlet");
        if (!nc.boundaries.count(farKey))
            cfFatal("twoFluid: pipe '" + g.name + "' end '" + farKey
                    + "' has no boundary and no junction");
        const std::string jKey = g.name + (inJ ? ".inlet" : ".outlet");
        if (nc.boundaries.count(jKey))
            cfFatal("twoFluid: junction end '" + jKey
                    + "' must not also carry a boundary");
        const TwoFluidBoundary& far = nc.boundaries.at(farKey);
        if (far.type == TwoFluidBoundary::Type::phaseRates)
        {
            if (far.vsl + far.vsg < 0)
                cfFatal("twoFluid: phaseRates injection with negative total"
                        " rate is not supported");
            if (!outJ)
                cfFatal("twoFluid: pipe '" + g.name + "': a rate-driven far"
                        " end needs the junction at its outlet");
        }
        if (nc.perPipe.thermalOn
            && far.type != TwoFluidBoundary::Type::sealed
            && !(far.temperature > 0))
            cfFatal("twoFluid: pipe '" + g.name
                    + "': thermal on needs a far-end temperature");
    }

    return nc;
}

TwoFluidNetwork::TwoFluidNetwork(const TwoFluidNetworkCase& c)
    : cfg_(c)
{
    for (int i = 0; i < static_cast<int>(cfg_.pipes.size()); ++i)
        pipeIndex_[cfg_.pipes[i].name] = i;

    // 5.489 (NETLOOP): a junction's pressure reference need not sit on one of
    // its own far ends; through span pipes it may be inherited from any
    // junction in the same connected component (a ring anchored at one node
    // is determined). localRef records which junctions carry their own
    // fixed-pressure far end; components and loop warm starts are resolved
    // after all junctions are built.
    std::vector<bool> localRef;
    for (const TwoFluidJunctionSpec& js : cfg_.junctions)
    {
        Junction jn;
        jn.name = js.name;
        jn.alphaJ = cfg_.perPipe.alpha0;
        jn.waterJ = cfg_.perPipe.water0;
        jn.hydrateJ = cfg_.perPipe.hydrateOn ? cfg_.perPipe.hydrate.initial
                                             : 0.0;
        jn.waxJ = cfg_.perPipe.waxOn ? cfg_.perPipe.wax.initial : 0.0;
        jn.entrJ = cfg_.perPipe.entrainmentOn
                       ? cfg_.perPipe.entrainment.initial
                       : 0.0;
        jn.inhibJ = cfg_.perPipe.inhibitorOn
                        ? cfg_.perPipe.inhibitor.initial
                        : 0.0;
        jn.sandJ = cfg_.perPipe.sandOn ? cfg_.perPipe.sand.initial : 0.0;
        jn.zJ = cfg_.perPipe.compositionOn ? cfg_.perPipe.compositionZ0
                                           : std::vector<double>(); // G1
        jn.tJ = cfg_.perPipe.temperature0;
        jn.rhoJ = cfg_.perPipe.fluid.rhoG;
        bool pressureRef = false;
        for (const std::string& ref : js.ends)
        {
            const auto dot = ref.rfind('.');
            EndRef e;
            e.pipe = pipeIndex_.at(ref.substr(0, dot));
            e.atOutlet = ref.substr(dot + 1) == "outlet";
            const std::string farKey = cfg_.pipes[e.pipe].name
                                     + (e.atOutlet ? ".inlet" : ".outlet");
            // a span pipe's far end is another junction end: no boundary,
            // keep the default-constructed (sealed) EndRef.far - the warm
            // start skips it and the per-step global solve drives the span
            // from its two junction pressures
            const auto farIt = cfg_.boundaries.find(farKey);
            if (farIt != cfg_.boundaries.end()) e.far = farIt->second;
            pressureRef |= e.far.type
                        == TwoFluidBoundary::Type::fixedPressure;
            jn.ends.push_back(e);
        }
        localRef.push_back(pressureRef);
        jn.p = 0.0; // non-local junctions are filled by the loop warm start
                    // below; local ones keep the conductance-weighted mean of
                    // their far fixed pressures (the t = 0 report and the
                    // Newton warm start)
        if (pressureRef)
        {
            const TwoFluidFluid& f = cfg_.perPipe.fluid;
            const double a0 = cfg_.perPipe.alpha0;
            const double muBar = a0 * f.muL + (1.0 - a0) * f.muG;
            double num = 0, den = 0;
            for (const EndRef& e : jn.ends)
            {
                if (e.far.type != TwoFluidBoundary::Type::fixedPressure)
                    continue;
                const TwoFluidGeo& g = cfg_.pipes[e.pipe];
                const double cond = M_PI * g.diameter * g.diameter / 4.0
                                  * g.diameter * g.diameter
                                  / (32.0 * muBar * g.length);
                num += cond * e.far.pressure;
                den += cond;
            }
            jn.p = num / den;
        }
        junctions_.push_back(jn);
    }

    // 5.489 (NETLOOP): validate the pressure reference per connected
    // component of the span-pipe graph, then warm-start the junctions that
    // have no local fixed-pressure far end from the steady laminar
    // conductance solution over that graph (local junctions keep the exact
    // 5.77 formula above, so existing topologies are unchanged bit for bit).
    {
        const int nj = static_cast<int>(junctions_.size());
        const int nPipes = static_cast<int>(cfg_.pipes.size());
        std::vector<int> jIn(nPipes, -1), jOut(nPipes, -1);
        for (int j = 0; j < nj; ++j)
            for (const EndRef& e : junctions_[j].ends)
                (e.atOutlet ? jOut : jIn)[e.pipe] = j;
        const TwoFluidFluid& f = cfg_.perPipe.fluid;
        const double a0 = cfg_.perPipe.alpha0;
        const double muBar = a0 * f.muL + (1.0 - a0) * f.muG;
        // span-pipe graph: an edge between the two junctions of a pipe
        // whose ends both sit on junctions; its weight is the laminar
        // conductance A D^2 / (32 mu L) used by the local mean above
        std::vector<std::vector<std::pair<int, double>>> adj(nj);
        for (int i = 0; i < nPipes; ++i)
        {
            if (jIn[i] < 0 || jOut[i] < 0 || jIn[i] == jOut[i]) continue;
            const TwoFluidGeo& g = cfg_.pipes[i];
            const double cond = M_PI * g.diameter * g.diameter / 4.0
                              * g.diameter * g.diameter
                              / (32.0 * muBar * g.length);
            adj[jIn[i]].push_back({jOut[i], cond});
            adj[jOut[i]].push_back({jIn[i], cond});
        }
        std::vector<int> comp(nj, -1);
        int nComp = 0;
        for (int j = 0; j < nj; ++j)
        {
            if (comp[j] >= 0) continue;
            std::vector<int> stack(1, j);
            comp[j] = nComp;
            bool hasRef = false;
            while (!stack.empty())
            {
                const int u = stack.back();
                stack.pop_back();
                hasRef = hasRef || localRef[u];
                for (const auto& nb : adj[u])
                    if (comp[nb.first] < 0)
                    {
                        comp[nb.first] = nComp;
                        stack.push_back(nb.first);
                    }
            }
            if (!hasRef)
                cfFatal("twoFluid: junction '" + junctions_[j].name
                        + "' has no pressure reference (needs a fixed-pressure"
                          " far end in its connected component)");
            ++nComp;
        }
        // loop warm start: solve sum_neighbors c (p_j - p_k) = 0 on the
        // junctions without a local far fixed pressure, with the local
        // junctions held at their conductance-weighted values
        std::vector<int> freeJ;
        std::vector<int> posJ(nj, -1);
        for (int j = 0; j < nj; ++j)
            if (!localRef[j])
            {
                posJ[j] = static_cast<int>(freeJ.size());
                freeJ.push_back(j);
            }
        const int m = static_cast<int>(freeJ.size());
        if (m > 0)
        {
            std::vector<std::vector<double>> A(
                m, std::vector<double>(m, 0.0));
            std::vector<double> rhs(m, 0.0);
            for (int k = 0; k < m; ++k)
            {
                const int j = freeJ[k];
                double diag = 0.0;
                for (const auto& nb : adj[j])
                {
                    diag += nb.second;
                    if (localRef[nb.first])
                        rhs[k] += nb.second * junctions_[nb.first].p;
                    else
                        A[k][posJ[nb.first]] -= nb.second;
                }
                A[k][k] += diag;
            }
            detail::solveDenseLinear(A, rhs);
            for (int k = 0; k < m; ++k) junctions_[freeJ[k]].p = rhs[k];
        }
    }

    for (int i = 0; i < static_cast<int>(cfg_.pipes.size()); ++i)
    {
        const TwoFluidGeo& g = cfg_.pipes[i];
        TwoFluidCase pc = cfg_.perPipe;
        pc.pipes.assign(1, g);
        // the junction end gets a placeholder ghost (fixed pressure at the
        // initial state) that the per-step network solve overwrites
        TwoFluidBoundary junctionGhost;
        junctionGhost.type = TwoFluidBoundary::Type::fixedPressure;
        junctionGhost.pressure = 0;
        junctionGhost.alpha = pc.alpha0;
        junctionGhost.waterFraction = pc.water0;
        junctionGhost.hydrateFraction
            = pc.hydrateOn ? pc.hydrate.initial : 0.0;
        junctionGhost.waxDepositFraction
            = pc.waxOn ? pc.wax.initial : 0.0;
        junctionGhost.entrainedFraction
            = pc.entrainmentOn ? pc.entrainment.initial : 0.0;
        junctionGhost.inhibitorFraction
            = pc.inhibitorOn ? pc.inhibitor.initial : 0.0;
        junctionGhost.sandFraction
            = pc.sandOn ? pc.sand.initial : 0.0;
        junctionGhost.zInlet = pc.compositionOn ? pc.compositionZ0
                                                : std::vector<double>();
        junctionGhost.temperature = pc.temperature0;
        bool jIn = false, jOut = false;
        for (const Junction& jn : junctions_)
            for (const EndRef& e : jn.ends)
                if (e.pipe == i) (e.atOutlet ? jOut : jIn) = true;
        // junction ends get the placeholder ghost the per-step network
        // solve overwrites; the loader guarantees every non-junction end
        // carries a boundary
        pc.inlet = jIn ? junctionGhost
                       : cfg_.boundaries.at(g.name + ".inlet");
        pc.outlet = jOut ? junctionGhost
                         : cfg_.boundaries.at(g.name + ".outlet");
        // 5.736 (TFVALVE): apply the per-pipe valve and refuse the
        // combinations the row cannot price (the same run gates the serial
        // loader enforces)
        const auto vit = cfg_.valves.find(g.name);
        if (vit != cfg_.valves.end() && vit->second.on)
        {
            pc.valve = vit->second;
            const TwoFluidBoundary* far = nullptr;
            if (!jIn) far = &pc.inlet;
            else if (!jOut) far = &pc.outlet;
            if (far && far->type == TwoFluidBoundary::Type::phaseRates)
                cfFatal("twoFluid: pipe '" + g.name + "' carries a valve"
                        " on a rate-driven end: the boundary imposes the"
                        " velocity, the valve cannot throttle it");
            if (far && far->type == TwoFluidBoundary::Type::sealed)
                cfFatal("twoFluid: pipe '" + g.name + "' carries a valve"
                        " on a sealed dead leg: the flux vanishes"
                          " already");
        }
        pipes_.push_back(std::make_unique<TwoFluidPipe>(pc));
    }
}

void TwoFluidNetwork::step(double dt)
{
    if (!(dt > 0)) cfFatal("twoFluid: dt must be positive");
    // 5.736 (TFVALVE): the Newton below evaluates the residual before the
    // pipes march, so the step clock (and the frozen valve K) must be
    // recorded first; pipe->step(dt) re-records it, idempotently.
    for (auto& p : pipes_) p->noteStep(dt);
    solveNetwork(dt);
    for (auto& p : pipes_) p->step(dt);
    t_ += dt;
}

void TwoFluidNetwork::solveNetwork(double dt)
{
    const int np = static_cast<int>(pipes_.size());
    const int nj = static_cast<int>(junctions_.size());

    // per-pipe junction ends (-1 = no junction at that end)
    std::vector<int> jIn(np, -1), jOut(np, -1);
    for (int j = 0; j < nj; ++j)
        for (const EndRef& e : junctions_[j].ends)
            (e.atOutlet ? jOut : jIn)[e.pipe] = j;

    auto endBoundary = [&](int i, bool atInlet) -> const TwoFluidBoundary*
    {
        const std::string key = cfg_.pipes[i].name
                              + (atInlet ? ".inlet" : ".outlet");
        const auto it = cfg_.boundaries.find(key);
        return it == cfg_.boundaries.end() ? nullptr : &it->second;
    };

    // pipe classification: free = pressure-driven (unknown velocity) -
    // either a fixed-pressure far end or a span between two junctions;
    // otherwise the velocity is imposed (rate far end, or sealed dead leg)
    std::vector<bool> freePipe(np, false);
    std::vector<double> pFarIn(np, 0.0), pFarOut(np, 0.0), uImposed(np, 0.0);
    std::vector<int> pos(np, -1); // row/column of the free pipes
    int nf = 0;
    for (int i = 0; i < np; ++i)
    {
        const bool span = jIn[i] >= 0 && jOut[i] >= 0;
        const TwoFluidBoundary* far
            = span ? nullptr : endBoundary(i, jIn[i] < 0);
        if (span
            || (far && far->type == TwoFluidBoundary::Type::fixedPressure))
        {
            freePipe[i] = true;
            pos[i] = nf++;
            if (!span)
            {
                if (jIn[i] < 0) pFarIn[i] = far->pressure;
                else pFarOut[i] = far->pressure;
            }
        }
        else if (far && far->type == TwoFluidBoundary::Type::phaseRates)
            uImposed[i] = far->vsl + far->vsg;
        // sealed far end: dead leg, uImposed stays 0
    }

    // unknowns: the free pipes' velocities (pipe order), then the junction
    // pressures; the momentum rows are pipe-diagonal in the velocities but
    // couple to the junction pressures at the pipe's ends (a span couples
    // to both), the balance rows couple the free velocities per junction
    const int pBase = nf;
    std::vector<double> x(nf + nj, 0.0);
    for (int i = 0; i < np; ++i)
        if (freePipe[i]) x[pos[i]] = pipes_[i]->mixtureVelocity();
    for (int j = 0; j < nj; ++j) x[pBase + j] = junctions_[j].p;

    // the pressure at a pipe end: the junction pressure there, or the far
    // fixed pressure
    auto pEnd = [&](int i, bool atInlet, const std::vector<double>& xv)
    {
        const int j = atInlet ? jIn[i] : jOut[i];
        if (j >= 0) return xv[pBase + j];
        return atInlet ? pFarIn[i] : pFarOut[i];
    };
    auto uOf = [&](int i, const std::vector<double>& xv)
    {
        return freePipe[i] ? xv[pos[i]] : uImposed[i];
    };

    // 5.77: latch each pressure-driven pipe ONCE from the step's STARTING
    // junction pressures (the same anti-oscillation rule as 5.49 -- the
    // drive a held pipe sees depends on node pressures this very solve is
    // moving). Rate-driven and sealed legs never hold.
    for (int i = 0; i < np; ++i)
    {
        if (freePipe[i])
            pipes_[i]->latchStaticHold(pEnd(i, true, x) - pEnd(i, false, x));
        else
            pipes_[i]->clearStaticHold();
    }

    std::vector<double> r(nf + nj, 0.0), scale(nf + nj, 0.0);
    // 5.77: a held (or crossing) pipe's row becomes `u = 0`. Its own
    // columns into the junction pressures go away with it -- a held pipe
    // does not answer to the drive, it refuses it -- while the junction
    // balance rows keep their velocity column, so continuity still sees
    // the forced zero and the volume the pipe occupies stays sealed.
    std::vector<bool> heldRow(nf, false);
    auto residuals = [&](const std::vector<double>& xv)
    {
        for (int i = 0; i < np; ++i)
        {
            if (!freePipe[i]) continue;
            if (heldRow[pos[i]])
                r[pos[i]] = xv[pos[i]];
            else
                r[pos[i]] = pipes_[i]->momentumResidual(
                    dt, xv[pos[i]], pEnd(i, true, xv) - pEnd(i, false, xv));
        }
        for (int j = 0; j < nj; ++j)
        {
            double q = 0;
            for (const EndRef& e : junctions_[j].ends)
                q += (e.atOutlet ? 1.0 : -1.0) * pipes_[e.pipe]->area()
                   * uOf(e.pipe, xv);
            r[pBase + j] = q;
        }
    };
    for (int i = 0; i < np; ++i)
    {
        if (!freePipe[i]) continue;
        scale[pos[i]] = pipes_[i]->momentumScale(dt)
                      + std::abs(pEnd(i, true, x))
                      + std::abs(pEnd(i, false, x));
    }
    for (int j = 0; j < nj; ++j)
    {
        double qs = 1e-12;
        for (const EndRef& e : junctions_[j].ends)
            qs += pipes_[e.pipe]->area() * (std::abs(uOf(e.pipe, x)) + 1.0);
        scale[pBase + j] = qs;
    }

    // 5.77: unlike a serial pipe, a branch's far-end pressure is a Newton
    // UNKNOWN (the junction pressure). A latch taken from the step's
    // starting junction state can be stale during start-up: the solve
    // itself may lift that drive past the wall. Releasing is one-way
    // within the step (unlatched[]), which is what keeps the switch from
    // oscillating -- the ratchet 5.49 buys with the latch, preserved on
    // the branch that actually needs it.
    std::vector<bool> unlatched(np, false);
    bool ok = false;
    for (int it = 0; it < 60; ++it)
    {
        // 5.77: re-read the crossing witness on the current iterate. A
        // moving column that has gone through zero under a sub-threshold
        // drive parks at u = 0 for this step, exactly like 5.49's
        // `pd.held || crossing` row; the latched held pipes are parked
        // with it. Once parked, u * vMOld_ == 0 keeps it parked.
        for (int i = 0; i < np; ++i)
        {
            if (!freePipe[i]) continue;
            TwoFluidPipe& p = *pipes_[i];
            const double dp = pEnd(i, true, x) - pEnd(i, false, x);
            if (p.staticHold() && !unlatched[i]
                && std::abs(dp - p.gravityHeadPa())
                       > p.yieldThresholdPa())
            {
                p.clearStaticHold();
                unlatched[i] = true;
            }
            const bool crossing = p.yieldCrossing(dt, x[pos[i]], dp);
            if (crossing || p.staticHold())
            {
                x[pos[i]] = 0.0;
                heldRow[pos[i]] = true;
            }
            else heldRow[pos[i]] = false;
        }
        residuals(x);
        ok = true;
        for (int q = 0; q < nf + nj; ++q)
            if (!(std::abs(r[q]) <= 1e-12 * scale[q])) { ok = false; break; }
        if (ok) break;

        std::vector<std::vector<double>> J(
            nf + nj, std::vector<double>(nf + nj, 0.0));
        for (int i = 0; i < np; ++i)
        {
            if (!freePipe[i]) continue;
            TwoFluidPipe& p = *pipes_[i];
            if (heldRow[pos[i]])
            {
                // the forced row has slope 1 in its own velocity and no
                // sensitivity to the junction pressures it refuses
                J[pos[i]][pos[i]] = 1.0;
                continue;
            }
            const double u = x[pos[i]];
            const double dp = pEnd(i, true, x) - pEnd(i, false, x);
            const double h
                = std::max(1e-6 * std::max(std::abs(u), 1e-3), 1e-12);
            double slope;
            if (std::abs(u) <= h && p.yieldThresholdPa() > 0)
            {
                // 5.77: one-sided slope at rest (see momentumSolve). The
                // network Newton's centred stencil would otherwise feed
                // the threshold jump into the global Jacobian and make
                // the junction pressure column singular.
                const double u2 = u + (u >= 0 ? h : -h);
                slope = (p.momentumResidual(dt, u2, dp) - r[pos[i]])
                      / (u2 - u);
            }
            else
            {
                slope = (p.momentumResidual(dt, u + h, dp)
                       - p.momentumResidual(dt, u - h, dp)) / (2.0 * h);
            }
            if (!(slope > 0))
                cfFatal("twoFluid: non-monotone pipe momentum at pipe '"
                        + cfg_.pipes[i].name + "'");
            J[pos[i]][pos[i]] = slope;
            // dR/dpEnd = -1 each way, so dR/dpJ = -d(dpDrive)/dpJ:
            // -1 when the junction sits at the pipe's inlet, +1 at its
            // outlet (a span pipe carries both)
            if (jIn[i] >= 0) J[pos[i]][pBase + jIn[i]] = -1.0;
            if (jOut[i] >= 0) J[pos[i]][pBase + jOut[i]] = 1.0;
        }
        for (int j = 0; j < nj; ++j)
            for (const EndRef& e : junctions_[j].ends)
                if (freePipe[e.pipe])
                    J[pBase + j][pos[e.pipe]]
                        = (e.atOutlet ? 1.0 : -1.0)
                        * pipes_[e.pipe]->area();
        std::vector<double> dxv = r;
        for (double& v : dxv) v = -v;
        detail::solveDenseLinear(J, dxv);
        for (int q = 0; q < nf + nj; ++q) x[q] += dxv[q];
    }
    if (!ok)
        cfFatal("twoFluid: network Newton did not converge");
    for (int j = 0; j < nj; ++j) junctions_[j].p = x[pBase + j];

    // every pipe takes its velocity (free pipes the converged one), then
    // per junction the inflow streams mix: holdup/water/hydrate volume-flow
    // weighted, temperature heat-capacity-flow weighted, gas density
    // gas-mass-flux weighted (with the EOS this closes the junction gas
    // mass balance exactly)
    for (int i = 0; i < np; ++i)
        pipes_[i]->setExternalMomentum(uOf(i, x));

    const TwoFluidFluid& f = cfg_.perPipe.fluid;
    for (int j = 0; j < nj; ++j)
    {
        Junction& jn = junctions_[j];
        double qL = 0, qG = 0, wNum = 0, hNum = 0, waxNum = 0, enNum = 0,
               iNum = 0, sNum = 0, eNum = 0, eDen = 0, gNum = 0;
        // G1: per-component liquid-flow-weighted mixing (empty when no
        // composition{} feed was declared)
        const int nz = static_cast<int>(cfg_.perPipe.compositionZ0.size());
        std::vector<double> zNum(nz, 0.0);
        for (const EndRef& e : jn.ends)
        {
            const double s = e.atOutlet ? 1.0 : -1.0;
            if (s * uOf(e.pipe, x) <= 0) continue; // fed or static: no inflow
            const TwoFluidPipe& p = *pipes_[e.pipe];
            const bool atInlet = !e.atOutlet;
            const double fl = p.endLiquidFlux(atInlet);
            const double fg = p.endGasVolumeFlux(atInlet);
            if (fl * s < 0 || fg * s < 0)
                cfFatal("twoFluid: countercurrent phase flux at junction '"
                        + jn.name + "' not supported");
            const double aL = p.area() * std::abs(fl);
            const double aG = p.area() * std::abs(fg);
            const double rhoG = p.endGasDensity(atInlet);
            qL += aL;
            qG += aG;
            wNum += aL * p.endWater(atInlet);
            hNum += aL * p.endHydrate(atInlet);
            waxNum += aL * p.endWax(atInlet);
            enNum += aL * p.endEntrained(atInlet);
            iNum += aL * p.endInhibitor(atInlet);
            sNum += aL * p.endSand(atInlet);
            for (int k = 0; k < nz; ++k)
                zNum[k] += aL * p.endComposition(k, atInlet);
            eNum += (aL * f.rhoL * f.cL + aG * rhoG * f.cG)
                  * p.endTemperature(atInlet);
            eDen += aL * f.rhoL * f.cL + aG * rhoG * f.cG;
            gNum += aG * rhoG;
        }
        const double qM = qL + qG;
        if (qM > 0)
        {
            jn.alphaJ = qL / qM;
            if (qL > 0)
            {
                jn.waterJ = wNum / qL;
                jn.hydrateJ = hNum / qL;
                jn.waxJ = waxNum / qL;
                jn.entrJ = enNum / qL;
                jn.inhibJ = iNum / qL;
                jn.sandJ = sNum / qL;
                if (nz > 0)
                    for (int k = 0; k < nz; ++k) jn.zJ[k] = zNum[k] / qL;
            }
            if (eDen > 0) jn.tJ = eNum / eDen;
            if (qG > 0) jn.rhoJ = gNum / qG;
        }

        // junction faces: feeding branches get a fixed-pressure ghost at
        // the mixed state (their face flux upwinds from the boundary cell);
        // supplied branches get the junction split imposed as phaseRates at
        // the pipe's own flux functions at the mixed holdup (F + G = vM
        // keeps the volume balance exact for every closure; the phase split
        // is exact for the homogeneous closure, closure-approximate with
        // slip). A span pipe can feed one junction and be supplied by the
        // other - each junction mutates only its own end.
        for (const EndRef& e : jn.ends)
        {
            TwoFluidPipe& p = *pipes_[e.pipe];
            const double s = e.atOutlet ? 1.0 : -1.0;
            TwoFluidBoundary b;
            b.pressure = jn.p;
            b.alpha = jn.alphaJ;
            b.waterFraction = jn.waterJ;
            b.hydrateFraction = jn.hydrateJ;
            b.waxDepositFraction = jn.waxJ;
            b.entrainedFraction = jn.entrJ;
            b.inhibitorFraction = jn.inhibJ;
            b.sandFraction = jn.sandJ;
            if (nz > 0) b.zInlet = jn.zJ; // G1
            b.temperature = jn.tJ;
            b.rhoGInjected = jn.rhoJ;
            if (s * uOf(e.pipe, x) > 0)
            {
                b.type = TwoFluidBoundary::Type::fixedPressure;
            }
            else
            {
                // Conservative split: each supplied branch takes the
                // junction's mixed phase fractions applied to its own
                // mixture rate. Summing the branch rates then reproduces
                // the junction's phase rates exactly, so a slip closure can
                // no longer create or destroy phase volume at the node.
                // 5.489: the imposed boundary fluxes follow the pipe's own
                // +x convention -- a branch fed through its inlet takes
                // positive flux, one fed through its outlet (a loop branch
                // whose declared orientation opposes the flow) takes
                // negative flux, matching its negative mixture velocity.
                const double vMag = std::abs(uOf(e.pipe, x));
                const double dirIn = e.atOutlet ? -1.0 : 1.0;
                b.type = TwoFluidBoundary::Type::phaseRates;
                b.vsl = dirIn * vMag * jn.alphaJ;
                b.vsg = dirIn * vMag * (1.0 - jn.alphaJ);
            }
            if (e.atOutlet) p.setOutletBoundary(b);
            else p.setInletBoundary(b);
        }
    }
}

std::vector<std::string> TwoFluidNetwork::pipeNames() const
{
    std::vector<std::string> names;
    for (const TwoFluidGeo& g : cfg_.pipes) names.push_back(g.name);
    return names;
}

const TwoFluidPipe& TwoFluidNetwork::pipe(const std::string& name) const
{
    return *pipes_.at(pipeIndex_.at(name));
}

std::vector<std::string> TwoFluidNetwork::junctionNames() const
{
    std::vector<std::string> names;
    for (const Junction& jn : junctions_) names.push_back(jn.name);
    return names;
}

double TwoFluidNetwork::junctionPressure(const std::string& name) const
{
    for (const Junction& jn : junctions_)
        if (jn.name == name) return jn.p;
    cfFatal("twoFluid: unknown junction '" + name + "'");
    return 0;
}

double TwoFluidNetwork::junctionNetRate(const std::string& name) const
{
    double net = 0;
    for (double q : junctionPipeRates(name)) net += q;
    return net;
}

std::vector<double> TwoFluidNetwork::junctionPipeRates(
    const std::string& name) const
{
    for (const Junction& jn : junctions_)
        if (jn.name == name)
        {
            std::vector<double> rates;
            for (const EndRef& e : jn.ends)
                rates.push_back((e.atOutlet ? 1.0 : -1.0)
                                * pipes_[e.pipe]->area()
                                * pipes_[e.pipe]->mixtureVelocity());
            return rates;
        }
    cfFatal("twoFluid: unknown junction '" + name + "'");
    return {};
}

// 5.655 (P1-1): zone-resolved inventory / cross-zone mixing / interface front.
TwoFluidPipe::ZoneTrackingState TwoFluidPipe::zoneTracking() const
{
    ZoneTrackingState out;
    if (!cfg_.compositionOn || !cfg_.zoneTracking.enabled) return out;
    const std::size_t nz = cfg_.fluidZones.empty() ? cfg_.compositionZones.size()
                                                   : cfg_.fluidZones.size();
    out.zoneLiquid.assign(nz, 0.0);
    out.zoneGas.assign(nz, 0.0);
    out.fronts.assign(nz, -1.0);
    if (nz == 0 || n_ <= 0) return out;
    const double dx = length_ / static_cast<double>(n_);
    const double volPerCell = area() * dx;
    const std::vector<double> al = cellAlpha();
    const std::vector<double> gm = cellGasMass();
    double mixSum = 0.0;
    for (int i = 0; i < n_; ++i)
    {
        const double liq = al[static_cast<std::size_t>(i)] * volPerCell;
        const double gas = gm[static_cast<std::size_t>(i)] * dx;
        out.liquidInventory += liq;
        out.gasInventory += gas;
        const int zi = (i < static_cast<int>(trackZoneOf_.size()))
                           ? trackZoneOf_[static_cast<std::size_t>(i)] : 0;
        if (zi >= 0 && zi < static_cast<int>(nz))
        {
            out.zoneLiquid[static_cast<std::size_t>(zi)] += liq;
            out.zoneGas[static_cast<std::size_t>(zi)] += gas;
        }
        double mix = 0.0;
        for (std::size_t k = 0; k < compZ_.size(); ++k)
            mix += std::abs(compZ_[k][static_cast<std::size_t>(i)]
                            - compZInitial_[k][static_cast<std::size_t>(i)]);
        mixSum += mix;
        out.mixMax = std::max(out.mixMax, mix);
        if (mix > cfg_.zoneTracking.threshold && zi >= 0
            && zi < static_cast<int>(nz)
            && out.fronts[static_cast<std::size_t>(zi)] < 0)
            out.fronts[static_cast<std::size_t>(zi)] = (i + 0.5) * dx;
    }
    out.mixMean = mixSum / static_cast<double>(n_);
    return out;
}

} // namespace cf
