#include "cf/1d/StrictChoke.h"

#include <algorithm>
#include <cmath>
#include <functional>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

constexpr double RU = 8.314462618; // J/(mol K), universal gas constant
constexpr double FP_TOL = 1e-15;
constexpr int FP_ITMAX = 4000;
constexpr double MASS_FRAC_TOL = 1e-6;

// Ros 1961 polytropic exponent (R1 Eq. A-3):
//   n = (x k C_vg + (1-x) C_L) / (x C_vg + (1-x) C_L)
double polytropicN(double x, double k, double cvG, double cL)
{
    return (x * k * cvG + (1.0 - x) * cL) / (x * cvG + (1.0 - x) * cL);
}

// Under-relaxed fixed point for the implicit critical ratio. The map may be
// only weakly contracting near a pure phase, so the iterate is halved toward
// the map instead of jumping straight to it.
double solveFixedPoint(const std::function<double(double)>& f, double seed,
                       int& iterations, bool& converged)
{
    double y = seed;
    double prev = seed;
    iterations = 0;
    converged = false;
    for (int i = 1; i <= FP_ITMAX; ++i)
    {
        const double yn = 0.5 * y + 0.5 * f(y);
        ++iterations;
        if (std::fabs(yn - prev) <= FP_TOL * std::max(std::fabs(yn), 1e-300))
        {
            converged = true;
            return yn;
        }
        prev = yn;
        y = yn;
    }
    return y;
}

} // namespace

bool strictChokeParseModel(const std::string& name, StrictChoke::Model& out)
{
    if (name == "perkins") out = StrictChoke::Model::perkins;
    else if (name == "sachdeva") out = StrictChoke::Model::sachdeva;
    else return false;
    return true;
}

StrictChokeFlow strictChokeSolve(const StrictChoke& v)
{
    using Model = StrictChoke::Model;

    // ---- bore: area wins over diameter; one of the two must be positive ----
    double area = v.area;
    if (!(area > 0.0))
    {
        if (!(v.diameter > 0.0))
            cfFatal("strictChoke: the choke bore area or diameter is positive");
        area = 3.14159265358979323846 / 4.0 * v.diameter * v.diameter;
    }

    // ---- discharge coefficient: 0 => the model's own default ----
    double cd = v.dischargeCoeff;
    if (cd == 0.0)
        cd = (v.model == Model::perkins) ? 0.826 : 0.85;
    if (!(cd > 0.0) || !(cd <= 1.0))
        cfFatal("strictChoke: the discharge coefficient must be in (0,1]");

    // ---- scalar gate ----
    if (!(v.upstreamPressure > 0.0))
        cfFatal("strictChoke: the upstream pressure is absolute");
    if (!(v.downstreamPressure >= 0.0))
        cfFatal("strictChoke: the downstream pressure is non-negative");
    if (!(v.upstreamTemperature > 0.0))
        cfFatal("strictChoke: the upstream temperature is absolute");
    if (!(v.compressibility > 0.0))
        cfFatal("strictChoke: the gas compressibility Z is positive");
    if (!(v.gasMolarMass > 0.0))
        cfFatal("strictChoke: the gas molar mass is positive");
    if (!(v.kappa > 1.0))
        cfFatal("strictChoke: kappa > 1: the exponent k/(k-1) places the "
                "critical ratio");
    if (!(v.vaporQuality >= 0.0) || !(v.vaporQuality <= 1.0))
        cfFatal("strictChoke: the vapor quality x is in [0,1]");
    if (!(v.liquidDensity > 0.0))
        cfFatal("strictChoke: the liquid density is positive");
    if (!(v.gasSpecificHeat > 0.0))
        cfFatal("strictChoke: the gas specific heat C_vg is positive");
    if (!(v.liquidSpecificHeat > 0.0))
        cfFatal("strictChoke: the liquid specific heat C_L is positive");

    const bool sachdeva = (v.model == Model::sachdeva);
    if (sachdeva)
    {
        const double sum = v.vaporQuality + v.oilFraction + v.waterFraction;
        if (std::fabs(sum - 1.0) > MASS_FRAC_TOL)
            cfFatal("strictChoke: the gas/oil/water mass fractions sum to 1");
        if (!(v.oilDensity > 0.0))
            cfFatal("strictChoke: the oil density is positive");
        if (!(v.waterDensity > 0.0))
            cfFatal("strictChoke: the water density is positive");
    }

    // ---- upstream state ----
    const double p1 = v.upstreamPressure;
    const double p2 = v.downstreamPressure;
    const double x = v.vaporQuality;
    const double k = v.kappa;
    const double rhoG1 = p1 * v.gasMolarMass
                       / (v.compressibility * RU * v.upstreamTemperature);
    const double vG1 = 1.0 / rhoG1;
    const double vL = 1.0 / v.liquidDensity;
    const double n = polytropicN(x, k, v.gasSpecificHeat, v.liquidSpecificHeat);

    StrictChokeFlow f;
    f.polytropicExponent = n;
    f.pressureRatio = p2 / p1;

    // ---- pure-phase ends: these are anchors, not errors ----
    if (x == 0.0)
    {
        // Liquid arm: Bernoulli. Without a flash input there is no critical
        // transition in the liquid, so yc -> 0.
        f.criticalRatio = 0.0;
        f.criticalDownstreamPressure = 0.0;
        f.choked = false;
        if (p2 >= p1) return f;
        const double rho2 = sachdeva
            ? 1.0 / (v.oilFraction / v.oilDensity
                     + v.waterFraction / v.waterDensity)
            : v.liquidDensity;
        f.throatDensity = rho2;
        f.massRate = cd * area
                   * std::sqrt(std::max(2.0 * rho2 * (p1 - p2), 0.0));
        f.fixedPointIterations = 0;
        f.fixedPointConverged = true;
        return f;
    }

    if (x == 1.0)
    {
        // Gas arm: the isentropic nozzle, rc = (2/(k+1))^(k/(k-1)).
        const double rc = std::pow(2.0 / (k + 1.0), k / (k - 1.0));
        f.criticalRatio = rc;
        f.criticalDownstreamPressure = p1 * rc;
        f.choked = f.pressureRatio <= rc;
        const double rEff = f.choked ? rc : f.pressureRatio;
        const double bracket = std::pow(rEff, 2.0 / k)
                             - std::pow(rEff, (k + 1.0) / k);
        f.massRate = cd * area
                   * std::sqrt(std::max(2.0 * rhoG1 * p1
                                        * (k / (k - 1.0)) * bracket, 0.0));
        // Throat gas density: v_g2 = v_g1 r^(-1/k), so rho_g2 = rho_g1 r^(1/k).
        f.throatDensity = rhoG1 * std::pow(rEff, 1.0 / k);
        f.fixedPointIterations = 1;
        f.fixedPointConverged = true;
        return f;
    }

    // ---- mixed phase: implicit critical ratio ----
    int iters = 0;
    bool converged = false;
    double yc;
    if (v.model == Model::perkins)
    {
        const double a = (1.0 - x) * vL / (x * vG1);
        const double nn1 = n / (n - 1.0);
        const double seed = std::pow(2.0 / (n + 1.0), n / (n - 1.0));
        const double ycFixed = solveFixedPoint(
            [a, n, nn1](double y)
            {
                const double inner =
                    (a * (1.0 - y) + nn1)
                    / (nn1 + 0.5 * n * (1.0 + a * std::pow(y, 1.0 / n)) *
                                 (1.0 + a * std::pow(y, 1.0 / n)));
                return std::pow(inner, n / (n - 1.0));
            },
            seed, iters, converged);
        yc = ycFixed;
    }
    else
    {
        const double w = (1.0 - x) * rhoG1 / (x * v.liquidDensity);
        const double gk = k / (k - 1.0);
        const double seed = std::pow(2.0 / (k + 1.0), k / (k - 1.0));
        const double ycFixed = solveFixedPoint(
            [w, k, n, gk](double y)
            {
                const double wy = w * std::pow(y, 1.0 / n);
                const double inner =
                    (w * (1.0 - y) + gk)
                    / (gk + 0.5 * n * (1.0 + wy) * (1.0 + wy));
                return std::pow(inner, k / (k - 1.0));
            },
            seed, iters, converged);
        yc = ycFixed;
    }

    if (!converged)
        cfFatal("strictChoke: the critical-ratio fixed point did not converge "
                "after " + std::to_string(iters) + " iterations");

    f.criticalRatio = yc;
    f.criticalDownstreamPressure = p1 * yc;
    f.fixedPointIterations = iters;
    f.fixedPointConverged = converged;

    // A check valve by nature: no reverse flow.
    if (p2 >= p1) return f;

    f.choked = f.pressureRatio <= yc;
    const double rEff = f.choked ? yc : f.pressureRatio;

    if (v.model == Model::perkins)
    {
        const double a = (1.0 - x) * vL / (x * vG1);
        // n -> 1 limit: n/(n-1)(1 - r^((n-1)/n)) -> ln(1/r)
        double gasTerm;
        if (std::fabs(n - 1.0) < 1e-10)
            gasTerm = std::log(1.0 / rEff);
        else
            gasTerm = (n / (n - 1.0)) * (1.0 - std::pow(rEff, (n - 1.0) / n));
        const double bracket = a * (1.0 - rEff) + gasTerm;
        const double den = x * vG1
                         * (std::pow(rEff, -1.0 / n) + a)
                         * (std::pow(rEff, -1.0 / n) + a);
        f.massRate = cd * area
                   * std::sqrt(std::max(2.0 * p1 * bracket / den, 0.0));
        // Homogeneous throat density: v_g2 = v_g1 r^(-1/n), v_l constant.
        const double vG2 = vG1 * std::pow(rEff, -1.0 / n);
        f.throatDensity = 1.0 / (x * vG2 + (1.0 - x) * vL);
    }
    else
    {
        const double rhoG2 = rhoG1 * std::pow(rEff, 1.0 / k);
        const double invRho2 = x / rhoG2 + v.oilFraction / v.oilDensity
                             + v.waterFraction / v.waterDensity;
        const double rho2 = 1.0 / invRho2;
        const double br = (k / (k - 1.0)) * x * (1.0 / rhoG1 - rEff / rhoG2)
                        + (v.oilFraction / v.oilDensity
                           + v.waterFraction / v.waterDensity) * (1.0 - rEff);
        f.massRate = cd * area
                   * std::sqrt(std::max(2.0 * rho2 * rho2 * p1 * br, 0.0));
        f.throatDensity = rho2;
    }

    return f;
}

} // namespace cf
