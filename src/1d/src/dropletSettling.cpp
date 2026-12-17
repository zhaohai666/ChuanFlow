#include "cf/1d/DropletSettling.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

/// Schiller-Naumann (1933) / Newton drag pair, as documented in the header.
double dragCoefficient(double re)
{
    if (re <= 1000.0) return 24.0 / re * (1.0 + 0.15 * std::pow(re, 0.687));
    return 0.44;
}

double cutDiameterFor(double gasDensity, double gasViscosity,
                      double liquidDensity, double gravity, double uSet)
{
    const double dRho = liquidDensity - gasDensity;
    // Stokes diameter: u_t(d_s) <= u_s(d_s) = uSet, so d_s is a lower bound.
    double lo = std::sqrt(18.0 * gasViscosity * uSet / (gravity * dRho));
    double hi = lo;
    double re = 0.0;
    double cd = 0.0;
    double uHi = dropletTerminalVelocity(hi, gasDensity, gasViscosity,
                                         liquidDensity, gravity, re, cd);
    int guard = 0;
    while (uHi < uSet)
    {
        hi *= 2.0;
        uHi = dropletTerminalVelocity(hi, gasDensity, gasViscosity,
                                      liquidDensity, gravity, re, cd);
        if (++guard > 200 || hi > 10.0)
            cfFatal("dropletSettling: cut diameter exceeds the 10 m envelope");
    }
    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        const double uMid = dropletTerminalVelocity(
            mid, gasDensity, gasViscosity, liquidDensity, gravity, re, cd);
        if (uMid < uSet)
            lo = mid;
        else
            hi = mid;
    }
    return 0.5 * (lo + hi);
}

} // namespace

double dropletTerminalVelocity(double d, double gasDensity,
                               double gasViscosity, double liquidDensity,
                               double gravity, double& reynolds, double& drag)
{
    const double dRho = liquidDensity - gasDensity;
    // Upper bound: C_D >= 0.44 on both branches (Schiller-Naumann reaches
    // ~0.4385 at Re = 1000), so the root never exceeds this Newton speed.
    double lo = 0.0;
    double hi = std::sqrt(4.0 * gravity * d * dRho
                          / (3.0 * gasDensity * 0.44));
    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        const double re = gasDensity * mid * d / gasViscosity;
        const double cd = dragCoefficient(re);
        const double rhs = std::sqrt(4.0 * gravity * d * dRho
                                     / (3.0 * gasDensity * cd));
        if (rhs > mid)
            lo = mid;
        else
            hi = mid;
    }
    const double u = 0.5 * (lo + hi);
    reynolds = gasDensity * u * d / gasViscosity;
    drag = dragCoefficient(reynolds);
    return u;
}

DropletSettlingSolution dropletSettlingSolve(const DropletSettlingCase& c)
{
    if (!std::isfinite(c.gasDensity) || !(c.gasDensity > 0.0))
        cfFatal("dropletSettling: gasDensity must be positive and finite");
    if (!std::isfinite(c.gasViscosity) || !(c.gasViscosity > 0.0))
        cfFatal("dropletSettling: gasViscosity must be positive and finite");
    if (!std::isfinite(c.liquidDensity) || !(c.liquidDensity > 0.0))
        cfFatal("dropletSettling: liquidDensity must be positive and finite");
    if (!(c.liquidDensity > c.gasDensity))
        cfFatal("dropletSettling: liquidDensity must exceed gasDensity");
    if (!std::isfinite(c.gravity) || !(c.gravity > 0.0))
        cfFatal("dropletSettling: gravity must be positive and finite");
    if (c.diameters.empty())
        cfFatal("dropletSettling: droplets must declare at least one diameter");
    for (double d : c.diameters)
        if (!std::isfinite(d) || !(d > 0.0))
            cfFatal("dropletSettling: droplet diameters must be positive and "
                    "finite");
    double fractionSum = 0.0;
    if (c.separationOn)
    {
        if (!std::isfinite(c.gasRate) || !(c.gasRate > 0.0))
            cfFatal("dropletSettling: separation gasRate must be positive and "
                    "finite");
        if (!std::isfinite(c.gasArea) || !(c.gasArea > 0.0))
            cfFatal("dropletSettling: separation gasArea must be positive and "
                    "finite");
        if (!std::isfinite(c.effectiveLength) || !(c.effectiveLength > 0.0))
            cfFatal("dropletSettling: separation effectiveLength must be "
                    "positive and finite");
        if (!std::isfinite(c.gasHeight) || !(c.gasHeight > 0.0))
            cfFatal("dropletSettling: separation gasHeight must be positive "
                    "and finite");
        if (c.fractions.size() != c.diameters.size())
            cfFatal("dropletSettling: separation fractions must match the "
                    "droplets list");
        for (double f : c.fractions)
        {
            if (!std::isfinite(f) || f < 0.0)
                cfFatal("dropletSettling: separation fractions must be "
                        "non-negative and finite");
            fractionSum += f;
        }
        if (!(fractionSum > 0.0))
            cfFatal("dropletSettling: separation fractions must sum to a "
                    "positive value");
    }

    DropletSettlingSolution s;
    s.separationOn = c.separationOn;
    if (c.separationOn)
    {
        s.gasVelocity = c.gasRate / c.gasArea;
        s.residenceTime = c.effectiveLength / s.gasVelocity;
        s.requiredVelocity = c.gasHeight / s.residenceTime;
        s.cutDiameter = cutDiameterFor(c.gasDensity, c.gasViscosity,
                                       c.liquidDensity, c.gravity,
                                       s.requiredVelocity);
    }

    const double dRho = c.liquidDensity - c.gasDensity;
    double etaWeighted = 0.0;
    s.points.reserve(c.diameters.size());
    for (size_t i = 0; i < c.diameters.size(); ++i)
    {
        DropletSettlingPoint p;
        p.diameter = c.diameters[i];
        p.stokes = c.gravity * p.diameter * p.diameter * dRho
                   / (18.0 * c.gasViscosity);
        p.velocity = dropletTerminalVelocity(p.diameter, c.gasDensity,
                                             c.gasViscosity, c.liquidDensity,
                                             c.gravity, p.reynolds, p.drag);
        p.ratio = p.velocity / p.stokes;
        if (c.separationOn)
        {
            p.efficiency = std::min(
                1.0, p.velocity * s.residenceTime / c.gasHeight);
            etaWeighted += c.fractions[i] * p.efficiency;
        }
        s.points.push_back(p);
    }
    if (c.separationOn) s.overallEfficiency = etaWeighted / fractionSum;
    return s;
}

} // namespace cf
