#include "cf/1d/Demister.h"

#include <cmath>
#include <string>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

bool positiveFinite(double x)
{
    return x > 0.0 && std::isfinite(x);
}

} // namespace

DemisterSolution demisterSolve(const DemisterPad& c)
{
    if (!positiveFinite(c.gasRate))
        cfFatal("demister: gasRate must be positive and finite");
    if (!positiveFinite(c.gasArea))
        cfFatal("demister: gasArea must be positive and finite");
    if (!positiveFinite(c.gasDensity))
        cfFatal("demister: gasDensity must be positive and finite");
    if (!positiveFinite(c.gasViscosity))
        cfFatal("demister: gasViscosity must be positive and finite");
    if (!positiveFinite(c.liquidDensity))
        cfFatal("demister: liquidDensity must be positive and finite");
    if (!positiveFinite(c.padThickness))
        cfFatal("demister: padThickness must be positive and finite");
    if (!positiveFinite(c.wireDiameter))
        cfFatal("demister: wireDiameter must be positive and finite");
    if (!(c.voidage > 0.0 && c.voidage < 1.0))
        cfFatal("demister: voidage must sit strictly between 0 and 1");
    if (c.frictionLaw != "correlation" && c.frictionLaw != "metal"
        && c.frictionLaw != "sulfuric")
        cfFatal("demister: unknown frictionLaw '" + c.frictionLaw
                + "' (expected correlation, metal or sulfuric)");
    if (c.diameters.empty())
        cfFatal("demister: droplets must not be empty");
    for (double d : c.diameters)
        if (!positiveFinite(d))
            cfFatal("demister: droplet diameters must be positive and finite");
    if (c.fractions.size() != c.diameters.size())
        cfFatal("demister: fractions must match the droplets list");
    double fsum = 0.0;
    for (double fr : c.fractions)
    {
        if (!(fr >= 0.0) || !std::isfinite(fr))
            cfFatal("demister: fractions must be non-negative and finite");
        fsum += fr;
    }
    if (!(fsum > 0.0))
        cfFatal("demister: fractions must sum to a positive value");

    DemisterSolution s;
    s.frictionLaw = c.frictionLaw;

    // ---- gas-side pressure drop ----
    s.gasVelocity = c.gasRate / c.gasArea;
    s.wireReynolds = c.gasDensity * s.gasVelocity * c.wireDiameter
                   / c.gasViscosity;
    if (c.frictionLaw == "correlation")
    {
        s.frictionFactor = 5.3 * std::pow(s.wireReynolds, -0.32);
    }
    else if (c.frictionLaw == "metal")
    {
        s.frictionFactor = 1.5;
    }
    else
    {
        s.frictionFactor = 2.3 - 0.16 * s.gasVelocity;
        if (!(s.frictionFactor > 0.0))
            cfFatal("demister: sulfuric friction law yields a non-positive "
                    "friction factor (gasVelocity must sit below "
                    "14.375 m/s)");
    }
    s.pressureDrop = s.frictionFactor * s.gasVelocity * s.gasVelocity
                   * c.padThickness * c.gasDensity * (1.0 - c.voidage)
                   / c.wireDiameter;

    // ---- per-droplet inertial capture ----
    s.solidFraction = 1.0 - c.voidage;
    s.sweep = 4.0 * s.solidFraction * c.padThickness
            / (M_PI * c.wireDiameter * c.voidage);
    double weighted = 0.0;
    for (std::size_t i = 0; i < c.diameters.size(); ++i)
    {
        const double d = c.diameters[i];
        const double psi = c.liquidDensity * d * d * s.gasVelocity
                         / (18.0 * c.gasViscosity * c.wireDiameter);
        DemisterPoint p;
        p.diameter = d;
        p.stokes = psi;
        if (psi >= 1.0)
            p.target = 1.0 / (1.0 + 0.77 / psi
                              + 0.22 / (psi * psi * psi));
        else
        {
            const double psi2 = psi * psi;
            p.target = psi2 * psi / (psi2 * psi + 0.77 * psi2 + 0.22);
        }
        p.efficiency = -std::expm1(-s.sweep * p.target);
        weighted += c.fractions[i] * p.efficiency;
        s.points.push_back(p);
    }
    s.overallEfficiency = weighted / fsum;
    return s;
}

} // namespace cf
