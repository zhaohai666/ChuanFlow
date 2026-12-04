#include "cf/1d/IcdPerforation.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

IcdSolution inflowControlDeviceSolve(const InflowControlDevice& d,
                                     double rate, double pressureDrop)
{
    if (!(d.linearCoeff >= 0.0))
        cfFatal("icd: the linear coefficient is non-negative: a negative "
                "laminar arm is a device that pays you to flow");
    if (!(d.quadraticCoeff >= 0.0))
        cfFatal("icd: the quadratic coefficient is non-negative");
    if (!(d.linearCoeff > 0.0) && !(d.quadraticCoeff > 0.0))
        cfFatal("icd: at least one arm must be declared: a device with "
                "neither a linear nor a quadratic drop is a open bore, not "
                "a control device");
    if (d.gasSwitchGvf > 0.0)
    {
        if (!(d.gasSwitchGvf <= 1.0))
            cfFatal("icd: the AICD switch GVF must be in (0,1]");
        if (!(d.gasQuadraticFactor >= 0.0))
            cfFatal("icd: the AICD gas factor is non-negative");
    }
    if (!(d.flowingGvf >= 0.0) || !(d.flowingGvf <= 1.0))
        cfFatal("icd: the flowing GVF must be in [0,1]");
    if (!(rate >= 0.0) || !(pressureDrop >= 0.0))
        cfFatal("icd: the rate and the drop are non-negative");
    if (rate > 0.0 && pressureDrop > 0.0)
        cfFatal("icd: rate and pressureDrop together state two duties: "
                "declare the flow and read the drop, or declare the drop "
                "and read the flow");

    IcdSolution s;
    s.quadraticUsed = d.quadraticCoeff;
    if (d.gasSwitchGvf > 0.0 && d.flowingGvf > d.gasSwitchGvf)
        s.quadraticUsed = d.quadraticCoeff * d.gasQuadraticFactor;

    const double a = d.linearCoeff;
    const double b = s.quadraticUsed;

    if (rate > 0.0)
    {
        s.pressureDropFromRate = a * rate + b * rate * rate;
        return s;
    }

    // The inversion: the positive root of b q^2 + a q - dp = 0, with the
    // linear limit when b is 0.
    if (b > 0.0)
        s.rateFromDrop = (-a + std::sqrt(a * a + 4.0 * b * pressureDrop))
                       / (2.0 * b);
    else
        s.rateFromDrop = pressureDrop / a;

    // Close the round trip: the forward law at the inverted rate must
    // return the declared drop.
    const double q = s.rateFromDrop;
    s.closure = (a * q + b * q * q) - pressureDrop;
    return s;
}

PerforationSolution perforationSetSolve(const PerforationSet& p, double rate,
                                        double pressureDrop)
{
    if (!(p.holeDiameter > 0.0))
        cfFatal("perforation: the hole diameter is positive");
    if (!(p.holeCount > 0.0))
        cfFatal("perforation: at least one hole is required");
    if (!(p.dischargeCoeff > 0.0) || !(p.dischargeCoeff <= 1.0))
        cfFatal("perforation: the discharge coefficient must be in (0,1]");
    if (!(p.fluidDensity > 0.0))
        cfFatal("perforation: the fluid density is positive");
    if (!(rate >= 0.0) || !(pressureDrop >= 0.0))
        cfFatal("perforation: the rate and the drop are non-negative");
    if (rate > 0.0 && pressureDrop > 0.0)
        cfFatal("perforation: rate and pressureDrop together state two "
                "duties");

    PerforationSolution s;
    // The total open-hole area: the bore of every tunnel.
    s.totalArea = p.holeCount * 0.25 * M_PI * p.holeDiameter * p.holeDiameter;
    const double ca = p.dischargeCoeff * s.totalArea;

    if (rate > 0.0)
    {
        s.pressureDropFromRate =
            p.fluidDensity * rate * rate / (2.0 * ca * ca);
        return s;
    }

    s.rateFromDrop = ca * std::sqrt(2.0 * pressureDrop / p.fluidDensity);
    s.closure = p.fluidDensity * s.rateFromDrop * s.rateFromDrop
              / (2.0 * ca * ca) - pressureDrop;
    return s;
}

} // namespace cf
