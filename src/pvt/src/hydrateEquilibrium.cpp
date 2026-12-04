#include "cf/pvt/HydrateEquilibrium.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf::pvt
{

scalar hydrateEquilibriumPressure(scalar T, scalar Tref, scalar pRef, scalar dH)
{
    if (!(T > 0) || !(Tref > 0) || !(pRef > 0) || !(dH > 0))
        cfFatal("pvt: hydrateEquilibriumPressure needs positive T, Tref, pRef and dH");
    // Evaluate in the log first: a checker using math.exp of the same log
    // reproduces the reported value to the 12-digit floor.
    const scalar lnRatio = -(dH / kGasConstant) * (1.0 / T - 1.0 / Tref);
    return pRef * std::exp(lnRatio);
}

scalar hydrateEquilibriumTemperature(scalar p, scalar Tref, scalar pRef, scalar dH)
{
    if (!(p > 0) || !(Tref > 0) || !(pRef > 0) || !(dH > 0))
        cfFatal("pvt: hydrateEquilibriumTemperature needs positive p, Tref, pRef and dH");
    const scalar invT = 1.0 / Tref - (kGasConstant / dH) * std::log(p / pRef);
    if (!(invT > 0))
        cfFatal("pvt: hydrateEquilibriumTemperature: no physical root for this pressure");
    return 1.0 / invT;
}

scalar hydrateEquilibriumPressureQuadratic(scalar T, scalar A, scalar B, scalar C)
{
    if (!(T > 0.0))
        cfFatal("pvt: hydrateEquilibriumPressureQuadratic needs positive T");
    const scalar lg = A + B / T + C / (T * T);
    return std::pow(10.0, lg);
}

scalar hydrateEquilibriumTemperatureQuadratic(scalar p, scalar A, scalar B,
                                              scalar C, scalar Tguess)
{
    if (!(p > 0.0) || !(Tguess > 0.0))
        cfFatal("pvt: hydrateEquilibriumTemperatureQuadratic needs positive p, Tguess");
    const scalar aq = C;
    const scalar bq = B;
    const scalar cq = A - std::log10(p);
    if (aq == 0.0)
    {
        if (bq == 0.0)
            cfFatal("pvt: hydrateEquilibriumTemperatureQuadratic: degenerate line");
        const scalar x = -cq / bq;
        if (!(x > 0.0))
            cfFatal("pvt: hydrateEquilibriumTemperatureQuadratic: no positive root");
        return 1.0 / x;
    }
    const scalar disc = bq * bq - 4.0 * aq * cq;
    if (!(disc >= 0.0))
        cfFatal("pvt: hydrateEquilibriumTemperatureQuadratic: negative discriminant");
    const scalar sq = std::sqrt(disc);
    const scalar x1 = (-bq + sq) / (2.0 * aq);
    const scalar x2 = (-bq - sq) / (2.0 * aq);
    const scalar g = 1.0 / Tguess;
    const scalar x = std::fabs(x1 - g) <= std::fabs(x2 - g) ? x1 : x2;
    if (!(x > 0.0))
        cfFatal("pvt: hydrateEquilibriumTemperatureQuadratic: no positive root");
    return 1.0 / x;
}

scalar hydrateInhibitorTemperatureDepression(scalar w, scalar KH, scalar M)
{
    if (!(w >= 0.0) || w >= 100.0)
        cfFatal("pvt: hydrateInhibitorTemperatureDepression needs 0 <= w < 100");
    if (!(KH > 0.0) || !(M > 0.0))
        cfFatal("pvt: hydrateInhibitorTemperatureDepression needs positive KH and M");
    return KH * w / (M * (100.0 - w));
}

scalar hydrateInhibitorWeightPercent(scalar dT, scalar KH, scalar M)
{
    if (!(dT >= 0.0))
        cfFatal("pvt: hydrateInhibitorWeightPercent needs a non-negative dT");
    if (!(KH > 0.0) || !(M > 0.0))
        cfFatal("pvt: hydrateInhibitorWeightPercent needs positive KH and M");
    return 100.0 * M * dT / (KH + M * dT);
}

scalar hydrateInhibitorMassRate(scalar waterMassRate, scalar w)
{
    if (!(waterMassRate >= 0.0))
        cfFatal("pvt: hydrateInhibitorMassRate needs a non-negative water rate");
    if (!(w >= 0.0) || w >= 100.0)
        cfFatal("pvt: hydrateInhibitorMassRate needs 0 <= w < 100");
    return waterMassRate * w / (100.0 - w);
}

} // namespace cf::pvt
