#include "cf/1d/FlowMeter.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

FlowMeterReading flowMeterSolve(const FlowMeter& m)
{
    if (!(m.pipeDiameter > 0.0))
        cfFatal("flowMeter: the pipe diameter is positive");
    if (!(m.beta > 0.0) || !(m.beta < 1.0))
        cfFatal("flowMeter: the diameter ratio beta = d/D must lie in (0,1): "
                "beta >= 1 divides the velocity-of-approach factor by zero "
                "or makes the throat bigger than the pipe, which is not a "
                "meter");
    if (!(m.dischargeCoeff > 0.0))
        cfFatal("flowMeter: the discharge coefficient is positive");
    if (!(m.upstreamPressure > 0.0))
        cfFatal("flowMeter: the upstream pressure is absolute");
    if (!(m.downstreamPressure >= 0.0)
        || m.downstreamPressure > m.upstreamPressure)
        cfFatal("flowMeter: the downstream tap must read between zero and "
                "the upstream pressure: backwards taps are a meter "
                "installed the wrong way round, not a negative flow");
    if (!(m.upstreamDensity > 0.0))
        cfFatal("flowMeter: the upstream density is positive");
    if (m.kappa > 0.0 && !(m.kappa > 1.0))
        cfFatal("flowMeter: the gas arm needs kappa > 1: the exponent 1/k "
                "is what prices the expansion through the plate");

    FlowMeterReading r;
    const double dp = m.upstreamPressure - m.downstreamPressure;
    r.differentialPressure = dp;

    const double b4 = m.beta * m.beta * m.beta * m.beta;
    if (m.kappa > 0.0)
    {
        r.expansibility =
            1.0 - (0.351 + 0.256 * b4 + 0.93 * b4 * b4)
                      * (1.0 - std::pow(m.downstreamPressure
                                        / m.upstreamPressure,
                                        1.0 / m.kappa));
    }

    const double boreArea = 0.25 * M_PI * m.beta * m.beta
                          * m.pipeDiameter * m.pipeDiameter;
    const double approach = 1.0 / std::sqrt(1.0 - b4);
    r.massRate = m.dischargeCoeff * approach * r.expansibility * boreArea
               * std::sqrt(2.0 * m.upstreamDensity * dp);
    r.volumetricRate = r.massRate / m.upstreamDensity;
    return r;
}

} // namespace cf
