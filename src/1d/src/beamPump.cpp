#include "cf/1d/BeamPump.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

double circleArea(double diameter)
{
    return 0.25 * M_PI * diameter * diameter;
}

} // namespace

BeamPumpCard beamPumpCardOf(const BeamPump& pump)
{
    if (!(pump.plungerDiameter > 0.0))
        cfFatal("beamPump: the plunger diameter is positive");
    if (!(pump.strokeLength > 0.0))
        cfFatal("beamPump: the stroke length is positive");
    if (!(pump.strokesPerMinute > 0.0))
        cfFatal("beamPump: the stroke rate is positive: a non-stroking "
                "beam pump declared with a flow is a contradiction");
    if (!(pump.rodDiameter > 0.0))
        cfFatal("beamPump: the rod diameter is positive");
    if (!(pump.rodLength > 0.0))
        cfFatal("beamPump: the rod length is positive");
    if (!(pump.youngModulus > 0.0))
        cfFatal("beamPump: the rod Young modulus is positive");
    if (!(pump.fluidDensity > 0.0))
        cfFatal("beamPump: the fluid density is positive");
    if (!(pump.intakePressure > 0.0) || !(pump.dischargePressure > 0.0))
        cfFatal("beamPump: the port pressures are absolute");
    if (!(pump.freeGasFraction >= 0.0) || !(pump.freeGasFraction < 1.0))
        cfFatal("beamPump: the free-gas fraction must be in [0,1)");
    if (pump.freeGasFraction > 0.0 && !(pump.gasExponent > 0.0))
        cfFatal("beamPump: the gas exponent is positive when free gas is "
                "declared");
    if (!(pump.slipPerPressure >= 0.0))
        cfFatal("beamPump: the slip line is non-negative");

    BeamPumpCard c;
    const double ap = circleArea(pump.plungerDiameter);
    const double ar = circleArea(pump.rodDiameter);
    const double n = pump.strokesPerMinute / 60.0;
    c.plungerArea = ap;
    c.sweptRate = ap * pump.strokeLength * n;

    const double dp = pump.dischargePressure - pump.intakePressure;
    c.pressureRise = std::max(dp, 0.0);

    // NO-LOAD: the machine strokes but lifts nothing. The rod string does
    // not stretch under fluid load, the slip line has nothing to drive
    // against, and the free gas is not compressed. The swept volume is
    // delivered at zero work -- the same convention as the rod pump and
    // the PCP.
    if (!(dp > 0.0))
    {
        c.state = BeamPumpState::noLoad;
        c.effectiveStroke = pump.strokeLength;
        c.netRate = c.sweptRate;
        c.massRate = pump.fluidDensity * c.netRate;
        return c;
    }

    // Elastic arm: Hooke's delta = dp A_p L / (A_r E), the same statement
    // the rod-pump card makes in 5.90.
    c.stretch = dp * ap * pump.rodLength / (ar * pump.youngModulus);
    c.effectiveStroke = std::max(pump.strokeLength - c.stretch, 0.0);
    c.elasticFactor = c.effectiveStroke / pump.strokeLength;

    // Gas arm: the free gas occupying the fraction phi of the intake
    // charge is compressed polytropically from p_i to p_d before the
    // discharge valve opens. The volume lost per stroke is
    // phi V (1 - (p_i/p_d)^(1/n)).
    if (pump.freeGasFraction > 0.0)
    {
        c.gasFactor = 1.0 - pump.freeGasFraction
                      * (1.0 - std::pow(pump.intakePressure
                                        / pump.dischargePressure,
                                        1.0 / pump.gasExponent));
    }

    // Slip arm: the Stokes backflow through the plunger/valve clearance.
    c.slipRate = pump.slipPerPressure * dp;
    c.slipFactor = std::max(1.0 - c.slipRate / c.sweptRate, 0.0);

    c.volumetricEfficiency = c.elasticFactor * c.gasFactor * c.slipFactor;
    c.netRate = c.sweptRate * c.volumetricEfficiency;
    if (c.netRate <= 0.0) c.state = BeamPumpState::stalled;

    c.massRate = pump.fluidDensity * c.netRate;
    c.hydraulicPower = c.netRate * dp;
    return c;
}

} // namespace cf
