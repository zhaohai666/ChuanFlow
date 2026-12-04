#include "cf/1d/EspPump.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

constexpr double kGravity = 9.80665;

} // namespace

EspPumpSolution espPumpSolve(const EspPump& pump)
{
    if (!(pump.ratedSpeed > 0.0))
        cfFatal("espPump: the rated speed is positive");
    if (!(pump.operatingSpeed > 0.0))
        cfFatal("espPump: the operating speed is positive");
    if (!(pump.bepFlow > 0.0))
        cfFatal("espPump: the BEP flow is positive");
    if (!(pump.bepHead > 0.0))
        cfFatal("espPump: the BEP head is positive");
    if (!(pump.shutoffHead >= pump.bepHead))
        cfFatal("espPump: the shutoff head sits at or above the BEP "
                "head: a machine that boosts harder at rated than at "
                "shutoff is not a pump");
    if (!(pump.bepEfficiency > 0.0) || !(pump.bepEfficiency <= 1.0))
        cfFatal("espPump: the BEP efficiency is in (0,1]");
    if (!(pump.operatingFlow >= 0.0))
        cfFatal("espPump: the operating flow is non-negative");
    if (!(pump.gasVolumeFraction >= 0.0) || !(pump.gasVolumeFraction < 1.0))
        cfFatal("espPump: the GVF must be in [0,1)");
    if (!(pump.liquidDensity > 0.0))
        cfFatal("espPump: the liquid density is positive");
    if (pump.gasVolumeFraction > 0.0 && !(pump.gasDensity > 0.0))
        cfFatal("espPump: the gas density is required when GVF > 0");

    EspPumpSolution s;
    s.speedRatio = pump.operatingSpeed / pump.ratedSpeed;
    const double r = s.speedRatio;

    // The head curve at the rated speed: H_rated(x) = H_so - (H_so - H_bep)
    // (x / Q_bep)^2. The BEP is the anchor.
    const double x = pump.operatingFlow / r / pump.bepFlow;
    const double hRated = pump.shutoffHead
                        - (pump.shutoffHead - pump.bepHead) * x * x;
    s.head = r * r * hRated;

    s.mixtureDensity = pump.liquidDensity * (1.0 - pump.gasVolumeFraction)
                     + pump.gasDensity * pump.gasVolumeFraction;
    s.pressureRise = s.mixtureDensity * kGravity * s.head;
    s.hydraulicPower = s.pressureRise * pump.operatingFlow;
    s.shaftPower = s.hydraulicPower / pump.bepEfficiency;

    // The BEP at the operating speed, for the affinity triple.
    s.bepFlowAtSpeed = r * pump.bepFlow;
    s.bepHeadAtSpeed = r * r * pump.bepHead;
    const double ratedBepHydraulic = s.mixtureDensity * kGravity
                                   * pump.bepFlow * pump.bepHead;
    s.ratedBepShaftPower = ratedBepHydraulic / pump.bepEfficiency;
    s.bepPowerAtSpeed = r * r * r * s.ratedBepShaftPower;
    return s;
}

} // namespace cf
