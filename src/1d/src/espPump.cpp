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
    if (!(pump.gasSeparatorEfficiency >= 0.0)
        || !(pump.gasSeparatorEfficiency <= 1.0))
        cfFatal("espPump: the gas separator efficiency is in [0,1]");
    if (!(pump.viscosityCSt >= 0.0))
        cfFatal("espPump: the viscosity is non-negative (cSt)");
    if (pump.hasThermal)
    {
        if (!(pump.motorEfficiency > 0.0) || !(pump.motorEfficiency <= 1.0))
            cfFatal("espPump: the motor efficiency is in (0,1]");
        if (!(pump.motorVoltage > 0.0))
            cfFatal("espPump: the motor voltage is positive (V)");
        if (!(pump.powerFactor > 0.0) || !(pump.powerFactor <= 1.0))
            cfFatal("espPump: the power factor is in (0,1]");
        if (!(pump.cableLength >= 0.0))
            cfFatal("espPump: the cable length is non-negative (m)");
        if (!(pump.cableResistancePerKm >= 0.0))
            cfFatal("espPump: the cable resistance is non-negative (ohm/km)");
        if (!(pump.cableThermalResistance >= 0.0))
            cfFatal("espPump: the cable thermal resistance is non-negative (K/W)");
        if (!(pump.motorThermalResistance >= 0.0))
            cfFatal("espPump: the motor thermal resistance is non-negative (K/W)");
        if (!(pump.wellTemperature > 0.0))
            cfFatal("espPump: the well temperature is positive (K)");
        if (!(pump.cableTemperatureLimit > pump.wellTemperature))
            cfFatal("espPump: the cable temperature limit sits above the "
                    "well temperature (K)");
        if (!(pump.motorTemperatureLimit > pump.wellTemperature))
            cfFatal("espPump: the motor temperature limit sits above the "
                    "well temperature (K)");
    }

    EspPumpSolution s;
    s.speedRatio = pump.operatingSpeed / pump.ratedSpeed;
    const double r = s.speedRatio;

    // 5.504 gas separator: remove eps_sep of the free gas before the
    // stages. eps_sep = 0 skips the transform so the base solve is
    // bit-identical.
    double gvfPump = pump.gasVolumeFraction;
    if (pump.gasSeparatorEfficiency > 0.0)
        gvfPump = (1.0 - pump.gasSeparatorEfficiency) * pump.gasVolumeFraction
                / (1.0 - pump.gasSeparatorEfficiency * pump.gasVolumeFraction);
    s.pumpGasVolumeFraction = gvfPump;
    s.removedGasFraction = pump.gasSeparatorEfficiency * pump.gasVolumeFraction;

    // The head curve at the rated speed: H_rated(x) = H_so - (H_so - H_bep)
    // (x / Q_bep)^2. The BEP is the anchor.
    const double x = pump.operatingFlow / r / pump.bepFlow;
    const double hRated = pump.shutoffHead
                        - (pump.shutoffHead - pump.bepHead) * x * x;
    s.head = r * r * hRated;

    s.mixtureDensity = pump.liquidDensity * (1.0 - gvfPump)
                     + pump.gasDensity * gvfPump;
    s.pressureRise = s.mixtureDensity * kGravity * s.head;
    s.hydraulicPower = s.pressureRise * pump.operatingFlow;
    s.shaftPower = s.hydraulicPower / pump.bepEfficiency;

    // 5.504 ANSI/HI 9.6.7 viscosity correction. B <= 1 leaves every
    // factor exactly 1; B > 40 lies outside the empirical basis.
    if (pump.viscosityCSt > 0.0)
    {
        const double qM3h = pump.bepFlow * 3600.0;
        const double b = 16.5 * std::sqrt(pump.viscosityCSt)
                       * std::pow(pump.bepHead, 0.0625)
                       / (std::pow(qM3h, 0.375)
                          * std::pow(pump.ratedSpeed, 0.25));
        if (!(b <= 40.0))
            cfFatal("espPump: the ANSI/HI 9.6.7 viscosity parameter B "
                    "exceeds 40: the empirical correction does not apply");
        s.viscosityParameter = b;
        if (b > 1.0)
        {
            s.flowCorrection = std::pow(
                2.71, -0.165 * std::pow(std::log10(b), 3.15));
            s.headCorrection = 1.0
                - (1.0 - s.flowCorrection) * std::pow(x, 0.75);
            s.efficiencyCorrection = std::pow(
                b, -0.0547 * std::pow(b, 0.69));
        }
    }
    s.viscousFlow = s.flowCorrection * pump.operatingFlow;
    s.viscousHead = s.headCorrection * s.head;
    s.viscousEfficiency = s.efficiencyCorrection * pump.bepEfficiency;
    s.viscousPressureRise = s.mixtureDensity * kGravity * s.viscousHead;
    s.viscousHydraulicPower = s.viscousPressureRise * s.viscousFlow;
    s.viscousShaftPower = s.viscousHydraulicPower / s.viscousEfficiency;

    // 5.504 motor-cable thermal check (opt-in).
    if (pump.hasThermal)
    {
        constexpr double kCopperAlpha = 0.00393; // 1/K at 20 C
        constexpr double kRefTemp = 293.15;      // K
        const double shaft = s.viscousShaftPower;
        const double pin = shaft / pump.motorEfficiency;
        const double current = pin
            / (std::sqrt(3.0) * pump.motorVoltage * pump.powerFactor);
        const double r20 = pump.cableResistancePerKm * pump.cableLength / 1000.0;
        const double p0 = 3.0 * current * current * r20;
        const double denom = 1.0 - p0 * kCopperAlpha
                                   * pump.cableThermalResistance;
        if (!(denom > 0.0))
            cfFatal("espPump: the cable electro-thermal loop has no steady "
                    "solution (thermal runaway)");
        const double pcu = p0
            * (1.0 + kCopperAlpha * (pump.wellTemperature - kRefTemp))
            / denom;
        s.motorInputPower = pin;
        s.lineCurrent = current;
        s.cableLoss = pcu;
        s.cableTemperature = pump.wellTemperature
                           + pump.cableThermalResistance * pcu;
        s.motorLoss = pin - shaft;
        s.motorTemperature = pump.wellTemperature
                           + pump.motorThermalResistance * s.motorLoss;
    }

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
