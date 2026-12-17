#include "cf/1d/Separator.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

SeparatorSolution separatorSolve(const pvt::BlackOilFluid& fluid,
                                 double feedRateSm3PerS,
                                 double pressurePa,
                                 double temperatureK,
                                 double efficiency,
                                 double dPPa)
{
    if (!(feedRateSm3PerS > 0.0))
        cfFatal("separator: the feed rate must be positive: a stock-tank oil "
                "rate of zero has no outlet stream to report");
    if (!(pressurePa > 0.0))
        cfFatal("separator: the stage pressure is an absolute pressure and "
                "must be positive");
    if (!(temperatureK > 0.0))
        cfFatal("separator: the stage temperature is kelvin and must be "
                "positive");
    if (!(efficiency >= 0.0 && efficiency <= 1.0))
        cfFatal("separator: the liquid recovery efficiency must lie in "
                "[0,1]: it is the fraction of the condensables the liquid "
                "outlet actually carries");
    if (!(dPPa >= 0.0))
        cfFatal("separator: dP is a non-negative pressure drop across the "
                "internals: the outlets cannot sit above the stage");
    if (!(fluid.gasGravity > 0.0))
        cfFatal("separator: gasGravity must be positive");
    if (!(fluid.oilDensityStd > 0.0))
        cfFatal("separator: oilDensity must be positive");
    if (!(fluid.gorStd >= 0.0))
        cfFatal("separator: gor must be non-negative");
    if (!(fluid.waterCut >= 0.0 && fluid.waterCut < 1.0))
        cfFatal("separator: waterCut must be in [0,1)");

    // The stage flashes the arriving stream at its own temperature: the
    // black-oil layer reads the fluid's isothermal T, so the feed is copied
    // with the stage value before evaluateBlackOil is asked.
    pvt::BlackOilFluid stage = fluid;
    stage.temperature = temperatureK;
    const pvt::BlackOilState st = pvt::evaluateBlackOil(stage, pressurePa);

    // The standard gas density, recovered from the existing mass invariant
    // exactly as the pvt cascade does it: for waterCut = 0,
    // blackOilMassPerOilSm3 = oilDensityStd + gorStd * rhoGasStd, so the
    // difference between gorStd 1 and gorStd 0 is rhoGasStd.
    pvt::BlackOilFluid f0 = fluid;
    f0.gorStd = 0.0;
    f0.waterCut = 0.0;
    pvt::BlackOilFluid f1 = f0;
    f1.gorStd = 1.0;
    const double rhoGasStd = pvt::blackOilMassPerOilSm3(f1)
                           - pvt::blackOilMassPerOilSm3(f0);

    const double wor = fluid.waterCut > 0.0
                         ? fluid.waterCut / (1.0 - fluid.waterCut)
                         : 0.0;
    const double waterMass = wor * fluid.waterDensity;
    const double feedPerSm3 = fluid.oilDensityStd
                            + fluid.gorStd * rhoGasStd + waterMass;
    const double liquidPerSm3 = fluid.oilDensityStd
                              + st.rs * rhoGasStd + waterMass;
    const double gasPerSm3 = (fluid.gorStd - st.rs) * rhoGasStd;

    SeparatorSolution s;
    s.pressure = pressurePa;
    s.temperature = temperatureK;
    s.efficiency = efficiency;
    s.outletPressure = pressurePa - dPPa;
    s.rs = st.rs;
    s.gasLiberated = fluid.gorStd - st.rs;
    s.bo = st.bo;
    s.bg = st.bg;
    s.z = st.z;
    s.rhoGasStd = rhoGasStd;
    s.feedMassRate = feedRateSm3PerS * feedPerSm3;
    s.liquidMassRateIdeal = feedRateSm3PerS * liquidPerSm3;
    s.entrainedMassRate = (1.0 - efficiency) * s.liquidMassRateIdeal;
    s.liquidMassRate = efficiency * s.liquidMassRateIdeal;
    s.gasMassRate = feedRateSm3PerS * gasPerSm3 + s.entrainedMassRate;
    s.closure = s.liquidMassRate + s.gasMassRate - s.feedMassRate;
    return s;
}

ThreePhaseSeparatorSolution threePhaseSeparatorRate(
    const pvt::BlackOilFluid& fluid, const ThreePhaseSeparator& sep)
{
    if (!(sep.feedRateSm3PerS > 0.0))
        cfFatal("threePhaseSep: feedRate must be positive");
    if (!(sep.pressurePa > 0.0))
        cfFatal("threePhaseSep: pressure is absolute and must be positive");
    if (!(sep.temperatureK > 0.0))
        cfFatal("threePhaseSep: temperature is kelvin and must be positive");
    if (!(sep.diameter > 0.0))
        cfFatal("threePhaseSep: diameter must be positive");
    if (!(sep.length > 0.0))
        cfFatal("threePhaseSep: length must be positive");
    if (!(sep.effectiveLengthFraction > 0.0
          && sep.effectiveLengthFraction <= 1.0))
        cfFatal("threePhaseSep: effectiveLengthFraction must lie in (0,1]");
    if (!(sep.liquidLevelFraction > 0.0 && sep.liquidLevelFraction < 1.0))
        cfFatal("threePhaseSep: liquidLevelFraction must lie in (0,1)");
    if (!(sep.weirHeightFraction > 0.0
          && sep.weirHeightFraction < sep.liquidLevelFraction))
        cfFatal("threePhaseSep: weirHeightFraction must lie in "
                "(0,liquidLevelFraction)");
    if (!(sep.kFactor > 0.0))
        cfFatal("threePhaseSep: kFactor must be positive");
    if (!(sep.oilRetentionTime > 0.0))
        cfFatal("threePhaseSep: oilRetentionTime must be positive");
    if (!(sep.waterRetentionTime > 0.0))
        cfFatal("threePhaseSep: waterRetentionTime must be positive");
    if (!(fluid.gasGravity > 0.0))
        cfFatal("threePhaseSep: gasGravity must be positive");
    if (!(fluid.oilDensityStd > 0.0))
        cfFatal("threePhaseSep: oilDensity must be positive");
    if (!(fluid.gorStd >= 0.0))
        cfFatal("threePhaseSep: gor must be non-negative");
    if (!(fluid.waterCut > 0.0 && fluid.waterCut < 1.0))
        cfFatal("threePhaseSep: waterCut must lie in (0,1): a three-phase "
                "separator needs a water stream");

    pvt::BlackOilFluid stage = fluid;
    stage.temperature = sep.temperatureK;
    const pvt::BlackOilState st = pvt::evaluateBlackOil(stage, sep.pressurePa);

    pvt::BlackOilFluid f0 = fluid;
    f0.gorStd = 0.0;
    f0.waterCut = 0.0;
    pvt::BlackOilFluid f1 = f0;
    f1.gorStd = 1.0;
    const double rhoGasStd = pvt::blackOilMassPerOilSm3(f1)
                           - pvt::blackOilMassPerOilSm3(f0);

    const double wor = fluid.waterCut / (1.0 - fluid.waterCut);
    const double qFeed = sep.feedRateSm3PerS;
    const double oilRate = qFeed * st.bo;              // m3/s at (p,T)
    const double waterRate = qFeed * wor;              // water FVF = 1
    const double gasRate = qFeed * (fluid.gorStd - st.rs) * st.bg;
    const double rhoLiquid = (st.rhoOil * oilRate
                              + fluid.waterDensity * waterRate)
                             / (oilRate + waterRate);

    // Circular-segment cross-section below a depth h of a circle of radius R:
    // A = R^2 acos((R-h)/R) - (R-h) sqrt(2Rh - h^2).
    const double radius = 0.5 * sep.diameter;
    const auto segmentArea = [radius](double heightFraction)
    {
        const double depth = heightFraction * 2.0 * radius;
        const double c = std::max(-1.0, std::min(1.0,
                                                 (radius - depth) / radius));
        const double chord = std::sqrt(std::max(0.0,
                                                2.0 * radius * depth
                                                - depth * depth));
        return radius * radius * std::acos(c) - (radius - depth) * chord;
    };
    const double totalArea = M_PI * radius * radius;
    const double waterArea = segmentArea(sep.weirHeightFraction);
    const double liquidArea = segmentArea(sep.liquidLevelFraction);
    const double oilArea = liquidArea - waterArea;
    const double gasArea = totalArea - liquidArea;
    if (!(waterArea > 0.0))
        cfFatal("threePhaseSep: the weir leaves no water cross-section");
    if (!(oilArea > 0.0))
        cfFatal("threePhaseSep: the oil band has no cross-section");
    if (!(gasArea > 0.0))
        cfFatal("threePhaseSep: the gas space has no cross-section");

    const double effectiveLength = sep.length * sep.effectiveLengthFraction;
    const double oilVolume = oilArea * effectiveLength;
    const double waterVolume = waterArea * effectiveLength;

    ThreePhaseSeparatorSolution s;
    s.pressure = sep.pressurePa;
    s.temperature = sep.temperatureK;
    s.rs = st.rs;
    s.bo = st.bo;
    s.bg = st.bg;
    s.z = st.z;
    s.rhoGasStd = rhoGasStd;
    s.rhoGas = st.rhoGas;
    s.rhoOil = st.rhoOil;
    s.rhoLiquid = rhoLiquid;
    s.oilRate = oilRate;
    s.waterRate = waterRate;
    s.gasRate = gasRate;
    s.oilRetentionTime = sep.oilRetentionTime;
    s.waterRetentionTime = sep.waterRetentionTime;
    s.totalArea = totalArea;
    s.liquidArea = liquidArea;
    s.gasArea = gasArea;
    s.oilArea = oilArea;
    s.waterArea = waterArea;
    s.effectiveLength = effectiveLength;
    s.oilVolume = oilVolume;
    s.waterVolume = waterVolume;

    s.feedMassRate = qFeed * (fluid.oilDensityStd
                              + fluid.gorStd * rhoGasStd
                              + wor * fluid.waterDensity);
    s.gasMassRate = qFeed * (fluid.gorStd - st.rs) * rhoGasStd;
    s.liquidMassRate = qFeed * (fluid.oilDensityStd
                                + st.rs * rhoGasStd
                                + wor * fluid.waterDensity);
    s.closure = s.liquidMassRate + s.gasMassRate - s.feedMassRate;

    if (!(rhoLiquid > st.rhoGas))
        cfFatal("threePhaseSep: the liquid density must exceed the gas "
                "density for the Souders-Brown limit");
    s.vaporMax = sep.kFactor * std::sqrt((rhoLiquid - st.rhoGas) / st.rhoGas);
    s.vaporVelocity = gasRate / gasArea;
    s.gasCapacity = gasArea * s.vaporMax;
    s.gasUtilization = gasRate / s.gasCapacity;
    s.oilUtilization = oilRate * sep.oilRetentionTime / oilVolume;
    s.waterUtilization = waterRate * sep.waterRetentionTime / waterVolume;
    s.oilResidence = oilVolume / oilRate;
    s.waterResidence = waterVolume / waterRate;

    s.governing = ThreePhaseGoverning::gas;
    s.maxUtilization = s.gasUtilization;
    if (s.oilUtilization > s.maxUtilization)
    {
        s.governing = ThreePhaseGoverning::oil;
        s.maxUtilization = s.oilUtilization;
    }
    if (s.waterUtilization > s.maxUtilization)
    {
        s.governing = ThreePhaseGoverning::water;
        s.maxUtilization = s.waterUtilization;
    }
    s.ok = s.maxUtilization <= 1.0;
    return s;
}

} // namespace cf
