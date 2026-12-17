#include "cf/1d/SurfaceFacilities.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

MultiStageCompressorSolution multiStageCompressorSolve(
    const MultiStageCompressor& c)
{
    if (!(c.stages >= 1.0) || std::floor(c.stages) != c.stages)
        cfFatal("multiStage: the stage count must be a whole number >= 1");
    if (!(c.suctionPressure > 0.0))
        cfFatal("multiStage: the suction pressure is absolute and must be "
                "positive");
    if (!(c.suctionTemperature > 0.0))
        cfFatal("multiStage: the suction temperature is kelvin and must be "
                "positive");
    if (!(c.rate > 0.0))
        cfFatal("multiStage: the suction rate must be positive");
    if (!(c.pressureRatio > 1.0))
        cfFatal("multiStage: the overall pressure ratio must exceed 1");
    if (!(c.polytropicEfficiency > 0.0 && c.polytropicEfficiency <= 1.0))
        cfFatal("multiStage: the polytropic efficiency must lie in (0,1]");
    if (!(c.kappa > 1.0))
        cfFatal("multiStage: kappa (cp/cv) must exceed 1");
    if (!(c.specificGasConstant > 0.0))
        cfFatal("multiStage: the specific gas constant must be positive");
    if (!(c.compressibility > 0.0))
        cfFatal("multiStage: the compressibility Z must be positive");
    if (c.stages > 1.0)
    {
        if (!(c.coolerTemperature > 0.0))
            cfFatal("multiStage: a staged train needs a positive "
                    "coolerTemperature");
        if (!(c.coolerEffectiveness >= 0.0 && c.coolerEffectiveness <= 1.0))
            cfFatal("multiStage: the cooler effectiveness must lie in [0,1]");
    }

    const int n = static_cast<int>(c.stages);
    const double ex = (c.kappa - 1.0) / c.kappa;

    MultiStageCompressorSolution s;
    s.stages = n;
    s.pressureRatio = c.pressureRatio;
    s.stageRatio = std::pow(c.pressureRatio, 1.0 / n);
    s.pressureIn = c.suctionPressure;
    s.temperatureIn = c.suctionTemperature;
    s.rate = c.rate;
    s.massRate = c.suctionPressure * c.rate
               / (c.compressibility * c.specificGasConstant
                  * c.suctionTemperature);

    double p = c.suctionPressure;
    double T = c.suctionTemperature;
    s.stageDetail.reserve(n);
    for (int i = 0; i < n; ++i)
    {
        MultiStageStageSolution st;
        st.pressureIn = p;
        st.temperatureIn = T;
        st.pressureOut = p * s.stageRatio;
        st.head = c.compressibility * c.specificGasConstant * T / ex
                * (std::pow(s.stageRatio, ex) - 1.0);
        st.temperatureOut =
            T * std::pow(s.stageRatio, ex / c.polytropicEfficiency);
        st.idealPower = s.massRate * st.head;
        st.shaftPower = st.idealPower / c.polytropicEfficiency;
        s.totalHead += st.head;
        s.powerIdeal += st.idealPower;
        s.powerShaft += st.shaftPower;
        s.stageDetail.push_back(st);

        p = st.pressureOut;
        if (i + 1 < n)
            T = st.temperatureOut
                - c.coolerEffectiveness
                      * (st.temperatureOut - c.coolerTemperature);
    }
    s.pressureOut = p;
    s.temperatureOut = s.stageDetail.back().temperatureOut;
    return s;
}

SurgeControlSolution surgeControlSolve(const SurgeControl& c)
{
    if (!(c.ratedRate > 0.0))
        cfFatal("surgeCtl: ratedRate must be positive");
    if (!(c.pressureRatio > 1.0))
        cfFatal("surgeCtl: pressureRatio must exceed 1");
    if (!(c.shutoffRatio >= c.pressureRatio))
        cfFatal("surgeCtl: shutoffRatio must be at least pressureRatio");
    if (!(c.surgeFraction > 0.0 && c.surgeFraction <= 1.0))
        cfFatal("surgeCtl: surgeFraction must lie in (0,1]");
    if (!(c.processRate >= 0.0))
        cfFatal("surgeCtl: processRate must be non-negative");
    if (!(c.suctionPressure > 0.0))
        cfFatal("surgeCtl: the suction pressure is absolute and must be "
                "positive");
    if (!(c.suctionTemperature > 0.0))
        cfFatal("surgeCtl: the suction temperature is kelvin and must be "
                "positive");
    if (!(c.polytropicEfficiency > 0.0 && c.polytropicEfficiency <= 1.0))
        cfFatal("surgeCtl: the polytropic efficiency must lie in (0,1]");
    if (!(c.kappa > 1.0))
        cfFatal("surgeCtl: kappa (cp/cv) must exceed 1");
    if (!(c.specificGasConstant > 0.0))
        cfFatal("surgeCtl: the specific gas constant must be positive");
    if (!(c.compressibility > 0.0))
        cfFatal("surgeCtl: the compressibility Z must be positive");

    SurgeControlSolution s;
    s.processRate = c.processRate;
    s.surgeRate = c.surgeFraction * c.ratedRate;
    s.recycling = c.processRate < s.surgeRate;
    s.machineRate = s.recycling ? s.surgeRate : c.processRate;
    s.recycleRate = s.machineRate - c.processRate;

    const double x = s.machineRate / c.ratedRate;
    s.pressureRatio = c.shutoffRatio
                    - (c.shutoffRatio - c.pressureRatio) * x * x;
    if (!(s.pressureRatio >= 1.0))
        cfFatal("surgeCtl: machine flow is past the curve's unity-ratio "
                "point: the declared quadratic stops being a compressor "
                "statement there");

    const double ex = (c.kappa - 1.0) / c.kappa;
    s.pressureIn = c.suctionPressure;
    s.pressureOut = c.suctionPressure * s.pressureRatio;
    s.temperatureIn = c.suctionTemperature;
    s.temperatureOut = c.suctionTemperature
                     * std::pow(s.pressureRatio, ex / c.polytropicEfficiency);
    s.massRate = c.suctionPressure * s.machineRate
               / (c.compressibility * c.specificGasConstant
                  * c.suctionTemperature);
    s.head = c.compressibility * c.specificGasConstant * c.suctionTemperature
           / ex * (std::pow(s.pressureRatio, ex) - 1.0);
    s.powerIdeal = s.massRate * s.head;
    s.powerShaft = s.powerIdeal / c.polytropicEfficiency;
    s.surgeMargin = (s.machineRate - s.surgeRate) / s.surgeRate;
    return s;
}

ExpanderSolution expanderSolve(const Expander& e)
{
    if (!(e.suctionPressure > 0.0))
        cfFatal("expander: the suction pressure is absolute and must be "
                "positive");
    if (!(e.dischargePressure > 0.0))
        cfFatal("expander: the discharge pressure must be positive");
    if (!(e.dischargePressure < e.suctionPressure))
        cfFatal("expander: the discharge pressure must sit strictly below "
                "the suction pressure: at or above it the machine is not an "
                "expander");
    if (!(e.suctionTemperature > 0.0))
        cfFatal("expander: the suction temperature is kelvin and must be "
                "positive");
    if (!(e.rate > 0.0))
        cfFatal("expander: the suction rate must be positive");
    if (!(e.isentropicEfficiency > 0.0 && e.isentropicEfficiency <= 1.0))
        cfFatal("expander: the isentropic efficiency must lie in (0,1]");
    if (!(e.kappa > 1.0))
        cfFatal("expander: kappa (cp/cv) must exceed 1");
    if (!(e.specificGasConstant > 0.0))
        cfFatal("expander: the specific gas constant must be positive");
    if (!(e.compressibility > 0.0))
        cfFatal("expander: the compressibility Z must be positive");

    const double ex = (e.kappa - 1.0) / e.kappa;
    const double cp = e.kappa * e.specificGasConstant / (e.kappa - 1.0);

    ExpanderSolution s;
    s.pressureIn = e.suctionPressure;
    s.pressureOut = e.dischargePressure;
    s.temperatureIn = e.suctionTemperature;
    s.rate = e.rate;
    s.pressureRatio = e.dischargePressure / e.suctionPressure;
    s.massRate = e.suctionPressure * e.rate
               / (e.compressibility * e.specificGasConstant
                  * e.suctionTemperature);
    s.temperatureIsentropic =
        e.suctionTemperature * std::pow(s.pressureRatio, ex);
    s.temperatureOut = e.suctionTemperature
                     - e.isentropicEfficiency
                           * (e.suctionTemperature - s.temperatureIsentropic);
    s.specificWorkIsentropic =
        cp * (e.suctionTemperature - s.temperatureIsentropic);
    s.specificWork = cp * (e.suctionTemperature - s.temperatureOut);
    s.isentropicPower = s.massRate * s.specificWorkIsentropic;
    s.power = s.massRate * s.specificWork;
    return s;
}

HeaterSolution heaterSolve(const Heater& h)
{
    if (!(h.pressure > 0.0))
        cfFatal("heater: the pressure is absolute and must be positive");
    if (!(h.temperatureIn > 0.0))
        cfFatal("heater: the inlet temperature is kelvin and must be positive");
    if (!(h.temperatureOut > 0.0))
        cfFatal("heater: the outlet temperature is kelvin and must be positive");
    if (!(h.temperatureOut > h.temperatureIn))
        cfFatal("heater: the outlet temperature must sit above the inlet "
                "temperature: a heater raises it");
    if (!(h.rate > 0.0))
        cfFatal("heater: the inlet rate must be positive");
    if (!(h.heatCapacity > 0.0))
        cfFatal("heater: the heat capacity must be positive");
    if (!(h.efficiency > 0.0 && h.efficiency <= 1.0))
        cfFatal("heater: the thermal efficiency must lie in (0,1]");
    if (!(h.specificGasConstant > 0.0))
        cfFatal("heater: the specific gas constant must be positive");
    if (!(h.compressibility > 0.0))
        cfFatal("heater: the compressibility Z must be positive");

    HeaterSolution s;
    s.pressure = h.pressure;
    s.temperatureIn = h.temperatureIn;
    s.temperatureOut = h.temperatureOut;
    s.rate = h.rate;
    s.massRate = h.pressure * h.rate
               / (h.compressibility * h.specificGasConstant
                  * h.temperatureIn);
    s.processDuty = s.massRate * h.heatCapacity
                  * (h.temperatureOut - h.temperatureIn);
    s.firedDuty = s.processDuty / h.efficiency;
    s.efficiency = h.efficiency;
    return s;
}

CoolerSolution coolerSolve(const Cooler& c)
{
    if (!(c.pressure > 0.0))
        cfFatal("cooler: the pressure is absolute and must be positive");
    if (!(c.temperatureIn > 0.0))
        cfFatal("cooler: the inlet temperature is kelvin and must be positive");
    if (!(c.rate > 0.0))
        cfFatal("cooler: the inlet rate must be positive");
    if (!(c.heatCapacity > 0.0))
        cfFatal("cooler: the heat capacity must be positive");
    if (!(c.ua >= 0.0) || !std::isfinite(c.ua))
        cfFatal("cooler: ua must be finite and non-negative");
    if (!(c.coolantTemperature > 0.0))
        cfFatal("cooler: the coolant temperature is kelvin and must be "
                "positive");
    if (!(c.coolantTemperature <= c.temperatureIn))
        cfFatal("cooler: the coolant temperature cannot sit above the inlet "
                "temperature: a cooler cannot heat");
    if (!(c.specificGasConstant > 0.0))
        cfFatal("cooler: the specific gas constant must be positive");
    if (!(c.compressibility > 0.0))
        cfFatal("cooler: the compressibility Z must be positive");

    CoolerSolution s;
    s.pressure = c.pressure;
    s.temperatureIn = c.temperatureIn;
    s.rate = c.rate;
    s.ua = c.ua;
    s.coolantTemperature = c.coolantTemperature;
    s.massRate = c.pressure * c.rate
               / (c.compressibility * c.specificGasConstant
                  * c.temperatureIn);
    s.capacityRate = s.massRate * c.heatCapacity;
    s.ntu = c.ua / s.capacityRate;
    s.effectiveness = 1.0 - std::exp(-s.ntu);
    s.processDuty = s.effectiveness * s.capacityRate
                  * (c.temperatureIn - c.coolantTemperature);
    s.temperatureOut = c.temperatureIn - s.processDuty / s.capacityRate;
    return s;
}

} // namespace cf
