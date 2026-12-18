#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/1d/BeamPump.h"
#include "cf/1d/ChokeValve.h"
#include "cf/1d/Compressor.h"
#include "cf/1d/DeclineCurve.h"
#include "cf/1d/DropletSettling.h"
#include "cf/1d/EspPump.h"
#include "cf/1d/FlowMeter.h"
#include "cf/1d/GasLiftValve.h"
#include "cf/1d/GravelPack.h"
#include "cf/1d/IcdPerforation.h"
#include "cf/1d/JetPump.h"
#include "cf/1d/MultiphasePumpMap.h"
#include "cf/1d/MultiphasePumpTransient.h"
#include "cf/1d/PlungerGasLift.h"
#include "cf/1d/ProgressiveCavityPump.h"
#include "cf/1d/Separator.h"
#include "cf/1d/StrictChoke.h"
#include "cf/1d/SurfaceFacilities.h"
#include "cf/1d/TemaExchanger.h"
#include "cf/1d/FiredHeater.h"
#include "cf/1d/Demister.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"

using namespace cf;

namespace
{
// Closed-form elements: results are checked against recomputed algebra to
// 1e-9, so emit 12 significant digits (the steady app's convention).
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

// The transient arm integrates a rotor and the checker re-integrates it, so the
// state columns are printed at full precision: a 12-digit speed would become the
// accuracy ceiling of the trajectory anchor rather than the arithmetic being tested.
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

const Dictionary* section(const Dictionary& root, const char* name)
{
    static Dictionary empty;
    if (!root.has(name)) return &empty;
    return &root.getDict(name);
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-1d-point-elements <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const Dictionary& jps = *section(caseDict, "jetPumps");
        const Dictionary& pcps = *section(caseDict, "pcpPumps");
        const Dictionary& pgls = *section(caseDict, "plungerGasLifts");
        const Dictionary& seps = *section(caseDict, "separators");
        const Dictionary& cmps = *section(caseDict, "compressors");
        const Dictionary& beams = *section(caseDict, "beamPumps");
        const Dictionary& esps = *section(caseDict, "espPumps");
        const Dictionary& recips = *section(caseDict, "recipCompressors");
        const Dictionary& chokes = *section(caseDict, "chokes");
        const Dictionary& tpChokes = *section(caseDict, "twoPhaseChokes");
        const Dictionary& apiChokes = *section(caseDict, "apiChokes");
        const Dictionary& strictChokes = *section(caseDict, "strictChokes");
        const Dictionary& mpumps = *section(caseDict, "multiphasePumpMaps");
        const Dictionary& tps = *section(caseDict, "transientPumps");
        const Dictionary& tptime = *section(caseDict, "time");
        const Dictionary& icds = *section(caseDict, "icds");
        const Dictionary& perfs = *section(caseDict, "perforations");
        const Dictionary& meters = *section(caseDict, "flowMeters");
        const Dictionary& glvs = *section(caseDict, "gasLiftValves");
        const Dictionary& multiCmps = *section(caseDict, "multiCompressors");
        const Dictionary& surges = *section(caseDict, "surgeControls");
        const Dictionary& expanders = *section(caseDict, "expanders");
        const Dictionary& heaters = *section(caseDict, "heaters");
        const Dictionary& coolers = *section(caseDict, "coolers");
        const Dictionary& tpSeps = *section(caseDict, "threePhaseSeparators");
        const Dictionary& temas = *section(caseDict, "temaExchangers");
        const Dictionary& declines = *section(caseDict, "declineCurves");
        const Dictionary& dropSet = *section(caseDict, "dropletSettling");
        const Dictionary& firedHeaters = *section(caseDict, "firedHeaters");
        const Dictionary& demisters = *section(caseDict, "demisters");
        const Dictionary& gravelPacks = *section(caseDict, "gravelPacks");

        log::info("point elements: ", jps.keys().size(), " jet pumps, ",
                  pcps.keys().size(), " pcp pumps, ", pgls.keys().size(),
                  " plunger gas lifts, ", seps.keys().size(), " separators, ",
                  cmps.keys().size(), " compressors, ",
                  beams.keys().size(), " beam pumps, ", esps.keys().size(),
                  " esp pumps, ", recips.keys().size(), " recip compressors, ",
                  chokes.keys().size(), " chokes, ",
                  apiChokes.keys().size(), " api chokes, ",
                  strictChokes.keys().size(), " strict two-phase chokes, ",
                  icds.keys().size(),
                  " icds, ", perfs.keys().size(), " perforations, ",
                  meters.keys().size(), " flow meters, ", glvs.keys().size(),
                  " gas lift valves, ", tps.keys().size(),
                  " transient pumps, ", mpumps.keys().size(),
                  " multiphase pump maps");

        for (const std::string& name : jps.keys())
        {
            const Dictionary& d = jps.getDict(name);
            JetPump pump;
            pump.nozzleArea = d.getScalarOr("nozzleArea", 0.0);
            pump.throatArea = d.getScalarOr("throatArea", 0.0);
            pump.throatLength = d.getScalarOr("throatLength", 0.0);
            pump.frictionFactor = d.getScalarOr("frictionFactor", 0.0);
            pump.fluidDensity = d.getScalar("rho");

            JetPumpOperation op;
            op.motiveRate = d.getScalarOr("motiveRate", 0.0);
            op.dischargePressure = d.getScalarOr("dischargePressure", 0.0);
            op.imposeSuctionRate = d.has("suctionRate");
            if (op.imposeSuctionRate)
            {
                op.suctionRate = d.getScalar("suctionRate");
            }
            else
            {
                op.suctionPressure = d.getScalarOr("suctionPressure", 0.0);
            }

            static const char* stateName[] = {"PUMPING", "NO-SUCTION",
                                              "FREE-JET"};
            const JetPumpSolution s = jetPumpSolve(pump, op);
            log::info("jetPump ", name, " state ", stateName[static_cast<int>(s.state)],
                      " m ", num(s.areaRatio), " r ", num(s.flowRatio),
                      " vn ", num(s.nozzleVelocity), " v3 ", num(s.throatVelocity),
                      " qn ", num(s.motiveRate), " qs ", num(s.suctionRate),
                      " qd ", num(s.dischargeRate),
                      " ps ", num(s.suctionPressure),
                      " pd ", num(s.dischargePressure),
                      " psupply ", num(s.supplyPressure),
                      " N ", num(s.headRatio), " eff ", num(s.efficiency),
                      " pu ", num(s.usefulPower), " pm ", num(s.motivePower),
                      " resid ", num(s.momentumResidual));
            // 5.475 (G1): the OLGA "Jet pump" output group's honest subset on
            // its own line, a distinct first word so the card's `jetPump`
            // line above stays byte-identical. Absent no jet pump -> no line.
            const JetPumpOutReadout jo2 = jetPumpOutOf(
                pump, pump.fluidDensity, s.motiveRate, s.suctionRate,
                s.suctionPressure, s.dischargePressure, s.supplyPressure,
                s.flowRatio, s.headRatio, s.efficiency);
            log::info("jetPumpOut ", name,
                      " GPOWER ", num(jo2.gpower),
                      " GSUCTION ", num(jo2.gsuction),
                      " GDIFFUSER ", num(jo2.gdiffuser),
                      " PPOWERIN ", num(jo2.ppowerin),
                      " PPOWEROUT ", num(jo2.ppowerout),
                      " PDIFFUSEROUT ", num(jo2.pdiffuserout),
                      " DPPOWER ", num(jo2.dppower),
                      " DPMIXTUBE ", num(jo2.dpmixTube),
                      " UTHROAT ", num(jo2.uthroat),
                      " USUCTIONIN ", num(jo2.usuctionin),
                      " flowRatio ", num(jo2.flowRatio),
                      " headRatio ", num(jo2.headRatio),
                      " efficiency ", num(jo2.efficiency),
                      " ICPOWER ", jo2.icpower,
                      " ICSUCTION ", jo2.icsuction);
        }

        for (const std::string& name : pcps.keys())
        {
            const Dictionary& d = pcps.getDict(name);
            ProgressiveCavityPump pump;
            pump.cavitiesPerRev = d.getScalarOr("cavitiesPerRev", 0.0);
            pump.cavityVolume = d.getScalarOr("cavityVolume", 0.0);
            pump.rpm = d.getScalarOr("rpm", 0.0);
            pump.slip = d.getScalarOr("slip", 0.0);
            const double rho = d.getScalar("rho");

            ProgressiveCavityPumpCard c;
            if (d.has("dischargePressure") && d.has("intakePressure"))
                c = progressiveCavityPumpCardOf(pump, rho,
                                                d.getScalar("dischargePressure"),
                                                d.getScalar("intakePressure"));
            else
                c = progressiveCavityPumpCardOfLoad(pump, rho,
                                                    d.getScalarOr("pressureRise", 0.0));

            static const char* stateName[] = {"PUMPING", "NO-LOAD", "STALLED"};
            log::info("pcp ", name, " state ", stateName[static_cast<int>(c.state)],
                      " qth ", num(c.theoreticalRate), " slip ", num(c.slipRate),
                      " q ", num(c.netRate), " m ", num(c.massRate),
                      " dp ", num(c.pressureRise), " ev ", num(c.volumetricEfficiency),
                      " power ", num(c.hydraulicPower));
        }

        for (const std::string& name : pgls.keys())
        {
            const Dictionary& d = pgls.getDict(name);
            PlungerGasLift pgl;
            pgl.gasVolumePerCycle = d.getScalarOr("gasVolumePerCycle", 0.0);
            pgl.referencePressure = d.getScalarOr("referencePressure", 101325.0);
            pgl.gasDensityAtReference = d.getScalarOr("gasDensityAtReference", 0.0);
            pgl.cyclePeriod = d.getScalarOr("cyclePeriod", 0.0);
            pgl.openWindow = d.getScalarOr("openWindow", 0.0);
            pgl.releaseDepth = d.getScalarOr("releaseDepth", 0.0);
            pgl.casingSurfacePressure = d.getScalarOr("casingSurfacePressure", 0.0);
            pgl.tubingSurfacePressure = d.getScalarOr("tubingSurfacePressure", 0.0);
            pgl.liquidDensity = d.getScalarOr("liquidDensity", 0.0);
            pgl.valve.domePressure = d.getScalarOr("liftDomePressure", 0.0);
            pgl.valve.areaRatio = d.getScalarOr("liftAreaRatio", 0.0);
            pgl.valve.springPressure = d.getScalarOr("liftSpringPressure", 0.0);
            pgl.valve.portArea = 0.25 * M_PI
                               * d.getScalarOr("liftPortDiameter", 0.0)
                               * d.getScalarOr("liftPortDiameter", 0.0);
            pgl.valve.dischargeCoeff = d.getScalarOr("liftDischargeCoeff", 0.0);
            pgl.valve.kappa = d.getScalarOr("liftKappa", 0.0);

            static const char* stateName[] = {"OPEN", "VALVE-LIMITED",
                                              "CLOSED", "IN-SPREAD"};
            const PlungerGasLiftSchedule s = plungerGasLiftSolve(pgl);
            log::info("pgl ", name, " state ", stateName[static_cast<int>(s.state)],
                      " pc ", num(s.injectionPressureAtDepth),
                      " pt ", num(s.tubingPressureAtDepth),
                      " pvo ", num(s.openingPressure),
                      " pvc ", num(s.closingPressure),
                      " choked ", num(s.choked ? 1.0 : 0.0),
                      " qw ", num(s.windowRateReference),
                      " qwd ", num(s.windowRateDownhole),
                      " qavg ", num(s.averageRateReference),
                      " mw ", num(s.massRateInWindow),
                      " mreq ", num(s.requiredMassRate),
                      " mcap ", num(s.nozzleMassRateCapacity),
                      " volref ", num(s.deliveredVolumeReference),
                      " voldh ", num(s.deliveredVolumeDownhole));

            // The cycle window's own footprint: probe the schedule at the
            // declared times so the checker can verify open/closed against
            // (t mod T) < w without trusting the solver's bookkeeping.
            if (d.has("probeTimes"))
            {
                for (const double t : d.getScalarList("probeTimes"))
                {
                    log::info("pglWindow ", name, " t ", num(t), " open ",
                              num(plungerGasLiftWindowOpenAt(pgl, t) ? 1.0 : 0.0));
                }
            }
        }

        for (const std::string& name : seps.keys())
        {
            const Dictionary& d = seps.getDict(name);
            const Dictionary& bd = d.getDict("fluid").getDict("blackoil");
            pvt::BlackOilFluid fluid;
            fluid.gasGravity = bd.getScalarOr("gasGravity", fluid.gasGravity);
            fluid.oilDensityStd = bd.getScalarOr("oilDensity", fluid.oilDensityStd);
            fluid.gorStd = bd.getScalarOr("gor", fluid.gorStd);
            fluid.waterCut = bd.getScalarOr("waterCut", fluid.waterCut);
            fluid.waterDensity = bd.getScalarOr("waterDensity", fluid.waterDensity);

            const SeparatorSolution s = separatorSolve(
                fluid, d.getScalar("feedRate"), d.getScalar("pressure"),
                d.getScalar("temperature"), d.getScalarOr("efficiency", 1.0),
                d.getScalarOr("dP", 0.0));
            log::info("sep ", name, " p ", num(s.pressure), " T ",
                      num(s.temperature), " eff ", num(s.efficiency),
                      " pout ", num(s.outletPressure), " rs ", num(s.rs),
                      " glib ", num(s.gasLiberated), " bo ", num(s.bo),
                      " bg ", num(s.bg), " z ", num(s.z), " rhogs ",
                      num(s.rhoGasStd), " mf ", num(s.feedMassRate), " mli ",
                      num(s.liquidMassRateIdeal), " ment ",
                      num(s.entrainedMassRate), " ml ", num(s.liquidMassRate),
                      " mg ", num(s.gasMassRate), " closure ", num(s.closure));
        }

        for (const std::string& name : cmps.keys())
        {
            const Dictionary& d = cmps.getDict(name);
            Compressor c;
            c.pressureRatio = d.getScalarOr("pressureRatio", 0.0);
            c.shutoffRatio = d.getScalarOr("shutoffRatio", c.pressureRatio);
            c.ratedRate = d.getScalarOr("ratedRate", 0.0);
            c.polytropicHead = d.getScalarOr("polytropicHead", 0.0);
            c.polytropicEfficiency = d.getScalarOr("polytropicEfficiency", 1.0);
            c.kappa = d.getScalarOr("kappa", 0.0);
            c.specificGasConstant = d.getScalarOr("specificGasConstant", 0.0);
            c.compressibility = d.getScalarOr("compressibility", 1.0);

            const CompressorSolution s = compressorSolve(
                c, d.getScalar("suctionPressure"),
                d.getScalar("suctionTemperature"), d.getScalar("rate"));
            log::info("cmp ", name, " mode ", s.mode == 0 ? "curve" : "head",
                      " q ", num(s.rate), " p1 ", num(s.pressureIn), " t1 ",
                      num(s.temperatureIn), " pr ", num(s.ratio), " p2 ",
                      num(s.pressureOut), " m ", num(s.massRate), " h ",
                      num(s.head), " w0 ", num(s.powerIdeal), " w ",
                      num(s.powerShaft), " t2 ", num(s.temperatureOut),
                      " eta ", num(c.polytropicEfficiency));
        }

        for (const std::string& name : beams.keys())
        {
            const Dictionary& d = beams.getDict(name);
            BeamPump pump;
            pump.plungerDiameter = d.getScalar("plungerDiameter");
            pump.strokeLength = d.getScalar("strokeLength");
            pump.strokesPerMinute = d.getScalar("strokesPerMinute");
            pump.rodDiameter = d.getScalar("rodDiameter");
            pump.rodLength = d.getScalar("rodLength");
            pump.youngModulus = d.getScalar("youngModulus");
            pump.fluidDensity = d.getScalar("rho");
            pump.intakePressure = d.getScalar("intakePressure");
            pump.dischargePressure = d.getScalar("dischargePressure");
            pump.freeGasFraction = d.getScalarOr("freeGasFraction", 0.0);
            pump.gasExponent = d.getScalarOr("gasExponent", 0.0);
            pump.slipPerPressure = d.getScalarOr("slipPerPressure", 0.0);

            static const char* stateName[] = {"PUMPING", "NO-LOAD", "STALLED"};
            const BeamPumpCard c = beamPumpCardOf(pump);
            log::info("beam ", name, " state ", stateName[static_cast<int>(c.state)],
                      " ap ", num(c.plungerArea), " qth ", num(c.sweptRate),
                      " dp ", num(c.pressureRise), " df ", num(c.stretch),
                      " seev ", num(c.effectiveStroke), " ee ", num(c.elasticFactor),
                      " eg ", num(c.gasFactor), " qsl ", num(c.slipRate),
                      " es ", num(c.slipFactor), " ev ", num(c.volumetricEfficiency),
                      " q ", num(c.netRate), " m ", num(c.massRate),
                      " power ", num(c.hydraulicPower));
        }

        for (const std::string& name : esps.keys())
        {
            const Dictionary& d = esps.getDict(name);
            EspPump pump;
            pump.ratedSpeed = d.getScalar("ratedSpeed");
            pump.operatingSpeed = d.getScalar("operatingSpeed");
            pump.bepFlow = d.getScalar("bepFlow");
            pump.bepHead = d.getScalar("bepHead");
            pump.shutoffHead = d.getScalar("shutoffHead");
            pump.bepEfficiency = d.getScalar("bepEfficiency");
            pump.operatingFlow = d.getScalar("operatingFlow");
            pump.gasVolumeFraction = d.getScalarOr("gvf", 0.0);
            pump.liquidDensity = d.getScalar("rhoL");
            pump.gasDensity = d.getScalarOr("rhoG", 0.0);
            // 5.504 advanced ESP arms (opt-in; absent keys keep the 5.279
            // base solve byte-identical).
            pump.gasSeparatorEfficiency =
                d.getScalarOr("gasSeparatorEfficiency", 0.0);
            pump.viscosityCSt = d.getScalarOr("viscosityCSt", 0.0);
            {
                static const char* const kThermalKeys[] = {
                    "motorEfficiency", "motorVoltage", "powerFactor",
                    "cableLength", "cableResistancePerKm",
                    "cableThermalResistance", "cableTemperatureLimit",
                    "motorThermalResistance", "motorTemperatureLimit",
                    "wellTemperature"};
                bool any = false;
                for (const char* k : kThermalKeys)
                    any = any || d.has(k);
                pump.hasThermal = any;
                if (any)
                {
                    pump.motorEfficiency = d.getScalar("motorEfficiency");
                    pump.motorVoltage = d.getScalar("motorVoltage");
                    pump.powerFactor = d.getScalar("powerFactor");
                    pump.cableLength = d.getScalar("cableLength");
                    pump.cableResistancePerKm =
                        d.getScalar("cableResistancePerKm");
                    pump.cableThermalResistance =
                        d.getScalar("cableThermalResistance");
                    pump.cableTemperatureLimit =
                        d.getScalar("cableTemperatureLimit");
                    pump.motorThermalResistance =
                        d.getScalar("motorThermalResistance");
                    pump.motorTemperatureLimit =
                        d.getScalar("motorTemperatureLimit");
                    pump.wellTemperature = d.getScalar("wellTemperature");
                }
            }
            // 5.331 (gap close-out): the design-diagnostic rating. The vendor
            // ESPDesign face is embedded COM with little published detail;
            // the published design check is the duty point against the
            // declared motor rating and the BEP. A declared motorPower adds
            // one espDesign line; an undeclared pump prints byte-identically
            // to every existing case.
            const double motorPower = d.getScalarOr("motorPower", 0.0);
            if (motorPower < 0.0)
                cfFatal("pointElements: esp pump '" + name
                        + "' motorPower must be non-negative (W)");

            const EspPumpSolution s = espPumpSolve(pump);
            log::info("esp ", name, " r ", num(s.speedRatio), " h ",
                      num(s.head), " rhom ", num(s.mixtureDensity), " dp ",
                      num(s.pressureRise), " ph ", num(s.hydraulicPower),
                      " ps ", num(s.shaftPower), " qb ", num(s.bepFlowAtSpeed),
                      " hb ", num(s.bepHeadAtSpeed), " pb ",
                      num(s.bepPowerAtSpeed), " pbr ",
                      num(s.ratedBepShaftPower));
            if (pump.gasSeparatorEfficiency > 0.0)
                log::info("espSep ", name, " eps ",
                          num(pump.gasSeparatorEfficiency), " gvf ",
                          num(pump.gasVolumeFraction), " gvfp ",
                          num(s.pumpGasVolumeFraction), " rg ",
                          num(s.removedGasFraction), " rhom ",
                          num(s.mixtureDensity), " dp ",
                          num(s.pressureRise));
            if (pump.viscosityCSt > 0.0)
                log::info("espVisc ", name, " nu ", num(pump.viscosityCSt),
                          " b ", num(s.viscosityParameter), " cq ",
                          num(s.flowCorrection), " ch ",
                          num(s.headCorrection), " ce ",
                          num(s.efficiencyCorrection), " hw ", num(s.head),
                          " hv ", num(s.viscousHead), " qw ",
                          num(pump.operatingFlow), " qv ",
                          num(s.viscousFlow), " ew ",
                          num(pump.bepEfficiency), " ev ",
                          num(s.viscousEfficiency), " dpv ",
                          num(s.viscousPressureRise), " phv ",
                          num(s.viscousHydraulicPower), " psv ",
                          num(s.viscousShaftPower));
            if (pump.hasThermal)
            {
                const bool ok = s.cableTemperature <= pump.cableTemperatureLimit
                             && s.motorTemperature <= pump.motorTemperatureLimit;
                log::info("espThermal ", name, " pin ",
                          num(s.motorInputPower), " il ", num(s.lineCurrent),
                          " pcu ", num(s.cableLoss), " tc ",
                          num(s.cableTemperature), " tcl ",
                          num(pump.cableTemperatureLimit), " pml ",
                          num(s.motorLoss), " tm ", num(s.motorTemperature),
                          " tml ", num(pump.motorTemperatureLimit),
                          ok ? " OK" : " OVER");
            }
            // 5.504: the viscosity correction re-prices the duty power and
            // flow; without it (default) these are the base fields exactly.
            const double designPower =
                pump.viscosityCSt > 0.0 ? s.viscousShaftPower : s.shaftPower;
            const double designFlow =
                pump.viscosityCSt > 0.0 ? s.viscousFlow : pump.operatingFlow;
            if (motorPower > 0.0)
                log::info("espDesign ", name, " ps ", num(designPower),
                          " motor ", num(motorPower), " powerRatio ",
                          num(designPower / motorPower),
                          designPower > motorPower ? " OVER" : " OK",
                          " q ", num(designFlow), " qb ",
                          num(s.bepFlowAtSpeed), " flowRatio ",
                          num(designFlow / s.bepFlowAtSpeed));
        }

        for (const std::string& name : recips.keys())
        {
            const Dictionary& d = recips.getDict(name);
            RecipCompressor c;
            c.bore = d.getScalar("bore");
            c.stroke = d.getScalar("stroke");
            c.speedPerMinute = d.getScalar("speedPerMinute");
            c.cylinders = d.getScalarOr("cylinders", 1.0);
            c.clearanceFraction = d.getScalarOr("clearanceFraction", 0.0);
            c.exponent = d.getScalar("exponent");
            c.specificGasConstant = d.getScalar("specificGasConstant");
            c.suctionPressure = d.getScalar("suctionPressure");
            c.suctionTemperature = d.getScalar("suctionTemperature");
            c.dischargePressure = d.getScalar("dischargePressure");

            static const char* stateName[] = {"PUMPING", "NO-DELIVERY"};
            const RecipCompressorSolution s = recipCompressorSolve(c);
            log::info("recip ", name, " state ",
                      stateName[static_cast<int>(s.state)], " pr ",
                      num(s.ratio), " qswept ", num(s.sweptRate), " ev ",
                      num(s.volumetricEfficiency), " q ", num(s.suctionRate),
                      " m ", num(s.massRate), " t2 ",
                      num(s.dischargeTemperature), " w ", num(s.specificWork),
                      " power ", num(s.indicatedPower));
        }

        for (const std::string& name : chokes.keys())
        {
            const Dictionary& d = chokes.getDict(name);
            ChokeValve v;
            v.gas = d.getWordOr("phase", "liquid") == "gas";
            v.area = d.getScalar("area");
            v.dischargeCoeff = d.getScalar("dischargeCoeff");
            v.upstreamPressure = d.getScalar("upstreamPressure");
            v.downstreamPressure = d.getScalar("downstreamPressure");
            v.density = d.getScalar("rho");
            v.kappa = d.getScalarOr("kappa", 0.0);
            v.vaporPressure = d.getScalarOr("vaporPressure", 0.0);

            const ChokeValveFlow f = chokeValveSolve(v);
            log::info("choke ", name, " m ", num(f.massRate), " ratio ",
                      num(f.pressureRatio), " pstar ",
                      num(f.criticalDownstreamPressure), " choked ",
                      num(f.choked ? 1.0 : 0.0));
        }

        for (const std::string& name : tpChokes.keys())
        {
            const Dictionary& d = tpChokes.getDict(name);
            TwoPhaseChoke c;
            TwoPhaseChoke::Model model;
            const std::string theory = d.getWordOr("theory", "gilbert");
            if (!twoPhaseChokeParseModel(theory, model))
                cfFatal("twoPhaseChoke: unknown theory '" + theory + "'");
            c.model = model;
            c.upstreamPressure = d.getScalar("upstreamPressure");
            c.diameter = d.getScalar("diameter");
            c.gasLiquidRatio = d.getScalar("gasLiquidRatio");

            const double q = twoPhaseChokeLiquidRate(c);
            log::info("twoPhaseChoke ", name, " theory ", theory, " qL ",
                      num(q));
        }

        for (const std::string& name : apiChokes.keys())
        {
            const Dictionary& d = apiChokes.getDict(name);
            ApiChoke v;
            ApiChoke::Theory theory;
            const std::string theoryName = d.getWordOr("theory", "api14b");
            if (!apiChokeParseTheory(theoryName, theory))
                cfFatal("apiChoke: unknown theory '" + theoryName + "'");
            v.theory = theory;
            v.gas = d.getWordOr("phase", "liquid") == "gas";
            v.diameter = d.getScalar("diameter");
            v.upstreamPressure = d.getScalar("upstreamPressure");
            v.downstreamPressure = d.getScalarOr("downstreamPressure", 0.0);
            v.upstreamTemperature = d.getScalarOr("upstreamTemperature", 0.0);
            v.gasSpecificGravity = d.getScalarOr("gasSpecificGravity", 0.0);
            v.compressibility = d.getScalarOr("compressibility", 1.0);
            v.kappa = d.getScalarOr("kappa", 1.3);
            v.liquidDensity = d.getScalarOr("rho", 0.0);
            v.dischargeCoeff = d.getScalarOr("dischargeCoeff", 0.0);

            const ApiChokeFlow f = apiChokeSolve(v);
            log::info("apiChoke ", name, " theory ", theoryName, " q ",
                      num(f.rate), " choked ", num(f.choked ? 1.0 : 0.0),
                      " pstar ", num(f.criticalDownstreamPressure));
        }

        for (const std::string& name : strictChokes.keys())
        {
            const Dictionary& d = strictChokes.getDict(name);
            static const std::vector<std::string> allowed = {
                "model", "area", "diameter", "dischargeCoeff",
                "upstreamPressure", "downstreamPressure", "upstreamTemperature",
                "compressibility", "gasMolarMass", "vaporQuality", "kappa",
                "gasSpecificHeat", "liquidSpecificHeat", "liquidDensity",
                "oilFraction", "waterFraction", "oilDensity", "waterDensity"};
            for (const std::string& k : d.keys())
                if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
                    cfFatal("strictChoke: unknown key '" + k + "'");

            StrictChoke v;
            StrictChoke::Model model;
            const std::string modelName = d.getWordOr("model", "perkins");
            if (!strictChokeParseModel(modelName, model))
                cfFatal("strictChoke: unknown model '" + modelName + "'");
            v.model = model;
            v.area = d.getScalarOr("area", 0.0);
            v.diameter = d.getScalarOr("diameter", 0.0);
            v.dischargeCoeff = d.getScalarOr("dischargeCoeff", 0.0);
            v.upstreamPressure = d.getScalar("upstreamPressure");
            v.downstreamPressure = d.getScalarOr("downstreamPressure", 0.0);
            v.upstreamTemperature = d.getScalar("upstreamTemperature");
            v.compressibility = d.getScalarOr("compressibility", 1.0);
            v.gasMolarMass = d.getScalar("gasMolarMass");
            v.vaporQuality = d.getScalar("vaporQuality");
            v.kappa = d.getScalarOr("kappa", 1.3);
            v.gasSpecificHeat = d.getScalar("gasSpecificHeat");
            v.liquidSpecificHeat = d.getScalar("liquidSpecificHeat");
            v.liquidDensity = d.getScalar("liquidDensity");
            v.oilFraction = d.getScalarOr("oilFraction", 0.0);
            v.waterFraction = d.getScalarOr("waterFraction", 0.0);
            v.oilDensity = d.getScalarOr("oilDensity", 0.0);
            v.waterDensity = d.getScalarOr("waterDensity", 0.0);

            const StrictChokeFlow f = strictChokeSolve(v);
            log::info("strictChoke ", name, " model ", modelName, " W ",
                      num17(f.massRate), " pstar ",
                      num17(f.criticalDownstreamPressure), " choked ",
                      num17(f.choked ? 1.0 : 0.0), " ratio ",
                      num17(f.pressureRatio), " yc ", num17(f.criticalRatio),
                      " n ", num17(f.polytropicExponent), " rhoThroat ",
                      num17(f.throatDensity));
        }

        for (const std::string& name : mpumps.keys())
        {
            const Dictionary& d = mpumps.getDict(name);
            MultiphasePumpMap m;
            m.gvfGrid = d.getScalarList("gvfGrid");
            m.fnGrid = d.getScalarList("fnGrid");
            m.flow = d.getScalarList("flow");
            m.dp = d.getScalarList("dp");
            m.power = d.getScalarList("power");
            m.operatingGvf = d.getScalar("operatingGvf");
            m.operatingFn = d.getScalar("operatingFn");

            const MultiphasePumpMapSolution s = multiphasePumpMapSolve(m);
            log::info("multiphasePumpMap ", name, " q ", num(s.flow),
                      " dp ", num(s.pressureRise), " pow ", num(s.shaftPower),
                      " hyd ", num(s.hydraulicPower), " eff ",
                      num(s.efficiency), " locked ",
                      num(s.gasLocked ? 1.0 : 0.0));
        }

        // 5.457 (J9): the transient multiphase pump. Steady maps above answer
        // "what does this duty give"; this integrates the rotor between two reports
        // and lets the suction gas schedule trip and clear the gas-lock latch.
        if (!tps.keys().empty())
        {
            const double dt = tptime.getScalar("dt");
            const double endTime = tptime.getScalar("endTime");
            const int reportEvery = static_cast<int>(
                tptime.getScalarOr("reportEvery", 1.0));
            if (!(dt > 0.0) || !(endTime > dt))
                cfFatal("pointElements: transientPumps needs time{dt, endTime} with "
                        "0 < dt <= endTime");
            if (reportEvery < 1)
                cfFatal("pointElements: time reportEvery is at least 1");
            for (const std::string& name : tps.keys())
            {
                const Dictionary& d = tps.getDict(name);
                MultiphasePumpTransient dev;
                dev.inertia = d.getScalar("inertia");
                dev.speed = d.getScalar("speed");
                dev.driveTorque = d.getScalar("driveTorque");
                dev.drivePower = d.getScalarOr("drivePower", 0.0);
                dev.rampTime = d.getScalarOr("rampTime", 0.0);
                dev.tripTime = d.getScalarOr("tripTime", -1.0);
                dev.idleTorque = d.getScalarOr("idleTorque", 0.0);
                dev.lockedTorque = d.getScalarOr("lockedTorque", 0.0);
                dev.speedFloor = d.getScalarOr("speedFloor", 0.0);
                const std::string law = d.getWordOr("law", "map");
                if (law != "map" && law != "affinity")
                    cfFatal("pointElements: transientPumps law must be map or affinity");
                dev.law = law == "map" ? "map" : "affinity";
                if (law == "map")
                {
                    dev.map.gvfGrid = d.getScalarList("gvfGrid");
                    dev.map.fnGrid = d.getScalarList("fnGrid");
                    dev.map.flow = d.getScalarList("flow");
                    dev.map.dp = d.getScalarList("dp");
                    dev.map.power = d.getScalarList("power");
                }
                else
                {
                    dev.ratedSpeed = d.getScalar("ratedSpeed");
                    dev.bepFlow = d.getScalar("bepFlow");
                    dev.bepHead = d.getScalar("bepHead");
                    dev.shutoffHead = d.getScalar("shutoffHead");
                    dev.bepEfficiency = d.getScalar("bepEfficiency");
                    dev.staticDp = d.getScalarOr("staticDp", 0.0);
                    dev.resistance = d.getScalarOr("resistance", 0.0);
                    dev.reverseResistance = d.getScalarOr("reverseResistance", 0.0);
                    dev.checkValve = d.getWordOr("checkValve", "true") != "false";
                }
                dev.liquidDensity = d.getScalarOr("liquidDensity", 0.0);
                dev.gasDensity = d.getScalarOr("gasDensity", 0.0);
                if (d.has("scheduleTime"))
                    dev.scheduleTime = d.getScalarList("scheduleTime");
                if (d.has("scheduleGvf"))
                    dev.scheduleGvf = d.getScalarList("scheduleGvf");
                dev.lockGvf = d.getScalarOr("lockGvf", 0.0);
                dev.unlockGvf = d.getScalarOr("unlockGvf", 0.0);
                // 5.505 advanced ESP transient arms (opt-in).
                dev.gasSeparatorEfficiency =
                    d.getScalarOr("gasSeparatorEfficiency", 0.0);
                dev.viscosityCSt = d.getScalarOr("viscosityCSt", 0.0);
                {
                    static const char* const kEspThermalKeys[] = {
                        "motorEfficiency", "motorVoltage", "powerFactor",
                        "cableLength", "cableResistancePerKm",
                        "cableThermalResistance", "cableTemperatureLimit",
                        "motorThermalResistance", "motorTemperatureLimit",
                        "wellTemperature", "cableHeatCapacity",
                        "motorHeatCapacity", "initialCableTemperature",
                        "initialMotorTemperature"};
                    bool any = false;
                    for (const char* k : kEspThermalKeys)
                        any = any || d.has(k);
                    dev.hasThermal = any;
                    if (any)
                    {
                        dev.motorEfficiency = d.getScalar("motorEfficiency");
                        dev.motorVoltage = d.getScalar("motorVoltage");
                        dev.powerFactor = d.getScalar("powerFactor");
                        dev.cableLength = d.getScalar("cableLength");
                        dev.cableResistancePerKm =
                            d.getScalar("cableResistancePerKm");
                        dev.cableThermalResistance =
                            d.getScalar("cableThermalResistance");
                        dev.cableTemperatureLimit =
                            d.getScalar("cableTemperatureLimit");
                        dev.motorThermalResistance =
                            d.getScalar("motorThermalResistance");
                        dev.motorTemperatureLimit =
                            d.getScalar("motorTemperatureLimit");
                        dev.wellTemperature = d.getScalar("wellTemperature");
                        dev.cableHeatCapacity =
                            d.getScalar("cableHeatCapacity");
                        dev.motorHeatCapacity =
                            d.getScalar("motorHeatCapacity");
                        dev.cableTemperature = d.getScalarOr(
                            "initialCableTemperature", dev.wellTemperature);
                        dev.motorTemperature = d.getScalarOr(
                            "initialMotorTemperature", dev.wellTemperature);
                    }
                }
                if (dev.speedFloor <= 0.0)
                    dev.speedFloor = law == "map" && !dev.map.fnGrid.empty()
                        ? dev.map.fnGrid.front() : 1.0;

                const int steps = static_cast<int>(endTime / dt + 0.5);
                if (std::fabs(steps * dt - endTime) > 1e-9 * std::max(1.0, endTime))
                    cfFatal("pointElements: transientPumps endTime must be a whole "
                            "multiple of dt");
                MultiphasePumpTransientReading last;
                double t = 0.0;
                for (int k = 1; k <= steps; ++k)
                {
                    last = multiphasePumpTransientStep(dev, t, dt);
                    t = k * dt;
                    if (k % reportEvery != 0 && k != steps) continue;
                    log::info("tpump ", name, " t ", num17(t), " w ", num17(last.speed),
                              " q ", num17(last.flow), " dp ", num17(last.pressureRise),
                              " pow ", num17(last.shaftPower), " hyd ",
                              num(last.hydraulicPower), " eff ", num(last.efficiency),
                              " gvf ", num17(last.gvf), " lock ",
                              num(last.gasLocked ? 1.0 : 0.0), " taud ",
                              num(last.torqueDrive), " taul ", num(last.torqueLoad),
                              " taun ", num(last.torqueNet), " head ", num(last.head),
                              " rho ", num(last.mixtureDensity), " resid ",
                              num(last.curveResidual), " cut ",
                              num(last.driveCut ? 1.0 : 0.0));
                    if (dev.gasSeparatorEfficiency > 0.0 || dev.viscosityCSt > 0.0)
                        log::info("tpumpESP ", name, " t ", num17(t), " gvf ",
                                  num17(last.gvf), " gvfp ", num17(last.pumpGvf),
                                  " b ", num17(last.viscosityParameter), " cq ",
                                  num17(last.flowCorrection), " ch ",
                                  num17(last.headCorrection), " ce ",
                                  num17(last.efficiencyCorrection));
                    if (dev.hasThermal)
                    {
                        const bool ok =
                            last.cableTemperature <= dev.cableTemperatureLimit
                            && last.motorTemperature <= dev.motorTemperatureLimit;
                        log::info("tpumpThermal ", name, " t ", num17(t), " w ",
                                  num17(last.speed), " pin ",
                                  num17(last.motorInputPower), " il ",
                                  num17(last.lineCurrent), " pcu ",
                                  num17(last.cableLoss), " tc ",
                                  num17(last.cableTemperature), " tcl ",
                                  num17(dev.cableTemperatureLimit), " pml ",
                                  num17(last.motorLoss), " tm ",
                                  num17(last.motorTemperature), " tml ",
                                  num17(dev.motorTemperatureLimit),
                                  ok ? " OK" : " OVER");
                    }
                }
                log::info("tpump ", name, " summary trips ",
                          std::to_string(dev.trips), " releases ",
                          std::to_string(dev.releases), " clamped ",
                          std::to_string(dev.clampedSpeed), " w ", num17(dev.speed));
            }
        }

        for (const std::string& name : icds.keys())
        {
            const Dictionary& d = icds.getDict(name);
            InflowControlDevice dev;
            dev.linearCoeff = d.getScalarOr("linearCoeff", 0.0);
            dev.quadraticCoeff = d.getScalarOr("quadraticCoeff", 0.0);
            dev.gasSwitchGvf = d.getScalarOr("gasSwitchGvf", 0.0);
            dev.gasQuadraticFactor = d.getScalarOr("gasQuadraticFactor", 1.0);
            dev.flowingGvf = d.getScalarOr("flowingGvf", 0.0);

            const IcdSolution s = inflowControlDeviceSolve(
                dev, d.getScalarOr("rate", 0.0),
                d.getScalarOr("pressureDrop", 0.0));
            log::info("icd ", name, " b ", num(s.quadraticUsed), " dp ",
                      num(s.pressureDropFromRate), " q ", num(s.rateFromDrop),
                      " resid ", num(s.closure));
        }

        for (const std::string& name : perfs.keys())
        {
            const Dictionary& d = perfs.getDict(name);
            PerforationSet p;
            p.holeDiameter = d.getScalar("holeDiameter");
            p.holeCount = d.getScalar("holeCount");
            p.dischargeCoeff = d.getScalar("dischargeCoeff");
            p.fluidDensity = d.getScalar("rho");

            const PerforationSolution s = perforationSetSolve(
                p, d.getScalarOr("rate", 0.0),
                d.getScalarOr("pressureDrop", 0.0));
            log::info("perf ", name, " a ", num(s.totalArea), " dp ",
                      num(s.pressureDropFromRate), " q ", num(s.rateFromDrop),
                      " resid ", num(s.closure));
        }

        for (const std::string& name : meters.keys())
        {
            const Dictionary& d = meters.getDict(name);
            FlowMeter m;
            m.pipeDiameter = d.getScalar("pipeDiameter");
            m.beta = d.getScalar("beta");
            m.dischargeCoeff = d.getScalar("dischargeCoeff");
            m.upstreamPressure = d.getScalar("upstreamPressure");
            m.downstreamPressure = d.getScalar("downstreamPressure");
            m.upstreamDensity = d.getScalar("rho");
            m.kappa = d.getScalarOr("kappa", 0.0);

            const FlowMeterReading r = flowMeterSolve(m);
            log::info("fmeter ", name, " dp ", num(r.differentialPressure),
                      " eps ", num(r.expansibility), " m ", num(r.massRate),
                      " q ", num(r.volumetricRate));
        }

        for (const std::string& name : glvs.keys())
        {
            const Dictionary& d = glvs.getDict(name);
            GasLiftValve valve;
            valve.domePressure = d.getScalar("domePressure");
            valve.areaRatio = d.getScalar("areaRatio");
            valve.springPressure = d.getScalarOr("springPressure", 0.0);
            valve.portArea = d.getScalar("portArea");
            valve.dischargeCoeff = d.getScalar("dischargeCoeff");
            valve.kappa = d.getScalar("kappa");

            const double pt = d.getScalar("tubingPressure");
            const GasLiftValveThresholds t = gasLiftValveThresholds(valve, pt);
            const double pc = d.getScalar("casingPressure");
            const double rhoUp = d.getScalar("rhoUp");
            const GasLiftValveFlow f = gasLiftValveFlow(valve, pc, rhoUp, pt);
            log::info("glv ", name, " pvo ", num(t.openingPressure), " pvc ",
                      num(t.closingPressure), " spread ", num(t.spread),
                      " ppe ", num(t.productionEffect), " trk ",
                      num(t.testRackOpening), " open ",
                      num(pc >= t.openingPressure ? 1.0 : 0.0), " m ",
                      num(f.massRate), " choked ",
                      num(f.choked ? 1.0 : 0.0));
        }

        // 5.502 (SURFDEEP): surface-facility point elements -- staged
        // compression with interstage cooling, anti-surge recycle, expander,
        // fired heater, UA-rated cooler and three-phase separator rating.
        for (const std::string& name : multiCmps.keys())
        {
            const Dictionary& d = multiCmps.getDict(name);
            MultiStageCompressor c;
            c.stages = d.getScalar("stages");
            c.suctionPressure = d.getScalar("suctionPressure");
            c.suctionTemperature = d.getScalar("suctionTemperature");
            c.rate = d.getScalar("rate");
            c.pressureRatio = d.getScalar("pressureRatio");
            c.polytropicEfficiency =
                d.getScalarOr("polytropicEfficiency", 1.0);
            c.kappa = d.getScalar("kappa");
            c.specificGasConstant = d.getScalar("specificGasConstant");
            c.compressibility = d.getScalarOr("compressibility", 1.0);
            c.coolerTemperature = d.getScalarOr("coolerTemperature", 0.0);
            c.coolerEffectiveness =
                d.getScalarOr("coolerEffectiveness", 1.0);

            const MultiStageCompressorSolution s = multiStageCompressorSolve(c);
            log::info("multiCmp ", name, " stages ", s.stages, " pr ",
                      num(s.pressureRatio), " prStage ", num(s.stageRatio),
                      " p1 ", num(s.pressureIn), " t1 ",
                      num(s.temperatureIn), " q ", num(s.rate), " p2 ",
                      num(s.pressureOut), " t2 ", num(s.temperatureOut),
                      " m ", num(s.massRate), " h ", num(s.totalHead),
                      " w0 ", num(s.powerIdeal), " w ", num(s.powerShaft),
                      " eta ", num(c.polytropicEfficiency));
            for (std::size_t i = 0; i < s.stageDetail.size(); ++i)
            {
                const MultiStageStageSolution& st = s.stageDetail[i];
                log::info("multiCmpStage ", name, " ", i, " pin ",
                          num(st.pressureIn), " pout ", num(st.pressureOut),
                          " tin ", num(st.temperatureIn), " tout ",
                          num(st.temperatureOut), " h ", num(st.head),
                          " w0 ", num(st.idealPower), " w ",
                          num(st.shaftPower));
            }
        }

        for (const std::string& name : surges.keys())
        {
            const Dictionary& d = surges.getDict(name);
            SurgeControl c;
            c.ratedRate = d.getScalar("ratedRate");
            c.pressureRatio = d.getScalar("pressureRatio");
            c.shutoffRatio = d.getScalarOr("shutoffRatio", c.pressureRatio);
            c.surgeFraction = d.getScalar("surgeFraction");
            c.processRate = d.getScalar("processRate");
            c.suctionPressure = d.getScalar("suctionPressure");
            c.suctionTemperature = d.getScalar("suctionTemperature");
            c.polytropicEfficiency =
                d.getScalarOr("polytropicEfficiency", 1.0);
            c.kappa = d.getScalar("kappa");
            c.specificGasConstant = d.getScalar("specificGasConstant");
            c.compressibility = d.getScalarOr("compressibility", 1.0);

            const SurgeControlSolution s = surgeControlSolve(c);
            log::info("surgeCtl ", name, " status ",
                      s.recycling ? "RECYCLE" : "STABLE", " qproc ",
                      num(s.processRate), " qmach ", num(s.machineRate),
                      " qrec ", num(s.recycleRate), " qsurge ",
                      num(s.surgeRate), " margin ", num(s.surgeMargin),
                      " pr ", num(s.pressureRatio), " p1 ",
                      num(s.pressureIn), " p2 ", num(s.pressureOut), " t1 ",
                      num(s.temperatureIn), " t2 ", num(s.temperatureOut),
                      " m ", num(s.massRate), " h ", num(s.head),
                      " w0 ", num(s.powerIdeal), " w ", num(s.powerShaft));
        }

        for (const std::string& name : expanders.keys())
        {
            const Dictionary& d = expanders.getDict(name);
            Expander e;
            e.suctionPressure = d.getScalar("suctionPressure");
            e.dischargePressure = d.getScalar("dischargePressure");
            e.suctionTemperature = d.getScalar("suctionTemperature");
            e.rate = d.getScalar("rate");
            e.isentropicEfficiency =
                d.getScalarOr("isentropicEfficiency", 1.0);
            e.kappa = d.getScalar("kappa");
            e.specificGasConstant = d.getScalar("specificGasConstant");
            e.compressibility = d.getScalarOr("compressibility", 1.0);

            const ExpanderSolution s = expanderSolve(e);
            log::info("expander ", name, " pr ", num(s.pressureRatio),
                      " p1 ", num(s.pressureIn), " p2 ", num(s.pressureOut),
                      " t1 ", num(s.temperatureIn), " t2s ",
                      num(s.temperatureIsentropic), " t2 ",
                      num(s.temperatureOut), " q ", num(s.rate), " m ",
                      num(s.massRate), " ws ",
                      num(s.specificWorkIsentropic), " w ",
                      num(s.specificWork), " w0 ", num(s.isentropicPower),
                      " pw ", num(s.power));
        }

        for (const std::string& name : heaters.keys())
        {
            const Dictionary& d = heaters.getDict(name);
            Heater h;
            h.pressure = d.getScalar("pressure");
            h.temperatureIn = d.getScalar("temperatureIn");
            h.temperatureOut = d.getScalar("temperatureOut");
            h.rate = d.getScalar("rate");
            h.heatCapacity = d.getScalar("heatCapacity");
            h.efficiency = d.getScalar("efficiency");
            h.specificGasConstant = d.getScalar("specificGasConstant");
            h.compressibility = d.getScalarOr("compressibility", 1.0);

            const HeaterSolution s = heaterSolve(h);
            log::info("heater ", name, " p ", num(s.pressure), " t1 ",
                      num(s.temperatureIn), " t2 ", num(s.temperatureOut),
                      " q ", num(s.rate), " m ", num(s.massRate), " duty ",
                      num(s.processDuty), " qfuel ", num(s.firedDuty),
                      " eff ", num(s.efficiency));
        }

        for (const std::string& name : coolers.keys())
        {
            const Dictionary& d = coolers.getDict(name);
            Cooler c;
            c.pressure = d.getScalar("pressure");
            c.temperatureIn = d.getScalar("temperatureIn");
            c.rate = d.getScalar("rate");
            c.heatCapacity = d.getScalar("heatCapacity");
            c.ua = d.getScalar("ua");
            c.coolantTemperature = d.getScalar("coolantTemperature");
            c.specificGasConstant = d.getScalar("specificGasConstant");
            c.compressibility = d.getScalarOr("compressibility", 1.0);

            const CoolerSolution s = coolerSolve(c);
            log::info("cooler ", name, " p ", num(s.pressure), " t1 ",
                      num(s.temperatureIn), " t2 ", num(s.temperatureOut),
                      " q ", num(s.rate), " m ", num(s.massRate), " C ",
                      num(s.capacityRate), " ntu ", num(s.ntu), " eps ",
                      num(s.effectiveness), " duty ", num(s.processDuty),
                      " ua ", num(s.ua), " tc ", num(s.coolantTemperature));
        }

        for (const std::string& name : tpSeps.keys())
        {
            const Dictionary& d = tpSeps.getDict(name);
            const Dictionary& bd = d.getDict("fluid").getDict("blackoil");
            pvt::BlackOilFluid fluid;
            fluid.gasGravity = bd.getScalarOr("gasGravity", fluid.gasGravity);
            fluid.oilDensityStd =
                bd.getScalarOr("oilDensity", fluid.oilDensityStd);
            fluid.gorStd = bd.getScalarOr("gor", fluid.gorStd);
            fluid.waterCut = bd.getScalarOr("waterCut", fluid.waterCut);
            fluid.waterDensity =
                bd.getScalarOr("waterDensity", fluid.waterDensity);

            ThreePhaseSeparator sep;
            sep.feedRateSm3PerS = d.getScalar("feedRate");
            sep.pressurePa = d.getScalar("pressure");
            sep.temperatureK = d.getScalar("temperature");
            sep.diameter = d.getScalar("diameter");
            sep.length = d.getScalar("length");
            sep.effectiveLengthFraction =
                d.getScalarOr("effectiveLengthFraction", 1.0);
            sep.liquidLevelFraction = d.getScalar("liquidLevelFraction");
            sep.weirHeightFraction = d.getScalar("weirHeightFraction");
            sep.kFactor = d.getScalar("kFactor");
            sep.oilRetentionTime = d.getScalar("oilRetentionTime");
            sep.waterRetentionTime = d.getScalar("waterRetentionTime");

            static const char* govName[] = {"gas", "oil", "water"};
            const ThreePhaseSeparatorSolution s =
                threePhaseSeparatorRate(fluid, sep);
            log::info("threePhaseSep ", name, " status ",
                      s.ok ? "OK" : "OVER", " governing ",
                      govName[static_cast<int>(s.governing)], " p ",
                      num(s.pressure), " T ", num(s.temperature), " rs ",
                      num(s.rs), " bo ", num(s.bo), " bg ", num(s.bg),
                      " z ", num(s.z), " rhoG ", num(s.rhoGas), " rhoL ",
                      num(s.rhoLiquid), " qo ", num(s.oilRate), " qw ",
                      num(s.waterRate), " qg ", num(s.gasRate), " Agas ",
                      num(s.gasArea), " Aoil ", num(s.oilArea), " Awater ",
                      num(s.waterArea), " vGas ", num(s.vaporVelocity),
                      " vMax ", num(s.vaporMax), " ug ",
                      num(s.gasUtilization), " uo ", num(s.oilUtilization),
                      " uw ", num(s.waterUtilization), " umax ",
                      num(s.maxUtilization), " toRes ", num(s.oilResidence),
                      " twRes ", num(s.waterResidence), " leff ",
                      num(s.effectiveLength), " qgcap ", num(s.gasCapacity),
                      " Voil ", num(s.oilVolume), " Vwater ",
                      num(s.waterVolume), " mf ", num(s.feedMassRate),
                      " ml ", num(s.liquidMassRate), " mg ",
                      num(s.gasMassRate), " closure ", num(s.closure));
        }

        // 5.503 (TEMARATE) / 5.511 (shellPasses) / 5.514 (shellType):
        // TEMA shell-and-tube heat exchanger rating.
        for (const std::string& name : temas.keys())
        {
            const Dictionary& d = temas.getDict(name);
            TemaExchanger c;
            const std::string shellType = d.getWordOr("shellType", "E");
            if (shellType == "E") c.shellType = TemaShellType::E;
            else if (shellType == "F") c.shellType = TemaShellType::F;
            else if (shellType == "G") c.shellType = TemaShellType::G;
            else if (shellType == "H") c.shellType = TemaShellType::H;
            else if (shellType == "J") c.shellType = TemaShellType::J;
            else
                cfFatal("pointElements: tema '" + name
                        + "' shellType must be E, F, G, H or J");
            c.tubeOuterDiameter = d.getScalar("tubeOuterDiameter");
            c.tubeInnerDiameter = d.getScalar("tubeInnerDiameter");
            c.tubeLength = d.getScalar("tubeLength");
            c.tubeCount = d.getScalar("tubeCount");
            c.tubePasses = d.getScalar("tubePasses");
            c.shellPasses = d.getScalarOr("shellPasses", 1.0);
            c.tubePitch = d.getScalar("tubePitch");
            c.layoutAngle = d.getScalar("layoutAngle");
            c.shellDiameter = d.getScalar("shellDiameter");
            c.baffleCount = d.getScalar("baffleCount");
            c.wallConductivity = d.getScalar("wallConductivity");
            c.foulingTube = d.getScalarOr("foulingTube", 0.0);
            c.foulingShell = d.getScalarOr("foulingShell", 0.0);
            c.tubeRoughness = d.getScalarOr("tubeRoughness", 0.0);
            c.shellMassRate = d.getScalar("shellMassRate");
            c.shellDensity = d.getScalar("shellDensity");
            c.shellCp = d.getScalar("shellCp");
            c.shellViscosity = d.getScalar("shellViscosity");
            c.shellConductivity = d.getScalar("shellConductivity");
            c.shellInletTemperature = d.getScalar("shellInletTemperature");
            c.tubeMassRate = d.getScalar("tubeMassRate");
            c.tubeDensity = d.getScalar("tubeDensity");
            c.tubeCp = d.getScalar("tubeCp");
            c.tubeViscosity = d.getScalar("tubeViscosity");
            c.tubeConductivity = d.getScalar("tubeConductivity");
            c.tubeInletTemperature = d.getScalar("tubeInletTemperature");
            const std::string hotSide = d.getWordOr("hotSide", "shell");
            if (hotSide == "shell") c.hotShell = true;
            else if (hotSide == "tube") c.hotShell = false;
            else
                cfFatal("pointElements: tema '" + name
                        + "' hotSide must be shell or tube");

            const TemaExchangerSolution s = temaExchangerSolve(c);
            log::info("tema ", name, " hot ", hotSide, " q ", num(s.duty),
                      " th1 ", num(s.hotInletTemperature), " th2 ",
                      num(s.hotOutletTemperature), " tc1 ",
                      num(s.coldInletTemperature), " tc2 ",
                      num(s.coldOutletTemperature), " sh1 ",
                      num(s.shellInletTemperature), " sh2 ",
                      num(s.shellOutletTemperature), " tb1 ",
                      num(s.tubeInletTemperature), " tb2 ",
                      num(s.tubeOutletTemperature), " Ch ",
                      num(s.capacityShell), " Ct ", num(s.capacityTube),
                      " Cmin ", num(s.capacityMin), " Cr ",
                      num(s.capacityRatio), " eps ", num(s.effectiveness),
                      " lmtd ", num(s.lmtd), " ft ", num(s.ft), " P ",
                      num(s.pFactor), " R ", num(s.rFactor), " u ",
                      num(s.overallU), " ua ", num(s.ua), " ao ",
                      num(s.area), " hs ", num(s.shellH), " ht ",
                      num(s.tubeH), " Res ", num(s.shellRe), " Ret ",
                      num(s.tubeRe), " Prs ", num(s.shellPr), " Prt ",
                      num(s.tubePr), " Nus ", num(s.shellNu), " Nut ",
                      num(s.tubeNu), " us ", num(s.shellVelocity), " ut ",
                      num(s.tubeVelocity), " gs ", num(s.shellMassFlux),
                      " gt ", num(s.tubeMassFlux), " dps ",
                      num(s.shellPressureDrop), " dpt ",
                      num(s.tubePressureDrop), " de ",
                      num(s.shellEquivalentDiameter), " as ",
                      num(s.shellCrossArea), " b ", num(s.baffleSpacing),
                      " fs ", num(s.shellFriction), " fric ",
                      num(s.tubeFriction), " ns ", num(s.shellPasses),
                      " fts ", num(s.ftSingle), " Ps ",
                      num(s.perShellP), " fss ", num(s.perShellFt),
                      " st ", shellType, " nstr ", num(s.shellStreams),
                      " afac ", num(s.shellAreaFactor), " lfac ",
                      num(s.shellLengthFactor), " psh ",
                      num(s.shellPassesPerShell));
        }

        // 5.512 (FIREDHEAT): fired-heater combustion and tube wall temperature.
        for (const std::string& name : firedHeaters.keys())
        {
            const Dictionary& d = firedHeaters.getDict(name);
            for (const std::string& key : d.keys())
                if (key != "carbon" && key != "hydrogen" && key != "sulfur"
                    && key != "oxygen" && key != "nitrogen" && key != "lhv"
                    && key != "excessAir" && key != "fuelRate"
                    && key != "airTemperature" && key != "stackTemperature"
                    && key != "radiationLoss" && key != "tubeOuterDiameter"
                    && key != "tubeInnerDiameter" && key != "tubeLength"
                    && key != "tubeCount" && key != "wallConductivity"
                    && key != "tubeRoughness" && key != "processMassRate"
                    && key != "processDensity" && key != "processCp"
                    && key != "processViscosity"
                    && key != "processConductivity"
                    && key != "processBulkTemperature")
                    cfFatal("pointElements: firedHeater '" + name
                            + "' has an unknown entry '" + key + "'");
            FiredHeater c;
            c.carbon = d.getScalar("carbon");
            c.hydrogen = d.getScalar("hydrogen");
            c.sulfur = d.getScalar("sulfur");
            c.oxygen = d.getScalar("oxygen");
            c.nitrogen = d.getScalar("nitrogen");
            c.lhv = d.getScalar("lhv");
            c.excessAir = d.getScalar("excessAir");
            c.fuelRate = d.getScalar("fuelRate");
            c.airTemperature = d.getScalarOr("airTemperature", 298.15);
            c.stackTemperature = d.getScalar("stackTemperature");
            c.radiationLoss = d.getScalarOr("radiationLoss", 0.02);
            c.tubeOuterDiameter = d.getScalar("tubeOuterDiameter");
            c.tubeInnerDiameter = d.getScalar("tubeInnerDiameter");
            c.tubeLength = d.getScalar("tubeLength");
            c.tubeCount = d.getScalar("tubeCount");
            c.wallConductivity = d.getScalar("wallConductivity");
            c.tubeRoughness = d.getScalarOr("tubeRoughness", 0.0);
            c.processMassRate = d.getScalar("processMassRate");
            c.processDensity = d.getScalar("processDensity");
            c.processCp = d.getScalar("processCp");
            c.processViscosity = d.getScalar("processViscosity");
            c.processConductivity = d.getScalar("processConductivity");
            c.processBulkTemperature = d.getScalar("processBulkTemperature");

            const FiredHeaterSolution s = firedHeaterSolve(c);
            log::info("firedHeater ", name,
                      " qin ", num(s.heatInput),
                      " qabs ", num(s.heatAbsorbed),
                      " eff ", num(s.efficiency),
                      " stackLoss ", num(s.stackLoss),
                      " airCredit ", num(s.airCredit),
                      " radLoss ", num(s.radiationLossFraction),
                      " stoichAir ", num(s.stoichiometricAir),
                      " actualAir ", num(s.actualAir),
                      " o2Stoich ", num(s.stoichiometricO2),
                      " o2Excess ", num(s.excessO2),
                      " nCO2 ", num(s.co2),
                      " nH2O ", num(s.h2o),
                      " nSO2 ", num(s.so2),
                      " nO2 ", num(s.o2),
                      " nN2 ", num(s.n2),
                      " wet ", num(s.wetFlueGas),
                      " dry ", num(s.dryFlueGas),
                      " yCO2 ", num(s.yCO2Dry),
                      " yO2 ", num(s.yO2Dry),
                      " ySO2 ", num(s.ySO2Dry),
                      " tad ", num(s.adiabaticFlameTemperature),
                      " tStack ", num(s.stackTemperature),
                      " airT ", num(s.airTemperature),
                      " flux ", num(s.heatFlux),
                      " ao ", num(s.area),
                      " at ", num(s.flowArea),
                      " g ", num(s.massFlux),
                      " u ", num(s.velocity),
                      " re ", num(s.reynolds),
                      " pr ", num(s.prandtl),
                      " fric ", num(s.friction),
                      " nu ", num(s.nusselt),
                      " hIn ", num(s.insideH),
                      " filmDrop ", num(s.filmDrop),
                      " wallDrop ", num(s.wallDrop),
                      " twi ", num(s.wallInnerTemperature),
                      " two ", num(s.wallOuterTemperature));
        }

        // 5.509 (DCLARPS): Arps decline-curve production forecast.
        for (const std::string& name : declines.keys())
        {
            const Dictionary& d = declines.getDict(name);
            for (const std::string& key : d.keys())
                if (key != "qi" && key != "b" && key != "di" && key != "de"
                    && key != "period" && key != "dmin" && key != "qLimit"
                    && key != "times")
                    cfFatal("pointElements: decline '" + name
                            + "' has an unknown entry '" + key + "'");
            ArpsForecast f;
            f.qi = d.getScalar("qi");
            f.b = d.getScalar("b");
            if (d.has("di"))
            {
                f.hasDi = true;
                f.di = d.getScalar("di");
            }
            if (d.has("de"))
            {
                f.hasDe = true;
                f.de = d.getScalar("de");
            }
            f.period = d.getScalarOr("period", 0.0);
            if (d.has("dmin"))
            {
                f.hasDmin = true;
                f.dmin = d.getScalar("dmin");
            }
            if (d.has("qLimit"))
            {
                f.hasLimit = true;
                f.qLimit = d.getScalar("qLimit");
            }
            if (d.has("times")) f.times = d.getScalarList("times");

            const ArpsDeclineSolution s = arpsDeclineSolve(f);
            log::info("decline ", name, " type ", s.type, " qi ", num(s.qi),
                      " b ", num(s.b), " di ", num(s.di), " de ", num(s.de),
                      " period ", num(s.period), " dmin ", num(s.dmin),
                      " qLimit ", num(s.qLimit), " eff ",
                      num(s.initialEffective), " terminal ",
                      s.terminalActive ? 1 : 0, " tSwitch ", num(s.tSwitch),
                      " qSwitch ", num(s.qSwitch), " npSwitch ",
                      num(s.npSwitch), " finite ",
                      s.ultimateFinite ? 1 : 0, " ultimate ",
                      num(s.ultimate), " limit ", s.limitOn ? 1 : 0,
                      " tLimit ", num(s.tLimit), " npLimit ",
                      num(s.npLimit));
            for (const ArpsForecastPoint& p : s.points)
                log::info("declinePoint ", name, " t ", num(p.t), " q ",
                          num(p.rate), " np ", num(p.cumulative), " d ",
                          num(p.decline));
        }

        // 5.510 (DRPSET): droplet free-settling velocity and gravity separation.
        for (const std::string& name : dropSet.keys())
        {
            const Dictionary& d = dropSet.getDict(name);
            for (const std::string& key : d.keys())
                if (key != "gasDensity" && key != "gasViscosity"
                    && key != "liquidDensity" && key != "gravity"
                    && key != "droplets" && key != "separation")
                    cfFatal("pointElements: dropletSettling '" + name
                            + "' has an unknown entry '" + key + "'");
            DropletSettlingCase c;
            c.gasDensity = d.getScalar("gasDensity");
            c.gasViscosity = d.getScalar("gasViscosity");
            c.liquidDensity = d.getScalar("liquidDensity");
            c.gravity = d.getScalarOr("gravity", 9.80665);
            c.diameters = d.getScalarList("droplets");
            if (d.has("separation"))
            {
                const Dictionary& sd = d.getDict("separation");
                for (const std::string& key : sd.keys())
                    if (key != "gasRate" && key != "gasArea"
                        && key != "effectiveLength" && key != "gasHeight"
                        && key != "fractions")
                        cfFatal("pointElements: dropletSettling '" + name
                                + "' separation has an unknown entry '"
                                + key + "'");
                c.separationOn = true;
                c.gasRate = sd.getScalar("gasRate");
                c.gasArea = sd.getScalar("gasArea");
                c.effectiveLength = sd.getScalar("effectiveLength");
                c.gasHeight = sd.getScalar("gasHeight");
                if (sd.has("fractions"))
                    c.fractions = sd.getScalarList("fractions");
            }
            const DropletSettlingSolution s = dropletSettlingSolve(c);
            log::info("dropletSettling ", name, " gravity ", num(c.gravity),
                      " separation ", s.separationOn ? 1 : 0, " uGas ",
                      num(s.gasVelocity), " tRes ", num(s.residenceTime),
                      " uSet ", num(s.requiredVelocity), " dCut ",
                      num(s.cutDiameter), " overall ",
                      num(s.overallEfficiency));
            for (const DropletSettlingPoint& p : s.points)
                log::info("dropletSettlingPoint ", name, " d ",
                          num(p.diameter), " u ", num(p.velocity), " re ",
                          num(p.reynolds), " cd ", num(p.drag), " stokes ",
                          num(p.stokes), " ratio ", num(p.ratio), " eta ",
                          num(p.efficiency));
        }

        // 5.513 (DEMISTER): wire-mesh demister pad pressure drop and capture.
        for (const std::string& name : demisters.keys())
        {
            const Dictionary& d = demisters.getDict(name);
            for (const std::string& key : d.keys())
                if (key != "gasRate" && key != "gasArea"
                    && key != "gasDensity" && key != "gasViscosity"
                    && key != "liquidDensity" && key != "padThickness"
                    && key != "wireDiameter" && key != "voidage"
                    && key != "frictionLaw" && key != "droplets"
                    && key != "fractions")
                    cfFatal("pointElements: demister '" + name
                            + "' has an unknown entry '" + key + "'");
            DemisterPad c;
            c.gasRate = d.getScalar("gasRate");
            c.gasArea = d.getScalar("gasArea");
            c.gasDensity = d.getScalar("gasDensity");
            c.gasViscosity = d.getScalar("gasViscosity");
            c.liquidDensity = d.getScalar("liquidDensity");
            c.padThickness = d.getScalar("padThickness");
            c.wireDiameter = d.getScalar("wireDiameter");
            c.voidage = d.getScalar("voidage");
            c.frictionLaw = d.getWordOr("frictionLaw", "correlation");
            c.diameters = d.getScalarList("droplets");
            c.fractions = d.getScalarList("fractions");
            const DemisterSolution s = demisterSolve(c);
            log::info("demister ", name, " law ", s.frictionLaw, " uGas ",
                      num(s.gasVelocity), " rew ", num(s.wireReynolds),
                      " fric ", num(s.frictionFactor), " dP ",
                      num(s.pressureDrop), " alpha ",
                      num(s.solidFraction), " sweep ", num(s.sweep),
                      " overall ", num(s.overallEfficiency));
            for (const DemisterPoint& pt : s.points)
                log::info("demisterPoint ", name, " d ", num(pt.diameter),
                          " psi ", num(pt.stokes), " etaI ", num(pt.target),
                          " eta ", num(pt.efficiency));
        }

        // 5.529 (GPACK): gravel-pack completion hydraulics (Ergun packed bed
        // over a linear section or a radial gravel-filled annulus).
        for (const std::string& name : gravelPacks.keys())
        {
            const Dictionary& d = gravelPacks.getDict(name);
            for (const std::string& key : d.keys())
                if (key != "geometry" && key != "particleDiameter"
                    && key != "voidage" && key != "viscosity"
                    && key != "density" && key != "rate"
                    && key != "innerRadius" && key != "outerRadius"
                    && key != "height" && key != "length" && key != "area")
                    cfFatal("pointElements: gravelPack '" + name
                            + "' has an unknown entry '" + key + "'");
            GravelPack c;
            c.geometry = d.getWordOr("geometry", "radial");
            c.particleDiameter = d.getScalar("particleDiameter");
            c.voidage = d.getScalar("voidage");
            c.viscosity = d.getScalar("viscosity");
            c.density = d.getScalar("density");
            c.rate = d.getScalar("rate");
            c.innerRadius = d.getScalarOr("innerRadius", 0.0);
            c.outerRadius = d.getScalarOr("outerRadius", 0.0);
            c.height = d.getScalarOr("height", 0.0);
            c.length = d.getScalarOr("length", 0.0);
            c.area = d.getScalarOr("area", 0.0);
            const GravelPackSolution s = gravelPackSolve(c);
            log::info("gravelPack ", name, " geom ", s.geometry,
                      " kKC ", num(s.kKozeny), " kErgun ", num(s.kErgun),
                      " beta ", num(s.beta), " v ", num(s.velocity),
                      " re ", num(s.reynolds), " dpVisc ", num(s.dpVisc),
                      " dpInert ", num(s.dpInert), " dp ", num(s.dp));
        }

        log::info("point elements solved");
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("1d-point-elements: ", e.what());
        return 1;
    }
}
