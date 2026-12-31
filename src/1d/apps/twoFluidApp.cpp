#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/1d/TwoFluid.h"
#include "cf/1d/TwoFluidResultJson.h"
#include "cf/1d/GasLiftValve.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

// 5.272-5.277: the new flow-assurance columns print their full double
// precision, so an independent checker can re-derive the declared closed
// forms at 1e-12 without the 12-digit report rounding setting the floor.
// Existing columns keep num() verbatim (the standing byte-identity suites).
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

// G1: the per-cell composition columns - " comp <beta>" (PR flash vapour
// fraction diagnostic) plus the transported mole fractions " z0 ... zN-1"
// (empty string when no composition{} feed was declared)
std::string compositionReport(const TwoFluidPipe& s, int i)
{
    if (!s.compositionOn()) return std::string();
    std::string out = " comp " + num(s.cellVaporFraction()[i]);
    // 5.458 (C1): the three-phase partition of this cell, appended ONLY when
    // composition{ threePhase true; } was declared - an undeclared case keeps the
    // exact historic column list. bO/bW are the hydrocarbon and aqueous liquid mole
    // fractions (comp = the vapour one), wV/wO/wA the water component's mole
    // fraction in each of the three phases, bcl the cell's own component-balance
    // residual, so the closure is checkable from the report alone.
    if (s.compositionThreePhase())
    {
        const TwoFluidPipe::CellPhaseWater pw = s.cellPhaseWater(i);
        out += " bO " + num17(pw.betaO) + " bW " + num17(pw.betaW)
             + " wV " + num17(pw.wV) + " wO " + num17(pw.wO)
             + " wA " + num17(pw.wW) + " bcl " + num17(pw.balance);
    }
    const int nc = s.compositionCount();
    for (int k = 0; k < nc; ++k)
        out += " z" + std::to_string(k) + " " + num(s.cellComposition(k)[i]);
    // 5.483 (REALEOS): the transient real-gas state the closure prices - the
    // actual gas mass density rhoG, the liquid density the holdup inertia and
    // the exchange read, and the gas-phase mole fractions of the last flash.
    // Appended only when composition{ eos pengRobinson; } is declared, so the
    // default column list is untouched.
    if (s.compositionRealGas())
    {
        const TwoFluidPipe::CellRealGasState rg = s.cellRealGasState(i);
        out += " rG " + num17(rg.rhoG) + " rL " + num17(rg.rhoL);
        for (int k = 0; k < nc; ++k)
            out += " y" + std::to_string(k) + " "
                 + num17(s.cellGasComposition(k)[i]);
    }
    // 5.550 (GASCOMP): the independently transported gas-phase component
    // MASS fractions, appended only when composition{ gasComposition true; }
    // was declared (the EOS y above then carries their mole conversion).
    if (s.compositionGasPhaseOn())
    {
        for (int k = 0; k < nc; ++k)
            out += " gY" + std::to_string(k) + " "
                 + num17(s.cellGasMassComposition(k)[i]);
    }
    return out;
}

// G1: the declaration line naming the feed components and their z0
std::string compositionDecl(const TwoFluidCase& c)
{
    std::string line = "twoFluid composition: "
                     + std::to_string(c.compositionNames.size())
                     + " components";
    for (std::size_t k = 0; k < c.compositionNames.size(); ++k)
        line += " " + c.compositionNames[k] + " " + num(c.compositionZ0[k]);
    if (c.compositionRealGas) line += " eos pengRobinson";
    // 5.517 (EOSCPL): the suffix appears only when the coupled loop is declared
    if (c.compositionCoupledFlash) line += " coupledFlash";
    // 5.550 (GASCOMP): the suffix appears only when the tracer is declared
    if (c.compositionGasPhase) line += " gasComposition";
    // 5.516 (FLUIDZONE): the suffix appears only when zones are declared
    if (!c.compositionZones.empty())
        line += " zones " + std::to_string(c.compositionZones.size());
    return line;
}

// 5.516 (FLUIDZONE): one declaration line per initial fluid zone, carrying
// the metric range and the normalised fractions it starts the covered
// sections with. Emits nothing when no zones were declared.
void logCompositionZones(const TwoFluidCase& c)
{
    for (const TwoFluidZone& zn : c.compositionZones)
    {
        std::string line = "twoFluid composition zone " + zn.name
                         + " from " + num(zn.from) + " to " + num(zn.to);
        for (std::size_t k = 0; k < c.compositionNames.size()
                                 && k < zn.z.size(); ++k)
            line += " " + c.compositionNames[k] + " " + num(zn.z[k]);
        log::info(line);
    }
}

// 5.549 (TFLZONE): one declaration line per transient fluid zone loaded from
// a PVT dictionary, naming the metric range, the declared file, the
// coupled/lagged flash route (or "inherit") and the normalised fractions it
// seeds the covered sections with. Emits nothing when no fluidZones{} block
// was declared, so standing headers stay byte-identical.
void logFluidZones(const TwoFluidCase& c)
{
    for (const TwoFluidFluidZone& zn : c.fluidZones)
    {
        std::string line = "twoFluid fluidZone " + zn.name
                         + " from " + num(zn.from) + " to " + num(zn.to)
                         + " file " + zn.file + " coupledFlash ";
        line += zn.coupledFlash < 0 ? "inherit"
              : (zn.coupledFlash == 1 ? "true" : "false");
        for (std::size_t k = 0; k < c.compositionNames.size()
                                 && k < zn.z.size(); ++k)
            line += " " + c.compositionNames[k] + " " + num(zn.z[k]);
        // 5.552 (ZONEPVT): the suffix appears only when the zone file carries
        // a two-phase tabulated PVT table, so existing headers are unchanged
        if (zn.tabulated) line += " tabulated true";
        log::info(line);
    }
}

// 5.518 (BLACKOIL): the black-oil cell columns: the correlation state the
// closure prices at the cell's own (T, p) - Bo, solution GOR, liquid density,
// gas density and the live-oil/gas viscosities. Empty unless blackOil{} is
// declared, so every existing report stays byte-identical.
std::string blackOilReport(const TwoFluidPipe& s, int i)
{
    if (!s.blackOilOn()) return std::string();
    const TwoFluidPipe::CellBlackOilState b = s.cellBlackOilState(i);
    return " bo " + num17(b.bo) + " rs " + num17(b.rs) + " rL "
         + num17(b.rhoL) + " rG " + num17(b.rhoG) + " muL " + num17(b.muL)
         + " muG " + num17(b.muGas);
}

// 5.518 (BLACKOIL): the declaration line naming the stream properties and the
// optional solution-gas relaxation time. Emits nothing when not declared.
void logBlackOil(const TwoFluidCase& c)
{
    if (!c.blackOilOn) return;
    std::string line = "twoFluid blackOil: gasGravity "
                     + num(c.blackOilFluid.gasGravity) + " oilDensityStd "
                     + num(c.blackOilFluid.oilDensityStd) + " gorStd "
                     + num(c.blackOilFluid.gorStd) + " waterCut "
                     + num(c.blackOilFluid.waterCut) + " waterDensity "
                     + num(c.blackOilFluid.waterDensity) + " waterViscosity "
                     + num(c.blackOilFluid.waterViscosity) + " surfaceTension "
                     + num(c.blackOilFluid.surfaceTension);
    if (c.blackOilRelaxation > 0.0)
        line += " relaxation " + num(c.blackOilRelaxation);
    if (c.blackOilViscosityFeedback)
        line += " viscosityFeedback true";
    log::info(line);
}

// 5.519 (DISTFEED): one declaration line per distributed feed source, naming
// its metric window, both total rates, the injected water cut and (when
// composition{} is declared) the injected mole fractions. Emits nothing when
// no source was declared, so standing headers stay byte-identical.
void logDistFeed(const TwoFluidCase& c)
{
    for (const TwoFluidDistFeed& fd : c.distFeeds)
    {
        std::string line = "twoFluid feed " + fd.name
                         + " from " + num(fd.from) + " to " + num(fd.to)
                         + " liquidRate " + num(fd.liquidRate)
                         + " gasRate " + num(fd.gasRate)
                         + " waterFraction " + num(fd.waterFraction);
        for (std::size_t k = 0; k < c.compositionNames.size()
                                 && k < fd.z.size(); ++k)
            line += " " + c.compositionNames[k] + " " + num(fd.z[k]);
        log::info(line);
    }
}

// 5.733 (TFJSON): a gated cell column -- JSON null when the readout vector is
// absent (the family was not declared), never a made-up zero.
resultjson::TransientCell optNumCell(const std::vector<double>& v, int i)
{
    return (i >= 0 && i < static_cast<int>(v.size()))
               ? resultjson::tNum(v[i]) : resultjson::tNull();
}

resultjson::TransientCell optIntCell(const std::vector<int>& v, int i)
{
    return (i >= 0 && i < static_cast<int>(v.size()))
               ? resultjson::tNum(static_cast<double>(v[i]))
               : resultjson::tNull();
}

// 5.733 (TFJSON): append the cell line's `comp ...` block cells (the same
// compositionReport() fields in the same order) to a row.
void appendCompositionCells(std::vector<resultjson::TransientCell>& row,
                            const TwoFluidPipe& s, int i)
{
    using namespace resultjson;
    row.push_back(tNum(s.cellVaporFraction()[i]));
    if (s.compositionThreePhase())
    {
        const TwoFluidPipe::CellPhaseWater pw = s.cellPhaseWater(i);
        row.push_back(tNum(pw.betaO));
        row.push_back(tNum(pw.betaW));
        row.push_back(tNum(pw.wV));
        row.push_back(tNum(pw.wO));
        row.push_back(tNum(pw.wW));
        row.push_back(tNum(pw.balance));
    }
    const int nc = s.compositionCount();
    for (int k = 0; k < nc; ++k)
        row.push_back(tNum(s.cellComposition(k)[i]));
    if (s.compositionRealGas())
    {
        const TwoFluidPipe::CellRealGasState rg = s.cellRealGasState(i);
        row.push_back(tNum(rg.rhoG));
        row.push_back(tNum(rg.rhoL));
        for (int k = 0; k < nc; ++k)
            row.push_back(tNum(s.cellGasComposition(k)[i]));
    }
    if (s.compositionGasPhaseOn())
        for (int k = 0; k < nc; ++k)
            row.push_back(tNum(s.cellGasMassComposition(k)[i]));
}

// 5.733 (TFJSON): append the cell line's `bo ...` block cells (the same
// blackOilReport() fields in the same order) to a row.
void appendBlackOilCells(std::vector<resultjson::TransientCell>& row,
                         const TwoFluidPipe& s, int i)
{
    using namespace resultjson;
    const TwoFluidPipe::CellBlackOilState b = s.cellBlackOilState(i);
    row.push_back(tNum(b.bo));
    row.push_back(tNum(b.rs));
    row.push_back(tNum(b.rhoL));
    row.push_back(tNum(b.rhoG));
    row.push_back(tNum(b.muL));
    row.push_back(tNum(b.muGas));
}

// 5.733 (TFJSON): declare the two-fluid result document schema. Shared by
// both branches: `network` selects the always-present core series (the
// network report has junction/pipe/pnode/pcell, the serial report
// node/cell); every optional family is declared too -- the writer omits an
// empty optional table, so the document carries exactly the families the
// case reported. Column keys mirror the printed token names (the serial cell
// slip column printed `s` is keyed `slip`); every cell is read from the same
// readout accessor the line is printed from.
void declareTwoFluidDoc(resultjson::TwoFluidResultDoc& doc, bool network,
                        const TwoFluidCase& c, bool tabulatedPvt,
                        int pipes, int sections, int junctions,
                        double dt, double endTime, int reportEvery,
                        bool adaptive)
{
    using namespace resultjson;
    doc.meta.mode = network ? "network" : "serial";
    doc.meta.pipes = pipes;
    doc.meta.sections = sections;
    doc.meta.junctions = junctions;
    doc.meta.dt = dt;
    doc.meta.endTime = endTime;
    doc.meta.reportEvery = reportEvery > 0 ? reportEvery : 1;
    doc.meta.adaptive = adaptive;

    const auto series = [&](const char* name, bool always,
                            const std::vector<TransientColumn>& cols)
    { doc.declare(name, always, false, cols); };
    const auto events = [&](const char* name,
                            const std::vector<TransientColumn>& cols)
    { doc.declare(name, false, true, cols); };

    series("frames", true,
        { tCol("t", "time", "s"),
          tCol("vm", "mixtureVelocity", "m/s"),
          tCol("dp", "pressureDrop", "Pa") });

    if (network)
    {
        series("junction", true,
            { tCol("t", "time", "s"), tCol("junction", "junction", ""),
              tCol("p", "pressure", "Pa"),
              tCol("net", "netFlowRate", "m3/s") });
        series("pipe", true,
            { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
              tCol("vm", "mixtureVelocity", "m/s"),
              tCol("dp", "pressureDrop", "Pa") });
        series("pnode", true,
            { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
              tCol("index", "nodeIndex", ""), tCol("p", "pressure", "Pa") });
        series("pcell", true,
            { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
              tCol("cell", "section", ""),
              tCol("alpha", "liquidFraction", ""),
              tCol("water", "waterCut", ""),
              tCol("vsl", "superficialLiquidVelocity", "m/s"),
              tCol("vsg", "superficialGasVelocity", "m/s"),
              tCol("T", "temperature", "K"),
              tCol("htc", "heatTransferCoefficient", "W/(m2 K)"),
              tCol("p", "pressure", "Pa"),
              tCol("h", "hydrateFraction", ""),
              tCol("wax", "waxFraction", ""),
              tCol("waxSat", "waxSaturation", ""),
              tCol("dEff", "effectiveDiameter", "m"),
              tCol("asph", "asphalteneFraction", ""),
              tCol("scale", "scaleFraction", ""),
              tCol("scaleSI", "scaleSaturationIndex", ""),
              tCol("scaleRate", "scaleRate", ""),
              tCol("entr", "entrainedFraction", ""),
              tCol("inh", "inhibitorFraction", ""),
              tCol("Teq", "equilibriumTemperature", "K"),
              tCol("dTsub", "subcooling", "K") });
    }
    else
    {
        series("node", true,
            { tCol("t", "time", "s"), tCol("node", "node", ""),
              tCol("p", "pressure", "Pa") });
        series("cell", true,
            { tCol("t", "time", "s"), tCol("cell", "section", ""),
              tCol("alpha", "liquidFraction", ""),
              tCol("water", "waterCut", ""),
              tCol("vsl", "superficialLiquidVelocity", "m/s"),
              tCol("vsg", "superficialGasVelocity", "m/s"),
              tCol("T", "temperature", "K"),
              tCol("htc", "heatTransferCoefficient", "W/(m2 K)"),
              tCol("slip", "slipVelocity", "m/s"),
              tCol("zone", "slugZone", ""),
              tCol("pA", "acousticPressure", "Pa"),
              tCol("pT", "totalPressure", "Pa"),
              tCol("rhoA", "acousticDensity", "kg/m3"),
              tCol("aA", "acousticSpeed", "m/s"),
              tCol("p", "pressure", "Pa"),
              tCol("h", "hydrateFraction", ""),
              tCol("wax", "waxFraction", ""),
              tCol("waxSat", "waxSaturation", ""),
              tCol("frz", "freezeoutFraction", ""),
              tCol("frzSat", "freezeoutSaturation", ""),
              tCol("frzSup", "freezeoutSupersaturation", ""),
              tCol("dEff", "effectiveDiameter", "m"),
              tCol("blk", "blockageThickness", "m"),
              tCol("phi", "plugOcclusion", ""),
              tCol("asph", "asphalteneFraction", ""),
              tCol("scale", "scaleFraction", ""),
              tCol("scaleSI", "scaleSaturationIndex", ""),
              tCol("scaleRate", "scaleRate", ""),
              tCol("entr", "entrainedFraction", ""),
              tCol("inh", "inhibitorFraction", ""),
              tCol("Teq", "equilibriumTemperature", "K"),
              tCol("dTsub", "subcooling", "K"),
              tCol("muEff", "effectiveViscosity", "Pa s"),
              tCol("tauY", "yieldStress", "Pa"),
              tCol("tauE", "elasticStress", "Pa"),
              tCol("solid", "solidsFraction", ""),
              tCol("sand", "sandFraction", ""),
              tCol("bed", "bedFraction", ""),
              tCol("wallT", "wallTemperature", "K"),
              tCol("uG", "gasVelocity", "m/s"),
              tCol("uL", "liquidVelocity", "m/s"),
              tCol("kdtsub", "kineticSubcooling", "K"),
              tCol("hdep", "hydrateDepositThickness", "m"),
              tCol("wdep", "waxDepositThickness", "m"),
              tCol("wdrv", "waxDepositDrive", ""),
              tCol("wT", "waxDepositTemperature", "K"),
              tCol("sdep", "scaleDepositThickness", "m"),
              tCol("somg", "scaleOmega", ""),
              tCol("sp", "scalePressure", "Pa"),
              tCol("vcrit", "sandCriticalVelocity", "m/s"),
              tCol("wA", "waterHoldup", ""),
              tCol("vW", "waterVelocity", "m/s"),
              tCol("vO", "oilVelocity", "m/s"),
              tCol("wS", "waterSlip", "m/s"),
              tCol("vwm", "waterMomentumVelocity", "m/s"),
              tCol("wdp", "waterMomentumGradient", "Pa/m"),
              tCol("wfw", "waterMomentumFriction", "Pa/m"),
              tCol("wvl", "waterMomentumLiquidVelocity", "m/s"),
              tCol("aO", "oilHoldup", ""),
              tCol("aW", "waterHoldup3", ""),
              tCol("aG", "gasHoldup", ""),
              tCol("susp", "sandSuspended", ""),
              tCol("sandbed", "sandBed", ""),
              tCol("aPh", "phaseLiquidFraction", ""),
              tCol("Tl", "liquidTemperature", "K"),
              tCol("Tg", "gasTemperature", "K"),
              tCol("Tm", "mixtureTemperature", "K"),
              tCol("qpc", "phaseWallHeat", "W/m"),
              tCol("gam", "phaseGain", "W/m") });
    }

    series("staticHold", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("hold", "staticHold", "") });

    // composition companion: the `comp` block with the gated three-phase /
    // real-gas / gas-composition blocks; z*/y*/gY* follow the component count
    if (c.compositionOn)
    {
        std::vector<TransientColumn> cols;
        cols.push_back(tCol("t", "time", "s"));
        if (network) cols.push_back(tCol("pipe", "pipe", ""));
        cols.push_back(tCol("cell", "section", ""));
        cols.push_back(tCol("comp", "vapourFraction", ""));
        if (c.compositionThreePhase)
        {
            cols.push_back(tCol("bO", "hydrocarbonLiquidFraction", ""));
            cols.push_back(tCol("bW", "aqueousLiquidFraction", ""));
            cols.push_back(tCol("wV", "waterInVapour", ""));
            cols.push_back(tCol("wO", "waterInOil", ""));
            cols.push_back(tCol("wA", "waterInAqueous", ""));
            cols.push_back(tCol("bcl", "componentBalance", ""));
        }
        const int nc = static_cast<int>(c.compositionNames.size());
        for (int k = 0; k < nc; ++k)
            cols.push_back(tCol("z" + std::to_string(k), "moleFraction", ""));
        if (c.compositionRealGas)
        {
            cols.push_back(tCol("rG", "gasDensity", "kg/m3"));
            cols.push_back(tCol("rL", "liquidDensity", "kg/m3"));
            for (int k = 0; k < nc; ++k)
                cols.push_back(tCol("y" + std::to_string(k),
                                    "gasMoleFraction", ""));
        }
        if (c.compositionGasPhase)
            for (int k = 0; k < nc; ++k)
                cols.push_back(tCol("gY" + std::to_string(k),
                                    "gasMassFraction", ""));
        series(network ? "pcellComposition" : "cellComposition", false, cols);
    }
    if (c.blackOilOn)
    {
        std::vector<TransientColumn> cols;
        cols.push_back(tCol("t", "time", "s"));
        if (network) cols.push_back(tCol("pipe", "pipe", ""));
        cols.push_back(tCol("cell", "section", ""));
        cols.push_back(tCol("bo", "oilFormationVolumeFactor", "rm3/sm3"));
        cols.push_back(tCol("rs", "solutionGasOilRatio", "sm3/sm3"));
        cols.push_back(tCol("rL", "liquidDensity", "kg/m3"));
        cols.push_back(tCol("rG", "gasDensity", "kg/m3"));
        cols.push_back(tCol("muL", "liquidViscosity", "Pa s"));
        cols.push_back(tCol("muG", "gasViscosity", "Pa s"));
        series(network ? "pcellBlackOil" : "cellBlackOil", false, cols);
    }
    if (!network && tabulatedPvt)
        series("cellTabPvt", false,
            { tCol("t", "time", "s"), tCol("cell", "section", ""),
              tCol("aPvt", "gasFraction", ""), tCol("mG", "gasMass", "kg"),
              tCol("pPvt", "pvtPressure", "Pa"),
              tCol("rGt", "tableGasDensity", "kg/m3"),
              tCol("rLt", "tableLiquidDensity", "kg/m3"),
              tCol("muLt", "tableLiquidViscosity", "Pa s"),
              tCol("muGt", "tableGasViscosity", "Pa s") });

    if (network) return;

    // ---- serial-only optional readout families ----------------------------
    series("waterMom", false,
        { tCol("t", "time", "s"), tCol("vmOld", "mixtureVelocityBefore", "m/s"),
          tCol("vmNew", "mixtureVelocityAfter", "m/s") });
    series("gasLift", false,
        { tCol("t", "time", "s"), tCol("cell", "injectionCell", ""),
          tCol("pt", "tubingPressure", "Pa"),
          tCol("pc", "casingPressure", "Pa"),
          tCol("pvo", "valveOpeningPressure", "Pa"),
          tCol("pvc", "valveClosingPressure", "Pa"),
          tCol("mdot", "injectionMassRate", "kg/s"),
          tCol("cum", "cumulativeMass", "kg"),
          tCol("open", "valveOpen", ""), tCol("choked", "choked", "") });
    series("plug", false,
        { tCol("t", "time", "s"), tCol("max", "maxOcclusion", ""),
          tCol("mean", "meanOcclusion", ""), tCol("tau", "maxWallShear", "Pa"),
          tCol("budget", "hydrateBudget", "kg"),
          tCol("failing", "failingSections", "") });
    series("zoneTracking", false,
        { tCol("t", "time", "s"), tCol("mixMean", "mixMean", ""),
          tCol("mixMax", "mixMax", ""),
          tCol("liqInv", "liquidInventory", "m3"),
          tCol("gasInv", "gasInventory", "m3") });
    series("zoneTrackingZone", false,
        { tCol("t", "time", "s"), tCol("zone", "zone", ""),
          tCol("liq", "liquidVolume", "m3"), tCol("gas", "gasVolume", "m3"),
          tCol("front", "front", "m") });
    series("threePhase", false,
        { tCol("t", "time", "s"), tCol("aqueous", "aqueousFraction", ""),
          tCol("max", "maxAqueousFraction", ""),
          tCol("waterMax", "maxWaterFraction", ""),
          tCol("balance", "componentBalance", "") });
    series("plugTravel", false,
        { tCol("t", "time", "s"), tCol("count", "lumpCount", ""),
          tCol("moving", "movingLumps", "") });
    series("plugLump", false,
        { tCol("t", "time", "s"), tCol("lump", "lump", ""),
          tCol("front", "front", "m"), tCol("vol", "volume", "m3"),
          tCol("dp", "pressureDrop", "Pa"),
          tCol("mob", "mobilizingDrop", "Pa"),
          tCol("mobile", "mobile", ""), tCol("u", "velocity", "m/s"),
          tCol("g", "gatheredVolume", "m3"), tCol("d", "dissolvedVolume", "m3"),
          tCol("gsum", "gatheredSum", "m3"), tCol("dsum", "dissolvedSum", "m3"),
          tCol("from", "fromCell", "") });
    series("stratified", false,
        { tCol("t", "time", "s"), tCol("live", "liveSections", ""),
          tCol("sections", "sections", ""), tCol("us", "maxSlip", "m/s"),
          tCol("dpdz", "meanGradient", "Pa/m") });
    series("htcMap", false,
        { tCol("t", "time", "s"), tCol("cell", "section", ""),
          tCol("regime", "regime", ""), tCol("pattern", "pattern", "") });
    series("satFlash", false,
        { tCol("t", "time", "s"), tCol("cell", "section", ""),
          tCol("bubble", "bubbleTemperature", "K"),
          tCol("dew", "dewTemperature", "K") });
    series("fcp", false,
        { tCol("t", "time", "s"), tCol("cell", "section", ""),
          tCol("alpha", "liquidFraction", ""), tCol("m", "gasMass", "kg"),
          tCol("T", "temperature", "K"), tCol("uG", "gasVelocity", "m/s"),
          tCol("uL", "liquidVelocity", "m/s") });
    series("aunode", false,
        { tCol("t", "time", "s"), tCol("face", "face", ""),
          tCol("u", "acousticVelocity", "m/s") });
    series("face", false,
        { tCol("t", "time", "s"), tCol("face", "face", ""),
          tCol("F", "liquidVolumeFlux", "m3/s"),
          tCol("G", "gasVolumeFlux", "m3/s") });
    series("fcpface", false,
        { tCol("t", "time", "s"), tCol("face", "face", ""),
          tCol("F", "liquidVolumeFlux", "m3/s"),
          tCol("G", "gasVolumeFlux", "m3/s"),
          tCol("vm", "mixtureVelocity", "m/s") });
    series("face3", false,
        { tCol("t", "time", "s"), tCol("face", "face", ""),
          tCol("Fo", "oilVolumeFlux", "m3/s"),
          tCol("Fw", "waterVolumeFlux", "m3/s"),
          tCol("Fg", "gasVolumeFlux", "m3/s"),
          tCol("vm", "mixtureVelocity", "m/s") });
    series("sandclamp", false,
        { tCol("t", "time", "s"), tCol("vol", "clampedVolume", "m3") });
    series("titration", false,
        { tCol("t", "time", "s"), tCol("V", "titrantVolume", "m3"),
          tCol("w", "weight", "") });
    series("slugstat", false,
        { tCol("t", "time", "s"), tCol("count", "slugCount", ""),
          tCol("first", "firstPassage", "s"), tCol("last", "lastPassage", "s"),
          tCol("period", "period", "s"), tCol("length", "slugLength", "m"),
          tCol("freq", "frequency", "1/s") });
    series("sandprod", false,
        { tCol("t", "time", "s"), tCol("rate", "sandRate", "kg/s"),
          tCol("maxSeg", "maxSection", ""),
          tCol("cum", "cumulativeMass", "kg") });
    series("sandprodP", false,
        { tCol("t", "time", "s"), tCol("cell", "section", ""),
          tCol("p", "pressure", "Pa") });
    series("riskErosion", false,
        { tCol("t", "time", "s"), tCol("seg", "section", ""),
          tCol("vm", "mixtureVelocity", "m/s"),
          tCol("rhom", "mixtureDensity", "kg/m3"),
          tCol("velim", "erosionalLimit", "m/s"), tCol("ratio", "ratio", ""),
          tCol("over", "overLimitSections", ""),
          tCol("exceeded", "exceeded", "") });
    series("riskHydrate", false,
        { tCol("t", "time", "s"), tCol("seg", "section", ""),
          tCol("p", "pressure", "Pa"), tCol("T", "temperature", "K"),
          tCol("Teq", "equilibriumTemperature", "K"),
          tCol("dTsub", "subcooling", "K"), tCol("grade", "grade", "") });
    series("riskCorrosion", false,
        { tCol("t", "time", "s"), tCol("co2", "co2PartialPressure", "Pa"),
          tCol("h2s", "h2sPartialPressure", "Pa"), tCol("band", "band", ""),
          tCol("sour", "sourService", "") });
    series("slugCount", false,
        { tCol("t", "time", "s"), tCol("count", "slugCount", "") });
    series("slugbody", false,
        { tCol("t", "time", "s"), tCol("slug", "slug", ""),
          tCol("rear", "rear", "m"), tCol("front", "front", "m"),
          tCol("length", "length", "m"), tCol("inv", "inventory", "m") });
    series("slugtrackCount", false,
        { tCol("t", "time", "s"), tCol("count", "slugCount", "") });
    series("slugtrack", false,
        { tCol("t", "time", "s"), tCol("id", "slugId", ""),
          tCol("xR", "rear", "m"), tCol("xF", "front", "m"),
          tCol("L", "length", "m"), tCol("inv", "inventory", "m"),
          tCol("uF", "frontVelocity", "m/s"),
          tCol("uR", "rearVelocity", "m/s") });
    series("slugStats", false,
        { tCol("t", "time", "s"), tCol("gen", "generated", ""),
          tCol("merge", "merged", ""), tCol("out", "exited", ""),
          tCol("meanVolume", "meanSlugVolume", "m3"),
          tCol("meanLength", "meanSlugLength", "m"),
          tCol("freq", "slugFrequency", "1/s") });
    series("slugcap", false,
        { tCol("t", "time", "s"), tCol("id", "slugId", ""),
          tCol("xR", "rear", "m"), tCol("xF", "front", "m"),
          tCol("L", "length", "m"), tCol("inv", "inventory", "m"),
          tCol("holdup", "holdup", "m"), tCol("uF", "frontVelocity", "m/s"),
          tCol("uR", "rearVelocity", "m/s"), tCol("cap", "captured", "m3"),
          tCol("shed", "shed", "m3") });
    series("slugcapStats", false,
        { tCol("t", "time", "s"), tCol("live", "liveSlugs", ""),
          tCol("init", "initiated", ""), tCol("merge", "merged", ""),
          tCol("dissolve", "dissolved", ""), tCol("out", "exited", ""),
          tCol("meanLength", "meanLength", "m"),
          tCol("meanVolume", "meanVolume", "m3"),
          tCol("meanHoldup", "meanHoldup", "m"),
          tCol("meanSpeed", "meanSpeed", "m/s"),
          tCol("cap", "captured", "m3"), tCol("shed", "shed", "m3"),
          tCol("freq", "frequency", "1/s"),
          tCol("outVol", "outVolume", "m3") });
    series("purge", false,
        { tCol("t", "time", "s"), tCol("phase", "phase", ""),
          tCol("x_wave", "waveFront", "m"),
          tCol("u_wave", "waveVelocity", "m/s"),
          tCol("cap", "capPressure", "Pa"),
          tCol("pbase", "basePressure", "Pa"), tCol("head", "head", "m"),
          tCol("cycles", "cycles", ""), tCol("out", "outVolume", "m3") });
    series("pig", false,
        { tCol("t", "time", "s"), tCol("x", "position", "m"),
          tCol("v", "velocity", "m/s"),
          tCol("holdupFront", "holdupFront", "m"),
          tCol("outVol", "outVolume", "m3"), tCol("arrived", "arrived", "") });
    series("terrainCount", false,
        { tCol("t", "time", "s"), tCol("count", "dipCount", "") });
    series("terrainDip", false,
        { tCol("t", "time", "s"), tCol("dip", "dip", ""),
          tCol("s", "position", "m"), tCol("depth", "depth", "m"),
          tCol("len", "basinLength", "m"), tCol("inv", "inventory", "m3"),
          tCol("cap", "capacity", "m3"), tCol("fill", "fill", ""),
          tCol("head", "head", "m"), tCol("slugReady", "slugReady", "") });
    series("terrainDeposits", false,
        { tCol("t", "time", "s"), tCol("deposits", "deposits", "") });
    {
        std::vector<TransientColumn> cols;
        cols.push_back(tCol("t", "time", "s"));
        cols.push_back(tCol("slug", "slug", ""));
        cols.push_back(tCol("front", "front", "m"));
        cols.push_back(tCol("vol", "volume", "m3"));
        cols.push_back(tCol("from", "capturedFrom", "m"));
        if (c.terrainOn && c.terrain.dynamicUs)
        {
            cols.push_back(tCol("us", "velocity", "m/s"));
            cols.push_back(tCol("pcap", "capPressure", "Pa"));
            cols.push_back(tCol("cfront", "calcFront", "m"));
        }
        else if (c.terrainOn && c.terrain.migrate == 1)
        {
            cols.push_back(tCol("us", "velocity", "m/s"));
            cols.push_back(tCol("c0uM", "advective", "m/s"));
            cols.push_back(tCol("uj", "drift", "m/s"));
            cols.push_back(tCol("xv", "viscosityCorrection", ""));
            cols.push_back(tCol("cfront", "calcFront", "m"));
        }
        if (c.terrainOn && c.terrain.exchange)
        {
            cols.push_back(tCol("pick", "picked", ""));
            cols.push_back(tCol("dep", "deposited", ""));
            cols.push_back(tCol("af", "sweepAlpha", ""));
            cols.push_back(tCol("uf", "sweepVelocity", "m/s"));
            cols.push_back(tCol("psum", "pickSum", ""));
            cols.push_back(tCol("dsum", "depSum", ""));
        }
        cols.push_back(tCol("active", "active", ""));
        series("terrainSlug", false, cols);
    }
    series("thermal", false,
        { tCol("t", "time", "s"), tCol("qWall", "wallHeatRate", "W"),
          tCol("qInlet", "inletHeatRate", "W") });
    series("phaseThermal", false,
        { tCol("t", "time", "s"), tCol("qPhase", "phaseHeatRate", "W") });
    series("formation", false,
        { tCol("t", "time", "s"), tCol("qFar", "formationHeatRate", "W"),
          tCol("qIntake", "intakeRate", "W"),
          tCol("qStore", "storageRate", "W"),
          tCol("farRise", "farFieldRise", "K") });
    series("formationE1", false,
        { tCol("t", "time", "s"), tCol("e0p1", "E1(0.1)", ""),
          tCol("e1", "E1(1)", ""), tCol("e10", "E1(10)", ""),
          tCol("e50", "E1(50)", "") });
    series("form", false,
        { tCol("t", "time", "s"), tCol("cell", "section", ""),
          tCol("layer", "layer", ""), tCol("value", "profileValue", "") });

    events("slugtrackEvent",
        { tCol("t", "time", "s"), tCol("id", "slugId", ""),
          tCol("xR", "rear", "m"), tCol("xF", "front", "m"),
          tCol("L", "length", "m"), tCol("inv", "inventory", "m"),
          tCol("uF", "frontVelocity", "m/s"),
          tCol("uR", "rearVelocity", "m/s"), tCol("event", "event", ""),
          tCol("out", "outVolume", "m3"), tCol("duration", "duration", "s") });
    events("slugcapEvent",
        { tCol("t", "time", "s"), tCol("id", "slugId", ""),
          tCol("xR", "rear", "m"), tCol("xF", "front", "m"),
          tCol("L", "length", "m"), tCol("inv", "inventory", "m"),
          tCol("holdup", "holdup", "m"), tCol("uF", "frontVelocity", "m/s"),
          tCol("uR", "rearVelocity", "m/s"), tCol("cap", "captured", "m3"),
          tCol("shed", "shed", "m3"), tCol("event", "event", ""),
          tCol("out", "outVolume", "m3"), tCol("duration", "duration", "s") });
    events("purgeEvent",
        { tCol("t", "time", "s"), tCol("x_wave", "waveFront", "m"),
          tCol("head", "head", "m"), tCol("cap", "capPressure", "Pa"),
          tCol("phase", "phase", ""), tCol("cycle", "cycle", ""),
          tCol("out", "outVolume", "m3"), tCol("duration", "duration", "s"),
          tCol("period", "period", "s") });
    events("pigArrivals",
        { tCol("t", "time", "s"), tCol("x", "position", "m"),
          tCol("v", "velocity", "m/s"),
          tCol("holdupFront", "holdupFront", "m"),
          tCol("outVol", "outVolume", "m3") });
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-1d-twofluid <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);

        const Dictionary& timeDict = caseDict.getDict("time");
        const double dt = timeDict.getScalar("dt");
        const double endTime = timeDict.getScalar("endTime");
        const int reportEvery = static_cast<int>(
            timeDict.getScalarOr("reportEvery", 1.0));
        const int report = reportEvery > 0 ? reportEvery : 1;
        // 5.689: opt-in explicit Godunov CFL-adaptive step. cfl present =>
        // fixed dt is only the first step; subsequent steps are
        // clamp(cfl*dx_min/max|dF/dalpha|, dtMin, dtMax) from the committed
        // state and the last step is clipped to endTime. Absent cfl keeps
        // the historical fixed-step path byte-identical.
        const bool adaptive = timeDict.has("cfl");
        double cflTarget = 0.0, dtMin = 0.0, dtMax = dt;
        if (adaptive)
        {
            cflTarget = timeDict.getScalar("cfl");
            if (!(cflTarget > 0.0))
                cfFatal("twoFluid time: cfl must be positive");
            dtMin = timeDict.getScalarOr("dtMin", 0.0);
            dtMax = timeDict.getScalarOr("dtMax", dt);
            if (dtMin < 0.0 || !(dtMax > 0.0) || dtMin > dtMax)
                cfFatal("twoFluid time: require 0 <= dtMin <= dtMax with"
                        " dtMax > 0");
        }
        else if (timeDict.has("dtMin") || timeDict.has("dtMax"))
            cfFatal("twoFluid time: dtMin/dtMax need cfl to enable the"
                    " adaptive step");
        const int nSteps = static_cast<int>(std::round(endTime / dt));

        // 5.733 (TFJSON): `output { json <path>; }` writes the unified
        // two-fluid result document (TwoFluidResultJson.h) from the same
        // readout accessors the per-frame lines print from. File-only:
        // stdout stays byte-identical to a run without the block. Any other
        // key in the output block is refused loud rather than silently
        // ignored; rows are recorded during the march and the file is only
        // written when a path was declared.
        std::string jsonPath;
        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            for (const std::string& k : od.keys())
                if (k != "json")
                    cfFatal("twoFluid output: unknown key '" + k
                            + "' (supported: json)");
            jsonPath = od.getWordOr("json", "");
        }
        resultjson::TwoFluidResultDoc doc;

        if (caseDict.has("network"))
        {
            const TwoFluidNetworkCase nc = loadTwoFluidNetworkCase(caseDict);
            int sections = 0;
            for (const TwoFluidGeo& g : nc.pipes) sections += g.sections;
            log::info("twoFluid network: ", nc.pipes.size(), " pipes ",
                      sections, " sections, ", nc.junctions.size(),
                      " junctions, dt=", num(dt), " endTime=", num(endTime));
            // 5.75 (A5): same self-naming as the serial branch
            if (nc.perPipe.fluid.flowIndex > 0)
                log::info("twoFluid liquid rheology: flowIndex ",
                          num(nc.perPipe.fluid.flowIndex), " consistency ",
                          num(nc.perPipe.fluid.consistency));
            if (nc.perPipe.compositionOn)
            {
                log::info(compositionDecl(nc.perPipe)); // G1
                logCompositionZones(nc.perPipe);        // 5.516
                logFluidZones(nc.perPipe);              // 5.549
            }
            if (nc.perPipe.blackOilOn) logBlackOil(nc.perPipe); // 5.518

            declareTwoFluidDoc(doc, true, nc.perPipe, false,
                               static_cast<int>(nc.pipes.size()), sections,
                               static_cast<int>(nc.junctions.size()), dt,
                               endTime, report, adaptive);

            TwoFluidNetwork net(nc);
            // 5.736 (TFVALVE): per-pipe cursor over the valve phase-change
            // journal (each pipe journals its own transitions)
            std::map<std::string, std::size_t> valveCursor;
            auto emit = [&](const TwoFluidNetwork& n)
            {
                using namespace resultjson;
                const double tNow = n.time();
                ++doc.status.frames;
                log::info("t ", num(n.time()), " net");
                doc.addRow("frames", { tNum(tNow), tNull(), tNull() });
                for (const std::string& j : n.junctionNames())
                {
                    log::info("junction ", j, " p ",
                              num(n.junctionPressure(j)), " net ",
                              num(n.junctionNetRate(j)));
                    doc.addRow("junction",
                               { tNum(tNow), tText(j),
                                 tNum(n.junctionPressure(j)),
                                 tNum(n.junctionNetRate(j)) });
                }
                for (const std::string& pn : n.pipeNames())
                {
                    const TwoFluidPipe& s = n.pipe(pn);
                    log::info("pipe ", pn, " vm ", num(s.mixtureVelocity()),
                              " dp ", num(s.pressureDrop()));
                    doc.addRow("pipe",
                               { tNum(tNow), tText(pn),
                                 tNum(s.mixtureVelocity()),
                                 tNum(s.pressureDrop()) });
                    // 5.736 (TFVALVE): per-pipe valve readout + journal
                    // cursor (stdout-only; the network JSON frame carries
                    // no valve tables yet)
                    const auto vit = nc.valves.find(pn);
                    if (vit != nc.valves.end() && vit->second.on)
                    {
                        const double kv = s.valveKThis();
                        log::info("valveOut ", pn, " kv ", num(kv),
                                  " valvdp ",
                                  num(kv * s.mixtureDensity()
                                          * std::abs(s.mixtureVelocity())
                                          * s.mixtureVelocity() / 2.0));
                        for (std::size_t& vc = valveCursor[pn];
                             vc < s.valveJournal().size(); ++vc)
                        {
                            const TwoFluidValveRecord& e
                                = s.valveJournal()[vc];
                            log::info("event valve ", e.pipe, " ", e.phase,
                                      " t ", num(e.t), " value ",
                                      num(e.kv));
                        }
                    }
                    // 5.77: the per-pipe latch flag, same wording as the
                    // serial report but named (a network has many rows)
                    if (nc.perPipe.fluid.yieldStress > 0)
                    {
                        log::info("static hold ", pn, " ",
                                  s.staticHold() ? 1 : 0);
                        doc.addRow("staticHold",
                                   { tNum(tNow), tText(pn),
                                     tBool(s.staticHold()) });
                    }
                    const std::vector<double> p = s.nodePressure();
                    for (std::size_t q = 0; q < p.size(); ++q)
                    {
                        log::info("pnode ", pn, " ", q, " p ", num(p[q]));
                        doc.addRow("pnode",
                                   { tNum(tNow), tText(pn),
                                     tNum(static_cast<double>(q)),
                                     tNum(p[q]) });
                    }
                    const std::vector<double> a = s.cellAlpha();
                    const std::vector<double> w = s.cellWater();
                    const std::vector<double> vsl = s.cellVsl();
                    const std::vector<double> vsg = s.cellVsg();
                    const std::vector<double> T = s.cellTemperature();
                    const std::vector<double> hc
                        = (nc.perPipe.thermalOn && nc.perPipe.thermal.htcOn)
                              ? s.cellHtc() : std::vector<double>();
                    const std::vector<double> ep
                        = nc.perPipe.fluid.gasR > 0 ? s.cellPressure()
                                                    : std::vector<double>();
                    const std::vector<double> hy
                        = nc.perPipe.hydrateOn ? s.cellHydrate()
                                               : std::vector<double>();
                    const std::vector<double> wx
                        = nc.perPipe.waxOn ? s.cellWax()
                                           : std::vector<double>();
                    // the Coutinho x_sat column, gated on the activity arm
                    // (absent unless wax{ activity yes; } -> old report)
                    const std::vector<double> ws
                        = nc.perPipe.waxOn && nc.perPipe.wax.activity
                              ? s.cellWaxSaturation()
                              : std::vector<double>();
                    const std::vector<double> de
                        = nc.perPipe.waxOn && nc.perPipe.wax.feedback
                              ? s.cellEffectiveDiameter()
                              : std::vector<double>();
                    const std::vector<double> az
                        = nc.perPipe.asphalteneOn ? s.cellAsphaltene()
                                                  : std::vector<double>();
                    const std::vector<double> sc
                        = nc.perPipe.scaleOn ? s.cellScale()
                                             : std::vector<double>();
                    const std::vector<double> scsi
                        = nc.perPipe.scaleOn && nc.perPipe.scale.model == 1
                              ? s.cellScaleSI() : std::vector<double>();
                    const std::vector<double> scrt
                        = nc.perPipe.scaleOn && nc.perPipe.scale.model == 1
                              ? s.cellScaleRate() : std::vector<double>();
                    const std::vector<double> ent
                        = nc.perPipe.entrainmentOn ? s.cellEntrained()
                                                   : std::vector<double>();
                    const std::vector<double> inh
                        = nc.perPipe.inhibitorOn ? s.cellInhibitor()
                                                 : std::vector<double>();
                    // O4 (5.163): same gated rigorous-equilibrium columns
                    // as the serial report
                    const std::vector<double> teq = nc.perPipe
                        .inhibitorEquilibriumOn
                            ? s.cellEquilibriumTemperature()
                            : std::vector<double>();
                    const std::vector<double> dts = nc.perPipe
                        .inhibitorEquilibriumOn
                            ? s.cellSubcooling()
                            : std::vector<double>();
                    for (int i = 0; i < s.sections(); ++i)
                    {
                        log::info("pcell ", pn, " ", i, " alpha ",
                                  num(a[i]), " water ", num(w[i]), " vsl ",
                                  num(vsl[i]), " vsg ", num(vsg[i]),
                                  T.empty() ? "" : (" T " + num(T[i])),
                                  hc.empty() ? "" : (" htc " + num(hc[i])),
                                  ep.empty() ? "" : (" p " + num(ep[i])),
                                  hy.empty() ? "" : (" h " + num(hy[i])),
                                  wx.empty() ? "" : (" wax " + num(wx[i])),
                                  ws.empty() ? ""
                                             : (" waxSat " + num17(ws[i])),
                                  de.empty() ? "" : (" dEff " + num(de[i])),
                                  az.empty() ? "" : (" asph " + num(az[i])),
                                  sc.empty() ? "" : (" scale " + num(sc[i])),
                                  scsi.empty()
                                      ? "" : (" scaleSI " + num(scsi[i])
                                              + " scaleRate "
                                              + num(scrt[i])),
                                  ent.empty() ? ""
                                              : (" entr " + num(ent[i])),
                                  inh.empty() ? ""
                                              : (" inh " + num(inh[i])),
                                  teq.empty() ? ""
                                              : (" Teq " + num(teq[i])
                                                 + " dTsub " + num(dts[i])),
                                  compositionReport(s, i),
                                  blackOilReport(s, i));
                        doc.addRow("pcell",
                                   { tNum(tNow), tText(pn),
                                     tNum(static_cast<double>(i)),
                                     tNum(a[i]), tNum(w[i]), tNum(vsl[i]),
                                     tNum(vsg[i]), optNumCell(T, i),
                                     optNumCell(hc, i), optNumCell(ep, i),
                                     optNumCell(hy, i), optNumCell(wx, i),
                                     optNumCell(ws, i), optNumCell(de, i),
                                     optNumCell(az, i), optNumCell(sc, i),
                                     optNumCell(scsi, i),
                                     optNumCell(scrt, i),
                                     optNumCell(ent, i),
                                     optNumCell(inh, i),
                                     optNumCell(teq, i),
                                     optNumCell(dts, i) });
                        if (nc.perPipe.compositionOn)
                        {
                            std::vector<TransientCell> row;
                            row.push_back(tNum(tNow));
                            row.push_back(tText(pn));
                            row.push_back(tNum(static_cast<double>(i)));
                            appendCompositionCells(row, s, i);
                            doc.addRow("pcellComposition", row);
                        }
                        if (nc.perPipe.blackOilOn)
                        {
                            std::vector<TransientCell> row;
                            row.push_back(tNum(tNow));
                            row.push_back(tText(pn));
                            row.push_back(tNum(static_cast<double>(i)));
                            appendBlackOilCells(row, s, i);
                            doc.addRow("pcellBlackOil", row);
                        }
                    }
                }
            };

            emit(net);
            for (int i = 1; i <= nSteps; ++i)
            {
                net.step(dt);
                if (i % report == 0 || i == nSteps) emit(net);
            }
            log::info("twoFluid network solved: steps=", nSteps);
            doc.status.steps = nSteps;
            doc.status.finalTime = net.time();
            doc.status.completed = true;
            if (!jsonPath.empty()) doc.write(jsonPath);
            return 0;
        }

        const TwoFluidCase c = loadTwoFluidCase(caseDict);

        int sections = 0;
        for (const TwoFluidGeo& g : c.pipes) sections += g.sections;
        log::info("twoFluid: ", sections, " sections, dt=", num(dt),
                  " endTime=", num(endTime));
        // 5.75 (A5): a declared liquid rheology names itself and its
        // Rabinowitsch-corrected consistency, so the report says which law
        // the wall stress came from
        if (c.fluid.flowIndex > 0)
            log::info("twoFluid liquid rheology: flowIndex ",
                      num(c.fluid.flowIndex), " consistency ",
                      num(c.fluid.consistency), " (K' ",
                      num(c.fluid.consistency * std::pow(
                          (3.0 * c.fluid.flowIndex + 1.0)
                              / (4.0 * c.fluid.flowIndex),
                          c.fluid.flowIndex)), ")");
        // emulsion/inhibitor declarations name themselves, so the report
        // says which mixing law and which depression line the run used
        if (c.emulsionOn)
        {
            const char* emModel = c.emulsion.model == 1 ? "brinkman"
                                : c.emulsion.model == 2 ? "richardson"
                                                        : "kriegerDougherty";
            log::info("twoFluid emulsion: model ", emModel,
                      " muWater ", num(c.emulsion.muWater), " muOil ",
                      num(c.fluid.muL));
            if (c.emulsion.model == 3)
                log::info("twoFluid emulsion kriegerDougherty: packingLimit ",
                          num(c.emulsion.packingLimit),
                          " intrinsicViscosity ",
                          num(c.emulsion.intrinsicViscosity));
            if (c.emulsion.inversion)
                log::info("twoFluid emulsion inversion: waterCut ",
                          num(c.emulsion.inversionWaterCut));
            // 5.531 (EMULRHEO): the constitutive closure names every
            // declared coefficient; absent when the sub-block is off
            if (c.emulsion.rheology.on)
            {
                const TwoFluidEmulsionRheology& r = c.emulsion.rheology;
                std::string line = "twoFluid emulsion rheology:";
                if (r.yieldStress > 0)
                    line += " yieldStress " + num17(r.yieldStress)
                          + " yieldThreshold " + num17(r.yieldThreshold)
                          + " yieldExponent " + num17(r.yieldExponent);
                if (r.elasticOn)
                    line += " elasticModulus " + num17(r.elasticModulus)
                          + " relaxationTime " + num17(r.relaxationTime);
                if (r.solidsOn)
                    line += " solids onset " + num17(r.solidOnset)
                          + " slope " + num17(r.solidSlope)
                          + " cap " + num17(r.solidCap)
                          + " rate " + num17(r.solidRate)
                          + " initial " + num17(r.solidInitial);
                log::info(line);
            }
        }
        // 5.527 (GLTRANS): the transient gas-lift declaration names its
        // injection point, casing state, valve settings and lift gas.
        if (c.gasLiftOn)
        {
            const TwoFluidGasLift& gl = c.gasLift;
            log::info("twoFluid gasLift: at ", num17(gl.at),
                      " casingVolume ", num17(gl.casingVolume),
                      " casingTemperature ", num17(gl.casingTemperature),
                      " casingPressure ", num17(gl.casingPressure),
                      " supplyRate ", num17(gl.supplyRate),
                      " domePressure ", num17(gl.domePressure),
                      " areaRatio ", num17(gl.areaRatio),
                      " springPressure ", num17(gl.springPressure),
                      " portArea ", num17(gl.portArea),
                      " dischargeCoeff ", num17(gl.dischargeCoeff),
                      " kappa ", num17(gl.kappa));
        }
        if (c.inhibitorOn)
            log::info("twoFluid inhibitor: kDepression ",
                      num(c.inhibitor.kDepression), " initial ",
                      num(c.inhibitor.initial));
        // O4 (5.163): the rigorous activity root names its own constant
        if (c.inhibitorEquilibriumOn)
            log::info("twoFluid inhibitorEquilibrium: activityK ",
                      num(c.inhibitorEquilibrium.activityK), " basis ",
                      c.inhibitorEquilibrium.basisWater ? "water"
                                                        : "liquid");
        if (c.sandOn)
            log::info("twoFluid sand: vt ", num(c.sand.terminalVelocity),
                      " uCrit ", num(c.sand.criticalVelocity), " erodeRate ",
                      num(c.sand.erodeRate), " feedback ",
                      c.sand.feedback ? "true" : "false");
        // 5.278: the sand production rate names its own drawdown law
        if (c.sandProductionOn)
            log::info("twoFluid sandProduction: reservoirPressure ",
                      num(c.sandProduction.reservoirPressure),
                      " drawdownCritical ",
                      num(c.sandProduction.drawdownCritical),
                      " productivity ", num(c.sandProduction.productivity));
        // 5.229 (H1b): the distributed phase momentum names its own mode
        if (c.sixEquationOn)
            log::info("twoFluid sixEquation: writeBack ",
                      c.sixEquation.writeBack ? "true" : "false",
                      c.sixEquation.hasU0
                          ? (" uG0 " + num(c.sixEquation.uG0)
                             + " uL0 " + num(c.sixEquation.uL0))
                          : std::string());
        // 5.433 (T35): the implicit correction names its own budget (only
        // when declared, so every standing deck keeps its header verbatim)
        if (c.sixEquationOn && c.sixEquation.implicitPV)
            log::info("twoFluid sixEquation implicitPV: tol ",
                      num(c.sixEquation.newtonTol), " maxIter ",
                      c.sixEquation.newtonMaxIter);
        // J1 (5.449): the saddle point names itself only when declared, so
        // the lagged implicit decks keep their header verbatim
        // 5.690: on fullyCoupled the live pressure columns are already in the
        // five-row block, so saddlePoint true is a silent no-op and only the
        // fullyCoupled declaration line is printed.
        if (c.sixEquationOn && c.sixEquation.saddlePoint
            && !c.sixEquation.fullyCoupled)
            log::info("twoFluid sixEquation saddlePoint: true");
        // 5.485 (LIVECL): the live friction/drag closure names itself only
        // when declared, so the frozen implicit decks keep their header
        // verbatim
        if (c.sixEquationOn && c.sixEquation.liveClosures)
            log::info("twoFluid sixEquation liveClosures: true");
        // 5.545 (INTERMOM): the cross-phase momentum flux names itself only
        // when declared, so every standing deck keeps its header verbatim
        if (c.sixEquationOn && c.sixEquation.interphaseMomentum)
            log::info("twoFluid sixEquation interphaseMomentum: true");
        // 5.548 (FULLCPL, P0-1): the five-row fully-coupled block Newton
        // names itself only when declared (standing decks keep their header)
        if (c.sixEquationOn && c.sixEquation.fullyCoupled)
            log::info("twoFluid sixEquation fullyCoupled: true");
        // J3 (5.451): the flash -> holdup closure names its own relaxation
        // time, only when declared (standing decks keep the header verbatim)
        if (c.massTransferOn)
        {
            // 5.487 (MTFULL): the complete-closure keys echo only when set,
            // so every standing massTransfer deck keeps its header verbatim
            std::string mt = "";
            if (c.massTransferImplicit) mt += " implicit true";
            if (c.massTransferLatentHeat > 0.0)
                mt += " latentHeat " + num(c.massTransferLatentHeat);
            if (c.massTransferMomentum) mt += " momentum true";
            log::info("twoFluid massTransfer: tau ", num(c.massTransferTau), mt);
        }
        // 5.402: the opt-in separated water phase names its own closure
        if (c.waterPhaseOn)
        {
            std::string line = "twoFluid waterPhase: rhoWater "
                             + num(c.waterPhase.rhoWater) + " drag "
                             + num(c.waterPhase.interfacialDrag);
            if (c.waterPhase.threePhaseConservation)
                line += " threePhaseConservation true";
            if (c.waterPhase.waterMomentum)
                line += " waterMomentum true muWater "
                      + num(c.waterPhase.muWater);
            log::info(line);
        }
        // 5.533 (SLUGCAP): the sub-cell slug capture names its declared
        // threshold and shortest captured body; absent when not declared
        if (c.slugCaptureOn)
            log::info("twoFluid slugCapture: alphaThreshold ",
                      num(c.slugCapture.alphaThreshold), " minLength ",
                      num(c.slugCapture.minLength));
        // 5.567 (HTCREG): the flow-pattern-map film selection echoes the
        // declared surface tension; absent unless pattern is map.
        if (c.thermalOn && c.thermal.htcOn && c.thermal.htcPattern == 5)
            log::info("twoFluid thermal htc pattern: map (mukherjeeBrill)"
                      " surfaceTension ", num(c.thermal.htcSurfaceTension));
        // 5.534 (THPHASE): phase thermal non-equilibrium + boiling/
        // condensation declaration; absent unless the block is enabled.
        if (c.thermalOn && c.thermal.phaseThermalOn)
            log::info("twoFluid phaseThermal: saturationTemperature ",
                      num(c.thermal.saturationTemperature), " latentHeat ",
                      num(c.thermal.latentHeat), " boilingHtc ",
                      num(c.thermal.boilingHtc), " condensationHtc ",
                      num(c.thermal.condensationHtc), " interphaseHtc ",
                      num(c.thermal.interphaseHtc),
                      " interfacialDiameter ",
                      num(c.thermal.interfacialDiameter),
                      " initialLiquidTemperature ",
                      num(c.thermal.initialLiquidTemperature),
                      " initialGasTemperature ",
                      num(c.thermal.initialGasTemperature));
            if (c.thermal.saturationEosOn)
                log::info("twoFluid phaseThermal saturationEos:"
                          " criticalTemperature ", num(c.thermal.satEosTc),
                          " criticalPressure ", num(c.thermal.satEosPc),
                          " acentricFactor ", num(c.thermal.satEosOmega));
            if (c.thermal.saturationCurveOn)
                log::info("twoFluid phaseThermal saturationCurve: points ",
                          c.thermal.saturationCurveP.size(), " p ",
                          num(c.thermal.saturationCurveP.front()), " .. ",
                          num(c.thermal.saturationCurveP.back()), " t ",
                          num(c.thermal.saturationCurveT.front()), " .. ",
                          num(c.thermal.saturationCurveT.back()));
            if (c.thermal.phaseThermalMomentum)
                log::info("twoFluid phaseThermal momentum: true");
            if (c.thermal.phaseThermalSaturationFlash)
                log::info("twoFluid phaseThermal saturationFlash: bubble/dew"
                          " from the composition flash");
        if (c.compositionOn)
        {
            log::info(compositionDecl(c)); // G1
            logCompositionZones(c);        // 5.516
            logFluidZones(c);              // 5.549
        }
        logBlackOil(c); // 5.518
        logDistFeed(c); // 5.519 (DISTFEED)
        // 5.474 (F3): the generic freezeout primitive names its declared
        // species constants (only when declared, so standing decks keep
        // their header verbatim)
        if (c.freezeoutOn)
            log::info("twoFluid freezeout: meltingTemperature ",
                      num(c.freezeout.meltingTemperature),
                      " fusionEnthalpy ", num(c.freezeout.fusionEnthalpy),
                      " dissolvedFraction ", num(c.freezeout.dissolvedFraction),
                      " growthRate ", num(c.freezeout.growthRate),
                      " dissolutionRate ", num(c.freezeout.dissolutionRate),
                      " latentHeat ", num(c.freezeout.latentHeat),
                      " feedback ", c.freezeout.feedback ? "true" : "false");

        TwoFluidPipe sim(c);

        declareTwoFluidDoc(doc, false, c, sim.tabulatedFluidZonesOn(),
                           static_cast<int>(c.pipes.size()), sections, 0, dt,
                           endTime, report, adaptive);

        // O2 (5.161): cursor over the slug tracking event journal, so every
        // GEN/MERGE/OUT is reported even between two sampled frames
        std::size_t slugTrackCursor = 0;
        // 5.736 (TFVALVE): cursor over the valve phase-change journal
        std::size_t valveCursor = 0;
        // 5.474 (F1): SLUGCALC running accumulators over the event ledger.
        // Pure readout: they consume the journal entries the cursor visits
        // and never write the solver state, so an undeclared statsOut keeps
        // every byte of the report unchanged.
        long long slugGenCount = 0;
        long long slugMergeCount = 0;
        long long slugOutCount = 0;
        double slugSumLength = 0.0;
        double slugSumVolume = 0.0;
        double slugFirstGenT = 0.0;
        double slugLastGenT = 0.0;
        const double slugArea = sim.area();
        // O3 (5.162): cursor over the purge wave TRIGGER/COMPLETE journal
        std::size_t purgeCursor = 0;
        // E6 (5.176): cursor over the pig ARRIVE journal
        std::size_t pigCursor = 0;
        // 5.533 (SLUGCAP): cursor over the capture event journal and the
        // running accumulators over it (the slugcapStats line)
        std::size_t slugCapCursor = 0;
        long long slugCapInit = 0, slugCapMerge = 0, slugCapOut = 0;
        long long slugCapDissolve = 0;
        double slugCapFirstInitT = 0.0, slugCapLastInitT = 0.0;
        double slugCapOutVol = 0.0;

        auto emit = [&](const TwoFluidPipe& s)
        {
            using namespace resultjson;
            const double tNow = s.time();
            ++doc.status.frames;
            log::info("t ", num(s.time()), " vm ", num(s.mixtureVelocity()),
                      " dp ", num(s.pressureDrop()));
            doc.addRow("frames",
                       { tNum(tNow), tNum(s.mixtureVelocity()),
                         tNum(s.pressureDrop()) });
            // 5.736 (TFVALVE): the valve readout line (the K frozen for the
            // step that just ended, the form loss priced on the step-end
            // velocity and mean mixture density) and the phase-change
            // journal cursor, so every transition is reported even between
            // two sampled frames. Stdout-only; the JSON document carries
            // no valve tables yet.
            if (c.valve.on)
            {
                const double kv = s.valveKThis();
                log::info("valveOut ", c.pipes[0].name, " kv ", num(kv),
                          " valvdp ",
                          num(kv * s.mixtureDensity()
                                  * std::abs(s.mixtureVelocity())
                                  * s.mixtureVelocity() / 2.0));
                for (; valveCursor < s.valveJournal().size(); ++valveCursor)
                {
                    const TwoFluidValveRecord& e
                        = s.valveJournal()[valveCursor];
                    log::info("event valve ", e.pipe, " ", e.phase,
                              " t ", num(e.t), " value ", num(e.kv));
                }
            }
            // 5.532 (WATMOMP): the mixture velocity levels the independent
            // water momentum step saw (before / after momentumSolve) at 17
            // digits, so an independent checker can recompute the local drive
            // and replay the water row from the report alone. Gated.
            if (c.waterPhaseOn && c.waterPhase.waterMomentum)
            {
                const double vmOld = s.waterMomentumVmOld();
                const double vmNew = s.waterMomentumVmNew();
                log::info("waterMom vmOld ", num17(vmOld), " vmNew ",
                          num17(vmNew));
                doc.addRow("waterMom", { tNum(tNow), tNum(vmOld),
                                         tNum(vmNew) });
            }
            // 5.527 (GLTRANS): the gas-lift state of this frame - injection
            // cell, its tubing pressure, the casing pressure, the valve's
            // force-balance thresholds at that pressure, the port rate, the
            // cumulative injected mass and the open/choked bits. Absent
            // unless gasLift{} is declared.
            if (c.gasLiftOn)
            {
                const TwoFluidGasLift& gl = c.gasLift;
                const int cell = s.gasLiftCell();
                const std::vector<double> pc = s.cellPressure();
                const double pt = (cell >= 0
                                   && cell < static_cast<int>(pc.size()))
                                      ? pc[cell] : 0.0;
                double pvo = 0.0, pvc = 0.0;
                if (pt > 0.0)
                {
                    const GasLiftValve valve{gl.domePressure, gl.areaRatio,
                                             gl.springPressure, gl.portArea,
                                             gl.dischargeCoeff, gl.kappa};
                    const GasLiftValveThresholds th
                        = gasLiftValveThresholds(valve, pt);
                    pvo = th.openingPressure;
                    pvc = th.closingPressure;
                }
                const double pcs = s.gasLiftCasingPressure();
                const double mdot = s.gasLiftInjectionRate();
                const double cum = s.gasLiftCumulativeMass();
                const bool vOpen = s.gasLiftValveOpen();
                const bool choked = s.gasLiftChoked();
                log::info("gasLift cell ", cell, " pt ", num17(pt),
                          " pc ", num17(pcs),
                          " pvo ", num17(pvo), " pvc ", num17(pvc),
                          " mdot ", num17(mdot),
                          " cum ", num17(cum),
                          " open ", vOpen ? 1 : 0,
                          " choked ", choked ? 1 : 0);
                doc.addRow("gasLift",
                           { tNum(tNow), tNum(static_cast<double>(cell)),
                             tNum(pt), tNum(pcs), tNum(pvo), tNum(pvc),
                             tNum(mdot), tNum(cum), tBool(vOpen),
                             tBool(choked) });
            }
            // 5.410 (T3): prove the separated-layer closure is driving the
            // solve, not just being parsed - printed only when a section
            // carries a live layer solution this step
            // 5.411 (T4): the plug lifecycle ledger - the widest occlusion, the
            // line mean, the largest shear the plugs felt, and the conserved
            // hydrate inventory (plug + slurry) the checker pins
            if (s.plugOn())
            {
                const double plMax = s.plugMax();
                const double plMean = s.plugVolume();
                const double plTau = s.plugMaxShear();
                const double plBudget = s.plugBudget();
                const int plFailing = s.plugFailingCount();
                log::info("plug max ", num(plMax), " mean ",
                          num(plMean), " tau ",
                          num(plTau), " budget ",
                          num(plBudget), " failing ",
                          plFailing);
                doc.addRow("plug",
                           { tNum(tNow), tNum(plMax), tNum(plMean),
                             tNum(plTau), tNum(plBudget),
                             tNum(static_cast<double>(plFailing)) });
            }
            // 5.655 (P1-1): opt-in multi-zone composition tracking readout.
            if (s.zoneTrackingOn())
            {
                const TwoFluidPipe::ZoneTrackingState zt = s.zoneTracking();
                log::info("zoneTracking mixMean ", num17(zt.mixMean), " mixMax ",
                          num17(zt.mixMax), " liqInv ", num17(zt.liquidInventory),
                          " gasInv ", num17(zt.gasInventory));
                doc.addRow("zoneTracking",
                           { tNum(tNow), tNum(zt.mixMean), tNum(zt.mixMax),
                             tNum(zt.liquidInventory),
                             tNum(zt.gasInventory) });
                for (std::size_t zi = 0; zi < zt.zoneLiquid.size(); ++zi)
                {
                    log::info("zoneTracking zone ", zi, " liq ", num17(zt.zoneLiquid[zi]),
                              " gas ", num17(zt.zoneGas[zi]), " front ", num17(zt.fronts[zi]));
                    doc.addRow("zoneTrackingZone",
                               { tNum(tNow), tNum(static_cast<double>(zi)),
                                 tNum(zt.zoneLiquid[zi]),
                                 tNum(zt.zoneGas[zi]), tNum(zt.fronts[zi]) });
                }
            }
            // 5.458 (C1): the resolved free-water ledger for this frame - how much
            // aqueous phase the line carries, the wettest cell, the most concentrated
            // aqueous phase, and the worst component-balance residual. Printed rather
            // than asserted so the closure is audited from the report itself. Emitted
            // only when composition{ threePhase true; } is declared.
            if (s.compositionThreePhase())
            {
                double bw = 0.0, bmax = 0.0, cl = 0.0, wa = 0.0;
                for (int i = 0; i < s.sections(); ++i)
                {
                    const TwoFluidPipe::CellPhaseWater pw = s.cellPhaseWater(i);
                    bw += pw.betaW;
                    bmax = std::max(bmax, pw.betaW);
                    cl = std::max(cl, pw.balance);
                    wa = std::max(wa, pw.wW);
                }
                log::info("threePhase aqueous ", num17(bw), " max ", num17(bmax),
                          " waterMax ", num17(wa), " balance ", num17(cl));
                doc.addRow("threePhase",
                           { tNum(tNow), tNum(bw), tNum(bmax), tNum(wa),
                             tNum(cl) });
            }
            // 5.456 (J8): the travelling plugs - one line per lump in flight,
            // carrying the piston balance it was judged on so the checker
            // re-derives stall-vs-extrude from the reported pressures itself
            if (s.plugPropagates())
            {
                const std::vector<TwoFluidPlugTraveller> tv = s.plugTravellers();
                log::info("plug travel ", tv.size(), " moving ",
                          num17(s.plugMoved()));
                doc.addRow("plugTravel",
                           { tNum(tNow), tNum(static_cast<double>(tv.size())),
                             tNum(s.plugMoved()) });
                for (std::size_t k = 0; k < tv.size(); ++k)
                    if (tv[k].active)
                    {
                        log::info("plug lump ", k, " front ",
                                  num17(tv[k].front), " vol ",
                                  num17(tv[k].volume), " dp ",
                                  num17(tv[k].dp), " mob ",
                                  num17(tv[k].dpMob),
                                  tv[k].mobilized ? " MOBILE" : " STALLED",
                                  " u ", num17(tv[k].speed), " g ",
                                  num17(tv[k].gathered), " d ",
                                  num17(tv[k].dissolved), " gsum ",
                                  num17(tv[k].gSum), " dsum ",
                                  num17(tv[k].dSum), " from ",
                                  std::to_string(tv[k].fromCell));
                        doc.addRow("plugLump",
                                   { tNum(tNow),
                                     tNum(static_cast<double>(k)),
                                     tNum(tv[k].front), tNum(tv[k].volume),
                                     tNum(tv[k].dp), tNum(tv[k].dpMob),
                                     tBool(tv[k].mobilized),
                                     tNum(tv[k].speed), tNum(tv[k].gathered),
                                     tNum(tv[k].dissolved),
                                     tNum(tv[k].gSum), tNum(tv[k].dSum),
                                     tNum(static_cast<double>(
                                         tv[k].fromCell)) });
                    }
            }
            if (s.stratLiveCells() > 0)
            {
                log::info("stratified sections ", s.stratLiveCells(), " of ",
                          s.sections(), " us ", num(s.stratMaxSlip()),
                          " dpdz ", num(s.stratMeanGrad()));
                doc.addRow("stratified",
                           { tNum(tNow),
                             tNum(static_cast<double>(s.stratLiveCells())),
                             tNum(static_cast<double>(s.sections())),
                             tNum(s.stratMaxSlip()), tNum(s.stratMeanGrad()) });
            }
            // 5.77: the latch the step that produced this sample started
            // with -- 1 means this velocity is the row's own u = 0, not a
            // value the moving-wall law was solved for. At t = 0 no step
            // has been taken, so the flag reads 0 even for a held case.
            if (c.fluid.yieldStress > 0)
            {
                log::info("static hold ", s.staticHold() ? 1 : 0);
                doc.addRow("staticHold",
                           { tNum(tNow), tNull(), tBool(s.staticHold()) });
            }
            const std::vector<double> p = s.nodePressure();
            for (std::size_t j = 0; j < p.size(); ++j)
            {
                log::info("node ", j, " p ", num(p[j]));
                doc.addRow("node",
                           { tNum(tNow), tNum(static_cast<double>(j)),
                             tNum(p[j]) });
            }
            const std::vector<double> a = s.cellAlpha();
            const std::vector<double> w = s.cellWater();
            const std::vector<double> vsl = s.cellVsl();
            const std::vector<double> vsg = s.cellVsg();
            const std::vector<double> sl
                = c.closure.model == 2 || c.closure.model == 3
                      ? s.cellSlip()
                      : std::vector<double>();
            const std::vector<double> T = s.cellTemperature();
            // 5.521 (HTC): the computed flow-regime internal film
            // coefficient rides the cell rows as `htc`, absent unless the
            // thermal htc block is declared and enabled.
            const std::vector<double> hc
                = (c.thermalOn && c.thermal.htcOn) ? s.cellHtc()
                                                   : std::vector<double>();
            // 5.534 (THPHASE): gated phase-thermal cell columns
            const bool phaseTh = c.thermalOn && c.thermal.phaseThermalOn;
            const std::vector<double> phTl
                = phaseTh ? s.cellLiquidTemperature() : std::vector<double>();
            const std::vector<double> phTg
                = phaseTh ? s.cellGasTemperature() : std::vector<double>();
            const std::vector<double> phQpc
                = phaseTh ? s.cellPhaseWallHeat() : std::vector<double>();
            const std::vector<double> phGam
                = phaseTh ? s.cellPhaseGain() : std::vector<double>();
            const std::vector<double> ep
                = c.fluid.gasR > 0 ? s.cellPressure() : std::vector<double>();
            const std::vector<double> hy
                = c.hydrateOn ? s.cellHydrate() : std::vector<double>();
            const std::vector<double> wx
                = c.waxOn ? s.cellWax() : std::vector<double>();
            // the Coutinho x_sat column, gated on the activity arm
            // (absent unless wax{ activity yes; } -> old report)
            const std::vector<double> ws
                = (c.waxOn && c.wax.activity)
                      ? s.cellWaxSaturation()
                      : std::vector<double>();
            // 5.474 (F3): the generic freezeout columns - solid fraction,
            // saturation x_sat and supersaturation S = z/x_sat - gated on
            // the freezeout{} block, absent otherwise.
            const std::vector<double> fz
                = c.freezeoutOn ? s.cellFreezeout() : std::vector<double>();
            const std::vector<double> fzSat
                = c.freezeoutOn ? s.cellFreezeoutSaturation()
                                : std::vector<double>();
            const std::vector<double> fzSup
                = c.freezeoutOn ? s.cellFreezeoutSupersaturation()
                                : std::vector<double>();
            const std::vector<double> de
                = (c.waxOn && c.wax.feedback)
                      || (c.freezeoutOn && c.freezeout.feedback)
                      || (c.sandOn && c.sand.feedback)
                      || c.blockageOn || c.hydraulicFeedbackOn
                      || c.hydrateDepositOn || c.waxDepositOn
                      || c.scaleDepositOn
                          ? s.cellEffectiveDiameter()
                          : std::vector<double>();
            // 5.272/5.273/5.275: the three new deposition layer columns,
            // each gated on its own block (absent unless declared)
            const std::vector<double> hd
                = c.hydrateDepositOn ? s.cellHydrateDeposit()
                                     : std::vector<double>();
            const std::vector<double> kdt
                = c.hydrateDepositOn ? s.cellKineticSubcooling()
                                     : std::vector<double>();
            const std::vector<double> wp
                = c.waxDepositOn ? s.cellWaxDeposit()
                                 : std::vector<double>();
            const std::vector<double> wdrv
                = c.waxDepositOn ? s.cellWaxDepositDrive()
                                 : std::vector<double>();
            const std::vector<double> wt17
                = c.waxDepositOn ? s.cellWaxDepositTemperature()
                                 : std::vector<double>();
            const std::vector<double> sp
                = c.scaleDepositOn ? s.cellScaleDeposit()
                                   : std::vector<double>();
            const std::vector<double> somg
                = c.scaleDepositOn ? s.cellScaleOmega()
                                   : std::vector<double>();
            const std::vector<double> sp17
                = c.scaleDepositOn ? s.cellScalePressure()
                                   : std::vector<double>();
            // 5.276: the criterion columns (critical velocity, suspension,
            // bed), gated on sandTransport{}
            const std::vector<double> vc
                = c.sandTransportOn ? s.cellSandCriticalVelocity()
                                    : std::vector<double>();
            const std::vector<double> su
                = c.sandTransportOn ? s.cellSandSuspended()
                                    : std::vector<double>();
            const std::vector<double> sb
                = c.sandTransportOn ? s.cellSandBed() : std::vector<double>();
            // 5.227: the hydrate deposition layer thickness (m) rides the
            // cell rows as a gated `blk` column - absent unless blockage{}
            const std::vector<double> bl
                = c.blockageOn ? s.cellBlockageThickness()
                               : std::vector<double>();
            // 5.456 (J8): the per-section plug occlusion rides the cell rows as a
            // gated `phi` column - the invariant sum((phi + alpha * hydrate) dx)
            // + sum(lump length) is assembled from it, so it prints at full
            // precision and only when the propagation arm is live
            const std::vector<double> ph
                = (c.blockageOn && c.blockage.plug.propagate)
                      ? s.cellPlug() : std::vector<double>();
            // 5.230: the scheduled wall temperature the step saw, gated on
            // ambientSchedule{}
            const std::vector<double> wt
                = c.ambientScheduleOn ? s.cellWallTemperature()
                                      : std::vector<double>();
            const std::vector<double> az
                = c.asphalteneOn ? s.cellAsphaltene()
                                 : std::vector<double>();
            const std::vector<double> sc
                = c.scaleOn ? s.cellScale() : std::vector<double>();
            const std::vector<double> scsi
                = c.scaleOn && c.scale.model == 1 ? s.cellScaleSI()
                                                  : std::vector<double>();
            const std::vector<double> scrt
                = c.scaleOn && c.scale.model == 1 ? s.cellScaleRate()
                                                  : std::vector<double>();
            const std::vector<double> ent
                = c.entrainmentOn ? s.cellEntrained()
                                  : std::vector<double>();
            const std::vector<double> inh
                = c.inhibitorOn ? s.cellInhibitor() : std::vector<double>();
            // O4 (5.163): the rigorous inhibited equilibrium line and the
            // subcooling the kinetics see - gated columns, absent when the
            // block is not declared
            const std::vector<double> teq
                = c.inhibitorEquilibriumOn ? s.cellEquilibriumTemperature()
                                           : std::vector<double>();
            const std::vector<double> dts
                = c.inhibitorEquilibriumOn ? s.cellSubcooling()
                                           : std::vector<double>();
            const std::vector<double> me
                = c.emulsionOn ? s.cellLiquidViscosity()
                               : std::vector<double>();
            // 5.531 (EMULRHEO): gated columns of the emulsion constitutive
            // closure - absent unless the corresponding sub-model is declared
            const std::vector<double> ty
                = (c.emulsionOn && c.emulsion.rheology.on
                   && c.emulsion.rheology.yieldStress > 0)
                      ? s.cellEmulsionYieldStress()
                      : std::vector<double>();
            const std::vector<double> te
                = (c.emulsionOn && c.emulsion.rheology.on
                   && c.emulsion.rheology.elasticOn)
                      ? s.cellEmulsionElasticStress()
                      : std::vector<double>();
            const std::vector<double> ems
                = (c.emulsionOn && c.emulsion.rheology.on
                   && c.emulsion.rheology.solidsOn)
                      ? s.cellEmulsionSolids()
                      : std::vector<double>();
            const std::vector<double> sa
                = c.sandOn ? s.cellSand() : std::vector<double>();
            const std::vector<double> be
                = c.sandOn ? s.cellBed() : std::vector<double>();
            // E7b (5.182): the opt-in SLUG/FILM partition rides the cell
            // rows as a numeric `zone` key (1 = the cell centre is inside
            // a tracked slug span, 0 = film), absent unless slugTracking
            // declared zoning. The existing keys - including the closure
            // slip `s` - are untouched.
            const std::vector<int> zoned
                = c.slugTrackingOn && c.slugTracking.zoning
                      ? s.cellZones()
                      : std::vector<int>();
            // E7c (5.183): the linear acoustic layer's gated report columns
            // - the cell acoustic pressure rides the cell rows as a `pA`
            // key and the face acoustic velocities as one `aunode` line per
            // face - absent unless acoustics{} was declared and enabled.
            const std::vector<double> pAc
                = c.acousticsOn ? s.cellAcousticPressure()
                                : std::vector<double>();
            const std::vector<double> uAc
                = c.acousticsOn ? s.faceAcousticVelocity()
                                : std::vector<double>();
            // 5.454 (J6): the finite-amplitude arm's OWN conserved state -
            // the live absolute pressure `pT`, mixture density `rhoA` and wave
            // speed `aA` per cell. Absent unless acoustics nonlinear true, so
            // every existing acoustic report keeps its bytes.
            const std::vector<double> pTot
                = (c.acousticsOn && c.acoustics.nonlinear)
                      ? s.cellAcousticTotalPressure()
                      : std::vector<double>();
            const std::vector<double> rhoAc
                = (c.acousticsOn && c.acoustics.nonlinear)
                      ? s.cellAcousticDensity()
                      : std::vector<double>();
            const std::vector<double> spdAc
                = (c.acousticsOn && c.acoustics.nonlinear)
                      ? s.cellAcousticSpeed()
                      : std::vector<double>();
            // 5.229 (H1b): the distributed phase velocities ride the cell
            // rows as `uG`/`uL` keys - absent unless sixEquation{} was
            // declared and enabled
            const std::vector<double> ug
                = c.sixEquationOn ? s.cellGasVelocity()
                                  : std::vector<double>();
            const std::vector<double> ul
                = c.sixEquationOn ? s.cellLiquidVelocity()
                                  : std::vector<double>();
            // 5.548 (FULLCPL): the fully-coupled five-row Newton reports its
            // state and face fluxes at full precision (17 digits) on extra
            // `fcp`/`fcpface` lines so an independent checker can replay the
            // energy row (T ~ 300 K at 12 digits would quantise cap/dt * dT
            // to ~1e-3 W against a ~1e4 W budget). Absent unless declared, so
            // every standing deck keeps its columns byte for byte.
            const bool fcpReport = c.sixEquationOn && c.sixEquation.fullyCoupled;
            const std::vector<double> gmFcp
                = fcpReport ? s.cellGasMass() : std::vector<double>();
            // 5.402: the separated water/oil columns ride the cell rows as
            // `wA`/`vW`/`vO`/`wS` keys - absent unless waterPhase{} was
            // declared, so every existing two-fluid report is unchanged.
            const std::vector<double> wa
                = c.waterPhaseOn ? s.cellWaterHoldup()
                                 : std::vector<double>();
            const std::vector<double> vw
                = c.waterPhaseOn ? s.cellWaterVelocity()
                                 : std::vector<double>();
            const std::vector<double> vo
                = c.waterPhaseOn ? s.cellOilVelocity()
                                 : std::vector<double>();
            const std::vector<double> wsl
                = c.waterPhaseOn ? s.cellWaterSlip()
                                 : std::vector<double>();
            // 5.532 (WATMOMP): the independent water-momentum state and the
            // step's diagnostics ride the cell rows as 17-digit `vwm`/`wdp`/
            // `wfw`/`wvl` columns - absent unless waterMomentum is declared.
            const std::vector<double> wmv
                = (c.waterPhaseOn && c.waterPhase.waterMomentum)
                      ? s.cellWaterMomentumVelocity() : std::vector<double>();
            const std::vector<double> wmp
                = (c.waterPhaseOn && c.waterPhase.waterMomentum)
                      ? s.cellWaterMomentumPressureGradient()
                      : std::vector<double>();
            const std::vector<double> wmf
                = (c.waterPhaseOn && c.waterPhase.waterMomentum)
                      ? s.cellWaterMomentumFriction() : std::vector<double>();
            const std::vector<double> wml
                = (c.waterPhaseOn && c.waterPhase.waterMomentum)
                      ? s.cellWaterMomentumLiquidVelocity()
                      : std::vector<double>();
            // 5.530 (THCONS): the independent oil/gas phase holdups ride the
            // cell rows as `aO`/`aG` keys (with the existing `wA` as `aW` in
            // the `aO aW aG` triple) - absent unless the three-phase
            // conservation mode is declared.
            const std::vector<double> aO3
                = (c.waterPhaseOn && c.waterPhase.threePhaseConservation)
                      ? s.cellOilHoldup() : std::vector<double>();
            const std::vector<double> aG3
                = (c.waterPhaseOn && c.waterPhase.threePhaseConservation)
                      ? s.cellGasHoldup() : std::vector<double>();
            // one face acoustic velocity line per face (same idiom as the
            // node pressure lines), gated on the acoustics{} block
            if (!uAc.empty())
                for (std::size_t j = 0; j < uAc.size(); ++j)
                {
                    log::info("aunode ", j, " u ", num(uAc[j]));
                    doc.addRow("aunode",
                               { tNum(tNow), tNum(static_cast<double>(j)),
                                 tNum(uAc[j]) });
                }
            // face flux columns (EOS-gated, and 5.521 for the thermal htc
            // report so a checker can replay the implicit energy step): this
            // step's face liquid volume flux F and gas volume flux G, one
            // line per face - an independent checker asserts the model
            // identity F + G = vM from the report alone
            if (c.fluid.gasR > 0 || (c.thermalOn && c.thermal.htcOn))
            {
                const std::vector<double> fl = s.faceLiquidFlux();
                const std::vector<double> fg = s.faceGasVolumeFlux();
                for (std::size_t j = 0; j < fl.size(); ++j)
                {
                    log::info("face ", j, " F ", num(fl[j]), " G ",
                              num(fg[j]));
                    doc.addRow("face",
                               { tNum(tNow), tNum(static_cast<double>(j)),
                                 tNum(fl[j]), tNum(fg[j]) });
                }
                if (fcpReport)
                    for (std::size_t j = 0; j < fl.size(); ++j)
                    {
                        log::info("fcpface ", j, " F ", num17(fl[j]),
                                  " G ", num17(fg[j]), " vm ",
                                  num17(s.mixtureVelocity()));
                        doc.addRow("fcpface",
                                   { tNum(tNow),
                                     tNum(static_cast<double>(j)),
                                     tNum(fl[j]), tNum(fg[j]),
                                     tNum(s.mixtureVelocity()) });
                    }
            }
            // 5.530 (THCONS): the three independent phase face volume fluxes of
            // the last transport step, one line per face at 17 digits so an
            // independent checker replays the per-phase conservation budget and
            // the face-flux projection from the report alone. Emitted only in
            // the opt-in three-phase conservation mode.
            if (c.waterPhaseOn && c.waterPhase.threePhaseConservation)
            {
                const std::vector<double> fo = s.faceOilFlux();
                const std::vector<double> fw = s.faceWaterFlux();
                const std::vector<double> fg = s.faceGasPhaseFlux();
                for (std::size_t j = 0; j < fo.size(); ++j)
                {
                    log::info("face3 ", j, " Fo ", num17(fo[j]), " Fw ",
                              num17(fw[j]), " Fg ", num17(fg[j]),
                              " vm ", num17(s.mixtureVelocity()));
                    doc.addRow("face3",
                               { tNum(tNow), tNum(static_cast<double>(j)),
                                 tNum(fo[j]), tNum(fw[j]), tNum(fg[j]),
                                 tNum(s.mixtureVelocity()) });
                }
            }
            // 5.552 (ZONEPVT): opt-in 17-digit columns of the tabulated zone
            // phase state (holdup, gas inventory, inverted pressure, table
            // rhoG/rhoL/muL/muG at that pressure). Absent unless a fluidZones
            // zone carries a two-phase PVT table; non-table sections in a
            // mixed deck emit nothing, so every standing report is unchanged.
            const bool tabPvtReport = s.tabulatedFluidZonesOn();
            std::vector<double> gmTab, aTab;
            if (tabPvtReport)
            {
                gmTab = s.cellGasMass();
                aTab = s.cellAlpha();
            }
            auto tabPvtCols = [&](int i) -> std::string
            {
                if (!tabPvtReport) return std::string();
                const TwoFluidPipe::CellTabulatedPvt tp = s.cellTabulatedPvt(i);
                if (!tp.on) return std::string();
                return " aPvt " + num17(aTab[i]) + " mG " + num17(gmTab[i])
                     + " pPvt " + num17(tp.p) + " rGt " + num17(tp.rhoG)
                     + " rLt " + num17(tp.rhoL) + " muLt " + num17(tp.muL)
                     + " muGt " + num17(tp.muG);
            };
            // 5.568 (PHASEFLASH): gated per-cell bubble/dew temperatures
            const bool satFlashOn = c.thermalOn && c.thermal.phaseThermalOn
                                    && c.thermal.phaseThermalSaturationFlash;
            const std::vector<double> tbub
                = satFlashOn ? s.cellBubbleTemperature() : std::vector<double>();
            const std::vector<double> tdew
                = satFlashOn ? s.cellDewTemperature() : std::vector<double>();
            // 5.567 (HTCREG): gated per-cell map verdicts
            const bool htcMapOn = c.thermalOn && c.thermal.htcOn
                                  && c.thermal.htcPattern == 5;
            const std::vector<int> hmReg
                = htcMapOn ? s.cellHtcMapRegime() : std::vector<int>();
            const std::vector<int> hmPat
                = htcMapOn ? s.cellHtcMapPattern() : std::vector<int>();
            for (int i = 0; i < s.sections(); ++i)
            {
                log::info("cell ", i, " alpha ", num(a[i]), " water ",
                          num(w[i]), " vsl ", num(vsl[i]), " vsg ",
                          num(vsg[i]),
                          T.empty() ? "" : (" T " + num(T[i])),
                          hc.empty() ? "" : (" htc " + num(hc[i])),
                          sl.empty() ? "" : (" s " + num(sl[i])),
                          zoned.empty()
                              ? "" : (" zone " + std::to_string(zoned[i])),
                          pAc.empty() ? "" : (" pA " + num(pAc[i])),
                          pTot.empty() ? "" : (" pT " + num(pTot[i])),
                          rhoAc.empty() ? "" : (" rhoA " + num(rhoAc[i])),
                          spdAc.empty() ? "" : (" aA " + num(spdAc[i])),
                          ep.empty() ? "" : (" p " + num(ep[i])),
                          hy.empty() ? "" : (" h " + num(hy[i])),
                          wx.empty() ? "" : (" wax " + num(wx[i])),
                          ws.empty() ? "" : (" waxSat " + num17(ws[i])),
                          fz.empty() ? "" : (" frz " + num17(fz[i])),
                          fzSat.empty() ? "" : (" frzSat " + num17(fzSat[i])
                                                + " frzSup "
                                                + num17(fzSup[i])),
                          de.empty() ? "" : (" dEff " + num(de[i])),
                          bl.empty() ? "" : (" blk " + num(bl[i])),
                          ph.empty() ? "" : (" phi " + num17(ph[i])),
                          az.empty() ? "" : (" asph " + num(az[i])),
                          sc.empty() ? "" : (" scale " + num(sc[i])),
                          scsi.empty()
                              ? "" : (" scaleSI " + num(scsi[i])
                                      + " scaleRate " + num(scrt[i])),
                          ent.empty() ? "" : (" entr " + num(ent[i])),
                          inh.empty() ? "" : (" inh " + num(inh[i])),
                          teq.empty() ? ""
                                      : (" Teq " + num(teq[i])
                                         + " dTsub " + num(dts[i])),
                          me.empty() ? "" : (" muEff " + num(me[i])),
                          ty.empty() ? "" : (" tauY " + num17(ty[i])),
                          te.empty() ? "" : (" tauE " + num17(te[i])),
                          ems.empty() ? "" : (" solid " + num17(ems[i])),
                          sa.empty() ? "" : (" sand " + num(sa[i])),
                          be.empty() ? "" : (" bed " + num(be[i])),
                          wt.empty() ? "" : (" wallT " + num(wt[i])),
                          ug.empty() ? ""
                                     : (" uG " + num(ug[i])
                                        + " uL " + num(ul[i])),
                          kdt.empty() ? "" : (" kdtsub " + num17(kdt[i])),
                          hd.empty() ? "" : (" hdep " + num17(hd[i])),
                          wp.empty() ? "" : (" wdep " + num17(wp[i])
                                             + " wdrv " + num17(wdrv[i])
                                             + " wT " + num17(wt17[i])),
                          sp.empty() ? "" : (" sdep " + num17(sp[i])
                                             + " somg " + num17(somg[i])
                                             + " sp " + num17(sp17[i])),
                          vc.empty() ? "" : (" vcrit " + num17(vc[i])),
                          wa.empty() ? ""
                                     : (" wA " + num17(wa[i])
                                        + " vW " + num17(vw[i])
                                        + " vO " + num17(vo[i])
                                        + " wS " + num17(wsl[i])),
                          wmv.empty() ? ""
                                      : (" vwm " + num17(wmv[i])
                                         + " wdp " + num17(wmp[i])
                                         + " wfw " + num17(wmf[i])
                                         + " wvl " + num17(wml[i])),
                          aO3.empty()
                              ? "" : (" aO " + num17(aO3[i])
                                      + " aW " + num17(wa[i])
                                      + " aG " + num17(aG3[i])),
                          su.empty() ? "" : (" susp " + num17(su[i])
                                             + " sandbed " + num17(sb[i])),
                          phTl.empty()
                              ? std::string()
                              : (" aPh " + num17(a[i])
                                 + " Tl " + num17(phTl[i])
                                 + " Tg " + num17(phTg[i])
                                 + " Tm " + num17(T[i])
                                 + " qpc " + num17(phQpc[i])
                                 + " gam " + num17(phGam[i])),
                          compositionReport(s, i),
                          blackOilReport(s, i), tabPvtCols(i));
                doc.addRow("cell",
                           { tNum(tNow), tNum(static_cast<double>(i)),
                             tNum(a[i]), tNum(w[i]), tNum(vsl[i]),
                             tNum(vsg[i]), optNumCell(T, i),
                             optNumCell(hc, i), optNumCell(sl, i),
                             optIntCell(zoned, i), optNumCell(pAc, i),
                             optNumCell(pTot, i), optNumCell(rhoAc, i),
                             optNumCell(spdAc, i), optNumCell(ep, i),
                             optNumCell(hy, i), optNumCell(wx, i),
                             optNumCell(ws, i), optNumCell(fz, i),
                             optNumCell(fzSat, i), optNumCell(fzSup, i),
                             optNumCell(de, i), optNumCell(bl, i),
                             optNumCell(ph, i), optNumCell(az, i),
                             optNumCell(sc, i), optNumCell(scsi, i),
                             optNumCell(scrt, i), optNumCell(ent, i),
                             optNumCell(inh, i), optNumCell(teq, i),
                             optNumCell(dts, i), optNumCell(me, i),
                             optNumCell(ty, i), optNumCell(te, i),
                             optNumCell(ems, i), optNumCell(sa, i),
                             optNumCell(be, i), optNumCell(wt, i),
                             optNumCell(ug, i), optNumCell(ul, i),
                             optNumCell(kdt, i), optNumCell(hd, i),
                             optNumCell(wp, i), optNumCell(wdrv, i),
                             optNumCell(wt17, i), optNumCell(sp, i),
                             optNumCell(somg, i), optNumCell(sp17, i),
                             optNumCell(vc, i), optNumCell(wa, i),
                             optNumCell(vw, i), optNumCell(vo, i),
                             optNumCell(wsl, i), optNumCell(wmv, i),
                             optNumCell(wmp, i), optNumCell(wmf, i),
                             optNumCell(wml, i), optNumCell(aO3, i),
                             aO3.empty() ? tNull() : tNum(wa[i]),
                             optNumCell(aG3, i), optNumCell(su, i),
                             optNumCell(sb, i),
                             phTl.empty() ? tNull() : tNum(a[i]),
                             optNumCell(phTl, i), optNumCell(phTg, i),
                             phTl.empty() ? tNull() : tNum(T[i]),
                             optNumCell(phQpc, i), optNumCell(phGam, i) });
                if (s.compositionOn())
                {
                    std::vector<TransientCell> row;
                    row.push_back(tNum(tNow));
                    row.push_back(tNum(static_cast<double>(i)));
                    appendCompositionCells(row, s, i);
                    doc.addRow("cellComposition", row);
                }
                if (s.blackOilOn())
                {
                    std::vector<TransientCell> row;
                    row.push_back(tNum(tNow));
                    row.push_back(tNum(static_cast<double>(i)));
                    appendBlackOilCells(row, s, i);
                    doc.addRow("cellBlackOil", row);
                }
                if (tabPvtReport)
                {
                    const TwoFluidPipe::CellTabulatedPvt tp
                        = s.cellTabulatedPvt(i);
                    if (tp.on)
                        doc.addRow("cellTabPvt",
                                   { tNum(tNow),
                                     tNum(static_cast<double>(i)),
                                     tNum(aTab[i]), tNum(gmTab[i]),
                                     tNum(tp.p), tNum(tp.rhoG),
                                     tNum(tp.rhoL), tNum(tp.muL),
                                     tNum(tp.muG) });
                }
                if (!hmReg.empty())
                {
                    log::info("htcMap ", i, " regime ", hmReg[i],
                              " pattern ", hmPat[i]);
                    doc.addRow("htcMap",
                               { tNum(tNow), tNum(static_cast<double>(i)),
                                 tNum(static_cast<double>(hmReg[i])),
                                 tNum(static_cast<double>(hmPat[i])) });
                }
                if (!tbub.empty())
                {
                    log::info("satFlash ", i, " bubble ", num17(tbub[i]),
                              " dew ", num17(tdew[i]));
                    doc.addRow("satFlash",
                               { tNum(tNow), tNum(static_cast<double>(i)),
                                 tNum(tbub[i]), tNum(tdew[i]) });
                }
                if (fcpReport)
                {
                    log::info("fcp ", i, " alpha ", num17(a[i]), " m ",
                              num17(gmFcp[i]), " T ", num17(T[i]),
                              " uG ", num17(ug[i]), " uL ", num17(ul[i]));
                    doc.addRow("fcp",
                               { tNum(tNow), tNum(static_cast<double>(i)),
                                 tNum(a[i]), tNum(gmFcp[i]), tNum(T[i]),
                                 tNum(ug[i]), tNum(ul[i]) });
                }
            }
            // 5.195 (G10 fix): the clamp that used to drop sand silently. It
            // prints only when it fired (the cumulative volume the transport
            // step found over-full and put into the bed), so an ordinary case
            // report is byte-identical to the pre-fix one.
            if (c.sandOn && s.sandClampToBed() > 0.0)
            {
                log::info("sandclamp vol ", num(s.sandClampToBed()));
                doc.addRow("sandclamp",
                           { tNum(tNow), tNum(s.sandClampToBed()) });
            }
            // 5.274: the AFT titration readout - one line per frame, absent
            // unless asphalteneTitration{} was declared.
            if (c.asphalteneTitrationOn)
            {
                const std::vector<double> tr = s.titrationReadout();
                log::info("titration V ", num17(tr[0]), " w ", num17(tr[1]));
                doc.addRow("titration",
                           { tNum(tNow), tNum(tr[0]), tNum(tr[1]) });
            }
            // 5.277: the synthetic periodic slug train statistics - one line
            // per frame, absent unless slugStats{} was declared.
            if (c.slugStatsOn)
            {
                const TwoFluidSlugStatsReadout r = s.slugStatsReadout();
                log::info("slugstat count ", r.count,
                          " first ", num17(r.firstT), " last ",
                          num17(r.lastT), " period ", num17(r.period),
                          " length ", num17(r.length), " freq ",
                          num17(r.frequency));
                doc.addRow("slugstat",
                           { tNum(tNow), tNum(static_cast<double>(r.count)),
                             tNum(r.firstT), tNum(r.lastT), tNum(r.period),
                             tNum(r.length), tNum(r.frequency) });
            }
            // 5.278: the sand production rate readout - one line per frame,
            // absent unless sandProduction{} was declared. rate, cum and the
            // `p` column print at full 17-digit precision (the 5.272-5.277
            // idiom: the 12-digit num() rounding would set a 5e-12 floor
            // under the checker's 1e-12 anchor), so the checker re-derives
            // drawdown, m'', the rate and the cumulative mass exactly;
            // maxSeg ties go to the lowest index.
            if (c.sandProductionOn)
            {
                const std::vector<double> spp
                    = s.cellSandProductionPressure();
                std::string line = "sandprod t " + num(s.time())
                    + " rate " + num17(s.sandProductionRate())
                    + " maxSeg " + std::to_string(s.sandProductionMaxSeg())
                    + " cum " + num17(s.sandProductionCum());
                for (std::size_t i = 0; i < spp.size(); ++i)
                    line += (i == 0 ? " p " : " ") + num17(spp[i]);
                log::info(line);
                doc.addRow("sandprod",
                           { tNum(tNow), tNum(s.sandProductionRate()),
                             tNum(static_cast<double>(
                                 s.sandProductionMaxSeg())),
                             tNum(s.sandProductionCum()) });
                for (std::size_t i = 0; i < spp.size(); ++i)
                    doc.addRow("sandprodP",
                               { tNum(tNow), tNum(static_cast<double>(i)),
                                 tNum(spp[i]) });
            }
            // 5.187 (F-class): the transient risk report - one erosion line,
            // plus the hydrate (non-blocking) and corrosion lines when their
            // channels are declared. Pure readout: absent, nothing prints and
            // the frame is the untouched pre-5.187 report.
            if (c.riskOn)
            {
                const TwoFluidRiskReadout rk = s.riskReadout();
                log::info("risk erosion seg ", rk.erosionSeg,
                          " vm ", num(rk.erosionVm),
                          " rhom ", num(rk.erosionRhoM),
                          " velim ", num(rk.erosionVelim),
                          " ratio ", num(rk.erosionRatio),
                          " over ", rk.erosionOverCount,
                          rk.erosionRatio > 1.0 ? " OVER" : " OK");
                doc.addRow("riskErosion",
                           { tNum(tNow),
                             tNum(static_cast<double>(rk.erosionSeg)),
                             tNum(rk.erosionVm), tNum(rk.erosionRhoM),
                             tNum(rk.erosionVelim), tNum(rk.erosionRatio),
                             tNum(static_cast<double>(
                                 rk.erosionOverCount)),
                             tBool(rk.erosionRatio > 1.0) });
                if (rk.hydrateOn)
                {
                    log::info("risk hydrate seg ", rk.hydrateSeg,
                              " p ", num(rk.hydrateP),
                              " T ", num(rk.hydrateT),
                              " Teq ", num(rk.hydrateTeq),
                              " dTsub ", num(rk.hydrateSubcool),
                              " grade ", rk.hydrateGrade);
                    doc.addRow("riskHydrate",
                               { tNum(tNow),
                                 tNum(static_cast<double>(rk.hydrateSeg)),
                                 tNum(rk.hydrateP), tNum(rk.hydrateT),
                                 tNum(rk.hydrateTeq),
                                 tNum(rk.hydrateSubcool),
                                 tNum(static_cast<double>(rk.hydrateGrade)) });
                }
                if (rk.corrosionOn)
                {
                    log::info("risk corrosion co2 ", num(rk.co2Partial),
                              " h2s ", num(rk.h2sPartial),
                              " band ", rk.co2Band,
                              " sour ", rk.sour ? 1 : 0);
                    doc.addRow("riskCorrosion",
                               { tNum(tNow), tNum(rk.co2Partial),
                                 tNum(rk.h2sPartial),
                                 tNum(static_cast<double>(rk.co2Band)),
                                 tBool(rk.sour) });
                }
            }
            if (c.slugOn)
            {
                const std::vector<TwoFluidSlugBody> bodies = s.slugBodies();
                log::info("slug count ", bodies.size());
                doc.addRow("slugCount",
                           { tNum(tNow),
                             tNum(static_cast<double>(bodies.size())) });
                for (std::size_t k = 0; k < bodies.size(); ++k)
                {
                    log::info("slugbody ", k, " rear ",
                              num(bodies[k].rear), " front ",
                              num(bodies[k].front), " length ",
                              num(bodies[k].length), " inv ",
                              num(bodies[k].inventory));
                    doc.addRow("slugbody",
                               { tNum(tNow), tNum(static_cast<double>(k)),
                                 tNum(bodies[k].rear),
                                 tNum(bodies[k].front),
                                 tNum(bodies[k].length),
                                 tNum(bodies[k].inventory) });
                }
            }
            if (c.slugTrackingOn)
            {
                // O2 (5.161): the live Lagrangian slugs (state lines, one
                // per object) followed by the event journal lines not yet
                // reported; the event token separates the two kinds
                const std::vector<TwoFluidSlugTrack>& objs = s.slugTracks();
                log::info("slugtrack count ", objs.size());
                doc.addRow("slugtrackCount",
                           { tNum(tNow),
                             tNum(static_cast<double>(objs.size())) });
                for (const TwoFluidSlugTrack& o : objs)
                {
                    log::info("slugtrack ", o.id, " t ", num(s.time()),
                              " xR ", num(o.xR), " xF ", num(o.xF), " L ",
                              num(o.xF - o.xR), " inv ", num(o.inv),
                              " uF ", num(o.uF), " uR ", num(o.uR),
                              " event NONE");
                    doc.addRow("slugtrack",
                               { tNum(tNow), tNum(static_cast<double>(o.id)),
                                 tNum(o.xR), tNum(o.xF),
                                 tNum(o.xF - o.xR), tNum(o.inv),
                                 tNum(o.uF), tNum(o.uR) });
                }
                const std::vector<TwoFluidSlugTrackEvent>& evs
                    = s.slugTrackEvents();
                for (; slugTrackCursor < evs.size(); ++slugTrackCursor)
                {
                    const TwoFluidSlugTrackEvent& e = evs[slugTrackCursor];
                    const char* kind = e.kind == 1 ? "GEN"
                                     : e.kind == 2 ? "MERGE" : "OUT";
                    // 5.474 (F1): accumulate the same journal entry the
                    // report below prints (GEN defines a slug's length and
                    // liquid inventory; MERGE/OUT count as events)
                    if (c.slugTracking.statsOut)
                    {
                        if (e.kind == 1)
                        {
                            if (slugGenCount == 0) slugFirstGenT = e.t;
                            slugLastGenT = e.t;
                            ++slugGenCount;
                            slugSumLength += e.xF - e.xR;
                            slugSumVolume += e.inv * slugArea;
                        }
                        else if (e.kind == 2) ++slugMergeCount;
                        else ++slugOutCount;
                    }
                    std::string line = "slugtrack " + std::to_string(e.id)
                        + " t " + num(e.t) + " xR " + num(e.xR)
                        + " xF " + num(e.xF) + " L " + num(e.xF - e.xR)
                        + " inv " + num(e.inv) + " uF " + num(e.uF)
                        + " uR " + num(e.uR) + " event " + kind;
                    if (e.kind == 3)
                        line += " out " + num(e.outVol) + " duration "
                              + num(e.duration);
                    log::info(line);
                    doc.addRow("slugtrackEvent",
                               { tNum(e.t), tNum(static_cast<double>(e.id)),
                                 tNum(e.xR), tNum(e.xF),
                                 tNum(e.xF - e.xR), tNum(e.inv),
                                 tNum(e.uF), tNum(e.uR), tText(kind),
                                 e.kind == 3 ? tNum(e.outVol) : tNull(),
                                 e.kind == 3 ? tNum(e.duration) : tNull() });
                }
                // 5.474 (F1): the SLUGCALC statistics surface - Mean Slug
                // Volume (inv * bore area at GEN), Mean Slug Length (L at
                // GEN) and Slug Frequency ((gen-1)/(t_last - t_first), the
                // 5.277 period idiom) over the event ledger. Opt-in via
                // slugTracking{ statsOut true; }; absent otherwise.
                if (c.slugTracking.statsOut)
                {
                    const double meanVol =
                        slugGenCount > 0 ? slugSumVolume / slugGenCount : 0.0;
                    const double meanLen =
                        slugGenCount > 0 ? slugSumLength / slugGenCount : 0.0;
                    const double span = slugLastGenT - slugFirstGenT;
                    const double freq = (slugGenCount >= 2 && span > 0)
                                            ? (slugGenCount - 1) / span
                                            : 0.0;
                    log::info("slugStats t ", num(s.time()), " gen ",
                              slugGenCount, " merge ", slugMergeCount,
                              " out ", slugOutCount, " meanVolume ",
                              num17(meanVol), " meanLength ",
                              num17(meanLen), " freq ", num17(freq));
                    doc.addRow("slugStats",
                               { tNum(tNow),
                                 tNum(static_cast<double>(slugGenCount)),
                                 tNum(static_cast<double>(slugMergeCount)),
                                 tNum(static_cast<double>(slugOutCount)),
                                 tNum(meanVol), tNum(meanLen),
                                 tNum(freq) });
                }
            }
            if (c.slugCaptureOn)
            {
                // 5.533 (SLUGCAP): live captured slugs (one state line per
                // body), the event journal lines not yet reported, and the
                // cumulative capture statistics on `slugcapStats`
                const std::vector<TwoFluidSlugCap>& objs = s.slugCaps();
                double liveCap = 0, liveShed = 0, liveLen = 0, liveVol = 0;
                double liveHol = 0, liveSpd = 0;
                for (const TwoFluidSlugCap& o : objs)
                {
                    log::info("slugcap ", o.id, " t ", num(s.time()),
                              " xR ", num17(o.xR), " xF ", num17(o.xF),
                              " L ", num17(o.length), " inv ", num17(o.inv),
                              " holdup ", num17(o.holdup), " uF ",
                              num17(o.uF), " uR ", num17(o.uR), " cap ",
                              num17(o.captured), " shed ", num17(o.shed),
                              " event NONE");
                    doc.addRow("slugcap",
                               { tNum(tNow), tNum(static_cast<double>(o.id)),
                                 tNum(o.xR), tNum(o.xF), tNum(o.length),
                                 tNum(o.inv), tNum(o.holdup), tNum(o.uF),
                                 tNum(o.uR), tNum(o.captured),
                                 tNum(o.shed) });
                    liveCap += o.captured;
                    liveShed += o.shed;
                    liveLen += o.length;
                    liveVol += o.inv;
                    liveHol += o.holdup;
                    liveSpd += o.uF;
                }
                const std::vector<TwoFluidSlugCapEvent>& evs
                    = s.slugCapEvents();
                for (; slugCapCursor < evs.size(); ++slugCapCursor)
                {
                    const TwoFluidSlugCapEvent& e = evs[slugCapCursor];
                    const char* kind = e.kind == 1 ? "INIT"
                                     : e.kind == 2 ? "MERGE"
                                     : e.kind == 3 ? "OUT" : "DISSOLVE";
                    if (e.kind == 1)
                    {
                        if (slugCapInit == 0) slugCapFirstInitT = e.t;
                        slugCapLastInitT = e.t;
                        ++slugCapInit;
                    }
                    else if (e.kind == 2) ++slugCapMerge;
                    else if (e.kind == 3)
                    {
                        ++slugCapOut;
                        slugCapOutVol += e.outVol;
                    }
                    else ++slugCapDissolve;
                    std::string line = "slugcap " + std::to_string(e.id)
                        + " t " + num(e.t) + " xR " + num17(e.xR)
                        + " xF " + num17(e.xF) + " L " + num17(e.length)
                        + " inv " + num17(e.inv) + " holdup "
                        + num17(e.holdup) + " uF " + num17(e.uF)
                        + " uR " + num17(e.uR) + " cap "
                        + num17(e.captured) + " shed " + num17(e.shed)
                        + " event " + kind;
                    if (e.kind == 3)
                        line += " out " + num17(e.outVol) + " duration "
                              + num17(e.duration);
                    else if (e.kind == 4)
                        line += " duration " + num17(e.duration);
                    log::info(line);
                    doc.addRow("slugcapEvent",
                               { tNum(e.t), tNum(static_cast<double>(e.id)),
                                 tNum(e.xR), tNum(e.xF), tNum(e.length),
                                 tNum(e.inv), tNum(e.holdup), tNum(e.uF),
                                 tNum(e.uR), tNum(e.captured), tNum(e.shed),
                                 tText(kind),
                                 e.kind == 3 ? tNum(e.outVol) : tNull(),
                                 (e.kind == 3 || e.kind == 4)
                                     ? tNum(e.duration) : tNull() });
                }
                if (!objs.empty())
                {
                    const double invN = 1.0 / objs.size();
                    liveLen *= invN;
                    liveVol *= invN;
                    liveHol *= invN;
                    liveSpd *= invN;
                }
                const double span = slugCapLastInitT - slugCapFirstInitT;
                const double freq = (slugCapInit >= 2 && span > 0)
                                        ? (slugCapInit - 1) / span : 0.0;
                log::info("slugcapStats t ", num(s.time()), " live ",
                          objs.size(), " init ", slugCapInit, " merge ",
                          slugCapMerge, " dissolve ", slugCapDissolve,
                          " out ", slugCapOut, " meanLength ",
                          num17(liveLen), " meanVolume ", num17(liveVol),
                          " meanHoldup ", num17(liveHol), " meanSpeed ",
                          num17(liveSpd), " cap ", num17(liveCap),
                          " shed ", num17(liveShed), " freq ", num17(freq),
                          " outVol ", num17(slugCapOutVol));
                doc.addRow("slugcapStats",
                           { tNum(tNow),
                             tNum(static_cast<double>(objs.size())),
                             tNum(static_cast<double>(slugCapInit)),
                             tNum(static_cast<double>(slugCapMerge)),
                             tNum(static_cast<double>(slugCapDissolve)),
                             tNum(static_cast<double>(slugCapOut)),
                             tNum(liveLen), tNum(liveVol), tNum(liveHol),
                             tNum(liveSpd), tNum(liveCap), tNum(liveShed),
                             tNum(freq), tNum(slugCapOutVol) });
            }
            if (c.purgeWaveOn)
            {
                // O3 (5.162): the purge wave state line every frame (the
                // phase token is NONE while the column accumulates) and the
                // TRIGGER/COMPLETE journal lines not yet reported, same
                // cursor idiom as slugtrack; COMPLETE adds the cycle
                // accounting (out pulse volume, duration, period)
                const TwoFluidPurgeState& ps = s.purgeState();
                const char* ph = ps.phase == 1 ? "TRIGGER"
                             : ps.phase == 2 ? "PROPAGATE"
                             : ps.phase == 3 ? "COMPLETE" : "NONE";
                log::info("purge t ", num(s.time()), " phase ", ph,
                          " x_wave ", num(ps.xWave), " u_wave ",
                          num(ps.uWave), " cap ", num(ps.capPressure),
                          " pbase ", num(ps.basePressure), " head ",
                          num(ps.head), " cycles ", ps.cycles, " out ",
                          num(ps.outVol));
                doc.addRow("purge",
                           { tNum(tNow), tText(ph), tNum(ps.xWave),
                             tNum(ps.uWave), tNum(ps.capPressure),
                             tNum(ps.basePressure), tNum(ps.head),
                             tNum(static_cast<double>(ps.cycles)),
                             tNum(ps.outVol) });
                const std::vector<TwoFluidPurgeEvent>& evs = s.purgeEvents();
                for (; purgeCursor < evs.size(); ++purgeCursor)
                {
                    const TwoFluidPurgeEvent& e = evs[purgeCursor];
                    std::string line = "purge t " + num(e.t) + " x_wave "
                        + num(e.xWave) + " head " + num(e.head) + " cap "
                        + num(e.capPressure) + " phase "
                        + (e.kind == 1 ? "TRIGGER" : "COMPLETE");
                    if (e.kind == 2)
                        line += " cycle " + std::to_string(e.cycle)
                              + " out " + num(e.outVol) + " duration "
                              + num(e.duration) + " period " + num(e.period);
                    log::info(line);
                    doc.addRow("purgeEvent",
                               { tNum(e.t), tNum(e.xWave), tNum(e.head),
                                 tNum(e.capPressure),
                                 tText(e.kind == 1 ? "TRIGGER" : "COMPLETE"),
                                 e.kind == 2
                                     ? tNum(static_cast<double>(e.cycle))
                                     : tNull(),
                                 e.kind == 2 ? tNum(e.outVol) : tNull(),
                                 e.kind == 2 ? tNum(e.duration) : tNull(),
                                 e.kind == 2 ? tNum(e.period) : tNull() });
                }
            }
            if (c.piggingOn)
            {
                // E6 (5.176): one pig state line per sampled frame (RUN while
                // travelling, NONE after arrival) and each ARRIVE journal line
                // once, even between frames -- the same cursor idiom as the
                // slug tracking / purge reports.
                const TwoFluidPigState& ps = s.pigState();
                log::info("pig t ", num(s.time()), " x ", num(ps.x),
                          " v ", num(ps.v), " holdupFront ",
                          num(ps.holdupFront), " outVol ", num(ps.outVol),
                          " event ", ps.arrived ? "NONE" : "RUN");
                doc.addRow("pig",
                           { tNum(tNow), tNum(ps.x), tNum(ps.v),
                             tNum(ps.holdupFront), tNum(ps.outVol),
                             tBool(ps.arrived) });
                const std::vector<TwoFluidPigEvent>& evs = s.pigEvents();
                for (; pigCursor < evs.size(); ++pigCursor)
                {
                    const TwoFluidPigEvent& e = evs[pigCursor];
                    log::info("pig t ", num(e.t), " x ", num(e.x),
                              " v ", num(e.v), " holdupFront ",
                              num(e.holdupFront), " outVol ", num(e.outVol),
                              " event ARRIVE");
                    doc.addRow("pigArrivals",
                               { tNum(e.t), tNum(e.x), tNum(e.v),
                                 tNum(e.holdupFront), tNum(e.outVol) });
                }
            }
            if (c.terrainOn)
            {
                const std::vector<TwoFluidTerrainDip> dips = s.terrainDips();
                log::info("terrain count ", dips.size());
                doc.addRow("terrainCount",
                           { tNum(tNow),
                             tNum(static_cast<double>(dips.size())) });
                for (std::size_t k = 0; k < dips.size(); ++k)
                {
                    log::info("terrain dip ", k, " s ",
                              num(dips[k].position), " depth ",
                              num(dips[k].depth), " len ",
                              num(dips[k].basinLength), " inv ",
                              num(dips[k].inventory), " cap ",
                              num(dips[k].capacity), " fill ",
                              num(dips[k].fill), " head ",
                              num(dips[k].head),
                              dips[k].slugReady ? " SLUG-READY" : " POOLING");
                    doc.addRow("terrainDip",
                               { tNum(tNow), tNum(static_cast<double>(k)),
                                 tNum(dips[k].position), tNum(dips[k].depth),
                                 tNum(dips[k].basinLength),
                                 tNum(dips[k].inventory),
                                 tNum(dips[k].capacity), tNum(dips[k].fill),
                                 tNum(dips[k].head),
                                 tBool(dips[k].slugReady) });
                }
            }
            if (c.terrainOn && c.terrain.slugVelocity > 0)
            {
                const std::vector<TwoFluidTerrainSlug> slugs = s.terrainSlugs();
                log::info("terrain deposits ", s.terrainDeposits());
                doc.addRow("terrainDeposits",
                           { tNum(tNow),
                             tNum(static_cast<double>(s.terrainDeposits())) });
                for (std::size_t k = 0; k < slugs.size(); ++k)
                {
                    // the pre-5.455 byte order stands: the dynamicUs tail is
                    // emitted exactly as before, and the mechanistic / exchange
                    // columns appear only when those laws are declared
                    std::string tail;
                    if (c.terrain.dynamicUs)
                        tail = " us " + num(slugs[k].velocity)
                             + " pcap " + num(slugs[k].capPressure)
                             + " cfront " + num(slugs[k].calcFront);
                    else if (c.terrain.migrate == 1)
                        tail = " us " + num17(slugs[k].velocity)
                             + " c0uM " + num17(slugs[k].advective)
                             + " uj " + num17(slugs[k].drift)
                             + " xv " + num17(slugs[k].xViscosity)
                             + " cfront " + num(slugs[k].calcFront);
                    if (c.terrain.exchange)
                        tail += " pick " + num17(slugs[k].picked)
                              + " dep " + num17(slugs[k].deposited)
                              + " af " + num17(slugs[k].sweepAlpha)
                              + " uf " + num17(slugs[k].sweepVelocity)
                              + " psum " + num17(slugs[k].pickSum)
                              + " dsum " + num17(slugs[k].depSum);
                    log::info("terrain slug ", k, " front ",
                              num(slugs[k].front), " vol ",
                              num(slugs[k].volume), " from ",
                              num(slugs[k].capturedFrom), tail,
                              slugs[k].active ? " ACTIVE" : " IDLE");
                    std::vector<TransientCell> row;
                    row.push_back(tNum(tNow));
                    row.push_back(tNum(static_cast<double>(k)));
                    row.push_back(tNum(slugs[k].front));
                    row.push_back(tNum(slugs[k].volume));
                    row.push_back(tNum(slugs[k].capturedFrom));
                    if (c.terrain.dynamicUs)
                    {
                        row.push_back(tNum(slugs[k].velocity));
                        row.push_back(tNum(slugs[k].capPressure));
                        row.push_back(tNum(slugs[k].calcFront));
                    }
                    else if (c.terrain.migrate == 1)
                    {
                        row.push_back(tNum(slugs[k].velocity));
                        row.push_back(tNum(slugs[k].advective));
                        row.push_back(tNum(slugs[k].drift));
                        row.push_back(tNum(slugs[k].xViscosity));
                        row.push_back(tNum(slugs[k].calcFront));
                    }
                    if (c.terrain.exchange)
                    {
                        row.push_back(tNum(slugs[k].picked));
                        row.push_back(tNum(slugs[k].deposited));
                        row.push_back(tNum(slugs[k].sweepAlpha));
                        row.push_back(tNum(slugs[k].sweepVelocity));
                        row.push_back(tNum(slugs[k].pickSum));
                        row.push_back(tNum(slugs[k].depSum));
                    }
                    row.push_back(tBool(slugs[k].active));
                    doc.addRow("terrainSlug", row);
                }
            }
            if (!T.empty())
            {
                log::info("thermal: qWall ", num(s.wallHeatRate()),
                          " qInlet ", num(s.inletHeatRate()));
                doc.addRow("thermal",
                           { tNum(tNow), tNum(s.wallHeatRate()),
                             tNum(s.inletHeatRate()) });
            }
            if (c.thermalOn && c.thermal.phaseThermalOn)
            {
                log::info("phaseThermal: qPhase ",
                          num17(s.phaseHeatRate()));
                doc.addRow("phaseThermal",
                           { tNum(tNow), tNum(s.phaseHeatRate()) });
            }
            if (c.formationOn)
            {
                log::info("formation: qFar ", num(s.formationHeatRate()),
                          " qIntake ", num(s.formationIntakeRate()),
                          " qStore ", num(s.formationStorageRate()),
                          " farRise ", num(s.formationFarRise()));
                doc.addRow("formation",
                           { tNum(tNow), tNum(s.formationHeatRate()),
                             tNum(s.formationIntakeRate()),
                             tNum(s.formationStorageRate()),
                             tNum(s.formationFarRise()) });
                if (c.formation.semiInfinite)
                {
                    // probes of the E1 implementation itself; the checker
                    // weighs these against an independent quadrature.
                    const double e0p1 = exponentialIntegralE1(0.1);
                    const double e1 = exponentialIntegralE1(1.0);
                    const double e10 = exponentialIntegralE1(10.0);
                    const double e50 = exponentialIntegralE1(50.0);
                    log::info("formation e1: 0.1 ",
                              num(e0p1),
                              " 1 ", num(e1),
                              " 10 ", num(e10),
                              " 50 ", num(e50));
                    doc.addRow("formationE1",
                               { tNum(tNow), tNum(e0p1), tNum(e1),
                                 tNum(e10), tNum(e50) });
                }
                for (int i = 0; i < s.sections(); ++i)
                {
                    const std::vector<double> fp = s.formationProfile(i);
                    std::string line = "form " + std::to_string(i);
                    for (std::size_t j = 0; j < fp.size(); ++j)
                        line += " " + num(fp[j]);
                    log::info(line);
                    for (std::size_t j = 0; j < fp.size(); ++j)
                        doc.addRow("form",
                                   { tNum(tNow),
                                     tNum(static_cast<double>(i)),
                                     tNum(static_cast<double>(j)),
                                     tNum(fp[j]) });
                }
            }
        };

        emit(sim);
        if (!adaptive)
        {
            for (int i = 1; i <= nSteps; ++i)
            {
                sim.step(dt);
                if (i % report == 0 || i == nSteps) emit(sim);
            }
            log::info("twoFluid solved: steps=", nSteps);
            doc.status.steps = nSteps;
            doc.status.finalTime = sim.time();
            doc.status.completed = true;
            if (!jsonPath.empty()) doc.write(jsonPath);
            return 0;
        }
        {
            double tNext = std::min(dt, dtMax);
            int stepNo = 0;
            const double tEnd = endTime;
            while (sim.time() < tEnd - 1e-12 * std::max(1.0, tEnd))
            {
                if (stepNo >= 10000000)
                    cfFatal("twoFluid time: adaptive stepping exceeded"
                            " 10000000 steps - raise dtMin/cfl or shorten"
                            " endTime");
                double h = std::min(tNext, tEnd - sim.time());
                if (!(h > 1e-15 * std::max(1.0, tEnd)))
                {
                    // absorb a tiny residual by one last clipped step only
                    // when its Courant bound is satisfied
                    if (!(h > 0.0)) break;
                }
                sim.step(h);
                ++stepNo;
                if (stepNo % report == 0
                    || sim.time() >= tEnd - 1e-12 * std::max(1.0, tEnd))
                    emit(sim);
                tNext = sim.cflTimeStep(cflTarget, dtMin, dtMax);
            }
            log::info("twoFluid solved: steps=", stepNo);
            doc.status.steps = stepNo;
            doc.status.finalTime = sim.time();
            doc.status.completed = true;
            if (!jsonPath.empty()) doc.write(jsonPath);
            return 0;
        }
    }
    catch (const std::exception& e)
    {
        log::error("1d-twofluid: ", e.what());
        return 1;
    }
}
