#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/1d/Transient.h"
#include "cf/1d/TransientResultJson.h"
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

// 5.474 (F2): full double precision for the netControl readout, so the
// checker re-derives the PID update exactly without the 12-digit floor.
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

// 5.538 (LOOPDYN): the general-loop fully-distributed transient march. Runs
// only when the case declares a top-level loopDyn{} block; every other case
// never enters here, so the lumped march stays byte for byte.
int runLoopDyn(const TransientCase& c, const TransientTimeControls& tc,
               const Dictionary& caseDict)
{
    if (!(tc.dt > 0) || !(tc.endTime > 0))
    {
        log::error("loopDyn: dt and endTime must both be positive");
        return 1;
    }
    if (tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0 || tc.stepAgain
        || tc.dtMaxScheduleOn || tc.dtMinScheduleOn)
    {
        log::error("loopDyn: adaptive time controls (cfl/dpMax/massFactor/"
                   "stepAgain/dt schedules) are not supported by the"
                   " distributed loop solver: fixed dt only");
        return 1;
    }
    if (!tc.endController.empty())
    {
        log::error("loopDyn: endController is not supported by the"
                   " distributed loop solver (no pipe controllers)");
        return 1;
    }
    if (caseDict.has("checkpoint"))
    {
        log::error("loopDyn: checkpoint/restart is not supported by the"
                   " distributed loop solver");
        return 1;
    }
    // 5.732 (TRJSON): the unified transient result document is recorded by
    // the lumped/adaptive march; the distributed loop solver has no schema of
    // its own yet, so a declared json output is refused loud instead of being
    // silently dropped.
    if (caseDict.has("output"))
    {
        const Dictionary& od = caseDict.getDict("output");
        if (!od.getWordOr("json", "").empty())
        {
            log::error("loopDyn: output json is not supported by the"
                       " distributed loop solver");
            return 1;
        }
    }
    if (tc.startTime > 0)
    {
        if (!(tc.startTime < tc.endTime))
        {
            log::error("loopDyn: startTime must be below endTime");
            return 1;
        }
        log::info("loopDyn startTime: ", num(tc.startTime));
    }
    DistributedLoop sim(c);
    sim.setStartTime(tc.startTime);
    // 5.737 (LOOP2P): announce the opt-in two-phase mixture (its rhoL/rhoG/
    // muL/muG and the alpha0 every inheriting node/pipe starts from).
    if (sim.twoFluidOn())
        log::info("loopDyn twoFluid: rhoL ", num17(c.loopDyn.rhoL),
                  " rhoG ", num17(c.loopDyn.rhoG), " muL ",
                  num17(c.loopDyn.muL), " muG ", num17(c.loopDyn.muG),
                  " alpha0 ", num17(c.loopDyn.alpha0));
    if (sim.steadyInitRan())
        log::info("loopSteady residual ", num17(sim.steadyResidual()),
                  " iterations ", sim.steadyIterations());
    log::info("loopDyn: ", sim.nodeNames().size(), " nodes, ",
              sim.pipeNames().size(), " pipes, ", sim.faceCount(),
              " faces, ", sim.cellCount(), " cells, dt=", num(tc.dt),
              " endTime=", num(tc.endTime));

    auto emit = [&](const DistributedLoop& s)
    {
        log::info("t ", num(s.time()));
        for (const LoopNodeReadout& r : s.nodeReadouts())
            log::info("loopNode ", r.name, " p ", num17(r.pressure));
        for (const LoopPipeReadout& r : s.pipeReadouts())
        {
            std::ostringstream os;
            os << std::setprecision(17);
            os << "loopPipe " << r.name << " sections " << r.sections
               << " q";
            for (double v : r.faceFlow) os << ' ' << v;
            os << " p";
            for (double v : r.cellPressure) os << ' ' << v;
            log::info(os.str());
            // 5.737 (LOOP2P): the per-cell holdups, only on twoFluid cases
            // (cellAlpha is empty otherwise, so single-phase rows are byte
            // for byte).
            if (!r.cellAlpha.empty())
            {
                std::ostringstream as;
                as << std::setprecision(17);
                as << "loopAlpha " << r.name;
                for (double v : r.cellAlpha) as << ' ' << v;
                log::info(as.str());
            }
        }
    };

    const int report = tc.reportEvery > 0 ? tc.reportEvery : 1;
    const long long totalSteps = static_cast<long long>(
        std::ceil((tc.endTime - tc.startTime) / tc.dt - 1e-9));
    const long long nSteps = std::max(0LL, totalSteps);
    emit(sim);
    for (long long i = 1; i <= nSteps; ++i)
    {
        const double tPrev =
            tc.startTime
            + std::min((i - 1) * tc.dt, tc.endTime - tc.startTime);
        const double h = std::min(tc.dt, tc.endTime - tPrev);
        const double res = sim.step(h);
        if (i % report == 0 || i == nSteps) emit(sim);
        if (!std::isfinite(res))
        {
            log::error("loopDyn: non-finite Newton residual at step ", i);
            return 1;
        }
    }
    log::info("loopDyn solved: steps=", nSteps);
    return 0;
}
// 5.732 (TRJSON): the 5.730 steady result document's transient sibling. The
// schema is declared once: the five core per-frame series are always written,
// and every optional readout family (the OLGA output groups the march emits
// only when the case declares their device) is declared too -- the writer
// omits an empty optional table, so the document carries exactly the families
// the case reported. Column keys mirror the printed token names; every cell is
// read from the same readout struct the line is printed from.
void declareTransientDoc(resultjson::TransientResultDoc& doc,
                         const TransientCase& c,
                         const TransientTimeControls& tc, bool adaptive)
{
    using namespace resultjson;
    doc.meta.nodes = static_cast<int>(c.nodes.size());
    doc.meta.pipes = static_cast<int>(c.pipes.size());
    doc.meta.dt = tc.dt;
    doc.meta.endTime = tc.endTime;
    doc.meta.startTime = tc.startTime;
    doc.meta.reportEvery = tc.reportEvery > 0 ? tc.reportEvery : 1;
    doc.meta.adaptive = adaptive;
    doc.meta.energy = c.energyOn;

    const auto series = [&](const char* name, bool always,
                            const std::vector<TransientColumn>& cols)
    { doc.declare(name, always, false, cols); };
    const auto events = [&](const char* name,
                            const std::vector<TransientColumn>& cols)
    { doc.declare(name, false, true, cols); };

    // ---- always present per-frame core ------------------------------------
    series("nodes", true,
        { tCol("t", "time", "s"), tCol("node", "node", ""),
          tCol("p", "pressure", "Pa"), tCol("alpha", "liquidFraction", ""),
          tCol("hydrate", "hydrateFraction", ""),
          tCol("T", "temperature", "K") });
    series("pipes", true,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("q", "flowRate", "m3/s"),
          tCol("dpConv", "convectiveDrop", "Pa"),
          tCol("staticHold", "staticHold", ""),
          tCol("sssvK", "sssvLossCoefficient", ""),
          tCol("sssvSealed", "sssvSealed", ""),
          tCol("chokeK", "chokeLossCoefficient", ""),
          tCol("espSpeed", "espSpeedRatio", ""),
          tCol("espHead", "espHead", "m") });
    series("volumes", true,
        { tCol("t", "time", "s"), tCol("node", "node", ""),
          tCol("volume", "volume", "m3"), tCol("hol", "liquidHoldup", ""),
          tCol("behyd", "hydrateFraction", ""),
          tCol("al", "voidFraction", "") });
    series("branches", true,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("dpbr", "branchDrop", "Pa"),
          tCol("dpfbr", "frictionDrop", "Pa"),
          tCol("dpgbr", "gravityDrop", "Pa"),
          tCol("dpabr", "additionalDrop", "Pa"),
          tCol("meanptbrct", "meanPressure", "Pa"),
          tCol("totrho", "mixtureDensity", "kg/m3"),
          tCol("totmass", "mass", "kg") });
    series("global", true,
        { tCol("t", "time", "s"), tCol("rmlgt", "totalMass", "kg"),
          tCol("rmtot0", "initialMass", "kg"),
          tCol("rmdel", "relativeMassChange", ""),
          tCol("absMassErr", "absoluteMassError", "kg"),
          tCol("relMassErr", "relativeMassError", ""),
          tCol("nintgr", "stepsCommitted", ""),
          tCol("volgbl", "volumeBalanceError", ""),
          tCol("ht", "stepSize", "s") });

    // ---- optional readout families (printed only when declared) -----------
    series("reservoir", false,
        { tCol("t", "time", "s"), tCol("name", "reservoir", ""),
          tCol("node", "node", ""), tCol("q", "influx", "m3/s"),
          tCol("gasq", "gasInflux", "m3/s"),
          tCol("vol", "cumulativeVolume", "m3"),
          tCol("gasvol", "cumulativeGasVolume", "m3"),
          tCol("ub", "underbalanced", ""), tCol("dp", "underbalance", "Pa"),
          tCol("killmud", "killMudWeight", "kg/m3"),
          tCol("sidpp", "sidpp", "Pa") });
    series("reservoirDep", false,
        { tCol("t", "time", "s"), tCol("name", "reservoir", ""),
          tCol("pressure", "porePressure", "Pa"),
          tCol("storage", "storage", "m3/Pa"),
          tCol("produced", "producedVolume", "m3") });
    series("station", false,
        { tCol("t", "time", "s"), tCol("name", "station", ""),
          tCol("node", "node", ""), tCol("level", "level", "m"),
          tCol("vliq", "liquidVolume", "m3"),
          tCol("vgas", "gasVolume", "m3"),
          tCol("qliq", "liquidOfftake", "m3/s"),
          tCol("qgas", "gasVent", "m3/s"),
          tCol("qcarry", "carryOverRate", "m3/s"),
          tCol("cumliq", "cumulativeLiquid", "m3"),
          tCol("cumgas", "cumulativeGas", "m3"),
          tCol("cumcarry", "cumulativeCarryOver", "m3"),
          tCol("trip", "tripped", ""), tCol("alarm", "alarm", "") });
    series("stationMach", false,
        { tCol("t", "time", "s"), tCol("name", "stationMach", ""),
          tCol("pipe", "pipe", ""), tCol("kind", "kind", ""),
          tCol("units", "runningUnits", ""),
          tCol("speed", "speedRatio", ""), tCol("rise", "rise", "Pa"),
          tCol("recycle", "recycleFlow", "m3/s"),
          tCol("surge", "surge", ""), tCol("sealed", "sealed", "") });
    series("annulus", false,
        { tCol("t", "time", "s"), tCol("name", "annulus", ""),
          tCol("seg", "segment", ""), tCol("z", "depth", "m"),
          tCol("alphaG", "gasHoldup", ""), tCol("vM", "mixtureVelocity", "m/s"),
          tCol("p", "pressure", "Pa"), tCol("T", "temperature", "K"),
          tCol("dpf", "frictionDrop", "Pa") });
    series("bop", false,
        { tCol("t", "time", "s"), tCol("name", "bop", ""),
          tCol("pos", "ramPosition", ""), tCol("kv", "flowCoefficient", ""),
          tCol("q", "flowRate", "m3/s"), tCol("pTop", "topPressure", "Pa") });
    series("pig", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("x", "arcPosition", "m"), tCol("v", "velocity", "m/s"),
          tCol("front", "front", "m"), tCol("out", "outVolume", "m"),
          tCol("arrived", "arrived", "") });
    series("pigOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("zpig", "arcPosition", "m"),
          tCol("zzpig", "travelledDistance", "m"),
          tCol("upig", "velocity", "m/s"),
          tCol("upigavrg", "averageVelocity", "m/s"),
          tCol("remdist", "remainingDistance", "m"),
          tCol("remtime", "remainingTime", "s"),
          tCol("tlaunched", "timeSinceLaunch", "s"),
          tCol("status", "status", ""), tCol("mass", "mass", "kg"),
          tCol("dp", "pipeDrop", "Pa"), tCol("dyn", "dynamic", "") });
    series("tracerAge", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("slot", "slot", ""), tCol("age", "age", "s") });
    series("tracerOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("slot", "slot", ""), tCol("species", "species", ""),
          tCol("conc", "concentration", ""), tCol("age", "age", "s"),
          tCol("mass", "mass", "kg"), tCol("rate", "massRate", "kg/s") });
    series("ctrl", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("opening", "opening", ""), tCol("tripped", "tripped", ""),
          tCol("sent", "setpointOut", ""), tCol("selected", "selected", "") });
    series("ctrlOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("measvar", "measuredVariable", ""),
          tCol("pmcas", "pmcas", ""), tCol("setpvar", "setpointVariable", ""),
          tCol("errvar", "errorVariable", ""),
          tCol("intgvar", "integralVariable", ""),
          tCol("saturated", "saturated", ""),
          tCol("ratelimited", "rateLimited", ""),
          tCol("activated", "activated", ""), tCol("mode", "mode", "") });
    series("valveOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("kv", "lossCoefficient", ""), tCol("gvalve", "massFlow", "kg/s"),
          tCol("valvdp", "valveDrop", "Pa"),
          tCol("uvalve", "valveVelocity", "m/s"),
          tCol("pvalve", "valvePressure", "Pa"),
          tCol("arch", "boreArea", "m2") });
    series("leakOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("lmlkg", "cumulativeLeakMass", "kg"),
          tCol("gtleak", "leakMassRate", "kg/s"),
          tCol("qtleak", "leakVolumeRate", "m3/s"),
          tCol("ptleak", "leakPressure", "Pa"),
          tCol("wlleak", "leakMassFlux", "kg/(s m2)") });
    series("pumpOut", false,
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("pumpspeed", "speedRatio", ""),
          tCol("pumphead", "head", "m"), tCol("pumpdp", "pressureRise", "Pa"),
          tCol("pumpqt", "flowRate", "m3/s"),
          tCol("pumpgt", "massRate", "kg/s"),
          tCol("pumphp", "hydraulicPower", "W") });
    series("wellOut", false,
        { tCol("t", "time", "s"), tCol("name", "reservoir", ""),
          tCol("node", "node", ""), tCol("ptres", "porePressure", "Pa"),
          tCol("gtwell", "totalMassRate", "kg/s"),
          tCol("cggwell", "gasMassRate", "kg/s"),
          tCol("glwell", "liquidMassRate", "kg/s") });
    series("nodeOut", false,
        { tCol("t", "time", "s"), tCol("name", "reservoir", ""),
          tCol("node", "node", ""), tCol("ptbou", "boundaryPressure", "Pa"),
          tCol("gtbou", "totalMassRate", "kg/s"),
          tCol("ggbou", "gasMassRate", "kg/s"),
          tCol("glthlbou", "liquidMassRate", "kg/s"),
          tCol("dggdpb", "dGasMassRateDp", "kg/(s Pa)"),
          tCol("dglthldpb", "dLiquidMassRateDp", "kg/(s Pa)"),
          tCol("dpbdgg", "dpDGasMassRate", "Pa s/kg"),
          tCol("dpbdglthl", "dpDLiquidMassRate", "Pa s/kg") });
    series("sourceOut", false,
        { tCol("t", "time", "s"), tCol("src", "source", ""),
          tCol("node", "node", ""), tCol("q", "rate", "m3/s"),
          tCol("gtsour", "totalMassRate", "kg/s"),
          tCol("glsour", "liquidMassRate", "kg/s"),
          tCol("cggsour", "gasMassRate", "kg/s"),
          tCol("ptsour", "pressure", "Pa") });
    series("netControl", false,
        { tCol("t", "time", "s"), tCol("name", "netControl", ""),
          tCol("meas", "measured", ""), tCol("setpoint", "setpoint", ""),
          tCol("error", "error", ""), tCol("opening", "opening", "") });

    events("pigArrivals",
        { tCol("t", "time", "s"), tCol("pipe", "pipe", ""),
          tCol("x", "arcPosition", "m"), tCol("v", "velocity", "m/s"),
          tCol("front", "front", "m"), tCol("out", "outVolume", "m") });
    events("shutIn",
        { tCol("t", "time", "s"), tCol("kind", "kind", ""),
          tCol("name", "name", ""), tCol("phase", "phase", ""),
          tCol("value", "value", "") });
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-1d-transient <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const TransientCase c = loadTransientFromDict(caseDict);
        const TransientTimeControls tc = loadTransientControls(caseDict);

        // 5.732 (TRJSON): `output { json <path>; }` writes the unified
        // transient result document (TransientResultJson.h) from the same
        // readout structs the per-frame lines print from. File-only: stdout
        // stays byte-identical to a run without the block. Any other key in
        // the output block is refused loud rather than silently ignored.
        std::string jsonPath;
        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            for (const std::string& k : od.keys())
                if (k != "json")
                    cfFatal("transient output: unknown key '" + k
                            + "' (supported: json)");
            jsonPath = od.getWordOr("json", "");
        }

        // 5.538 (LOOPDYN): opt-in general-loop fully-distributed transient
        // solver; absent, the lumped march below is untouched.
        if (c.loopDyn.on)
            return runLoopDyn(c, tc, caseDict);

        log::info("transient: ", c.nodes.size(), " nodes, ", c.pipes.size(),
                  " pipes, dt=", num(tc.dt), " endTime=", num(tc.endTime));

        TransientNetwork sim(c);
        // 5.307 (STARTTIME): the march clock starts here; 0 (the default) is
        // the untouched trace bit for bit.
        sim.setStartTime(tc.startTime);

        // Say which wall law each momentum row is reading, and say it only where
        // one is declared: an undeclared case prints exactly what it printed
        // before, so the 5.48 claim that declaring n = 1, K = mu changes nothing
        // is testable on the output itself, not only on the numbers.
        for (std::size_t k = 0; k < sim.pipeNames().size(); ++k)
        {
            const label i = static_cast<label>(k);
            const double n = sim.pipeFlowIndex(i);
            if (n > 0)
            {
                log::info("pipe ", sim.pipeNames()[k], " wall-law flowIndex ",
                          num(n), " consistency ", num(sim.pipeConsistencyOf(i)));
            }
            // 5.49: the drop the static wall holds against, so the case file's
            // own drive can be compared with it on the output. The only pipe
            // that never says this is one with no threshold, so an undeclared
            // case still prints exactly what it printed before.
            const double thr = sim.pipeYieldThreshold(i);
            if (thr > 0)
            {
                log::info("pipe ", sim.pipeNames()[k], " static-hold threshold ",
                          num(thr));
            }
        }

        const int report = tc.reportEvery > 0 ? tc.reportEvery : 1;
        // 5.66 / C4: same bookkeeping as runTransient -- ceil(endTime/dt) with
        // a near-multiple tolerance, last step clamped to the remainder, and
        // the final state always emitted. A case whose endTime IS a multiple
        // of dt prints exactly what it printed before.
        if (!(tc.dt > 0) || !(tc.endTime > 0))
        {
            log::error("transient: dt and endTime must both be positive");
            return 1;
        }
        // 5.307: the clock origin, announced only when it moves -- an
        // untouched trace prints what it printed before.
        if (tc.startTime > 0)
        {
            if (!(tc.startTime < tc.endTime))
            {
                log::error("transient: startTime must be below endTime");
                return 1;
            }
            log::info("transient startTime: ", num(tc.startTime));
        }
        // 5.313 (ENDCONTROLLER): resolve the named pipe once. The name must
        // name a pipe carrying a controller; the march refuses otherwise.
        int endPipe = -1;
        if (!tc.endController.empty())
        {
            const std::vector<std::string>& names = sim.pipeNames();
            for (std::size_t k = 0; k < names.size(); ++k)
                if (names[k] == tc.endController)
                    endPipe = static_cast<int>(k);
            if (endPipe < 0 ||
                sim.pipeControllerKind(static_cast<label>(endPipe)) == 0)
            {
                log::error("transient: endController names no controlled "
                           "pipe: ", tc.endController);
                return 1;
            }
            log::info("transient endController: ", tc.endController);
        }
        // 5.68 / D5: cfl > 0 switches the loop to CFL-adaptive stepping --
        // the next dt is the Courant rule over the whole network, first step
        // is the case's own dt. Say so on the output so the reader sees which
        // march the t column is a record of; an undeclared case prints
        // exactly what it printed before. 5.303: the OLGA TUNING rate
        // criteria (pressure/preFactor, massFactor) join the switch -- any
        // one of them > 0 marches adaptive too, and the cfl line keeps its
        // exact 5.68 shape so an untouched trace prints what it printed
        // before.
        const bool adaptive = tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0;
        if (adaptive)
        {
            if (!(tc.dtMin > 0))
            {
                log::error("transient: adaptive stepping needs dtMin > 0");
                return 1;
            }
            if (tc.dtMax < tc.dtMin)
            {
                log::error("transient: dtMax must not be below dtMin");
                return 1;
            }
            if (tc.cfl > 0)
                log::info("transient adaptive: cfl ", num(tc.cfl), " dtMin ",
                          num(tc.dtMin), " dtMax ", num(tc.dtMax));
            if (tc.dpMax > 0 || tc.massFactor > 0)
            {
                log::info("transient adaptive rates: pressure ", num(tc.dpMax),
                          " preFactor ", num(tc.preFactor), " massFactor ",
                          num(tc.massFactor));
                if (tc.cfl <= 0)
                    log::info("transient adaptive: dtMin ", num(tc.dtMin),
                              " dtMax ", num(tc.dtMax));
            }
            // 5.305: the recompute rule, announced only when declared.
            if (tc.stepAgain)
                log::info("transient recompute: shrink ",
                          num(tc.stepAgainShrink), " max ", tc.stepAgainMax);
            // 5.306: the clamp tables, announced only when declared -- an
            // untouched trace prints what it printed before.
            if (tc.dtMaxScheduleOn || tc.dtMinScheduleOn)
                log::info("transient dt schedule: maxDt ",
                          tc.dtMaxScheduleT.size(), " points minDt ",
                          tc.dtMinScheduleT.size(), " points");
        }
        // 5.496 (RSTCHK): optional checkpoint/restart block:
        //   checkpoint { prefix "cp"; every 10; restartFrom "cp_000010.chk"; }
        // prefix writes <prefix>_<step:06>.chk at every `every`-th committed
        // step and at the final step; restartFrom resumes a committed state.
        // No block -> no extra parse, no extra output, unchanged trace.
        std::string cpPrefix, cpRestart;
        long long cpEvery = 1;
        long long cpBase = 0;
        if (caseDict.has("checkpoint"))
        {
            const Dictionary& cpd = caseDict.getDict("checkpoint");
            for (const std::string& k : cpd.keys())
            {
                if (k != "prefix" && k != "every" && k != "restartFrom")
                    cfFatal("transient checkpoint: unknown key '" + k + "'");
            }
            cpPrefix = cpd.getWordOr("prefix", "");
            cpRestart = cpd.getWordOr("restartFrom", "");
            if (cpd.has("every"))
            {
                const scalar ev = cpd.getScalar("every");
                if (!(ev >= 1.0) || ev != std::floor(ev))
                    cfFatal("transient checkpoint: every must be a positive integer");
                cpEvery = static_cast<long long>(ev);
            }
            if (cpd.has("every") && cpPrefix.empty())
                cfFatal("transient checkpoint: every requires prefix");
            if (cpPrefix.empty() && cpRestart.empty())
                cfFatal("transient checkpoint: needs prefix or restartFrom");
            if (!c.reservoirs.empty() || !c.annulus.empty() || !c.bops.empty()
                || !c.netControls.empty() || !c.sssvs.empty() || !c.chokes.empty()
                || !c.esps.empty() || !c.stations.empty() || !c.machs.empty())
                cfFatal("transient checkpoint: the v1 state snapshot does not"
                        " carry reservoir/annulus/bop/netControl/wellbore-device"
                        " state; remove that block or drop the checkpoint");
            for (const TransientPipeConfig& pc : c.pipes)
            {
                if (pc.controllerType != 0)
                    cfFatal("transient checkpoint: pipe '" + pc.name
                            + "' carries a controller; controller memory is not"
                            " part of the v1 snapshot");
                if (pc.leakOn)
                    cfFatal("transient checkpoint: pipe '" + pc.name
                            + "' carries a leak; its discharged mass is not part"
                            " of the v1 snapshot");
                if (pc.piggingOn)
                    cfFatal("transient checkpoint: pipe '" + pc.name
                            + "' carries a pig; pig position/front is not part"
                            " of the v1 snapshot");
                if (pc.coupledResistance != 0)
                    cfFatal("transient checkpoint: pipe '" + pc.name
                            + "' is coupled to an external partner; the partner"
                            " state is not part of the v1 snapshot");
            }
        }
        if (!cpRestart.empty())
        {
            const Checkpoint cp = Checkpoint::read(cpRestart);
            sim.readState(cp);
            cpBase = cp.integerOr("stepsCommitted", 0);
            log::info("transient checkpoint: restarted from ", cpRestart,
                      " t ", num(sim.time()), " steps ", cpBase);
        }
        auto writeCheckpoint = [&](long long step)
        {
            if (cpPrefix.empty()) return;
            std::ostringstream name;
            name << cpPrefix << '_' << std::setw(6) << std::setfill('0') << step
                 << ".chk";
            Checkpoint cp;
            sim.writeState(cp);
            cp.write(name.str());
            log::info("transient checkpoint: wrote ", name.str(), " step ", step,
                      " t ", num(sim.time()));
        };

        // 5.307: the span walked is endTime - startTime. 5.496: the fixed-dt
        // march counts absolute steps, so a restart walks the same step-indexed
        // clock (and the same clamped final dt) as the uninterrupted run.
        const double marchStart = sim.time();
        const long long totalSteps = static_cast<long long>(
            std::ceil((tc.endTime - tc.startTime) / tc.dt - 1e-9));
        const int nSteps = static_cast<int>(
            std::max(0LL, totalSteps - cpBase));

        // 5.190: the ARRIVE journal cursor, so an event prints once (the app's
        // own bookkeeping; the kernel journals each arrival exactly once).
        std::size_t pigEvPrinted = 0;
        std::size_t shutInPrinted = 0; // 5.405 (T5): the shut-in journal cursor
        // 5.732 (TRJSON): the result document recorder. Declared before the
        // emit lambda so every reported frame records the same readout structs
        // it prints; the writer omits an empty optional family, so the
        // document carries exactly the families the case reported.
        resultjson::TransientResultDoc doc;
        declareTransientDoc(doc, c, tc, adaptive);
        auto emit = [&](const TransientNetwork& s)
        {
            log::info("t ", num(s.time()));
            const double tNow = s.time();
            ++doc.status.frames;
            const std::vector<double> a = s.liquidFractions();
            const std::vector<double> h = s.hydrateFractions();
            // J4 (5.452): the node temperature column, only under energy{}
            const std::vector<double> tE = s.nodeTemperatures();
            for (std::size_t i = 0; i < s.nodeNames().size(); ++i)
            {
                if (tE.empty())
                    log::info("node ", s.nodeNames()[i], " p ",
                              num(s.pressure()[i]), " alpha ", num(a[i]),
                              " hydrate ", num(h[i]));
                else
                    log::info("node ", s.nodeNames()[i], " p ",
                              num(s.pressure()[i]), " alpha ", num(a[i]),
                              " hydrate ", num(h[i]), " T ", num(tE[i]));
                // 5.732: T is null when the energy{} block is absent (the
                // readout vector is empty, never a made-up temperature).
                doc.addRow("nodes",
                           { resultjson::tNum(tNow),
                             resultjson::tText(s.nodeNames()[i]),
                             resultjson::tNum(s.pressure()[i]),
                             resultjson::tNum(a[i]),
                             resultjson::tNum(h[i]),
                             resultjson::tNum(tE.empty() ? NAN : tE[i]) });
            }
            // 5.185: the well-control readout, one line per declared reservoir
            // (absent when the case declares none, so untouched traces print
            // exactly what they printed before).
            for (const ReservoirReadout& r : s.reservoirReadouts())
            {
                log::info("reservoir ", r.name, " node ", r.nodeName,
                          " q ", num(r.influx), " gasq ", num(r.gasInflux),
                          " vol ", num(r.volume), " gasvol ", num(r.gasVolume),
                          " ub ", r.underbalanced ? 1 : 0,
                          " dp ", num(r.underbalance),
                          " killmud ", num(r.killMudWeight),
                          " sidpp ", num(r.sidpp));
                doc.addRow("reservoir",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.name),
                             resultjson::tText(r.nodeName),
                             resultjson::tNum(r.influx),
                             resultjson::tNum(r.gasInflux),
                             resultjson::tNum(r.volume),
                             resultjson::tNum(r.gasVolume),
                             resultjson::tBool(r.underbalanced),
                             resultjson::tNum(r.underbalance),
                             resultjson::tNum(r.killMudWeight),
                             resultjson::tNum(r.sidpp) });
            }
            // 5.536 (WELLCOUP): the depleting reservoir's 17-digit state line
            // (only a reservoir that declares the material-balance keys
            // prints it, so every existing `reservoir` line and trace stays
            // byte-identical).
            for (const ReservoirReadout& r : s.reservoirReadouts())
            {
                if (!r.depleting) continue;
                log::info("reservoirDep ", r.name, " pressure ",
                          num17(r.pressure), " storage ", num17(r.storage),
                          " produced ", num17(r.volume));
                doc.addRow("reservoirDep",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.name),
                             resultjson::tNum(r.pressure),
                             resultjson::tNum(r.storage),
                             resultjson::tNum(r.volume) });
            }
            // 5.535 (STATIONVES): the station-vessel readout, one line per
            // declared station{} vessel (absent when the case declares none,
            // so untouched traces print exactly what they printed before). All
            // values are 17-digit so a checker re-derives the vessel's whole
            // trajectory -- level, holdup, off-take, vent, carry-over, trip --
            // from the printed rows alone.
            for (const StationReadout& sv : s.stationReadouts())
            {
                log::info("station ", sv.name, " node ", sv.nodeName,
                          " level ", num17(sv.level), " vliq ",
                          num17(sv.liquidVolume), " vgas ", num17(sv.gasVolume),
                          " qliq ", num17(sv.qLiq), " qgas ", num17(sv.qGas),
                          " qcarry ", num17(sv.qCarry), " cumliq ",
                          num17(sv.cumLiq), " cumgas ", num17(sv.cumGas),
                          " cumcarry ", num17(sv.cumCarry), " trip ",
                          sv.tripped ? 1 : 0, " alarm ",
                          sv.alarm ? 1 : 0);
                doc.addRow("station",
                           { resultjson::tNum(tNow),
                             resultjson::tText(sv.name),
                             resultjson::tText(sv.nodeName),
                             resultjson::tNum(sv.level),
                             resultjson::tNum(sv.liquidVolume),
                             resultjson::tNum(sv.gasVolume),
                             resultjson::tNum(sv.qLiq),
                             resultjson::tNum(sv.qGas),
                             resultjson::tNum(sv.qCarry),
                             resultjson::tNum(sv.cumLiq),
                             resultjson::tNum(sv.cumGas),
                             resultjson::tNum(sv.cumCarry),
                             resultjson::tBool(sv.tripped),
                             resultjson::tBool(sv.alarm) });
            }
            // 5.537 (STMACH): the station fluid-machinery readout, one line
            // per declared stationMach{} element (absent when the case
            // declares none, so untouched traces print exactly what they
            // printed before). The 17-digit state -- effective running units,
            // shaft speed, the curve rise the row charged, the latched
            // antisurge recycle -- with the surge and check-valve seal flags
            // lets a checker replay the whole machine march from the rows.
            for (const StationMachReadout& mm : s.machReadouts())
            {
                log::info("stationMach ", mm.name, " pipe ", mm.pipeName,
                          " kind ",
                          mm.kind == 0 ? "pump" : "compressor",
                          " units ", num17(mm.units), " speed ",
                          num17(mm.speed), " rise ", num17(mm.rise),
                          " recycle ", num17(mm.recycle), " surge ",
                          mm.surge ? 1 : 0, " sealed ",
                          mm.sealed ? 1 : 0);
                doc.addRow("stationMach",
                           { resultjson::tNum(tNow),
                             resultjson::tText(mm.name),
                             resultjson::tText(mm.pipeName),
                             resultjson::tText(mm.kind == 0 ? "pump"
                                                            : "compressor"),
                             resultjson::tNum(mm.units),
                             resultjson::tNum(mm.speed),
                             resultjson::tNum(mm.rise),
                             resultjson::tNum(mm.recycle),
                             resultjson::tBool(mm.surge),
                             resultjson::tBool(mm.sealed) });
            }
            // 5.226: the distributed well-control readout, one line per cell
            // of every declared annulus and one per declared BOP (absent when
            // the case declares none, so untouched traces print exactly what
            // they printed before).
            for (const AnnulusSegReadout& sg : s.annulusReadouts())
            {
                log::info("annulus ", sg.name, " seg ", sg.seg, " z ",
                          num(sg.z), " alphaG ", num(sg.alphaG), " vM ",
                          num(sg.vM), " p ", num(sg.p), " T ", num(sg.T),
                          " dpf ", num(sg.dpf));
                doc.addRow("annulus",
                           { resultjson::tNum(tNow),
                             resultjson::tText(sg.name),
                             resultjson::tNum(sg.seg),
                             resultjson::tNum(sg.z),
                             resultjson::tNum(sg.alphaG),
                             resultjson::tNum(sg.vM),
                             resultjson::tNum(sg.p),
                             resultjson::tNum(sg.T),
                             resultjson::tNum(sg.dpf) });
            }
            for (const BopReadout& b : s.bopReadouts())
            {
                log::info("bop ", b.name, " t ", num(b.t), " pos ", num(b.pos),
                          " kv ", num(b.kv), " q ", num(b.q),
                          " pTop ", num(b.pTop));
                doc.addRow("bop",
                           { resultjson::tNum(tNow),
                             resultjson::tText(b.name),
                             resultjson::tNum(b.pos),
                             resultjson::tNum(b.kv),
                             resultjson::tNum(b.q),
                             resultjson::tNum(b.pTop) });
            }
            const std::vector<double> q = s.pipeFlows();            for (std::size_t k = 0; k < q.size(); ++k)
            {
                log::info("pipe ", s.pipeNames()[k], " Q ", num(q[k]));
                // E7a: report the wellbore element's last-used state, so a
                // checker can re-derive it from the case text independently.
                // A case declaring none prints nothing here (untouched exact).
                // 5.190: the pig's kinematic state on this pipe's arc. One
                // line per declared pig, nothing on an undeclared case.
                for (const TransientPigState& pg : s.pigStates())
                {
                    if (pg.pipeName != s.pipeNames()[k]) continue;
                    log::info("pig ", pg.pipeName, " t ", num(s.time()),
                              " x ", num(pg.x), " v ", num(pg.v),
                              " front ", num(pg.front), " out ",
                              num(pg.outVol), " event ",
                              pg.arrived ? "ARRIVE" : "RUN");
                    doc.addRow("pig",
                               { resultjson::tNum(tNow),
                                 resultjson::tText(pg.pipeName),
                                 resultjson::tNum(pg.x),
                                 resultjson::tNum(pg.v),
                                 resultjson::tNum(pg.front),
                                 resultjson::tNum(pg.outVol),
                                 resultjson::tBool(pg.arrived) });
                }
                const int wb = s.pipeWellboreKind(static_cast<label>(k));
                if (wb == 1)
                {
                    log::info("pipe ", s.pipeNames()[k], " sssv K ",
                              num(s.pipeWellboreK(static_cast<label>(k))),
                              " sealed ",
                              s.pipeWellboreSealed(static_cast<label>(k)) ? 1 : 0);
                }
                else if (wb == 2)
                {
                    log::info("pipe ", s.pipeNames()[k], " choke K ",
                              num(s.pipeWellboreK(static_cast<label>(k))));
                }
                else if (wb == 3)
                {
                    log::info("pipe ", s.pipeNames()[k], " esp speed ",
                              num(s.pipeEspSpeed(static_cast<label>(k))),
                              " head ",
                              num(s.pipeEspHead(static_cast<label>(k))));
                }
                // The momentum-flux account the row charges, printed only for
                // a pipe whose case declares betaIn/betaOut (5.70): the value
                // is convective * q|q|, the same account a coupled app prints
                // as dpConv (5.42). A case that asks for nothing prints
                // nothing, so untouched traces are unchanged.
                if (s.pipeBetaInOf(static_cast<label>(k))
                        != s.pipeBetaOutOf(static_cast<label>(k)))
                {
                    const double cc = s.pipeConvectiveOf(static_cast<label>(k))
                                    * q[k] * std::abs(q[k]);
                    log::info("pipe ", s.pipeNames()[k], " dpConv ", num(cc));
                }
                // The latch the step that produced this sample started with: 1
                // means this rate is the row's own `Q = 0`, not the value a wall
                // law was solved for. At t 0 no step has been solved yet, so the
                // first sample reports 0 whether or not the drive can be held.
                if (s.pipeYieldThreshold(static_cast<label>(k)) > 0)
                {
                    log::info("pipe ", s.pipeNames()[k], " static hold ",
                              s.pipeHeld(static_cast<label>(k)) ? 1 : 0);
                }
                // 5.732: the pipe row of the result document -- q plus the
                // optional annotations the lines above carry, read from the
                // same accessors (null where the pipe carries none).
                {
                    const label kk = static_cast<label>(k);
                    const bool convOn =
                        s.pipeBetaInOf(kk) != s.pipeBetaOutOf(kk);
                    const bool holdOn = s.pipeYieldThreshold(kk) > 0;
                    doc.addRow(
                        "pipes",
                        { resultjson::tNum(tNow),
                          resultjson::tText(s.pipeNames()[k]),
                          resultjson::tNum(q[k]),
                          resultjson::tNum(convOn
                              ? s.pipeConvectiveOf(kk) * q[k] * std::abs(q[k])
                              : NAN),
                          holdOn ? resultjson::tBool(s.pipeHeld(kk))
                                 : resultjson::tNull(),
                          wb == 1 ? resultjson::tNum(s.pipeWellboreK(kk))
                                  : resultjson::tNull(),
                          wb == 1 ? resultjson::tBool(s.pipeWellboreSealed(kk))
                                  : resultjson::tNull(),
                          wb == 2 ? resultjson::tNum(s.pipeWellboreK(kk))
                                  : resultjson::tNull(),
                          wb == 3 ? resultjson::tNum(s.pipeEspSpeed(kk))
                                  : resultjson::tNull(),
                          wb == 3 ? resultjson::tNum(s.pipeEspHead(kk))
                                  : resultjson::tNull() });
                }
                // Increment 5 (OLGA extension): the controller's committed
                // opening and ESD trip latch, on its own line so the pipe row
                // stays byte-identical. Printed only for a modern controller
                // (an extension key was declared), so a minimal case prints
                // exactly what it printed before.
                if (s.pipeControllerModern(static_cast<label>(k)))
                {
                    log::info("ctrl ", s.pipeNames()[k], " opening ",
                              num(s.pipeControllerOpening(static_cast<label>(k))),
                              " tripped ",
                              s.pipeControllerTripped(static_cast<label>(k))
                                  ? 1 : 0);
                    // Increment 5b: the cascade sends a setpoint, not a valve
                    // signal; the selector holds one of two branches. Both
                    // readouts print only for their own kind, so every older
                    // ctrl line stays byte-identical.
                    const int kind = s.pipeControllerKind(
                        static_cast<label>(k));
                    bool hasSent = false;
                    bool hasSelected = false;
                    double sentValue = 0;
                    std::string selectedValue;
                    if (kind == 4)
                    {
                        sentValue = s.pipeControllerSetpointOut(
                            static_cast<label>(k));
                        hasSent = true;
                        log::info("ctrl ", s.pipeNames()[k], " sent ",
                                  num(sentValue));
                    }
                    if (kind == 5)
                    {
                        const bool high = s.pipeControllerSelectedHigh(
                            static_cast<label>(k));
                        selectedValue = high ? "high" : "low";
                        hasSelected = true;
                        log::info("ctrl ", s.pipeNames()[k], " selected ",
                                  selectedValue);
                    }
                    // 5.732: the ctrl row (one per modern controller).
                    doc.addRow(
                        "ctrl",
                        { resultjson::tNum(tNow),
                          resultjson::tText(s.pipeNames()[k]),
                          resultjson::tNum(s.pipeControllerOpening(
                              static_cast<label>(k))),
                          resultjson::tBool(s.pipeControllerTripped(
                              static_cast<label>(k))),
                          hasSent ? resultjson::tNum(sentValue)
                                  : resultjson::tNull(),
                          hasSelected ? resultjson::tText(selectedValue)
                                      : resultjson::tNull() });
                    // Increment 5c-2 (ctrlout): the OLGA Controller group's
                    // output surface -- MEASVAR/PMCAS/SETPVAR/ERRVAR/INTGVAR/
                    // SATURATED/RATELIMITED/ACTIVATED/MODE on its own line.
                    // The word is `ctrlOut`, not `ctrl`, so every existing
                    // ctrl-line parser (and every pre-existing ctrl line) is
                    // untouched. CONTR is the opening above, SETPOINT the
                    // cascade's sent value.
                    log::info("ctrlOut ", s.pipeNames()[k], " measvar ",
                              num(s.pipeControllerMeasvar(
                                  static_cast<label>(k))),
                              " pmcas ",
                              num(s.pipeControllerPmcas(
                                  static_cast<label>(k))),
                              " setpvar ",
                              num(s.pipeControllerSetpvar(
                                  static_cast<label>(k))),
                              " errvar ",
                              num(s.pipeControllerErrvar(
                                  static_cast<label>(k))),
                              " intgvar ",
                              num(s.pipeControllerIntgvar(
                                  static_cast<label>(k))),
                              " saturated ",
                              s.pipeControllerSaturated(
                                  static_cast<label>(k)) ? 1 : 0,
                              " ratelimited ",
                              s.pipeControllerRateLimited(
                                  static_cast<label>(k)) ? 1 : 0,
                              " activated ",
                              s.pipeControllerActivated(
                                  static_cast<label>(k)) ? 1 : 0,
                              " mode ",
                              s.pipeControllerModeOf(
                                  static_cast<label>(k)));
                    // 5.732: the ctrlOut row (one per modern controller).
                    doc.addRow(
                        "ctrlOut",
                        { resultjson::tNum(tNow),
                          resultjson::tText(s.pipeNames()[k]),
                          resultjson::tNum(s.pipeControllerMeasvar(
                              static_cast<label>(k))),
                          resultjson::tNum(s.pipeControllerPmcas(
                              static_cast<label>(k))),
                          resultjson::tNum(s.pipeControllerSetpvar(
                              static_cast<label>(k))),
                          resultjson::tNum(s.pipeControllerErrvar(
                              static_cast<label>(k))),
                          resultjson::tNum(s.pipeControllerIntgvar(
                              static_cast<label>(k))),
                          resultjson::tBool(s.pipeControllerSaturated(
                              static_cast<label>(k))),
                          resultjson::tBool(s.pipeControllerRateLimited(
                              static_cast<label>(k))),
                          resultjson::tBool(s.pipeControllerActivated(
                              static_cast<label>(k))),
                          resultjson::tNum(s.pipeControllerModeOf(
                              static_cast<label>(k))) });
                }
                // Increment 7 (age): one line per species slot per pipe, the
                // OLGA AGE/TRACER readout in seconds. Absent a tracers{} block
                // the vector is empty and nothing prints.
                const std::vector<double>& ages =
                    s.pipeTracerAges(static_cast<label>(k));
                for (std::size_t t = 0; t < ages.size(); ++t)
                {
                    log::info("tracerAge ", s.pipeNames()[k], " ", t, " ",
                              num(ages[t]));
                    doc.addRow("tracerAge",
                               { resultjson::tNum(tNow),
                                 resultjson::tText(s.pipeNames()[k]),
                                 resultjson::tNum(static_cast<double>(t)),
                                 resultjson::tNum(ages[t]) });
                }
            }
            // Increment 5c-4 (tracerout): the OLGA Tracer age group's output
            // surface -- CONCTRACER/AGETRACER/MTRACER/GTTRACER on their own
            // lines. The word is `tracerOut`, not `tracerAge`, so the
            // pre-existing age line stays byte-identical. An undeclared case
            // prints none.
            for (const TracerOutReadout& r : s.tracerOutReadouts())
            {
                log::info("tracerOut ", r.pipeName, " ", r.slot, " ",
                          r.species, " conc ", num(r.conc), " age ",
                          num(r.age), " mass ", num(r.mass), " rate ",
                          num(r.rate));
                doc.addRow("tracerOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(static_cast<double>(r.slot)),
                             resultjson::tText(r.species),
                             resultjson::tNum(r.conc),
                             resultjson::tNum(r.age),
                             resultjson::tNum(r.mass),
                             resultjson::tNum(r.rate) });
            }
            // 5.190: the ARRIVE journal, printed once per event (the kernel
            // journals each arrival exactly once; the cursor is the app's own).
            for (; pigEvPrinted < s.pigEvents().size(); ++pigEvPrinted)
            {
                const TransientPigEvent& e = s.pigEvents()[pigEvPrinted];
                log::info("pigEvent ", e.pipeName, " ARRIVE t ", num(e.t),
                          " x ", num(e.x), " v ", num(e.v),
                          " front ", num(e.front), " out ", num(e.outVol));
                doc.addRow("pigArrivals",
                           { resultjson::tNum(e.t),
                             resultjson::tText(e.pipeName),
                             resultjson::tNum(e.x),
                             resultjson::tNum(e.v),
                             resultjson::tNum(e.front),
                             resultjson::tNum(e.outVol) });
            }
            // Increment 5c-3 (pigout): the OLGA Pig group's output surface --
            // ZPIG/ZZPIG/UPIG/UPIG_AVRG/REMDIST/REMTIME_AVRG/TSINCELAUNCH/
            // PIGSTA/PIGM/DPPIG on its own line. The word is `pigOut`, not
            // `pig`, so the pre-existing pig state line and the pigEvent
            // journal stay byte-identical. An undeclared case prints none.
            for (const PigOutReadout& r : s.pigOutReadouts())
            {
                log::info("pigOut ", r.pipeName, " zpig ", num(r.zpig),
                          " zzpig ", num(r.zzpig), " upig ", num(r.upig),
                          " upigavrg ", num(r.upigAvrg), " remdist ",
                          num(r.remdist), " remtime ", num(r.remtimeAvrg),
                          " tlaunched ", num(r.tsinceLaunch), " status ",
                          r.pigsta, " mass ", num(r.pigm), " dp ",
                          num(r.dppig), " dyn ", r.dynamic ? 1 : 0);
                doc.addRow("pigOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(r.zpig),
                             resultjson::tNum(r.zzpig),
                             resultjson::tNum(r.upig),
                             resultjson::tNum(r.upigAvrg),
                             resultjson::tNum(r.remdist),
                             resultjson::tNum(r.remtimeAvrg),
                             resultjson::tNum(r.tsinceLaunch),
                             resultjson::tNum(static_cast<double>(r.pigsta)),
                             resultjson::tNum(r.pigm),
                             resultjson::tNum(r.dppig),
                             resultjson::tBool(r.dynamic) });
            }
            // Increment 5.405 (T5): the shut-in / start-up journal, printed
            // once per state transition (the kernel appends exactly once) on
            // its own `event` lines, so every pre-existing line stays
            // byte-identical. A case declaring no primitive prints none.
            {
                const std::vector<ShutInRecord>& ev = s.shutInJournal();
                for (; shutInPrinted < ev.size(); ++shutInPrinted)
                {
                    const ShutInRecord& r = ev[shutInPrinted];
                    log::info("event ", r.kind, " ", r.name, " ", r.phase,
                              " t ", num(r.t), " value ", num(r.value));
                    doc.addRow("shutIn",
                               { resultjson::tNum(r.t),
                                 resultjson::tText(r.kind),
                                 resultjson::tText(r.name),
                                 resultjson::tText(r.phase),
                                 resultjson::tNum(r.value) });
                }
            }
            // Increment 5c-5 (valveout): the OLGA Valve group's output
            // surface -- GVALVE/VALVDP/UVALVE/PVALVE/ARCH plus the effective
            // K(t) the committed row used, on their own lines. The word is
            // `valveOut`, so the pre-existing pipe/ctrl/sssv/choke lines stay
            // byte-identical. A case declaring no base valve prints none.
            for (const ValveOutReadout& r : s.valveOutReadouts())
            {
                log::info("valveOut ", r.pipeName, " kv ", num(r.kv),
                          " gvalve ", num(r.gvalve), " valvdp ",
                          num(r.valvdp), " uvalve ", num(r.uvalve),
                          " pvalve ", num(r.pvalve), " arch ", num(r.arch));
                doc.addRow("valveOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(r.kv),
                             resultjson::tNum(r.gvalve),
                             resultjson::tNum(r.valvdp),
                             resultjson::tNum(r.uvalve),
                             resultjson::tNum(r.pvalve),
                             resultjson::tNum(r.arch) });
            }
            // Increment 5c-6 (leakout): the OLGA Leak group's output
            // surface -- LMLEAK/GTLEAK/QTLKEX/PTLEAK/WLLEAK on their own
            // lines, the orifice law re-read on the committed state. The
            // word is `leakOut`, so every pre-existing line stays
            // byte-identical. A case declaring no leak prints none.
            for (const LeakOutReadout& r : s.leakOutReadouts())
            {
                log::info("leakOut ", r.pipeName, " lmlkg ", num(r.lmlkg),
                          " gtleak ", num(r.gtleak), " qtleak ",
                          num(r.qtleak), " ptleak ", num(r.ptleak),
                          " wlleak ", num(r.wlleak));
                doc.addRow("leakOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(r.lmlkg),
                             resultjson::tNum(r.gtleak),
                             resultjson::tNum(r.qtleak),
                             resultjson::tNum(r.ptleak),
                             resultjson::tNum(r.wlleak) });
            }
            // Increment 5c-7 (pumpout): the OLGA Pump group's output
            // surface -- PUMPSPEED/PUMPHEAD/PUMPDP/PUMPQT/PUMPGT/PUMPHP on
            // their own lines, read off the state the march latched. The
            // word is `pumpOut`, so every pre-existing line stays
            // byte-identical. A case declaring no esp prints none.
            for (const PumpOutReadout& r : s.pumpOutReadouts())
            {
                log::info("pumpOut ", r.pipeName, " pumpspeed ",
                          num(r.pumpspeed), " pumphead ", num(r.pumphead),
                          " pumpdp ", num(r.pumpdp), " pumpqt ",
                          num(r.pumpqt), " pumpgt ", num(r.pumpgt),
                          " pumphp ", num(r.pumphp));
                doc.addRow("pumpOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(r.pumpspeed),
                             resultjson::tNum(r.pumphead),
                             resultjson::tNum(r.pumpdp),
                             resultjson::tNum(r.pumpqt),
                             resultjson::tNum(r.pumpgt),
                             resultjson::tNum(r.pumphp) });
            }
            // Increment 5c-8 (wellout): the OLGA Well group's output
            // surface -- PTRES/GTWELL/CGGWELL/GLWELL on their own lines,
            // read off the same committed state the `reservoir` line prints.
            // The word is `wellOut`, so every pre-existing line stays
            // byte-identical. A case declaring no reservoir prints none.
            for (const WellOutReadout& r : s.wellOutReadouts())
            {
                log::info("wellOut ", r.name, " node ", r.nodeName,
                          " ptres ", num(r.ptres), " gtwell ",
                          num(r.gtwell), " cggwell ", num(r.cggwell),
                          " glwell ", num(r.glwell));
                doc.addRow("wellOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.name),
                             resultjson::tText(r.nodeName),
                             resultjson::tNum(r.ptres),
                             resultjson::tNum(r.gtwell),
                             resultjson::tNum(r.cggwell),
                             resultjson::tNum(r.glwell) });
            }
            // Increment 5c-9 (nodeout): the OLGA Node group's output
            // surface -- PTBOU/GTBOU/GGBOU/GLTHLBOU plus the PI law's own
            // derivative family, read off the same committed state the
            // `reservoir` line prints. The word is `nodeOut`, so every
            // pre-existing line stays byte-identical. A case declaring no
            // reservoir prints none.
            for (const NodeOutReadout& r : s.nodeOutReadouts())
            {
                log::info("nodeOut ", r.name, " node ", r.nodeName,
                          " ptbou ", num(r.ptbou), " gtbou ", num(r.gtbou),
                          " ggbou ", num(r.ggbou), " glthlbou ",
                          num(r.glthlbou), " dggdpb ", num(r.dggdpb),
                          " dglthldpb ", num(r.dglthldpb), " dpbdgg ",
                          num(r.dpbdgg), " dpbdglthl ", num(r.dpbdglthl));
                doc.addRow("nodeOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.name),
                             resultjson::tText(r.nodeName),
                             resultjson::tNum(r.ptbou),
                             resultjson::tNum(r.gtbou),
                             resultjson::tNum(r.ggbou),
                             resultjson::tNum(r.glthlbou),
                             resultjson::tNum(r.dggdpb),
                             resultjson::tNum(r.dglthldpb),
                             resultjson::tNum(r.dpbdgg),
                             resultjson::tNum(r.dpbdglthl) });
            }
            // Increment 5c-10 (branchout): the OLGA Branch group's output
            // surface -- the committed momentum row's own terms re-read at
            // the report clock. The word is `branchOut`, so every
            // pre-existing line stays byte-identical. Every pipe prints.
            for (const BranchOutReadout& r : s.branchOutReadouts())
            {
                log::info("branchOut ", r.pipeName, " dpbr ", num(r.dpbr),
                          " dpfbr ", num(r.dpfbr), " dpgbr ", num(r.dpgbr),
                          " dpabr ", num(r.dpabr), " meanptbrct ",
                          num(r.meanptbrct), " totrho ", num(r.totrho),
                          " totmass ", num(r.totmass));
                doc.addRow("branches",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.pipeName),
                             resultjson::tNum(r.dpbr),
                             resultjson::tNum(r.dpfbr),
                             resultjson::tNum(r.dpgbr),
                             resultjson::tNum(r.dpabr),
                             resultjson::tNum(r.meanptbrct),
                             resultjson::tNum(r.totrho),
                             resultjson::tNum(r.totmass) });
            }
            // Increment 5c-11 (volumeout): the OLGA Volume group's output
            // surface -- VOLUME/HOL/BEHYD/AL per node, read off the committed
            // inventory the march books. The word is `volumeOut`, so every
            // pre-existing line stays byte-identical. Every node prints.
            for (const VolumeOutReadout& r : s.volumeOutReadouts())
            {
                log::info("volumeOut ", r.nodeName, " volume ", num(r.volume),
                          " hol ", num(r.hol), " behyd ", num(r.behyd),
                          " al ", num(r.al));
                doc.addRow("volumes",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.nodeName),
                             resultjson::tNum(r.volume),
                             resultjson::tNum(r.hol),
                             resultjson::tNum(r.behyd),
                             resultjson::tNum(r.al) });
            }
            // 5.475 (G2): the OLGA Global group's honest single-phase subset,
            // one `globalOut` line per frame -- a distinct first word so every
            // pre-existing line stays byte-identical.
            {
                const GlobalOutReadout g = s.globalOutReadout();
                log::info("globalOut RMLGT ", num(g.rmlgt),
                          " RMTOT0 ", num(g.rmtot0), " RMDEL ", num(g.rmdel),
                          " ABSMASSERR ", num(g.absMassErr),
                          " RELMASSERR ", num(g.relMassErr),
                          " NINTGR ", g.nintgr, " VOLGBL ", num(g.volgbl),
                          " HT ", num(g.ht));
                doc.addRow("global",
                           { resultjson::tNum(tNow),
                             resultjson::tNum(g.rmlgt),
                             resultjson::tNum(g.rmtot0),
                             resultjson::tNum(g.rmdel),
                             resultjson::tNum(g.absMassErr),
                             resultjson::tNum(g.relMassErr),
                             resultjson::tNum(
                                 static_cast<double>(g.nintgr)),
                             resultjson::tNum(g.volgbl),
                             resultjson::tNum(g.ht) });
            }
            // Increment 5c-12 (sourceout): the OLGA Source group's output
            // surface -- the committed schedule re-read at the report clock,
            // one line per declared source. The word is `sourceOut`, so a
            // case with no sources prints exactly what it printed before.
            for (const SourceOutReadout& r : s.sourceOutReadouts())
            {
                log::info("sourceOut ", r.srcName, " node ", r.nodeName,
                          " q ", num(r.q), " gtsour ", num(r.gtsour),
                          " glsour ", num(r.glsour), " cggsour ",
                          num(r.cggsour), " ptsour ", num(r.ptsour));
                doc.addRow("sourceOut",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.srcName),
                             resultjson::tText(r.nodeName),
                             resultjson::tNum(r.q),
                             resultjson::tNum(r.gtsour),
                             resultjson::tNum(r.glsour),
                             resultjson::tNum(r.cggsour),
                             resultjson::tNum(r.ptsour) });
            }
            // 5.474 (F2): the network-level control loops' readout, one line
            // per declared netControl{} loop (absent when none declared, so
            // every existing trace stays byte-identical).
            for (const NetControlReadout& r : s.netControlReadouts())
            {
                log::info("netControl ", r.name, " t ", num(s.time()),
                          " meas ", num17(r.measured), " setpoint ",
                          num17(r.setpoint), " error ", num17(r.error),
                          " opening ", num17(r.opening));
                doc.addRow("netControl",
                           { resultjson::tNum(tNow),
                             resultjson::tText(r.name),
                             resultjson::tNum(r.measured),
                             resultjson::tNum(r.setpoint),
                             resultjson::tNum(r.error),
                             resultjson::tNum(r.opening) });
            }
        };

        emit(sim);
        // 5.732 (TRJSON): the result document is written when the march
        // reaches its normal end (an aborted march -- non-finite residual --
        // returns before this and writes no file). File-only: the stdout trace
        // above is untouched.
        auto writeResultJson = [&](long long steps)
        {
            if (jsonPath.empty()) return;
            doc.status.steps = steps;
            doc.status.finalTime = sim.time();
            doc.status.completed = true;
            doc.write(jsonPath);
        };
        if (adaptive)
        {
            // 5.68 / D5: the adaptive march. t accumulates -- with varying dt
            // there is no index to position one -- and the last step is
            // clamped to endTime - t, with t snapped to endTime exactly when
            // the clamp fires. Every state is emitted at its own step boundary
            // per reportEvery, and the final state is always emitted.
            double dtCur = tc.dt;
            // 5.496: an adaptive resume asks the restored committed state for
            // the same next-step rule the uninterrupted march used at the
            // bottom of the checkpoint step.
            if (cpBase > 0 && (tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0))
            {
                const std::pair<double, double> cl = tc.dtClampsAt(marchStart);
                dtCur = sim.adaptiveStep(tc.cfl, tc.dpMax, tc.preFactor,
                                         tc.massFactor, cl.first, cl.second);
            }
            double t = marchStart; // 5.307: the tables hold on this clock
            long long i = cpBase;
            long long recomputeTotal = 0;
            while (t < tc.endTime - 1e-12)
            {
                const double rest = tc.endTime - t;
                const bool clampFires = rest <= dtCur;
                const double h = clampFires ? rest : dtCur;
                // 5.306: the clamps in effect at this step's start clock.
                const std::pair<double, double> clamps = tc.dtClampsAt(t);
                double res = 0;
                double committed = h;
                if (tc.stepAgain)
                {
                    // 5.305: the recompute rule; a shrunk step commits less
                    // than the clamp's remainder, so the finish test moves
                    // to the clock. Off, the march is 5.303's bit for bit.
                    const TransientNetwork::StepRecompute sr =
                        sim.stepRecompute(h, tc.cfl, tc.dpMax, tc.massFactor,
                                          tc.stepAgainShrink, clamps.first,
                                          tc.stepAgainMax);
                    res = sr.maxRel;
                    committed = sr.dtUsed;
                    recomputeTotal += sr.retries;
                    // Journal each recomputed step (the pig ARRIVE idiom):
                    // the checker reads the shrink chain off these lines.
                    if (sr.retries > 0)
                        log::info("transient recompute: step ", i + 1, " dt ",
                                  num(h), " -> ", num(committed), " retries ",
                                  sr.retries);
                }
                else
                    res = sim.step(h);
                ++i;
                t += committed;
                const bool done = t >= tc.endTime - 1e-12;
                if (done) t = tc.endTime;
                // 5.313: the termination controller, read off the committed
                // state -- the final frame is the firing frame.
                const bool endFired = endPipe >= 0
                    && sim.pipeControllerOpening(static_cast<label>(endPipe))
                           == 0.0;
                if (i % report == 0 || done || endFired) emit(sim);
                if (!cpPrefix.empty() && (i % cpEvery == 0 || done || endFired))
                    writeCheckpoint(i);
                if (endFired)
                {
                    log::info("transient endController: ", tc.endController,
                              " signal 0 at t ", num(sim.time()));
                    break;
                }
                if (!std::isfinite(res))
                {
                    log::error("transient: non-finite Newton residual at step ",
                               i);
                    return 1;
                }
                const std::pair<double, double> next = tc.dtClampsAt(t);
                dtCur = sim.adaptiveStep(tc.cfl, tc.dpMax, tc.preFactor,
                                         tc.massFactor, next.first,
                                         next.second);
            }
            log::info("transient solved: steps=", i);
            // 5.305: say how many steps were recomputed, and only when the
            // key was declared -- an untouched trace prints what it printed
            // before.
            if (tc.stepAgain)
                log::info("transient recompute: recomputes=", recomputeTotal);
            writeResultJson(i);
            return 0;
        }
        long long stepsDone = cpBase;
        for (int i = 1; i <= nSteps; ++i)
        {
            const long long absStep = cpBase + i;
            const double tPrev =
                tc.startTime
                + std::min((absStep - 1) * tc.dt, tc.endTime - tc.startTime);
            const double h = std::min(tc.dt, tc.endTime - tPrev);
            const double res = sim.step(h);
            // 5.313: the termination controller, read off the committed state.
            const bool endFired = endPipe >= 0
                && sim.pipeControllerOpening(static_cast<label>(endPipe))
                       == 0.0;
            if (absStep % report == 0 || i == nSteps || endFired) emit(sim);
            if (!cpPrefix.empty()
                && (absStep % cpEvery == 0 || i == nSteps || endFired))
                writeCheckpoint(absStep);
            if (!std::isfinite(res))
            {
                log::error("transient: non-finite Newton residual at step ", i);
                return 1;
            }
            stepsDone = absStep;
            if (endFired)
            {
                log::info("transient endController: ", tc.endController,
                          " signal 0 at t ", num(sim.time()));
                break;
            }
        }
        log::info("transient solved: steps=", stepsDone);
        writeResultJson(stepsDone);
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("1d-transient: ", e.what());
        return 1;
    }
}
