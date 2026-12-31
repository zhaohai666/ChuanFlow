#ifndef CF_1D_RESULT_JSON_H
#define CF_1D_RESULT_JSON_H

/// 5.730 (STDRES): the unified structured result document of the steady 1D
/// network app (`chflow-1d-steady`).
///
/// WHY: until this increment every consumer of a steady result -- the GUI
/// panels, the CLI, the python scripts, the checkers -- scraped the kernel's
/// printed text lines (`node <n> p ...`, `pipe <p> Q ...`, `thermalEnd ...`,
/// `pipeTracer ...`, `conservation ...`) and re-assembled its own object out
/// of them. Each consumer therefore had a private, drifting idea of what a
/// result is. This header defines ONE document the kernel writes itself, from
/// the same in-memory result structs that print the lines, so the numbers are
/// the solved numbers (17 significant digits, no wall-clock timestamp: two
/// runs of one case give byte-identical files).
///
/// ENVELOPE (every steady result document):
///
///   {
///     "kind": "chuanflow-steady-result",
///     "version": 1,
///     "meta":   { "kernel": "chflow-1d-steady", "unitSystem": "SI",
///                 "mode": <5.729 solver mode>, "fluid": <5.729 fluid class>,
///                 "nodes": N, "pipes": N },
///     "status": { "converged": bool, "iterations": N, "residual": x,
///                 "relativeResidual": x, "newtonSolver": "dense"|"sparse",
///                 "jacobianNnz": N },
///     "tables": { "nodes": <table>, "pipes": <table> },
///     ... optional sections ...
///   }
///
/// TABLE (unified shape for every table in the document -- the same
/// columns/rows envelope the GUI results export uses):
///
///   { "kind": "chuanflow-results-table", "version": 1,
///     "columns": [ { "key": "...", "label": "...", "unit": "..." }, ... ],
///     "rows":    [ { "<key>": value, ... }, ... ] }
///
///   `nodes`  columns: name, p [Pa], pressureFixed [bool], externalRate [m3/s]
///   `pipes`  columns: name, from, to, q [m3/s], v [m/s], re, f, dp [Pa],
///            holdup, regime, temperature [K]
///
/// OPTIONAL SECTIONS (present only when the corresponding result exists in
/// this run -- absent sections are omitted, never filled with zeroes):
///
///   "thermal"       when a 5.400 thermal coupling report exists: mode,
///                   sweeps, converged, maxMoveK, dpMoved, referenceHeatCapacity,
///                   plus `nodes` (name, t [K], origin) and `pipes` (name, tin,
///                   tout [K], mdot [kg/s], cp [J/(kg K)]) tables.
///   "tracers"       when the case declares tracers (5.424): names[], sweeps,
///                   move, converged, plus `nodes` and `pipes` tables with one
///                   `tracer:<name>` column per slot (null at a boundary node).
///   "composition"   when the 5.507 compositionTracking pass ran: passes,
///                   maxMove, tolerance, converged, repriced, componentNames[],
///                   plus `pipes` (name, up, q, rhoIn, M, nDot, pvt, and one
///                   `mole:<component>` column per component) and `nodes`
///                   (name, feed, and the `mole:<component>` columns) tables.
///   "conservation"  when the 5.728 conservationReport ran: nodes, pipes,
///                   boundaryNodes, species, energy (bool) and rows
///                   { law, name, inflow, outflow, source, residual, relative }.
///   "compatibility" when the 5.729 compatibilityReport ran: mode and rows
///                   { feature, declared, cell, reason }.
///
/// Non-finite numbers (NaN/inf) serialize as JSON null; everything else is a
/// JSON number with 17 significant digits. Strings are JSON-escaped.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "cf/1d/ModelCompatibility.h"
#include "cf/1d/Network.h"

namespace cf::resultjson
{
inline std::string jsonString(const std::string& s)
{
    std::string o;
    o.reserve(s.size() + 2);
    o += '"';
    for (unsigned char c : s)
    {
        switch (c)
        {
        case '"':  o += "\\\""; break;
        case '\\': o += "\\\\"; break;
        case '\b': o += "\\b"; break;
        case '\f': o += "\\f"; break;
        case '\n': o += "\\n"; break;
        case '\r': o += "\\r"; break;
        case '\t': o += "\\t"; break;
        default:
            if (c < 0x20)
            {
                char buf[8];
                std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(c));
                o += buf;
            }
            else
                o += static_cast<char>(c);
        }
    }
    o += '"';
    return o;
}

inline std::string jsonNumber(double v)
{
    if (!std::isfinite(v)) return "null";
    std::ostringstream os;
    os.precision(17);
    os << v;
    return os.str();
}

inline const char* jsonBool(bool b) { return b ? "true" : "false"; }

/// The 5.729 fluid class of a loaded network (the four classes are exclusive).
inline const char* fluidClassOf(const OneDNetwork& net)
{
    if (net.hasBlackOil) return "black-oil";
    if (net.hasPvtFluid) return net.pvtFluid.liveFlash ? "live-flash" : "pvt-table";
    return "constant-fluid";
}

struct SteadyResultInput
{
    const OneDNetwork* net = nullptr;
    const SteadyNetworkResult* res = nullptr;
    const SteadyThermalCoupledReport* thermal = nullptr; // nullptr = none
    const SteadyTracerField* tracer = nullptr;           // nullptr = none
    const SteadyCompositionReport* composition = nullptr; // nullptr = none
    const SteadyConservationReport* conservation = nullptr; // nullptr = none
    const std::vector<compat::Row>* compatibility = nullptr; // nullptr = none
};

namespace detail
{
inline double safeAt(const std::vector<double>& v, std::size_t i)
{
    return i < v.size() ? v[i] : std::numeric_limits<double>::quiet_NaN();
}
inline double safeAt2(const std::vector<std::vector<double>>& v, std::size_t i,
                      std::size_t j)
{
    return (i < v.size() && j < v[i].size())
        ? v[i][j] : std::numeric_limits<double>::quiet_NaN();
}
} // namespace detail

inline std::string steadyResultJson(const SteadyResultInput& in)
{
    const OneDNetwork& net = *in.net;
    const SteadyNetworkResult& res = *in.res;
    const std::size_t nn = net.nNodes();
    const std::size_t np = net.pipes.size();

    std::ostringstream os;
    os.precision(17);

    os << "{\n";
    os << "  \"kind\": \"chuanflow-steady-result\",\n";
    os << "  \"version\": 1,\n";
    os << "  \"meta\": {\n";
    os << "    \"kernel\": \"chflow-1d-steady\",\n";
    os << "    \"unitSystem\": \"SI\",\n";
    os << "    \"mode\": " << jsonString(compat::modeName(compat::modeOf(net))) << ",\n";
    os << "    \"fluid\": " << jsonString(fluidClassOf(net)) << ",\n";
    os << "    \"nodes\": " << nn << ",\n";
    os << "    \"pipes\": " << np << "\n";
    os << "  },\n";

    os << "  \"status\": {\n";
    os << "    \"converged\": " << jsonBool(res.converged) << ",\n";
    os << "    \"iterations\": " << res.iterations << ",\n";
    os << "    \"residual\": " << jsonNumber(res.residual) << ",\n";
    os << "    \"relativeResidual\": " << jsonNumber(res.relativeResidual) << ",\n";
    os << "    \"newtonSolver\": " << jsonString(res.newtonSolver) << ",\n";
    os << "    \"jacobianNnz\": " << res.jacobianNnz << "\n";
    os << "  },\n";

    os << "  \"tables\": {\n";
    // ---- nodes ------------------------------------------------------------
    os << "    \"nodes\": {\n";
    os << "      \"kind\": \"chuanflow-results-table\",\n";
    os << "      \"version\": 1,\n";
    os << "      \"columns\": [\n";
    os << "        { \"key\": \"name\", \"label\": \"node\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"p\", \"label\": \"pressure\", \"unit\": \"Pa\" },\n";
    os << "        { \"key\": \"pressureFixed\", \"label\": \"pressureFixed\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"externalRate\", \"label\": \"externalRate\", \"unit\": \"m3/s\" }\n";
    os << "      ],\n";
    os << "      \"rows\": [\n";
    for (std::size_t i = 0; i < nn; ++i)
    {
        const double p = i < res.nodePressure.size() ? res.nodePressure[i]
                                                     : std::numeric_limits<double>::quiet_NaN();
        const bool fixed = i < net.nodePressureFixed.size()
                           && !std::isnan(net.nodePressureFixed[i]);
        const double rate = i < net.nodeExternalRate.size()
                            ? net.nodeExternalRate[i] : 0.0;
        os << "        { \"name\": " << jsonString(net.nodeNames[i])
           << ", \"p\": " << jsonNumber(p)
           << ", \"pressureFixed\": " << jsonBool(fixed)
           << ", \"externalRate\": " << jsonNumber(rate) << " }"
           << (i + 1 < nn ? "," : "") << "\n";
    }
    os << "      ]\n";
    os << "    },\n";
    // ---- pipes ------------------------------------------------------------
    os << "    \"pipes\": {\n";
    os << "      \"kind\": \"chuanflow-results-table\",\n";
    os << "      \"version\": 1,\n";
    os << "      \"columns\": [\n";
    os << "        { \"key\": \"name\", \"label\": \"pipe\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"from\", \"label\": \"from\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"to\", \"label\": \"to\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"q\", \"label\": \"flowRate\", \"unit\": \"m3/s\" },\n";
    os << "        { \"key\": \"v\", \"label\": \"velocity\", \"unit\": \"m/s\" },\n";
    os << "        { \"key\": \"re\", \"label\": \"reynolds\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"f\", \"label\": \"frictionFactor\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"dp\", \"label\": \"dpTotal\", \"unit\": \"Pa\" },\n";
    os << "        { \"key\": \"holdup\", \"label\": \"holdup\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"regime\", \"label\": \"regime\", \"unit\": \"\" },\n";
    os << "        { \"key\": \"temperature\", \"label\": \"outletTemperature\", \"unit\": \"K\" }\n";
    os << "      ],\n";
    os << "      \"rows\": [\n";
    for (std::size_t k = 0; k < np; ++k)
    {
        const NetworkPipe& pipe = net.pipes[k];
        const bool haveFr = k < res.pipeFlows.size();
        const PipeFlowResult fr = haveFr ? res.pipeFlows[k] : PipeFlowResult();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const bool haveQ = haveFr || k < res.pipeFlows.size();
        (void)haveQ;
        os << "        { \"name\": " << jsonString(pipe.name)
           << ", \"from\": " << jsonString(pipe.fromName)
           << ", \"to\": " << jsonString(pipe.toName)
           << ", \"q\": " << jsonNumber(haveFr ? fr.flowRate : nan)
           << ", \"v\": " << jsonNumber(haveFr ? fr.velocity : nan)
           << ", \"re\": " << jsonNumber(haveFr ? fr.reynolds : nan)
           << ", \"f\": " << jsonNumber(haveFr ? fr.frictionFactor : nan)
           << ", \"dp\": " << jsonNumber(haveFr ? fr.dpTotal : nan)
           << ", \"holdup\": " << jsonNumber(haveFr ? fr.holdup : nan)
           << ", \"regime\": " << (haveFr ? std::to_string(fr.regime) : std::string("null"))
           << ", \"temperature\": " << jsonNumber(haveFr ? fr.temperature : nan) << " }"
           << (k + 1 < np ? "," : "") << "\n";
    }
    os << "      ]\n";
    os << "    }";
    // ---- optional sections ------------------------------------------------
    const bool hasThermal = in.thermal != nullptr;
    const bool hasTracers = in.tracer != nullptr;
    const bool hasComp = in.composition != nullptr;
    const bool hasCons = in.conservation != nullptr;
    const bool hasCompat = in.compatibility != nullptr;
    os << "\n  }"; // close tables; every optional section leads with its own comma

    if (hasThermal)
    {
        const SteadyThermalCoupledReport& th = *in.thermal;
        static const char* originName[] = {"datum", "mixed", "unfed"};
        os << ",\n  \"thermal\": {\n";
        os << "    \"mode\": " << jsonString(th.mode) << ",\n";
        os << "    \"sweeps\": " << th.sweeps << ",\n";
        os << "    \"converged\": " << jsonBool(th.converged) << ",\n";
        os << "    \"maxMoveK\": " << jsonNumber(th.maxMoveK) << ",\n";
        os << "    \"dpMoved\": " << jsonBool(th.dpMoved) << ",\n";
        os << "    \"referenceHeatCapacity\": " << jsonNumber(th.referenceHeatCapacity) << ",\n";
        os << "    \"nodes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"node\", \"unit\": \"\" },\n";
        os << "        { \"key\": \"t\", \"label\": \"temperature\", \"unit\": \"K\" },\n";
        os << "        { \"key\": \"origin\", \"label\": \"temperatureOrigin\", \"unit\": \"\" }\n";
        os << "      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t i = 0; i < nn; ++i)
        {
            const int org = i < th.nodeOrigin.size() ? th.nodeOrigin[i] : -1;
            os << "        { \"name\": " << jsonString(net.nodeNames[i])
               << ", \"t\": " << jsonNumber(detail::safeAt(th.nodeTemperature, i))
               << ", \"origin\": "
               << jsonString(org >= 0 && org <= 2 ? originName[org] : "unknown")
               << " }" << (i + 1 < nn ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    },\n";
        os << "    \"pipes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"pipe\", \"unit\": \"\" },\n";
        os << "        { \"key\": \"tin\", \"label\": \"inletTemperature\", \"unit\": \"K\" },\n";
        os << "        { \"key\": \"tout\", \"label\": \"outletTemperature\", \"unit\": \"K\" },\n";
        os << "        { \"key\": \"mdot\", \"label\": \"massRate\", \"unit\": \"kg/s\" },\n";
        os << "        { \"key\": \"cp\", \"label\": \"heatCapacity\", \"unit\": \"J/(kg K)\" }\n";
        os << "      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t k = 0; k < np; ++k)
        {
            os << "        { \"name\": " << jsonString(net.pipes[k].name)
               << ", \"tin\": " << jsonNumber(detail::safeAt(th.pipeInlet, k))
               << ", \"tout\": " << jsonNumber(detail::safeAt(th.pipeOutlet, k))
               << ", \"mdot\": " << jsonNumber(detail::safeAt(th.pipeMassRate, k))
               << ", \"cp\": " << jsonNumber(detail::safeAt(th.pipeHeatCapacity, k))
               << " }" << (k + 1 < np ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    }\n";
        os << "  }";
    }

    if (hasTracers)
    {
        const SteadyTracerField& tf = *in.tracer;
        const int nt = static_cast<int>(net.tracerNames.size());
        os << ",\n  \"tracers\": {\n";
        os << "    \"names\": [";
        for (int t = 0; t < nt; ++t)
            os << (t ? ", " : "") << jsonString(net.tracerNames[static_cast<std::size_t>(t)]);
        os << "],\n";
        os << "    \"sweeps\": " << tf.sweeps << ",\n";
        os << "    \"move\": " << jsonNumber(tf.move) << ",\n";
        os << "    \"converged\": " << jsonBool(tf.converged) << ",\n";
        os << "    \"nodes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"node\", \"unit\": \"\" }";
        for (int t = 0; t < nt; ++t)
            os << ",\n        { \"key\": "
               << jsonString("tracer:" + net.tracerNames[static_cast<std::size_t>(t)])
               << ", \"label\": " << jsonString(net.tracerNames[static_cast<std::size_t>(t)])
               << ", \"unit\": \"\" }";
        os << "\n      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t i = 0; i < nn; ++i)
        {
            os << "        { \"name\": " << jsonString(net.nodeNames[i]);
            for (int t = 0; t < nt; ++t)
                os << ", "
                   << jsonString("tracer:" + net.tracerNames[static_cast<std::size_t>(t)])
                   << ": "
                   << jsonNumber(detail::safeAt2(tf.nodeTracer, i, static_cast<std::size_t>(t)));
            os << " }" << (i + 1 < nn ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    },\n";
        os << "    \"pipes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"pipe\", \"unit\": \"\" }";
        for (int t = 0; t < nt; ++t)
            os << ",\n        { \"key\": "
               << jsonString("tracer:" + net.tracerNames[static_cast<std::size_t>(t)])
               << ", \"label\": " << jsonString(net.tracerNames[static_cast<std::size_t>(t)])
               << ", \"unit\": \"\" }";
        os << "\n      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t k = 0; k < np; ++k)
        {
            os << "        { \"name\": " << jsonString(net.pipes[k].name);
            for (int t = 0; t < nt; ++t)
                os << ", "
                   << jsonString("tracer:" + net.tracerNames[static_cast<std::size_t>(t)])
                   << ": "
                   << jsonNumber(detail::safeAt2(tf.pipeTracer, k, static_cast<std::size_t>(t)));
            os << " }" << (k + 1 < np ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    }\n";
        os << "  }";
    }

    if (hasComp)
    {
        const SteadyCompositionReport& cp = *in.composition;
        const int nc = static_cast<int>(cp.componentNames.size());
        os << ",\n  \"composition\": {\n";
        os << "    \"passes\": " << cp.iterations << ",\n";
        os << "    \"maxMove\": " << jsonNumber(cp.maxMove) << ",\n";
        os << "    \"tolerance\": " << jsonNumber(cp.tolerance) << ",\n";
        os << "    \"converged\": " << jsonBool(cp.converged) << ",\n";
        os << "    \"repriced\": " << jsonBool(cp.repriced) << ",\n";
        os << "    \"componentNames\": [";
        for (int c = 0; c < nc; ++c)
            os << (c ? ", " : "")
               << jsonString(cp.componentNames[static_cast<std::size_t>(c)]);
        os << "],\n";
        os << "    \"pipes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"pipe\", \"unit\": \"\" },\n";
        os << "        { \"key\": \"up\", \"label\": \"upstreamNode\", \"unit\": \"\" },\n";
        os << "        { \"key\": \"q\", \"label\": \"flowRate\", \"unit\": \"m3/s\" },\n";
        os << "        { \"key\": \"rhoIn\", \"label\": \"entryDensity\", \"unit\": \"kg/m3\" },\n";
        os << "        { \"key\": \"M\", \"label\": \"molarMass\", \"unit\": \"kg/mol\" },\n";
        os << "        { \"key\": \"nDot\", \"label\": \"molarRate\", \"unit\": \"mol/s\" },\n";
        os << "        { \"key\": \"pvt\", \"label\": \"pvtZone\", \"unit\": \"\" }";
        for (int c = 0; c < nc; ++c)
            os << ",\n        { \"key\": "
               << jsonString("mole:" + cp.componentNames[static_cast<std::size_t>(c)])
               << ", \"label\": "
               << jsonString(cp.componentNames[static_cast<std::size_t>(c)])
               << ", \"unit\": \"\" }";
        os << "\n      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t k = 0; k < np; ++k)
        {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            os << "        { \"name\": " << jsonString(net.pipes[k].name)
               << ", \"up\": "
               << (k < cp.pipeUpstream.size() ? jsonString(cp.pipeUpstream[k])
                                              : std::string("null"))
               << ", \"q\": "
               << jsonNumber(k < res.pipeFlows.size()
                             ? res.pipeFlows[k].flowRate
                             : nan)
               << ", \"rhoIn\": " << jsonNumber(detail::safeAt(cp.pipeEntryDensity, k))
               << ", \"M\": " << jsonNumber(detail::safeAt(cp.pipeMolarMass, k))
               << ", \"nDot\": " << jsonNumber(detail::safeAt(cp.pipeMolarRate, k))
               << ", \"pvt\": "
               << jsonString(k < cp.pipeZoned.size() && cp.pipeZoned[k] ? "zone" : "base");
            for (int c = 0; c < nc; ++c)
                os << ", "
                   << jsonString("mole:" + cp.componentNames[static_cast<std::size_t>(c)])
                   << ": "
                   << jsonNumber(detail::safeAt2(cp.pipeMole, k, static_cast<std::size_t>(c)));
            os << " }" << (k + 1 < np ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    },\n";
        os << "    \"nodes\": {\n";
        os << "      \"kind\": \"chuanflow-results-table\",\n";
        os << "      \"version\": 1,\n";
        os << "      \"columns\": [\n";
        os << "        { \"key\": \"name\", \"label\": \"node\", \"unit\": \"\" },\n";
        os << "        { \"key\": \"feed\", \"label\": \"compositionFeed\", \"unit\": \"\" }";
        for (int c = 0; c < nc; ++c)
            os << ",\n        { \"key\": "
               << jsonString("mole:" + cp.componentNames[static_cast<std::size_t>(c)])
               << ", \"label\": "
               << jsonString(cp.componentNames[static_cast<std::size_t>(c)])
               << ", \"unit\": \"\" }";
        os << "\n      ],\n";
        os << "      \"rows\": [\n";
        for (std::size_t i = 0; i < nn; ++i)
        {
            const bool feed = i < cp.nodeIsFeed.size() && !cp.nodeIsFeed[i].empty()
                              && cp.nodeIsFeed[i][0] != 0;
            os << "        { \"name\": " << jsonString(net.nodeNames[i])
               << ", \"feed\": " << jsonBool(feed);
            for (int c = 0; c < nc; ++c)
                os << ", "
                   << jsonString("mole:" + cp.componentNames[static_cast<std::size_t>(c)])
                   << ": "
                   << jsonNumber(detail::safeAt2(cp.nodeMole, i, static_cast<std::size_t>(c)));
            os << " }" << (i + 1 < nn ? "," : "") << "\n";
        }
        os << "      ]\n";
        os << "    }\n";
        os << "  }";
    }

    if (hasCons)
    {
        const SteadyConservationReport& cr = *in.conservation;
        os << ",\n  \"conservation\": {\n";
        os << "    \"nodes\": " << cr.nodes << ",\n";
        os << "    \"pipes\": " << cr.pipes << ",\n";
        os << "    \"boundaryNodes\": " << cr.boundaryNodes << ",\n";
        os << "    \"species\": " << static_cast<int>(cr.species.size()) << ",\n";
        os << "    \"energy\": " << jsonBool(cr.energyAvailable) << ",\n";
        os << "    \"rows\": [\n";
        auto emitBalance = [&os](const char* law, const std::string& nm,
                                 const SteadyConservationBalance& b)
        {
            os << "      { \"law\": " << jsonString(law)
               << ", \"name\": " << jsonString(nm)
               << ", \"inflow\": " << jsonNumber(b.inflow)
               << ", \"outflow\": " << jsonNumber(b.outflow)
               << ", \"source\": " << jsonNumber(b.source)
               << ", \"residual\": " << jsonNumber(b.residual)
               << ", \"relative\": " << jsonNumber(b.relative) << " }";
        };
        emitBalance("mass", "", cr.mass);
        for (const SteadyConservationSpeciesRow& s : cr.species)
        {
            os << ",\n";
            emitBalance("species", s.name, s.balance);
        }
        if (cr.energyAvailable)
        {
            os << ",\n";
            emitBalance("energy", "", cr.energy);
        }
        os << "\n    ]\n";
        os << "  }";
    }

    if (hasCompat)
    {
        const std::vector<compat::Row>& rows = *in.compatibility;
        os << ",\n  \"compatibility\": {\n";
        os << "    \"mode\": "
           << jsonString(compat::modeName(compat::modeOf(net))) << ",\n";
        os << "    \"rows\": [\n";
        for (std::size_t r = 0; r < rows.size(); ++r)
        {
            const compat::Row& row = rows[r];
            os << "      { \"feature\": "
               << jsonString(compat::featureName(row.feature))
               << ", \"declared\": " << jsonBool(row.declared)
               << ", \"cell\": " << jsonString(compat::statusName(row.status))
               << ", \"reason\": "
               << (row.reason ? jsonString(row.reason) : std::string("null"))
               << " }" << (r + 1 < rows.size() ? "," : "") << "\n";
        }
        os << "    ]\n";
        os << "  }";
    }

    os << "\n}\n";
    return os.str();
}

/// Write the document to `path`. Refuses loud on an unopenable path (the same
/// contract as the 5.410 VTU dump: a declared output file that cannot be
/// written is an error, not a silent skip).
inline void writeSteadyResultJson(const std::string& path,
                                  const SteadyResultInput& in)
{
    const std::string doc = steadyResultJson(in);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) cfFatal("1d result json: cannot open '" + path + "' for writing");
    out.write(doc.data(), static_cast<std::streamsize>(doc.size()));
    if (!out) cfFatal("1d result json: write failed on '" + path + "'");
}
} // namespace cf::resultjson

#endif // CF_1D_RESULT_JSON_H
