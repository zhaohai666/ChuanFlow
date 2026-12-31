#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "cf/1d/BeggsBrill.h"
#include "cf/1d/JetPump.h"
#include "cf/1d/ModelCompatibility.h"
#include "cf/1d/Network.h"
#include "cf/1d/ResultJson.h"
#include "cf/1d/Nodal.h"
#include "cf/1d/SlugCatcher.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"

using namespace cf;

namespace
{
// log::info() stringifies with ostringstream defaults (6 digits); results
// are checked against closed-form values, so emit 12 significant digits.
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

const char* regimeName(int r)
{
    static const char* n[] = {"segregated", "transition", "intermittent",
                              "distributed"};
    return r >= 0 && r <= 3 ? n[r] : "none";
}

// Each independent flow-pattern map has its own raw regime vocabulary. Print
// it beside the Beggs-Brill regime the holdup law actually dispatched on, so
// an orthogonal BBOTD-style combination stays legible without renaming the
// existing regime tokens every other report relies on. The vocabulary comes
// from the kernel's single map boundary, never from a second local table.
const char* flowPatternMapWord(int m)
{
    switch (m)
    {
    case FLOW_MAP_BB:    return "beggsBrill";
    case FLOW_MAP_TD:    return "taitelDukler";
    case FLOW_MAP_DR:    return "dunsRos";
    case FLOW_MAP_ORK:   return "orkiszewski";
    case FLOW_MAP_EATON: return "eaton";
    case FLOW_MAP_MB:    return "mukherjeeBrill";
    case FLOW_MAP_GA:    return "govierAziz";
    default:             return "none";
    }
}

// ---------------------------------------------------------------------------
// Opt-in steady-network VTU dump (batch 2, item 3). One VTK_VERTEX per pipe
// at its centre, with the solved pipe state as cell data. The block is read
// only when the case declares `output { vtk <path>; }`; an undeclared case
// gains neither a file nor a single stdout byte.
//
// Row order is the declared pipe order, i.e. the same order the stdout
// `pipe <name> ...` lines print in, so a checker aligns vtu row i to pipe i.
//
// Quantity conventions (what each vtu column actually is):
//   x            arc position of the pipe centre, m:
//                  x_i = sum_{j<i} L_j + L_i/2
//                along the declared pipe order. A gathering network branches,
//                so there is no single streamline; x is a plotting arc offset,
//                not a physical coordinate along one wellbore.
//   p            centre pressure, Pa abs: p_i = 0.5*(p(from)+p(to)) read off
//                the solved node pressures. It is NOT the pipe drop: the drop
//                dpTotal = p(from)-p(to) stays its own stdout `dp` token and is
//                not duplicated here.
//   T            temperature, K: the marched outlet temperature f.temperature
//                on a thermal pipe; otherwise the declared feed temperature
//                (black-oil `fluid.blackoil.temperature`, else the PVT-table
//                temperature), 0 when the case declares no temperature at all.
//   alpha        outlet liquid holdup (liquid volume fraction), f.holdup; 0 on
//                a single-phase pipe that prices no Beggs-Brill law.
//   regimeIndex  flow-pattern code of the last segment, f.regime. Encoding
//                table (identical to regimeName() above):
//                  -1  none / single-phase (no two-phase wall law priced)
//                   0  segregated
//                   1  transition
//                   2  intermittent
//                   3  distributed
//                The word names are not written into the vtu (VTK string
//                arrays are poorly supported in ParaView); map the index back
//                through this table, or against the stdout `regime` token.
void writeSteadyNetworkVtu(const OneDNetwork& net,
                           const SteadyNetworkResult& res,
                           const std::string& path)
{
    const std::size_t n = net.pipes.size();
    std::ofstream out(path);
    if (!out) cfFatal("1d vtu: cannot open '" + path + "' for writing");
    out << std::setprecision(12);

    const double feedT = net.hasBlackOil ? net.blackOil.temperature
                        : net.hasPvtFluid ? net.pvtFluid.temperature : 0.0;

    std::vector<double> x(n), p(n), T(n), alpha(n), regime(n);
    double arc = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const NetworkPipe& pipe = net.pipes[i];
        const PipeFlowResult& f = res.pipeFlows[i];
        x[i] = arc + 0.5 * pipe.length;
        arc += pipe.length;
        p[i] = 0.5 * (res.nodePressure[static_cast<std::size_t>(pipe.from)]
                      + res.nodePressure[static_cast<std::size_t>(pipe.to)]);
        T[i] = f.temperature > 0.0 ? f.temperature : feedT;
        alpha[i] = f.holdup;
        regime[i] = static_cast<double>(f.regime);
    }

    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" "
           "byte_order=\"LittleEndian\">\n"
        << "<UnstructuredGrid>\n"
        << "<Piece NumberOfPoints=\"" << n << "\" NumberOfCells=\"" << n << "\">\n";

    out << "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" "
           "format=\"ascii\">\n";
    for (std::size_t i = 0; i < n; ++i) out << x[i] << " 0 0\n";
    out << "</DataArray>\n</Points>\n";

    out << "<Cells>\n";
    out << "<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < n; ++i) out << i << ' ';
    out << "\n</DataArray>\n";
    out << "<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < n; ++i) out << i + 1 << ' ';
    out << "\n</DataArray>\n";
    out << "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < n; ++i) out << "1 "; // VTK_VERTEX
    out << "\n</DataArray>\n</Cells>\n";

    out << "<CellData>\n";
    const std::pair<std::string, const std::vector<double>*> scalars[] = {
        {"x", &x}, {"p", &p}, {"T", &T}, {"alpha", &alpha},
        {"regimeIndex", &regime}};
    for (const auto& [name, vals] : scalars)
    {
        out << "<DataArray type=\"Float64\" Name=\"" << name
            << "\" format=\"ascii\">\n";
        for (const double v : *vals) out << v << '\n';
        out << "</DataArray>\n";
    }
    out << "</CellData>\n";

    out << "</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
    log::info("vtk: wrote ", path);
}

// The opt-in composition-generated PVT table echo needs round-trip precision:
// a checker rebuilds an explicit-table twin from these numbers and requires
// the solver readout to be byte-identical. 17 significant digits is a full
// double round-trip; only the 5.110 echo uses it.
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

// ---------------------------------------------------------------------------
// 5.160 (P21): the two opt-in steady-network optimization blocks. Both run
// AFTER the base solve and its report and print only their own lines, so a
// case that declares neither is byte-identical to every existing case. The
// library parser ignores unknown top-level keys, so the blocks are read here
// in the app layer alone: zero kernel physics moved.
// ---------------------------------------------------------------------------

std::size_t nodePosOf(const OneDNetwork& net, const std::string& name,
                      const std::string& who)
{
    for (std::size_t i = 0; i < net.nodeNames.size(); ++i)
        if (net.nodeNames[i] == name) return i;
    cfFatal("steadyNetwork: " + who + " node '" + name
            + "' is not in the network");
}

std::size_t pipePosOf(const OneDNetwork& net, const std::string& name,
                      const std::string& who)
{
    for (std::size_t i = 0; i < net.pipes.size(); ++i)
        if (net.pipes[i].name == name) return i;
    cfFatal("steadyNetwork: " + who + " pipe '" + name
            + "' is not in the network");
}

// The Dictionary parser stores every key it reads; a whitelist here is the
// only channel that turns an inert declaration into a refusal.
void rejectUnknownKeys(const Dictionary& d,
                       const std::vector<std::string>& allowed,
                       const std::string& who)
{
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("steadyNetwork: " + who + " unknown key '" + k + "'");
}

struct DiaCombo
{
    std::vector<double> dia;
    double objective = 0; // the natural (user-facing) value
    double key = 0;       // the internal minimized value
    double cost = 0;
};

void runDiameterOptimization(const Dictionary& od, const OneDNetwork& net,
                             const SteadyControls& ctl)
{
    rejectUnknownKeys(od, {"pipes", "candidates", "objective", "objectiveNode",
                           "objectiveSense", "maxCombinations", "reportTop",
                           "costPerMeter", "costTable", "constraints"},
                      "diameterOptimization{}:");

    const std::vector<std::string> pipeNames = od.getWordList("pipes");
    if (pipeNames.empty())
        cfFatal("steadyNetwork: diameterOptimization{} declares no pipes");
    std::vector<std::size_t> pipePos;
    for (const std::string& pn : pipeNames)
        pipePos.push_back(pipePosOf(net, pn, "diameterOptimization{}:"));

    const std::vector<double> cand = od.getScalarList("candidates");
    for (std::size_t i = 0; i < cand.size(); ++i)
    {
        if (!(cand[i] > 0.0))
            cfFatal("steadyNetwork: diameterOptimization candidate diameters "
                    "must be positive");
        if (i > 0 && !(cand[i] > cand[i - 1]))
            cfFatal("steadyNetwork: diameterOptimization candidates must be "
                    "strictly ascending");
    }

    const std::string objective = od.getWord("objective");
    int objMode = -1; // 0 minTotalDp, 1 nodePressure, 2 minCost
    std::size_t objNode = 0;
    if (objective == "minTotalDp") objMode = 0;
    else if (objective == "nodePressure")
    {
        objMode = 1;
        if (!od.has("objectiveNode"))
            cfFatal("steadyNetwork: diameterOptimization objective "
                    "nodePressure needs objectiveNode");
        objNode = nodePosOf(net, od.getWord("objectiveNode"),
                            "diameterOptimization objectiveNode:");
    }
    else if (objective == "minCost") objMode = 2;
    else
        cfFatal("steadyNetwork: diameterOptimization unknown objective '"
                + objective + "' (minTotalDp, nodePressure or minCost)");

    const std::string sense = od.getWordOr("objectiveSense", "min");
    if (sense != "min" && sense != "max")
        cfFatal("steadyNetwork: diameterOptimization objectiveSense must be "
                "min or max");

    const bool hasCpm = od.has("costPerMeter");
    const bool hasTable = od.has("costTable");
    if (hasCpm && hasTable)
        cfFatal("steadyNetwork: diameterOptimization cannot declare both "
                "costPerMeter and costTable");
    double cpm = 0.0;
    std::vector<double> costTab;
    if (hasCpm)
    {
        cpm = od.getScalar("costPerMeter");
        if (!(cpm > 0.0))
            cfFatal("steadyNetwork: diameterOptimization costPerMeter must "
                    "be positive");
    }
    if (hasTable)
    {
        costTab = od.getScalarList("costTable");
        if (costTab.size() != cand.size())
            cfFatal("steadyNetwork: diameterOptimization costTable must have "
                    "one entry per candidate");
        for (double c : costTab)
            if (!(c >= 0.0))
                cfFatal("steadyNetwork: diameterOptimization costTable "
                        "entries must be non-negative");
    }
    if (objMode == 2 && !hasCpm && !hasTable)
        cfFatal("steadyNetwork: diameterOptimization objective minCost needs "
                "costPerMeter or costTable");
    const bool costOn = hasCpm || hasTable;

    const double mcd = od.getScalarOr("maxCombinations", 4096.0);
    if (!(mcd >= 1.0) || mcd != std::floor(mcd))
        cfFatal("steadyNetwork: diameterOptimization maxCombinations must be "
                "an integer >= 1");
    const std::size_t maxComb = static_cast<std::size_t>(mcd);
    const double rtd = od.getScalarOr("reportTop", 3.0);
    if (!(rtd >= 0.0) || rtd != std::floor(rtd))
        cfFatal("steadyNetwork: diameterOptimization reportTop must be an "
                "integer >= 0");
    const std::size_t reportTop = static_cast<std::size_t>(rtd);

    struct Con
    {
        std::size_t node;
        double lo, hi;
    };
    std::vector<Con> cons;
    if (od.has("constraints"))
    {
        const Dictionary& cd = od.getDict("constraints");
        for (const std::string& cn : cd.keys())
        {
            const Dictionary& x = cd.getDict(cn);
            rejectUnknownKeys(x, {"node", "minPressure", "maxPressure"},
                              "diameterOptimization constraint '" + cn + "':");
            if (!x.has("node"))
                cfFatal("steadyNetwork: diameterOptimization constraint '"
                        + cn + "' has no node");
            Con c;
            c.node = nodePosOf(net, x.getWord("node"),
                               "diameterOptimization constraint node:");
            const bool lo = x.has("minPressure");
            const bool hi = x.has("maxPressure");
            if (!lo && !hi)
                cfFatal("steadyNetwork: diameterOptimization constraint '"
                        + cn + "' declares neither minPressure nor "
                        "maxPressure");
            c.lo = x.getScalarOr("minPressure",
                                 -std::numeric_limits<double>::infinity());
            c.hi = x.getScalarOr("maxPressure",
                                 std::numeric_limits<double>::infinity());
            if (c.lo > c.hi)
                cfFatal("steadyNetwork: diameterOptimization constraint '"
                        + cn + "' has minPressure above maxPressure");
            cons.push_back(c);
        }
    }

    // overflow-safe count: pipe 0 is the slowest digit, the last the fastest
    std::size_t count = 1;
    for (std::size_t j = 0; j < pipePos.size(); ++j)
    {
        if (count > maxComb / cand.size())
            cfFatal("steadyNetwork: diameterOptimization enumeration exceeds "
                    "maxCombinations");
        count *= cand.size();
    }

    std::vector<DiaCombo> feas;
    for (std::size_t idx = 0; idx < count; ++idx)
    {
        OneDNetwork trial = net;
        std::vector<double> dia(pipePos.size());
        std::vector<std::size_t> dig(pipePos.size());
        std::size_t rest = idx;
        for (std::size_t jj = pipePos.size(); jj-- > 0;)
        {
            dig[jj] = rest % cand.size();
            rest /= cand.size();
            dia[jj] = cand[dig[jj]];
            trial.pipes[pipePos[jj]].diameter = cand[dig[jj]];
        }
        const SteadyNetworkResult r2 = solveSteadyNetwork(trial, ctl);
        if (!r2.converged) continue;
        bool ok = true;
        for (const Con& c : cons)
            if (!(r2.nodePressure[c.node] >= c.lo
                  && r2.nodePressure[c.node] <= c.hi))
            {
                ok = false;
                break;
            }
        if (!ok) continue;

        DiaCombo row;
        row.dia = dia;
        if (costOn)
        {
            for (std::size_t jj = 0; jj < pipePos.size(); ++jj)
            {
                const double L = net.pipes[pipePos[jj]].length;
                if (hasTable) row.cost += L * costTab[dig[jj]];
                else
                {
                    const double a = dia[jj] / cand[0];
                    row.cost += cpm * L * a * a;
                }
            }
        }
        if (objMode == 0)
        {
            for (const PipeFlowResult& f : r2.pipeFlows)
                row.objective += f.dpTotal;
            row.key = row.objective;
        }
        else if (objMode == 1)
        {
            row.objective = r2.nodePressure[objNode];
            row.key = sense == "min" ? row.objective : -row.objective;
        }
        else
        {
            row.objective = row.cost;
            row.key = row.cost;
        }
        feas.push_back(row);
    }

    // strict key order, ties keep the enumeration order: the first combo
    // enumerated wins a tie
    std::stable_sort(feas.begin(), feas.end(),
                     [](const DiaCombo& a, const DiaCombo& b)
                     { return a.key < b.key; });

    log::info("diameterOpt combos ", count, " feasible ", feas.size());
    auto printRow = [&](const std::string& tag, const DiaCombo& row)
    {
        std::string line = "diameterOpt " + tag;
        for (std::size_t jj = 0; jj < pipePos.size(); ++jj)
            line += " " + pipeNames[jj] + " " + num(row.dia[jj]);
        line += " objective " + num(row.objective);
        if (costOn) line += " cost " + num(row.cost);
        log::info(line);
    };
    if (feas.empty()) log::info("diameterOpt best NONE");
    else
    {
        printRow("best", feas[0]);
        const std::size_t top = std::min(reportTop, feas.size());
        for (std::size_t k = 1; k < top; ++k)
            printRow("runner " + std::to_string(k + 1), feas[k]);
    }
}

// The gas-lift rate curve of one well at injection gas g (Sm3/s): the gas
// joins the stream at bottom hole, so the effective producing GOR is
// gorStd + g/q, and q is the nodal operating point marched with that GOR -
// a fixed point in q. g = 0 is the base nodal solution itself.
double gasLiftRateAtGas(const NodalCase& nc, double g, double q0)
{
    if (g <= 0.0) return q0;
    double q = q0;
    for (int it = 0; it < 60; ++it)
    {
        pvt::BlackOilFluid f2 = nc.fluid;
        f2.gorStd = nc.fluid.gorStd + g / q;
        const NodalResult r = solveNodalAnalysis(nc.ipr, f2, nc.well,
                                                 nc.wellheadPressure,
                                                 nc.controls);
        if (!r.converged)
            cfFatal("steadyNetwork: gasLiftAllocation nodal solve did not "
                    "converge");
        if (!(r.rate > 0.0))
            cfFatal("steadyNetwork: gasLiftAllocation well went to zero rate "
                    "under injection gas");
        if (std::abs(r.rate - q) <= 1e-10 * r.rate) return r.rate;
        q = r.rate;
    }
    cfFatal("steadyNetwork: gasLiftAllocation the gas/GOR fixed point did "
            "not converge");
}

void runGasLiftAllocation(const Dictionary& gd, const Dictionary& caseDict,
                          const OneDNetwork& net,
                          const SteadyNetworkResult& res)
{
    rejectUnknownKeys(gd, {"budget", "resolution", "wells"},
                      "gasLiftAllocation{}:");
    if (!net.hasBlackOil)
        cfFatal("steadyNetwork: gasLiftAllocation{} needs a black-oil "
                "network: the lift gas rides the black-oil GOR");
    const double budget = gd.getScalar("budget");
    if (!(budget > 0.0))
        cfFatal("steadyNetwork: gasLiftAllocation budget must be positive");
    const double rd = gd.getScalarOr("resolution", 8.0);
    if (rd != std::floor(rd) || rd < 1.0 || rd > 64.0)
        cfFatal("steadyNetwork: gasLiftAllocation resolution must be an "
                "integer in [1, 64]");
    const int R = static_cast<int>(rd);
    if (!gd.has("wells"))
        cfFatal("steadyNetwork: gasLiftAllocation{} has no wells{} block");
    const Dictionary& wd = gd.getDict("wells");
    if (wd.keys().empty())
        cfFatal("steadyNetwork: gasLiftAllocation wells{} declares no wells");

    const double step = budget / R;
    struct WellCurve
    {
        std::string name;
        std::vector<double> q; // q[k] at gas k*step
    };
    std::vector<WellCurve> curves;
    for (const std::string& name : wd.keys())
    {
        const Dictionary& x = wd.getDict(name);
        rejectUnknownKeys(x, {"node", "ipr", "well"},
                          "gasLiftAllocation well '" + name + "':");
        if (!x.has("node"))
            cfFatal("steadyNetwork: gasLiftAllocation well '" + name
                    + "' has no node");
        const std::size_t ni = nodePosOf(net, x.getWord("node"),
                                         "gasLiftAllocation node:");
        // Reuse the nodal parser verbatim: hand it a sub-dictionary carrying
        // the case's own fluid{}, the well's ipr{} and well{}, and the base
        // network's node pressure as the wellhead back-pressure.
        Dictionary sub;
        sub.insert("fluid", caseDict.find("fluid"));
        sub.insert("ipr", x.find("ipr"));
        sub.insert("well", x.find("well"));
        Dictionary::Node pwh;
        pwh.kind = Dictionary::Kind::scalar;
        pwh.scalar = res.nodePressure[ni];
        sub.insert("wellheadPressure", std::move(pwh));
        const NodalCase nc = loadNodalCaseFromDict(sub);
        const NodalResult r0 = solveNodalAnalysis(nc.ipr, nc.fluid, nc.well,
                                                  nc.wellheadPressure,
                                                  nc.controls);
        if (!r0.converged)
            cfFatal("steadyNetwork: gasLiftAllocation well '" + name
                    + "' nodal solve did not converge");
        if (!(r0.rate > 0.0))
            cfFatal("steadyNetwork: gasLiftAllocation well '" + name
                    + "' has zero rate at zero gas: the allocation needs a "
                    "flowing well");
        WellCurve wc;
        wc.name = name;
        wc.q.push_back(r0.rate);
        for (int k = 1; k <= R; ++k)
            wc.q.push_back(gasLiftRateAtGas(nc, k * step, r0.rate));
        curves.push_back(std::move(wc));
    }

    // multiple-choice knapsack on the integer grid: dp[b] is the best total
    // rate the first i wells can produce from exactly b steps; the strict >
    // keeps the first argmax, so ties resolve to the earlier well.
    const int nW = static_cast<int>(curves.size());
    const double NEG = -std::numeric_limits<double>::infinity();
    std::vector<double> dp(R + 1, NEG), ndp(R + 1, NEG);
    dp[0] = 0.0;
    std::vector<std::vector<int>> parent(nW, std::vector<int>(R + 1, 0));
    for (int i = 0; i < nW; ++i)
    {
        for (int b = 0; b <= R; ++b)
        {
            double best = NEG;
            int bk = 0;
            for (int k = 0; k <= b; ++k)
            {
                if (dp[b - k] == NEG) continue;
                const double v = dp[b - k] + curves[i].q[k];
                if (v > best) { best = v; bk = k; }
            }
            ndp[b] = best;
            parent[i][b] = bk;
        }
        dp = ndp;
        std::fill(ndp.begin(), ndp.end(), NEG);
    }
    std::vector<int> alloc(nW, 0);
    int b = R;
    for (int i = nW - 1; i >= 0; --i)
    {
        alloc[i] = parent[i][b];
        b -= alloc[i];
    }

    std::vector<double> marg(nW, 0.0);
    for (int i = 0; i < nW; ++i)
    {
        const std::vector<double>& q = curves[i].q;
        if (alloc[i] == 0) marg[i] = (q[1] - q[0]) / step;
        else if (alloc[i] == R) marg[i] = (q[R] - q[R - 1]) / step;
        else marg[i] = (q[alloc[i] + 1] - q[alloc[i] - 1]) / (2.0 * step);
    }

    log::info("gasLift wells ", nW, " budget ", num(budget),
              " step ", num(step));
    double total = 0.0, baseTotal = 0.0;
    double mMax = NEG, mMin = -NEG;
    for (int i = 0; i < nW; ++i)
    {
        const double g = alloc[i] * step;
        const double q = curves[i].q[alloc[i]];
        log::info("gasLift well ", curves[i].name, " gas ", num(g),
                  " q ", num(q), " gain ", num(q - curves[i].q[0]),
                  " marginal ", num(marg[i]));
        total += q;
        baseTotal += curves[i].q[0];
        mMax = std::max(mMax, marg[i]);
        mMin = std::min(mMin, marg[i]);
    }
    log::info("gasLift total q ", num(total), " gain ", num(total - baseTotal));
    log::info("gasLift slopeSpread ", num(mMax - mMin));
}

// ---------------------------------------------------------------------------
// Batch-8: SENSITIVITY / MULTICASE. Pure app-layer WORKFLOW SCHEDULING on top
// of solveSteadyNetwork -- no kernel physics moved, exactly like the 5.160
// optimization blocks. Each block runs AFTER the base solve and prints only
// its own lines, so a case declaring neither is byte-identical to every
// existing case. The library parser ignores unknown top-level keys, so the
// blocks are read in the app layer alone.
//
//   sensitivity { sweep { <section> { <name> { <field> (v0 v1 ...); } } }
//                 responses { <label> { target; name; field; } } }
//     one-factor sweep: exactly one leaf across nodes/pipes/fluid carries a
//     value list; the network is re-solved once per value and every declared
//     response is reported, plus its arc slope over the sweep.
//
//   multiCase { cases { <name> { <section> { <name> { <field> v; } } } }
//               responses { ... } }
//     batch run: each named case applies its scalar overrides to a clone of
//     the base network, re-solves, and reports the responses (+ the delta
//     against the first converged case), then one cross-case comparison
//     table (rows = cases, columns = the declared responses). A case that
//     does not converge -- or whose solve throws outright -- is marked
//     NONCONVERGED and the batch continues: failure isolation is the whole
//     point of a batch run. Case names must be unique.
//
// Settable fields: nodes.pressure, pipes.{diameter,length,roughness},
// fluid.{rho,mu}. Responses: node.pressure, pipe.{flow,dp}.
// ---------------------------------------------------------------------------

struct SetField
{
    std::string section; // nodes | pipes | fluid
    std::string name;    // node/pipe name (empty for fluid)
    std::string field;   // leaf key
};

struct ResponseSpec
{
    std::string label;   // the report token (the responses{} key)
    std::string target;  // node | pipe
    std::string pname;   // node/pipe name
    std::string field;   // pressure | flow | dp
};

// Land a scalar exactly where the case parser would have put it, so re-parsing
// a dict with the same override edited into the network block reproduces the
// state one-for-one (this is what makes the checker's independent re-solve
// valid). Positivity is enforced here so both blocks share one grammar.
void applySetField(OneDNetwork& net, const SetField& t, double v,
                   const std::string& who)
{
    if (!std::isfinite(v))
        cfFatal("steadyNetwork: " + who + " override value must be finite");
    if (t.section == "nodes")
    {
        if (t.field != "pressure")
            cfFatal("steadyNetwork: " + who + " nodes field must be pressure");
        net.nodePressureFixed[net.nodeIndex(t.name)] = v;
    }
    else if (t.section == "pipes")
    {
        const std::size_t p = pipePosOf(net, t.name, who);
        if (t.field == "diameter")
        {
            if (!(v > 0.0)) cfFatal("steadyNetwork: " + who + " diameter > 0");
            net.pipes[p].diameter = v;
        }
        else if (t.field == "length")
        {
            if (!(v > 0.0)) cfFatal("steadyNetwork: " + who + " length > 0");
            net.pipes[p].length = v;
        }
        else if (t.field == "roughness")
        {
            if (!(v >= 0.0)) cfFatal("steadyNetwork: " + who + " roughness >= 0");
            net.pipes[p].roughness = v;
        }
        else
            cfFatal("steadyNetwork: " + who + " pipes field must be diameter,"
                    " length or roughness");
    }
    else if (t.section == "fluid")
    {
        if (t.field == "rho")
        {
            if (!(v > 0.0)) cfFatal("steadyNetwork: " + who + " fluid rho > 0");
            net.fluid.rho = v;
        }
        else if (t.field == "mu")
        {
            if (!(v > 0.0)) cfFatal("steadyNetwork: " + who + " fluid mu > 0");
            net.fluid.mu = v;
        }
        else
            cfFatal("steadyNetwork: " + who + " fluid field must be rho or mu");
    }
    else
        cfFatal("steadyNetwork: " + who + " set section must be nodes, pipes"
                " or fluid");
}

double readResponse(const SteadyNetworkResult& res, const OneDNetwork& net,
                    const ResponseSpec& r, const std::string& who)
{
    if (r.target == "node")
    {
        if (r.field != "pressure")
            cfFatal("steadyNetwork: " + who + " node response field must be"
                    " pressure");
        return res.nodePressure[net.nodeIndex(r.pname)];
    }
    if (r.target == "pipe")
    {
        for (const PipeFlowResult& f : res.pipeFlows)
            if (f.name == r.pname)
            {
                if (r.field == "flow") return f.flowRate;
                if (r.field == "dp") return f.dpTotal;
                cfFatal("steadyNetwork: " + who + " pipe response field must"
                        " be flow or dp");
            }
        cfFatal("steadyNetwork: " + who + " pipe '" + r.pname
                + "' is not in the solved result");
    }
    cfFatal("steadyNetwork: " + who + " response target must be node or pipe");
}

std::vector<ResponseSpec> parseResponses(const Dictionary& rd,
                                         const std::string& who)
{
    std::vector<ResponseSpec> out;
    for (const std::string& k : rd.keys())
    {
        const Dictionary::Node& nd = rd.find(k);
        if (nd.kind != Dictionary::Kind::block)
            cfFatal("steadyNetwork: " + who + " response '" + k
                    + "' must be a block");
        const Dictionary& x = *nd.block;
        rejectUnknownKeys(x, {"target", "name", "field"},
                          who + " response '" + k + "':");
        if (!x.has("target") || !x.has("field"))
            cfFatal("steadyNetwork: " + who + " response '" + k
                    + "' needs target and field");
        ResponseSpec r;
        r.label = k;
        r.target = x.getWord("target");
        r.field = x.getWord("field");
        r.pname = x.getWord("name");
        if (r.pname.empty())
            cfFatal("steadyNetwork: " + who + " response '" + k
                    + "' needs a name");
        out.push_back(r);
    }
    if (out.empty())
        cfFatal("steadyNetwork: " + who + " declares no responses");
    return out;
}

void runSensitivity(const Dictionary& sd, const OneDNetwork& net,
                    const SteadyControls& ctl)
{
    rejectUnknownKeys(sd, {"sweep", "responses"}, "sensitivity{}:");
    if (!sd.has("sweep"))
        cfFatal("steadyNetwork: sensitivity{} needs a sweep{} block");
    if (!sd.has("responses"))
        cfFatal("steadyNetwork: sensitivity{} needs a responses{} block");
    const Dictionary& sw = sd.getDict("sweep");
    rejectUnknownKeys(sw, {"nodes", "pipes", "fluid"}, "sensitivity sweep{}:");

    // Walk the sweep block; exactly one leaf may carry a value list.
    SetField target;
    std::vector<double> values;
    int found = 0;
    for (const std::string& sec : sw.keys())
    {
        const Dictionary& sb = sw.getDict(sec);
        if (sec == "fluid")
        {
            rejectUnknownKeys(sb, {"rho", "mu"}, "sensitivity sweep fluid:");
            for (const std::string& fk : sb.keys())
            {
                const Dictionary::Node& nd = sb.find(fk);
                if (nd.kind != Dictionary::Kind::list)
                    cfFatal("steadyNetwork: sensitivity swept field must be"
                            " a value list");
                ++found;
                target = {"fluid", "", fk};
                values = nd.numbers;
            }
        }
        else
        {
            if (sec != "nodes" && sec != "pipes")
                cfFatal("steadyNetwork: sensitivity sweep section must be"
                        " nodes, pipes or fluid");
            for (const std::string& nm : sb.keys())
            {
                const Dictionary::Node& nnd = sb.find(nm);
                if (nnd.kind != Dictionary::Kind::block)
                    cfFatal("steadyNetwork: sensitivity sweep '" + sec + " "
                            + nm + "' must be a block");
                const Dictionary& nb = *nnd.block;
                for (const std::string& fk : nb.keys())
                {
                    const Dictionary::Node& nd = nb.find(fk);
                    if (nd.kind != Dictionary::Kind::list)
                        cfFatal("steadyNetwork: sensitivity swept field must be"
                                " a value list");
                    ++found;
                    target = {sec, nm, fk};
                    values = nd.numbers;
                }
            }
        }
    }
    if (found == 0)
        cfFatal("steadyNetwork: sensitivity sweep declares no value list");
    if (found > 1)
        cfFatal("steadyNetwork: sensitivity sweeps exactly one field");
    if (values.size() < 2)
        cfFatal("steadyNetwork: sensitivity needs at least two values");
    if (values.front() == values.back())
        cfFatal("steadyNetwork: sensitivity sweep endpoints must differ");

    const std::vector<ResponseSpec> resp =
        parseResponses(sd.getDict("responses"), "sensitivity");

    log::info("sensitivity sweep ", target.section,
              target.name.empty() ? "" : (" " + target.name), " ", target.field,
              " points ", values.size());

    std::vector<std::vector<double>> cols(resp.size());
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        OneDNetwork trial = net;
        applySetField(trial, target, values[i], "sensitivity:");
        const SteadyNetworkResult r2 = solveSteadyNetwork(trial, ctl);
        std::string line = "sensitivity point " + std::to_string(i) + " value "
            + num(values[i]) + " converged " + (r2.converged ? "1" : "0");
        for (std::size_t k = 0; k < resp.size(); ++k)
        {
            const double v = readResponse(r2, trial, resp[k], "sensitivity");
            cols[k].push_back(v);
            line += " " + resp[k].label + " " + num(v);
        }
        log::info(line);
    }

    const double dv = values.back() - values.front();
    for (std::size_t k = 0; k < resp.size(); ++k)
    {
        double mn = cols[k][0], mx = cols[k][0];
        for (const double v : cols[k]) { mn = std::min(mn, v); mx = std::max(mx, v); }
        log::info("sensitivity response ", resp[k].label, " min ", num(mn),
                  " max ", num(mx), " slope ", num((cols[k].back() - cols[k][0]) / dv));
    }
}

void runMultiCase(const Dictionary& md, const OneDNetwork& net,
                  const SteadyControls& ctl)
{
    rejectUnknownKeys(md, {"cases", "responses"}, "multiCase{}:");
    if (!md.has("cases"))
        cfFatal("steadyNetwork: multiCase{} needs a cases{} block");
    if (!md.has("responses"))
        cfFatal("steadyNetwork: multiCase{} needs a responses{} block");
    const Dictionary& cs = md.getDict("cases");
    if (cs.keys().empty())
        cfFatal("steadyNetwork: multiCase cases{} declares no case");
    // Case names must be unique. The parser merges a redeclared key silently
    // (last value wins), so without this check a batch would quietly drop a
    // case; refuse loudly instead. The parser parks the redeclared child keys
    // of a block in that block node's words slot (see Dictionary.cpp).
    for (const std::string& dup : md.find("cases").words)
        cfFatal("steadyNetwork: multiCase case name '" + dup
                + "' declared twice");
    const std::vector<ResponseSpec> resp =
        parseResponses(md.getDict("responses"), "multiCase");

    log::info("multiCase cases ", cs.keys().size());

    // Cross-case comparison table: one row per declared case (declaration
    // order), one column per response label. A failed case keeps its row,
    // marked NONCONVERGED, so the table always mirrors the declared batch.
    std::vector<std::string> rowNames;
    std::vector<std::vector<double>> rowVals; // empty row = NONCONVERGED
    std::vector<double> baseVals;             // first converged case
    for (const std::string& cn : cs.keys())
    {
        const Dictionary::Node& cnd = cs.find(cn);
        if (cnd.kind != Dictionary::Kind::block)
            cfFatal("steadyNetwork: multiCase case '" + cn + "' must be a block");
        const Dictionary& cb = *cnd.block;
        rejectUnknownKeys(cb, {"nodes", "pipes", "fluid"},
                          "multiCase case '" + cn + "':");
        OneDNetwork trial = net;
        for (const std::string& sec : cb.keys())
        {
            const Dictionary& sb = cb.getDict(sec);
            if (sec == "fluid")
            {
                rejectUnknownKeys(sb, {"rho", "mu"},
                                  "multiCase case '" + cn + "' fluid:");
                for (const std::string& fk : sb.keys())
                {
                    if (sb.find(fk).kind != Dictionary::Kind::scalar)
                        cfFatal("steadyNetwork: multiCase override must be a"
                                " scalar");
                    applySetField(trial, {"fluid", "", fk}, sb.getScalar(fk),
                                  "multiCase:");
                }
            }
            else
            {
                if (sec != "nodes" && sec != "pipes")
                    cfFatal("steadyNetwork: multiCase section must be nodes,"
                            " pipes or fluid");
                for (const std::string& nm : sb.keys())
                {
                    const Dictionary& nb = sb.getDict(nm);
                    for (const std::string& fk : nb.keys())
                    {
                        if (nb.find(fk).kind != Dictionary::Kind::scalar)
                            cfFatal("steadyNetwork: multiCase override must be a"
                                    " scalar");
                        applySetField(trial, {sec, nm, fk}, nb.getScalar(fk),
                                      "multiCase:");
                    }
                }
            }
        }

        // Failure isolation is the core value of a batch run: one case that
        // does not converge -- or whose solve throws outright on an override
        // the kernel cannot price (a singular Newton matrix, e.g.) -- must
        // not abort the cases declared after it. It is marked NONCONVERGED,
        // carries no response numbers (they would be meaningless), and the
        // batch moves on. Grammar errors (unknown path, bad value range)
        // throw OUTSIDE this try: they are declaration bugs and still kill
        // the run.
        bool ok = false;
        SteadyNetworkResult r2;
        try
        {
            r2 = solveSteadyNetwork(trial, ctl);
            ok = r2.converged;
        }
        catch (const std::exception&)
        {
            ok = false;
        }
        if (!ok)
        {
            log::info("multiCase case " + cn + " NONCONVERGED");
            rowNames.push_back(cn);
            rowVals.emplace_back();
            continue;
        }

        std::vector<double> vals;
        std::string line = "multiCase case " + cn + " converged 1";
        for (const ResponseSpec& rr : resp)
        {
            const double v = readResponse(r2, trial, rr, "multiCase");
            vals.push_back(v);
            line += " " + rr.label + " " + num(v);
        }
        log::info(line);
        rowNames.push_back(cn);
        rowVals.push_back(vals);
        if (baseVals.empty())
            baseVals = vals;
        else
        {
            std::string dl = "multiCase delta " + cn;
            for (std::size_t k = 0; k < resp.size(); ++k)
                dl += " " + resp[k].label + " " + num(vals[k] - baseVals[k]);
            log::info(dl);
        }
    }

    std::string hdr = "multiCase table columns";
    for (const ResponseSpec& rr : resp) hdr += " " + rr.label;
    log::info(hdr);
    int nConv = 0;
    for (std::size_t i = 0; i < rowNames.size(); ++i)
    {
        std::string rl = "multiCase table row " + rowNames[i];
        if (rowVals[i].empty()) rl += " NONCONVERGED";
        else
        {
            ++nConv;
            for (const double v : rowVals[i]) rl += " " + num(v);
        }
        log::info(rl);
    }
    log::info("multiCase table summary cases ", rowNames.size(),
              " converged ", nConv, " nonconverged ",
              static_cast<int>(rowNames.size()) - nConv);
}

// ---------------------------------------------------------------------------
// 5.331 (gap close-out): the pump DESIGN-DIAGNOSTIC layer. The vendor faces
// (RPDesign/ESPDesign) are embedded COM with little published detail; the
// published design method they apply to a rod pump is the API 11E-style
// rating check -- does the solved dynamometer card stay inside the declared
// ratings. Nothing here re-prices physics: every diagnostic is arithmetic on
// the RodPumpReadout the base solve already reports, against ratings the case
// declares. A pipe that declares no rating is refused; a pipe that is not a
// rod pump (no card) is refused; an undeclared block prints nothing.
//
// Diagnostics, one line per declared rating, fixed order:
//   load    : maxLoad / ratedPeakLoad
//   stress  : maxLoad / rodArea vs ratedRodStress  (the rod's own axial
//             stress at the peak polished-rod load -- the API 11E grade is a
//             stress rating, the load is what the card carries to it)
//   fillage : card.efficiency (S_eff / S) vs minFillage
//   power   : hydraulicPower / ratedMotorPower
// Each line ends OVER/OK so a report grep needs no arithmetic.
// ---------------------------------------------------------------------------
void runPumpDesign(const Dictionary& pd, const OneDNetwork& net,
                   const SteadyNetworkResult& res)
{
    if (pd.keys().empty())
        cfFatal("steadyNetwork: pumpDesign{} declares no pump pipe");
    for (const std::string& pn : pd.keys())
    {
        const Dictionary::Node& nd = pd.find(pn);
        if (nd.kind != Dictionary::Kind::block)
            cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                    + "' must be a block of ratings");
        const Dictionary& d = *nd.block;
        rejectUnknownKeys(d, {"ratedPeakLoad", "ratedRodStress", "minFillage",
                              "ratedMotorPower"},
                          "pumpDesign pipe '" + pn + "':");
        if (d.keys().empty())
            cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                    + "' declares no rating");

        const std::size_t pos = pipePosOf(net, pn, "pumpDesign{}:");
        const PipeFlowResult& f = res.pipeFlows[pos];
        if (f.card.state < 0)
            cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                    + "' is not a rod pump: the design check reads the "
                    "dynamometer card, which only a pump row prices");
        const RodPumpReadout& c = f.card;

        if (d.has("ratedPeakLoad"))
        {
            const double r = d.getScalar("ratedPeakLoad");
            if (!(r > 0.0))
                cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                        + "' ratedPeakLoad must be positive (N)");
            log::info("pumpDesign ", pn, " load wmax ", num(c.maxLoad),
                      " rated ", num(r), " ratio ", num(c.maxLoad / r),
                      c.maxLoad > r ? " OVER" : " OK");
        }
        if (d.has("ratedRodStress"))
        {
            const double r = d.getScalar("ratedRodStress");
            if (!(r > 0.0))
                cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                        + "' ratedRodStress must be positive (Pa)");
            if (!(c.rodArea > 0.0))
                cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                        + "' has no rod area: the stress check divides the "
                        "peak load by it");
            const double s = c.maxLoad / c.rodArea;
            log::info("pumpDesign ", pn, " stress ", num(s), " rated ",
                      num(r), " ratio ", num(s / r),
                      s > r ? " OVER" : " OK");
        }
        if (d.has("minFillage"))
        {
            const double m = d.getScalar("minFillage");
            if (!(m > 0.0 && m < 1.0))
                cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                        + "' minFillage must be in (0,1): it is a stroke "
                        "fraction");
            log::info("pumpDesign ", pn, " fillage ", num(c.efficiency),
                      " min ", num(m),
                      c.efficiency < m ? " LOW" : " OK");
        }
        if (d.has("ratedMotorPower"))
        {
            const double r = d.getScalar("ratedMotorPower");
            if (!(r > 0.0))
                cfFatal("steadyNetwork: pumpDesign pipe '" + pn
                        + "' ratedMotorPower must be positive (W)");
            log::info("pumpDesign ", pn, " power ", num(c.hydraulicPower),
                      " rated ", num(r), " ratio ",
                      num(c.hydraulicPower / r),
                      c.hydraulicPower > r ? " OVER" : " OK");
        }
    }
}

// ---------------------------------------------------------------------------
// 5.465 (SC): the slug-catcher volume design. A post-solve design layer on the
// converged network: it reads the pipe's own solved in-situ rates/densities and
// the march's pooled dip inventory (slugReadoutOf, 5.158) and prices the three
// catcher criteria together - residence / degassing, surge inventory,
// Souders-Brown gas capacity - reporting which one sets the geometry. The
// block writes no hydraulic equation; an undeclared case gains no byte.
// ---------------------------------------------------------------------------
void runSlugCatcher(const Dictionary& sd, const OneDNetwork& net,
                    const SteadyNetworkResult& res)
{
    rejectUnknownKeys(sd, {"pipe", "residenceTimeMin", "separationK",
                           "surgeFactorFs", "drainRate", "bufferVolume",
                           "slugPeriodS", "slugVolume", "slugDurationS",
                           "type", "vesselLength", "fingerCount",
                           "fingerLength", "fingerDiameter", "maxFillFraction",
                           "slugs"},
                      "slugCatcher{}:");
    if (!net.hasBlackOil)
        cfFatal("steadyNetwork: slugCatcher{} needs a black-oil network: the "
                "in-situ gas/liquid rates and densities are priced on the "
                "march's own state");
    if (!sd.has("pipe"))
        cfFatal("steadyNetwork: slugCatcher{} has no pipe");
    const std::string pn = sd.getWord("pipe");
    const std::size_t pi = pipePosOf(net, pn, "slugCatcher{}:");
    const NetworkPipe& pipe = net.pipes[pi];
    const PipeFlowResult& f = res.pipeFlows[pi];

    // Price the arriving stream at the downstream node's solved pressure.
    const std::size_t ti = net.nodeIndex(pipe.toName);
    const pvt::BlackOilState st =
        pvt::evaluateBlackOil(net.blackOil, res.nodePressure[ti]);
    const double wor = net.blackOil.waterCut > 0.0
        ? net.blackOil.waterCut / (1.0 - net.blackOil.waterCut) : 0.0;
    SlugCatcherInput in;
    in.qL = f.flowRate * (st.bo + wor);
    in.qG = f.flowRate * st.freeGas * st.bg;
    in.rhoL = (st.rhoOil * st.bo + st.rhoWater * wor) / (st.bo + wor);
    in.rhoG = st.rhoGas;
    in.residenceTimeS = sd.has("residenceTimeMin")
        ? sd.getScalar("residenceTimeMin") * 60.0 : 0.0;
    in.separationK = sd.getScalarOr("separationK", 0.0);
    in.surgeFactorFs = sd.getScalarOr("surgeFactorFs", 0.0);
    in.drainRate = sd.getScalarOr("drainRate", 0.0);
    in.bufferVolume = sd.getScalarOr("bufferVolume", 0.0);
    in.slugVolume = sd.getScalarOr("slugVolume", 0.0);
    in.slugDurationS = sd.getScalarOr("slugDurationS", 0.0);
    in.type = sd.getWordOr("type", "vessel");
    in.vesselLength = sd.getScalarOr("vesselLength", 0.0);
    in.fingerCount = sd.getScalarOr("fingerCount", 0.0);
    in.fingerLength = sd.getScalarOr("fingerLength", 0.0);
    in.fingerDiameter = sd.getScalarOr("fingerDiameter", 0.0);
    in.maxFillFraction = sd.getScalarOr("maxFillFraction", 0.0);

    if (sd.has("slugs"))
    {
        const Dictionary& tl = sd.getDict("slugs");
        if (tl.keys().empty())
            cfFatal("steadyNetwork: slugCatcher slugs{} declares no arrivals");
        double tPrev = 0.0;
        for (const std::string& an : tl.keys())
        {
            const Dictionary& a = tl.getDict(an);
            rejectUnknownKeys(a, {"time", "volume"},
                              "slugCatcher arrival '" + an + "':");
            const double t = a.getScalarOr("time", tPrev);
            const double v = a.getScalar("volume");
            in.train.push_back(SlugArrival{t, v});
            tPrev = t;
        }
    }
    else
    {
        // Conservative proxy: the march's own pooled dip inventory (dossier
        // sec. 2.6: terrain/severe slug has no closed form; the pooled dip
        // volume is the accepted steady-state surrogate).
        if (!pipe.slugDeclared)
            cfFatal("steadyNetwork: slugCatcher pipe '" + pn
                    + "' has no slugPrediction readout: declare slugs{} "
                    "explicitly or attach a slugPrediction{} trajectory");
        const SlugReadout sl = slugReadoutOf(pipe, f);
        if (sl.dips.empty())
            cfFatal("steadyNetwork: slugCatcher pipe '" + pn
                    + "' pools no dip liquid: the surge basis is empty");
        const double period = sd.getScalarOr("slugPeriodS", 0.0);
        if (!(period > 0.0))
            cfFatal("steadyNetwork: slugCatcher: slugPeriodS must be "
                    "positive to space the network dip train in time");
        double t = 0.0;
        for (const SlugDipReadout& d : sl.dips)
        {
            in.train.push_back(SlugArrival{t, d.volume});
            t += period;
        }
    }

    const SlugCatcherSolution sol = slugCatcherSolve(in);

    std::string line = "slugCatcher " + pn
        + " qL " + num17(in.qL) + " qG " + num17(in.qG)
        + " rhoL " + num17(in.rhoL) + " rhoG " + num17(in.rhoG)
        + " vRet " + num17(sol.vRet)
        + " surgePeak " + num17(sol.surgePeak)
        + " vSurge " + num17(sol.vSurge)
        + " vSimple " + (sol.simpleOn ? num17(sol.vSimple) : "na")
        + " simpleDelta " + (sol.simpleOn ? num17(sol.simpleDelta) : "na")
        + " vMax " + num17(sol.vMax) + " aGas " + num17(sol.aGasMin)
        + " drain " + (sol.drainOk ? "OK" : "OVERFLOW")
        + " vLiquid " + num17(sol.vLiquid)
        + " governing " + sol.governing;
    if (sol.type == "vessel")
        line += " type vessel D " + num17(sol.vesselD)
              + " L " + num17(sol.vesselL);
    else
        line += " type finger n " + num17(sol.fingerN)
              + " L " + num17(sol.fingerL) + " D " + num17(sol.fingerD)
              + " liquidCapacity " + num17(sol.fingerLiquidCapacity);
    log::info(line);
}

// ---------------------------------------------------------------------------
// 5.332 (gap close-out): the Reconcile -> re-solve loop. 5.286 reconciles the
// meters by the weighted-least-squares projection; the vendor Reconcile face
// then drives the model with the corrected data. This block closes that loop:
// each declared meter -> node mapping replaces that node's external rate with
// the reconciled value (the SAME closed form the report prints, via
// reconcileSolve -- one implementation, no second copy), re-solves the whole
// network and reports the raw conservation violation the reconciliation
// removes, the re-solved pipe rows and the solver residual. An undeclared
// case prints nothing; a declared one prints only these lines after the base
// report.
// ---------------------------------------------------------------------------
void runReconcileNetwork(const Dictionary& rd, const OneDNetwork& net,
                         const SteadyNetworkResult& base,
                         const SteadyControls& ctl)
{
    rejectUnknownKeys(rd, {"sources"}, "reconcileNetwork{}:");
    const ReconcileAnalysis& ra = net.analyses.reconcile;
    if (!ra.on)
        cfFatal("steadyNetwork: reconcileNetwork{} needs the reconcile{} block "
                "it closes: the reconciled meter values are its output");
    if (!rd.has("sources"))
        cfFatal("steadyNetwork: reconcileNetwork{} needs a sources{} "
                "meter -> node map: a reconciled value has to land somewhere");
    const Dictionary& sd = rd.getDict("sources");
    if (sd.keys().empty())
        cfFatal("steadyNetwork: reconcileNetwork sources{} declares no meter");

    const std::vector<double> x = reconcileSolve(ra);
    OneDNetwork trial = net;
    std::vector<char> mapped(net.nodeNames.size(), 0);
    for (const std::string& meter : sd.keys())
    {
        std::size_t mi = ra.meters.size();
        for (std::size_t i = 0; i < ra.meters.size(); ++i)
            if (ra.meters[i] == meter) { mi = i; break; }
        if (mi == ra.meters.size())
            cfFatal("steadyNetwork: reconcileNetwork meter '" + meter
                    + "' is not in reconcile{}");
        const std::string nodeName = sd.getWord(meter);
        const std::size_t ni = nodePosOf(net, nodeName, "reconcileNetwork{}:");
        if (mapped[ni])
            cfFatal("steadyNetwork: reconcileNetwork node '" + nodeName
                    + "' is mapped by two meters: one meter drives one node");
        mapped[ni] = 1;
        trial.nodeExternalRate[ni] = x[mi];
        log::info("reconcileNetwork meter ", meter, " node ", nodeName,
                  " measured ", num17(ra.value[mi]), " reconciled ",
                  num17(x[mi]));
    }
    for (std::size_t r = 0; r < ra.balance.size(); ++r)
    {
        double raw = 0.0, rec = 0.0;
        for (std::size_t k = 0; k < ra.meters.size(); ++k)
        {
            raw += ra.balance[r][k] * ra.value[k];
            rec += ra.balance[r][k] * x[k];
        }
        log::info("reconcileNetwork balance ", r, " rawResidual ", num17(raw),
                  " reconciledResidual ", num17(rec));
    }
    const SteadyNetworkResult r2 = solveSteadyNetwork(trial, ctl);
    for (std::size_t i = 0; i < trial.pipes.size(); ++i)
        log::info("reconcileNetwork pipe ", trial.pipes[i].name, " Q ",
                  num(r2.pipeFlows[i].flowRate), " v ",
                  num(r2.pipeFlows[i].velocity));
    log::info("reconcileNetwork summary baseResidual ",
              num(base.relativeResidual), " reconciledResidual ",
              num(r2.relativeResidual), " iterations ", r2.iterations,
              r2.converged ? " (converged)" : " (NOT converged)");
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-1d-steady <case.dict>\n"
                     "       chflow-1d-steady --compat-matrix\n";
        return 2;
    }

    // 5.729 (MODCOMPAT): the model compatibility matrix query. Needs no case:
    // prints the single-source-of-truth grid from cf/1d/ModelCompatibility.h
    // and exits 0. A case run is never affected by this branch.
    if (std::string(argv[1]) == "--compat-matrix")
    {
        const auto& t = compat::matrix();
        log::info("compat matrix modes ", compat::modeCount(), " features ",
                  compat::featureCount(), " cells ",
                  static_cast<int>(t.size()));
        for (const compat::Cell& c : t)
        {
            if (c.status == compat::Status::Supported)
                log::info("compat cell ", compat::modeName(c.mode), " ",
                          compat::featureName(c.feature), " supported");
            else
                log::info("compat cell ", compat::modeName(c.mode), " ",
                          compat::featureName(c.feature), " refused \"",
                          c.reason ? c.reason : "", "\"");
        }
        return 0;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        OneDNetwork net = loadNetworkFromDict(caseDict);
        const SteadyControls ctl = loadSteadyControls(caseDict);

        // 5.110 (increment A): opt-in echo of the composition-generated PVT
        // table so a checker can verify rho(p)/mu(p) point by point against an
        // independent PR76 + LBC re-derivation. Absent the declaration, not a
        // single byte of output changes.
        if (caseDict.has("fluid"))
        {
            const Dictionary& fd = caseDict.getDict("fluid");
            if (fd.has("pvt") && fd.getDict("pvt").has("compositional")
                && !net.pvtFluid.liveFlash)
            {
                for (std::size_t i = 0; i < net.pvtFluid.pressure.size(); ++i)
                {
                    log::info("pvtTable p ", num17(net.pvtFluid.pressure[i]),
                              " rho ", num17(net.pvtFluid.rho[i]),
                              " mu ", num17(net.pvtFluid.mu[i]));
                }
            }
            // 5.314 (TABLETOLERANCE): announce the strict guard only when
            // declared -- an untouched trace prints what it printed before.
            if (net.hasPvtFluid && net.pvtFluid.tableToleranceStrict)
                log::info("steadyNetwork tableTolerance: off (strict pvt "
                          "table limits)");
        }

        // 5.525 (PVTZONE): echo each declared zone's own rho(p)/mu(p) table once,
        // in declaration order. Absent `fluidZones{}`, not a byte changes.
        if (net.fluidZonesOn)
        {
            for (const std::string& zname : net.fluidZoneNames)
            {
                const PvtFluid* zf = nullptr;
                for (std::size_t k = 0; k < net.pipes.size(); ++k)
                    if (net.pipeFluidZone[k] == zname && net.pipes[k].pvtZone)
                    {
                        zf = net.pipes[k].pvtZone.get();
                        break;
                    }
                if (!zf) continue;
                // 5.557 (PVTZONELF): a live-flash zone has no rho/mu table to
                // echo; announce its path instead (new line only on that arm).
                if (zf->liveFlash)
                {
                    log::info("fluidZoneLiveFlash zone ", zname,
                              " path tpFlash");
                    continue;
                }
                for (std::size_t j = 0; j < zf->pressure.size(); ++j)
                    log::info("fluidZoneTable ", zname, " p ",
                              num17(zf->pressure[j]), " rho ",
                              num17(zf->rho[j]), " mu ", num17(zf->mu[j]));
            }
        }
        log::info("network: ", net.nNodes(), " nodes, ", net.pipes.size(), " pipes");

        // 5.729 (MODCOMPAT): opt-in per-case compatibility report. Reads the
        // single-source matrix (cf/1d/ModelCompatibility.h): the mode the case's
        // thermalCoupling selects, then one row per model feature with whether
        // the case declares it and whether that (mode, feature) cell is
        // supported or refused. The block is read only when present; absent,
        // not a byte changes. Printed before the solve so a cell that is
        // refused at solve time (not load time) still shows in the report.
        // 5.730 (STDRES): the optional result blocks keep their computed
        // results alive past their own scopes so the `output { json ...; }`
        // block at the end can write one structured document from the same
        // in-memory structs the text lines printed from.
        std::vector<compat::Row> compatRows;
        bool compatComputed = false;
        if (caseDict.has("compatibilityReport"))
        {
            const Dictionary& crd = caseDict.getDict("compatibilityReport");
            for (const std::string& k : crd.keys())
                if (k != "enable")
                    cfFatal("compatibilityReport: unknown key '" + k
                            + "' (only enable is read)");
            const std::string en = crd.getWordOr("enable", "true");
            if (en != "true" && en != "false")
                cfFatal("compatibilityReport: enable must be true or false, got '"
                        + en + "'");
            if (en == "true")
            {
                compatRows = compat::compatibilityRows(net);
                compatComputed = true;
                const std::vector<compat::Row>& rows = compatRows;
                log::info("compatibility matrix mode ",
                          compat::modeName(compat::modeOf(net)), " features ",
                          static_cast<int>(rows.size()));
                for (const compat::Row& r : rows)
                {
                    if (r.status == compat::Status::Supported)
                        log::info("compatibility feature ",
                                  compat::featureName(r.feature), " declared ",
                                  r.declared ? "yes" : "no", " cell supported");
                    else
                        log::info("compatibility feature ",
                                  compat::featureName(r.feature), " declared ",
                                  r.declared ? "yes" : "no", " cell refused \"",
                                  r.reason ? r.reason : "", "\"");
                }
            }
        }

        // 5.400 (G6f): with the coupling block the steady answer is a fixed
        // point of the pressure and temperature fields; without it the solve is
        // the one every existing case ran.
        // Steady flow assurance: with any wax/sand declaration or a pig the
        // answer is the fixed point of the outer layer loop (the pig needs no
        // loop of its own -- the row laws price it inside every solve -- but
        // the report is one solve, so it rides the same wrapper). Without any
        // of them the solve is byte-identical to the one every existing case
        // ran.
        SteadyThermalCoupledReport coupleRep;
        SteadyFlowAssuranceReport faRep;
        SteadyStreamPropertyReport spRep; // 5.460 (K2)
        SteadyCompositionReport compRep;  // 5.507 (NETCOMP)
        bool faOn = net.pigging.on;
        for (const NetworkPipe& p : net.pipes)
            if (p.waxDeclared || p.sandDeclared) faOn = true;
        SteadyNetworkResult res;
        // 5.476 (OLGA-keys / ELASTIC): a pipe whose wall{} declares ELASTIC ON
        // prices its circular area at its own mean pressure,
        //   A(p) = A0 (1 + kappa (p - 0)),
        // so the answer is a fixed point of the hydraulic solve. With no
        // elastic pipe the loop below runs the dispatch exactly once, bit for
        // bit the pre-5.476 path.
        auto dispatchSolve = [&]()
        {
            if (faOn)
            {
                faRep = solveSteadyNetworkFlowAssurance(net, ctl);
                res = faRep.hydraulic;
            }
            else if (net.thermalCoupling.on)
            {
                // 5.426 (T28): picard (the 5.400 default) vs the reduced-space
                // implicit Newton. Absent / explicit picard keeps the old path bit
                // for bit; mode implicit reaches the same fixed point quadratically.
                coupleRep = net.thermalCoupling.mode == "implicit"
                    ? solveSteadyNetworkThermalImplicit(net, ctl)
                    : net.thermalCoupling.mode == "monolithic"
                    ? solveSteadyNetworkMonolithic(net, ctl)
                    : solveSteadyNetworkCoupledThermal(net, ctl);
                res = coupleRep.hydraulic;
            }
            else if (net.streamTracking.on)
            {
                // 5.460 (K2): the stream-property fixed point. `res` is the LAST pass, so every
                // pipe line printed below belongs to the same solve the composition was derived
                // from - the report can never show an old flow and claim a new one moved it.
                spRep = solveSteadyNetworkStreamProperties(net, ctl);
                res = spRep.hydraulic;
            }
            else if (net.compositionTracking.on)
            {
                // 5.507 (NETCOMP): the multicomponent composition fixed point. `res`
                // is the LAST pass, so every pipe line printed below belongs to the
                // same solve the composition was derived from.
                compRep = solveSteadyNetworkCompositions(net, ctl);
                res = compRep.hydraulic;
            }
            else
            {
                res = solveSteadyNetwork(net, ctl);
            }
        };
        bool anyElastic = false;
        for (const NetworkPipe& p : net.pipes)
            if (p.elasticOn) anyElastic = true;
        dispatchSolve();
        if (anyElastic)
        {
            for (int it = 0; it < 100; ++it)
            {
                double maxMove = 0.0;
                for (std::size_t k = 0; k < net.pipes.size(); ++k)
                {
                    NetworkPipe& p = net.pipes[k];
                    if (!p.elasticOn) continue;
                    const double pMean = 0.5
                        * (res.nodePressure[static_cast<std::size_t>(p.from)]
                           + res.nodePressure[static_cast<std::size_t>(p.to)]);
                    const double scale = 1.0
                        + p.radialFlexibility * pMean;
                    if (!(scale > 0.0))
                        cfFatal("steadyNetwork: pipe '" + p.name + "' elastic"
                                " wall area scale is non-positive: kappa * p"
                                " is too large for A0 (1 + kappa p)");
                    const double move = std::fabs(scale - p.elasticAreaScale)
                                      / std::max(1.0, std::fabs(scale));
                    if (move > maxMove) maxMove = move;
                    p.elasticAreaScale = scale;
                }
                if (maxMove <= 1e-14) break;
                dispatchSolve();
                if (it == 99)
                    cfFatal("steadyNetwork: elastic wall area fixed point did"
                            " not converge in 100 solves");
            }
        }
        // 5.476 (OLGA-keys / SINGLEOPTIONS): the simulation-level pressure
        // guard refuses loudly before any node/pipe line is printed.
        enforcePressureGuard(net.pressureGuard, "steadyNetwork", net.nodeNames,
                             res.nodePressure, -1.0);

        for (std::size_t i = 0; i < net.nNodes(); ++i)
        {
            log::info("node ", net.nodeNames[i], " p ", num(res.nodePressure[i]));
        }
        // 5.525 (PVTZONE): the zone partition, then each zoned row's solved rate
        // and its zone fluid's rho/mu at both endpoint pressures. Absent the
        // block, no line is printed and every existing trace is bit for bit.
        if (net.fluidZonesOn)
        {
            int zonedPipes = 0;
            std::ostringstream znames;
            znames << std::setprecision(17);
            for (const std::string& nm : net.fluidZoneNames) znames << " " << nm;
            for (const std::string& zn : net.pipeFluidZone)
                if (!zn.empty()) ++zonedPipes;
            log::info("fluidZoneSummary zones ",
                      static_cast<int>(net.fluidZoneNames.size()), " pipes ",
                      zonedPipes, " names", znames.str());
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
            {
                if (net.pipeFluidZone[k].empty()) continue;
                const NetworkPipe& p = net.pipes[k];
                const PvtFluid& zf = net.effectivePvtFluid(p);
                const double pF = res.nodePressure[static_cast<std::size_t>(p.from)];
                const double pT = res.nodePressure[static_cast<std::size_t>(p.to)];
                log::info("fluidZone ", p.name, " zone ", net.pipeFluidZone[k],
                          " q ", num(res.pipeFlows[k].flowRate),
                          " pFrom ", num17(pF), " rhoFrom ", num17(zf.density(pF)),
                          " muFrom ", num17(zf.viscosity(pF)),
                          " pTo ", num17(pT), " rhoTo ", num17(zf.density(pT)),
                          " muTo ", num17(zf.viscosity(pT)));
            }
        }
        if (net.compositionTracking.on)
        {
            // 5.507 (NETCOMP): the fixed point's own bookkeeping, then what each row
            // is priced with and what each node leaves with. The row's molar rate,
            // entry density and molar mass are the numbers the node book used, so a
            // checker can re-derive every mixing weight from the printed line; the
            // zone tables are echoed so the regenerated rho(p)/mu(p) can be held
            // against an independent PR + LBC rebuild at the reported composition.
            // Absent the block, not a single byte of output changes.
            std::ostringstream names;
            names << std::setprecision(17);
            for (const std::string& nm : compRep.componentNames) names << " " << nm;
            log::info("compositionTracking passes ", compRep.iterations, " maxMove ",
                      num17(compRep.maxMove), " tolerance ", num17(compRep.tolerance),
                      " converged ", compRep.converged ? "yes" : "no", " repriced ",
                      compRep.repriced ? "yes" : "no", " components ",
                      static_cast<int>(compRep.componentNames.size()), " names",
                      names.str());
            // 5.556 (NETLIVEFLASH): a live-flash base fluid prices every zoned
            // row by per-station tpFlash instead of a generated table; the line
            // is absent on the table path so existing traces keep every byte.
            if (net.pvtFluid.liveFlash)
                log::info("compositionLiveFlash path tpFlash sigmaFromP ",
                          net.compositionZoneEngine.sigmaFromP ? "yes" : "no");
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
            {
                std::ostringstream mole;
                mole << std::setprecision(17);
                for (double x : compRep.pipeMole[k]) mole << " " << x;
                log::info("compositionRow ", net.pipes[k].name, " up ",
                          compRep.pipeUpstream[k], " q ",
                          num(compRep.hydraulic.pipeFlows[k].flowRate), " rhoIn ",
                          num17(compRep.pipeEntryDensity[k]), " M ",
                          num17(compRep.pipeMolarMass[k]), " nDot ",
                          num17(compRep.pipeMolarRate[k]), " pvt ",
                          compRep.pipeZoned[k] ? "zone" : "base", " mole",
                          mole.str());
            }
            for (std::size_t i = 0; i < net.nNodes(); ++i)
            {
                std::ostringstream mole;
                mole << std::setprecision(17);
                for (double x : compRep.nodeMole[i]) mole << " " << x;
                log::info("compositionNode ", net.nodeNames[i], " feed ",
                          (!compRep.nodeIsFeed[i].empty() && compRep.nodeIsFeed[i][0])
                              ? "yes" : "no",
                          " mole", mole.str());
            }
            // Zone tables on the table path (a live-flash zone has no table to echo).
            if (!net.pvtFluid.liveFlash)
            {
                for (std::size_t k = 0; k < net.pipes.size(); ++k)
                {
                    if (!compRep.pipeZoned[k]) continue;
                    const std::size_t ng = compRep.pipeZoneRho[k].size();
                    if (compRep.pipeZoneMu[k].size() != ng
                        || compRep.pipeZoneP[k].size() != ng)
                        continue;
                    for (std::size_t j = 0; j < ng; ++j)
                        log::info("compositionTable ", net.pipes[k].name, " p ",
                                  num17(compRep.pipeZoneP[k][j]), " rho ",
                                  num17(compRep.pipeZoneRho[k][j]), " mu ",
                                  num17(compRep.pipeZoneMu[k][j]));
                }
            }
        }
        if (net.streamTracking.on)
        {
            // 5.460 (K2): the fixed point's own bookkeeping, then what each row was priced
            // with and what each node left with. The row pair is the number the hydraulics
            // actually used, so a checker can re-derive Standing / Vazquez-Beggs from it;
            // the node pair is the mixed result, so it can also re-derive the mixing itself.
            // All new columns are num17, and the whole block is absent unless declared.
            log::info("streamTracking passes ", spRep.iterations, " maxMove ",
                      num17(spRep.maxMove), " tolerance ", num17(spRep.tolerance),
                      " converged ", spRep.converged ? "yes" : "no", " repriced ",
                      spRep.repriced ? "yes" : "no", " rows ",
                      static_cast<int>(spRep.perPipeGor.size()));
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
                log::info("streamRow ", net.pipes[k].name, " gor ",
                          num17(spRep.perPipeGor[k]), " waterCut ",
                          num17(spRep.perPipeWaterCut[k]), " q ",
                          num17(spRep.perPipeLiquidRate[k]));
            for (std::size_t i = 0; i < net.nNodes(); ++i)
                log::info("streamNode ", net.nodeNames[i], " gor ",
                          num17(spRep.nodeGor[i]), " waterCut ",
                          num17(spRep.nodeWaterCut[i]));
        }
        if (net.thermalCoupling.on)
        {
            static const char* originName[] = {"datum", "mixed", "unfed"};
            log::info("thermalCoupling sweeps ", coupleRep.sweeps,
                      " maxMove ", num17(coupleRep.maxMoveK),
                      " tolerance ", num17(net.thermalCoupling.tolerance),
                      " relax ", num17(net.thermalCoupling.underRelaxation),
                      " converged ", coupleRep.converged ? "yes" : "no",
                      " dpMoved ", coupleRep.dpMoved ? "yes" : "no",
                      " referenceCp ", num17(coupleRep.referenceHeatCapacity),
                      // 5.426 (T28): the coupling method + its outer step count
                      " mode ", coupleRep.mode,
                      " outer ", num17(coupleRep.outerIterations));
            // 5.461 (K3): the matrix ledger, printed only when the case declared a
            // matrix builder at all, so every existing report is line for line the
            // same file. Every number here is checkable against the same case run
            // with the other builder: `pressureSolves` is the whole Newton phase's
            // count of network pressure solves, `matrixPressureSolves` the part of
            // it spent ON the matrix, `marchWalks` the profile walks that stand in
            // for those solves, and the two probes are the kernel's own guards.
            if (!net.thermalCoupling.jacobian.empty())
            {
                log::info("thermalJacobian mode ", coupleRep.jacobianMode,
                          " pressureSolves ", num17(coupleRep.hydraulicSolves),
                          " matrixPressureSolves ",
                          num17(coupleRep.hydraulicSolvesForMatrix),
                          " marchWalks ", num17(coupleRep.marchWalks),
                          " rowsWalked ", num17(coupleRep.rowsWalked),
                          " rowsExact ", num17(coupleRep.rowsExact),
                          " rowsSkipped ", num17(coupleRep.rowsSkipped),
                          " walkReplayMax ", num17(coupleRep.walkReplayMax),
                          " affineProbeMax ", num17(coupleRep.affineProbeMax),
                          " auditEntries ", num17(coupleRep.auditEntries),
                          " auditMaxAbsDiff ", num17(coupleRep.auditMaxAbsDiff),
                          " auditMaxAbsFd ", num17(coupleRep.auditMaxAbsFd),
                          " auditRelDiff ", num17(coupleRep.auditRelDiff),
                          " elapsedMs ", num17(coupleRep.elapsedMs));
                for (std::size_t k = 0; k < coupleRep.rowSlope.size(); ++k)
                    log::info("thermalRow ", net.pipes[k].name, " a ",
                              num17(coupleRep.rowSlope[k]), " b ",
                              num17(coupleRep.rowOffset[k]));
            }
            // 5.462 (L1): monolithic augmented-system ledger.
            if (net.thermalCoupling.mode == "monolithic")
            {
                log::info("monolithic unknowns p ", coupleRep.pressureUnknowns,
                          " T ", coupleRep.temperatureUnknowns,
                          " hydraulicEvaluations ", coupleRep.hydraulicEvaluations,
                          " denseLinearSolves ", coupleRep.denseLinearSolves,
                          " nestedPressureNewtons ", coupleRep.nestedPressureNewtons,
                          " ptProbeMax ", num17(coupleRep.ptProbeMax),
                          " auditEntries ", num17(coupleRep.monoAuditEntries),
                          " auditMaxAbsDiff ", num17(coupleRep.monoAuditMaxAbsDiff),
                          " auditMaxAbsFd ", num17(coupleRep.monoAuditMaxAbsFd),
                          " ppSelfDiff ", num17(coupleRep.monoPpSelfDiff),
                          " ppFdProbe ", num17(coupleRep.monoPpFdProbe),
                          " elapsedMs ", num17(coupleRep.monoElapsedMs));
                // §5.727 (SEPTH): the extended domain (black oil / live flash /
                // separator row / EOS Joule-Thomson row). Printed only when the
                // measured cross-block path ran, so the certified analytic
                // report stays line for line what it was.
                if (coupleRep.monolithicJacobian != "analytic")
                    log::info("monolithicJacobian ", coupleRep.monolithicJacobian,
                              " measuredColumns ", coupleRep.monoMeasuredColumns,
                              " ppSelfDiff ", num17(coupleRep.monoPpSelfDiff),
                              " ppFdScale ", num17(coupleRep.monoPpFdProbe));
                for (std::size_t k = 0; k < coupleRep.rowSlope.size(); ++k)
                    log::info("thermalRow ", net.pipes[k].name, " a ",
                              num17(coupleRep.rowSlope[k]), " b ",
                              num17(coupleRep.rowOffset[k]));
            }
            for (std::size_t i = 0; i < net.nNodes(); ++i)
                log::info("thermalNode ", net.nodeNames[i], " T ",
                          num17(coupleRep.nodeTemperature[i]), " origin ",
                          originName[coupleRep.nodeOrigin[i] < 0 || coupleRep.nodeOrigin[i] > 2
                                        ? 0 : coupleRep.nodeOrigin[i]]);
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
                log::info("thermalEnd ", net.pipes[k].name, " Tin ",
                          num17(coupleRep.pipeInlet[k]), " Tout ",
                          num17(coupleRep.pipeOutlet[k]), " mdot ",
                          num17(coupleRep.pipeMassRate[k]), " cp ",
                          num17(coupleRep.pipeHeatCapacity[k]));
            // 5.400: the one-temperature twin the coupling is measured against,
            // printed from the same run so the price of the coupling is a read
            // number and not a second solve the checker has to trust. Printed
            // through the same formatter as the `node`/`pipe` lines, so a checker
            // can demand token equality with a run that has no thermalCoupling
            // block at all -- the twin must be that solve, not an approximation
            // of it.
            for (std::size_t i = 0; i < net.nNodes(); ++i)
                log::info("thermalPassive node ", net.nodeNames[i], " p ",
                          num(coupleRep.passiveNodePressure[i]));
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
                log::info("thermalPassive pipe ", net.pipes[k].name, " Q ",
                          num(coupleRep.passivePipeFlow[k]));
        }
        std::vector<std::string> slugRiskPipes; // pipes with a SLUG-START dip
        bool anySlugDeclared = false;
        for (std::size_t pi = 0; pi < res.pipeFlows.size(); ++pi)
        {
            const PipeFlowResult& f = res.pipeFlows[pi];
            const NetworkPipe& pipe = net.pipes[pi];
            // D10/D7: per-station true-flash readout. Emitted only for a
            // live-flash pipe, so every existing case prints byte-identically.
            for (std::size_t i = 0; i < f.pvtFlashStations.size(); ++i)
            {
                const PvtFlashStation& s = f.pvtFlashStations[i];
                log::info("flashStation ", f.name, " i ", i,
                          " p ", num17(s.p), " rho ", num17(s.rho),
                          " mu ", num17(s.mu), " sigma ", num17(s.sigma));
            }
            std::string line = "pipe " + f.name + " Q " + num(f.flowRate)
                             + " v " + num(f.velocity);
            if (f.regime >= 0)
            {
                line += " HL " + num(f.holdup) + " regime "
                      + std::string(regimeName(f.regime))
                      + " m " + num(f.massRate);
                if (f.regimeOutlet >= 0)
                {
                    line += " oRegime "
                          + std::string(regimeName(f.regimeOutlet))
                          + " lambda " + num(f.lambdaOutlet)
                          + " Nfr " + num(f.nfrOutlet)
                          + " L1 " + num(f.patternL1)
                          + " L2 " + num(f.patternL2)
                          + " L3 " + num(f.patternL3)
                          + " L4 " + num(f.patternL4);
                    // 5.88 (D4 increment 2): the override's footprint. Printed
                    // only when a forced pattern actually disagreed with the
                    // map at the outlet segment, so an auto (or agreeing)
                    // declaration leaves the line byte-identical to 5.85.
                    if (f.regimeFromMapOutlet >= 0
                        && f.regimeFromMapOutlet != f.regimeOutlet)
                    {
                        line += " mapRegime "
                              + std::string(regimeName(f.regimeFromMapOutlet))
                              + " FORCED";
                    }
                    // PIPESIM-style orthogonal map axis. Only a DECLARED map
                    // adds tokens, so every pre-existing line stays byte-for-
                    // byte unchanged. A non-BB map also prints its raw regime
                    // name, which preserves verdicts (wavy, annular-mist,
                    // Orkiszewski mist, ...) the BB dispatch set folds away.
                    if (f.flowPatternMap == FLOW_MAP_BB)
                        line += " flowMap beggsBrill";
                    else if (f.flowPatternMap > FLOW_MAP_BB)
                    {
                        line += std::string(" flowMap ")
                              + flowPatternMapWord(f.flowPatternMap);
                        if (f.mapRegimeOutlet >= 0)
                            line += std::string(" mapRegimeRaw ")
                                  + flowPatternMapRegimeName(
                                        f.flowPatternMap, f.mapRegimeOutlet);
                    }
                }
                if (f.choked) line += " CHOKED";
            }
            else if (f.valveDisposition >= 0)
            {
                // 5.89 (D1 increment 3): a gas-lift valve has no wall law to
                // report a Reynolds number and a friction factor from. What it
                // does have is a force balance and a nozzle, so the line says
                // which side of its own thresholds the injection pressure came
                // in on, the two thresholds, the band between them and how far
                // the tubing pressure pulled the opening pressure off its
                // test-rack value, and the mass rate the port passed.
                static const char* dispositionName[] = {"CLOSED", "OPEN",
                                                        "IN-SPREAD"};
                line += " valve " + std::string(dispositionName[f.valveDisposition])
                      + " pvo " + num(f.valveOpeningPressure)
                      + " pvc " + num(f.valveClosingPressure)
                      + " spread " + num(f.valveSpread)
                      + " ppe " + num(f.valveProductionEffect)
                      + " tro " + num(f.valveTestRackOpening)
                      + " m " + num(f.massRate)
                      + (f.valveChoked ? " SONIC" : "");
            }
            else if (f.card.state >= 0)
            {
                // 5.90 (D1 increment 4): a rod pump row has no wall law either,
                // and what it does have is a card. The four loads say where the
                // polished rod and the plunger top out and bottom out, the
                // stretch and the effective stroke say what the fluid load cost
                // the string, and the rate, work and power say what came of it.
                // The parallelogram itself is not spelled out: it is fixed by
                // (stroke, stretch, wmin, wmax), and the checker draws it.
                static const char* cardStateName[] = {"FULL", "NO-LOAD",
                                                      "STALLED"};
                line += " rod " + std::string(cardStateName[f.card.state])
                      + " wmax " + num(f.card.maxLoad)
                      + " wmin " + num(f.card.minLoad)
                      + " dmax " + num(f.card.downholeMaxLoad)
                      + " dmin " + num(f.card.downholeMinLoad)
                      + " wr " + num(f.card.rodWeightInFluid)
                      + " fo " + num(f.card.fluidLoad)
                      + " fomax " + num(f.card.fluidLoadMax)
                      + " upthrust " + num(f.card.upthrust)
                      + " stretch " + num(f.card.stretch)
                      + " stroke " + num(f.card.stroke)
                      + " seff " + num(f.card.effectiveStroke)
                      + " ev " + num(f.card.efficiency)
                      + " disp " + num(f.card.displacement)
                      + " m " + num(f.card.massRate)
                      + " work " + num(f.card.workPerCycle)
                      + " power " + num(f.card.hydraulicPower)
                      + " cbe " + num(f.card.counterbalance);
            }
            else if (f.separatorState >= 0)
            {
                // 5.231 (H3): a separator row has no wall law and no marched
                // station -- its own line below carries the whole statement.
            }
            else
            {
                // Re is re-derived by the steady checkers from the station
                // table (rho, mu) and the mass balance. A 12-significant-digit
                // print carries a half-ulp relative error around 9.1e-13 on a
                // Reynolds number this size, which leaves no headroom under the
                // 1e-12 self-consistency check; emit round-trip precision
                // (num17) for it. f keeps num(): its own checks sit at 1e-10
                // or looser, and the twin/equality parsers compare it bitwise.
                line += " Re " + num17(f.reynolds) + " f "
                      + num(f.frictionFactor);
            }
            line += " dp " + num(f.dpTotal);
            // 5.144 (G6): the passive thermal march's outlet temperature;
            // absent (0) on every isothermal path, so no existing line
            // gains a token.
            if (f.temperature > 0)
                line += " T " + num(f.temperature);
            if (!f.pvtFlashStations.empty())
                line += " sigmaOutlet " + num17(f.sigmaOutlet);
            if (f.dpValve != 0) line += " dpValve " + num(f.dpValve);
            if (f.dpPump != 0) line += " dpPump " + num(f.dpPump);
            // Steady flow assurance: the pig's own share of this row's drop,
            // booked on the pipe it rides. Printed on every pig pipe so the
            // zero of a dead line is a statement, not a missing token.
            if (pipe.pigOn) line += " dpPig " + num(f.dpPig);
            // The user device's own net series resistance (negative when
            // the machine lifts) and its reported shaft power, booked on
            // the pipe it rides. Printed on every device pipe so the zero
            // of a dead line is a statement, not a missing token.
            if (pipe.deviceOn)
                line += " dpDevice " + num(f.dpDevice)
                      + " devPower " + num(f.deviceShaftPower)
                      // 5.425 (T29): the marched row's dQ/d(dpTotal) conductance, now
                      // including d(dpDevice)/dp for a back-pressure-sensitive device,
                      // printed so a checker can grade it against the row's own response.
                      + " rowConductance " + num(f.conductance);
            // 5.191: the PCP's own rise, on the machine that priced it.
            if (f.dpPcp != 0) line += " dpPcp " + num(f.dpPcp);
            // 5.192: the jet pump's own rise, plus its own readout line --
            // the two streams are only legible if q_n, q_s and r are printed
            // beside the combined rate on the pipe line.
            if (f.jetState >= 0) line += " dpJet " + num(f.dpJet);
            // 5.463 (D1): the ESP rise on its own slot.
            if (f.dpEsp != 0) line += " dpEsp " + num(f.dpEsp);
            // 5.645 (G1): MAP/PGL table lift on its own slot.
            if (f.dpTableMachine != 0) line += " dpMap " + num(f.dpTableMachine);
            // 5.463 (D1): completion series drops (ICD / perforation / meter)
            // priced on the row's solved rate. Zero-read on a row without one.
            if (pipe.icdOn || pipe.perfOn || pipe.meterOn)
                line += " dpCompletion " + num(f.dpDevice);
            // 5.464 (D2): two-arm conductance audit. Printed only on a row that
            // declared analyticDeriv, so every undeclared line stays bit-identical.
            if (pipe.analyticDeriv)
                line += " condAnalytic " + num17(f.conductanceAnalytic)
                      + " condFd " + num17(f.conductanceFd)
                      + " probeMarches " + num(f.probeMarches)
                      + " floorHits " + num(f.floorHits)
                      + " frSlope " + num17(f.frSlopeDbg)
                      + " devRes " + num17(f.devResDbg);
            // 5.156 (P10): the compressor's passive readouts. Absent (ratio
            // 1) on every other path, so no existing line gains a token.
            if (f.compressorRatio != 1)
            {
                line += " cmpRatio " + num(f.compressorRatio)
                      + " cmpBoost " + num(f.compressorBoost)
                      + " cmpPower " + num(f.compressorPower)
                      + " cmpT2 " + num(f.compressorTemperatureOut);
            }
            if (f.transition.band >= 0)
            {
                line += " He " + num(f.transition.hedstrom)
                      + " ReB " + num(f.transition.rePlastic)
                      + " ReBt " + num(f.transition.reTransition)
                      + " Qt " + num(f.transition.rateAtTransition)
                      + " dpQt " + num(f.transition.dpAtTransition)
                      + " Vrelt " + num(f.transition.relTransitionSpeed)
                      + " band "
                      + num(static_cast<double>(f.transition.band))
                      + (f.transition.pastLaminarLimit ? " pastTransition"
                                                       : " belowTransition");
            }
            log::info(line);
            // 5.231 (H3): the separator row's own line -- the allocation the
            // flash made at the stage pressure the network solved. Round-trip
            // precision: the twin case against the chflow-separator app and
            // the mass closure are both checked tighter than 1e-9.
            if (f.separatorState >= 0)
            {
                log::info("separator " + f.name
                          + " stageP " + num17(f.sepStagePressure)
                          + " outletP " + num17(f.sepOutletPressure)
                          + " feed " + num17(f.sepFeedMassRate)
                          + " liquid " + num17(f.sepLiquidMassRate)
                          + " gas " + num17(f.sepGasMassRate)
                          + " entrained " + num17(f.sepEntrainedMassRate)
                          + " closure " + num17(f.sepClosure)
                          + " rs " + num17(f.sepRs)
                          + " bo " + num17(f.sepBo)
                          + " bg " + num17(f.sepBg)
                          + " gasLiberated " + num17(f.sepGasLiberated)
                          + " qLiq " + num17(f.sepLiquidRate)
                          + " qGas " + num17(f.sepGasEdgeRate)
                          + " qGasStd " + num17(f.sepGasStdRate));
            }
            // 5.234 (H3): the QMOM march's own line -- the outlet population,
            // the Sauter diameter it reached and the viscosities the last
            // segment charged, so a checker can replay the residence-time
            // march from the case text and the solved rate alone.
            if (f.qmomState >= 0)
            {
                log::info("qmom " + f.name
                          + " m0 " + num17(f.qmomM0)
                          + " m1 " + num17(f.qmomM1)
                          + " m2 " + num17(f.qmomM2)
                          + " m3 " + num17(f.qmomM3)
                          + " d32 " + num17(f.qmomD32)
                          + " muBase " + num17(f.qmomMuBase)
                          + " muEff " + num17(f.qmomMuEff));
            }
            // 5.194 (G6d): the entry state a feedback march booked its mass at,
            // and that mass itself -- so a checker closes rho v A = m from the
            // case text and the station readouts without trusting an internal.
            if (f.marchTemperatureFeedback)
                log::info("pvtfb ", f.name, " Tin ",
                          num(net.pvtFluid.temperature), " rhoIn ",
                          num17(f.marchEntryDensity), " m ",
                          num17(f.marchMassRate));
            // 5.193 (G9): a surveyed arc, stated back as the numbers the
            // march was charged for: the integral the survey claims (`dz`),
            // the span of sin(theta) the 24 segments actually sampled
            // (`sinmin` / `sinmax`), and then one point per segment so a
            // checker can re-derive every gravity term without a solver rerun.
            if (pipe.surveyOn)
            {
                const std::vector<double> ssin = surveySegSinOf(pipe, 24);
                double smin = 1.0, smax = -1.0;
                for (double v : ssin)
                {
                    smin = std::min(smin, v);
                    smax = std::max(smax, v);
                }
                log::info("survey ", f.name, " dz ", num(surveyElevationOf(pipe)),
                          " sinmin ", num(smin), " sinmax ", num(smax),
                          " st ", static_cast<int>(pipe.surveyMd.size()),
                          " seg ", static_cast<int>(ssin.size()));
                const double dsSeg = pipe.length / static_cast<double>(ssin.size());
                for (std::size_t k = 0; k < ssin.size(); ++k)
                    log::info("surveypt ", f.name, " k ", static_cast<int>(k),
                              " md ", num((static_cast<double>(k) + 0.5) * dsSeg),
                              " sin ", num(ssin[k]));
            }
            // 5.192 (G8): the jet pump's own line -- the two streams made
            // explicit. `qd` is the row rate the network solved, `qn` the
            // declared motive stream it was split by, `qs` the entrained
            // remainder, `r = qs/qn`. `supply` is the pressure the nozzle
            // needs upstream (p_s + rho v_n^2/2) read at the row's own
            // upstream node, so a power-fluid pump can be sized against it;
            // `rise` is the throat balance's own dp, the same number the
            // pipe line carries as dpJet.
            if (f.jetState >= 0)
            {
                static const char* jetStateName[] = {"PUMPING", "NO-SUCTION",
                                                     "FREE-JET"};
                const double qn = pipe.jetMotiveRate;
                const double qs = f.flowRate - qn;
                const double vn = qn / pipe.jetNozzleArea;
                const double pUp =
                    res.nodePressure[net.nodeIndex(pipe.fromName)];
                std::string jline = "jet " + f.name
                                   + " state " + jetStateName[f.jetState]
                                   + " m " + num(pipe.jetThroatArea
                                                 / pipe.jetNozzleArea)
                                   + " r " + num(f.jetFlowRatio)
                                   + " vn " + num(vn)
                                   + " qn " + num(qn) + " qs " + num(qs)
                                   + " qd " + num(f.flowRate)
                                   + " rise " + num(-f.dpJet)
                                   + " supply "
                                   + num(pUp + 0.5 * net.fluid.rho * vn * vn);
                // The element solver itself, called at the state the row
                // settled on: the printed `resid` is ITS momentum balance's
                // own residual, so the row's rise and the card's rise are
                // compared rather than asserted by comment. Only inside the
                // card's envelope, though: the clamped states (no suction,
                // free jet) sit outside [0, (m-1) q_n] by definition.
                if (f.jetState == 0)
                {
                    JetPump jp;
                    jp.nozzleArea = pipe.jetNozzleArea;
                    jp.throatArea = pipe.jetThroatArea;
                    jp.throatLength = pipe.jetThroatLength;
                    jp.frictionFactor = pipe.jetFrictionFactor;
                    jp.fluidDensity = net.fluid.rho;
                    JetPumpOperation jo;
                    jo.motiveRate = qn;
                    jo.imposeSuctionRate = true;
                    jo.suctionRate = qs;
                    jo.dischargePressure =
                        res.nodePressure[net.nodeIndex(pipe.toName)];
                    const JetPumpSolution js = jetPumpSolve(jp, jo);
                    jline += " cardRise "
                           + num(js.dischargePressure - js.suctionPressure)
                           + " resid " + num(js.momentumResidual)
                           + " eff " + num(js.efficiency)
                           + " N " + num(js.headRatio);
                }
                log::info(jline);
                // 5.475 (G1): the OLGA "Jet pump" output group's honest
                // subset on its own `jetPumpOut` line. The element's own
                // discharge pressure is p_from + rise (the row's downstream
                // node sits behind the pipe's wall loss), so the card's
                // pressure ratio and efficiency are recomputed at that state
                // rather than read off a different (node-pressure) balance.
                // A distinct first word keeps the `jet` line above and every
                // other pre-existing line byte-identical; a network with no
                // jet pump prints none.
                {
                    const double rho = net.fluid.rho;
                    const double rise = -f.dpJet;
                    const double pS = pUp;
                    const double pD = pS + rise;
                    const double supply = pUp + 0.5 * rho * vn * vn;
                    const double N = (supply - pD > 0.0 && rise > 0.0)
                                         ? rise / (supply - pD)
                                         : 0.0;
                    const double eff = f.jetFlowRatio * N;
                    JetPump jp;
                    jp.nozzleArea = pipe.jetNozzleArea;
                    jp.throatArea = pipe.jetThroatArea;
                    jp.throatLength = pipe.jetThroatLength;
                    jp.frictionFactor = pipe.jetFrictionFactor;
                    jp.fluidDensity = rho;
                    const JetPumpOutReadout jout = jetPumpOutOf(
                        jp, rho, qn, qs, pS, pD, supply, f.jetFlowRatio,
                        N, eff);
                    log::info("jetPumpOut ", f.name,
                              " GPOWER ", num(jout.gpower),
                              " GSUCTION ", num(jout.gsuction),
                              " GDIFFUSER ", num(jout.gdiffuser),
                              " PPOWERIN ", num(jout.ppowerin),
                              " PPOWEROUT ", num(jout.ppowerout),
                              " PDIFFUSEROUT ", num(jout.pdiffuserout),
                              " DPPOWER ", num(jout.dppower),
                              " DPMIXTUBE ", num(jout.dpmixTube),
                              " UTHROAT ", num(jout.uthroat),
                              " USUCTIONIN ", num(jout.usuctionin),
                              " flowRatio ", num(jout.flowRatio),
                              " headRatio ", num(jout.headRatio),
                              " efficiency ", num(jout.efficiency),
                              " ICPOWER ", jout.icpower,
                              " ICSUCTION ", jout.icsuction);
                }
            }
            // 5.158 (P18): the slug-start forecast, printed only for a pipe
            // that declared slugPrediction{}; an undeclared case gains not a
            // single byte.
            if (pipe.slugDeclared)
            {
                anySlugDeclared = true;
                const SlugReadout sl = slugReadoutOf(pipe, f);
                bool anyStart = false;
                for (std::size_t k = 0; k < sl.dips.size(); ++k)
                {
                    const SlugDipReadout& d = sl.dips[k];
                    if (d.slugStart) anyStart = true;
                    log::info("slug ", f.name, " dip ", k, " s ", num(d.s),
                              " vol ", num(d.volume), " criterion ",
                              num(d.criterion), " regime ", regimeName(d.regime),
                              d.slugStart ? " SLUG-START" : " NO-SLUG");
                }
                log::info("slug ", f.name, " dips ", sl.dips.size());
                if (anyStart) slugRiskPipes.push_back(f.name);
            }
            // 5.159 (P22): the erosion / hydrate / corrosion risk lines, on a
            // pipe that declared riskReport{} only.
            if (pipe.riskDeclared)
            {
                const RiskReadout rk = riskReadoutOf(pipe, net.blackOil, f);
                if (rk.erosionOn)
                {
                    log::info("risk ", f.name, " erosion seg ", rk.erosionSeg,
                              " vm ", num(rk.erosionVm), " velim ",
                              num(rk.erosionVelim), " ratio ",
                              num(rk.erosionRatio),
                              rk.erosionRatio > 1.0 ? " OVER" : " OK",
                              " over ", rk.erosionOverCount);
                }
                if (rk.hydrateOn)
                {
                    static const char* gradeName[] = {"NONE", "LOW", "MEDIUM",
                                                      "HIGH"};
                    log::info("risk ", f.name, " hydrate seg ", rk.hydrateSeg,
                              " p ", num(rk.hydrateP), " T ", num(rk.hydrateT),
                              " Teq ", num(rk.hydrateTeq), " dTsub ",
                              num(rk.hydrateSubcool), " ",
                              gradeName[rk.hydrateGrade]);
                }
                if (rk.corrosionOn)
                {
                    static const char* co2BandName[] = {"LOW", "MEDIUM", "HIGH"};
                    log::info("risk ", f.name, " corrosion co2p ",
                              num(rk.co2Partial), " band ",
                              co2BandName[rk.co2Band], " h2sp ",
                              num(rk.h2sPartial), rk.sour ? " SOUR" : " SWEET");
                }
            }
            // 5.330: the SCALE_DEPOSIT profile lines, on a pipe that declared
            // scaleReport{} only. One row per march segment plus a summary;
            // every column is re-derivable from the printed p and the case's
            // declared chemistry alone.
            if (pipe.scaleReportDeclared)
            {
                const ScaleProfileReadout sp = scaleProfileReadoutOf(pipe, f);
                for (std::size_t k = 0; k < sp.x.size(); ++k)
                    log::info("scaleProf ", f.name, " seg ", k, " x ",
                              num(sp.x[k]), " p ", num(sp.p[k]), " omega ",
                              num(sp.omega[k]), " delta ", num(sp.delta[k]),
                              " gmPerM ", num(sp.gmPerM[k]), " lbPerFt ",
                              num(sp.lbPerFt[k]));
                log::info("scaleProf ", f.name, " worst ", sp.worstSeg,
                          " totalMass ", num(sp.totalMass), " segs ",
                          sp.x.size());
            }
            // Steady flow assurance: the WAX profile lines, on a pipe that
            // declared wax{} only. One row per march segment plus a summary;
            // every column is re-derivable from the printed T, the case's
            // declared ramp and the bore alone.
            if (faOn && pipe.waxDeclared)
            {
                const WaxProfileReadout& wr = faRep.wax[pi];
                for (std::size_t k = 0; k < wr.x.size(); ++k)
                    log::info("waxProf ", f.name, " seg ", k, " x ",
                              num(wr.x[k]), " T ", num(wr.t[k]), " f ",
                              num(wr.f[k]), " delta ", num(wr.delta[k]),
                              " kgPerM ", num(wr.kgPerM[k]));
                log::info("waxProf ", f.name, " worst ", wr.worstSeg,
                          " totalMass ", num(wr.totalMass), " segs ",
                          wr.x.size(), " deltaAvg ", num(wr.deltaAvg),
                          " bore ", num(wr.effectiveBore), " feedback ",
                          pipe.waxFeedback ? "on" : "off");
            }
            // Steady flow assurance: the SAND bed profile lines, on a pipe
            // that declared sand{} only. The printed u is the march's own
            // segment velocity, so the bed height, the free area and the
            // equivalent bore are all re-derivable from it and the case.
            if (faOn && pipe.sandDeclared)
            {
                const SandProfileReadout& sr = faRep.sand[pi];
                for (std::size_t k = 0; k < sr.x.size(); ++k)
                    log::info("sandProf ", f.name, " seg ", k, " x ",
                              num(sr.x[k]), " u ", num(sr.u[k]), " h ",
                              num(sr.h[k]), " area ", num(sr.area[k]));
                log::info("sandProf ", f.name, " worst ", sr.worstSeg,
                          " segs ", sr.x.size(), " freeAreaAvg ",
                          num(sr.freeAreaAvg), " bore ",
                          num(sr.effectiveBore), " priced ",
                          num(sr.pricedBore), " sandRate ",
                          num(sr.sandMassRate), " fraction ",
                          num(pipe.sandFraction), " vc ",
                          num(pipe.sandCriticalVelocity), " rho ",
                          num(pipe.sandDensity));
            }
            // 5.188 (G6b): the per-segment P/T profile of a thermal pipe, read
            // off the march that produced the pipe line above. One point per
            // segment inlet (x measured from the pipe inlet); the pipe line's
            // own `T` token is the outlet. Neither the anchors nor this
            // profile is a new physics - the hydraulics never read it.
            if (pipe.thermalOn()
                && f.marchSegX.size() == f.marchSegTemperature.size()
                && f.marchSegX.size() == f.marchSegPressure.size())
            {
                for (std::size_t k = 0; k < f.marchSegX.size(); ++k)
                {
                    std::string extra;
                    // 5.459 (K1): when the black-oil march priced its state at its own
                    // temperature, publish the numbers it priced with - the density and
                    // viscosity the row marched on, plus the solution GOR and oil FVF
                    // they came from. A checker recomputes Standing / Vazquez-Beggs /
                    // Beggs-Robinson in Python from this segment's own (p, T) and
                    // demands the same digits, so "the march used a temperature-
                    // dependent state" becomes an audited claim instead of a comment.
                    // Absent on every path that does not price this way.
                    if (k < f.marchSegRhoL.size() && k < f.marchSegMuL.size()
                        && k < f.marchSegRs.size() && k < f.marchSegBo.size())
                        extra = " rhoL " + num17(f.marchSegRhoL[k])
                              + " muL " + num17(f.marchSegMuL[k])
                              + " rs " + num17(f.marchSegRs[k])
                              + " bo " + num17(f.marchSegBo[k]);
                    log::info("thermal ", f.name, " pt ", k, " x ",
                              num(f.marchSegX[k]), " p ",
                              num(f.marchSegPressure[k]), " T ",
                              num(f.marchSegTemperature[k]), extra);
                }
                // 5.188: the march's own exit point, so the outlet is read
                // off the same integration rather than off the node pressure
                // (which the outer solve may still be a tolerance away from).
                log::info("thermal ", f.name, " pt ", f.marchSegX.size(), " x ",
                          num(pipe.length), " p ", num(f.marchOutletPressure),
                          " T ", num(f.temperature));
                log::info("thermal ", f.name, " u ", num(f.marchThermalU),
                          " rout ", num(pipe.insulationOuterRadius),
                          " pts ", f.marchSegX.size(), " Tout ",
                          num(f.temperature));
                // 5.189: when the coefficient came from the EOS, say which EOS
                // and print the entry-state mu the march used, so the number
                // is re-derivable from the case without a solver rerun.
                if (f.marchJtMode != 0)
                {
                    log::info("thermal ", f.name, " jt ",
                              f.marchJtMode == 2 ? "eosSrk" : "eos",
                              " mu ", num(f.marchJouleThomson));
                    // 5.189: the coefficient at each segment's own state, the
                    // same (T, p) the march used. The accumulated drop is the
                    // trapezoid of these numbers against the p grid, so a
                    // checker can re-derive T_out and the mu curve apart.
                    for (std::size_t k = 0; k < f.marchSegX.size(); ++k)
                        log::info("thermal ", f.name, " jtpt ", k, " p ",
                                  num(f.marchSegPressure[k]), " T ",
                                  num(f.marchSegTemperature[k]), " mu ",
                                  num(net.pvtFluid.eosJouleThomson(
                                      f.marchSegTemperature[k],
                                      f.marchSegPressure[k],
                                      pipe.heatCapacity,
                                      f.marchJtMode == 2)));
                }
            }
            // 5.476 (OLGA-keys / WALL group): the wall declaration stated
            // back on its own line, only for a pipe carrying wall{}.
            if (pipe.wallDeclared)
            {
                log::info("wallOut ", f.name,
                          " elastic ", pipe.elasticOn ? "ON" : "OFF",
                          " kappa ", num17(pipe.radialFlexibility),
                          " areaScale ", num17(pipe.elasticAreaScale),
                          " U ", num17(pipe.wallHeatTransfer),
                          " power ", num17(pipe.wallPower),
                          " layers ", pipe.wallLayerCount,
                          " outerRadius ", num17(pipe.wallOuterRadius));
            }
        }
        if (anySlugDeclared)
        {
            std::string line = "slug risk pipes";
            if (slugRiskPipes.empty()) line += " none";
            else for (const std::string& s : slugRiskPipes) line += " " + s;
            log::info(line);
        }

        // Steady flow assurance: the pig summary. The pressures either side
        // of the pig are read off the march that priced the row: the black-
        // oil line's own per-segment pressure profile interpolated at the
        // pig's chainage (flow coordinates), the constant-property line's
        // uniform drop. p2 = p1 - dp is the identity the checker closes, and
        // dpTotal = dpFriction + dpPig (+ rho g dz on the single-phase row)
        // closes the row.
        if (net.pigging.on)
        {
            const std::size_t pk =
                pipePosOf(net, net.pigging.pipeName, "pigging{}:");
            const NetworkPipe& pig = net.pipes[pk];
            const PipeFlowResult& f = res.pipeFlows[pk];
            const double s = net.pigging.chainage;
            const bool forward = f.flowRate >= 0.0;
            const double sf = forward ? s : pig.length - s;
            const double pUpNode = forward
                ? res.nodePressure[static_cast<std::size_t>(pig.from)]
                : res.nodePressure[static_cast<std::size_t>(pig.to)];
            double p1;
            if (net.hasBlackOil && !f.marchSegPressure.empty())
            {
                const int n = static_cast<int>(f.marchSegPressure.size());
                const double ds = pig.length / n;
                int k = static_cast<int>(sf / ds);
                if (k > n - 1) k = n - 1;
                if (k < 0) k = 0;
                const double frac = (sf - k * ds) / ds;
                const double pNext = k + 1 < n
                    ? f.marchSegPressure[static_cast<std::size_t>(k + 1)]
                    : f.marchOutletPressure;
                p1 = f.marchSegPressure[static_cast<std::size_t>(k)]
                   + frac * (pNext - f.marchSegPressure[
                                    static_cast<std::size_t>(k)]);
            }
            else
            {
                p1 = pUpNode - (f.dpTotal - f.dpPig) * (sf / pig.length);
            }
            const double p2 = p1 - f.dpPig;
            const double pigV = net.pigging.stuck ? 0.0
                                                  : std::abs(f.velocity);
            log::info("pig ", pig.name, " mode ",
                      net.pigging.stuck ? "stuck" : "moving",
                      " x ", num(s), " v ", num(pigV), " dp ", num(f.dpPig),
                      " p1 ", num(p1), " p2 ", num(p2), " rho ",
                      num(f.pigUpstreamDensity), " q ",
                      num(std::abs(f.flowRate)), " gap ",
                      num(net.pigging.gapArea), " force ",
                      num(net.pigging.frictionForce), " cd ",
                      num(net.pigging.cd), " area ",
                      num(0.25 * 3.14159265358979323846 * pig.diameter
                          * pig.diameter));
        }
        // Steady flow assurance: the outer fixed point's bookkeeping. Printed
        // whenever any flow-assurance block is declared, so the report says
        // how many solves the layers cost and how far the last one moved.
        if (faOn)
            log::info("flowAssurance iterations ", faRep.iterations,
                      " maxMove ", num17(faRep.maxMove), " tolerance ",
                      num17(faRep.tolerance), " converged ",
                      faRep.converged ? "yes" : "no");

        log::info("steady solved: iterations=", res.iterations,
                  " residual=", num(res.relativeResidual),
                  res.converged ? " (converged)" : " (NOT converged)");
        // 5.674 (K2) / 5.711: sparse is now the default, but the ledger is
        // printed only for cases that explicitly declared `sparseNewton`, so
        // an undeclared case stays byte-identical to every previous release.
        if (ctl.sparseNewtonDeclared)
            log::info("steady newton solver=", res.newtonSolver,
                      " jacobianNnz=", res.jacobianNnz);

        // §5.728 (CONSREP): the opt-in unified mass / species / energy
        // conservation ledger. The block is read here (the library parser
        // ignores unknown top-level keys), so an undeclared case prints not a
        // byte more than before. `enable false;` also prints nothing; any
        // other key or word is refused loudly.
        SteadyConservationReport consRep;
        bool consComputed = false;
        if (caseDict.has("conservationReport"))
        {
            const Dictionary& crd = caseDict.getDict("conservationReport");
            for (const std::string& k : crd.keys())
                if (k != "enable")
                    cfFatal("conservationReport: unknown key '" + k
                            + "' (only enable is read)");
            const std::string en = crd.getWordOr("enable", "true");
            if (en != "true" && en != "false")
                cfFatal("conservationReport: enable must be true or false, got '"
                        + en + "'");
            if (en == "true")
            {
                consRep = steadyConservationReport(
                    net, res,
                    net.thermalCoupling.on ? &coupleRep : nullptr,
                    (net.compositionTracking.on
                     && compRep.hydraulic.pipeFlows.size() == net.pipes.size())
                        ? &compRep : nullptr);
                consComputed = true;
                const SteadyConservationReport& cr = consRep;
                log::info("conservation report nodes ", cr.nodes, " pipes ",
                          cr.pipes, " boundaryNodes ", cr.boundaryNodes,
                          " species ", static_cast<int>(cr.species.size()),
                          " energy ", cr.energyAvailable ? "yes" : "no");
                auto ledgerLine = [](const std::string& law, const std::string& nm,
                                     const SteadyConservationBalance& b)
                {
                    std::string ln = "conservation " + law;
                    if (!nm.empty()) ln += " " + nm;
                    ln += " inflow " + num17(b.inflow) + " outflow "
                        + num17(b.outflow) + " source " + num17(b.source)
                        + " residual " + num17(b.residual) + " relative "
                        + num17(b.relative);
                    return ln;
                };
                log::info(ledgerLine("mass", "", cr.mass));
                for (const SteadyConservationSpeciesRow& s : cr.species)
                    log::info(ledgerLine("species", s.name, s.balance));
                if (cr.energyAvailable)
                    log::info(ledgerLine("energy", "", cr.energy));
            }
        }

        // 5.424 (T27): steady stream-property (tracer) transport. A post-solve,
        // flow-following readout: it reads the solved rates and writes nothing, so
        // a case that declares no tracers stays byte-identical to every existing run.
        SteadyTracerField tracerField;
        bool tracerComputed = false;
        if (net.tracerCount > 0)
        {
            tracerField = steadyTracerTransport(net, res);
            tracerComputed = true;
            const SteadyTracerField& tf = tracerField;
            for (const std::string& nm : net.tracerNames)
            {
                const int slot = static_cast<int>(
                    std::find(net.tracerNames.begin(), net.tracerNames.end(), nm)
                    - net.tracerNames.begin());
                std::ostringstream ln;
                ln << std::setprecision(17);
                for (std::size_t i = 0; i < net.nodeNames.size(); ++i)
                    if (std::isnan(tf.nodeTracer[i][static_cast<std::size_t>(slot)]))
                        ln << " " << net.nodeNames[i] << " bnd";
                    else
                        ln << " " << net.nodeNames[i] << " "
                           << tf.nodeTracer[i][static_cast<std::size_t>(slot)];
                log::info("nodeTracer ", nm, ":", ln.str());
                std::ostringstream pl;
                pl << std::setprecision(17);
                for (std::size_t k = 0; k < net.pipes.size(); ++k)
                    pl << " " << net.pipes[k].name << " "
                       << tf.pipeTracer[k][static_cast<std::size_t>(slot)];
                log::info("pipeTracer ", nm, ":", pl.str());
            }
            log::info("tracer transport: slots ", net.tracerCount, " sweeps ", tf.sweeps,
                      " move ", num(tf.move), tf.converged ? " (converged)" : " (NOT converged)");
        }

        // 5.160 (P21): the opt-in optimization reports. They append their own
        // lines after the base readout and never touch it, so an undeclared
        // case stays byte-identical.
        if (caseDict.has("diameterOptimization"))
            runDiameterOptimization(caseDict.getDict("diameterOptimization"),
                                    net, ctl);
        if (caseDict.has("gasLiftAllocation"))
            runGasLiftAllocation(caseDict.getDict("gasLiftAllocation"),
                                 caseDict, net, res);

        // Batch-8: opt-in workflow scheduling. Each re-solves a clone of the
        // base network per sweep point / per case and appends its own lines,
        // so a case declaring neither block is byte-identical to every
        // existing case.
        if (caseDict.has("sensitivity"))
            runSensitivity(caseDict.getDict("sensitivity"), net, ctl);
        if (caseDict.has("multiCase"))
            runMultiCase(caseDict.getDict("multiCase"), net, ctl);

        // 5.331: the rod-pump design-rating diagnostics, arithmetic on the
        // cards the base solve already priced. Declared-only, appends lines.
        if (caseDict.has("pumpDesign"))
            runPumpDesign(caseDict.getDict("pumpDesign"), net, res);

        // 5.465 (SC): the slug-catcher volume design, post-solve and read-only
        // on the converged network. Declared-only, appends its own lines.
        if (caseDict.has("slugCatcher"))
            runSlugCatcher(caseDict.getDict("slugCatcher"), net, res);

        // 5.284-5.289 (H4): opt-in node / network analysis readouts. Each
        // block was parsed and validated in loadNetworkFromDict; an undeclared
        // case prints nothing here, so the base readout is byte-identical.
        reportNodeAnalyses(net.analyses);

        // 5.332: the reconcile -> re-solve loop. Runs after the 5.286 report
        // (it applies exactly those reconciled values) and appends its own
        // lines only when declared.
        if (caseDict.has("reconcileNetwork"))
            runReconcileNetwork(caseDict.getDict("reconcileNetwork"), net,
                                res, ctl);

        // Opt-in VTU dump of the solved network (see writeSteadyNetworkVtu).
        // Read only when `output { vtk <path>; }` is declared; without it no
        // file is touched and the stdout above stays byte-identical.
        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            const std::string vtk = od.getWordOr("vtk", "");
            if (!vtk.empty()) writeSteadyNetworkVtu(net, res, vtk);
            // 5.730 (STDRES): `output { json <path>; }` writes the unified
            // structured result document (ResultJson.h) from the same result
            // structs the lines above printed from. Optional sections appear
            // only when the matching result exists (thermal / tracers /
            // conservationReport / compatibilityReport). File-only: stdout
            // stays byte-identical to a run without the block.
            const std::string jsonPath = od.getWordOr("json", "");
            if (!jsonPath.empty())
            {
                resultjson::SteadyResultInput jin;
                jin.net = &net;
                jin.res = &res;
                jin.thermal = net.thermalCoupling.on ? &coupleRep : nullptr;
                jin.tracer = tracerComputed ? &tracerField : nullptr;
                jin.composition = (net.compositionTracking.on
                                   && compRep.hydraulic.pipeFlows.size()
                                          == net.pipes.size())
                                      ? &compRep : nullptr;
                jin.conservation = consComputed ? &consRep : nullptr;
                jin.compatibility = compatComputed ? &compatRows : nullptr;
                resultjson::writeSteadyResultJson(jsonPath, jin);
            }
        }

        return res.converged ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("1d-steady: ", e.what());
        return 1;
    }
}
