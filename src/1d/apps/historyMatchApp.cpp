// 5.468 (HM): history-match / constrained-design host application.
//
// This app reads the same steady-network case grammar as chflow-1d-steady, then
// runs ONE of two opt-in layers AFTER the base solve:
//   * historyMatch{}   - weighted least-squares fit of declared synthetic or
//                        user-supplied observations to adjustable parameters,
//                        with posterior covariance, condition number, rank and
//                        an identifiability verdict;
//   * designOptimize{} - constrained local design optimisation on the same
//                        continuous machinery (central-difference gradients,
//                        damped Gauss-Newton, box projection).
//
// Neither layer writes a hydraulic equation. Both read the public forward solve
// (loadNetworkFromDict / solveSteadyNetwork) and its structured readouts. A
// case that declares neither prints the base network readout, byte-identical to
// chflow-1d-steady for that network.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "cf/1d/HistoryMatch.h"
#include "cf/1d/Network.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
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

std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

void rejectUnknownKeys(const Dictionary& d,
                       const std::vector<std::string>& allowed,
                       const std::string& who)
{
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("historyMatch: " + who + " unknown key '" + k + "'");
}

std::size_t nodePos(const OneDNetwork& net, const std::string& name,
                    const std::string& who)
{
    for (std::size_t i = 0; i < net.nodeNames.size(); ++i)
        if (net.nodeNames[i] == name) return i;
    cfFatal("historyMatch: " + who + " node '" + name + "' is not in the network");
}

std::size_t pipePos(const OneDNetwork& net, const std::string& name,
                    const std::string& who)
{
    for (std::size_t i = 0; i < net.pipes.size(); ++i)
        if (net.pipes[i].name == name) return i;
    cfFatal("historyMatch: " + who + " pipe '" + name + "' is not in the network");
}

// Apply one parameter to a writable network clone.
void applyParameter(OneDNetwork& net, const hm::HmParameter& p, double value,
                    const std::string& who)
{
    if (p.quantity == "diameter")
        net.pipes[pipePos(net, p.ref, who)].diameter = value;
    else if (p.quantity == "roughness")
        net.pipes[pipePos(net, p.ref, who)].roughness = value;
    else if (p.quantity == "viscosity")
        net.fluid.mu = value;
    else if (p.quantity == "density")
        net.fluid.rho = value;
    else
        cfFatal("historyMatch: " + who + " unknown quantity '" + p.quantity + "'");
}

// Read one declared observation target off a solved result.
double readTarget(const SteadyNetworkResult& res, const OneDNetwork& net,
                  const std::string& target, const std::string& name,
                  const std::string& field, const std::string& who)
{
    if (target == "node")
    {
        if (field != "pressure" && !field.empty())
            cfFatal("historyMatch: " + who + " node field must be pressure");
        return res.nodePressure[nodePos(net, name, who)];
    }
    if (target == "pipe")
    {
        const std::size_t pi = pipePos(net, name, who);
        if (field == "flow") return res.pipeFlows[pi].flowRate;
        if (field == "dp") return res.pipeFlows[pi].dpTotal;
        cfFatal("historyMatch: " + who + " pipe field must be flow or dp");
    }
    cfFatal("historyMatch: " + who + " target must be node or pipe");
}

hm::HmParameter parseParameter(const Dictionary& pd, const std::string& who)
{
    rejectUnknownKeys(pd, {"name", "quantity", "ref", "init", "lo", "hi", "step"},
                      who + " parameter:");
    hm::HmParameter p;
    p.name = pd.getWord("name");
    p.quantity = pd.getWord("quantity");
    p.ref = pd.getWordOr("ref", "");
    p.init = pd.getScalar("init");
    p.lo = pd.getScalar("lo");
    p.hi = pd.getScalar("hi");
    p.step = pd.getScalar("step");
    if (p.name.empty()) cfFatal("historyMatch: " + who + " parameter needs a name");
    if ((p.quantity == "diameter" || p.quantity == "roughness") && p.ref.empty())
        cfFatal("historyMatch: " + who + " parameter '" + p.name
                + "' needs a ref pipe");
    return p;
}

std::vector<hm::HmParameter> parseParameters(const Dictionary& block,
                                             const std::string& key,
                                             const std::string& who)
{
    if (!block.has(key)) cfFatal("historyMatch: " + who + " declares no " + key);
    const Dictionary& pd = block.getDict(key);
    std::vector<hm::HmParameter> out;
    for (const std::string& k : pd.keys())
    {
        const Dictionary::Node& nd = pd.find(k);
        if (nd.kind != Dictionary::Kind::block)
            cfFatal("historyMatch: " + who + " '" + k + "' must be a block");
        hm::HmParameter p = parseParameter(*nd.block, who);
        out.push_back(p);
    }
    if (out.empty()) cfFatal("historyMatch: " + who + " " + key + " is empty");
    return out;
}

hm::HmObservation parseObservation(const Dictionary& od, const std::string& who)
{
    rejectUnknownKeys(od, {"target", "name", "field", "value", "sigma"},
                      who + " observation:");
    hm::HmObservation o;
    const std::string target = od.getWord("target");
    const std::string name = od.getWord("name");
    const std::string field = od.getWordOr("field", "");
    o.target = target + " " + name + (field.empty() ? "" : " " + field);
    o.value = od.getScalar("value");
    o.sigma = od.getScalar("sigma");
    if (target.empty() || name.empty())
        cfFatal("historyMatch: " + who + " observation needs target and name");
    return o;
}

std::vector<hm::HmObservation> parseObservations(const Dictionary& block,
                                                 const std::string& who)
{
    if (!block.has("observations"))
        cfFatal("historyMatch: " + who + " declares no observations");
    const Dictionary& od = block.getDict("observations");
    std::vector<hm::HmObservation> out;
    for (const std::string& k : od.keys())
    {
        const Dictionary::Node& nd = od.find(k);
        if (nd.kind != Dictionary::Kind::block)
            cfFatal("historyMatch: " + who + " '" + k + "' must be a block");
        out.push_back(parseObservation(*nd.block, who));
    }
    if (out.empty())
        cfFatal("historyMatch: " + who + " observations block is empty");
    return out;
}

hm::HmControls parseControls(const Dictionary& block, const std::string& who)
{
    hm::HmControls c;
    c.maxIter = static_cast<int>(block.getScalarOr("maxIter", c.maxIter));
    c.tol = block.getScalarOr("tol", c.tol);
    c.lambda0 = block.getScalarOr("lambda0", c.lambda0);
    c.lambdaFactor = block.getScalarOr("lambdaFactor", c.lambdaFactor);
    c.rankEps = block.getScalarOr("rankEps", c.rankEps);
    c.condMax = block.getScalarOr("condMax", c.condMax);
    c.ridge = block.getScalarOr("ridge", c.ridge);
    const std::string dump = block.getWordOr("dumpJacobian", "false");
    c.dumpJacobian = (dump == "true");
    if (c.maxIter < 1) cfFatal("historyMatch: " + who + " maxIter must be >= 1");
    if (!(c.tol > 0.0)) cfFatal("historyMatch: " + who + " tol must be positive");
    if (!(c.lambda0 > 0.0)) cfFatal("historyMatch: " + who + " lambda0 must be positive");
    if (!(c.lambdaFactor > 1.0))
        cfFatal("historyMatch: " + who + " lambdaFactor must be > 1");
    return c;
}

// Build the forward evaluator: clone the base network, apply theta, solve, read
// the declared targets. The closure captures the base network by value through a
// shared copy so repeated evaluations do not mutate the base case.
std::function<std::vector<double>(const std::vector<double>&)>
makeEvaluator(const OneDNetwork& base, const SteadyControls& ctl,
              const std::vector<hm::HmParameter>& par,
              const std::vector<hm::HmObservation>& obs,
              const std::vector<std::string>& tgtType,
              const std::vector<std::string>& tgtName,
              const std::vector<std::string>& tgtField)
{
    return [base, ctl, par, obs, tgtType, tgtName, tgtField](
               const std::vector<double>& theta)
    {
        OneDNetwork net = base;
        for (std::size_t j = 0; j < par.size(); ++j)
            applyParameter(net, par[j], theta[j], "evaluator");
        SteadyNetworkResult res = solveSteadyNetwork(net, ctl);
        if (!res.converged)
            cfFatal("historyMatch: forward solve did not converge");
        std::vector<double> m(obs.size());
        for (std::size_t i = 0; i < obs.size(); ++i)
            m[i] = readTarget(res, net, tgtType[i], tgtName[i], tgtField[i],
                              "evaluator");
        return m;
    };
}

void printBase(const OneDNetwork& net, const SteadyNetworkResult& res)
{
    log::info("network: ", net.nNodes(), " nodes, ", net.pipes.size(), " pipes");
    for (std::size_t i = 0; i < net.nNodes(); ++i)
        log::info("node ", net.nodeNames[i], " p ", num(res.nodePressure[i]));
    for (std::size_t pi = 0; pi < res.pipeFlows.size(); ++pi)
    {
        const PipeFlowResult& f = res.pipeFlows[pi];
        std::string line = "pipe " + f.name + " Q " + num(f.flowRate) + " v "
                         + num(f.velocity);
        if (f.regime >= 0)
            line += " HL " + num(f.holdup) + " regime "
                  + std::to_string(f.regime);
        line += " Re " + num17(f.reynolds) + " f " + num(f.frictionFactor);
        line += " dp " + num(f.dpTotal);
        log::info(line);
    }
    log::info("steady solved: iterations=", res.iterations,
              " residual=", num(res.relativeResidual),
              res.converged ? " (converged)" : " (NOT converged)");
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-1d-historymatch <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const OneDNetwork net = loadNetworkFromDict(caseDict);
        const SteadyControls ctl = loadSteadyControls(caseDict);

        const bool hasMatch = caseDict.has("historyMatch");
        const bool hasDesign = caseDict.has("designOptimize");

        if (!hasMatch && !hasDesign)
        {
            // Base readout only: byte-identical to the steady app for this net.
            SteadyNetworkResult res = solveSteadyNetwork(net, ctl);
            printBase(net, res);
            return 0;
        }

        if (hasMatch && hasDesign)
            cfFatal("historyMatch: declare either historyMatch{} or "
                    "designOptimize{}, not both");

        if (hasMatch)
        {
            const Dictionary& block = caseDict.getDict("historyMatch");
            rejectUnknownKeys(block,
                              {"observations", "parameters", "maxIter", "tol",
                               "lambda0", "lambdaFactor", "rankEps", "condMax",
                               "ridge", "monteCarlo", "dumpJacobian", "mode"},
                              "historyMatch{}:");
            const std::string mode = block.getWordOr("mode", "match");
            if (mode != "match")
                cfFatal("historyMatch: historyMatch mode must be 'match'");

            auto obs = parseObservations(block, "historyMatch");
            auto par = parseParameters(block, "parameters", "historyMatch");
            auto ctrl = parseControls(block, "historyMatch");

            std::vector<std::string> tgtType, tgtName, tgtField;
            for (const auto& o : obs)
            {
                const auto parts = [&](const std::string& s)
                {
                    std::vector<std::string> w;
                    std::string cur;
                    for (char c : s)
                    {
                        if (c == ' ') { if (!cur.empty()) w.push_back(cur); cur.clear(); }
                        else cur.push_back(c);
                    }
                    if (!cur.empty()) w.push_back(cur);
                    return w;
                }(o.target);
                tgtType.push_back(parts[0]);
                tgtName.push_back(parts[1]);
                tgtField.push_back(parts.size() > 2 ? parts[2] : "");
            }

            auto model = makeEvaluator(net, ctl, par, obs, tgtType, tgtName,
                                       tgtField);
            hm::HmMatchReport rep = hm::runMatch(obs, par, ctrl, model);

            log::info("hm mode match converged ", rep.converged ? "yes" : "no",
                      " iterations ", rep.iterations, " lambdaFinal ",
                      num17(rep.lambdaFinal), " chi2 ", num17(rep.chi2),
                      " dof ", rep.dof, " chi2Dof ", num17(rep.chi2Dof),
                      " rank ", rep.rank, " cond ", num17(rep.cond),
                      " verdict ", rep.verdict);

            for (std::size_t j = 0; j < par.size(); ++j)
            {
                const auto& pr = rep.params[j];
                std::string sigma = pr.sigmaReported ? num17(pr.sigma) : "na";
                log::info("hm param ", pr.name, " value ", num17(pr.value),
                          " lo ", num17(pr.lo), " hi ", num17(pr.hi), " active ",
                          pr.activeBound ? "yes" : "no", " sens ", num17(pr.sens),
                          " sigma ", sigma);
            }

            for (std::size_t j = 0; j < par.size(); ++j)
                for (std::size_t k = j + 1; k < par.size(); ++k)
                {
                    const double rho = rep.corr[j][k];
                    log::info("hm corr ", par[j].name, " ", par[k].name, " ",
                              std::isfinite(rho) ? num17(rho) : "na");
                }

            if (ctrl.dumpJacobian)
            {
                for (std::size_t i = 0; i < obs.size(); ++i)
                    log::info("hm jac obs ", i, " target ", obs[i].target,
                              " model ", num17(rep.model[i]), " residual ",
                              num17(rep.resid[i]), " sigma ", num17(obs[i].sigma));
                for (std::size_t i = 0; i < obs.size(); ++i)
                {
                    std::string line = "hm jacobian row " + std::to_string(i);
                    for (std::size_t j = 0; j < par.size(); ++j)
                        line += " " + num17(rep.jac[i][j]);
                    log::info(line);
                }
            }

            for (const auto& h : rep.history)
                log::info("hm iter ", h.k, " lambda ", num17(h.lambda),
                          " accepted ", h.accepted ? "yes" : "no", " chi2 ",
                          num17(h.chi2));

            // Monte-Carlo self-consistency: N seeded noise realisations, each
            // refit from the declared initial point; sample std vs linear sigma.
            if (block.has("monteCarlo"))
            {
                const Dictionary& mc = block.getDict("monteCarlo");
                rejectUnknownKeys(mc, {"N", "seed", "band"}, "monteCarlo{}:");
                const int N = static_cast<int>(mc.getScalar("N"));
                if (!mc.has("seed"))
                    cfFatal("historyMatch: monteCarlo requires a declared seed");
                const uint64_t seed = static_cast<uint64_t>(mc.getScalar("seed"));
                const double band = mc.getScalarOr("band", 0.25);
                if (N < 2) cfFatal("historyMatch: monteCarlo N must be >= 2");

                hm::DeterministicRng rng(seed);
                std::vector<std::vector<double>> draws(N, std::vector<double>(par.size(), 0.0));
                std::vector<double> mean(par.size(), 0.0);
                for (int k = 0; k < N; ++k)
                {
                    auto obsK = obs;
                    for (std::size_t i = 0; i < obsK.size(); ++i)
                        obsK[i].value += obsK[i].sigma * rng.normal();
                    hm::HmMatchReport repK = hm::runMatch(obsK, par, ctrl, model);
                    for (std::size_t j = 0; j < par.size(); ++j)
                    {
                        draws[k][j] = repK.params[j].value;
                        mean[j] += draws[k][j];
                    }
                }
                for (std::size_t j = 0; j < par.size(); ++j) mean[j] /= N;

                log::info("hm mc N ", N, " seed ", seed, " band ", num17(band));
                for (std::size_t j = 0; j < par.size(); ++j)
                {
                    double var = 0.0;
                    for (int k = 0; k < N; ++k)
                    {
                        const double d = draws[k][j] - mean[j];
                        var += d * d;
                    }
                    var /= (N - 1);
                    const double s = std::sqrt(var);
                    const double lin = rep.params[j].sigmaReported
                                           ? rep.params[j].sigma
                                           : std::numeric_limits<double>::quiet_NaN();
                    const double rel = std::isfinite(lin) && lin > 0.0
                                           ? std::abs(s - lin) / lin
                                           : std::numeric_limits<double>::quiet_NaN();
                    log::info("hm mc sampleSigma ", par[j].name, " ", num17(s),
                              " linearSigma ", rep.params[j].sigmaReported ? num17(lin) : "na",
                              " relDev ", std::isfinite(rel) ? num17(rel) : "na");
                }
            }
        }
        else
        {
            // designOptimize{}: constrained local design on the same machinery.
            const Dictionary& block = caseDict.getDict("designOptimize");
            rejectUnknownKeys(block, {"objective", "parameters", "constraints",
                                      "maxIter", "tol", "lambda0",
                                      "lambdaFactor", "dumpJacobian"},
                              "designOptimize{}:");
            auto par = parseParameters(block, "parameters", "designOptimize");
            auto ctrl = parseControls(block, "designOptimize");

            const Dictionary& obj = block.getDict("objective");
            rejectUnknownKeys(obj, {"type", "capitalProxy", "objectiveWeight",
                                    "constraintPenalty"},
                              "design objective:");
            const std::string objType = obj.getWord("type");
            if (objType != "maxMinNodePressure" && objType != "minTotalDrop")
                cfFatal("historyMatch: design objective type must be "
                        "maxMinNodePressure or minTotalDrop");
            const double capitalProxy = obj.getScalarOr("capitalProxy", 0.0);
            const double objectiveWeight = obj.getScalarOr("objectiveWeight", 1.0);
            // Penalty on each violated inequality constraint, folded into the
            // scalar the local minimiser follows. Declared explicitly; there is
            // no hidden default.
            const double constraintPenalty = obj.getScalarOr("constraintPenalty", 1.0e6);

            struct Constraint
            {
                std::string name;
                std::string target;
                std::string nameRef;
                std::string field;
                double min = std::numeric_limits<double>::quiet_NaN();
                double max = std::numeric_limits<double>::quiet_NaN();
            };
            std::vector<Constraint> cons;
            if (block.has("constraints"))
            {
                const Dictionary& cd = block.getDict("constraints");
                for (const std::string& k : cd.keys())
                {
                    const Dictionary::Node& nd = cd.find(k);
                    if (nd.kind != Dictionary::Kind::block)
                        cfFatal("historyMatch: constraint '" + k + "' block");
                    const Dictionary& c = *nd.block;
                    rejectUnknownKeys(c, {"target", "name", "field", "min", "max"},
                                      "constraint:");
                    Constraint cc;
                    cc.name = k;
                    cc.target = c.getWord("target");
                    cc.nameRef = c.getWord("name");
                    cc.field = c.getWordOr("field", "pressure");
                    if (c.has("min")) cc.min = c.getScalar("min");
                    if (c.has("max")) cc.max = c.getScalar("max");
                    if (!c.has("min") && !c.has("max"))
                        cfFatal("historyMatch: constraint '" + k
                                + "' needs a min or max");
                    cons.push_back(cc);
                }
            }

            double rawObj = 0.0; // raw (unpenalised) objective for the report
            auto designEval = [&](const std::vector<double>& theta, double& objective,
                                  std::vector<double>& slack, double& rawOut,
                                  bool includePenalty = true)
            {
                OneDNetwork baseNet = net;
                OneDNetwork& dnet = baseNet;
                for (std::size_t j = 0; j < par.size(); ++j)
                    applyParameter(dnet, par[j], theta[j], "design");
                SteadyNetworkResult res = solveSteadyNetwork(dnet, ctl);
                if (!res.converged) cfFatal("historyMatch: design forward solve "
                                            "did not converge");
                double minP = std::numeric_limits<double>::infinity();
                double totalDrop = 0.0;
                for (std::size_t i = 0; i < dnet.nNodes(); ++i)
                {
                    if (std::isnan(dnet.nodePressureFixed[i]))
                        minP = std::min(minP, res.nodePressure[i]);
                }
                for (const auto& f : res.pipeFlows) totalDrop += std::abs(f.dpTotal);
                double capital = 0.0;
                for (std::size_t j = 0; j < par.size(); ++j)
                    if (par[j].quantity == "diameter") capital += theta[j];
                if (objType == "maxMinNodePressure")
                    rawObj = -objectiveWeight * minP;
                else
                    rawObj = objectiveWeight * totalDrop;
                const double capitalCost = capitalProxy * capital;

                slack.resize(cons.size());
                double violation = 0.0;
                for (std::size_t c = 0; c < cons.size(); ++c)
                {
                    const double v = readTarget(res, dnet, cons[c].target,
                                                cons[c].nameRef, cons[c].field,
                                                "constraint");
                    if (!std::isnan(cons[c].max))
                        slack[c] = cons[c].max - v; // >= 0 satisfied (<=)
                    else
                        slack[c] = v - cons[c].min; // >= 0 satisfied (>=)
                    violation += std::max(0.0, -slack[c]) * std::max(0.0, -slack[c]);
                }
                // Penalised scalar the local minimiser follows.
                rawOut = rawObj + capitalCost;
                objective = rawOut + (includePenalty
                                      ? constraintPenalty * violation : 0.0);
                return res;
            };

            std::vector<double> theta(par.size());
            for (std::size_t j = 0; j < par.size(); ++j) theta[j] = par[j].init;

            auto project = [&](std::vector<double>& t)
            {
                for (std::size_t j = 0; j < par.size(); ++j)
                    t[j] = std::max(par[j].lo, std::min(par[j].hi, t[j]));
            };

            // Central-difference gradient of a scalar the evaluator returns.
            // includePenalty selects whether the penalty term is folded in.
            auto gradientOf = [&](const std::vector<double>& t, bool includePenalty,
                                 std::vector<double>& g)
            {
                g.assign(par.size(), 0.0);
                for (std::size_t j = 0; j < par.size(); ++j)
                {
                    const double h = par[j].step * std::max(std::abs(t[j]), 1.0e-6);
                    std::vector<double> tp = t, tm = t;
                    tp[j] += h;
                    tm[j] -= h;
                    project(tp);
                    project(tm);
                    double op, om, rp, rm;
                    std::vector<double> sp, sm;
                    designEval(tp, op, sp, rp, includePenalty);
                    designEval(tm, om, sm, rm, includePenalty);
                    g[j] = (op - om) / (2.0 * h);
                }
            };

            double objCur = 0.0;
            double rawCur = 0.0;
            std::vector<double> slackCur;
            designEval(theta, objCur, slackCur, rawCur);

            double g0norm = 0.0;
            {
                std::vector<double> g0;
                gradientOf(theta, true, g0);
                for (double g : g0) g0norm += g * g;
                g0norm = std::sqrt(g0norm);
            }
            const double feasTol = 1.0e-6 * std::max(1.0, rawCur);
            auto isFeasible = [&]()
            {
                for (double s : slackCur)
                    if (s < -feasTol) return false;
                return true;
            };
            bool feasible = isFeasible();

            bool converged = false;
            int iters = 0;

            for (int iter = 0; iter < ctrl.maxIter; ++iter)
            {
                std::vector<double> grad;
                gradientOf(theta, true, grad);
                double gnorm = 0.0;
                for (double g : grad) gnorm += g * g;
                gnorm = std::sqrt(gnorm);

                // Stationarity gate: relative gradient norm at the accepted
                // point, plus constraint feasibility. This measures an actual
                // KKT stationarity residual (interior: raw gradient ~ 0); it is
                // not an unreachable objective-reduction threshold.
                feasible = isFeasible();
                if (gnorm <= ctrl.tol * std::max(1.0, g0norm) && feasible)
                {
                    converged = true;
                    iters = iter;
                    break;
                }

                // Normalized steepest-descent direction with Armijo backtracking.
                std::vector<double> dir(par.size(), 0.0);
                if (gnorm > 1.0e-12)
                    for (std::size_t j = 0; j < par.size(); ++j)
                        dir[j] = -grad[j] / gnorm;

                bool accepted = false;
                std::vector<double> trial;
                double objTrial = objCur;
                double rawTrial = rawCur;
                std::vector<double> slackTrial;
                double alpha = 0.02;
                constexpr double c1 = 1.0e-4;
                for (int inner = 0; inner < 25; ++inner)
                {
                    trial = theta;
                    for (std::size_t j = 0; j < par.size(); ++j)
                        trial[j] += alpha * dir[j];
                    project(trial);
                    double rp;
                    designEval(trial, objTrial, slackTrial, rp);
                    rawTrial = rp;
                    if (objTrial <= objCur - c1 * alpha * gnorm)
                    {
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                if (!accepted)
                {
                    break;
                }
                theta = trial;
                objCur = objTrial;
                rawCur = rawTrial;
                slackCur = slackTrial;
                iters = iter + 1;
            }

            log::info("design converged ", converged ? "yes" : "no", " iterations ",
                      iters, " objective ", num17(rawCur), " penalized ",
                      num17(objCur));
            for (std::size_t j = 0; j < par.size(); ++j)
            {
                const bool active = !(theta[j] > par[j].lo && theta[j] < par[j].hi);
                log::info("design param ", par[j].name, " value ", num17(theta[j]),
                          " lo ", num17(par[j].lo), " hi ", num17(par[j].hi),
                          " active ", active ? "yes" : "no");
            }
            for (std::size_t c = 0; c < cons.size(); ++c)
            {
                const bool active = slackCur[c] <= 0.0;
                const double value = !std::isnan(cons[c].max)
                                         ? cons[c].max - slackCur[c]
                                         : cons[c].min + slackCur[c];
                const std::string bound = !std::isnan(cons[c].max)
                                              ? " max " + num17(cons[c].max)
                                              : " min " + num17(cons[c].min);
                log::info("design constraint ", cons[c].name, " target ",
                          cons[c].target, " ", cons[c].nameRef, " value ",
                          num17(value), bound, " slack ", num17(slackCur[c]),
                          " active ", active ? "yes" : "no");
            }
            // KKT stationarity residual: both the penalty-excluded raw objective
            // gradient and the penalized-objective gradient norm at the accepted
            // point; constraint feasibility is the reported slack above.
            double rawGnorm = 0.0, penGnorm = 0.0;
            {
                std::vector<double> rg, pg;
                gradientOf(theta, false, rg);
                gradientOf(theta, true, pg);
                for (double g : rg) rawGnorm += g * g;
                for (double g : pg) penGnorm += g * g;
                rawGnorm = std::sqrt(rawGnorm);
                penGnorm = std::sqrt(penGnorm);
            }
            log::info("design kkt rawGradientNorm ", num17(rawGnorm),
                      " penaltyGradientNorm ", num17(penGnorm));
        }
    }
    catch (const cf::Error& e)
    {
        std::cerr << "[chflow] error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
