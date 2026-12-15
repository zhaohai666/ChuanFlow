// 5.473 (Regress): PVTi fluid-model regression framework. See pvtiRegress.h
// for the parameterization, observation definitions, implicit-function
// (adjoint) gradient and the recorded boundaries.

#include "cf/pvt/pvtiRegress.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <set>
#include <string>
#include <utility>

#include "cf/common/Error.h"
#include "cf/pvt/Flash.h"
#include "cf/pvt/PengRobinson.h"

namespace cf::pvt
{
namespace
{

void requireOnlyKeys(const Dictionary& d, const std::string& what,
                     std::initializer_list<const char*> allowed)
{
    for (const std::string& k : d.keys())
    {
        bool known = false;
        for (const char* a : allowed)
            if (k == a)
            {
                known = true;
                break;
            }
        if (!known)
            cfFatal("pvt: pvtiRegress " + what + " has an unknown entry '" + k + "'");
    }
}

scalar positiveScalar(const Dictionary& d, const std::string& key,
                      const std::string& what)
{
    if (!d.has(key))
        cfFatal("pvt: pvtiRegress " + what + " is missing '" + key + "'");
    const scalar v = d.getScalar(key);
    if (!std::isfinite(v) || !(v > 0.0))
        cfFatal("pvt: pvtiRegress " + what + " '" + key
                + "' must be positive and finite");
    return v;
}

scalar finiteScalar(const Dictionary& d, const std::string& key,
                    const std::string& what)
{
    if (!d.has(key))
        cfFatal("pvt: pvtiRegress " + what + " is missing '" + key + "'");
    const scalar v = d.getScalar(key);
    if (!std::isfinite(v))
        cfFatal("pvt: pvtiRegress " + what + " '" + key + "' must be finite");
    return v;
}

bool isAdjointKind(const std::string& kind)
{
    return kind == "molarVolume" || kind == "density";
}

Mixture buildMixture(const Mixture& base, const PvtiRegressSpec& spec,
                     const std::vector<scalar>& theta)
{
    std::vector<Component> comps = base.components();
    for (std::size_t j = 0; j < spec.parameters.size(); ++j)
        if (spec.parameters[j].kind == "shiftC")
            comps[spec.parameters[j].component].shiftC = theta[j];
    Mixture m(comps);
    // Preserve the base feed fractions bit-for-bit (no renormalisation).
    m.fractions() = base.fractions();
    const std::size_t n = comps.size();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = i + 1; k < n; ++k)
        {
            m.setBinaryInteraction(i, k, base.binaryInteraction(i, k));
            const scalar slope = base.binaryInteractionSlope(i, k);
            if (slope != 0.0) m.setBinaryInteractionSlope(i, k, slope);
        }
    for (std::size_t j = 0; j < spec.parameters.size(); ++j)
        if (spec.parameters[j].kind == "bic")
            m.setBinaryInteraction(spec.parameters[j].compA,
                                   spec.parameters[j].compB, theta[j]);
    return m;
}

void validateSpec(const Mixture& base, const PvtiRegressSpec& spec)
{
    if (base.size() == 0)
        cfFatal("pvt: pvtiRegress needs a non-empty feed mixture");
    if (base.fractions().size() != base.size())
        cfFatal("pvt: pvtiRegress feed fractions/components mismatch");
    if (spec.parameters.empty())
        cfFatal("pvt: pvtiRegress needs at least one parameter");
    if (spec.observations.empty())
        cfFatal("pvt: pvtiRegress needs at least one observation");
    if (spec.gradient != "adjoint" && spec.gradient != "finiteDifference")
        cfFatal("pvt: pvtiRegress gradient '" + spec.gradient
                + "' must be adjoint or finiteDifference");
    for (std::size_t j = 0; j < spec.parameters.size(); ++j)
    {
        const PvtiParameter& p = spec.parameters[j];
        if (p.name.empty())
            cfFatal("pvt: pvtiRegress parameter names must be non-empty");
        for (std::size_t q = 0; q < j; ++q)
            if (spec.parameters[q].name == p.name)
                cfFatal("pvt: pvtiRegress duplicate parameter name '" + p.name + "'");
        if (!std::isfinite(p.init) || !std::isfinite(p.lo)
            || !std::isfinite(p.hi) || !std::isfinite(p.step))
            cfFatal("pvt: pvtiRegress parameter '" + p.name
                    + "' init/lo/hi/step must be finite");
        if (!(p.lo < p.hi))
            cfFatal("pvt: pvtiRegress parameter '" + p.name + "' needs lo < hi");
        if (p.init < p.lo || p.init > p.hi)
            cfFatal("pvt: pvtiRegress parameter '" + p.name
                    + "' init must lie inside [lo, hi]");
        if (!(p.step > 0.0))
            cfFatal("pvt: pvtiRegress parameter '" + p.name
                    + "' needs a positive finite-difference step");
        if (p.kind == "bic")
        {
            if (p.compA >= base.size() || p.compB >= base.size())
                cfFatal("pvt: pvtiRegress parameter '" + p.name
                        + "' pair index out of range");
            if (p.compA == p.compB)
                cfFatal("pvt: pvtiRegress parameter '" + p.name
                        + "' pair must name two distinct components");
            if (base.binaryInteractionSlope(p.compA, p.compB) != 0.0)
                cfFatal("pvt: pvtiRegress parameter '" + p.name
                        + "' targets a pair with a declared binaryInteractionT"
                          " slope; constant-kij regression only");
        }
        else if (p.kind == "shiftC")
        {
            if (p.component >= base.size())
                cfFatal("pvt: pvtiRegress parameter '" + p.name
                        + "' component index out of range");
        }
        else
            cfFatal("pvt: pvtiRegress parameter '" + p.name
                    + "' has unknown kind '" + p.kind
                    + "' (allowed: bic, shiftC)");
    }
    for (std::size_t i = 0; i < spec.observations.size(); ++i)
    {
        const PvtiObservation& o = spec.observations[i];
        if (o.name.empty())
            cfFatal("pvt: pvtiRegress observation names must be non-empty");
        for (std::size_t q = 0; q < i; ++q)
            if (spec.observations[q].name == o.name)
                cfFatal("pvt: pvtiRegress duplicate observation name '"
                        + o.name + "'");
        if (o.kind == "molarVolume" || o.kind == "density")
        {
            if (!(o.T > 0.0) || !std::isfinite(o.T) || !(o.p > 0.0)
                || !std::isfinite(o.p))
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' needs positive T and p");
            if (o.phase != "liquid" && o.phase != "vapour")
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' needs phase liquid or vapour");
        }
        else if (o.kind == "bubblePressure")
        {
            if (!(o.T > 0.0) || !std::isfinite(o.T))
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' bubblePressure needs a positive T");
            if (o.p != 0.0 || !o.phase.empty())
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' bubblePressure must not declare p or phase");
        }
        else if (o.kind == "vaporFraction")
        {
            if (!(o.T > 0.0) || !std::isfinite(o.T) || !(o.p > 0.0)
                || !std::isfinite(o.p))
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' needs positive T and p");
            if (!o.phase.empty())
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' vaporFraction must not declare phase");
        }
        else
            cfFatal("pvt: pvtiRegress observation '" + o.name
                    + "' has unknown kind '" + o.kind
                    + "' (allowed: molarVolume, density, bubblePressure,"
                      " vaporFraction)");
        if (!std::isfinite(o.value))
            cfFatal("pvt: pvtiRegress observation '" + o.name
                    + "' value must be finite");
        if (!(o.sigma > 0.0) || !std::isfinite(o.sigma))
            cfFatal("pvt: pvtiRegress observation '" + o.name
                    + "' needs a positive finite sigma");
        if (spec.gradient == "adjoint" && !isAdjointKind(o.kind))
            cfFatal("pvt: pvtiRegress gradient adjoint has no kernel for"
                    " observation '" + o.name + "' kind '" + o.kind
                    + "'; use gradient finiteDifference");
    }
}

} // namespace

PvtiRegressSpec loadPvtiRegressSpec(const Dictionary& d, const Mixture& mix)
{
    requireOnlyKeys(d, "block", {"parameters", "observations", "gradient",
                                 "controls"});
    if (!d.has("parameters"))
        cfFatal("pvt: pvtiRegress needs a parameters { } block");
    if (!d.has("observations"))
        cfFatal("pvt: pvtiRegress needs an observations { } block");

    PvtiRegressSpec spec;

    const Dictionary& params = d.getDict("parameters");
    if (params.size() == 0)
        cfFatal("pvt: pvtiRegress parameters block is empty");
    std::set<std::pair<std::size_t, std::size_t>> usedPairs;
    std::set<std::size_t> usedShift;
    for (const std::string& name : params.keys())
    {
        const Dictionary::Node& node = params.find(name);
        if (node.kind != Dictionary::Kind::block || !node.block)
            cfFatal("pvt: pvtiRegress parameter '" + name + "' must be a block");
        const Dictionary& pd = *node.block;
        requireOnlyKeys(pd, "parameter '" + name + "'",
                        {"kind", "pair", "component", "init", "lo", "hi",
                         "step"});
        if (!pd.has("kind"))
            cfFatal("pvt: pvtiRegress parameter '" + name + "' is missing 'kind'");
        PvtiParameter p;
        p.name = name;
        p.kind = pd.getWord("kind");
        if (p.kind == "bic")
        {
            if (!pd.has("pair"))
                cfFatal("pvt: pvtiRegress bic parameter '" + name
                        + "' needs a pair (a b)");
            if (pd.has("component"))
                cfFatal("pvt: pvtiRegress bic parameter '" + name
                        + "' must not declare a component");
            const std::vector<std::string> pair = pd.getWordList("pair");
            if (pair.size() != 2)
                cfFatal("pvt: pvtiRegress bic parameter '" + name
                        + "' pair must list exactly two components");
            if (pair[0] == pair[1])
                cfFatal("pvt: pvtiRegress bic parameter '" + name
                        + "' pair must name two distinct components");
            p.compA = mix.index(pair[0]);
            p.compB = mix.index(pair[1]);
            const std::pair<std::size_t, std::size_t> key(
                std::min(p.compA, p.compB), std::max(p.compA, p.compB));
            if (usedPairs.count(key))
                cfFatal("pvt: pvtiRegress declares two bic parameters for pair '"
                        + pair[0] + "'/'" + pair[1] + "'");
            usedPairs.insert(key);
        }
        else if (p.kind == "shiftC")
        {
            if (!pd.has("component"))
                cfFatal("pvt: pvtiRegress shiftC parameter '" + name
                        + "' needs a component");
            if (pd.has("pair"))
                cfFatal("pvt: pvtiRegress shiftC parameter '" + name
                        + "' must not declare a pair");
            p.component = mix.index(pd.getWord("component"));
            if (usedShift.count(p.component))
                cfFatal("pvt: pvtiRegress declares two shiftC parameters for '"
                        + mix.components()[p.component].name + "'");
            usedShift.insert(p.component);
        }
        else
            cfFatal("pvt: pvtiRegress parameter '" + name + "' has unknown kind '"
                    + p.kind + "' (allowed: bic, shiftC)");
        if (!pd.has("init") || !pd.has("lo") || !pd.has("hi") || !pd.has("step"))
            cfFatal("pvt: pvtiRegress parameter '" + name
                    + "' needs init, lo, hi and step");
        p.init = pd.getScalar("init");
        p.lo = pd.getScalar("lo");
        p.hi = pd.getScalar("hi");
        p.step = pd.getScalar("step");
        spec.parameters.push_back(p);
    }

    const Dictionary& obs = d.getDict("observations");
    if (obs.size() == 0)
        cfFatal("pvt: pvtiRegress observations block is empty");
    for (const std::string& name : obs.keys())
    {
        const Dictionary::Node& node = obs.find(name);
        if (node.kind != Dictionary::Kind::block || !node.block)
            cfFatal("pvt: pvtiRegress observation '" + name + "' must be a block");
        const Dictionary& od = *node.block;
        requireOnlyKeys(od, "observation '" + name + "'",
                        {"kind", "T", "p", "phase", "value", "sigma"});
        if (!od.has("kind"))
            cfFatal("pvt: pvtiRegress observation '" + name
                    + "' is missing 'kind'");
        PvtiObservation o;
        o.name = name;
        o.kind = od.getWord("kind");
        o.T = positiveScalar(od, "T", "observation '" + name + "'");
        if (o.kind == "molarVolume" || o.kind == "density")
        {
            o.p = positiveScalar(od, "p", "observation '" + name + "'");
            if (!od.has("phase"))
                cfFatal("pvt: pvtiRegress observation '" + name
                        + "' needs a phase (liquid|vapour)");
            o.phase = od.getWord("phase");
            if (o.phase != "liquid" && o.phase != "vapour")
                cfFatal("pvt: pvtiRegress observation '" + name
                        + "' phase must be liquid or vapour");
        }
        else if (o.kind == "bubblePressure")
        {
            if (od.has("p") || od.has("phase"))
                cfFatal("pvt: pvtiRegress observation '" + name
                        + "' bubblePressure must not declare p or phase");
        }
        else if (o.kind == "vaporFraction")
        {
            o.p = positiveScalar(od, "p", "observation '" + name + "'");
            if (od.has("phase"))
                cfFatal("pvt: pvtiRegress observation '" + name
                        + "' vaporFraction must not declare phase");
        }
        else
            cfFatal("pvt: pvtiRegress observation '" + name
                    + "' has unknown kind '" + o.kind
                    + "' (allowed: molarVolume, density, bubblePressure,"
                      " vaporFraction)");
        o.value = finiteScalar(od, "value", "observation '" + name + "'");
        o.sigma = positiveScalar(od, "sigma", "observation '" + name + "'");
        spec.observations.push_back(o);
    }

    if (d.has("controls"))
    {
        const Dictionary& cd = d.getDict("controls");
        requireOnlyKeys(cd, "controls block",
                        {"maxIter", "tol", "lambda0", "lambdaFactor", "rankEps",
                         "condMax", "ridge"});
        if (cd.has("maxIter")) spec.controls.maxIter = cd.getInt("maxIter");
        if (cd.has("tol")) spec.controls.tol = cd.getScalar("tol");
        if (cd.has("lambda0")) spec.controls.lambda0 = cd.getScalar("lambda0");
        if (cd.has("lambdaFactor"))
            spec.controls.lambdaFactor = cd.getScalar("lambdaFactor");
        if (cd.has("rankEps")) spec.controls.rankEps = cd.getScalar("rankEps");
        if (cd.has("condMax")) spec.controls.condMax = cd.getScalar("condMax");
        if (cd.has("ridge")) spec.controls.ridge = cd.getScalar("ridge");
    }
    if (d.has("gradient"))
    {
        spec.gradient = d.getWord("gradient");
        if (spec.gradient != "adjoint" && spec.gradient != "finiteDifference")
            cfFatal("pvt: pvtiRegress gradient '" + spec.gradient
                    + "' must be adjoint or finiteDifference");
    }
    if (spec.gradient == "adjoint")
        for (const PvtiObservation& o : spec.observations)
            if (!isAdjointKind(o.kind))
                cfFatal("pvt: pvtiRegress gradient adjoint has no kernel for"
                        " observation '" + o.name + "' kind '" + o.kind
                        + "'; use gradient finiteDifference");
    return spec;
}

PvtiRegressResult runPvtiRegression(const Mixture& base,
                                    const PvtiRegressSpec& spec)
{
    validateSpec(base, spec);
    const std::size_t k = spec.parameters.size();
    const std::size_t m = spec.observations.size();

    const Mixture baseCopy = base;
    const bool adjoint = spec.gradient == "adjoint";

    auto modelFn = [&](const std::vector<scalar>& theta,
                       std::vector<scalar>& out)
    {
        out.resize(m);
        const Mixture mix = buildMixture(baseCopy, spec, theta);
        const auto& comps = mix.components();
        const auto& x = mix.fractions();
        for (std::size_t i = 0; i < m; ++i)
        {
            const PvtiObservation& o = spec.observations[i];
            scalar pred = 0.0;
            if (o.kind == "molarVolume" || o.kind == "density")
            {
                const RootPreference pref = o.phase == "liquid"
                    ? RootPreference::Liquid : RootPreference::Vapor;
                const EosState st = pengRobinsonState(mix, o.T, o.p, pref);
                scalar cMix = 0.0;
                for (std::size_t c = 0; c < x.size(); ++c)
                    cMix += x[c] * comps[c].shiftC;
                const scalar vPrime = st.molarVolume - cMix;
                if (!(vPrime > 0.0))
                    cfFatal("pvt: pvtiRegress observation '" + o.name
                            + "' produced a non-positive translated molar volume");
                pred = o.kind == "molarVolume" ? vPrime
                                               : mix.molarMass() / vPrime;
            }
            else if (o.kind == "bubblePressure")
                pred = bubblePressure(mix, o.T);
            else // vaporFraction
                pred = tpFlash(mix, o.T, o.p).vaporFraction;
            if (!std::isfinite(pred))
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' produced a non-finite prediction");
            out[i] = pred;
        }
    };

    auto jacFn = [&](const std::vector<scalar>& theta, const std::vector<scalar>&,
                     std::vector<std::vector<scalar>>& dM)
    {
        dM.assign(m, std::vector<scalar>(k, 0.0));
        const Mixture mix = buildMixture(baseCopy, spec, theta);
        const auto& comps = mix.components();
        const auto& x = mix.fractions();
        for (std::size_t i = 0; i < m; ++i)
        {
            const PvtiObservation& o = spec.observations[i];
            if (!isAdjointKind(o.kind))
                cfFatal("pvt: pvtiRegress adjoint gradient has no kernel for"
                        " observation '" + o.name + "' kind '" + o.kind
                        + "'; use gradient finiteDifference");
            const RootPreference pref = o.phase == "liquid"
                ? RootPreference::Liquid : RootPreference::Vapor;
            const PengRobinsonParams prm = mixtureParameters(mix, o.T, o.p);
            const EosState st = pengRobinsonState(mix, o.T, o.p, pref);
            const scalar v = st.molarVolume;
            const scalar b = prm.bMix;
            const scalar a = prm.aMix;
            const scalar RT = kGasConstant * o.T;
            const scalar D = v * v + 2.0 * b * v - b * b;
            const scalar dDdv = 2.0 * v + 2.0 * b;
            const scalar vb = v - b;
            // d p_PR / d v along the selected root branch.
            const scalar dpdv = -RT / (vb * vb) + a * dDdv / (D * D);
            if (!std::isfinite(dpdv) || dpdv == 0.0)
                cfFatal("pvt: pvtiRegress adjoint derivative is singular at"
                        " observation '" + o.name + "'");
            const scalar dpda = -1.0 / D; // d p_PR / d aMix (bMix fixed)
            scalar cMix = 0.0;
            for (std::size_t c = 0; c < x.size(); ++c)
                cMix += x[c] * comps[c].shiftC;
            const scalar vPrime = v - cMix;
            if (!(vPrime > 0.0))
                cfFatal("pvt: pvtiRegress observation '" + o.name
                        + "' produced a non-positive translated molar volume");
            const scalar M = mix.molarMass();
            for (std::size_t j = 0; j < k; ++j)
            {
                const PvtiParameter& p = spec.parameters[j];
                scalar dvPrimeDtheta = 0.0;
                if (p.kind == "bic")
                {
                    // van der Waals one-fluid: d aMix / d kij = -2 x_a x_b
                    // sqrt(a_a a_b); bMix does not depend on kij.
                    const scalar da = -2.0 * x[p.compA] * x[p.compB]
                                      * std::sqrt(prm.aI[p.compA]
                                                  * prm.aI[p.compB]);
                    // Implicit-function theorem on F(v, theta) = p_PR - p = 0.
                    dvPrimeDtheta = -(dpda * da) / dpdv;
                }
                else // shiftC: v is EOS-only, the translation moves by -x_c.
                    dvPrimeDtheta = -x[p.component];
                if (o.kind == "molarVolume") dM[i][j] = dvPrimeDtheta;
                else dM[i][j] = -M / (vPrime * vPrime) * dvPrimeDtheta;
            }
        }
    };

    RegressProblem problem;
    for (const PvtiParameter& p : spec.parameters)
    {
        RegressParam rp;
        rp.name = p.name;
        rp.init = p.init;
        rp.lo = p.lo;
        rp.hi = p.hi;
        rp.step = p.step;
        problem.params.push_back(rp);
    }
    problem.observed.resize(m);
    problem.sigma.resize(m);
    for (std::size_t i = 0; i < m; ++i)
    {
        problem.observed[i] = spec.observations[i].value;
        problem.sigma[i] = spec.observations[i].sigma;
    }
    problem.model = modelFn;
    problem.gradient = spec.gradient;
    problem.controls = spec.controls;
    if (adjoint) problem.jacobian = jacFn;

    PvtiRegressResult res;
    std::vector<scalar> initTheta(k);
    for (std::size_t j = 0; j < k; ++j) initTheta[j] = spec.parameters[j].init;
    modelFn(initTheta, res.initialModel);
    res.regress = runLevenbergMarquardt(problem);
    return res;
}

} // namespace cf::pvt
