// 5.473 (Regress): LBCFIT -- weighted least-squares regression of the LBC
// viscosity correlation parameters. See lbcFit.h for the forward model, the
// exact analytic Jacobian and the recorded boundaries.

#include "cf/pvt/lbcFit.h"

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <map>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/lbcViscosity.h"

namespace cf::pvt
{
namespace
{

constexpr scalar kAtm = 101325.0; // Pa per atm (same constant as viscosity.cpp)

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
            cfFatal("pvt: lbcFit " + what + " has an unknown entry '" + k + "'");
    }
}

scalar positiveScalar(const Dictionary& d, const std::string& key,
                      const std::string& what)
{
    if (!d.has(key))
        cfFatal("pvt: lbcFit " + what + " is missing '" + key + "'");
    const scalar v = d.getScalar(key);
    if (!std::isfinite(v) || !(v > 0.0))
        cfFatal("pvt: lbcFit " + what + " '" + key
                + "' must be positive and finite");
    return v;
}

// xi = Tc^(1/6) / (sqrt(MW) Pc[atm]^(2/3)); same expression and operation
// order as viscosity.cpp's internal viscosityReducingParameter.
scalar xiBaseOf(scalar Tc, scalar Pc, scalar MW)
{
    const scalar pcAtm = Pc / kAtm;
    return std::pow(Tc, 1.0 / 6.0)
           / (std::sqrt(MW) * std::pow(pcAtm, 2.0 / 3.0));
}

} // namespace

LbcFitSpec loadLbcFitSpec(const Dictionary& d)
{
    requireOnlyKeys(d, "block",
                    {"components", "parameters", "points", "controls", "gradient"});
    if (!d.has("components"))
        cfFatal("pvt: lbcFit needs a components { } block");
    if (!d.has("parameters"))
        cfFatal("pvt: lbcFit needs a parameters { } block");
    if (!d.has("points"))
        cfFatal("pvt: lbcFit needs a points { } block");

    LbcFitSpec spec;
    const Dictionary& comps = d.getDict("components");
    if (comps.size() == 0)
        cfFatal("pvt: lbcFit components block is empty");
    scalar fracSum = 0.0;
    for (const std::string& name : comps.keys())
    {
        const Dictionary::Node& node = comps.find(name);
        if (node.kind != Dictionary::Kind::block || !node.block)
            cfFatal("pvt: lbcFit component '" + name + "' must be a block");
        const Dictionary& cd = *node.block;
        requireOnlyKeys(cd, "component '" + name + "'",
                        {"fraction", "molarMass", "Tc", "Pc", "vc"});
        LbcFitComponent c;
        c.name = name;
        c.fraction = positiveScalar(cd, "fraction", "component '" + name + "'");
        c.molarMass = positiveScalar(cd, "molarMass", "component '" + name + "'");
        c.Tc = positiveScalar(cd, "Tc", "component '" + name + "'");
        c.Pc = positiveScalar(cd, "Pc", "component '" + name + "'");
        c.vc = positiveScalar(cd, "vc", "component '" + name + "'");
        fracSum += c.fraction;
        spec.components.push_back(c);
    }
    for (LbcFitComponent& c : spec.components) c.fraction /= fracSum;

    std::map<std::string, std::size_t> compIndex;
    for (std::size_t i = 0; i < spec.components.size(); ++i)
        compIndex[spec.components[i].name] = i;

    const Dictionary& params = d.getDict("parameters");
    if (params.size() == 0)
        cfFatal("pvt: lbcFit parameters block is empty");
    bool haveXi = false, haveMu0 = false;
    std::map<std::string, bool> haveVc;
    for (const std::string& name : params.keys())
    {
        const Dictionary::Node& node = params.find(name);
        if (node.kind != Dictionary::Kind::block || !node.block)
            cfFatal("pvt: lbcFit parameter '" + name + "' must be a block");
        const Dictionary& pd = *node.block;
        requireOnlyKeys(pd, "parameter '" + name + "'",
                        {"kind", "component", "init", "lo", "hi", "step"});
        if (!pd.has("kind"))
            cfFatal("pvt: lbcFit parameter '" + name + "' is missing 'kind'");
        LbcFitParameter p;
        p.name = name;
        p.kind = pd.getWord("kind");
        if (p.kind != "vcScale" && p.kind != "xiScale" && p.kind != "mu0Scale")
            cfFatal("pvt: lbcFit parameter '" + name + "' has unknown kind '"
                    + p.kind + "' (allowed: vcScale, xiScale, mu0Scale)");
        if (p.kind == "vcScale")
        {
            if (!pd.has("component"))
                cfFatal("pvt: lbcFit vcScale parameter '" + name
                        + "' needs a component");
            p.component = pd.getWord("component");
            if (compIndex.count(p.component) == 0)
                cfFatal("pvt: lbcFit parameter '" + name
                        + "' names undeclared component '" + p.component + "'");
            if (haveVc[p.component])
                cfFatal("pvt: lbcFit declares two vcScale parameters for '"
                        + p.component + "'");
            haveVc[p.component] = true;
        }
        else
        {
            if (pd.has("component"))
                cfFatal("pvt: lbcFit parameter '" + name + "' kind " + p.kind
                        + " must not declare a component");
            if (p.kind == "xiScale")
            {
                if (haveXi)
                    cfFatal("pvt: lbcFit declares more than one xiScale parameter");
                haveXi = true;
            }
            else
            {
                if (haveMu0)
                    cfFatal("pvt: lbcFit declares more than one mu0Scale parameter");
                haveMu0 = true;
            }
        }
        if (!pd.has("init") || !pd.has("lo") || !pd.has("hi") || !pd.has("step"))
            cfFatal("pvt: lbcFit parameter '" + name
                    + "' needs init, lo, hi and step");
        p.init = pd.getScalar("init");
        p.lo = pd.getScalar("lo");
        p.hi = pd.getScalar("hi");
        p.step = pd.getScalar("step");
        if (!std::isfinite(p.init) || !std::isfinite(p.lo)
            || !std::isfinite(p.hi) || !std::isfinite(p.step))
            cfFatal("pvt: lbcFit parameter '" + name
                    + "' init/lo/hi/step must be finite");
        if (!(p.lo > 0.0))
            cfFatal("pvt: lbcFit parameter '" + name
                    + "' is a positive scale: lo must be > 0");
        spec.parameters.push_back(p);
    }

    const Dictionary& points = d.getDict("points");
    if (points.size() == 0)
        cfFatal("pvt: lbcFit points block is empty");
    const std::size_t n = spec.components.size();
    for (const std::string& pname : points.keys())
    {
        const Dictionary::Node& node = points.find(pname);
        if (node.kind != Dictionary::Kind::block || !node.block)
            cfFatal("pvt: lbcFit point '" + pname + "' must be a block");
        const Dictionary& pd = *node.block;
        requireOnlyKeys(pd, "point '" + pname + "'",
                        {"T", "Vm", "mu", "sigma", "composition"});
        LbcFitPoint pt;
        pt.T = positiveScalar(pd, "T", "point '" + pname + "'");
        pt.vm = positiveScalar(pd, "Vm", "point '" + pname + "'");
        pt.muObs = positiveScalar(pd, "mu", "point '" + pname + "'");
        pt.sigma = positiveScalar(pd, "sigma", "point '" + pname + "'");
        if (pd.has("composition"))
        {
            const Dictionary& pc = pd.getDict("composition");
            for (const std::string& k : pc.keys())
                if (compIndex.count(k) == 0)
                    cfFatal("pvt: lbcFit point '" + pname
                            + "' composition names undeclared component '" + k
                            + "'");
            for (const LbcFitComponent& c : spec.components)
            {
                if (!pc.has(c.name))
                    cfFatal("pvt: lbcFit point '" + pname
                            + "' composition must list every declared component (missing '"
                            + c.name + "')");
                const scalar f = positiveScalar(pc, c.name,
                                                "point '" + pname + "' composition");
                pt.z.push_back(f);
            }
            scalar sum = 0.0;
            for (const scalar f : pt.z) sum += f;
            for (scalar& f : pt.z) f /= sum;
        }
        else
        {
            for (const LbcFitComponent& c : spec.components)
                pt.z.push_back(c.fraction);
        }
        if (pt.z.size() != n)
            cfFatal("pvt: lbcFit point '" + pname + "' composition size mismatch");
        spec.points.push_back(std::move(pt));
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
        if (spec.gradient != "analytic" && spec.gradient != "finiteDifference")
            cfFatal("pvt: lbcFit gradient '" + spec.gradient
                    + "' must be analytic or finiteDifference");
    }
    return spec;
}

LbcFitResult fitLbcViscosity(const LbcFitSpec& spec)
{
    const std::size_t n = spec.components.size();
    if (n == 0) cfFatal("pvt: lbcFit needs at least one component");
    if (spec.points.empty())
        cfFatal("pvt: lbcFit needs at least one data point");
    if (spec.parameters.empty())
        cfFatal("pvt: lbcFit needs at least one parameter");
    if (spec.gradient != "analytic" && spec.gradient != "finiteDifference")
        cfFatal("pvt: lbcFit gradient '" + spec.gradient
                + "' must be analytic or finiteDifference");

    std::map<std::string, std::size_t> compIndex;
    for (std::size_t i = 0; i < n; ++i) compIndex[spec.components[i].name] = i;

    // Resolve parameter bindings.
    const std::size_t k = spec.parameters.size();
    enum class Role { vcScale, xiScale, mu0Scale };
    std::vector<Role> role(k);
    std::vector<std::size_t> vcComp(k, 0);
    std::vector<int> vcParamOf(n, -1);
    int xiParam = -1, mu0Param = -1;
    for (std::size_t j = 0; j < k; ++j)
    {
        const LbcFitParameter& p = spec.parameters[j];
        if (p.name.empty())
            cfFatal("pvt: lbcFit parameter names must be non-empty");
        for (std::size_t q = 0; q < j; ++q)
            if (spec.parameters[q].name == p.name)
                cfFatal("pvt: lbcFit duplicate parameter name '" + p.name + "'");
        if (!(p.lo > 0.0))
            cfFatal("pvt: lbcFit parameter '" + p.name
                    + "' is a positive scale: lo must be > 0");
        if (p.kind == "vcScale")
        {
            role[j] = Role::vcScale;
            const auto it = compIndex.find(p.component);
            if (it == compIndex.end())
                cfFatal("pvt: lbcFit parameter '" + p.name
                        + "' names undeclared component '" + p.component + "'");
            vcComp[j] = it->second;
            if (vcParamOf[it->second] >= 0)
                cfFatal("pvt: lbcFit declares two vcScale parameters for '"
                        + p.component + "'");
            vcParamOf[it->second] = static_cast<int>(j);
        }
        else if (p.kind == "xiScale")
        {
            role[j] = Role::xiScale;
            if (xiParam >= 0)
                cfFatal("pvt: lbcFit declares more than one xiScale parameter");
            xiParam = static_cast<int>(j);
        }
        else if (p.kind == "mu0Scale")
        {
            role[j] = Role::mu0Scale;
            if (mu0Param >= 0)
                cfFatal("pvt: lbcFit declares more than one mu0Scale parameter");
            mu0Param = static_cast<int>(j);
        }
        else
            cfFatal("pvt: lbcFit parameter '" + p.name + "' has unknown kind '"
                    + p.kind + "' (allowed: vcScale, xiScale, mu0Scale)");
    }

    // Per-component base arrays.
    std::vector<scalar> MWs(n), Tcs(n), Pcs(n), vc0(n), baseFrac(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        const LbcFitComponent& c = spec.components[i];
        if (!std::isfinite(c.fraction) || !(c.fraction > 0.0)
            || !std::isfinite(c.molarMass) || !(c.molarMass > 0.0)
            || !std::isfinite(c.Tc) || !(c.Tc > 0.0) || !std::isfinite(c.Pc)
            || !(c.Pc > 0.0) || !std::isfinite(c.vc) || !(c.vc > 0.0))
            cfFatal("pvt: lbcFit component '" + c.name
                    + "' needs positive finite fraction/molarMass/Tc/Pc/vc");
        MWs[i] = c.molarMass;
        Tcs[i] = c.Tc;
        Pcs[i] = c.Pc;
        vc0[i] = c.vc;
        baseFrac[i] = c.fraction;
    }
    {
        scalar sum = 0.0;
        for (const scalar f : baseFrac) sum += f;
        for (scalar& f : baseFrac) f /= sum;
    }

    // Per-point invariants (independent of theta).
    const std::size_t m = spec.points.size();
    std::vector<std::vector<scalar>> zs(m);
    std::vector<scalar> mu0Base(m), xiBase(m), vm(m);
    // vcSum[i][j] = z_i[k] * vc0[k] for the component bound to vcScale param j,
    // and vcFixed[i] = sum of z_i[k] * vc0[k] over components NOT fitted.
    std::vector<std::vector<scalar>> vcSum(m, std::vector<scalar>(k, 0.0));
    std::vector<scalar> vcFixed(m, 0.0);
    for (std::size_t i = 0; i < m; ++i)
    {
        const LbcFitPoint& pt = spec.points[i];
        if (!std::isfinite(pt.T) || !(pt.T > 0.0) || !std::isfinite(pt.vm)
            || !(pt.vm > 0.0) || !std::isfinite(pt.muObs)
            || !(pt.muObs > 0.0) || !std::isfinite(pt.sigma)
            || !(pt.sigma > 0.0))
            cfFatal("pvt: lbcFit point " + std::to_string(i)
                    + " needs positive finite T/Vm/mu/sigma");
        if (pt.z.size() != n)
            cfFatal("pvt: lbcFit point " + std::to_string(i)
                    + " composition size does not match the components");
        zs[i] = pt.z;
        scalar sum = 0.0;
        for (const scalar f : zs[i])
        {
            if (!std::isfinite(f) || !(f > 0.0))
                cfFatal("pvt: lbcFit point " + std::to_string(i)
                        + " needs strictly positive fractions for every component");
            sum += f;
        }
        for (scalar& f : zs[i]) f /= sum;

        scalar TcMix = 0.0, PcMix = 0.0, MWMix = 0.0;
        for (std::size_t c = 0; c < n; ++c)
        {
            TcMix += zs[i][c] * Tcs[c];
            PcMix += zs[i][c] * Pcs[c];
            MWMix += zs[i][c] * MWs[c];
            if (vcParamOf[c] >= 0)
                vcSum[i][static_cast<std::size_t>(vcParamOf[c])] += zs[i][c] * vc0[c];
            else
                vcFixed[i] += zs[i][c] * vc0[c];
        }
        vm[i] = pt.vm;
        xiBase[i] = xiBaseOf(TcMix, PcMix, MWMix);
        // Same herning-zipperer accessor as lbcViscosity (returns cP).
        mu0Base[i] = lbcDiluteGasViscosityCp(pt.T, zs[i], MWs, Tcs, Pcs);
        if (!std::isfinite(mu0Base[i]) || !(mu0Base[i] > 0.0))
            cfFatal("pvt: lbcFit point " + std::to_string(i)
                    + " produced a non-positive dilute-gas viscosity");
    }

    auto scaleOf = [&](const std::vector<scalar>& theta, int idx)
    {
        return idx >= 0 ? theta[static_cast<std::size_t>(idx)] : 1.0;
    };

    auto modelFn = [&](const std::vector<scalar>& theta,
                       std::vector<scalar>& out)
    {
        out.resize(m);
        const scalar xiScale = scaleOf(theta, xiParam);
        const scalar mu0Scale = scaleOf(theta, mu0Param);
        if (!(xiScale > 0.0) || !(mu0Scale > 0.0))
            cfFatal("pvt: lbcFit trial step reached a non-positive scale factor");
        for (std::size_t i = 0; i < m; ++i)
        {
            scalar vcMix = vcFixed[i];
            for (std::size_t j = 0; j < k; ++j)
                if (role[j] == Role::vcScale) vcMix += theta[j] * vcSum[i][j];
            const scalar rr = vcMix / vm[i];
            if (!(rr >= 0.0))
                cfFatal("pvt: lbcFit trial step reached a negative reduced density");
            const scalar xi = xiScale * xiBase[i];
            const scalar poly = 0.1023 + 0.023364 * rr + 0.058533 * rr * rr
                                - 0.040758 * rr * rr * rr
                                + 0.0093324 * rr * rr * rr * rr;
            const scalar residualCp = (std::pow(poly, 4.0) - 1.0e-4) / xi;
            out[i] = 1.0e-3 * (mu0Scale * mu0Base[i] + residualCp);
        }
    };

    auto jacFn = [&](const std::vector<scalar>& theta,
                     const std::vector<scalar>&,
                     std::vector<std::vector<scalar>>& dM)
    {
        dM.assign(m, std::vector<scalar>(k, 0.0));
        const scalar xiScale = scaleOf(theta, xiParam);
        for (std::size_t i = 0; i < m; ++i)
        {
            scalar vcMix = vcFixed[i];
            for (std::size_t j = 0; j < k; ++j)
                if (role[j] == Role::vcScale) vcMix += theta[j] * vcSum[i][j];
            const scalar rr = vcMix / vm[i];
            const scalar xi = xiScale * xiBase[i];
            const scalar poly = 0.1023 + 0.023364 * rr + 0.058533 * rr * rr
                                - 0.040758 * rr * rr * rr
                                + 0.0093324 * rr * rr * rr * rr;
            const scalar dpoly = 0.023364 + 2.0 * 0.058533 * rr
                                 - 3.0 * 0.040758 * rr * rr
                                 + 4.0 * 0.0093324 * rr * rr * rr;
            const scalar poly4 = std::pow(poly, 4.0);
            const scalar dMuDrr = 1.0e-3 * (4.0 * poly * poly * poly * dpoly / xi);
            for (std::size_t j = 0; j < k; ++j)
            {
                switch (role[j])
                {
                case Role::vcScale:
                    dM[i][j] = dMuDrr * (vcSum[i][j] / vm[i]);
                    break;
                case Role::xiScale:
                    dM[i][j] = 1.0e-3 * (-(poly4 - 1.0e-4))
                               / (theta[j] * theta[j] * xiBase[i]);
                    break;
                case Role::mu0Scale:
                    dM[i][j] = 1.0e-3 * mu0Base[i];
                    break;
                }
            }
        }
    };

    RegressProblem problem;
    for (const LbcFitParameter& p : spec.parameters)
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
        problem.observed[i] = spec.points[i].muObs;
        problem.sigma[i] = spec.points[i].sigma;
    }
    problem.model = modelFn;
    problem.gradient = spec.gradient;
    problem.controls = spec.controls;
    if (spec.gradient == "analytic") problem.jacobian = jacFn;

    LbcFitResult res;
    std::vector<scalar> initTheta(k);
    for (std::size_t j = 0; j < k; ++j) initTheta[j] = spec.parameters[j].init;
    modelFn(initTheta, res.initialModel);
    res.regress = runLevenbergMarquardt(problem);

    res.vcFinal.resize(n);
    for (std::size_t c = 0; c < n; ++c)
    {
        scalar scale = 1.0;
        if (vcParamOf[c] >= 0)
            scale = res.regress.theta[static_cast<std::size_t>(vcParamOf[c])];
        res.vcFinal[c] = scale * vc0[c];
    }
    return res;
}

} // namespace cf::pvt
