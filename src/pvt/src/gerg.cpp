#include <algorithm>
#include <cmath>
#include <map>

#include "cf/common/Error.h"
#include "cf/pvt/Gerg.h"

namespace cf::pvt
{

namespace
{

/// delta alpha^r_delta and rho d/drho (delta alpha^r_delta) for one fluid.
/// With a term n delta^d tau^t exp(-delta^l):
///   delta * d/ddelta = n delta^d tau^t exp(-delta^l) (d - l delta^l)
scalar deltaAlphaDelta(const GergFluid& f, scalar tau, scalar delta,
                       scalar& dTerm)
{
    scalar s = 0.0;
    for (const HelmholtzTerm& tm : f.residual)
    {
        const scalar dd = std::pow(delta, tm.d);
        const scalar gate = tm.l == 0.0 ? 1.0 : std::exp(-std::pow(delta, tm.l));
        const scalar v = tm.n * dd * std::pow(tau, tm.t) * gate;
        s += v * (tm.d - (tm.l == 0.0 ? 0.0 : tm.l * std::pow(delta, tm.l)));
    }
    dTerm = s;
    return s;
}

} // namespace

scalar gergPressure(const GergMixture& g, const std::vector<scalar>& x,
                    scalar T, scalar rho)
{
    if (!(T > 0.0)) cfFatal("pvt: gerg temperature must be positive");
    if (!(rho > 0.0)) cfFatal("pvt: gerg density must be positive");
    if (x.size() != g.fluids.size())
        cfFatal("pvt: gerg composition/fluid mismatch");

    scalar sum = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        if (!(x[i] >= 0.0)) cfFatal("pvt: gerg mole fractions must be non-negative");
        const GergFluid& f = g.fluids[i];
        const scalar tau = f.Tc / T;
        const scalar delta = x[i] * rho / f.rhoc;
        if (delta > 0.0)
        {
            scalar dTerm = 0.0;
            deltaAlphaDelta(f, tau, delta, dTerm);
            sum += x[i] * dTerm;
        }
    }
    if (!g.excess.empty() && g.fluids.size() >= 2)
    {
        const scalar tau = g.excessTc / T;
        const scalar delta = rho / g.excessRhoc;
        scalar dTerm = 0.0;
        for (const HelmholtzTerm& tm : g.excess)
        {
            const scalar dd = std::pow(delta, tm.d);
            const scalar gate = tm.l == 0.0 ? 1.0 : std::exp(-std::pow(delta, tm.l));
            const scalar v = tm.n * dd * std::pow(tau, tm.t) * gate;
            dTerm += v * (tm.d - (tm.l == 0.0 ? 0.0 : tm.l * std::pow(delta, tm.l)));
        }
        sum += x[0] * x[1] * dTerm;
    }
    return rho * kGasConstant * T * (1.0 + sum);
}

scalar gergDensity(const GergMixture& g, const std::vector<scalar>& x,
                   scalar T, scalar p, double& residual, int& iterations,
                   bool& converged)
{
    if (!(p > 0.0)) cfFatal("pvt: gerg pressure must be positive");
    scalar rho = p / (kGasConstant * T); // ideal-gas start
    residual = gergPressure(g, x, T, rho) - p;
    for (iterations = 0; iterations < 200 && std::abs(residual) > 1e-10; ++iterations)
    {
        const scalar h = 1e-6 * rho;
        const scalar slope = (gergPressure(g, x, T, rho + h)
                            - gergPressure(g, x, T, rho - h)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        const scalar step = std::clamp(-residual / slope, -0.5 * rho, 0.5 * rho);
        rho = std::max(rho + step, 1e-9);
        residual = gergPressure(g, x, T, rho) - p;
    }
    converged = std::abs(residual) <= 1e-10;
    return rho;
}

GergMixture loadGergMixture(const Dictionary& gd, const Mixture& mix)
{
    GergMixture g;
    std::map<std::string, std::size_t> feedIndex;
    for (std::size_t i = 0; i < mix.size(); ++i)
        feedIndex[mix.components()[i].name] = i;

    if (!gd.has("fluids")) cfFatal("pvt: gerg needs a fluids { } block");
    const Dictionary& fluids = gd.getDict("fluids");
    for (const std::string& key : fluids.keys())
    {
        const Dictionary::Node& node = fluids.find(key);
        if (node.kind != Dictionary::Kind::block)
            cfFatal("pvt: gerg fluid '" + key + "' must be a block");
        const Dictionary& fd = *node.block;
        GergFluid f;
        f.name = key;
        if (feedIndex.count(f.name) == 0)
            cfFatal("pvt: gerg fluid '" + f.name
                    + "' is not declared in the composition");
        f.Tc = fd.getScalar("Tc");
        f.rhoc = fd.getScalar("rhoc");
        if (!(f.Tc > 0.0)) cfFatal("pvt: gerg fluid '" + f.name + "' needs Tc > 0");
        if (!(f.rhoc > 0.0)) cfFatal("pvt: gerg fluid '" + f.name + "' needs rhoc > 0");
        f.idealN = fd.getScalarList("idealN");
        f.idealJ = fd.getScalarList("idealJ");
        if (f.idealN.size() != f.idealJ.size())
            cfFatal("pvt: gerg fluid '" + f.name
                    + "' idealN/idealJ must give the same count");
        const std::vector<double> res = fd.getScalarList("residual");
        if (res.size() % 4 != 0)
            cfFatal("pvt: gerg fluid '" + f.name
                    + "' residual needs (n d t l) quadruples");
        for (std::size_t i = 0; i < res.size(); i += 4)
            f.residual.push_back({res[i], res[i + 1], res[i + 2], res[i + 3]});
        g.fluids.push_back(f);
    }
    if (g.fluids.empty()) cfFatal("pvt: gerg needs at least one fluid { } block");
    if (g.fluids.size() != mix.size())
        cfFatal("pvt: gerg must declare one fluid per composition component");
    // Re-order to the feed order so the composition vector indexes the fluids
    // the same way everywhere downstream.
    for (std::size_t i = 0; i + 1 < g.fluids.size(); ++i)
        for (std::size_t j = 0; j + 1 < g.fluids.size() - i; ++j)
            if (feedIndex[g.fluids[j + 1].name] < feedIndex[g.fluids[j].name])
                std::swap(g.fluids[j], g.fluids[j + 1]);

    if (gd.has("excess"))
    {
        const Dictionary& ed = gd.getDict("excess");
        g.excessTc = ed.getScalar("Tc");
        g.excessRhoc = ed.getScalar("rhoc");
        if (!(g.excessTc > 0.0) || !(g.excessRhoc > 0.0))
            cfFatal("pvt: gerg excess needs positive Tc and rhoc");
        const std::vector<double> res = ed.getScalarList("terms");
        if (res.size() % 4 != 0)
            cfFatal("pvt: gerg excess terms need (n d t l) quadruples");
        for (std::size_t i = 0; i < res.size(); i += 4)
            g.excess.push_back({res[i], res[i + 1], res[i + 2], res[i + 3]});
    }
    return g;
}

} // namespace cf::pvt
