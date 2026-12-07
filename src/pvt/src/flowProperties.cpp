#include "cf/pvt/FlowProperties.h"

#include "cf/common/Error.h"

#include <cmath>

namespace cf::pvt
{

FlowPhaseProperties flowPhaseProperties(const Mixture& feed, scalar T, scalar p,
                                       const FlashControls& controls,
                                       const std::vector<scalar>& criticalVolumes)
{
    if (!(T > 0.0) || !std::isfinite(T))
        cfFatal("pvt: flowPhaseProperties needs a positive temperature in kelvin, got "
                + std::to_string(T));
    if (!(p > 0.0) || !std::isfinite(p))
        cfFatal("pvt: flowPhaseProperties needs a positive pressure in Pa, got "
                + std::to_string(p));
    if (feed.size() == 0) cfFatal("pvt: flowPhaseProperties needs a composition");

    FlowPhaseProperties out;
    const FlashResult r = tpFlash(feed, T, p, controls);
    out.rhoL = r.liquidMassDensity;
    out.rhoV = r.vapourMassDensity;
    out.molarMassL = r.liquidMolarMass;
    out.molarMassV = r.vapourMolarMass;
    out.beta = r.vaporFraction;
    out.singlePhase = r.singlePhase;
    out.converged = r.converged;
    out.iterations = r.iterations;
    out.message = r.message;

    // Component arrays, in feed order, in the units LBC is published in: MW in
    // g/mol, Tc in K, Pc in Pa, Vc in m3/mol.
    const std::vector<Component>& comps = feed.components();
    const std::size_t n = comps.size();
    if (!criticalVolumes.empty() && criticalVolumes.size() != n)
    {
        cfFatal("pvt: criticalVolumes must give one value per component ("
                + std::to_string(criticalVolumes.size()) + " given, "
                + std::to_string(n) + " expected)");
    }
    std::vector<scalar> mw(n), tc(n), pc(n), vc(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        mw[i] = comps[i].molarMass * 1.0e3;
        tc[i] = comps[i].Tc;
        pc[i] = comps[i].Pc;
        vc[i] = criticalVolumes.empty()
            ? 0.3074 * kGasConstant * comps[i].Tc / comps[i].Pc
            : criticalVolumes[i];
        if (!(vc[i] > 0.0))
            cfFatal("pvt: component '" + comps[i].name + "' has a non-positive"
                    " critical volume; LBC divides by it");
    }

    // The phase viscosity of each flashed phase, with the molar volume taken as
    // M / rho of that phase -- i.e. the PR molar volume, not an ideal-gas one.
    // A phase the flash did not produce reports 0, matching `chflow-pvt`.
    auto phaseMu = [&](const std::vector<scalar>& zs, scalar M, scalar rho) -> scalar
    {
        if (!(rho > 0.0) || zs.empty()) return 0.0;
        return lbcViscosity(T, M / rho, zs, mw, tc, pc, vc);
    };
    out.muL = phaseMu(r.liquidComposition, out.molarMassL, out.rhoL);
    out.muV = phaseMu(r.vapourComposition, out.molarMassV, out.rhoV);
    return out;
}

scalar kinematicViscosity(scalar mu, scalar rho, const std::string& what)
{
    if (!(rho > 0.0) || !std::isfinite(rho))
    {
        cfFatal("pvt: " + what + " has no density at this state: the flash did not"
                " find that phase, and a solver handed nu = mu/0 is not inviscid,"
                " it is broken. Declare the phase the fluid is actually in, or move"
                " the state");
    }
    if (!(mu > 0.0) || !std::isfinite(mu))
    {
        cfFatal("pvt: " + what + " has viscosity " + std::to_string(mu)
                + " at this state; a correlation that returns zero or a negative"
                  " value is out of range, and the diffusion coefficient of the"
                  " momentum equation may not be fed that");
    }
    return mu / rho;
}

} // namespace cf::pvt
