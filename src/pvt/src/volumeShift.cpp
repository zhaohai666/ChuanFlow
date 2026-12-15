#include <cmath>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/VolumeShift.h"

namespace cf::pvt
{

VolumeShiftResult volumeShift(const EosState& eos, const Mixture& mix,
                              scalar T, scalar p,
                              const std::vector<scalar>& c)
{    if (!(T > 0.0) || !(p > 0.0))
        cfFatal("pvt: volumeShift needs positive T and p");
    const auto& x = mix.fractions();
    if (c.size() != x.size())
        cfFatal("pvt: volumeShift c must give one value per component");

    VolumeShiftResult out;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        if (!std::isfinite(c[i]))
            cfFatal("pvt: volumeShift c must be finite");
        out.cMix += x[i] * c[i];
    }
    out.vShifted = eos.molarVolume - out.cMix;
    if (!(out.vShifted > 0.0))
        cfFatal("pvt: volumeShift produced non-positive molar volume");
    out.rhoShifted = mix.molarMass() / out.vShifted;
    out.lnPhiShifted.resize(x.size());
    out.gibbsShifted = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        out.lnPhiShifted[i] = eos.lnPhi[i] - c[i] * p / (kGasConstant * T);
        out.gibbsShifted += x[i] * out.lnPhiShifted[i];
    }
    return out;
}

std::vector<scalar> zudkevitchJoffeC(const Mixture& mix, scalar omegaC)
{
    if (!(omegaC > 0.0) || !std::isfinite(omegaC))
        cfFatal("pvt: zudkevitchJoffe needs a positive finite Omega_c");
    const auto& comps = mix.components();
    std::vector<scalar> c(comps.size());
    for (std::size_t i = 0; i < comps.size(); ++i)
    {
        if (!(comps[i].zc > 0.0))
            cfFatal("pvt: zudkevitchJoffe needs criticalCompressibility"
                    " declared for component '" + comps[i].name + "'");
        if (!(comps[i].Tc > 0.0) || !(comps[i].Pc > 0.0))
            cfFatal("pvt: zudkevitchJoffe needs positive Tc and Pc for"
                    " component '" + comps[i].name + "'");
        c[i] = (omegaC - comps[i].zc) * kGasConstant * comps[i].Tc / comps[i].Pc;
    }
    return c;
}

std::vector<scalar> linearShiftC(scalar T, scalar tRef,
                                 const std::vector<scalar>& c0,
                                 const std::vector<scalar>& c1)
{
    if (!(T > 0.0)) cfFatal("pvt: linearShiftC needs positive T");
    if (!(tRef > 0.0)) cfFatal("pvt: linearShiftC needs positive tRef");
    if (c0.size() != c1.size() || c0.empty())
        cfFatal("pvt: linearShiftC needs c0 and c1 with equal non-empty length");
    std::vector<scalar> out(c0.size());
    for (std::size_t i = 0; i < c0.size(); ++i)
    {
        if (!std::isfinite(c0[i]) || !std::isfinite(c1[i]))
            cfFatal("pvt: linearShiftC coefficients must be finite");
        // c1 == 0 must reproduce the constant arm bit-for-bit: c0 + 0 * dT
        // == c0 in IEEE arithmetic for any finite dT.
        out[i] = c0[i] + c1[i] * (T - tRef);
    }
    return out;
}

std::vector<scalar> tableShiftC(scalar T, const std::vector<scalar>& Ts,
                                const std::vector<std::vector<scalar>>& cs)
{
    if (!(T > 0.0)) cfFatal("pvt: tableShiftC needs positive T");
    if (Ts.size() < 2)
        cfFatal("pvt: tableShiftC needs at least two (T, c) nodes");
    for (std::size_t k = 1; k < Ts.size(); ++k)
        if (!(Ts[k] > Ts[k - 1]))
            cfFatal("pvt: tableShiftC temperatures must be strictly increasing");
    if (!(T >= Ts.front()) || !(T <= Ts.back()))
        cfFatal("pvt: tableShiftC temperature " + std::to_string(T)
                + " is outside the declared table range ["
                + std::to_string(Ts.front()) + ", " + std::to_string(Ts.back())
                + "] (no extrapolation)");
    if (cs.empty())
        cfFatal("pvt: tableShiftC needs one c row per component");
    std::vector<scalar> out(cs.size());
    for (std::size_t i = 0; i < cs.size(); ++i)
    {
        if (cs[i].size() != Ts.size())
            cfFatal("pvt: tableShiftC row " + std::to_string(i)
                    + " must carry one value per declared temperature");
        // An exact node hit (any node, not only the ends) returns the
        // declared value bit-for-bit.
        std::size_t nodeHit = Ts.size();
        for (std::size_t k = 0; k < Ts.size(); ++k)
            if (Ts[k] == T) { nodeHit = k; break; }
        if (nodeHit < Ts.size()) { out[i] = cs[i][nodeHit]; continue; }
        std::size_t k = 0;
        while (k + 2 < Ts.size() && Ts[k + 1] < T) ++k;
        if (!(T >= Ts[k]) || !(T <= Ts[k + 1]))
            cfFatal("pvt: tableShiftC bracketing failed");
        const scalar w = (T - Ts[k]) / (Ts[k + 1] - Ts[k]);
        out[i] = cs[i][k] + (cs[i][k + 1] - cs[i][k]) * w;
    }
    return out;
}

} // namespace cf::pvt
