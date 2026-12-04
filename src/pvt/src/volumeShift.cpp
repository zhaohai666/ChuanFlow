#include <cmath>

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

} // namespace cf::pvt
