#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Psrk.h"

namespace cf::pvt
{

PsrkParams psrkParameters(const Mixture& mix, const UnifacModel& unifacModel,
                          scalar T, scalar p)
{
    if (!(T > 0.0)) cfFatal("pvt: psrk temperature must be positive");
    const SrkParams srk = mixtureParametersSrk(mix, T, p);
    const auto& x = mix.fractions();
    const std::size_t n = x.size();

    const UnifacResult act = unifacActivity(unifacModel, x, T);

    PsrkParams out;
    out.aVdw = srk.aMix;
    out.bMix = srk.bMix;
    out.gE_RT = act.gE_RT;
    out.lnGamma = act.lnGamma;
    out.lambda = -0.91;

    scalar lnBTerm = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        lnBTerm += x[i] * std::log(out.bMix / srk.bI[i]);

    // a_mix = a_vdw + (b/L) R T (gE/RT - sum x ln(b/b_i)); with a single
    // component the bracket is exactly 0 (gE_RT = ln 1 = 0, ln(b/b_1) = 0),
    // so aMix == aVdw == a_1 bit-for-bit: the SRK-degeneracy twin.
    out.aMix = out.aVdw + (out.bMix / out.lambda) * kGasConstant * T
             * (out.gE_RT - lnBTerm);
    return out;
}

} // namespace cf::pvt
