#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Lcvm.h"

namespace cf::pvt
{

LcvmParams lcvmParameters(const Mixture& mix, const UnifacModel& unifacModel,
                          scalar T, scalar p, scalar weightC)
{
    if (!(T > 0.0)) cfFatal("pvt: lcvm temperature must be positive");
    if (!(weightC >= 0.0 && weightC <= 1.0))
        cfFatal("pvt: lcvm weight C must lie in [0, 1]");

    const SrkParams srk = mixtureParametersSrk(mix, T, p);
    const auto& x = mix.fractions();
    const std::size_t n = x.size();

    const UnifacResult act = unifacActivity(unifacModel, x, T);

    scalar lnBTerm = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        lnBTerm += x[i] * std::log(srk.bMix / srk.bI[i]);

    LcvmParams out;
    out.aVdw = srk.aMix;
    out.bMix = srk.bMix;
    out.gE_RT = act.gE_RT;
    out.weight = weightC;
    out.lambda = -0.91;

    // Both arms are evaluated with the PSRK operation order (a single
    // multiply of the bracket), so the C = 0 endpoint is bit-identical to
    // psrkParameters' aMix and C = 1 is the pure HV arm.
    const scalar K = (out.bMix / out.lambda) * kGasConstant * T;
    out.aMHV1 = out.aVdw + K * (out.gE_RT - lnBTerm);
    out.aHV = out.aVdw + K * (out.gE_RT + lnBTerm);
    out.aMix = weightC * out.aHV + (1.0 - weightC) * out.aMHV1;
    return out;
}

} // namespace cf::pvt
