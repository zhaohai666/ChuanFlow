#pragma once

#include <vector>

#include "cf/pvt/Psrk.h"
#include "cf/pvt/Unifac.h"

namespace cf::pvt
{

/// 5.296: LCVM (Linear Combination of Vidal and Michelsen, Vilchez et al.
/// 1992) -- SRK with the mixing rule
///   a_mix = C * a_HV + (1 - C) * a_MHV1
/// where both arms share the vdW one-fluid term and differ ONLY in the sign
/// of the size term of Michelsen's bracket:
///   a_MHV1 = a_vdw + (b/L) R T (gE/RT - sum x ln(b/b_i))   (= PSRK arm)
///   a_HV   = a_vdw + (b/L) R T (gE/RT + sum x ln(b/b_i))   (Vidal/HV arm)
/// C is declared in-case. The endpoint twins: C = 0 is bit-identical to the
/// 5.295 PSRK arm, C = 1 is the pure HV arm -- the linear combination is
/// exact, so any intermediate C must reproduce C*a_HV + (1-C)*a_MHV1.

struct LcvmParams
{
    scalar aVdw = 0;
    scalar aHV = 0;
    scalar aMHV1 = 0;
    scalar aMix = 0;
    scalar bMix = 0;
    scalar gE_RT = 0;
    scalar weight = 0; // C
    scalar lambda = -0.91;
};

LcvmParams lcvmParameters(const Mixture& mix, const UnifacModel& unifacModel,
                          scalar T, scalar p, scalar weightC);

} // namespace cf::pvt
