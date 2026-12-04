#pragma once

#include <vector>

#include "cf/pvt/Srk.h"
#include "cf/pvt/Unifac.h"

namespace cf::pvt
{

/// 5.295: PSRK (Predictive Soave-Redlich-Kwong, Astrup et al. 1993) -- the
/// SRK cubic with Michelsen's (1990) simplified Huron-Vidal g^E mixing rule
/// driven by the 5.290 UNIFAC module:
///   a_mix = sum_ij x_i x_j sqrt(a_i a_j)(1 - k_ij)
///         + (b_mix / LAMBDA) * R T * (gE/RT - sum_i x_i ln(b_mix / b_i))
///   LAMBDA = -0.91 (SRK arm of Michelsen's rule)
///   b_mix  = sum x_i b_i (unchanged)
/// The g^E contribution arm is what makes it predictive; with no UNIFAC
/// contribution (single component: gE = 0 and ln(b/b_i) = 0 exactly) the
/// rule degenerates to the plain SRK van der Waals one-fluid a_mix, which
/// is the opt-in twin the checker pins.

struct PsrkParams
{
    scalar aVdw = 0;  // plain SRK vdW one-fluid a_mix
    scalar aMix = 0;  // PSRK g^E-mixed a
    scalar bMix = 0;
    scalar gE_RT = 0;
    scalar lambda = -0.91;
    std::vector<scalar> lnGamma; // the UNIFAC arm that priced gE
};

PsrkParams psrkParameters(const Mixture& mix, const UnifacModel& unifacModel,
                          scalar T, scalar p);

} // namespace cf::pvt
