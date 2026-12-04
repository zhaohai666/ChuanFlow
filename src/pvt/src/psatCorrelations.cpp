#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/PsatCorrelations.h"

namespace cf::pvt
{

namespace
{
constexpr scalar kPaPerMmHg = 101325.0 / 760.0;
} // namespace

scalar antoinePsat(scalar T, scalar A, scalar B, scalar C)
{
    if (!(T > 0.0)) cfFatal("pvt: Antoine needs a positive absolute temperature");
    const scalar tC = T - 273.15;
    const scalar denom = tC + C;
    if (!(denom > 0.0))
        cfFatal("pvt: Antoine denominator T(degC) + C must be positive");
    const scalar pMmHg = std::pow(10.0, A - B / denom);
    return pMmHg * kPaPerMmHg;
}

scalar wagnerPsat(scalar T, scalar Tc, scalar Pc,
                  scalar a1, scalar a2, scalar a3, scalar a4, scalar a5,
                  scalar a6)
{
    if (!(T > 0.0) || !(Tc > 0.0) || !(Pc > 0.0))
        cfFatal("pvt: Wagner needs positive T, Tc and Pc");
    if (T >= Tc) return 0.0; // no saturation line above the critical point
    const scalar tau = 1.0 - T / Tc;
    const scalar s = std::sqrt(tau);
    // Published exponents tau, tau^1.5, tau^3, tau^3.5, tau^4, tau^7.5 built
    // from products (no pow calls).
    const scalar tau2 = tau * tau;
    const scalar tau3 = tau2 * tau;
    const scalar tau4 = tau2 * tau2;
    const scalar lnPr = (Tc / T) * (a1 * tau + a2 * tau * s
                                  + a3 * tau3 + a4 * tau3 * s
                                  + a5 * tau4 + a6 * tau4 * tau3 * s);
    return Pc * std::exp(lnPr);
}

} // namespace cf::pvt
