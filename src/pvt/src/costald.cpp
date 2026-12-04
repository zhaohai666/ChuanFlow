#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Costald.h"

namespace cf::pvt
{

namespace
{

/// Published COSTALD constants (Hankinson & Thomson 1979; reproduced in the
/// Chempak/API SRK documentation: a0 = 1, a1..a4, b0..b3).
constexpr scalar kA1 = -1.52816;
constexpr scalar kA2 = 1.43907;
constexpr scalar kA3 = -0.81446;
constexpr scalar kA4 = 0.190454;
constexpr scalar kB0 = -0.296123;
constexpr scalar kB1 = 0.386914;
constexpr scalar kB2 = -0.0427258;
constexpr scalar kB3 = -0.0480645;

void costaldReduced(scalar Tr, scalar& Vr0, scalar& Vr1)
{
    if (!(Tr > 0.25) || !(Tr < 1.0))
        cfFatal("pvt: COSTALD is valid for 0.25 < Tr < 1");
    const scalar om = 1.0 - Tr;
    Vr0 = 1.0 + kA1 * std::cbrt(om) + kA2 * std::pow(om, 2.0 / 3.0)
        + kA3 * om + kA4 * std::pow(om, 4.0 / 3.0);
    Vr1 = (kB0 + Tr * (kB1 + Tr * (kB2 + Tr * kB3))) / (Tr - 1.00001);
}

} // namespace

CostaldResult costaldSaturatedVolume(scalar T, scalar Tc, scalar omegaSrK,
                                     scalar Vstar)
{
    if (!(T > 0.0) || !(Tc > 0.0) || !(Vstar > 0.0))
        cfFatal("pvt: COSTALD needs positive T, Tc and Vstar");
    CostaldResult r;
    costaldReduced(T / Tc, r.Vr0, r.Vr1);
    r.Vs = Vstar * r.Vr0 * (1.0 - omegaSrK * r.Vr1);
    if (!(r.Vs > 0.0))
        cfFatal("pvt: COSTALD produced a non-positive saturated volume");
    return r;
}

CostaldResult costaldMixture(scalar T, const std::vector<scalar>& xs,
                             const std::vector<scalar>& Tcs,
                             const std::vector<scalar>& omegaSrKs,
                             const std::vector<scalar>& Vstars)
{
    const std::size_t n = xs.size();
    if (n == 0 || Tcs.size() != n || omegaSrKs.size() != n || Vstars.size() != n)
        cfFatal("pvt: COSTALD mixture arrays must be equal length and non-empty");
    scalar sum = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(xs[i] >= 0.0) || !(Tcs[i] > 0.0) || !(Vstars[i] > 0.0))
            cfFatal("pvt: COSTALD mixture needs non-negative fractions"
                    " and positive Tc, Vstar");
        sum += xs[i];
    }
    if (!(sum > 0.0)) cfFatal("pvt: COSTALD mixture fractions sum to zero");

    scalar s1 = 0.0, s23 = 0.0, s13 = 0.0, omegaMix = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar x = xs[i] / sum;
        const scalar vi = Vstars[i];
        s1 += x * vi;
        s23 += x * std::pow(vi, 2.0 / 3.0);
        s13 += x * std::pow(vi, 1.0 / 3.0);
        omegaMix += x * omegaSrKs[i];
    }
    const scalar vmStar = 0.25 * s1 + 0.75 * s23 * s13;
    if (!(vmStar > 0.0)) cfFatal("pvt: COSTALD mixture V*m is non-positive");

    // Published rule (HT 1979; `chemicals` transcription): with kij = 0 the
    // double sum factorises, Tcm = (sum xi sqrt(V*i Tci))^2 / V*m. The pure
    // limit is exactly Tc, which the unfactorised 1/(2 V*m) form is not.
    scalar tcmTerm = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        tcmTerm += (xs[i] / sum) * std::sqrt(Vstars[i] * Tcs[i]);
    const scalar tcm = tcmTerm * tcmTerm / vmStar;
    if (!(tcm > 0.0)) cfFatal("pvt: COSTALD mixture Tcm is non-positive");

    CostaldResult r;
    costaldReduced(T / tcm, r.Vr0, r.Vr1);
    r.Vs = vmStar * r.Vr0 * (1.0 - omegaMix * r.Vr1);
    if (!(r.Vs > 0.0))
        cfFatal("pvt: COSTALD mixture produced a non-positive volume");
    return r;
}

} // namespace cf::pvt
