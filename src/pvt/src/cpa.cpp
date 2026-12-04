#include <cmath>
#include <algorithm>

#include "cf/common/Error.h"
#include "cf/pvt/Cpa.h"

namespace cf::pvt
{

namespace
{

/// SRK a_i(T) from the published Soave (1972) alpha, on the SAME exact
/// omega constants as the 5.95 SRK kernel (kOmegaA/kOmegaB in srk.cpp):
///   alpha = (1 + m (1 - sqrt(T/Tc)))^2,  m = 0.480 + 1.574 w - 1.76e-1 w^2
///   a_i = OmegaA (R Tc)^2 / Pc * alpha
scalar srkA(const Component& c, scalar T)
{
    const scalar m = 0.480 + 1.574 * c.acentric - 0.176 * c.acentric * c.acentric;
    const scalar alpha = (1.0 + m * (1.0 - std::sqrt(T / c.Tc)))
                       * (1.0 + m * (1.0 - std::sqrt(T / c.Tc)));
    const scalar Rtc = kGasConstant * c.Tc;
    return 0.42748023354034 * Rtc * Rtc / c.Pc * alpha;
}

scalar srkB(const Component& c)
{
    return 0.08664007007534 * kGasConstant * c.Tc / c.Pc;
}

/// CPA pressure at (T, rho, x) from the declared SRK a_mix + the Wertheim
/// 1A-site association arm.
scalar cpaPressure(scalar T, scalar rho, const std::vector<scalar>& x,
                   scalar aMix, scalar bMix,
                   const std::vector<scalar>& aAssoc,
                   std::vector<scalar>& Xout)
{
    const std::size_t n = x.size();
    Xout.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar g = rho * aAssoc[i];
        if (g <= 0.0) Xout[i] = 1.0;
        else Xout[i] = (-1.0 + std::sqrt(1.0 + 8.0 * g)) / (4.0 * g);
    }
    scalar assoc = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar Xi = Xout[i];
        assoc += x[i] * x[i] * (4.0 * Xi - 2.0 * Xi * Xi - 1.0) * aAssoc[i];
    }
    return kGasConstant * T * rho / (1.0 - bMix * rho)
         - aMix * rho * rho / (1.0 + bMix * rho)
         - 0.5 * kGasConstant * T * rho * rho * assoc;
}

} // namespace

CpaParams cpaState(const Mixture& mix, scalar T, scalar p,
                   scalar Tref, const std::vector<scalar>& a1,
                   const std::vector<scalar>& eta)
{
    if (!(T > 0.0)) cfFatal("pvt: cpa temperature must be positive");
    if (!(p > 0.0)) cfFatal("pvt: cpa pressure must be positive");
    if (!(Tref > 0.0)) cfFatal("pvt: cpa Tref must be positive");
    const auto& comps = mix.components();
    const auto& x = mix.fractions();
    const std::size_t n = comps.size();
    if (a1.size() != n || eta.size() != n)
        cfFatal("pvt: cpa a1/eta must give one value per component");

    CpaParams out;
    out.aSRK.resize(n);
    out.bSRK.resize(n);
    out.aAssoc.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(comps[i].Tc > 0.0) || !(comps[i].Pc > 0.0))
            cfFatal("pvt: cpa component '" + comps[i].name
                    + "' needs positive Tc and Pc");
        if (!(a1[i] >= 0.0))
            cfFatal("pvt: cpa a1 for '" + comps[i].name + "' must be non-negative");
        if (!std::isfinite(eta[i]))
            cfFatal("pvt: cpa eta for '" + comps[i].name + "' must be finite");
        out.aSRK[i] = srkA(comps[i], T);
        out.bSRK[i] = srkB(comps[i]);
        out.aAssoc[i] = a1[i] * std::exp(eta[i] * (1.0 / T - 1.0 / Tref));
    }
    out.aMix = 0.0;
    out.bMix = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        out.bMix += x[i] * out.bSRK[i];
        for (std::size_t j = 0; j < n; ++j)
            out.aMix += x[i] * x[j] * std::sqrt(out.aSRK[i] * out.aSRK[j]);
    }

    // Newton on p(rho) = p_target, starting from the ideal-gas density.
    scalar rho = p / (kGasConstant * T);
    std::vector<scalar> X;
    out.p = cpaPressure(T, rho, x, out.aMix, out.bMix, out.aAssoc, X);
    out.residual = out.p - p;
    for (out.iterations = 0;
         out.iterations < 200 && std::abs(out.residual) > 1e-10;
         ++out.iterations)
    {
        const scalar h = 1e-6 * rho;
        const scalar slope = (cpaPressure(T, rho + h, x, out.aMix, out.bMix,
                                          out.aAssoc, X)
                            - cpaPressure(T, rho - h, x, out.aMix, out.bMix,
                                          out.aAssoc, X)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        const scalar step = std::clamp(-out.residual / slope, -0.5 * rho, 0.5 * rho);
        rho = std::max(rho + step, 1e-9);
        out.p = cpaPressure(T, rho, x, out.aMix, out.bMix, out.aAssoc, X);
        out.residual = out.p - p;
    }
    out.converged = std::abs(out.residual) <= 1e-10;
    out.v = 1.0 / rho;
    out.X = X;
    return out;
}

} // namespace cf::pvt
