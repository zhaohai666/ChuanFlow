#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include "cf/common/Error.h"
#include "cf/pvt/PengRobinson.h"

namespace cf::pvt
{

namespace
{

constexpr scalar kSqrt2 = 1.4142135623730951;
constexpr scalar kOmegaA = 0.45723552892138218; // PR (1976) omega_a
constexpr scalar kOmegaB = 0.07779607390388846; // PR (1976) omega_b

/// Real roots of z^3 + c2 z^2 + c1 z + c0 = 0 (Cardano / trigonometric).
/// The three-real-root branch is guarded for the near-triple root at a pure
/// fluid's critical point, where the discriminant is ~0 to round-off.
std::vector<double> cubicRealRoots(double c2, double c1, double c0)
{
    const double p = c1 - c2 * c2 / 3.0;
    const double q = 2.0 * c2 * c2 * c2 / 27.0 - c2 * c1 / 3.0 + c0;
    const double disc = q * q / 4.0 + p * p * p / 27.0;
    const double shift = -c2 / 3.0;

    std::vector<double> roots;
    if (disc > 0.0)
    {
        const double s = std::sqrt(disc);
        roots.push_back(std::cbrt(-q / 2.0 + s) + std::cbrt(-q / 2.0 - s) + shift);
        return roots;
    }
    if (p >= 0.0)
    {
        roots.push_back(shift); // triple root
        return roots;
    }
    const double r = std::sqrt(-p * p * p / 27.0);
    const double m = 2.0 * std::sqrt(-p / 3.0);
    const double theta = std::acos(std::clamp(-q / (2.0 * r), -1.0, 1.0));
    for (int k = 0; k < 3; ++k)
        roots.push_back(m * std::cos((theta + 2.0 * k * std::numbers::pi) / 3.0) + shift);
    std::sort(roots.begin(), roots.end());
    return roots;
}

} // namespace

scalar wilsonK(const Component& c, scalar T, scalar p)
{
    return c.Pc / p * std::exp(5.373 * (1.0 + c.acentric) * (1.0 - c.Tc / T));
}

/// 5.238: the alpha-function slope parameter, one branch statement shared by
/// a(T) here and da/dT in enthalpy.cpp. Peng & Robinson (1976) Eq 17:
/// kappa = 0.37464 + 1.54226 w - 0.26992 w^2 for omega <= 0.491; Robinson &
/// Peng (1978, GPA RR-28) give the cubic extension for the heavier fractions,
/// kappa = 0.379642 + 1.48503 w - 0.164423 w^2 + 0.016666 w^3 for
/// omega > 0.491. The PR76 expression keeps its original operation order, so
/// a component at or under the threshold is bit-identical to the pre-5.238
/// kernel.
scalar prKappa(scalar omega)
{
    if (omega <= 0.491)
        return 0.37464 + 1.54226 * omega - 0.26992 * omega * omega;
    return 0.379642 + 1.48503 * omega - 0.164423 * omega * omega
         + 0.016666 * omega * omega * omega;
}

bool twuAlpha1995(const Component& c, scalar T, scalar& alpha,
                  scalar& dAlphaDT)
{
    if (c.twuAlpha.size() != 3) return false;
    // Twu, Coon & Cunningham (1995), Fluid Phase Equilibria 105:49, in the
    // published exponential-polynomial form ln alpha = L(1-Tr) + M(1-Tr^2)
    // + K(1-Tr^3). The factored (1-Tr)(L + M(1+Tr) + K(1+Tr+Tr^2)) is used
    // for alpha so that alpha(Tr=1) = exp(0) = 1 is exact, not a cancellation
    // of three separately-rounded terms.
    const scalar Tr = T / c.Tc;
    const scalar L = c.twuAlpha[0], M = c.twuAlpha[1], K = c.twuAlpha[2];
    const scalar F = (1.0 - Tr) * (L + M * (1.0 + Tr) + K * (1.0 + Tr + Tr * Tr));
    alpha = std::exp(F);
    dAlphaDT = -alpha * (L + Tr * (2.0 * M + 3.0 * K * Tr)) / c.Tc;
    return true;
}

void prAlphaDerivative(const Component& c, scalar T,
                       scalar& alpha, scalar& dAlphaDT)
{
    if (!(T > 0.0) || !(c.Tc > 0.0))
        cfFatal("pvt: alpha function needs positive T and Tc");
    if (twuAlpha1995(c, T, alpha, dAlphaDT)) return;
    const scalar sqrtTr = std::sqrt(T / c.Tc);
    if (c.mcAlpha.size() == 3)
    {
        // Mathias-Copeman (1983): alpha = 1 above Tc (published arm), and the
        // cubic-in-u form below; dalpha/dT is the exact derivative of the
        // same expression, du/dT = -1 / (2 sqrt(T Tc)).
        if (sqrtTr > 1.0)
        {
            alpha = 1.0;
            dAlphaDT = 0.0;
            return;
        }
        const scalar u = 1.0 - sqrtTr;
        const scalar c1 = c.mcAlpha[0], c2 = c.mcAlpha[1], c3 = c.mcAlpha[2];
        const scalar f = 1.0 + u * (c1 + u * (c2 + u * c3));
        alpha = f * f;
        const scalar dudT = -1.0 / (2.0 * std::sqrt(T * c.Tc));
        dAlphaDT = 2.0 * f * (c1 + u * (2.0 * c2 + 3.0 * u * c3)) * dudT;
        return;
    }
    // Historical path: the PR76/PR78 kappa branch in its original operation
    // order, so an undeclared component is bit-identical to the pre-MC kernel.
    const scalar kappa = prKappa(c.acentric);
    const scalar f = 1.0 + kappa * (1.0 - sqrtTr);
    alpha = f * f;
    dAlphaDT = -kappa * f / std::sqrt(T * c.Tc);
}

void prAlphaSecondDerivative(const Component& c, scalar T,
                             scalar& alpha, scalar& dAlphaDT,
                             scalar& d2AlphaDT2)
{
    if (!(T > 0.0) || !(c.Tc > 0.0))
        cfFatal("pvt: alpha function needs positive T and Tc");
    if (c.twuAlpha.size() == 3)
    {
        // Twu (1995): reuse twuAlpha1995 for alpha/dalpha so the first two
        // outputs are bit-identical to the single source, then close alpha''.
        twuAlpha1995(c, T, alpha, dAlphaDT);
        const scalar Tr = T / c.Tc;
        const scalar L = c.twuAlpha[0], M = c.twuAlpha[1], K = c.twuAlpha[2];
        const scalar Fp = -(L + Tr * (2.0 * M + 3.0 * K * Tr)) / c.Tc;
        const scalar Fpp = -(2.0 * M + 6.0 * K * Tr) / (c.Tc * c.Tc);
        d2AlphaDT2 = alpha * (Fpp + Fp * Fp);
        return;
    }
    const scalar sqrtTr = std::sqrt(T / c.Tc);
    if (c.mcAlpha.size() == 3)
    {
        if (sqrtTr > 1.0)
        {
            alpha = 1.0;
            dAlphaDT = 0.0;
            d2AlphaDT2 = 0.0;
            return;
        }
        const scalar u = 1.0 - sqrtTr;
        const scalar c1 = c.mcAlpha[0], c2 = c.mcAlpha[1], c3 = c.mcAlpha[2];
        const scalar f = 1.0 + u * (c1 + u * (c2 + u * c3));
        alpha = f * f;
        const scalar rootTTc = std::sqrt(T * c.Tc);
        const scalar dudT = -1.0 / (2.0 * rootTTc);
        const scalar d2udT2 = 1.0 / (4.0 * T * rootTTc);
        const scalar fu = c1 + u * (2.0 * c2 + 3.0 * u * c3);
        const scalar fuu = 2.0 * c2 + 6.0 * c3 * u;
        dAlphaDT = 2.0 * f * fu * dudT;
        d2AlphaDT2 = 2.0 * (fu * fu * dudT * dudT
                            + f * (fuu * dudT * dudT + fu * d2udT2));
        return;
    }
    // Historical PR76/PR78 kappa branch, same operation order as
    // prAlphaDerivative; alpha'' closes cv through the same f.
    const scalar kappa = prKappa(c.acentric);
    const scalar f = 1.0 + kappa * (1.0 - sqrtTr);
    alpha = f * f;
    const scalar rootTTc = std::sqrt(T * c.Tc);
    dAlphaDT = -kappa * f / rootTTc;
    d2AlphaDT2 = kappa * kappa / (2.0 * T * c.Tc)
               + kappa * f / (2.0 * T * rootTTc);
}

PrMixtureATemperature mixtureATemperatureDerivatives(const Mixture& mix, scalar T)
{
    if (mix.size() == 0) cfFatal("pvt: empty mixture");
    if (!(T > 0.0)) cfFatal("pvt: temperature must be positive");
    const auto& comps = mix.components();
    const auto& x = mix.fractions();
    const std::size_t n = comps.size();
    if (x.size() != n) cfFatal("pvt: mixture fractions/components mismatch");

    PrMixtureATemperature out;
    std::vector<scalar> a(n), da(n), d2a(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar Rtc = kGasConstant * comps[i].Tc;
        const scalar aC = kOmegaA * Rtc * Rtc / comps[i].Pc;
        scalar alpha = 0.0, dAlphaDT = 0.0, d2AlphaDT2 = 0.0;
        prAlphaSecondDerivative(comps[i], T, alpha, dAlphaDT, d2AlphaDT2);
        a[i] = aC * alpha;
        da[i] = aC * dAlphaDT;
        d2a[i] = aC * d2AlphaDT2;
        out.bMix += x[i] * (kOmegaB * Rtc / comps[i].Pc);
    }

    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = 0; j < n; ++j)
        {
            const scalar kij = mix.binaryInteractionAt(i, j, T);
            const scalar dkijDT = mix.binaryInteractionSlope(i, j);
            const scalar s = std::sqrt(a[i] * a[j]);
            const scalar li = da[i] / a[i], lj = da[j] / a[j];
            const scalar sp = 0.5 * s * (li + lj);
            const scalar lpi = d2a[i] / a[i] - li * li;
            const scalar lpj = d2a[j] / a[j] - lj * lj;
            const scalar spp = s * (0.5 * (lpi + lpj)
                                   + 0.25 * (li + lj) * (li + lj));
            const scalar xx = x[i] * x[j];
            out.aMix += xx * (s * (1.0 - kij));
            out.daMixDT += xx * (sp * (1.0 - kij) - s * dkijDT);
            out.d2aMixDT2 += xx * (spp * (1.0 - kij) - 2.0 * sp * dkijDT);
        }
    }
    return out;
}

PengRobinsonParams mixtureParameters(const Mixture& mix, scalar T, scalar p)
{
    if (mix.size() == 0) cfFatal("pvt: empty mixture");
    if (!(T > 0.0)) cfFatal("pvt: temperature must be positive");
    if (!(p > 0.0)) cfFatal("pvt: pressure must be positive");

    const auto& comps = mix.components();
    const auto& x = mix.fractions();
    const std::size_t n = comps.size();
    if (x.size() != n) cfFatal("pvt: mixture fractions/components mismatch");

    PengRobinsonParams prm;
    prm.aI.resize(n);
    prm.bI.resize(n);
    prm.kappaI.resize(n);
    prm.alphaI.resize(n);
    prm.aIJ.assign(n, std::vector<scalar>(n, 0.0));

    const scalar RT = kGasConstant * T;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar w = comps[i].acentric;
        // 5.238: the alpha function's kappa branch (PR76 for omega <= 0.491,
        // PR1978 for omega > 0.491) lives in prKappa; the MC arm shares the
        // same single source (prAlphaDerivative) with prDaDT so a and dadT
        // can never disagree.
        const scalar kappa = prKappa(w);
        scalar alpha = 0.0, dAlphaDT = 0.0;
        prAlphaDerivative(comps[i], T, alpha, dAlphaDT);
        // a_i = 0.45724 (R Tc)^2 / Pc * alpha(T),  b_i = 0.07780 R Tc / Pc
        const scalar Rtc = kGasConstant * comps[i].Tc;
        prm.aI[i] = kOmegaA * Rtc * Rtc / comps[i].Pc * alpha;
        prm.bI[i] = kOmegaB * Rtc / comps[i].Pc;
        prm.kappaI[i] = kappa;
        prm.alphaI[i] = alpha;
    }

    for (std::size_t i = 0; i < n; ++i)
    {
        prm.bMix += x[i] * prm.bI[i];
        for (std::size_t j = 0; j < n; ++j)
        {
            // van der Waals one-fluid rule with a declared binary interaction
            // kij (zero by default: x * (1 - 0) == x exactly, so an undeclared
            // mixture is bit-identical to the kij = 0 rule). 5.471: the kij is
            // read at the mixture temperature, so a declared Stryjek linear
            // slope kT_ij shifts it as kij0 + kT (T - 273.15); with no slope
            // binaryInteractionAt returns binaryInteraction bit-for-bit.
            const scalar kij = mix.binaryInteractionAt(i, j, T);
            const scalar aij = std::sqrt(prm.aI[i] * prm.aI[j]) * (1.0 - kij);
            prm.aIJ[i][j] = aij;
            prm.aMix += x[i] * x[j] * aij;
        }
    }

    prm.A = prm.aMix * p / (RT * RT);
    prm.B = prm.bMix * p / (RT);
    return prm;
}

std::vector<scalar> compressibilityRoots(const PengRobinsonParams& prm)
{
    const scalar A = prm.A, B = prm.B;
    const std::vector<double> raw = cubicRealRoots(
        -(1.0 - B), A - 3.0 * B * B - 2.0 * B, -(A * B - B * B - B * B * B));

    std::vector<scalar> roots;
    for (const double z : raw)
        if (z > B * (1.0 + 1e-12)) roots.push_back(z);
    return roots;
}

EosState pengRobinsonState(const Mixture& mix, scalar T, scalar p, RootPreference pref)
{
    const PengRobinsonParams prm = mixtureParameters(mix, T, p);
    const std::vector<scalar> roots = compressibilityRoots(prm);
    if (roots.empty())
        cfFatal("pvt: Peng-Robinson cubic has no physical root");

    const auto& x = mix.fractions();
    const std::size_t n = x.size();
    const scalar RT = kGasConstant * T;
    const scalar logTermBase = 2.0 * kSqrt2 * prm.B;

    auto buildRoot = [&](scalar Z)
    {
        EosState st;
        st.Z = Z;
        st.molarVolume = Z * RT / p;
        st.numberDensityMolar = 1.0 / st.molarVolume;
        st.massDensity = mix.molarMass() / st.molarVolume;
        st.molarVolumeOverB = st.molarVolume / prm.bMix;
        st.lnPhi.resize(n);
        const scalar logTerm =
            std::log((Z + (1.0 + kSqrt2) * prm.B) / (Z + (1.0 - kSqrt2) * prm.B));
        st.gibbs = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            scalar sumA = 0.0;
            for (std::size_t j = 0; j < n; ++j) sumA += x[j] * prm.aIJ[i][j];
            const scalar biB = prm.bI[i] / prm.bMix;
            st.lnPhi[i] = biB * (Z - 1.0) - std::log(Z - prm.B)
                        - prm.A / logTermBase * (2.0 * sumA / prm.aMix - biB) * logTerm;
            st.gibbs += x[i] * st.lnPhi[i];
        }
        return st;
    };

    // Root selection: at fixed T, p and composition the stable phase is the
    // root that minimises sum(x_i ln phi_i).
    std::vector<scalar> distinct;
    for (const scalar Z : roots)
        if (std::find(distinct.begin(), distinct.end(), Z) == distinct.end())
            distinct.push_back(Z);

    scalar pick = distinct.front();
    if (pref == RootPreference::Liquid)
        pick = *std::min_element(distinct.begin(), distinct.end());
    else if (pref == RootPreference::Vapor)
        pick = *std::max_element(distinct.begin(), distinct.end());
    else
        for (const scalar Z : distinct)
        {
            const EosState cand = buildRoot(Z);
            if (cand.gibbs < buildRoot(pick).gibbs) pick = Z;
        }

    EosState best = buildRoot(pick);
    best.hadTwoRoots = distinct.size() > 1;
    best.lowestRoot = *std::min_element(distinct.begin(), distinct.end());
    best.highestRoot = *std::max_element(distinct.begin(), distinct.end());
    return best;
}

scalar pureVaporPressure(const Component& c, scalar T)
{
    if (T >= c.Tc) return 0.0;

    Mixture pure;
    pure.add(c, 1.0);

    auto g = [&](scalar p)
    {
        return pengRobinsonState(pure, T, p, RootPreference::Liquid).lnPhi[0]
             - pengRobinsonState(pure, T, p, RootPreference::Vapor).lnPhi[0];
    };

    // Wilson estimate as the starting point, then a trusted-region Newton on
    // g(p) = ln phi_liq - ln phi_vap.
    scalar p = c.Pc * std::exp(5.373 * (1.0 + c.acentric) * (1.0 - c.Tc / T));
    if (!(p > 0.0) || !std::isfinite(p)) p = 1.0e4;

    scalar pg = g(p);
    for (int iter = 0; iter < 200 && std::abs(pg) > 1e-13; ++iter)
    {
        const scalar dp = std::max(1.0, 1e-4 * p);
        const scalar slope = (g(p + dp) - pg) / dp;
        if (!std::isfinite(slope) || slope == 0.0) break;
        // Newton with a trust region of a factor of 2 in ln p
        const scalar step = std::clamp(-pg / slope, -0.5 * p, 0.5 * p);
        p = std::max(p + step, 1.0);
        pg = g(p);
        if (std::abs(step) < 1e-13 * p) break;
    }
    return p;
}

} // namespace cf::pvt
