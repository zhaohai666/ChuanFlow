#include "cf/pvt/ApiSrk.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include "cf/common/Error.h"

namespace cf::pvt
{

namespace
{

// API Technical Data Book Procedure 8D1.1 published constants (Graboski &
// Daubert 1978 transcribe a = 0.42747 R^2 Tc^2/Pc, b = 0.08664 R Tc/Pc). The
// existing Soave SRK kernel keeps the exact cubic-critical values; the API arm
// deliberately uses the published decimal constants so its report can be
// checked against the transcription digit for digit.
constexpr scalar kOmegaA = 0.42747;
constexpr scalar kOmegaB = 0.08664;

// Graboski & Daubert (1979) hydrogen special alpha: 1.202 exp(-0.30288 Tr).
constexpr scalar kHydrogenA = 1.202;
constexpr scalar kHydrogenB = 0.30288;

/// Real roots of z^3 + c2 z^2 + c1 z + c0 = 0, the same Cardano/trigonometric
/// construction the SRK path uses (guarded near the triple root).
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
        roots.push_back(shift);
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

std::vector<scalar> compressibilityRootsApi(const ApiSrkParams& prm)
{
    const scalar A = prm.A, B = prm.B;
    // SRK cubic: Z^3 - Z^2 + (A - B - B^2) Z - A B = 0
    const std::vector<double> raw =
        cubicRealRoots(-1.0, A - B - B * B, -(A * B));

    std::vector<scalar> roots;
    for (const double z : raw)
        if (z > B * (1.0 + 1e-12)) roots.push_back(z);
    return roots;
}

} // namespace

ApiSrkAlpha apiSrkAlphaOf(const Component& comp, scalar T,
                          const ApiSrkComponent& ov)
{
    if (!(T > 0.0)) cfFatal("pvt: apiSrk temperature must be positive");
    if (!(comp.Tc > 0.0)) cfFatal("pvt: apiSrk component '" + comp.name
                                  + "' has a non-positive critical temperature");
    if (!(comp.Pc > 0.0)) cfFatal("pvt: apiSrk component '" + comp.name
                                  + "' has a non-positive critical pressure");
    if (ov.hydrogen && (ov.hasS1 || ov.hasS2))
        cfFatal("pvt: apiSrk component '" + comp.name
                + "' cannot combine the hydrogen alpha with s1/s2 overrides");
    if (ov.hasS1 && !std::isfinite(ov.s1))
        cfFatal("pvt: apiSrk component '" + comp.name
                + "' s1 override must be finite");
    if (ov.hasS2 && !std::isfinite(ov.s2))
        cfFatal("pvt: apiSrk component '" + comp.name
                + "' s2 override must be finite");

    ApiSrkAlpha a;
    const scalar w = comp.acentric;
    a.s1 = ov.hasS1 ? ov.s1 : 0.48508 + 1.55171 * w - 0.15613 * w * w;
    a.s2 = ov.hasS2 ? ov.s2 : 0.0;
    a.hydrogen = ov.hydrogen;

    const scalar Tr = T / comp.Tc;
    if (ov.hydrogen)
    {
        a.alpha = kHydrogenA * std::exp(-kHydrogenB * Tr);
        a.dAlphaDT = -kHydrogenB / comp.Tc * a.alpha;
        return a;
    }

    const scalar sqTr = std::sqrt(Tr);
    const scalar u = 1.0 - sqTr;
    const scalar inner = 1.0 + a.s1 * u + a.s2 * u / sqTr;
    a.alpha = inner * inner;
    // d/dT [S1 (1 - sqrt(Tr))] = -S1 / (2 sqrt(T Tc))
    // d/dT [S2 (1 - sqrt(Tr))/sqrt(Tr)] = d/dT [S2 (1/sqrt(Tr) - 1)]
    //                                    = -S2 / (2 T sqrt(Tr))
    const scalar dinnerDT =
        -a.s1 / (2.0 * std::sqrt(T * comp.Tc)) - a.s2 / (2.0 * T * sqTr);
    a.dAlphaDT = 2.0 * inner * dinnerDT;
    return a;
}

ApiSrkParams mixtureParametersApiSrk(const Mixture& mix, scalar T, scalar p,
                                     const std::vector<ApiSrkComponent>& overrides)
{
    if (mix.size() == 0) cfFatal("pvt: empty mixture");
    if (!(T > 0.0)) cfFatal("pvt: temperature must be positive");
    if (!(p > 0.0)) cfFatal("pvt: pressure must be positive");

    const auto& comps = mix.components();
    const auto& x = mix.fractions();
    const std::size_t n = comps.size();
    if (x.size() != n) cfFatal("pvt: mixture fractions/components mismatch");
    if (overrides.size() != n)
        cfFatal("pvt: apiSrk needs one override entry per component");

    ApiSrkParams prm;
    prm.aI.resize(n);
    prm.bI.resize(n);
    prm.daIdT.resize(n);
    prm.alphaI.resize(n);
    prm.s1I.resize(n);
    prm.s2I.resize(n);
    prm.aIJ.assign(n, std::vector<scalar>(n, 0.0));

    const scalar RT = kGasConstant * T;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar Rtc = kGasConstant * comps[i].Tc;
        const scalar a0 = kOmegaA * Rtc * Rtc / comps[i].Pc;
        const ApiSrkAlpha al = apiSrkAlphaOf(comps[i], T, overrides[i]);
        prm.alphaI[i] = al.alpha;
        prm.daIdT[i] = a0 * al.dAlphaDT;
        prm.s1I[i] = al.s1;
        prm.s2I[i] = al.s2;
        prm.aI[i] = a0 * al.alpha;
        prm.bI[i] = kOmegaB * Rtc / comps[i].Pc;
    }

    for (std::size_t i = 0; i < n; ++i)
    {
        prm.bMix += x[i] * prm.bI[i];
        for (std::size_t j = 0; j < n; ++j)
        {
            const scalar kij = mix.binaryInteractionAt(i, j, T);
            const scalar aij = std::sqrt(prm.aI[i] * prm.aI[j]) * (1.0 - kij);
            prm.aIJ[i][j] = aij;
            prm.aMix += x[i] * x[j] * aij;
            const scalar denom = std::sqrt(prm.aI[i] * prm.aI[j]);
            const scalar daij = denom > 0.0
                ? (1.0 - kij)
                      * 0.5 * (prm.daIdT[i] * prm.aI[j] + prm.aI[i] * prm.daIdT[j])
                      / denom
                : 0.0;
            const scalar dkijDT = mix.binaryInteractionSlope(i, j);
            prm.daMixdT += x[i] * x[j] * (daij - denom * dkijDT);
        }
    }

    prm.A = prm.aMix * p / (RT * RT);
    prm.B = prm.bMix * p / (RT);
    return prm;
}

EosState apiSrkState(const Mixture& mix, scalar T, scalar p,
                     const std::vector<ApiSrkComponent>& overrides,
                     RootPreference pref)
{
    const ApiSrkParams prm = mixtureParametersApiSrk(mix, T, p, overrides);
    const std::vector<scalar> roots = compressibilityRootsApi(prm);
    if (roots.empty()) cfFatal("pvt: API SRK cubic has no physical root");

    const auto& x = mix.fractions();
    const std::size_t n = x.size();
    const scalar RT = kGasConstant * T;

    auto buildRoot = [&](scalar Z)
    {
        EosState st;
        st.Z = Z;
        st.molarVolume = Z * RT / p;
        st.numberDensityMolar = 1.0 / st.molarVolume;
        st.massDensity = mix.molarMass() / st.molarVolume;
        st.molarVolumeOverB = st.molarVolume / prm.bMix;
        st.lnPhi.resize(n);
        // SRK fugacity: ln phi_i = (b_i/b)(Z-1) - ln(Z-B)
        //   - (A/B)(2 sum_j x_j a_ij / a - b_i/b) ln(1 + B/Z)
        const scalar logBZ = std::log(1.0 + prm.B / Z);
        st.gibbs = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            scalar sumA = 0.0;
            for (std::size_t j = 0; j < n; ++j) sumA += x[j] * prm.aIJ[i][j];
            const scalar biB = prm.bI[i] / prm.bMix;
            st.lnPhi[i] = biB * (Z - 1.0) - std::log(Z - prm.B)
                        - prm.A / prm.B * (2.0 * sumA / prm.aMix - biB) * logBZ;
            st.gibbs += x[i] * st.lnPhi[i];
        }
        return st;
    };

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
            if (buildRoot(Z).gibbs < buildRoot(pick).gibbs) pick = Z;

    EosState best = buildRoot(pick);
    best.hadTwoRoots = distinct.size() > 1;
    best.lowestRoot = *std::min_element(distinct.begin(), distinct.end());
    best.highestRoot = *std::max_element(distinct.begin(), distinct.end());
    return best;
}

} // namespace cf::pvt
