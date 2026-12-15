#include "cf/pvt/whitsonC7plus.h"

#include <cmath>
#include <limits>
#include <string>

#include "cf/common/Error.h"

namespace cf::pvt
{

namespace
{
constexpr scalar kEps = 1.0e-15;
constexpr scalar kFpMin = 1.0e-300;

// Lentz continued fraction for the regularised UPPER gamma Q(a,x).
scalar gammaQ(scalar a, scalar x)
{
    scalar b = x + 1.0 - a;
    scalar c = 1.0 / kFpMin;
    scalar d = 1.0 / b;
    scalar h = d;
    for (int i = 1; i <= 1000; ++i)
    {
        const scalar an = -static_cast<scalar>(i) * (static_cast<scalar>(i) - a);
        b += 2.0;
        d = an * d + b;
        if (std::fabs(d) < kFpMin) d = kFpMin;
        c = b + an / c;
        if (std::fabs(c) < kFpMin) c = kFpMin;
        d = 1.0 / d;
        const scalar del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < kEps) break;
    }
    return std::exp(-x + a * std::log(x) - std::lgamma(a)) * h;
}
} // namespace

scalar regularizedGammaP(scalar a, scalar x)
{
    if (!(a > 0.0)) cfFatal("pvt: regularizedGammaP needs a > 0");
    if (x < 0.0) cfFatal("pvt: regularizedGammaP needs x >= 0");
    if (x == 0.0) return 0.0;
    if (x < a + 1.0)
    {
        // convergent series for P(a,x)
        scalar ap = a, sum = 1.0 / a, del = sum;
        for (int n = 0; n < 1000; ++n)
        {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (std::fabs(del) < std::fabs(sum) * kEps) break;
        }
        return sum * std::exp(-x + a * std::log(x) - std::lgamma(a));
    }
    return 1.0 - gammaQ(a, x);
}

WhitsonC7plusSplit whitsonC7plusGammaSplit(scalar zC7plus, scalar eta,
                                           scalar alpha, scalar beta,
                                           std::size_t N)
{
    if (!(zC7plus > 0.0) || zC7plus > 1.0)
        cfFatal("pvt: whitsonC7plusGammaSplit needs 0 < zC7plus <= 1");
    if (N < 1) cfFatal("pvt: whitsonC7plusGammaSplit needs N >= 1");
    if (!(alpha > 0.0) || !(beta > 0.0) || !(eta >= 0.0))
        cfFatal("pvt: whitsonC7plusGammaSplit needs alpha > 0, beta > 0, eta >= 0");

    WhitsonC7plusSplit s;
    s.alpha = alpha;
    s.beta = beta;
    s.eta = eta;

    // x_i solves P(alpha, x_i) = i/N by monotone bisection (P is increasing).
    auto quantile = [&](scalar target)
    {
        scalar lo = 0.0;
        scalar hi = std::max(1.0, alpha + 1.0);
        while (regularizedGammaP(alpha, hi) < target) hi *= 2.0;
        for (int k = 0; k < 200; ++k)
        {
            const scalar mid = 0.5 * (lo + hi);
            if (regularizedGammaP(alpha, mid) < target) lo = mid;
            else hi = mid;
        }
        return 0.5 * (lo + hi);
    };

    const scalar zEach = zC7plus / static_cast<scalar>(N);
    scalar xPrev = 0.0;
    scalar pPrev = 0.0; // P(alpha+1, xPrev) == 0
    for (std::size_t i = 1; i <= N; ++i)
    {
        const scalar target = static_cast<scalar>(i) / static_cast<scalar>(N);
        const scalar x = (i == N) ? std::numeric_limits<scalar>::infinity()
                                  : quantile(target);
        const scalar p = (i == N) ? 1.0 : regularizedGammaP(alpha + 1.0, x);
        s.lowerMWs.push_back(eta + beta * xPrev);
        s.upperMWs.push_back(std::isinf(x) ? x : eta + beta * x);
        s.moleFractions.push_back(zEach);
        // Number-average MW of the cut: (integral of M p(M) dM over the cut)
        // / (1/N). With x = (M - eta)/beta and equal-mole boundaries,
        //   integral = eta/N + alpha beta [P(alpha+1, x_i) - P(alpha+1,x_{i-1})],
        // so MW_i = eta + alpha beta N dP(alpha+1). The factor alpha was
        // missing in the original 5.260 transcription (caught by the 5.471
        // re-derivation: the N = 1 limit must return E[M] = eta + alpha beta,
        // and the continuous limit of the cut mean must return eta + beta x).
        s.numberAverageMWs.push_back(
            eta + alpha * beta * static_cast<scalar>(N) * (p - pPrev));
        xPrev = x;
        pPrev = p;
    }
    return s;
}

WhitsonC7plusFamilySplit whitsonC7plusGammaSplitFamilies(
    scalar zC7plus, const std::vector<WhitsonC7plusFamilySpec>& families)
{
    if (families.size() != 3)
        cfFatal("pvt: whitsonC7plusGammaSplitFamilies needs exactly three"
                " families (n/C/S)");
    scalar sumF = 0.0;
    for (const WhitsonC7plusFamilySpec& f : families)
    {
        if (!(f.fraction > 0.0) || f.fraction > 1.0)
            cfFatal("pvt: whitsonC7plus family '" + f.name
                    + "' fraction must be in (0, 1]");
        sumF += f.fraction;
    }
    if (std::fabs(sumF - 1.0) > 1.0e-12)
        cfFatal("pvt: whitsonC7plus family fractions must sum to 1 (got "
                + std::to_string(sumF) + ")");

    WhitsonC7plusFamilySplit out;
    for (const WhitsonC7plusFamilySpec& f : families)
    {
        // Each family carries F_f * zC7plus of the feed on its OWN shifted
        // gamma number distribution [eta_f, infinity): the equal-mole cut
        // machinery is the 5.260 kernel, so a family split is bit-identical
        // to splitting that family's distribution on its own.
        WhitsonC7plusFamilyEntry e;
        e.name = f.name;
        e.fraction = f.fraction;
        e.split = whitsonC7plusGammaSplit(f.fraction * zC7plus, f.eta,
                                          f.alpha, f.beta, f.components);
        e.numberAverageMW = f.eta + f.alpha * f.beta;
        // Weight-average MW of the shifted gamma: E[M^2]/E[M] with
        // E[M] = eta + alpha beta and E[M^2] = eta^2 + 2 eta alpha beta
        // + alpha (alpha + 1) beta^2.
        e.weightAverageMW =
            (f.eta * f.eta + 2.0 * f.eta * f.alpha * f.beta
             + f.alpha * (f.alpha + 1.0) * f.beta * f.beta)
            / e.numberAverageMW;
        out.families.push_back(e);
    }
    return out;
}

} // namespace cf::pvt
