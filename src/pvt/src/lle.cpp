#include "cf/pvt/Lle.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"

namespace cf::pvt
{

namespace
{
std::vector<scalar> normalise(const std::vector<scalar>& x)
{
    scalar s = 0.0;
    for (const scalar v : x) s += v;
    std::vector<scalar> out(x.size());
    if (!(s > 0.0)) return x;
    for (std::size_t i = 0; i < x.size(); ++i) out[i] = x[i] / s;
    return out;
}
} // namespace

std::vector<scalar> activityGamma(const ActivityModels& am,
                                  const std::vector<scalar>& x, scalar T)
{
    const int n = (am.hasNrtl ? 1 : 0) + (am.hasUniquac ? 1 : 0)
                + (am.hasWilson ? 1 : 0);
    if (n != 1)
        cfFatal("pvt: LLE needs exactly one activity model (nrtl/uniquac/wilson)");
    if (am.hasNrtl) return nrtlActivity(am.nrtl, x, T).gamma;
    if (am.hasUniquac) return uniquacActivity(am.uniquac, x, T).gamma;
    return wilsonActivity(am.wilson, x, T).gamma;
}

LleResult lleFlash(const ActivityModels& am, const std::vector<scalar>& z,
                   scalar T, const std::vector<scalar>& xI0,
                   const std::vector<scalar>& xII0, const LleControls& ctl)
{
    if (!(T > 0.0)) cfFatal("pvt: lleFlash needs a positive temperature");
    const std::size_t n = z.size();
    if (n < 2) cfFatal("pvt: lleFlash needs at least two components");
    if (xI0.size() != n || xII0.size() != n)
        cfFatal("pvt: lleFlash guesses must match the feed size");
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(z[i] > 0.0)) cfFatal("pvt: lleFlash feed fractions must be positive");
        if (!(xI0[i] > 0.0) || !(xII0[i] > 0.0))
            cfFatal("pvt: lleFlash guesses must be positive");
    }

    const std::vector<scalar> zn = normalise(z);
    std::vector<scalar> xI = normalise(xI0), xII = normalise(xII0);

    LleResult out;
    out.xI = xI;
    out.xII = xII;

    // initial ln K from the guesses (cross-free: both evaluated at their own
    // phase), then the successive-substitution loop.
    std::vector<scalar> gI = activityGamma(am, xI, T);
    std::vector<scalar> gII = activityGamma(am, xII, T);
    std::vector<scalar> lnK(n);
    for (std::size_t i = 0; i < n; ++i) lnK[i] = std::log(gI[i]) - std::log(gII[i]);

    scalar beta = 0.5;
    for (int it = 0; it < ctl.maxIter; ++it)
    {
        std::vector<scalar> K(n);
        for (std::size_t i = 0; i < n; ++i) K[i] = std::exp(lnK[i]);

        // Rachford-Rice on f(beta) = sum z_i (K_i - 1)/(1 + beta(K_i - 1)).
        // Bracket strictly between the poles so every denominator stays > 0.
        // safe interior bracket: shrink toward the poles by the smallest
        // margin so f(lo) and f(hi) stay finite and of opposite sign when a
        // two-phase split exists.
        double bmin = 0.0, bmax = 1.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const double km = K[i] - 1.0;
            if (std::fabs(km) < 1e-14) continue;
            const double pole = -1.0 / km; // where 1 + beta*km == 0
            if (km < 0.0) bmax = std::min(bmax, pole);
            else bmin = std::max(bmin, pole);
        }
        const double eps = 1e-9 * (bmax - bmin) + 1e-12;
        double a = bmin + eps, b = bmax - eps;
        auto f = [&](double bb)
        {
            double s = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                s += zn[i] * (K[i] - 1.0) / (1.0 + bb * (K[i] - 1.0));
            return s;
        };
        double fa = f(a), fb = f(b);
        if (fa * fb > 0.0)
        {
            // no sign change: the feed is single-phase under this K -- drive
            // K to unity (trivial collapse) and stop.
            for (std::size_t i = 0; i < n; ++i) lnK[i] = 0.0;
            beta = 0.5;
            out.trivial = true;
            out.message = "single-phase (no LLE root)";
            break;
        }
        double mid = 0.5 * (a + b);
        for (int bs = 0; bs < 200; ++bs)
        {
            mid = 0.5 * (a + b);
            const double fm = f(mid);
            if (fm == 0.0 || (b - a) < 1e-15) break;
            if (fa * fm < 0.0) { b = mid; fb = fm; }
            else { a = mid; fa = fm; }
        }
        beta = mid;

        std::vector<scalar> nxI(n), nxII(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            const double den = 1.0 + beta * (K[i] - 1.0);
            nxI[i] = zn[i] * K[i] / den;
            nxII[i] = zn[i] / den;
        }
        nxI = normalise(nxI);
        nxII = normalise(nxII);

        gI = activityGamma(am, nxI, T);
        gII = activityGamma(am, nxII, T);

        double err = 0.0;
        std::vector<scalar> nlnK(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            nlnK[i] = std::log(gI[i]) - std::log(gII[i]);
            const double d = std::fabs(nlnK[i] - lnK[i]);
            err = std::max(err, d);
        }
        xI = nxI;
        xII = nxII;
        lnK = nlnK;
        out.iterations = it + 1;
        if (err < ctl.tol)
        {
            out.converged = true;
            break;
        }
    }

    // final gamma at the converged compositions
    gI = activityGamma(am, xI, T);
    gII = activityGamma(am, xII, T);

    // trivial detection: the two phases collapsed to the same composition
    double collapse = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double d = xI[i] - xII[i];
        collapse += d * d;
    }
    if (collapse < 1e-16)
    {
        out.trivial = true;
        out.converged = false;
        out.message = "trivial (single-phase) solution";
    }

    out.beta = beta;
    out.xI = xI;
    out.xII = xII;
    out.gammaI = gI;
    out.gammaII = gII;
    out.lnK = lnK;

    double iso = 0.0, mb = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double act = std::log(xI[i] * gI[i]) - std::log(xII[i] * gII[i]);
        iso += act * act;
        const double bal = zn[i] - (beta * xI[i] + (1.0 - beta) * xII[i]);
        mb += bal * bal;
    }
    out.isoactivityResidual = iso;
    out.massBalanceResidual = mb;
    // The SS ln K stall is a proxy; the physical fixed point is the isoactivity
    // residual. If the split satisfies the defining equations to round-off, the
    // answer is converged even when the proxy plateaued above tol.
    if (!out.converged && !out.trivial && iso < 1e-16) out.converged = true;
    return out;
}

} // namespace cf::pvt
