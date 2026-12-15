#include "cf/pvt/ThreePhase.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"
#include "cf/pvt/PengRobinson.h"

namespace cf::pvt
{

namespace
{

std::vector<scalar> normalise(const std::vector<scalar>& x)
{
    scalar s = 0.0;
    for (const scalar v : x) s += v;
    if (!(s > 0.0))
        cfFatal(std::string("pvt: threePhaseFlash got a composition that sums to zero"));
    std::vector<scalar> out(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) out[i] = x[i] / s;
    return out;
}

/// A copy of `base` carrying a different composition - components AND their binary
/// interactions, which a freshly built Mixture would silently lose (and a kij is
/// exactly what moves a water/hydrocarbon K-value).
Mixture withFractions(const Mixture& base, const std::vector<scalar>& x)
{
    Mixture m(base.components());
    m.setFractions(x);
    for (std::size_t i = 0; i < base.size(); ++i)
        for (std::size_t j = 0; j < base.size(); ++j)
        {
            const scalar k = base.binaryInteraction(i, j);
            if (k != 0.0) m.setBinaryInteraction(i, j, k);
            // 5.471: the Stryjek slope travels with the pair, or a kij(T)
            // declared on the feed would silently become a constant kij here.
            const scalar kT = base.binaryInteractionSlope(i, j);
            if (kT != 0.0) m.setBinaryInteractionSlope(i, j, kT);
        }
    return m;
}

scalar molarMassOf(const Mixture& mix, const std::vector<scalar>& x)
{
    scalar m = 0.0;
    const std::vector<Component>& c = mix.components();
    for (std::size_t i = 0; i < x.size() && i < c.size(); ++i)
        m += x[i] * c[i].molarMass;
    return m;
}

/// Water-rich / water-lean starting points for the liquid-liquid leg, built from
/// the flashed liquid itself so the caller supplies no guesses. `strength` pushes
/// the two trials apart: the ladder exists because LLE is non-convex and a single
/// starting point can land on the trivial solution.
void guessPair(const std::vector<scalar>& xl, std::size_t w, scalar strength,
               std::vector<scalar>& gWater, std::vector<scalar>& gOil)
{
    const std::size_t n = xl.size();
    scalar rest = 0.0;
    for (std::size_t i = 0; i < n; ++i) if (i != w) rest += xl[i];
    gWater.assign(n, 0.0);
    gOil.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar share = (rest > 0.0 && i != w) ? xl[i] / rest : 1.0 / (n - 1.0);
        gWater[i] = (i == w) ? strength : (1.0 - strength) * share;
        gOil[i] = (i == w) ? (1.0 - strength) * 0.05 : (0.95 + 0.05 * (1.0 - strength))
                                                            * share;
    }
    gWater = normalise(gWater);
    gOil = normalise(gOil);
}

} // namespace

ThreePhaseResult threePhaseFlash(const Mixture& feed, std::size_t waterIndex,
                                 scalar T, scalar p, const ActivityModels* am,
                                 const ThreePhaseControls& ctl)
{
    const std::size_t n = feed.size();
    if (n < 2)
        cfFatal("pvt: threePhaseFlash needs at least two components in the feed");
    if (waterIndex >= n)
        cfFatal("pvt: threePhaseFlash waterIndex " + std::to_string(waterIndex)
                + " is outside a feed of " + std::to_string(n) + " components");
    if (!(T > 0.0)) cfFatal("pvt: threePhaseFlash temperature must be positive");
    if (!(p > 0.0)) cfFatal("pvt: threePhaseFlash pressure must be positive");
    if (ctl.maxOuter < 1)
        cfFatal("pvt: threePhaseFlash maxOuter must be at least one guess trial");
    if (!(ctl.tol > 0.0)) cfFatal("pvt: threePhaseFlash tol must be positive");

    const std::vector<scalar> z = normalise(feed.fractions());
    ThreePhaseResult r;
    r.xO = z;
    r.y.assign(n, 0.0);
    r.xW.assign(n, 0.0);
    r.gammaO.assign(n, 1.0);
    r.gammaW.assign(n, 1.0);

    FlashControls fc;
    fc.tol = ctl.flashTol;
    fc.maxIter = ctl.flashMaxIter;

    // ---- the VLE leg, priced once on the whole feed. Every degenerate branch
    // below returns THIS answer by assignment, never by recomputation, so the
    // twins are bit-identical to tpFlash.
    const FlashResult vl = tpFlash(withFractions(feed, z), T, p, fc);
    r.outerIterations = 1;
    r.vleResidual = vl.residual;
    r.liquid = vl.liquid;
    r.vapour = vl.vapour;
    r.liquidMassDensity = vl.liquidMassDensity;
    r.vapourMassDensity = vl.vapourMassDensity;
    r.liquidMolarMass = vl.liquidMolarMass;
    r.vapourMolarMass = vl.vapourMolarMass;
    r.betaV = vl.vaporFraction;
    r.betaO = 1.0 - vl.vaporFraction;
    r.betaW = 0.0;
    r.hasVapour = vl.vaporFraction > 0.0;
    r.converged = vl.converged || vl.singlePhase;
    if (!vl.vapourComposition.empty()) r.y = vl.vapourComposition;
    if (!vl.liquidComposition.empty()) r.xO = vl.liquidComposition;

    std::vector<scalar> xL = r.xO; // the liquid the VLE leg priced
    const std::size_t liquidTerms = xL.size();
    if (!am)
    {
        r.aqueousRoute = "no-activity-model";
        r.message = "no activity model declared: the answer IS the two-phase flash";
        return r;
    }
    if (!(z[waterIndex] > 0.0))
    {
        r.aqueousRoute = "no-water";
        r.message = "the feed declares no water: no aqueous phase is resolved";
        return r;
    }
    if (vl.singlePhase && vl.vaporFraction >= 1.0)
    {
        r.aqueousRoute = "no-liquid";
        r.message = "single-phase vapour: there is no liquid to split";
        return r;
    }
    if (liquidTerms != n)
    {
        r.aqueousRoute = "no-liquid";
        r.message = "the VLE leg returned no liquid composition";
        return r;
    }

    // ---- pure-water shortcut: a liquid that is already water needs no activity
    // model to say so, and pricing one would be a guess dressed as arithmetic.
    if (xL[waterIndex] >= ctl.aqueousPurity)
    {
        r.aqueousRoute = "pure-water-liquid";
        r.hasAqueous = true;
        r.betaW = r.betaO;
        r.betaO = 0.0;
        r.xW = xL;
        r.xO = xL; // zero amount: the oil composition is whatever the VLE leg priced
        r.aqueousMolarMass = r.liquidMolarMass;
        r.liquidMolarMass = 0.0;
        r.isoactivityResidual = 0.0;
        r.message = "the flashed liquid is essentially pure water";
        return r;
    }

    // ---- the LLE leg, with a bounded ladder of starting points (the split is
    // non-convex, so one guess can land on the trivial solution).
    LleResult lle;
    bool split = false;
    std::vector<scalar> gWater, gOil;
    for (int trial = 0; trial < ctl.maxOuter; ++trial)
    {
        const scalar strength = trial == 0 ? 0.95 : (trial == 1 ? 0.999 : 0.5);
        guessPair(xL, waterIndex, strength, gWater, gOil);
        lle = lleFlash(*am, xL, T, gOil, gWater, LleControls{ctl.tol, 300});
        ++r.outerIterations;
        if (lle.converged && !lle.trivial) { split = true; break; }
    }
    if (!split)
    {
        r.aqueousRoute = "miscible";
        r.message = ctl.maxOuter > 1
            ? "the activity model found one liquid from every declared trial: the "
              "answer stays two-phase"
            : "the activity model found one liquid: the answer stays two-phase";
        return r;
    }

    // Identify the aqueous side by the declared water component, not by the label.
    const bool aqueousIsI = lle.xI[waterIndex] >= lle.xII[waterIndex];
    const std::vector<scalar> xW = aqueousIsI ? lle.xI : lle.xII;
    const std::vector<scalar> xO = aqueousIsI ? lle.xII : lle.xI;
    const scalar bL = aqueousIsI ? lle.beta : 1.0 - lle.beta; // aqueous / liquid
    r.aqueousRoute = "lle";
    r.xW = xW;
    r.xO = xO;
    r.betaW = r.betaO * bL;
    r.betaO = r.betaO * (1.0 - bL);
    r.hasAqueous = r.betaW > 0.0;
    r.aqueousFractionOfLiquid = bL;

    // The activity coefficients are recomputed here (not copied from the LLE
    // iterate) so the reported isoactivity residual describes the FINAL reported
    // phases, including any label swap the water test above caused.
    r.gammaO = activityGamma(*am, xO, T);
    r.gammaW = activityGamma(*am, xW, T);
    r.lnKll.assign(n, 0.0);
    scalar iso = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar lo = std::log(std::max(1.0e-300, r.gammaO[i]))
                        - std::log(std::max(1.0e-300, r.gammaW[i]));
        r.lnKll[i] = lo;
        if (xO[i] > 1.0e-12 && xW[i] > 1.0e-12)
        {
            const scalar d = std::log(xO[i] * r.gammaO[i]) - std::log(xW[i] * r.gammaW[i]);
            iso += d * d;
        }
    }
    r.isoactivityResidual = iso;

    // ---- mass bookkeeping and the closure identity, from the reported columns only
    r.liquidMolarMass = molarMassOf(feed, r.xO);
    r.vapourMolarMass = molarMassOf(feed, r.y);
    r.aqueousMolarMass = molarMassOf(feed, r.xW);
    r.aqueousMassDensity = (r.hasAqueous && r.betaW > 0.0 && !r.xW.empty())
        ? pengRobinsonState(withFractions(feed, r.xW), T, p,
                            RootPreference::Liquid).massDensity
        : 0.0;
    const scalar mtot = r.betaV * r.vapourMolarMass + r.betaO * r.liquidMolarMass
                      + r.betaW * r.aqueousMolarMass;
    if (mtot > 0.0)
    {
        r.massFractionVapour = r.betaV * r.vapourMolarMass / mtot;
        r.massFractionOil = r.betaO * r.liquidMolarMass / mtot;
        r.massFractionWater = r.betaW * r.aqueousMolarMass / mtot;
    }
    scalar bal = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar acc = r.betaV * r.y[i] + r.betaO * r.xO[i] + r.betaW * r.xW[i];
        const scalar d = z[i] - acc;
        bal += d * d;
    }
    r.balanceResidual = bal;
    r.converged = vl.converged || vl.singlePhase;
    r.outerIterations = 1;
    r.message = "sequential VLE-then-LLE decomposition (Michelsen & Mollerup ch. 14)";

    if (std::fabs(r.betaV + r.betaO + r.betaW - 1.0) > 1.0e-9)
        cfFatal("pvt: threePhaseFlash amount closure broken ("
                + std::to_string(r.betaV + r.betaO + r.betaW) + ")");
    return r;
}

/// How far the sequential decomposition sits from strict three-phase fugacity
/// equality: the vapour is in exact PR equilibrium with the liquid the VLE leg
/// priced, so the ln fugacity gaps against the hydrocarbon liquid and against the
/// aqueous liquid measure what the decomposition leaves on the table. Aqueous
/// fugacities are priced with PR as a DIAGNOSTIC ONLY - the model itself gets its
/// water partition from isoactivity, which is the whole point of the activity leg.
ThreePhaseConsistency threePhaseConsistency(const Mixture& feed, scalar T, scalar p,
                                           const ThreePhaseResult& r)
{
    const std::size_t n = feed.size();
    ThreePhaseConsistency c;
    if (r.y.size() != n || r.xO.size() != n || r.xW.size() != n) return c;
    if (r.vapour.lnPhi.size() != n) return c;
    // The vapour / hydrocarbon-liquid gap: xO differs from the priced liquid xL, so
    // this is NOT zero in general - it is exactly the sequential error.
    auto positive = [&](const std::vector<scalar>& x)
    {
        scalar t = 0.0;
        for (const scalar v : x) t += v;
        return t > 0.0;
    };
    // A phase the flash did not resolve carries an all-zero composition; pricing an
    // EOS state for it is not a diagnostic, it is an error, so each gap is only
    // priced when its phase exists.
    const EosState os = (r.betaO > 0.0 && positive(r.xO))
        ? pengRobinsonState(withFractions(feed, r.xO), T, p, RootPreference::Liquid)
        : EosState{};
    const EosState ws = (r.hasAqueous && positive(r.xW))
        ? pengRobinsonState(withFractions(feed, r.xW), T, p, RootPreference::Liquid)
        : EosState{};
    if (os.lnPhi.size() == n)
    {
        std::size_t cnt = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (r.y[i] <= 1.0e-12 || r.xO[i] <= 1.0e-12) continue;
            const scalar d = std::log(r.y[i]) + r.vapour.lnPhi[i]
                           - std::log(r.xO[i]) - os.lnPhi[i];
            c.vapourOil += d * d;
            ++cnt;
        }
        c.vapourOilCount = cnt;
    }
    if (ws.lnPhi.size() == n)
    {
        std::size_t cnt = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (r.y[i] <= 1.0e-12 || r.xW[i] <= 1.0e-12) continue;
            const scalar d = std::log(r.y[i]) + r.vapour.lnPhi[i]
                           - std::log(r.xW[i]) - ws.lnPhi[i];
            c.vapourAqueous += d * d;
            ++cnt;
        }
        c.vapourAqueousCount = cnt;
    }
    c.converged = (c.vapourOilCount > 0 || c.vapourAqueousCount > 0);
    return c;
}

} // namespace cf::pvt
