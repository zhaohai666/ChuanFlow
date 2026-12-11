#pragma once

#include <string>
#include <vector>

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/Flash.h"
#include "cf/pvt/Lle.h"

namespace cf::pvt
{

/// 5.458 (C1): the three-phase (vapour - hydrocarbon liquid - aqueous liquid)
/// TP flash for a full multi-component feed.
///
/// WHAT THIS IS, AND WHAT IT IS NOT. `tpFlash` (batch 2) resolves a vapour and a
/// single liquid; `lleFlash` (batch 9 / 5.316) resolves two liquids by isoactivity
/// on a declared activity model. Neither alone answers "oil + water + gas at this
/// (T, p) with a full component set", which is the flash a flow model needs when it
/// tracks composition. This function assembles the two published primitives by the
/// textbook SEQUENTIAL decomposition (Michelsen & Mollerup, "The Properties of Gases
/// and Liquids", ch. 14: solve the vapour-liquid flash, split the resulting liquid
/// by isoactivity, then re-equilibrate the vapour against the hydrocarbon liquid
/// alone, because the water that partitions into the aqueous phase is no longer
/// available to the VLE leg). The outer loop iterates that statement until the
/// split stops moving.
///
/// It is NOT a fully coupled three-phase Newton on a single set of fugacity
/// equations, and the kernel does not claim to be one: the VLE leg is priced on the
/// water-stripped feed, so the vapour is in strict equilibrium with the HYDROCARBON
/// liquid and only consistent-with (not iso-fugacity-equal to) the aqueous liquid.
/// The reported `vleAqueousResidual` is the honest size of that gap, and a checker
/// pins the closure identities that the decomposition satisfies EXACTLY by
/// construction:
///
///   component balance  z_i == betaV*y_i + betaO*xO_i + betaW*xW_i   (all i)
///   amount algebra     betaV = b~V (1 - bL) / (1 - b~V bL),
///                      betaW = (1 - betaV) bL,  betaO = 1 - betaV - betaW
///   isoactivity        xO_i gammaO_i == xW_i gammaW_i               (the LLE leg)
///
/// and the two VLE gaps, which `threePhaseConsistency` prices so the approximation
/// is a reported number rather than a footnote.
///
/// Degenerate cases return the two-phase answer bit-for-bit, which is what makes the
/// arm safe to leave switched on: no activity model (`aqueousRoute ==
/// "no-activity-model"`), no water in the feed (`"no-water"`), a liquid the model
/// says is miscible (`"miscible"`), or a feed that flashes to vapour alone
/// (`"no-liquid"`). `maxOuter` is NOT an outer flash iteration - the decomposition
/// is a single sequential pass - it is the size of the LLE starting-point ladder,
/// because the isoactivity split is non-convex and one trial can land on the
/// trivial solution.
struct ThreePhaseControls
{
    scalar tol = 1.0e-10;   // on the outer update of the liquid-liquid split
    int maxOuter = 50;      // successive substitutions across the three phases
    scalar flashTol = 1.0e-12; // passed to the VLE leg
    int flashMaxIter = 1000;
    // A liquid at or above this water mole fraction IS the aqueous phase and needs
    // no activity model to say so. The default is unreachable by design (1 - 1e-12),
    // so declaring no activity-model-free branch is bit-identical to always asking
    // the model; a case that wants the shortcut declares it explicitly.
    scalar aqueousPurity = 1.0 - 1.0e-12;
};

struct ThreePhaseResult
{
    bool converged = false;
    int outerIterations = 0;
    bool hasVapour = false;
    bool hasAqueous = false;      // a distinct aqueous liquid was resolved
    std::string aqueousRoute;     // "lle" | "pure-water-liquid" | "miscible" | "no-activity-model" | "no-water" | "no-liquid"

    // mole fractions of the three phases, per mole of feed (sum == 1)
    scalar betaV = 0, betaO = 0, betaW = 0;
    scalar aqueousFractionOfLiquid = 0; // betaW / (betaO + betaW)

    std::vector<scalar> y;   // vapour composition (feed order), empty if no vapour
    std::vector<scalar> xO;  // hydrocarbon liquid composition
    std::vector<scalar> xW;  // aqueous liquid composition
    std::vector<scalar> gammaO, gammaW;
    std::vector<scalar> lnKll; // ln(gammaO_i / gammaW_i) as used, empty if no split

    EosState liquid;           // the PR state of the hydrocarbon liquid
    EosState vapour;           // the PR state of the vapour
    scalar liquidMassDensity = 0, vapourMassDensity = 0;
    // 5.458 (C1): the aqueous phase priced with the same PR liquid root the other
    // legs use. The activity-model LLE leg carries no density of its own, so a flow
    // model that wants the free water's volume has to get it from the EOS; zero
    // means "no aqueous phase was resolved", never "water is massless".
    scalar aqueousMassDensity = 0;
    scalar liquidMolarMass = 0, vapourMolarMass = 0, aqueousMolarMass = 0;
    scalar massFractionVapour = 0, massFractionOil = 0, massFractionWater = 0;

    scalar balanceResidual = 0;     // sum_i (z_i - sum_P beta_P x_P,i)^2
    scalar isoactivityResidual = 0; // recomputed on the FINAL reported phases
    scalar vleResidual = 0;         // from the inner RR/ln K of the VLE leg
    std::string message;
};

/// What the sequential decomposition leaves on the table, as ln fugacity gaps.
/// The VLE leg priced the vapour against the liquid IT flashed (the water-bearing
/// average of the two liquids), so neither gap is zero by construction: `vapourOil`
/// is the price of splitting the liquid afterwards, `vapourAqueous` the price of
/// letting isoactivity, not PR, own the water partition. Reporting them is the
/// point - a full three-phase Newton would drive both to zero, and this kernel
/// does not pretend to be one. Aqueous/oil fugacities are priced with PR as a
/// DIAGNOSTIC; the model's own water partition never reads them.
struct ThreePhaseConsistency
{
    bool converged = false;      // at least one gap could be priced
    scalar vapourOil = 0;        // sum_i (ln y_i + ln phiV_i - ln xO_i - ln phiO_i)^2
    scalar vapourAqueous = 0;    // same against the aqueous liquid
    std::size_t vapourOilCount = 0, vapourAqueousCount = 0;
};

/// Solve V-L(hydrocarbon)-L(aqueous) at (T, p) for `feed`, which must declare
/// `waterIndex` as its water component (the name is irrelevant to the arithmetic;
/// it is what identifies the aqueous phase among the two liquids). `am` may be
/// null, in which case the result is the two-phase `tpFlash` answer with
/// `aqueousRoute == "no-activity-model"`. Refusals (cfFatal): waterIndex outside
/// the feed, non-positive T or p, fewer than two components, maxOuter < 1,
/// non-positive tol.
ThreePhaseResult threePhaseFlash(const Mixture& feed, std::size_t waterIndex,
                                 scalar T, scalar p, const ActivityModels* am,
                                 const ThreePhaseControls& ctl = {});

/// Price the two ln fugacity gaps of a solved three-phase result (see
/// ThreePhaseConsistency). Returns zeros with `converged == false` when the phases
/// or their compositions are missing. Same refusals as the flash for (T, p).
ThreePhaseConsistency threePhaseConsistency(const Mixture& feed, scalar T, scalar p,
                                           const ThreePhaseResult& r);

} // namespace cf::pvt
