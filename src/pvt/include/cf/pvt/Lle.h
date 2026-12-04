#pragma once

#include <string>
#include <vector>

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/activityModels.h"

namespace cf::pvt
{

/// Batch-9 (LLE): the liquid-liquid equilibrium (isoactivity) flash on top of
/// the batch-2 activity-coefficient family. Where the VLE flash (flash.cpp)
/// matches fugacities across a vapour, the LLE split matches LIQUID
/// ACTIVITIES across two immiscible liquid phases -- the public defining
/// equations (Michelsen & Mollerup, "The Properties of Gases and Liquids"):
///
///   isoactivity : x_i^I * gamma_i^I = x_i^II * gamma_i^II   for every i
///   balance     : z_i = beta * x_i^I + (1 - beta) * x_i^II   for every i
///   closure     : sum x^I = sum x^II = 1
///
/// with gamma from the declared activity model (exactly one of NRTL /
/// UNIQUAC / WILSON must be present -- LLE is a liquid-only, activity-driven
/// split, no EoS root is priced). The solver is the standard successive-
/// substitution loop: a K_i = gamma_i^I / gamma_i^II Rachford-Rice gives beta
/// and the trial compositions, the model is re-evaluated, ln K_i is refreshed
/// and the loop repeats until the ln K update stalls.
///
/// HONEST SCOPE: PIPESIM's LLE arms have no published function-level
/// detail. This is the PUBLIC
/// isoactivity formulation coded from the defining equations, NOT a bit-for-
/// bit replica of the vendor's three-phase flash assembly. A checker verifies
/// a converged split by the defining equations themselves (isoactivity and
/// material balance residuals), not by re-running this iteration.
struct LleControls
{
    scalar tol = 1e-10;   // on the summed squared ln K update
    int maxIter = 300;
};

struct LleResult
{
    bool converged = false;
    bool trivial = false;         // collapsed to one phase (xI == xII)
    int iterations = 0;
    scalar beta = 0;              // mole fraction of phase I
    std::vector<scalar> xI, xII;  // phase compositions (feed order)
    std::vector<scalar> gammaI, gammaII;
    std::vector<scalar> lnK;      // ln(gamma_i^I / gamma_i^II)
    scalar isoactivityResidual = 0; // sum_i (ln(x_i^I g_i^I) - ln(x_i^II g_i^II))^2
    scalar massBalanceResidual = 0; // sum_i (z_i - [beta x_i^I + (1-beta) x_i^II])^2
    std::string message;
};

/// Evaluate the declared activity model's gamma at composition x (normalised).
/// Exactly one of nrtl/uniquac/wilson must be set; otherwise cfFatal.
std::vector<scalar> activityGamma(const ActivityModels& am,
                                  const std::vector<scalar>& x, scalar T);

/// Solve the two-liquid split of feed z at temperature T from the declared
/// initial guesses xI0/xII0. The guesses are required (LLE is a non-convex
/// problem with no model-free initialisation) and must be positive, distinct
/// and normalised by the caller. A feed that is single-phase collapses to the
/// trivial solution (xI == xII, flagged `trivial`, not reported converged).
LleResult lleFlash(const ActivityModels& am, const std::vector<scalar>& z,
                   scalar T, const std::vector<scalar>& xI0,
                   const std::vector<scalar>& xII0, const LleControls& ctl = {});

} // namespace cf::pvt
