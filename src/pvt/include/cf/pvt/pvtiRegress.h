#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/regression.h"

namespace cf::pvt
{

/// 5.473 (Regress): PVTi fluid-model regression framework --
/// parameterization + objective function + LM/adjoint gradient + convergence
/// report, gated on a `pvtiRegress { }` block.
///
/// What this DOES reproduce: the public weighted least-squares mechanism
/// (damped Gauss-Newton / Levenberg-Marquardt, 5.468 HM; D9 LM line 5.100 /
/// 5.104) over declared PVT observations, with the two public fluid-model
/// knobs that exist in this PVT layer:
///   kind bic    pair (a b)     sets Mixture::setBinaryInteraction(a, b, theta)
///   kind shiftC component c    sets Component::shiftC = theta (Peneloux-type
///                              read-out translation v' = v - sum x_i c_i)
/// The base mixture is never modified: every trial builds a copy carrying the
/// current theta.
///
/// Observations (declared name, kind, T, [p, phase], value, sigma):
///   kind molarVolume   T, p, phase liquid|vapour:
///        v' = v - sum_i x_i c_i of the single-phase Peng-Robinson root at
///        (T, p) selected by `phase` (x = feed composition).
///   kind density       T, p, phase liquid|vapour:
///        rho = M / v' with the same root and translation.
///   kind bubblePressure  T: bubblePressure(feed, T) (5.xxx; flash-verdict
///        boundary, so finiteDifference gradient only).
///   kind vaporFraction   T, p: tpFlash(feed, T, p).vaporFraction
///        (finiteDifference gradient only).
///
/// Gradient (`gradient adjoint|finiteDifference`, default finiteDifference):
///   * adjoint (exact, implicit-function theorem): for the single-phase EOS
///     root F(v, theta) = p_PR(v; aMix(theta), bMix) - p = 0,
///       dv/dtheta = -(dF/dtheta) / (dF/dv),
///     with d aMix / d kij = -2 x_i x_j sqrt(a_i a_j) (van der Waals one-fluid
///     rule, PengRobinson.h) and d v'/d c_m = -x_m. This is the same implicit
///     differentiation mechanism as the D9 calibration line's
///     dp/dd = -J^{-1} dr/dd (5.104). It is available for molarVolume and
///     density observations only; declaring `gradient adjoint` with a
///     bubblePressure or vaporFraction observation is a loud cfFatal.
///   * finiteDifference: the engine's projected central differences of the
///     public forward model (bubblePressure / vaporFraction included).
///
/// Recorded boundaries (honest scope):
///   * PIPESIM's internal PVTi regression algorithm is not public: only the
///     public weighted least-squares mechanism is replicated; no vendor
///     prior, weighting heuristic, step schedule or parameter default is
///     embedded. Every parameter initial value, bound and step is declared.
///   * The infinite-dilution activity coefficient (gamma-infinity) arm is NOT
///     offered: no infinite-dilution kernel exists in this PVT layer
///     (activityModels evaluates finite compositions only). The two offered
///     kinds are the applicable fluid-model knobs here.
///   * The adjoint of the flash fixed-point iteration is not derived; the
///     flash-based observations are fitted with finiteDifference gradients.
///   * Local LM from the declared start only; synthetic/declared tables;
///     nothing here is a global optimum.
///   * Opt-in: a case without `pvtiRegress { }` emits no regression lines and
///     its report is byte-identical.

struct PvtiParameter
{
    std::string name;
    std::string kind;        // bic | shiftC
    std::size_t compA = 0;   // bic pair (a, b), a != b
    std::size_t compB = 0;
    std::size_t component = 0; // shiftC target
    scalar init = 0.0;
    scalar lo = 0.0;
    scalar hi = 0.0;
    scalar step = 0.0;
};

struct PvtiObservation
{
    std::string name;
    std::string kind;   // molarVolume | density | bubblePressure | vaporFraction
    std::string phase;  // liquid | vapour (molarVolume / density only)
    scalar T = 0.0;     // K
    scalar p = 0.0;     // Pa
    scalar value = 0.0; // declared measured/synthetic value (SI)
    scalar sigma = 0.0; // > 0, same unit as value
};

struct PvtiRegressSpec
{
    std::vector<PvtiParameter> parameters;
    std::vector<PvtiObservation> observations;
    std::string gradient = "finiteDifference";
    RegressControls controls;
};

struct PvtiRegressResult
{
    RegressResult regress;
    std::vector<scalar> initialModel; // predictions at declared init parameters
};

/// Parse and validate a `pvtiRegress { }` block against the case mixture
/// (component names / pairs are resolved here; loud cfFatal on any malformed,
/// unknown or non-physical entry).
PvtiRegressSpec loadPvtiRegressSpec(const Dictionary& dict, const Mixture& mix);

/// Run the regression on a copy of `base` per trial; `base` is never modified.
PvtiRegressResult runPvtiRegression(const Mixture& base,
                                    const PvtiRegressSpec& spec);

} // namespace cf::pvt
