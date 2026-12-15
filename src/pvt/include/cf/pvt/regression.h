#pragma once

#include <functional>
#include <string>
#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.473 (Regress): a self-contained LOCAL Levenberg-Marquardt weighted
/// least-squares engine shared by the LBC viscosity fit (lbcFit.h) and the
/// PVTi fluid-model regression framework (pvtiRegress.h).
///
/// Scope statement (read before using):
///   * LOCAL damped Gauss-Newton on
///       chi2(theta) = sum_i ((m_i(theta) - d_i) / sigma_i)^2
///     with box projection: the declared [lo, hi] interval is enforced on the
///     initial point and on every trial step. A run reaches a local stationary
///     point from the declared start; multi-start is deliberately absent and
///     nothing here is presented as a global optimum.
///   * The Jacobian is SUPPLIED by the caller and reported with the label it
///     carries: an EXACT Jacobian where the forward model exposes one (the LBC
///     explicit chain rule in lbcFit.h; the single-phase EOS root through the
///     implicit function theorem in pvtiRegress.h -- the same mechanism as the
///     D9 calibration line's dp/dd = -J^{-1} dr/dd), otherwise central finite
///     differences of the public forward model. The engine never relabels a
///     finite-difference Jacobian as analytic.
///   * Conditioning report: normal-equation eigenvalues by cyclic Jacobi
///     (rank, condition number, posterior sigma, correlation), verdict
///     identifiable / ill-conditioned / degenerate, mirroring 5.468 (HM).
///   * Published mechanism only: PIPESIM's internal regression algorithm is
///     not public, so only the public weighted least-squares / LM mechanism is
///     replicated; no vendor weighting heuristic, prior or parameter default
///     is embedded.
///
/// Finite-difference weights: for parameter j the central step is
///   h = step_j * max(|theta_j|, 1e-6)
/// with both probes projected onto [lo, hi]; the actual denominator
/// tp_j - tm_j is used, so a parameter sitting exactly on a bound receives a
/// one-sided difference at the same step instead of a zero column. `step` must
/// be declared positive for every parameter (there is no hidden default).

/// One adjustable parameter. `step` is the RELATIVE finite-difference step and
/// must be declared positive even when an exact Jacobian is supplied (the
/// checker uses it for the analytic-vs-FD cross-check).
struct RegressParam
{
    std::string name;
    scalar init = 0.0;
    scalar lo = 0.0;
    scalar hi = 0.0;
    scalar step = 0.0;
};

/// Knobs the LM loop and the conditioning report read from the declaration.
struct RegressControls
{
    int maxIter = 100;
    scalar tol = 1.0e-12;        // relative chi2 reduction convergence gate
    scalar lambda0 = 1.0e-3;     // initial LM damping
    scalar lambdaFactor = 10.0;  // lambda up/down multiplier
    scalar rankEps = 1.0e-12;    // rank threshold, relative to lambda max
    scalar condMax = 1.0e8;      // above this, verdict = ill-conditioned
    scalar ridge = 0.0;          // optional Tikhonov ridge on the A diagonal
};

struct RegressIteration
{
    int k = 0;
    scalar lambda = 0.0;
    scalar chi2 = 0.0;
    bool accepted = false;
};

/// Per-parameter posterior bookkeeping.
struct RegressParamReport
{
    std::string name;
    scalar value = 0.0;
    scalar init = 0.0;
    scalar lo = 0.0;
    scalar hi = 0.0;
    bool activeBound = false;
    scalar sens = 0.0;       // weighted Jacobian column 2-norm
    scalar sigma = 0.0;      // posterior sigma, NaN when refused
    bool sigmaReported = false;
};

/// Result of one regression run. `verdict` is one of:
///   identifiable     - full rank, condition number <= condMax
///   ill-conditioned  - full rank, condition number > condMax
///   degenerate       - rank < n (a parameter has no declared sensitivity)
/// `stopReason` is one of: converged / maxIterations / stalled.
struct RegressResult
{
    std::vector<RegressParamReport> params;
    std::vector<std::vector<scalar>> corr; // [n][n], NaN where sigma refused
    std::vector<scalar> theta;             // final parameter values
    std::vector<scalar> model;             // m(theta*)
    std::vector<scalar> resid;             // (m - d) / sigma
    std::vector<std::vector<scalar>> jac;  // weighted J [M][n] = d resid / d theta
    scalar chi2 = 0.0;
    int dof = 0;
    scalar chi2Dof = 0.0;
    scalar cond = 0.0;
    int rank = 0;
    std::string verdict = "identifiable";
    bool converged = false;
    std::string stopReason = "maxIterations";
    std::string gradient; // label carried from the problem
    int iterations = 0;
    scalar lambdaFinal = 0.0;
    std::vector<RegressIteration> history;
};

/// Forward model: fills `model` (length M) from `theta` (length n).
using RegressModel = std::function<void(const std::vector<scalar>& theta,
                                        std::vector<scalar>& model)>;

/// Exact Jacobian: fills `dModel` [M][n] = d model_i / d theta_j from `theta`
/// and the already evaluated `model`. Empty => the engine central-differences
/// the forward model with the declared per-parameter `step`.
using RegressJacobian =
    std::function<void(const std::vector<scalar>& theta,
                       const std::vector<scalar>& model,
                       std::vector<std::vector<scalar>>& dModel)>;

/// One fully specified weighted least-squares problem.
struct RegressProblem
{
    std::vector<RegressParam> params;
    std::vector<scalar> observed; // d_i, length M
    std::vector<scalar> sigma;    // sigma_i > 0, length M
    RegressModel model;
    RegressJacobian jacobian;     // optional exact derivative
    std::string gradient;         // report label (analytic | adjoint | finiteDifference)
    RegressControls controls;
};

/// Validate and run the LM loop, then build the conditioning report at theta*.
/// Loud cfFatal on an empty/invalid declaration, on M < n, on non-positive
/// sigma, on a non-finite forward value or on a singular normal equation at
/// every damping level.
RegressResult runLevenbergMarquardt(const RegressProblem& problem);

} // namespace cf::pvt
