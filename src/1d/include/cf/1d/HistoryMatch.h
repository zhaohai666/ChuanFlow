#pragma once

// 5.468 (HM): multi-parameter history matching / constrained design optimisation
// engine for the steady 1D network.
//
// Scope statement (read before using this layer):
//   * This fits the DECLARED synthetic observations, or observations the user
//     supplies in the case. It does NOT claim to match field history, and it is
//     not an automatic history-matching engine for live production data.
//   * The optimiser is a LOCAL Levenberg-Marquardt (damped Gauss-Newton with
//     box-constraint projection). It reaches a local stationary point from the
//     declared starting point; multi-start is only used when an explicit start
//     set is declared. Nothing here is a global optimum.
//   * The Jacobian is CENTRAL FINITE DIFFERENCED against the public forward
//     solve. It is NOT the analytic Jacobian of 5.461 (K3), which covers only
//     the thermal-coupled single-phase path; this module neither reuses it nor
//     presents its own differences as analytic derivatives.
//
// The two mathematical primitives this module brings are self-contained:
//   * a cyclic Jacobi symmetric eigendecomposition (normal-equation spectrum,
//     condition number, rank estimate, posterior covariance, correlation);
//   * a deterministic splitmix64 + Box-Muller generator (same seed reproduces
//     bit-for-bit; no std::random_device / distribution is used, so the numbers
//     do not depend on the standard-library implementation).

#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace cf
{
namespace hm
{

// One adjustable parameter. `quantity` selects the network field the evaluator
// writes; `ref` names the pipe for pipe-scaled quantities (unused for the fluid
// property). `step` is the RELATIVE central-difference step for that parameter
// and must be declared - there is no hidden default.
struct HmParameter
{
    std::string name;
    std::string quantity; // diameter | roughness | viscosity | density
    std::string ref;       // pipe name (pipe-scaled quantities)
    double init = 0.0;
    double lo = 0.0;
    double hi = 0.0;
    double step = 0.0;
};

// One observation: the forward readout `target`, the measured/synthetic value
// `value`, and its uncertainty `sigma`.
struct HmObservation
{
    std::string target; // node <name> | pipe <name> flow | pipe <name> dp
    double value = 0.0;
    double sigma = 0.0;
};

// Knobs the LM loop and the conditioning report read from the declaration.
struct HmControls
{
    int maxIter = 60;
    double tol = 1.0e-10;       // relative chi2 reduction convergence gate
    double lambda0 = 1.0e-3;    // initial LM damping
    double lambdaFactor = 10.0;  // lambda up/down multiplier
    double rankEps = 1.0e-10;   // rank threshold, relative to lambda max
    double condMax = 1.0e8;     // above this, verdict = ill-conditioned
    double ridge = 0.0;         // optional Tikhonov ridge on the A diagonal
    bool dumpJacobian = false;  // print J / r / m / d for the Python checker
};

// Per-parameter posterior bookkeeping.
struct HmParamReport
{
    std::string name;
    double value = 0.0;
    double lo = 0.0;
    double hi = 0.0;
    bool activeBound = false;
    double sens = 0.0;       // weighted Jacobian column 2-norm
    double sigma = 0.0;      // posterior sigma, NaN when refused
    bool sigmaReported = false;
};

struct HmIteration
{
    int k = 0;
    double lambda = 0.0;
    double chi2 = 0.0;
    bool accepted = false;
};

// Result of a match run. `verdict` is one of:
//   identifiable     - full rank, condition number <= condMax
//   ill-conditioned  - full rank, condition number > condMax
//   degenerate       - rank < n (a parameter has no declared sensitivity)
struct HmMatchReport
{
    std::vector<HmParamReport> params;
    std::vector<std::vector<double>> corr; // [n][n], NaN where sigma refused
    double chi2 = 0.0;
    int dof = 0;
    double chi2Dof = 0.0;
    double cond = 0.0;
    int rank = 0;
    std::string verdict = "identifiable";
    bool converged = false;
    int iterations = 0;
    double lambdaFinal = 0.0;
    std::vector<HmIteration> history;

    // Dumped forward values, for the independent Python re-derivation.
    std::vector<double> model;   // m(theta*)
    std::vector<double> resid;   // (m-d)/sigma
    std::vector<std::vector<double>> jac; // weighted J [m][n]
};

// Deterministic 64-bit generator: splitmix64 state, Box-Muller normals.
// Same seed => bit-identical stream.
class DeterministicRng
{
public:
    explicit DeterministicRng(uint64_t seed) : state_(seed) {}

    uint64_t nextU64()
    {
        state_ += 0x9e3779b97f4a7c15ULL;
        uint64_t z = state_;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    // Uniform in [0,1), 53-bit mantissa.
    double uniform()
    {
        const uint64_t u = nextU64() >> 11;
        return static_cast<double>(u) * (1.0 / 9007199254740992.0);
    }

    // Standard normal via Box-Muller (two uniforms per pair).
    double normal()
    {
        double u1 = uniform();
        if (u1 < 1.0e-300) u1 = 1.0e-300;
        const double u2 = uniform();
        const double r = std::sqrt(-2.0 * std::log(u1));
        return r * std::cos(2.0 * M_PI * u2);
    }

private:
    uint64_t state_;
};

// Cyclic Jacobi symmetric eigendecomposition. On entry `a` is n x n symmetric.
// On exit `values` are ascending eigenvalues, `vectors` is the column-wise
// eigenvector matrix (a = V diag(values) V^T). Throws if the sweeps do not
// converge.
void jacobiEigen(const std::vector<std::vector<double>>& a,
                 std::vector<double>& values,
                 std::vector<std::vector<double>>& vectors);

// Solve the match problem. `model(theta)` returns the forward predictions for
// the declared observation targets; it must throw / return non-finite values on
// a failed forward solve, which the kernel treats as a refused evaluation.
//
// Refusals (cf::Error, file:line in the message) cover: under-determined
// system (m < n, no ridge), non-positive sigma, zero-sensitivity parameter,
// conflicting bounds, out-of-range initial value, non-finite residual,
// non-converged eigendecomposition, and a singular normal equation when a
// posterior sigma is requested without a declared ridge.
HmMatchReport runMatch(const std::vector<HmObservation>& obs,
                       const std::vector<HmParameter>& par,
                       const HmControls& ctl,
                       const std::function<std::vector<double>(
                           const std::vector<double>&)>& model);

} // namespace hm
} // namespace cf
