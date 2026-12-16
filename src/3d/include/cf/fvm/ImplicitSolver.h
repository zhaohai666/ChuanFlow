#pragma once

// 5.479 (IMP3D): the matrix-free Newton-Krylov machinery the implicit
// compressible arm runs on. It lives in `cf3d` because it knows nothing about
// fluids: a residual callback maps a scaled unknown vector x to f(x) in the
// same scaled units, and a diagonal approximation supplies the Jacobi
// preconditioner. The caller owns the discretisation, the EOS and the physical
// state; this kernel owns only the nonlinear solve.
//
// What "implicit" means here, stated so no reader can mistake the claim:
//   * backward Euler in time: R(U^{n+1}) = U^{n+1} - U^n - dt L(U^{n+1}) = 0,
//     where L is the SAME conservative flux operator the explicit arms call.
//     The fixed point is therefore the implicit equation (not a dual-time
//     pseudo-step that merely relaxes with a CFL bound re-appearing inside);
//   * Newton linearisation with a finite-difference Jacobian-vector product
//     (central difference of the residual at the current iterate), solved by
//     restarted GMRES with modified Gram-Schmidt and Givens rotations, left
//     preconditioned by the supplied diagonal;
//   * a backtracking line search on the scaled residual norm: a Newton step is
//     accepted only when it reduces ||f|| (or reaches the tolerance), so a
//     positive state rejected by the caller's residual (non-physical density,
//     pressure or a real-gas root that failed) is never committed.
// The caller's residual must be deterministic: GMRES differentiates it, and a
// residual that changes between identical arguments would make the Jacobian a
// random matrix.

#include <functional>
#include <string>
#include <vector>

#include "cf/common/Labels.h"

namespace cf::implicit
{

struct Controls
{
    scalar newtonTol = 1e-10;   // ||f||_2 target, f already dimensionless
    int maxNewton = 25;         // accepted Newton updates allowed
    scalar gmresTol = 1e-10;    // linear residual target, relative to rhs
    int gmresRestart = 40;      // Krylov vectors kept before a restart
    int gmresMax = 800;         // total GMRES iterations per Newton step
    int lineSearchMax = 10;     // backtracking halvings before giving up
};

struct Report
{
    int newtonIters = 0;        // accepted Newton updates
    int gmresIters = 0;         // total GMRES iterations over the step
    scalar initialResidual = 0; // ||f(x0)||_2
    scalar finalResidual = 0;   // ||f(xFinal)||_2
    bool converged = false;
    std::string failure;        // empty when converged
};

/// x -> f(x): both in the caller's scaled units; return false when the trial
/// state is not a state the model can price (the line search then backtracks).
using ResidualFn = std::function<bool(const std::vector<scalar>&, std::vector<scalar>&)>;

/// x -> positive diagonal approximation of df/dx at x (left preconditioner).
using PrecondFn = std::function<bool(const std::vector<scalar>&, std::vector<scalar>&)>;

/// 5.488 (IMPPC): a stronger, non-diagonal preconditioner is a pair of
/// callbacks. `setup(x)` is called once per Newton iteration and may build an
/// approximate Jacobian at the iterate; `apply(r, z)` is called many times
/// inside GMRES and must return z = M^-1 r for the left preconditioner M.
using PrecondSetupFn = std::function<bool(const std::vector<scalar>&)>;
using PrecondApplyFn = std::function<bool(const std::vector<scalar>&,
                                          std::vector<scalar>&)>;

/// Solve f(x) = 0 starting from the caller's initial guess in `x`; returns the
/// final iterate in `x` (the caller decides whether to commit it).
Report solve(const Controls& controls, const ResidualFn& residual,
             const PrecondFn& precond, std::vector<scalar>& x);

/// 5.488 (IMPPC): the same Newton-Krylov driver with a general left
/// preconditioner (setup once per Newton step, apply inside GMRES). The
/// diagonal overload above is untouched, so every existing implicit deck
/// stays bit-for-bit identical; callers opt into this overload explicitly.
Report solve(const Controls& controls, const ResidualFn& residual,
             const PrecondSetupFn& setup, const PrecondApplyFn& apply,
             std::vector<scalar>& x);

} // namespace cf::implicit
