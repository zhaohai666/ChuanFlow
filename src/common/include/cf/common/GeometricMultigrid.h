#pragma once

#include <vector>

#include "cf/common/Matrix.h"

namespace cf
{

/// 5.593 (GEOMG, P1-15 geometric multigrid): vertex-centred V-cycle for the
/// 2D 5-point Poisson operator on an m x m interior grid (m = 2^k - 1) with
/// homogeneous Dirichlet boundaries:
///     (A u)_ij = 4 u_ij - u_{i-1,j} - u_{i+1,j} - u_{i,j-1} - u_{i,j+1}
/// Pre/post smoothing is two damped-Jacobi sweeps (omega = 2/3), residual is
/// transferred to the coarse grid by full weighting, the coarse-grid correction
/// is prolonged bilinearly and summed into the fine solution; the coarsest
/// grid (m <= 3) is solved directly. Grids are halved until m <= 3.
struct GeometricMultigridReport
{
    int m = 0;
    int levels = 0;
    int iterations = 0;
    double initialResidual = 0;
    double finalResidual = 0;
    double lastReduction = 0;
    bool converged = false;
    std::vector<double> cycleResiduals;
};

class GeometricMultigrid
{
public:
    /// Solve A u = rhs on an m x m interior grid. `rhs` is the right-hand side
    /// of A u = rhs (i.e. already multiplied by h^2 for -Laplacian u = f).
    /// `u0` is the initial guess (zero if empty). Converges when
    /// ||rhs - A u||_inf <= tol * max(1, ||rhs||_inf).
    GeometricMultigridReport solve(int m, const std::vector<double>& rhs,
                                   std::vector<double>& u,
                                   double tol = 1e-8, int maxIter = 100) const;

    /// Residual inf-norm of A u - rhs on the m x m interior grid.
    static double residualInf(int m, const std::vector<double>& u,
                              const std::vector<double>& rhs);

private:
    struct Level
    {
        int m = 0;
        std::vector<double> u;
        std::vector<double> f;
        std::vector<double> r;
    };
    static void applyA(int m, const std::vector<double>& x,
                       std::vector<double>& y);
    void smooth(Level& lv, int sweeps) const;
    void computeResidual(Level& lv) const;
    void restrictResidual(const Level& fine, Level& coarse) const;
    void prolongAdd(const Level& coarse, Level& fine) const;
    void vcycle(std::vector<Level>& levels, int idx) const;
};

} // namespace cf
