#pragma once

#include <vector>

#include "cf/common/Matrix.h"
#include "cf/common/Vector.h"

namespace cf
{

/// 5.648 (P1-15): geometric multigrid V-cycle preconditioner for fvMatrix.
/// Cells are coarsened by 2x2x2 blocks in index space derived from the cell
/// centres of a structured/rectilinear mesh (unique x/y/z ranks must cover
/// every cell exactly once). The coarse operator is the Galerkin product
/// P^T A P with piecewise-constant prolongation, so the preconditioner is
/// SPD whenever A is symmetric. Pre/post smoothing is two symmetric
/// Gauss-Seidel sweeps; the coarsest level (<= 8 nodes) is solved by dense
/// Gaussian elimination. No dependencies beyond cf_common.
class GeometricMGPreconditioner : public Preconditioner
{
public:
    GeometricMGPreconditioner(const SparseMatrix& A,
                              const std::vector<Vector>& cellCentres);

    void apply(const std::vector<double>& r, std::vector<double>& z) const override;

    bool structured() const { return structured_; }
    int levels() const { return static_cast<int>(levels_.size()); }
    int coarsestSize() const { return levels_.empty() ? 0 : levels_.back().n; }

private:
    struct Level
    {
        int n = 0;
        SparseMatrix A;
        std::vector<int> agg;      // fine -> coarse (empty at coarsest)
        int coarseN = 0;
    };

    bool structured_ = false;
    std::vector<Level> levels_;

    static void smooth(const Level& lv, const std::vector<double>& b,
                       std::vector<double>& x, int sweeps, bool reverse);
    static void denseSolve(const Level& lv, const std::vector<double>& b,
                           std::vector<double>& x);
    void vcycle(int lv, const std::vector<double>& b,
                std::vector<double>& x) const;
};

} // namespace cf
