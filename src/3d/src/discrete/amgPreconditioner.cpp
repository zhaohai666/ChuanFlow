#include "cf/fvm/AmgPreconditioner.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/fvm/AmgKernel.h"

namespace cf
{

AmgPreconditioner::AmgPreconditioner(const SparseMatrix& A)
    : AmgPreconditioner(A, Options{})
{
}

AmgPreconditioner::AmgPreconditioner(const SparseMatrix& A, const Options& opt)
    : opt_(opt)
{
    if (!(opt_.strengthTheta > 0 && opt_.strengthTheta <= 1))
        cfFatal("amg: strengthTheta must be in (0, 1]");
    if (opt_.coarseSize < 1) cfFatal("amg: coarseSize must be positive");

    levels_.emplace_back();
    levels_[0].A = A;
    levels_[0].invD = amg::csrInvDiag(A);

    for (int l = 0; l < opt_.maxLevels; ++l)
    {
        const std::size_t li = static_cast<std::size_t>(l);
        const label n = levels_[li].A.size();
        if (n <= opt_.coarseSize)
        {
            // dense Cholesky with a pivot floor: an all-Neumann pressure
            // operator is singular (constant nullspace, preserved by P),
            // and the floor keeps the coarse preconditioner SPD.
            levels_[li].chol = amg::denseCholesky(levels_[li].A);
            levels_[li].coarseMode = 1;
            break;
        }

        label nc = 0;
        std::vector<label> agg = amg::aggregate(
            amg::strongGraph(levels_[li].A, opt_.strengthTheta), n, nc);
        if (nc >= n || nc > (9 * n) / 10)
        {
            // coarsening stalled: stop recursing and solve this level with
            // extra symmetric sweeps (still an SPD preconditioner).
            levels_[li].coarseMode = 2;
            break;
        }
        levels_[li].agg = std::move(agg);
        levels_[li].nCoarse = nc;
        levels_.emplace_back();
        levels_[li + 1].A = amg::galerkin(levels_[li].A, levels_[li].agg, nc);
        levels_[li + 1].invD = amg::csrInvDiag(levels_[li + 1].A);
    }

    // depth cap reached without a direct/stalled coarsest level
    if (levels_.back().coarseMode == 0) levels_.back().coarseMode = 2;
}

bool AmgPreconditioner::refreshValues(const SparseMatrix& A)
{
    if (levels_.empty()) return false;
    if (A.rowStart() != levels_[0].A.rowStart()
        || A.cols() != levels_[0].A.cols())
        return false;
    levels_[0].A = A;
    levels_[0].invD = amg::csrInvDiag(A);
    for (std::size_t l = 0; l < levels_.size(); ++l)
    {
        Level& L = levels_[l];
        if (L.coarseMode == 1)
        {
            L.chol = amg::denseCholesky(L.A);
            break;
        }
        if (L.coarseMode == 2) break;
        if (l + 1 >= levels_.size()) return false;
        levels_[l + 1].A = amg::galerkin(L.A, L.agg, L.nCoarse);
        levels_[l + 1].invD = amg::csrInvDiag(levels_[l + 1].A);
    }
    return true;
}

label AmgPreconditioner::coarsestSize() const
{
    return levels_.back().A.size();
}

void AmgPreconditioner::sgs(std::size_t level, const std::vector<double>& r,
                            std::vector<double>& x) const
{
    const Level& L = levels_[level];
    amg::gsSweep(L.A, L.invD, r, x, true);
    amg::gsSweep(L.A, L.invD, r, x, false);
}

void AmgPreconditioner::directSolve(const Level& L, const std::vector<double>& r,
                                    std::vector<double>& x) const
{
    amg::denseSolve(L.chol, L.A.size(), r, x);
}

void AmgPreconditioner::vcycle(std::size_t level, const std::vector<double>& r,
                               std::vector<double>& x) const
{
    const Level& L = levels_[level];
    if (L.coarseMode == 1)
    {
        directSolve(L, r, x);
        return;
    }
    if (L.coarseMode == 2)
    {
        for (int s = 0; s < opt_.coarseSweeps; ++s) sgs(level, r, x);
        return;
    }

    for (int s = 0; s < opt_.preSweeps; ++s) sgs(level, r, x);

    // residual and restriction r_c = P^T (r - A x)
    const label n = L.A.size();
    std::vector<double> ax;
    L.A.product(x, ax);
    std::vector<double> rc(static_cast<std::size_t>(L.nCoarse), 0.0);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        rc[static_cast<std::size_t>(L.agg[u])] += r[u] - ax[u];
    }

    std::vector<double> xc(static_cast<std::size_t>(L.nCoarse), 0.0);
    vcycle(level + 1, rc, xc);

    // prolongation x += P x_c
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        x[u] += xc[static_cast<std::size_t>(L.agg[u])];
    }

    for (int s = 0; s < opt_.postSweeps; ++s) sgs(level, r, x);
}

void AmgPreconditioner::apply(const std::vector<double>& r, std::vector<double>& z) const
{
    z.assign(static_cast<std::size_t>(levels_[0].A.size()), 0.0);
    if (z.empty()) return;
    vcycle(0, r, z);
}

} // namespace cf
