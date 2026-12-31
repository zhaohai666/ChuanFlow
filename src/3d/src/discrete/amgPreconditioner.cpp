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
    // FL2 (parked wip-amg, merged): record the diagonal slot once; a refresh
    // re-derives the smoother diagonal with one read per row instead of a row
    // scan.
    levels_[0].diagSlot = amg::csrDiagSlot(A);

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
        levels_[li + 1].diagSlot = amg::csrDiagSlot(levels_[li + 1].A);
        // FL2: remember where every fine entry lands in the level just built,
        // so a later refresh can re-form the block sums without re-aggregating
        // and without another sort.
        buildFold(li);
        // FL2: size the scratch of this level once; every V-cycle reuses it.
        levels_[li].ax.resize(static_cast<std::size_t>(n));
        levels_[li].rc.resize(static_cast<std::size_t>(nc));
        levels_[li].xc.resize(static_cast<std::size_t>(nc));
    }

    // depth cap reached without a direct/stalled coarsest level
    if (levels_.back().coarseMode == 0) levels_.back().coarseMode = 2;
}

// FL2 (parked wip-amg, merged): the diagonal inverse re-read from the
// recorded diagonal slots -- one indexed read per row instead of a scan.
void AmgPreconditioner::refreshInvDiag(Level& L)
{
    const label n = L.A.size();
    const auto& vs = L.A.vals();
    auto& invD = L.invD;
    invD.assign(static_cast<std::size_t>(n), 1.0);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const label k = u < L.diagSlot.size() ? L.diagSlot[u] : -1;
        if (k >= 0)
        {
            const double d = vs[static_cast<std::size_t>(k)];
            invD[u] = (std::abs(d) > 1e-300) ? 1.0 / d : 1.0;
        }
    }
}

void AmgPreconditioner::buildFold(std::size_t level)
{
    levels_[level].fold = amg::csrFold(levels_[level].A, levels_[level].agg,
                                       levels_[level + 1].A);
}

bool AmgPreconditioner::refreshValues(const SparseMatrix& A)
{
    // Pattern identity is the whole safety argument: nothing below re-derives
    // structure, so a refreshed level still describes exactly the same set of
    // faces. Anything other than identical size/rowStart/cols refuses.
    if (levels_.empty()) return false;
    if (A.size() != levels_[0].A.size()
        || A.rowStart() != levels_[0].A.rowStart()
        || A.cols() != levels_[0].A.cols())
        return false;

    // FL2: the finest level's values move in place; every coarser level is
    // re-formed by scattering the parent's values through the recorded fold
    // map. The accumulation order over the fine entries is the same
    // row-major order a fresh galerkin build merges in, so the refreshed
    // coarse values are the rebuild's bit for bit.
    levels_[0].A.valuesMut() = A.vals();
    refreshInvDiag(levels_[0]);
    for (std::size_t l = 0; l + 1 < levels_.size(); ++l)
    {
        Level& L = levels_[l];
        if (L.coarseMode != 0) break; // stall/dense levels are the back only
        if (L.fold.size() != L.A.vals().size()) return false;
        Level& C = levels_[l + 1];
        auto& cv = C.A.valuesMut();
        std::fill(cv.begin(), cv.end(), 0.0);
        const auto& fv = L.A.vals();
        for (std::size_t k = 0; k < fv.size(); ++k)
        {
            const label t = L.fold[k];
            if (t < 0) return false; // fold does not cover the pattern: refuse
            cv[static_cast<std::size_t>(t)] += fv[k];
        }
        refreshInvDiag(C);
    }
    // The coarsest level's own factor follows its refreshed matrix (mode 2
    // stalls need no factor; their smoother diagonal is already refreshed).
    if (levels_.back().coarseMode == 1)
        levels_.back().chol = amg::denseCholesky(levels_.back().A);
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

    // residual and restriction r_c = P^T (r - A x). FL2: the three work vectors
    // are per-level members now, refilled in place; every expression and its
    // evaluation order is the one this function had before (product() zeroes
    // its own output, the restriction and the prolongation run over the same
    // loops), so the arm that never refreshes is bit-identical to 5.418.
    const label n = L.A.size();
    L.A.product(x, L.ax);
    std::fill(L.rc.begin(), L.rc.end(), 0.0);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        L.rc[static_cast<std::size_t>(L.agg[u])] += r[u] - L.ax[u];
    }

    std::fill(L.xc.begin(), L.xc.end(), 0.0);
    vcycle(level + 1, L.rc, L.xc);

    // prolongation x += P x_c
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        x[u] += L.xc[static_cast<std::size_t>(L.agg[u])];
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
