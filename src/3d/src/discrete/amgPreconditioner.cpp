#include "cf/fvm/AmgPreconditioner.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

/// Inverse diagonal read straight from the CSR (no SparseMatrix::diagonal()
/// re-walk per level); a zero/absent diagonal falls back to 1 like solveCG.
std::vector<double> csrInvDiag(const SparseMatrix& A)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    std::vector<double> invD(static_cast<std::size_t>(n), 1.0);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            if (cs[ku] == i)
            {
                const double d = vs[ku];
                invD[u] = (std::abs(d) > 1e-300) ? 1.0 / d : 1.0;
                break;
            }
        }
    }
    return invD;
}

/// Classical strength of connection on the negative off-diagonals,
/// symmetrised (i and j are candidates for one aggregate when either
/// strongly depends on the other). Rows without negative off-diagonals
/// (isolated / pure-Dirichlet rows) carry no strong links.
std::vector<std::vector<label>> strongGraph(const SparseMatrix& A, double theta)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    std::vector<std::vector<label>> strong(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        double maxNeg = 0;
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            if (cs[ku] != i && vs[ku] < 0) maxNeg = std::max(maxNeg, -vs[ku]);
        }
        if (maxNeg <= 0) continue;
        const double thresh = theta * maxNeg;
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            const label j = cs[ku];
            if (j != i && vs[ku] < 0 && -vs[ku] >= thresh)
            {
                strong[u].push_back(j);
                strong[static_cast<std::size_t>(j)].push_back(i);
            }
        }
    }
    for (auto& adj : strong)
    {
        std::sort(adj.begin(), adj.end());
        adj.erase(std::unique(adj.begin(), adj.end()), adj.end());
    }
    return strong;
}

/// Greedy two-pass aggregation. Pass 1: an unaggregated node whose strong
/// neighbours are ALL unaggregated seeds a new aggregate with them. Pass 2:
/// every leftover joins the aggregate of its first aggregated strong
/// neighbour, or becomes a singleton. Returns the fine->coarse map; nAgg
/// receives the aggregate count.
std::vector<label> aggregate(const std::vector<std::vector<label>>& strong,
                             label n, label& nAgg)
{
    std::vector<label> agg(static_cast<std::size_t>(n), -1);
    label g = 0;
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        if (agg[u] != -1) continue;
        bool free = true;
        for (const label j : strong[u])
        {
            if (agg[static_cast<std::size_t>(j)] != -1) { free = false; break; }
        }
        if (!free) continue;
        agg[u] = g;
        for (const label j : strong[u])
        {
            const std::size_t ju = static_cast<std::size_t>(j);
            if (agg[ju] == -1) agg[ju] = g;
        }
        ++g;
    }
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        if (agg[u] != -1) continue;
        label target = -1;
        for (const label j : strong[u])
        {
            const label a = agg[static_cast<std::size_t>(j)];
            if (a != -1) { target = a; break; }
        }
        agg[u] = (target != -1) ? target : g++;
    }
    nAgg = g;
    return agg;
}

/// Galerkin coarse operator A_c = P^T A P for piecewise-constant P: every
/// fine entry (i, j, v) lands in block (agg(i), agg(j)); the CSR builder
/// merges the duplicates, which is exactly the block sum.
SparseMatrix galerkin(const SparseMatrix& A, const std::vector<label>& agg, label nc)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    SparseMatrix::Builder b(nc);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const label ai = agg[u];
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            b.add(ai, agg[static_cast<std::size_t>(cs[ku])], vs[ku]);
        }
    }
    return b.finish();
}

/// One Gauss-Seidel sweep over the CSR in the given direction, updating in
/// place (the diagonal entry is part of the row sum, so the update is
/// x[i] += (r[i] - sum_j a_ij x[j]) / a_ii with the freshest x).
void gsSweep(const SparseMatrix& A, const std::vector<double>& invD,
             const std::vector<double>& r, std::vector<double>& x, bool forward)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (label ii = 0; ii < n; ++ii)
    {
        const label i = forward ? ii : n - 1 - ii;
        const std::size_t u = static_cast<std::size_t>(i);
        double s = 0;
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            s += vs[ku] * x[static_cast<std::size_t>(cs[ku])];
        }
        x[u] += (r[u] - s) * invD[u];
    }
}

/// Dense lower-triangular Cholesky factor of a small CSR matrix with the
/// pivot floor (see the constructor comment). Shared by construction and the
/// 5.684 pattern-reuse refresh.
std::vector<double> denseCholesky(const SparseMatrix& A)
{
    const label n = A.size();
    const std::size_t nn = static_cast<std::size_t>(n);
    std::vector<double> dense(nn * nn, 0.0);
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    double maxDiag = 0;
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            dense[u * nn + static_cast<std::size_t>(cs[ku])] += vs[ku];
        }
        maxDiag = std::max(maxDiag, dense[u * nn + u]);
    }
    const double floor = 1e-13 * std::max(maxDiag, 1e-300);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t ui = static_cast<std::size_t>(i);
        for (label j = 0; j <= i; ++j)
        {
            const std::size_t uj = static_cast<std::size_t>(j);
            double s = dense[ui * nn + uj];
            for (label k = 0; k < j; ++k)
            {
                const std::size_t uk = static_cast<std::size_t>(k);
                s -= dense[ui * nn + uk] * dense[uj * nn + uk];
            }
            if (i == j) dense[ui * nn + ui] = std::sqrt(std::max(s, floor));
            else dense[ui * nn + uj] = s / dense[uj * nn + uj];
        }
    }
    return dense;
}

} // namespace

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
    levels_[0].invD = csrInvDiag(A);

    for (int l = 0; l < opt_.maxLevels; ++l)
    {
        const std::size_t li = static_cast<std::size_t>(l);
        const label n = levels_[li].A.size();
        if (n <= opt_.coarseSize)
        {
            // dense Cholesky with a pivot floor: an all-Neumann pressure
            // operator is singular (constant nullspace, preserved by P),
            // and the floor keeps the coarse preconditioner SPD.
            levels_[li].chol = denseCholesky(levels_[li].A);
            levels_[li].coarseMode = 1;
            break;
        }

        label nc = 0;
        std::vector<label> agg = aggregate(strongGraph(levels_[li].A, opt_.strengthTheta), n, nc);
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
        levels_[li + 1].A = galerkin(levels_[li].A, levels_[li].agg, nc);
        levels_[li + 1].invD = csrInvDiag(levels_[li + 1].A);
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
    levels_[0].invD = csrInvDiag(A);
    for (std::size_t l = 0; l < levels_.size(); ++l)
    {
        Level& L = levels_[l];
        if (L.coarseMode == 1)
        {
            L.chol = denseCholesky(L.A);
            break;
        }
        if (L.coarseMode == 2) break;
        if (l + 1 >= levels_.size()) return false;
        levels_[l + 1].A = galerkin(L.A, L.agg, L.nCoarse);
        levels_[l + 1].invD = csrInvDiag(levels_[l + 1].A);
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
    gsSweep(L.A, L.invD, r, x, true);
    gsSweep(L.A, L.invD, r, x, false);
}

void AmgPreconditioner::directSolve(const Level& L, const std::vector<double>& r,
                                    std::vector<double>& x) const
{
    const label n = L.A.size();
    const std::size_t nn = static_cast<std::size_t>(n);
    // forward substitution L y = r (in x), then L^T x = y
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        double s = r[u];
        for (label j = 0; j < i; ++j)
        {
            s -= L.chol[u * nn + static_cast<std::size_t>(j)] * x[static_cast<std::size_t>(j)];
        }
        x[u] = s / L.chol[u * nn + u];
    }
    for (label ii = 0; ii < n; ++ii)
    {
        const label i = n - 1 - ii;
        const std::size_t u = static_cast<std::size_t>(i);
        double s = x[u];
        for (label j = i + 1; j < n; ++j)
        {
            const std::size_t uj = static_cast<std::size_t>(j);
            s -= L.chol[uj * nn + u] * x[uj];
        }
        x[u] = s / L.chol[u * nn + u];
    }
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