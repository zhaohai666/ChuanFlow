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

/// FL2: the CSR position of each row's diagonal entry, or -1. Recording it once
/// turns the per-refresh diagonal walk from a scan of the row into one read.
std::vector<label> csrDiagSlot(const SparseMatrix& A)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    std::vector<label> slot(static_cast<std::size_t>(n), -1);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            if (cs[static_cast<std::size_t>(k)] == i)
            {
                slot[u] = k;
                break;
            }
        }
    }
    return slot;
}

/// FL2: fold[k] = the position in the coarse matrix's value array that the fine
/// entry k (of a row in aggregate `agg`) contributes to. The coarse rows are
/// sorted by column, so the coarse column agg(j) is found by binary search.
std::vector<label> csrFold(const SparseMatrix& A, const std::vector<label>& agg,
                           const SparseMatrix& Ac)
{
    const label n = A.size();
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& crs = Ac.rowStart();
    const auto& ccs = Ac.cols();
    std::vector<label> fold(A.vals().size(), -1);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        const label ai = agg[u];
        const std::size_t au = static_cast<std::size_t>(ai);
        const label c0 = crs[au], c1 = crs[au + 1];
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const label aj = agg[static_cast<std::size_t>(cs[static_cast<std::size_t>(k)])];
            // std::lower_bound over the coarse row's column range.
            label lo = c0, hi = c1;
            while (lo < hi)
            {
                const label mid = lo + (hi - lo) / 2;
                if (ccs[static_cast<std::size_t>(mid)] < aj) lo = mid + 1;
                else hi = mid;
            }
            if (lo < c1 && ccs[static_cast<std::size_t>(lo)] == aj)
                fold[static_cast<std::size_t>(k)] = lo;
        }
    }
    return fold;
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
    levels_[0].diagSlot = csrDiagSlot(A);

    for (int l = 0; l < opt_.maxLevels; ++l)
    {
        const std::size_t li = static_cast<std::size_t>(l);
        const label n = levels_[li].A.size();
        if (n <= opt_.coarseSize)
        {
            // dense Cholesky with a pivot floor: an all-Neumann pressure
            // operator is singular (constant nullspace, preserved by P),
            // and the floor keeps the coarse preconditioner SPD.
            levels_[li].coarseMode = 1;
            buildCoarsestFactor(levels_[li]);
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
        levels_[li + 1].diagSlot = csrDiagSlot(levels_[li + 1].A);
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

void AmgPreconditioner::buildCoarsestFactor(Level& L)
{
    const label n = L.A.size();
    const std::size_t nn = static_cast<std::size_t>(n);
    std::vector<double>& dense = L.chol;
    dense.assign(nn * nn, 0.0);
    const auto& rs = L.A.rowStart();
    const auto& cs = L.A.cols();
    const auto& vs = L.A.vals();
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
}

void AmgPreconditioner::buildFold(std::size_t level)
{
    levels_[level].fold = csrFold(levels_[level].A, levels_[level].agg,
                                  levels_[level + 1].A);
}

bool AmgPreconditioner::refresh(const SparseMatrix& A)
{
    // Pattern identity is the whole safety argument: nothing below re-derives
    // structure, so a refreshed level still describes exactly the same set of
    // faces. Anything other than identical rowStart/cols/size refuses.
    if (A.size() != levels_[0].A.size()) return false;
    if (A.rowStart() != levels_[0].A.rowStart()) return false;
    if (A.cols() != levels_[0].A.cols()) return false;
    if (A.vals().size() != levels_[0].A.vals().size()) return false;

    levels_[0].A.valuesMut() = A.vals();
    refreshInvDiag(levels_[0]);
    for (std::size_t l = 0; l + 1 < levels_.size(); ++l)
    {
        Level& L = levels_[l];
        if (L.coarseMode != 0 || L.fold.size() != L.A.vals().size()) return false;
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
    if (levels_.back().coarseMode == 1) buildCoarsestFactor(levels_.back());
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