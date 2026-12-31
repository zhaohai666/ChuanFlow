#pragma once

// Shared, MPI-free aggregation-AMG kernels used by the serial preconditioner
// (cf/fvm/AmgPreconditioner.h) and the distributed global-coarse AMG in the MPI
// apps (5.715). Keeping one implementation guarantees that the distributed
// hierarchy's strength-of-connection, aggregation, Galerkin coarse operator and
// dense Cholesky are the same arithmetic as the serial one.

#include <algorithm>
#include <cmath>
#include <vector>

#include "cf/common/Matrix.h"

namespace cf
{
namespace amg
{

/// Inverse diagonal read straight from the CSR (no SparseMatrix::diagonal()
/// re-walk per level); a zero/absent diagonal falls back to 1 like solveCG.
inline std::vector<double> csrInvDiag(const SparseMatrix& A)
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

/// FL2 (parked wip-amg, merged): the CSR position of each row's diagonal
/// entry, or -1. Recording it once turns the per-refresh diagonal walk from a
/// scan of the row into one read.
inline std::vector<label> csrDiagSlot(const SparseMatrix& A)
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

/// FL2 (parked wip-amg, merged): fold[k] = the position in the coarse matrix's
/// value array that the fine entry k (of a row in aggregate `agg`) contributes
/// to. The coarse rows are sorted by column, so the coarse column agg(j) is
/// found by binary search. A refresh scatters new values through this map
/// instead of re-running the Galerkin build: the accumulation order over the
/// fine entries is the same row-major order the builder merges in, so the
/// refreshed coarse values are the fresh build's bit for bit.
inline std::vector<label> csrFold(const SparseMatrix& A,
                                  const std::vector<label>& agg,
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
            const label aj =
                agg[static_cast<std::size_t>(cs[static_cast<std::size_t>(k)])];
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
inline std::vector<std::vector<label>> strongGraph(const SparseMatrix& A, double theta)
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
inline std::vector<label> aggregate(const std::vector<std::vector<label>>& strong,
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
inline SparseMatrix galerkin(const SparseMatrix& A, const std::vector<label>& agg, label nc)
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

/// Rebuild a SparseMatrix from raw CSR arrays (used when a distributed
/// hierarchy is broadcast rank 0 -> all ranks).
inline SparseMatrix fromCSR(const std::vector<label>& rowStart,
                            const std::vector<label>& cols,
                            const std::vector<double>& vals)
{
    SparseMatrix::Builder b(static_cast<label>(rowStart.size()) - 1);
    for (std::size_t i = 0; i + 1 < rowStart.size(); ++i)
        for (label k = rowStart[i]; k < rowStart[i + 1]; ++k)
            b.add(static_cast<label>(i), cols[static_cast<std::size_t>(k)],
                  vals[static_cast<std::size_t>(k)]);
    return b.finish();
}

/// One Gauss-Seidel sweep over rows [from, to) in the given direction,
/// updating in place (the diagonal entry is part of the row sum, so the update
/// is x[i] += (r[i] - sum_j a_ij x[j]) / a_ii with the freshest x).
inline void gsSweepRange(const SparseMatrix& A, const std::vector<double>& invD,
                         const std::vector<double>& r, std::vector<double>& x,
                         label from, label to, bool forward)
{
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (label ii = from; ii < to; ++ii)
    {
        const label i = forward ? ii : (to - 1 - (ii - from));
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

/// One Gauss-Seidel sweep over the whole CSR in the given direction.
inline void gsSweep(const SparseMatrix& A, const std::vector<double>& invD,
                    const std::vector<double>& r, std::vector<double>& x, bool forward)
{
    gsSweepRange(A, invD, r, x, 0, A.size(), forward);
}

/// Dense lower-triangular Cholesky factor of a small CSR matrix with the
/// pivot floor so an all-Neumann (singular) pressure operator still yields an
/// SPD coarse solve.
inline std::vector<double> denseCholesky(const SparseMatrix& A)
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

/// x = L^-T L^-1 r for the Cholesky factor above.
inline void denseSolve(const std::vector<double>& chol, label n,
                       const std::vector<double>& r, std::vector<double>& x)
{
    const std::size_t nn = static_cast<std::size_t>(n);
    x.assign(static_cast<std::size_t>(n), 0.0);
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        double s = r[u];
        for (label j = 0; j < i; ++j)
            s -= chol[u * nn + static_cast<std::size_t>(j)] * x[static_cast<std::size_t>(j)];
        x[u] = s / chol[u * nn + u];
    }
    for (label ii = 0; ii < n; ++ii)
    {
        const label i = n - 1 - ii;
        const std::size_t u = static_cast<std::size_t>(i);
        double s = x[u];
        for (label j = i + 1; j < n; ++j)
        {
            const std::size_t uj = static_cast<std::size_t>(j);
            s -= chol[uj * nn + u] * x[uj];
        }
        x[u] = s / chol[u * nn + u];
    }
}

} // namespace amg
} // namespace cf
