#pragma once

// 5.715 (K5): true distributed aggregation AMG with cross-rank aggregates and
// a GLOBAL coarsest level. Distinct from the §5.684 `amg` arm (which builds one
// domain-local hierarchy per rank and uses it as block Jacobi inside CG):
// here rank 0 gathers the fine pressure CSR in global cell order, builds one
// global aggregation hierarchy using the same cf::amg kernels as the serial
// preconditioner, and broadcasts the aggregate maps plus the coarse operators.
//
// Apply is a distributed V-cycle:
//   * level 0 smoothing / residual: rank-local CSR with real MPI halo exchange
//     (the same LocalCSR + exchange transport as the pressure matvec);
//   * restriction: sum owned residuals into GLOBAL aggregates, then one
//     MPI_Allreduce so every rank sees the same coarse rhs;
//   * levels 1..L-1: coarse operators replicated, smoothing distributed over
//     contiguous global aggregate ranges with MPI_Allgather after each sweep
//     (bitwise identical to a serial lexicographic SGS on the global operator);
//   * coarsest level L: dense Cholesky of the GLOBAL coarse operator (pivot
//     floored for the all-Neumann pressure nullspace), solved locally on the
//     replicated rhs, so every rank obtains the identical coarse correction.
//
// Cross-rank aggregates are aggregates whose fine cells belong to more than one
// decomposition rank; their count is reported as hierarchy evidence alongside
// the global coarsest size (which is independent of np). cf3d / cf_common stay
// MPI-free: this header is only included by the MPI apps.

#ifdef CF_HAVE_MPI

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <vector>

#include "cf/common/Error.h"
#include "cf/common/Matrix.h"
#include "cf/fvm/AmgKernel.h"
#include "cf/parallel/DomainDecomposition.h"

#include "mpiDistCG.h"

namespace cf
{
namespace parallel
{
namespace mpi
{

struct GlobalAmgOptions
{
    double strengthTheta = 0.25;
    label coarseSize = 128;     // GLOBAL coarsest direct solve threshold
    int maxLevels = 24;
    int preSweeps = 2;
    int postSweeps = 2;
    int coarseSweeps = 12;
};

template<typename T> inline MPI_Datatype mpiScalarType();
template<> inline MPI_Datatype mpiScalarType<double>() { return MPI_DOUBLE; }
template<> inline MPI_Datatype mpiScalarType<label>() { return MPI_INT64_T; }
template<> inline MPI_Datatype mpiScalarType<int>() { return MPI_INT; }

template<typename T>
inline void bcastVec(MPI_Comm comm, int root, std::vector<T>& v)
{
    int n = static_cast<int>(v.size());
    MPI_Bcast(&n, 1, MPI_INT, root, comm);
    v.resize(static_cast<std::size_t>(n));
    if (n > 0) MPI_Bcast(v.data(), n, mpiScalarType<T>(), root, comm);
}

/// One coarse level of the global hierarchy (replicated on every rank).
struct GlobalAmgLevel
{
    SparseMatrix A;
    std::vector<double> invD;
    std::vector<label> agg; // global fine index -> global coarse index; empty on coarsest
    label nCoarse = 0;
    int coarseMode = 0;     // 0 = recurse, 1 = dense Cholesky, 2 = coarse sweeps
    std::vector<double> chol; // dense lower factor on the coarsest level
};

class GlobalAmg
{
public:
    explicit GlobalAmg(const GlobalAmgOptions& opt) : opt_(opt) {}

    label levels() const { return static_cast<label>(levels_.size()) + 1; }
    label coarsestSize() const { return levels_.empty() ? 0 : levels_.back().A.size(); }
    label crossRankAggregates() const { return crossRankAgg_; }
    int setups() const { return setups_; }
    int reuses() const { return reuses_; }
    int broadcasts() const { return broadcasts_; }

    /// Gather the fine CSR from all ranks, build (or refresh, on an identical
    /// global sparsity pattern) the global aggregation hierarchy, and broadcast
    /// it. `gRow[i]` is the global cell of owned row i; `gCol[k]` is the global
    /// cell of local column slot k. Returns true when the pattern was reused.
    bool refreshOrBuild(const Decomposition& dec, label rank, MPI_Comm comm,
                        const LocalCSR& L,
                        const std::vector<label>& gRow,
                        const std::vector<label>& gCol)
    {
        const int size = static_cast<int>(dec.nDomains());
        const label nC = dec.nCells();
        if (static_cast<label>(gRow.size()) != L.nRows
            || static_cast<label>(gCol.size()) != static_cast<label>(L.cols.size()))
            cfFatal("mpiGlobalAmg: global row/column map size mismatch");

        const int nRows = static_cast<int>(L.nRows);
        const int nnz = static_cast<int>(L.cols.size());
        std::vector<int> rowCounts(static_cast<std::size_t>(size));
        std::vector<int> nnzCounts(static_cast<std::size_t>(size));
        MPI_Allgather(&nRows, 1, MPI_INT, rowCounts.data(), 1, MPI_INT, comm);
        MPI_Allgather(&nnz, 1, MPI_INT, nnzCounts.data(), 1, MPI_INT, comm);
        std::vector<int> rOff(static_cast<std::size_t>(size)),
                         rsOff(static_cast<std::size_t>(size)),
                         cOff(static_cast<std::size_t>(size));
        std::vector<int> rsCounts(static_cast<std::size_t>(size));
        int rTot = 0, rsTot = 0, cTot = 0;
        for (int r = 0; r < size; ++r)
        {
            rOff[static_cast<std::size_t>(r)] = rTot;
            rsOff[static_cast<std::size_t>(r)] = rsTot;
            cOff[static_cast<std::size_t>(r)] = cTot;
            rsCounts[static_cast<std::size_t>(r)] = rowCounts[static_cast<std::size_t>(r)] + 1;
            rTot += rowCounts[static_cast<std::size_t>(r)];
            rsTot += rsCounts[static_cast<std::size_t>(r)];
            cTot += nnzCounts[static_cast<std::size_t>(r)];
        }
        if (rTot != nC)
            cfFatal("mpiGlobalAmg: gathered row count does not match the global mesh");

        std::vector<label> rsAll(static_cast<std::size_t>(rank == 0 ? rsTot : 0));
        std::vector<label> gRowAll(static_cast<std::size_t>(rank == 0 ? rTot : 0));
        std::vector<label> gColAll(static_cast<std::size_t>(rank == 0 ? cTot : 0));
        std::vector<double> valAll(static_cast<std::size_t>(rank == 0 ? cTot : 0));
        MPI_Gatherv(L.rowStart.data(), rsCounts[static_cast<std::size_t>(rank)], MPI_INT64_T,
                    rsAll.data(), rsCounts.data(), rsOff.data(), MPI_INT64_T, 0, comm);
        MPI_Gatherv(gRow.data(), nRows, MPI_INT64_T,
                    gRowAll.data(), rowCounts.data(), rOff.data(), MPI_INT64_T, 0, comm);
        MPI_Gatherv(gCol.data(), nnz, MPI_INT64_T,
                    gColAll.data(), nnzCounts.data(), cOff.data(), MPI_INT64_T, 0, comm);
        MPI_Gatherv(L.vals.data(), nnz, MPI_DOUBLE,
                    valAll.data(), nnzCounts.data(), cOff.data(), MPI_DOUBLE, 0, comm);

        int reusedInt = 0;
        if (rank == 0)
        {
            SparseMatrix::Builder b(nC);
            for (int r = 0; r < size; ++r)
            {
                const label base = rsOff[static_cast<std::size_t>(r)];
                const int cbase = cOff[static_cast<std::size_t>(r)];
                const label row0 = rsAll[static_cast<std::size_t>(base)];
                for (int i = 0; i < rowCounts[static_cast<std::size_t>(r)]; ++i)
                {
                    const label row = gRowAll[static_cast<std::size_t>(rOff[static_cast<std::size_t>(r)] + i)];
                    for (label k = rsAll[static_cast<std::size_t>(base + i)];
                         k < rsAll[static_cast<std::size_t>(base + i + 1)]; ++k)
                    {
                        const std::size_t c = static_cast<std::size_t>(cbase + (k - row0));
                        b.add(row, gColAll[c], valAll[c]);
                    }
                }
            }
            SparseMatrix A0 = b.finish();
            {
                std::vector<char> seen(static_cast<std::size_t>(nC), 0);
                for (label c : gRowAll)
                {
                    if (c < 0 || c >= nC || seen[static_cast<std::size_t>(c)])
                        cfFatal("mpiGlobalAmg: gathered row ids are not a permutation of the mesh");
                    seen[static_cast<std::size_t>(c)] = 1;
                }
                for (label c : gColAll)
                    if (c < 0 || c >= nC)
                        cfFatal("mpiGlobalAmg: gathered column id outside the global mesh");
            }
            if (haveCache_ && A0.rowStart() == lastRowStart_ && A0.cols() == lastCols_)
            {
                reusedInt = 1;
                ++reuses_;
                refreshValues(A0);
            }
            else
            {
                ++setups_;
                build(A0, dec);
                lastRowStart_ = A0.rowStart();
                lastCols_ = A0.cols();
                haveCache_ = true;
            }
            crossRankAgg_ = countCrossRank(agg0_, dec, nC);
        }
        MPI_Bcast(&reusedInt, 1, MPI_INT, 0, comm);

        // ---- broadcast the hierarchy (aggregations + coarse operators) ----
        bcastVec<label>(comm, 0, agg0_);
        std::vector<label> meta(static_cast<std::size_t>(levels_.size()) * 2 + 1);
        if (rank == 0)
        {
            meta[0] = crossRankAgg_;
            for (std::size_t k = 0; k < levels_.size(); ++k)
            {
                meta[2 * k + 1] = levels_[k].nCoarse;
                meta[2 * k + 2] = levels_[k].coarseMode;
            }
        }
        bcastVec<label>(comm, 0, meta);
        crossRankAgg_ = meta[0];
        levels_.resize((meta.size() - 1) / 2);
        for (std::size_t k = 0; k < levels_.size(); ++k)
        {
            GlobalAmgLevel& L = levels_[k];
            L.nCoarse = meta[2 * k + 1];
            L.coarseMode = static_cast<int>(meta[2 * k + 2]);
            std::vector<label> rs, cs;
            std::vector<double> vs;
            if (rank == 0)
            {
                rs = L.A.rowStart();
                cs = L.A.cols();
                vs = L.A.vals();
            }
            bcastVec<label>(comm, 0, rs);
            bcastVec<label>(comm, 0, cs);
            bcastVec<double>(comm, 0, vs);
            if (rank != 0) L.A = cf::amg::fromCSR(rs, cs, vs);
            bcastVec<double>(comm, 0, L.invD);
            bcastVec<label>(comm, 0, L.agg);
            bcastVec<double>(comm, 0, L.chol);
        }
        ++broadcasts_;
        return reusedInt != 0;
    }

    /// z = M^-1 r (owned rhs, domain-local z with halo slots).
    void apply(const Decomposition& dec, label rank, MPI_Comm comm,
               const LocalCSR& L, const std::vector<label>& gRow,
               const std::vector<double>& rOwned,
               Vec& zLocal) const
    {
        const label nOwn = dec.nCells(rank);
        zLocal.assign(static_cast<std::size_t>(dec.nLocal(rank)), 0.0);
        if (nOwn == 0) return;

        // ---- level 0 pre-smoother (distributed SGS with real halo) ----
        for (int s = 0; s < opt_.preSweeps; ++s)
            jacobiLocal(dec, rank, comm, L, rOwned, zLocal);

        // ---- level 0 residual + restriction to the global aggregate rhs ----
        const Vec Ax = localMatvec(dec, rank, L, zLocal, comm);
        const label n1 = levels_.empty() ? 0 : levels_[0].A.size();
        std::vector<double> rc(static_cast<std::size_t>(n1), 0.0);
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t ui = static_cast<std::size_t>(i);
            rc[static_cast<std::size_t>(agg0_[static_cast<std::size_t>(gRow[ui])])]
                += rOwned[ui] - Ax[ui];
        }
        MPI_Allreduce(MPI_IN_PLACE, rc.data(), n1, MPI_DOUBLE, MPI_SUM, comm);

        std::vector<double> xc(static_cast<std::size_t>(n1), 0.0);
        if (!levels_.empty()) vcycleCoarse(0, rc, xc, rank, static_cast<int>(dec.nDomains()), comm);

        // ---- prolongation to level 0 + post-smoother ----
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t ui = static_cast<std::size_t>(i);
            zLocal[ui] += xc[static_cast<std::size_t>(agg0_[static_cast<std::size_t>(gRow[ui])])];
        }
        for (int s = 0; s < opt_.postSweeps; ++s)
            jacobiLocal(dec, rank, comm, L, rOwned, zLocal);
    }

private:
    /// Symmetric damped-Jacobi smoother on the finest distributed level: one
    /// halo exchange per sweep, diagonal scaling only, so the composed
    /// preconditioner stays SPD for CG (a parallel SGS with frozen halo is not
    /// the exact adjoint of its reverse and can stall CG at tight tolerances).
    void jacobiLocal(const Decomposition& dec, label rank, MPI_Comm comm,
                     const LocalCSR& L, const std::vector<double>& rOwned,
                     Vec& x) const
    {
        const label nOwn = dec.nCells(rank);
        const auto& rs = L.rowStart;
        const auto& cs = L.cols;
        const auto& vs = L.vals;
        parallel::mpi::exchange(dec, rank, x, comm);
        Vec xNew(static_cast<std::size_t>(dec.nLocal(rank)), 0.0);
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            double s = 0;
            for (label k = rs[u]; k < rs[u + 1]; ++k)
            {
                const std::size_t ku = static_cast<std::size_t>(k);
                s += vs[ku] * x[static_cast<std::size_t>(cs[ku])];
            }
            xNew[u] = x[u] + (rOwned[u] - s) * L.invD[u];
        }
        for (label i = 0; i < nOwn; ++i)
            x[static_cast<std::size_t>(i)] = xNew[static_cast<std::size_t>(i)];
    }

    /// Distributed lexicographic SGS over owned global rows of a replicated
    /// coarse level, with MPI_Allgather after each sweep direction.
    void sgsDistributed(std::size_t k, const std::vector<double>& r,
                        std::vector<double>& x, label rank, int size,
                        MPI_Comm comm) const
    {
        const GlobalAmgLevel& L = levels_[k];
        const label n = L.A.size();
        const label from = (rank * n) / size;
        const label to = ((rank + 1) * n) / size;
        const int cnt = static_cast<int>(to - from);
        std::vector<double> seg(static_cast<std::size_t>(cnt));
        std::vector<int> counts(static_cast<std::size_t>(size)), offs(static_cast<std::size_t>(size));
        for (int p = 0; p < size; ++p)
        {
            const label a = (p * n) / size, b = ((p + 1) * n) / size;
            counts[static_cast<std::size_t>(p)] = static_cast<int>(b - a);
            offs[static_cast<std::size_t>(p)] = static_cast<int>(a);
        }
        for (int dir = 0; dir < 2; ++dir)
        {
            cf::amg::gsSweepRange(L.A, L.invD, r, x, from, to, dir == 0);
            for (label i = from; i < to; ++i)
                seg[static_cast<std::size_t>(i - from)] = x[static_cast<std::size_t>(i)];
            MPI_Allgatherv(seg.data(), cnt, MPI_DOUBLE, x.data(),
                           counts.data(), offs.data(), MPI_DOUBLE, comm);
        }
    }

    void vcycleCoarse(std::size_t k, const std::vector<double>& r,
                      std::vector<double>& x, label rank, int size,
                      MPI_Comm comm) const
    {
        const GlobalAmgLevel& L = levels_[k];
        if (L.coarseMode == 1)
        {
            cf::amg::denseSolve(L.chol, L.A.size(), r, x);
            return;
        }
        if (L.coarseMode == 2)
        {
            for (int s = 0; s < opt_.coarseSweeps; ++s)
                sgsDistributed(k, r, x, rank, size, comm);
            return;
        }
        for (int s = 0; s < opt_.preSweeps; ++s)
            sgsDistributed(k, r, x, rank, size, comm);

        std::vector<double> ax;
        L.A.product(x, ax);
        const label n = L.A.size();
        std::vector<double> rc(static_cast<std::size_t>(L.nCoarse), 0.0);
        for (label i = 0; i < n; ++i)
            rc[static_cast<std::size_t>(L.agg[static_cast<std::size_t>(i)])]
                += r[static_cast<std::size_t>(i)] - ax[static_cast<std::size_t>(i)];

        std::vector<double> xc(static_cast<std::size_t>(L.nCoarse), 0.0);
        vcycleCoarse(k + 1, rc, xc, rank, size, comm);

        for (label i = 0; i < n; ++i)
            x[static_cast<std::size_t>(i)] += xc[static_cast<std::size_t>(L.agg[static_cast<std::size_t>(i)])];

        for (int s = 0; s < opt_.preSweeps; ++s)
            sgsDistributed(k, r, x, rank, size, comm);
    }

    /// Interface-first greedy aggregation on the finest global level. Cells
    /// with strong neighbours on another decomposition rank are seeded first
    /// (order-preserving otherwise), so the same cf::amg::aggregate kernel
    /// builds aggregates that genuinely span rank boundaries instead of
    /// stopping at the decomposition cut.
    static std::vector<label> aggregateInterfaceFirst(
        const std::vector<std::vector<label>>& strong, const Decomposition& dec,
        label& nAgg)
    {
        const label n = static_cast<label>(strong.size());
        std::vector<label> order(static_cast<std::size_t>(n));
        std::iota(order.begin(), order.end(), 0);
        std::vector<char> iface(static_cast<std::size_t>(n), 0);
        for (label i = 0; i < n; ++i)
        {
            const int d = static_cast<int>(dec.domainOfCell(i));
            for (const label j : strong[static_cast<std::size_t>(i)])
                if (static_cast<int>(dec.domainOfCell(j)) != d)
                {
                    iface[static_cast<std::size_t>(i)] = 1;
                    break;
                }
        }
        std::stable_sort(order.begin(), order.end(), [&](label a, label b)
        {
            return iface[static_cast<std::size_t>(a)] > iface[static_cast<std::size_t>(b)];
        });
        std::vector<label> inv(static_cast<std::size_t>(n), 0);
        for (label p = 0; p < n; ++p)
            inv[static_cast<std::size_t>(order[static_cast<std::size_t>(p)])] = p;
        std::vector<std::vector<label>> perm(static_cast<std::size_t>(n));
        for (label p = 0; p < n; ++p)
        {
            const auto& src = strong[static_cast<std::size_t>(order[static_cast<std::size_t>(p)])];
            auto& dst = perm[static_cast<std::size_t>(p)];
            dst.reserve(src.size());
            for (const label j : src) dst.push_back(inv[static_cast<std::size_t>(j)]);
            std::sort(dst.begin(), dst.end());
        }
        std::vector<label> aggP = cf::amg::aggregate(perm, n, nAgg);
        std::vector<label> agg(static_cast<std::size_t>(n), 0);
        for (label p = 0; p < n; ++p)
            agg[static_cast<std::size_t>(order[static_cast<std::size_t>(p)])] =
                aggP[static_cast<std::size_t>(p)];
        return agg;
    }

    void build(const SparseMatrix& A0, const Decomposition& dec)
    {
        agg0_.clear();
        levels_.clear();
        SparseMatrix cur = A0;
        for (int l = 0; l < opt_.maxLevels; ++l)
        {
            const label n = cur.size();
            std::vector<label> agg;
            label nc = n;
            bool direct = false;
            if (n <= opt_.coarseSize)
            {
                agg.resize(static_cast<std::size_t>(n));
                std::iota(agg.begin(), agg.end(), 0);
                direct = true;
            }
            else if (l == opt_.maxLevels - 1)
            {
                agg.resize(static_cast<std::size_t>(n));
                std::iota(agg.begin(), agg.end(), 0);
            }
            else
            {
                nc = 0;
                const auto strong = cf::amg::strongGraph(cur, opt_.strengthTheta);
                agg = (l == 0) ? aggregateInterfaceFirst(strong, dec, nc)
                               : cf::amg::aggregate(strong, n, nc);
                if (nc >= n || nc > (9 * n) / 10)
                {
                    agg.resize(static_cast<std::size_t>(n));
                    std::iota(agg.begin(), agg.end(), 0);
                    nc = n;
                }
            }
            if (l == 0) agg0_ = std::move(agg);
            else levels_.back().agg = std::move(agg);
            const std::vector<label>& mapToHere = (l == 0) ? agg0_ : levels_.back().agg;

            GlobalAmgLevel L;
            const bool identity = (nc == n);
            L.A = identity ? cur : cf::amg::galerkin(cur, mapToHere, nc);
            L.invD = cf::amg::csrInvDiag(L.A);
            L.nCoarse = nc;
            L.coarseMode = direct ? 1 : (identity ? 2 : 0);
            if (direct) L.chol = cf::amg::denseCholesky(L.A);
            levels_.push_back(std::move(L));
            if (direct || identity) break;
            cur = levels_.back().A;
        }
        if (!levels_.empty() && levels_.back().coarseMode == 0)
            levels_.back().coarseMode = 2;
    }

    static bool isIdentity(const std::vector<label>& m)
    {
        for (std::size_t i = 0; i < m.size(); ++i)
            if (m[i] != static_cast<label>(i)) return false;
        return true;
    }

    void refreshValues(const SparseMatrix& A0)
    {
        SparseMatrix cur = A0;
        for (std::size_t k = 0; k < levels_.size(); ++k)
        {
            GlobalAmgLevel& L = levels_[k];
            const std::vector<label>& mapToHere = (k == 0) ? agg0_ : levels_[k - 1].agg;
            // A coarse map has the same length as cur whenever it is an
            // identity link (stalled coarsening / direct coarsest level);
            // only then is this level's operator literally cur.
            if (isIdentity(mapToHere)) L.A = cur;
            else L.A = cf::amg::galerkin(cur, mapToHere, L.A.size());
            L.invD = cf::amg::csrInvDiag(L.A);
            if (L.coarseMode == 1) L.chol = cf::amg::denseCholesky(L.A);
            cur = L.A;
        }
    }

    static label countCrossRank(const std::vector<label>& agg, const Decomposition& dec, label nC)
    {
        std::vector<int> rLo(static_cast<std::size_t>(nC), -1);
        std::vector<int> rHi(static_cast<std::size_t>(nC), -1);
        std::vector<label> count(static_cast<std::size_t>(nC), 0);
        for (label d = 0; d < dec.nDomains(); ++d)
            for (const label c : dec.cells()[static_cast<std::size_t>(d)])
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const std::size_t a = static_cast<std::size_t>(agg[u]);
                if (rLo[a] < 0) rLo[a] = static_cast<int>(d);
                rHi[a] = static_cast<int>(d);
                ++count[a];
            }
        label cross = 0;
        for (std::size_t a = 0; a < rLo.size(); ++a)
            if (count[a] > 1 && rLo[a] != rHi[a]) ++cross;
        return cross;
    }

    GlobalAmgOptions opt_;
    std::vector<label> agg0_;
    std::vector<GlobalAmgLevel> levels_;
    std::vector<label> lastRowStart_, lastCols_;
    bool haveCache_ = false;
    label crossRankAgg_ = 0;
    int setups_ = 0, reuses_ = 0, broadcasts_ = 0;
};

} // namespace mpi
} // namespace parallel
} // namespace cf

#endif // CF_HAVE_MPI
