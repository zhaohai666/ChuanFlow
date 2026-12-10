#pragma once

// 5.448 (increment 6): the distributed diagonal-preconditioned CG shared by
// chflow-3d-mpi-linear-solver (5.122) and chflow-3d-mpi-piso (the distributed
// PISO pressure Poisson). Lifted verbatim out of mpiLinearSolverApp.cpp --
// the algorithm is unchanged, only its home: every matvec is a real
// MPI_Sendrecv halo exchange (mpiTransport.h) followed by the rank's local CSR
// product, and every dot product / inf-norm is an MPI_Allreduce collective.
// Rows are owned cells; columns are domain-local slots (owned first, then
// halo), so a caller may assemble LocalCSR straight from the DomainMesh faces
// without ever building the global matrix.
//
// cf3d / cf_common stay MPI-free; this header is only included by the MPI
// apps, compiled when MPI_CXX_FOUND.

#ifdef CF_HAVE_MPI

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "cf/common/Error.h"
#include "cf/common/Field.h"
#include "cf/parallel/DomainDecomposition.h"

#include "mpiTransport.h"

namespace cf
{
namespace parallel
{
namespace mpi
{

using Vec = Field<double>;

/// One rank's owned rows in CSR form. Columns are domain-local slots so a
/// product reads only owned + halo slots of a domain-local iterate vector.
struct LocalCSR
{
    label nRows = 0;
    std::vector<label> rowStart, cols;
    std::vector<double> vals, invD;
};

/// Jacobi preconditioner from the owned rows' diagonal (no halo needed).
inline void buildInvDiag(LocalCSR& L)
{
    L.invD.assign(static_cast<std::size_t>(L.nRows), 1.0);
    for (label i = 0; i < L.nRows; ++i)
    {
        for (label k = L.rowStart[static_cast<std::size_t>(i)];
             k < L.rowStart[static_cast<std::size_t>(i) + 1]; ++k)
        {
            if (L.cols[static_cast<std::size_t>(k)] == i)
            {
                const double d = L.vals[static_cast<std::size_t>(k)];
                L.invD[static_cast<std::size_t>(i)] = (std::abs(d) > 1e-300) ? 1.0 / d : 1.0;
                break;
            }
        }
    }
}

/// y_owned = A_local * x. The halo slots of x are filled from peers first by
/// MPI_Sendrecv; a copy is exchanged so the caller's iterate is never mutated.
inline Vec localMatvec(const parallel::Decomposition& dec, label rank, const LocalCSR& L,
                       const Vec& x, MPI_Comm comm)
{
    Vec xl(x);
    parallel::mpi::exchange(dec, rank, xl, comm);
    Vec y(static_cast<std::size_t>(L.nRows), 0.0);
    for (label i = 0; i < L.nRows; ++i)
    {
        double s = 0;
        for (label k = L.rowStart[static_cast<std::size_t>(i)];
             k < L.rowStart[static_cast<std::size_t>(i) + 1]; ++k)
        {
            s += L.vals[static_cast<std::size_t>(k)]
               * xl[static_cast<std::size_t>(L.cols[static_cast<std::size_t>(k)])];
        }
        y[static_cast<std::size_t>(i)] = s;
    }
    return y;
}

/// Owned partial dot, summed over all ranks. Owned slots are 0..nOwn-1 by
/// construction of Decomposition, so the global dot is exactly the serial one.
inline double globalDot(const parallel::Decomposition& dec, label rank,
                        const Vec& a, const Vec& b, MPI_Comm comm)
{
    double s = 0;
    const label nOwn = dec.nCells(rank);
    for (label i = 0; i < nOwn; ++i)
        s += a[static_cast<std::size_t>(i)] * b[static_cast<std::size_t>(i)];
    return parallel::mpi::reduceSum(s, comm);
}

/// Owned partial inf-norm. MPI_MAX is order independent, hence exact.
inline double globalInfNorm(const parallel::Decomposition& dec, label rank,
                            const Vec& a, MPI_Comm comm)
{
    double m = 0;
    const label nOwn = dec.nCells(rank);
    for (label i = 0; i < nOwn; ++i)
        m = std::max(m, std::abs(a[static_cast<std::size_t>(i)]));
    return parallel::mpi::reduceMax(m, comm);
}

struct DistReport
{
    int iterations = 0;
    double finalResidual = 0;
    double bnorm = 0;
    bool converged = false;
    Vec x; // domain-local; owned slots hold this rank's solution
};

/// Diagonal-preconditioned CG, distributed. This mirrors cf::solveCG step for
/// step: the only changes are that A.product becomes localMatvec (halo + local
/// CSR) and dot/infNorm become MPI_Allreduce collectives.
inline DistReport solveDistCG(const parallel::Decomposition& dec, label rank, const LocalCSR& L,
                              const std::vector<double>& bOwned, double tol, int maxIter,
                              MPI_Comm comm)
{
    const label nOwn = dec.nCells(rank);
    const label nLocal = dec.nLocal(rank);
    const std::size_t no = static_cast<std::size_t>(nOwn);

    DistReport rep;
    Vec x(static_cast<std::size_t>(nLocal), 0.0);
    Vec r(no, 0.0), z(no, 0.0), p(no, 0.0), Ap(no, 0.0);

    const Vec Ax = localMatvec(dec, rank, L, x, comm);
    for (label i = 0; i < nOwn; ++i)
        r[static_cast<std::size_t>(i)] =
            bOwned[static_cast<std::size_t>(i)] - Ax[static_cast<std::size_t>(i)];

    double bInf = 0;
    for (label i = 0; i < nOwn; ++i)
        bInf = std::max(bInf, std::abs(bOwned[static_cast<std::size_t>(i)]));
    rep.bnorm = std::max(parallel::mpi::reduceMax(bInf, comm), 1e-300);

    rep.finalResidual = globalInfNorm(dec, rank, r, comm);
    if (rep.finalResidual / rep.bnorm < tol)
    {
        rep.converged = true;
        rep.x = x;
        return rep;
    }

    for (label i = 0; i < nOwn; ++i)
        z[static_cast<std::size_t>(i)] =
            L.invD[static_cast<std::size_t>(i)] * r[static_cast<std::size_t>(i)];

    Vec pLocal(static_cast<std::size_t>(nLocal), 0.0);
    for (label i = 0; i < nOwn; ++i)
        pLocal[static_cast<std::size_t>(i)] = z[static_cast<std::size_t>(i)];
    double rz = globalDot(dec, rank, r, z, comm);

    for (int it = 1; it <= maxIter; ++it)
    {
        Ap = localMatvec(dec, rank, L, pLocal, comm);
        const double pAp = globalDot(dec, rank, pLocal, Ap, comm);
        if (pAp <= 0 || std::abs(rz) < 1e-300) break;

        const double alpha = rz / pAp;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            x[u] += alpha * pLocal[u];
            r[u] -= alpha * Ap[u];
        }
        rep.iterations = it;
        rep.finalResidual = globalInfNorm(dec, rank, r, comm);
        if (rep.finalResidual / rep.bnorm < tol)
        {
            rep.converged = true;
            break;
        }

        for (label i = 0; i < nOwn; ++i)
            z[static_cast<std::size_t>(i)] =
                L.invD[static_cast<std::size_t>(i)] * r[static_cast<std::size_t>(i)];
        const double rzNew = globalDot(dec, rank, r, z, comm);
        const double beta = rzNew / rz;
        rz = rzNew;
        for (label i = 0; i < nOwn; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            pLocal[u] = z[u] + beta * pLocal[u];
        }
    }

    rep.x = x;
    return rep;
}

} // namespace mpi
} // namespace parallel
} // namespace cf

#endif // CF_HAVE_MPI
