#pragma once

#include <memory>
#include <vector>

#include "cf/common/Matrix.h"

namespace cf
{

/// 5.418 (W4): self-contained aggregation algebraic multigrid, used as a
/// symmetric preconditioner for the CG branch of the pressure Poisson solve
/// (OpenFOAM's GAMG role). MPI-free, no third-party library: it reads the
/// CSR matrix cf_common already assembles and builds
///
///   strength of connection  classical Ruge-Stueben measure on the negative
///                           off-diagonals, -a_ij >= theta * max_k(-a_ik),
///                           symmetrised for aggregation;
///   aggregates              greedy two-pass (Vanek-style): pass 1 seeds an
///                           aggregate from a node whose strong neighbours
///                           are all unaggregated, pass 2 attaches leftovers
///                           to a neighbouring aggregate (else singleton);
///   prolongation            unsmoothed (piecewise constant) P, P(i, agg(i))=1;
///   coarse operator         Galerkin A_c = P^T A P, assembled by summing the
///                           fine CSR entries into aggregate blocks;
///   cycle                   V-cycle, symmetric Gauss-Seidel smoother (one
///                           forward + one backward sweep per smoothing step,
///                           the same symmetric operator pre and post, so the
///                           whole preconditioner stays SPD and CG's pAp > 0
///                           guard keeps its meaning);
///   coarsest level          dense Cholesky below `coarseSize` unknowns, with
///                           a pivot floor so an all-Neumann (singular)
///                           pressure operator still yields an SPD
///                           preconditioner; a stalled coarsening falls back
///                           to extra symmetric sweeps instead of recursion.
///
/// The hierarchy is built once in the constructor; apply() is the V-cycle.
/// fvMatrix::solve reuses one instance across the non-orthogonal correction
/// passes (the matrix does not change between passes, only the rhs).
class AmgPreconditioner : public Preconditioner
{
public:
    struct Options
    {
        double strengthTheta = 0.25; // strong-connection threshold
        label coarseSize = 200;      // dense direct solve at/below this size
        int maxLevels = 24;          // recursion depth cap
        int preSweeps = 1;           // symmetric GS sweeps before restriction
        int postSweeps = 1;          // symmetric GS sweeps after prolongation
        int coarseSweeps = 12;       // symmetric sweeps when used as coarse solver
    };

    explicit AmgPreconditioner(const SparseMatrix& A);
    AmgPreconditioner(const SparseMatrix& A, const Options& opt);

    /// z = M^-1 r, one V-cycle from zero.
    void apply(const std::vector<double>& r, std::vector<double>& z) const override;

    /// 5.684 (K5): refresh the smoothers, Galerkin coarse operators and
    /// coarsest factor for a new matrix with the SAME sparsity pattern
    /// (rowStart/cols identical), reusing the aggregation P and coarse modes.
    /// Returns false (leaving the hierarchy untouched) when the pattern does
    /// not match or the hierarchy is empty; the caller then rebuilds.
    bool refreshValues(const SparseMatrix& A);

    /// Hierarchy evidence for the log: number of levels (finest included)
    /// and the size of the coarsest operator.
    label levels() const { return static_cast<label>(levels_.size()); }
    label coarsestSize() const;

private:
    struct Level
    {
        SparseMatrix A;
        std::vector<double> invD;   // smoother diagonal inverse
        std::vector<label> agg;     // fine -> coarse map (empty on coarsest)
        label nCoarse = 0;
        /// 0 = recurse, 1 = dense Cholesky, 2 = fixed symmetric sweeps
        int coarseMode = 0;
        std::vector<double> chol;   // dense lower factor, row-major n*n
    };

    void vcycle(std::size_t level, const std::vector<double>& r,
                std::vector<double>& x) const;
    void sgs(std::size_t level, const std::vector<double>& r,
             std::vector<double>& x) const;
    void directSolve(const Level& L, const std::vector<double>& r,
                     std::vector<double>& x) const;

    Options opt_;
    std::vector<Level> levels_;
};

/// 5.418 (W4): setup cache across pressure-equation instances. SIMPLE and
/// PISO rebuild `pEqn` every sweep / step, but for a constant-coefficient
/// laminar run the assembled CSR is bit-identical each time; the cache
/// keeps ONE hierarchy alive and serves every solve whose matrix compares
/// equal entry for entry (rowStart, cols, vals). Any change -- turbulence,
/// porous resistance, a time term -- fails the comparison and pays a fresh
/// setup, so a stale hierarchy can never precondition a different operator.
/// The owner (the solver loop) reports setups/reuses as the reuse evidence.
struct AmgSetupCache
{
    std::vector<label> rowStart;
    std::vector<label> cols;
    std::vector<double> vals;
    std::unique_ptr<AmgPreconditioner> prec;
    int setups = 0;   // hierarchies actually built
    int reuses = 0;   // solves served from the cached hierarchy

    bool matches(const SparseMatrix& A) const
    {
        return prec && rowStart == A.rowStart() && cols == A.cols() && vals == A.vals();
    }

    void store(const SparseMatrix& A, std::unique_ptr<AmgPreconditioner> p)
    {
        rowStart = A.rowStart();
        cols = A.cols();
        vals = A.vals();
        prec = std::move(p);
        ++setups;
    }
};

} // namespace cf