#pragma once

#include <algorithm>
#include <cmath>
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

    /// FL2 (W4): re-derive the NUMERIC content of this hierarchy from a matrix
    /// that carries the identical sparsity pattern. The aggregates, the coarse
    /// sparsity patterns, the level count and the coarsest mode stay exactly as
    /// they were set up; what moves is the smoother diagonals, every Galerkin
    /// value `A_c = P^T A P` (scattered through the fold map recorded at setup,
    /// i.e. the same block sums a fresh build would form, just without the
    /// sort) and the coarsest Cholesky factor. This is what makes reuse across
    /// SIMPLE sweeps possible at all: the upwind diagonal `aDiag` moves every
    /// sweep, so a bit-exact comparison never hits (the 5.418 registered reuse
    /// rate is 0), while the STRUCTURE the aggregation depends on does not.
    ///
    /// Returns false -- and changes nothing -- if the pattern differs at all
    /// (size, rowStart or cols), so a frozen hierarchy can never precondition a
    /// different operator; the caller then pays a fresh setup. Convergence is
    /// not at risk in the way a stale operator would be: CG converges to the
    /// solution of the system it is given for ANY symmetric positive definite
    /// preconditioner, and the refreshed one is built from the CURRENT matrix
    /// (amg.unit anchors the symmetry to 1e-14 and the solved field against an
    /// independent dense solve of the refreshed system).
    bool refresh(const SparseMatrix& A);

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
        /// FL2: fold[k] = index into THIS level's coarse (next) matrix values
        /// that fine entry k accumulates into; one per entry of A, empty when
        /// the level does not coarsen. Recorded at setup from the coarse CSR
        /// pattern, used by refresh() to scatter new values without a sort.
        std::vector<label> fold;
        /// FL2: position of the diagonal entry in each row of A, or -1.
        std::vector<label> diagSlot;
        /// FL2: per-level scratch that every V-cycle writes into instead of
        /// constructing three vectors per level per call. Arithmetic and
        /// operation order are unchanged (the same `A.product` / the same
        /// reduction loops), so the arm without reuse stays byte-identical to
        /// 5.418; only the allocator churn disappears. Single-threaded by
        /// construction: this hierarchy is only ever serial (registered
        /// boundary of 5.418), so no per-thread copies are needed.
        mutable std::vector<double> ax, rc, xc;
    };

    void vcycle(std::size_t level, const std::vector<double>& r,
                std::vector<double>& x) const;
    void sgs(std::size_t level, const std::vector<double>& r,
             std::vector<double>& x) const;
    void directSolve(const Level& L, const std::vector<double>& r,
                     std::vector<double>& x) const;
    /// FL2: (re)compute the diagonal-inverse of a level from its CSR.
    static void refreshInvDiag(Level& L);
    /// FL2: (re)form the dense Cholesky factor of the coarsest level.
    void buildCoarsestFactor(Level& L);
    /// FL2: record fold[] (and the next level's rowStart/cols are taken as
    /// given) from the already-built coarse pattern.
    void buildFold(std::size_t level);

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
///
/// FL2 (W4): `reuseTol` adds the tolerance branch. With it > 0, a matrix whose
/// PATTERN is bit-identical and whose VALUES moved by at most `reuseTol`
/// relative (inf-norm of the entry-wise difference over the inf-norm of the
/// cached matrix) is served by refreshing the cached hierarchy instead of
/// rebuilding it; `refreshes` counts those solves. Everything else is the
/// 5.418 object unchanged -- with reuseTol 0 (the default, and every case that
/// has ever declared `linearSolver amg`) no refresh branch is ever taken.
struct AmgSetupCache
{
    std::vector<label> rowStart;
    std::vector<label> cols;
    std::vector<double> vals;
    std::unique_ptr<AmgPreconditioner> prec;
    int setups = 0;     // hierarchies actually built
    int reuses = 0;     // solves served from the cached hierarchy
    int refreshes = 0;  // FL2: of those, solves whose matrix had moved
    double reuseTol = 0.0; // FL2: relative value drift ceiling (0 = off)
    /// FL2: the wall-clock split the acceleration claim is made of, accumulated
    /// by the owner of the pressure solves. `setupSeconds` is hierarchy
    /// construction (including the refreshed re-derivation), `cycleSeconds` is
    /// the preconditioned CG itself, `solves` the number of CG calls served.
    /// Nothing in the solve reads them; they exist for the report line.
    double setupSeconds = 0.0;
    double cycleSeconds = 0.0;
    int solves = 0;

    bool matches(const SparseMatrix& A) const
    {
        return prec && rowStart == A.rowStart() && cols == A.cols() && vals == A.vals();
    }

    /// FL2: identical sparsity, but values changed.
    bool samePattern(const SparseMatrix& A) const
    {
        return prec && rowStart == A.rowStart() && cols == A.cols() &&
               vals.size() == A.vals().size();
    }

    /// FL2: relative value drift against the cached matrix (0 = identical).
    double drift(const SparseMatrix& A) const
    {
        double scale = 0, delta = 0;
        for (std::size_t k = 0; k < vals.size(); ++k)
        {
            const double v = vals[k];
            scale = std::max(scale, std::abs(v));
            delta = std::max(delta, std::abs(v - A.vals()[k]));
        }
        return (scale > 0) ? delta / scale : (delta > 0 ? 1e300 : 0.0);
    }

    void store(const SparseMatrix& A, std::unique_ptr<AmgPreconditioner> p)
    {
        rowStart = A.rowStart();
        cols = A.cols();
        vals = A.vals();
        prec = std::move(p);
        ++setups;
    }

    /// FL2: keep the cached hierarchy but re-derive it from the current
    /// matrix. Returns false when the refresh refuses the pattern, in which
    /// case nothing moved and the caller must set up.
    bool refresh(const SparseMatrix& A)
    {
        if (!prec || !prec->refresh(A)) return false;
        vals = A.vals();
        ++refreshes;
        return true;
    }
};

} // namespace cf