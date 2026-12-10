#pragma once

#include <vector>

#include "cf/common/Matrix.h"

namespace cf
{

/// A block-tridiagonal linear system  A x = b,  the natural shape of a
/// coupled pressure-correction / implicit momentum step on a 1D chain: one
/// unknown BLOCK of m variables (e.g. [uG, uL, p] -> m = 3) per cell row i,
/// coupling only to the neighbouring block rows. The full (n*m) matrix has
/// non-zero m x m blocks on the diagonal and on the first sub- and
/// super-diagonals only.
///
/// Block layout (each block is m x m, row-major, stored contiguously):
///   diag : n   blocks   A[i][i]      (i = 0 .. n-1)
///   lower: n-1 blocks   A[i][i-1]    (i = 1 .. n-1; lower[k] is row k+1)
///   upper: n-1 blocks   A[i][i+1]    (i = 0 .. n-2; upper[k] is row k)
///   rhs, x : n blocks of m entries.
///
/// m = 1 degenerates to the classical scalar Thomas algorithm.
///
/// This is the reusable direct primitive the main two-fluid implicit
/// pressure-velocity coupling is built on (5.433, staged): it does not yet
/// touch any solver path, so adding it is bit-neutral to every existing case.
struct BlockTridiagonal
{
    int n = 0; // number of block rows
    int m = 0; // block size (m x m)
    std::vector<double> lower; // (n-1) * m * m
    std::vector<double> diag;  // n * m * m
    std::vector<double> upper; // (n-1) * m * m

    BlockTridiagonal() = default;
    BlockTridiagonal(int nBlocks, int blockSize);

    // element accessors into the flat block storage
    double& L(int row, int r, int c);        // row in 1..n-1
    double& D(int row, int r, int c);        // row in 0..n-1
    double& U(int row, int r, int c);        // row in 0..n-2
    double L(int row, int r, int c) const;
    double D(int row, int r, int c) const;
    double U(int row, int r, int c) const;

    void setZero();
};

/// Solve A x = b with a block-Thomas elimination (LU on each pivot block,
/// partial pivoting). `x` is resized to n*m. SolverReport: a direct method
/// always reaches an exact solution in n elimination steps, so `iterations`
/// reports n and `converged` is false ONLY when a pivot block is numerically
/// singular (then x is left untouched and the caller decides how to respond).
/// initialResidual / finalResidual report ||b|| and ||A x - b|| in the
/// Frobenius/2-norm over the whole system, so a checker can witness the solve
/// residual rather than trust the flag.
SolverReport solveBlockTridiagonal(const BlockTridiagonal& A,
                                   const std::vector<double>& b,
                                   std::vector<double>& x);

} // namespace cf
