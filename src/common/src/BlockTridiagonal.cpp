#include "cf/common/BlockTridiagonal.h"

#include <cmath>

namespace cf
{

BlockTridiagonal::BlockTridiagonal(int nBlocks, int blockSize)
    : n(nBlocks), m(blockSize)
{
    const int b = static_cast<int>(m) * m;
    lower.assign((n - 1) * b, 0.0);
    diag.assign(n * b, 0.0);
    upper.assign((n - 1) * b, 0.0);
}

namespace
{
inline int blk(const BlockTridiagonal& A, int row) { return row * A.m * A.m; }
inline int idx(int m, int r, int c) { return r * m + c; }
} // namespace

double& BlockTridiagonal::L(int row, int r, int c) { return lower[blk(*this, row - 1) + idx(m, r, c)]; }
double& BlockTridiagonal::D(int row, int r, int c) { return diag[blk(*this, row) + idx(m, r, c)]; }
double& BlockTridiagonal::U(int row, int r, int c) { return upper[blk(*this, row) + idx(m, r, c)]; }
double BlockTridiagonal::L(int row, int r, int c) const { return lower[blk(*this, row - 1) + idx(m, r, c)]; }
double BlockTridiagonal::D(int row, int r, int c) const { return diag[blk(*this, row) + idx(m, r, c)]; }
double BlockTridiagonal::U(int row, int r, int c) const { return upper[blk(*this, row) + idx(m, r, c)]; }

void BlockTridiagonal::setZero()
{
    for (double& v : lower) v = 0.0;
    for (double& v : diag) v = 0.0;
    for (double& v : upper) v = 0.0;
}

namespace
{

// ---- dense m x m helpers on the flat row-major storage -------------------

// C = A * B  (m x m). A,B,C point at an m*m block.
void matMul(const double* A, const double* B, int m, double* C)
{
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
        {
            double s = 0.0;
            for (int k = 0; k < m; ++k) s += A[i * m + k] * B[k * m + j];
            C[i * m + j] = s;
        }
}

// y = A * v  (m x m times m).
void matVec(const double* A, const double* v, int m, double* y)
{
    for (int i = 0; i < m; ++i)
    {
        double s = 0.0;
        for (int k = 0; k < m; ++k) s += A[i * m + k] * v[k];
        y[i] = s;
    }
}

// Solve M z = r for z, LU with partial pivoting; returns false if a pivot is
// numerically zero (singular block). M is not modified beyond its own copy.
// r has m entries; z has m entries.
bool blockSolve(const double* M, const double* r, int m, double* z)
{
    double a[4 * 4]; // m <= 4 in practice; fall back guarded below
    double rr[4];
    if (m > 4) return false; // the implicit p-v never needs a larger block
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < m; ++j) a[i * m + j] = M[i * m + j];
        rr[i] = r[i];
    }
    // forward elimination
    for (int col = 0; col < m; ++col)
    {
        int piv = col;
        double best = std::abs(a[col * m + col]);
        for (int row = col + 1; row < m; ++row)
        {
            const double v = std::abs(a[row * m + col]);
            if (v > best) { best = v; piv = row; }
        }
        if (!(best > 1e-300)) return false; // singular
        if (piv != col)
        {
            for (int j = 0; j < m; ++j)
                std::swap(a[col * m + j], a[piv * m + j]);
            std::swap(rr[col], rr[piv]);
        }
        const double d = a[col * m + col];
        for (int row = col + 1; row < m; ++row)
        {
            const double f = a[row * m + col] / d;
            if (f == 0.0) continue;
            for (int j = col; j < m; ++j) a[row * m + j] -= f * a[col * m + j];
            rr[row] -= f * rr[col];
        }
    }
    // back substitution
    for (int row = m - 1; row >= 0; --row)
    {
        double s = rr[row];
        for (int j = row + 1; j < m; ++j) s -= a[row * m + j] * z[j];
        z[row] = s / a[row * m + row];
    }
    return true;
}

// Compute U = M^{-1} N for two m x m blocks (N may alias M).
void leftSolve(const double* M, const double* N, int m, double* U)
{
    // solve M * (each column of U) = (each column of N)
    double rhs[4], col[4], tmp[4 * 4];
    for (int c = 0; c < m; ++c)
    {
        for (int i = 0; i < m; ++i) rhs[i] = N[i * m + c];
        if (!blockSolve(M, rhs, m, tmp)) return;
        for (int i = 0; i < m; ++i) U[i * m + c] = tmp[i];
    }
}

} // namespace

namespace
{

// ---- 5.548 (FULLCPL): the general block-size path ------------------------
// The fixed m <= 4 arrays above are the historical implicit p-v block; the
// fully-coupled five-row Newton (5.548) needs m = 5 (and any other m > 4 a
// future coupled unknown set declares). This mirrors the same block-Thomas
// elimination with dynamic work arrays: same operations, same partial
// pivoting, same residual-based convergence report. m <= 4 keeps the fixed
// path above verbatim (bit-identical for every standing caller).
bool blockSolveGen(const double* M, const double* r, int m, double* z)
{
    std::vector<double> a(static_cast<size_t>(m) * m);
    std::vector<double> rr(r, r + m);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) a[i * m + j] = M[i * m + j];
    for (int col = 0; col < m; ++col)
    {
        int piv = col;
        double best = std::abs(a[col * m + col]);
        for (int row = col + 1; row < m; ++row)
        {
            const double v = std::abs(a[row * m + col]);
            if (v > best) { best = v; piv = row; }
        }
        if (!(best > 1e-300)) return false;
        if (piv != col)
        {
            for (int j = 0; j < m; ++j)
                std::swap(a[col * m + j], a[piv * m + j]);
            std::swap(rr[col], rr[piv]);
        }
        const double d = a[col * m + col];
        for (int row = col + 1; row < m; ++row)
        {
            const double f = a[row * m + col] / d;
            if (f == 0.0) continue;
            for (int j = col; j < m; ++j) a[row * m + j] -= f * a[col * m + j];
            rr[row] -= f * rr[col];
        }
    }
    for (int row = m - 1; row >= 0; --row)
    {
        double s = rr[row];
        for (int j = row + 1; j < m; ++j) s -= a[row * m + j] * z[j];
        z[row] = s / a[row * m + row];
    }
    return true;
}

void leftSolveGen(const double* M, const double* N, int m, double* U)
{
    std::vector<double> rhs(m), tmp(static_cast<size_t>(m) * m);
    for (int c = 0; c < m; ++c)
    {
        for (int i = 0; i < m; ++i) rhs[i] = N[i * m + c];
        if (!blockSolveGen(M, rhs.data(), m, tmp.data())) return;
        for (int i = 0; i < m; ++i) U[i * m + c] = tmp[i];
    }
}

SolverReport solveBlockTridiagonalGen(const BlockTridiagonal& A,
                                      const std::vector<double>& b,
                                      std::vector<double>& x)
{
    SolverReport rep;
    const int n = A.n, m = A.m;
    if (n <= 0 || m <= 0 || static_cast<int>(b.size()) != n * m)
    {
        rep.converged = false;
        return rep;
    }
    const int bb = m * m;
    std::vector<double> Uprime(static_cast<size_t>(n) * bb, 0.0);
    std::vector<double> bprime(static_cast<size_t>(n) * m, 0.0);
    const double* D = A.diag.data();
    const double* L = A.lower.data();
    const double* U = A.upper.data();
    std::vector<double> tmp(m), r0(m), M(bb), prod(bb), rb(m), Lv(m), z(m),
        Ux(m), ax(m);
    for (int i = 0; i < m; ++i) r0[i] = b[i];
    if (!blockSolveGen(D, r0.data(), m, tmp.data()))
    {
        rep.converged = false;
        return rep;
    }
    for (int i = 0; i < m; ++i) bprime[i] = tmp[i];
    if (n > 1) leftSolveGen(D, U, m, Uprime.data());
    for (int i = 1; i < n; ++i)
    {
        matMul(L + (i - 1) * bb, Uprime.data() + (i - 1) * bb, m, prod.data());
        for (int e = 0; e < bb; ++e) M[e] = D[i * bb + e] - prod[e];
        matVec(L + (i - 1) * bb, bprime.data() + (i - 1) * m, m, Lv.data());
        for (int r = 0; r < m; ++r) rb[r] = b[i * m + r] - Lv[r];
        if (!blockSolveGen(M.data(), rb.data(), m, z.data()))
        {
            rep.converged = false;
            return rep;
        }
        for (int r = 0; r < m; ++r) bprime[i * m + r] = z[r];
        if (i < n - 1)
            leftSolveGen(M.data(), U + i * bb, m, Uprime.data() + i * bb);
    }
    x.assign(static_cast<size_t>(n) * m, 0.0);
    for (int r = 0; r < m; ++r) x[(n - 1) * m + r] = bprime[(n - 1) * m + r];
    for (int i = n - 2; i >= 0; --i)
    {
        matVec(Uprime.data() + i * bb, x.data() + (i + 1) * m, m, Ux.data());
        for (int r = 0; r < m; ++r) x[i * m + r] = bprime[i * m + r] - Ux[r];
    }
    double res = 0.0;
    for (int i = 0; i < n; ++i)
    {
        std::fill(ax.begin(), ax.end(), 0.0);
        for (int r = 0; r < m; ++r)
            for (int c = 0; c < m; ++c)
                ax[r] += D[i * bb + r * m + c] * x[i * m + c];
        if (i > 0)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c)
                    ax[r] += L[(i - 1) * bb + r * m + c] * x[(i - 1) * m + c];
        if (i < n - 1)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c)
                    ax[r] += U[i * bb + r * m + c] * x[(i + 1) * m + c];
        for (int r = 0; r < m; ++r)
        {
            const double d = ax[r] - b[i * m + r];
            res += d * d;
        }
    }
    double bn = 0.0;
    for (double v : b) bn += v * v;
    rep.iterations = n;
    rep.initialResidual = std::sqrt(bn);
    rep.finalResidual = std::sqrt(res);
    rep.converged = rep.finalResidual <= 1e-8 * (rep.initialResidual + 1.0);
    return rep;
}

} // namespace

SolverReport solveBlockTridiagonal(const BlockTridiagonal& A,
                                   const std::vector<double>& b,
                                   std::vector<double>& x)
{
    // 5.548: block sizes beyond the historical four go through the general
    // dynamic-array path above; m <= 4 stays on the fixed path verbatim.
    if (A.m > 4) return solveBlockTridiagonalGen(A, b, x);
    SolverReport rep;
    const int n = A.n, m = A.m;
    if (n <= 0 || m <= 0 || static_cast<int>(b.size()) != n * m)
    {
        rep.converged = false;
        return rep;
    }
    const int bb = m * m;

    // Work arrays: Uprime[i] (n rows, last unused), bprime[i] (n).
    std::vector<double> Uprime(static_cast<size_t>(n) * bb, 0.0);
    std::vector<double> bprime(static_cast<size_t>(n) * m, 0.0);
    const double* D = A.diag.data();
    const double* L = A.lower.data(); // L[k] is row k+1 -> couples x[k]
    const double* U = A.upper.data(); // U[k] is row k   -> couples x[k+1]

    // row 0
    std::vector<double> wstatic(bb);
    {
        // Uprime[0] = D[0]^{-1} U[0]; bprime[0] = D[0]^{-1} b[0]
        double tmp[4];
        const double r0[4] = {b[0], m > 1 ? b[1] : 0, m > 2 ? b[2] : 0, m > 3 ? b[3] : 0};
        if (!blockSolve(D, r0, m, tmp)) { rep.converged = false; return rep; }
        for (int i = 0; i < m; ++i) bprime[i] = tmp[i];
        if (n > 1) leftSolve(D, U, m, Uprime.data()); // U block of row 0
    }

    for (int i = 1; i < n; ++i)
    {
        // M = D[i] - L[i-1] * Uprime[i-1]
        std::vector<double> M(bb);
        std::vector<double> prod(bb);
        matMul(L + (i - 1) * bb, Uprime.data() + (i - 1) * bb, m, prod.data());
        for (int e = 0; e < bb; ++e) M[e] = D[i * bb + e] - prod[e];
        // rhs' = b[i] - L[i-1] * bprime[i-1]
        double rb[4], Lv[4];
        matVec(L + (i - 1) * bb, bprime.data() + (i - 1) * m, m, Lv);
        for (int r = 0; r < m; ++r) rb[r] = b[i * m + r] - Lv[r];
        double z[4];
        if (!blockSolve(M.data(), rb, m, z)) { rep.converged = false; return rep; }
        for (int r = 0; r < m; ++r) bprime[i * m + r] = z[r];
        if (i < n - 1) leftSolve(M.data(), U + i * bb, m, Uprime.data() + i * bb);
    }

    // back substitution
    x.assign(static_cast<size_t>(n) * m, 0.0);
    for (int r = 0; r < m; ++r) x[(n - 1) * m + r] = bprime[(n - 1) * m + r];
    for (int i = n - 2; i >= 0; --i)
    {
        double Ux[4];
        matVec(Uprime.data() + i * bb, x.data() + (i + 1) * m, m, Ux);
        for (int r = 0; r < m; ++r) x[i * m + r] = bprime[i * m + r] - Ux[r];
    }

    // residual ||A x - b||
    double res = 0.0;
    for (int i = 0; i < n; ++i)
    {
        double ax[4] = {0, 0, 0, 0};
        // D[i] x[i]
        for (int r = 0; r < m; ++r)
            for (int c = 0; c < m; ++c) ax[r] += D[i * bb + r * m + c] * x[i * m + c];
        if (i > 0) for (int r = 0; r < m; ++r) for (int c = 0; c < m; ++c)
            ax[r] += L[(i - 1) * bb + r * m + c] * x[(i - 1) * m + c];
        if (i < n - 1) for (int r = 0; r < m; ++r) for (int c = 0; c < m; ++c)
            ax[r] += U[i * bb + r * m + c] * x[(i + 1) * m + c];
        for (int r = 0; r < m; ++r) { const double d = ax[r] - b[i * m + r]; res += d * d; }
    }
    double bn = 0.0;
    for (double v : b) bn += v * v;

    rep.iterations = n;
    rep.initialResidual = std::sqrt(bn);
    rep.finalResidual = std::sqrt(res);
    rep.converged = rep.finalResidual <= 1e-8 * (rep.initialResidual + 1.0);
    return rep;
}

} // namespace cf
