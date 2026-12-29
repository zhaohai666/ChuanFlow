#include "cf/common/Matrix.h"
#include "cf/common/Error.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#ifdef CHFLOW_WITH_EIGEN
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCore>
#include <Eigen/OrderingMethods>
#endif

#ifdef CHFLOW_WITH_PETSC
#include <petscmat.h>
#include <petscksp.h>
#include <petscvec.h>
#endif

namespace cf
{
namespace
{

double dot(const std::vector<double>& a, const std::vector<double>& b)
{
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

double infNorm(const std::vector<double>& v)
{
    double m = 0;
    for (const double x : v)
    {
        if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
        m = std::max(m, std::abs(x));
    }
    return m;
}

std::vector<double> bVec(const Field<double>& b)
{
    return std::vector<double>(b.begin(), b.end());
}

} // namespace

SparseMatrix SparseMatrix::Builder::finish() const
{
    return finishWithDiagonal({});
}

SparseMatrix SparseMatrix::Builder::finishWithDiagonal(const std::vector<double>& diag) const
{
    std::vector<label> rows = rows_;
    std::vector<label> cols = cols_;
    std::vector<double> vals = vals_;
    const label n = static_cast<label>(diag.size());
    rows.reserve(rows.size() + static_cast<std::size_t>(n));
    cols.reserve(cols.size() + static_cast<std::size_t>(n));
    vals.reserve(vals.size() + static_cast<std::size_t>(n));
    for (label r = 0; r < n; ++r)
    {
        rows.push_back(r);
        cols.push_back(r);
        vals.push_back(diag[static_cast<std::size_t>(r)]);
    }

    const std::size_t nnz = rows.size();
    std::vector<std::size_t> idx(nnz);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) {
        if (rows[a] != rows[b]) return rows[a] < rows[b];
        return cols[a] < cols[b];
    });

    SparseMatrix m;
    m.rowStart_.assign(static_cast<std::size_t>(n_) + 1, 0);
    m.cols_.reserve(nnz);
    m.vals_.reserve(nnz);

    label prevRow = -1;
    for (std::size_t k = 0; k < nnz; ++k)
    {
        const label r = rows[idx[k]];
        const label c = cols[idx[k]];
        const double v = vals[idx[k]];

        if (r != prevRow)
        {
            for (label rr = prevRow + 1; rr <= r; ++rr)
            {
                m.rowStart_[static_cast<std::size_t>(rr)] = static_cast<label>(m.cols_.size());
            }
            m.cols_.push_back(c);
            m.vals_.push_back(v);
            prevRow = r;
        }
        else if (m.cols_.back() == c)
        {
            m.vals_.back() += v; // merge duplicate triplet
        }
        else
        {
            m.cols_.push_back(c);
            m.vals_.push_back(v);
        }
    }
    for (label rr = prevRow + 1; rr <= n_; ++rr)
    {
        m.rowStart_[static_cast<std::size_t>(rr)] = static_cast<label>(m.cols_.size());
    }
    return m;
}

void SparseMatrix::product(const std::vector<double>& x, std::vector<double>& y) const
{
    y.assign(static_cast<std::size_t>(size()), 0.0);
    for (label r = 0; r < size(); ++r)
    {
        double s = 0;
        for (label k = rowStart_[static_cast<std::size_t>(r)];
             k < rowStart_[static_cast<std::size_t>(r) + 1]; ++k)
        {
            s += vals_[static_cast<std::size_t>(k)]
               * x[static_cast<std::size_t>(cols_[static_cast<std::size_t>(k)])];
        }
        y[static_cast<std::size_t>(r)] = s;
    }
}

SparseMatrix transpose(const SparseMatrix& A)
{
    const label n = A.size();
    SparseMatrix::Builder b(n);
    for (label r = 0; r < n; ++r)
    {
        for (label k = A.rowStart()[static_cast<std::size_t>(r)];
             k < A.rowStart()[static_cast<std::size_t>(r) + 1]; ++k)
        {
            b.add(A.cols()[static_cast<std::size_t>(k)], r,
                  A.vals()[static_cast<std::size_t>(k)]);
        }
    }
    return b.finish();
}

std::vector<double> SparseMatrix::diagonal() const
{
    std::vector<double> d(static_cast<std::size_t>(size()), 0.0);
    for (label r = 0; r < size(); ++r)
    {
        for (label k = rowStart_[static_cast<std::size_t>(r)];
             k < rowStart_[static_cast<std::size_t>(r) + 1]; ++k)
        {
            if (cols_[static_cast<std::size_t>(k)] == r)
            {
                d[static_cast<std::size_t>(r)] = vals_[static_cast<std::size_t>(k)];
                break;
            }
        }
    }
    return d;
}

SolverReport solveCG(const SparseMatrix& A, const Field<double>& b,
                     Field<double>& x, double tol, int maxIter)
{
    return solveCGPreconditioned(A, b, x, tol, maxIter, nullptr);
}

SolverReport solveCGPreconditioned(const SparseMatrix& A, const Field<double>& b,
                                   Field<double>& x, double tol, int maxIter,
                                   const Preconditioner* precond)
{
    const label n = A.size();
    std::vector<double> xx(x.begin(), x.end());

    // nullptr keeps the original diagonal path operation for operation; a
    // preconditioner replaces only the two z-updates below.
    std::vector<double> invD;
    if (!precond)
    {
        const auto diag = A.diagonal();
        invD.resize(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i)
        {
            const double d = diag[static_cast<std::size_t>(i)];
            invD[static_cast<std::size_t>(i)] = (std::abs(d) > 1e-300) ? 1.0 / d : 1.0;
        }
    }

    std::vector<double> Ax(static_cast<std::size_t>(n), 0.0), r(static_cast<std::size_t>(n));
    A.product(xx, Ax);
    const std::vector<double> bb = bVec(b);
    for (label i = 0; i < n; ++i) r[static_cast<std::size_t>(i)] = bb[static_cast<std::size_t>(i)] - Ax[static_cast<std::size_t>(i)];

    SolverReport rep;
    rep.initialResidual = infNorm(r);
    const double bnorm = std::max(infNorm(bb), 1e-300);
    if (rep.initialResidual / bnorm < tol)
    {
        rep.converged = true;
        rep.finalResidual = rep.initialResidual;
        return rep;
    }

    std::vector<double> z(static_cast<std::size_t>(n)), p(static_cast<std::size_t>(n)), Ap(static_cast<std::size_t>(n));
    if (precond) precond->apply(r, z);
    else for (label i = 0; i < n; ++i) z[static_cast<std::size_t>(i)] = invD[static_cast<std::size_t>(i)] * r[static_cast<std::size_t>(i)];
    p = z;
    double rz = dot(r, z);

    for (int it = 1; it <= maxIter; ++it)
    {
        A.product(p, Ap);
        const double pAp = dot(p, Ap);
        if (pAp <= 0 || std::abs(rz) < 1e-300)
        {
            break; // matrix not sufficiently SPD; caller should use BiCGStab
        }
        const double alpha = rz / pAp;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            xx[u] += alpha * p[u];
            r[u] -= alpha * Ap[u];
        }
        rep.iterations = it;
        rep.finalResidual = infNorm(r);
        if (rep.finalResidual / bnorm < tol)
        {
            rep.converged = true;
            break;
        }
        if (precond) precond->apply(r, z);
        else for (label i = 0; i < n; ++i) z[static_cast<std::size_t>(i)] = invD[static_cast<std::size_t>(i)] * r[static_cast<std::size_t>(i)];
        const double rzNew = dot(r, z);
        const double beta = rzNew / rz;
        rz = rzNew;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            p[u] = z[u] + beta * p[u];
        }
    }

    x = Field<double>(xx.begin(), xx.end());
    return rep;
}

SolverReport solveBiCGStab(const SparseMatrix& A, const Field<double>& b,
                           Field<double>& x, double tol, int maxIter)
{
    const label n = A.size();
    std::vector<double> xx(x.begin(), x.end());
    const auto diag = A.diagonal();

    std::vector<double> invD(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i)
    {
        const double d = diag[static_cast<std::size_t>(i)];
        invD[static_cast<std::size_t>(i)] = (d > 1e-300) ? 1.0 / d : 1.0;
    }

    std::vector<double> Ax(static_cast<std::size_t>(n), 0.0), r(static_cast<std::size_t>(n));
    A.product(xx, Ax);
    const std::vector<double> bb = bVec(b);
    for (label i = 0; i < n; ++i) r[static_cast<std::size_t>(i)] = bb[static_cast<std::size_t>(i)] - Ax[static_cast<std::size_t>(i)];

    SolverReport rep;
    rep.initialResidual = infNorm(r);
    const double bnorm = std::max(infNorm(bb), 1e-300);
    if (rep.initialResidual / bnorm < tol)
    {
        rep.converged = true;
        rep.finalResidual = rep.initialResidual;
        return rep;
    }

    const std::vector<double> r0 = r;
    // van der Vorst's preconditioned BiCGStab: p stays unconditioned,
    // v = A M^-1 p; z / sh are the transient M^-1 applications.
    std::vector<double> p(static_cast<std::size_t>(n)), v(static_cast<std::size_t>(n));
    std::vector<double> s(static_cast<std::size_t>(n)), z(static_cast<std::size_t>(n));
    std::vector<double> sh(static_cast<std::size_t>(n)), t(static_cast<std::size_t>(n));
    double rho = 1.0, alpha = 1.0, omega = 1.0;

    for (int it = 1; it <= maxIter; ++it)
    {
        const double rhoNew = dot(r0, r);
        if (std::abs(rhoNew) < 1e-300) break;
        const double beta = (rhoNew / rho) * (alpha / omega);
        rho = rhoNew;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            p[u] = r[u] + beta * (p[u] - omega * v[u]);
            z[u] = p[u] * invD[u];
        }
        A.product(z, v);

        const double denom = dot(r0, v);
        if (std::abs(denom) < 1e-300) break;
        alpha = rho / denom;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            xx[u] += alpha * z[u];
            s[u] = r[u] - alpha * v[u];
        }

        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            sh[u] = s[u] * invD[u];
        }
        A.product(sh, t);
        const double tDenom = dot(t, t);
        if (tDenom < 1e-300)
        {
            r = s;
            rep.iterations = it;
            rep.finalResidual = infNorm(r);
            rep.converged = rep.finalResidual / bnorm < tol;
            break;
        }
        omega = dot(t, s) / tDenom;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            xx[u] += omega * sh[u];
            r[u] = s[u] - omega * t[u];
        }

        rep.iterations = it;
        rep.finalResidual = infNorm(r);
        if (rep.finalResidual / bnorm < tol)
        {
            rep.converged = true;
            break;
        }
    }

    x = Field<double>(xx.begin(), xx.end());
    return rep;
}

// ---------------------------------------------------------------------------
// 5.490 (NATGM): ILU(0) preconditioner and right-preconditioned restarted
// GMRES on the native CSR matrix. Both are additive: CG / BiCGStab above are
// untouched, so the default paths stay bit for bit identical.
// ---------------------------------------------------------------------------

Ilu0Preconditioner::Ilu0Preconditioner(const SparseMatrix& A)
{
    n_ = A.size();
    rowStart_ = A.rowStart();
    cols_ = A.cols();
    lu_ = A.vals();
    diagPos_.assign(static_cast<std::size_t>(n_), -1);
    invDiag_.assign(static_cast<std::size_t>(n_), 1.0);
    valid_ = true;
    zeroPivots_ = 0;
    for (label i = 0; i < n_; ++i)
    {
        const std::size_t iu = static_cast<std::size_t>(i);
        const label rs = rowStart_[iu];
        const label re = rowStart_[iu + 1];
        label dp = -1;
        for (label k = rs; k < re; ++k)
            if (cols_[static_cast<std::size_t>(k)] == i)
            {
                dp = k;
                break;
            }
        diagPos_[iu] = dp;
        if (dp < 0)
        {
            valid_ = false;
            ++zeroPivots_;
            continue;
        }
        const double d = lu_[static_cast<std::size_t>(dp)];
        if (!(std::abs(d) > 1e-300) || !std::isfinite(d))
        {
            valid_ = false;
            ++zeroPivots_;
            continue;
        }
        invDiag_[iu] = 1.0 / d;
    }
    if (!valid_) return;

    for (label i = 0; i < n_; ++i)
    {
        const std::size_t iu = static_cast<std::size_t>(i);
        const label rs = rowStart_[iu];
        const label re = rowStart_[iu + 1];
        const label dip = diagPos_[iu];
        for (label k = rs; k < dip; ++k)
        {
            const label c = cols_[static_cast<std::size_t>(k)];
            const std::size_t cu = static_cast<std::size_t>(c);
            const label dk = diagPos_[cu];
            if (dk < 0)
            {
                valid_ = false;
                ++zeroPivots_;
                return;
            }
            const double piv = lu_[static_cast<std::size_t>(dk)];
            if (!(std::abs(piv) > 1e-300) || !std::isfinite(piv))
            {
                valid_ = false;
                ++zeroPivots_;
                return;
            }
            const double lik = lu_[static_cast<std::size_t>(k)] / piv;
            lu_[static_cast<std::size_t>(k)] = lik;
            if (lik == 0.0) continue;
            const label cre = rowStart_[cu + 1];
            for (label kk = dk + 1; kk < cre; ++kk)
            {
                const label j = cols_[static_cast<std::size_t>(kk)];
                const auto it = std::lower_bound(
                    cols_.begin() + static_cast<std::ptrdiff_t>(k + 1),
                    cols_.begin() + static_cast<std::ptrdiff_t>(re), j);
                if (it != cols_.begin() + static_cast<std::ptrdiff_t>(re)
                    && *it == j)
                {
                    const std::size_t pos =
                        static_cast<std::size_t>(it - cols_.begin());
                    lu_[pos] -= lik * lu_[static_cast<std::size_t>(kk)];
                }
            }
        }
    }
    // an update may have zeroed a later diagonal even when its original
    // value was fine; validate the final U diagonals before declaring valid
    for (label i = 0; i < n_; ++i)
    {
        const std::size_t iu = static_cast<std::size_t>(i);
        const double d = lu_[static_cast<std::size_t>(diagPos_[iu])];
        if (!(std::abs(d) > 1e-300) || !std::isfinite(d))
        {
            valid_ = false;
            ++zeroPivots_;
        }
    }
}

void Ilu0Preconditioner::apply(const std::vector<double>& r,
                               std::vector<double>& z) const
{
    const std::size_t n = static_cast<std::size_t>(n_);
    z.assign(n, 0.0);
    if (!valid_)
    {
        const std::size_t m = std::min(r.size(), n);
        for (std::size_t i = 0; i < m; ++i) z[i] = invDiag_[i] * r[i];
        return;
    }
    std::vector<double> y(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        double s = r[i];
        const label rs = rowStart_[i];
        const label dip = diagPos_[i];
        for (label k = rs; k < dip; ++k)
            s -= lu_[static_cast<std::size_t>(k)]
               * y[static_cast<std::size_t>(cols_[static_cast<std::size_t>(k)])];
        y[i] = s;
    }
    for (label ii = n_ - 1; ii >= 0; --ii)
    {
        const std::size_t iu = static_cast<std::size_t>(ii);
        double s = y[iu];
        const label re = rowStart_[iu + 1];
        for (label k = diagPos_[iu] + 1; k < re; ++k)
            s -= lu_[static_cast<std::size_t>(k)]
               * z[static_cast<std::size_t>(cols_[static_cast<std::size_t>(k)])];
        z[iu] = s / lu_[static_cast<std::size_t>(diagPos_[iu])];
    }
}

SolverReport solveGMRES(const SparseMatrix& A, const Field<double>& b,
                        Field<double>& x, double tol, int maxIter,
                        int restart, const Preconditioner* precond)
{
    const label n = A.size();
    SolverReport rep;
    if (n <= 0)
    {
        rep.converged = true;
        return rep;
    }
    std::vector<double> xx(x.begin(), x.end());
    const std::vector<double> bb = bVec(b);
    const std::size_t nn = static_cast<std::size_t>(n);

    std::vector<double> invD;
    if (!precond)
    {
        const auto diag = A.diagonal();
        invD.resize(nn);
        for (label i = 0; i < n; ++i)
        {
            const double d = diag[static_cast<std::size_t>(i)];
            invD[static_cast<std::size_t>(i)] =
                (std::abs(d) > 1e-300) ? 1.0 / d : 1.0;
        }
    }
    const auto applyM = [&](const std::vector<double>& r,
                            std::vector<double>& z) {
        if (precond)
        {
            precond->apply(r, z);
            z.resize(nn, 0.0);
        }
        else
        {
            z.resize(nn);
            for (std::size_t i = 0; i < nn; ++i) z[i] = invD[i] * r[i];
        }
    };
    const auto norm2 = [](const std::vector<double>& v) {
        return std::sqrt(dot(v, v));
    };

    std::vector<double> Ax(nn, 0.0), r(nn, 0.0);
    A.product(xx, Ax);
    for (std::size_t i = 0; i < nn; ++i) r[i] = bb[i] - Ax[i];
    rep.initialResidual = infNorm(r);
    const double bnorm2 = std::max(norm2(bb), 1e-300);
    if (norm2(r) <= tol * bnorm2)
    {
        rep.converged = true;
        rep.finalResidual = rep.initialResidual;
        return rep;
    }

    const int m = std::max(1, restart);
    const std::size_t mu = static_cast<std::size_t>(m);
    std::vector<std::vector<double>> V(
        mu + 1, std::vector<double>(nn, 0.0));
    std::vector<double> H((mu + 1) * mu, 0.0);
    std::vector<double> cs(mu, 0.0), sn(mu, 0.0);
    std::vector<double> g(mu + 1, 0.0), y(mu, 0.0);
    std::vector<double> w(nn, 0.0), z(nn, 0.0), u(nn, 0.0);

    int totalIters = 0;
    bool converged = false;
    while (totalIters < maxIter && !converged)
    {
        const double beta = norm2(r);
        if (beta <= tol * bnorm2)
        {
            converged = true;
            break;
        }
        for (std::size_t i = 0; i < nn; ++i) V[0][i] = r[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        std::fill(H.begin(), H.end(), 0.0);
        int used = 0;
        for (; used < m && totalIters < maxIter; ++used)
        {
            const std::size_t k = static_cast<std::size_t>(used);
            applyM(V[k], z);
            A.product(z, w);
            // modified Gram-Schmidt with one reorthogonalisation pass
            for (int pass = 0; pass < 2; ++pass)
                for (std::size_t j = 0; j <= k; ++j)
                {
                    const double h = dot(w, V[j]);
                    H[j * mu + k] += h;
                    for (std::size_t i = 0; i < nn; ++i) w[i] -= h * V[j][i];
                }
            const double hnext = norm2(w);
            H[(k + 1) * mu + k] = hnext;
            if (hnext > 1e-300)
                for (std::size_t i = 0; i < nn; ++i) V[k + 1][i] = w[i] / hnext;
            else
                for (std::size_t i = 0; i < nn; ++i) V[k + 1][i] = 0.0;
            for (std::size_t j = 0; j < k; ++j)
            {
                const double h1 = H[j * mu + k];
                const double h2 = H[(j + 1) * mu + k];
                H[j * mu + k] = cs[j] * h1 + sn[j] * h2;
                H[(j + 1) * mu + k] = -sn[j] * h1 + cs[j] * h2;
            }
            const double a = H[k * mu + k];
            const double b2 = H[(k + 1) * mu + k];
            const double rr = std::hypot(a, b2);
            if (rr <= 1e-300)
            {
                cs[k] = 1.0;
                sn[k] = 0.0;
            }
            else
            {
                cs[k] = a / rr;
                sn[k] = b2 / rr;
            }
            H[k * mu + k] = cs[k] * a + sn[k] * b2;
            H[(k + 1) * mu + k] = 0.0;
            g[k + 1] = -sn[k] * g[k];
            g[k] = cs[k] * g[k];
            ++totalIters;
            rep.iterations = totalIters;
            if (std::abs(g[k + 1]) <= tol * bnorm2 || hnext <= 1e-300)
            {
                ++used; // the loop's own increment is skipped by the break
                break;
            }
        }
        // solve the upper-triangular least-squares system for this restart
        std::fill(y.begin(), y.end(), 0.0);
        for (int i = used - 1; i >= 0; --i)
        {
            const std::size_t iu = static_cast<std::size_t>(i);
            double s = g[iu];
            for (int j = i + 1; j < used; ++j)
                s -= H[iu * mu + static_cast<std::size_t>(j)]
                   * y[static_cast<std::size_t>(j)];
            const double d = H[iu * mu + iu];
            y[iu] = (std::abs(d) > 1e-300) ? s / d : 0.0;
        }
        std::fill(u.begin(), u.end(), 0.0);
        for (int j = 0; j < used; ++j)
            for (std::size_t i = 0; i < nn; ++i)
                u[i] += V[static_cast<std::size_t>(j)][i]
                      * y[static_cast<std::size_t>(j)];
        applyM(u, z);
        for (std::size_t i = 0; i < nn; ++i) xx[i] += z[i];
        // true residual at the end of the restart
        A.product(xx, Ax);
        for (std::size_t i = 0; i < nn; ++i) r[i] = bb[i] - Ax[i];
        rep.finalResidual = infNorm(r);
        if (norm2(r) <= tol * bnorm2) converged = true;
    }
    if (converged)
    {
        A.product(xx, Ax);
        std::vector<double> rr(nn, 0.0);
        for (std::size_t i = 0; i < nn; ++i) rr[i] = bb[i] - Ax[i];
        rep.finalResidual = infNorm(rr);
    }
    rep.converged = converged;
    x = Field<double>(xx.begin(), xx.end());
    return rep;
}

const char* eigenBackendName()
{
#ifdef CHFLOW_WITH_EIGEN
    return "eigen";
#else
    return "none";
#endif
}

SolverReport solveWithBackend(const SparseMatrix& A, const Field<double>& b,
                              Field<double>& x, double tol, int maxIter,
                              LinearBackend backend)
{
    if (backend == LinearBackend::Native)
    {
        // Preserve the exact native behaviour: a symmetric-marked matrix is
        // not known here, so match fvMatrix's default (BiCGStab, which handles
        // both symmetric and non-symmetric systems) unless the caller picked
        // CG through the regular entry points.
        return solveBiCGStab(A, b, x, tol, maxIter);
    }

    if (backend == LinearBackend::Eigen)
    {
#ifdef CHFLOW_WITH_EIGEN
    const label n = A.size();
    Eigen::SparseMatrix<double, Eigen::RowMajor> mat(n, n);
    using Triplet = Eigen::Triplet<double>;
    std::vector<Triplet> triplets;
    triplets.reserve(static_cast<std::size_t>(A.vals().size())
                     + static_cast<std::size_t>(n));
    for (label r = 0; r < n; ++r)
    {
        const label b0 = A.rowStart()[static_cast<std::size_t>(r)];
        const label b1 = A.rowStart()[static_cast<std::size_t>(r + 1)];
        for (label k = b0; k < b1; ++k)
            triplets.emplace_back(r, A.cols()[static_cast<std::size_t>(k)],
                                  A.vals()[static_cast<std::size_t>(k)]);
    }
    mat.setFromTriplets(triplets.begin(), triplets.end());
    mat.makeCompressed();

    Eigen::VectorXd rhs(n), sol(n);
    const std::vector<double> bb = bVec(b);
    for (label i = 0; i < n; ++i) rhs[static_cast<Eigen::Index>(i)] = bb[static_cast<std::size_t>(i)];
    for (label i = 0; i < n; ++i)
        sol[static_cast<Eigen::Index>(i)] = (i < static_cast<label>(x.size()))
            ? x[static_cast<std::size_t>(i)] : 0.0;

    Eigen::BiCGSTAB<Eigen::SparseMatrix<double, Eigen::RowMajor>, Eigen::IncompleteLUT<double>> solver;
    solver.setTolerance(tol);
    solver.setMaxIterations(maxIter);
    solver.compute(mat);
    sol = solver.solve(rhs);

    std::vector<double> xx(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) xx[static_cast<std::size_t>(i)] = sol[static_cast<Eigen::Index>(i)];
    // Measure the residual of the returned solution against the same assembled
    // CSR the native path solved (Eigen's own `error()` is a relative estimate
    // in its own norm, not the inf-norm the SolverReport contract reports).
    std::vector<double> ax(static_cast<std::size_t>(n), 0.0);
    A.product(xx, ax);
    double residual = 0.0, bnorm = 0.0;
    for (label i = 0; i < n; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        residual = std::max(residual, std::abs(bb[u] - ax[u]));
        bnorm = std::max(bnorm, std::abs(bb[u]));
    }
    x = Field<double>(xx.begin(), xx.end());
    SolverReport rep;
    rep.iterations = solver.iterations();
    rep.finalResidual = residual;
    rep.initialResidual = bnorm;
    rep.converged = (solver.info() == Eigen::Success)
                    && (residual / std::max(bnorm, 1e-300) < tol);
    return rep;
#else
    cfFatal("solveWithBackend: Eigen backend requested but CHFLOW_WITH_EIGEN "
            "was not compiled in");
#endif
    }

    if (backend == LinearBackend::PETSc)
    {
#ifdef CHFLOW_WITH_PETSC
        // PETSc's sequential AIJ matrix + GMRES with ILU (or Jacobi when ILU
        // is unavailable) solves the identical assembled CSR system. PETSc is
        // initialised once and left alive for the process lifetime; a solver
        // app is responsible for calling PetscInitialize before reaching here.
        const label n = A.size();
        const PetscInt pn = static_cast<PetscInt>(n);
        Mat M;
        // Exact per-row preallocation from the CSR rowStart census; passing
        // 0/nullptr makes every real-library insertion raise "new nonzero
        // caused a malloc" (the stub-free path needs the true row counts).
        std::vector<PetscInt> dnnz(static_cast<std::size_t>(n), 0);
        for (label r = 0; r < n; ++r)
        {
            dnnz[static_cast<std::size_t>(r)] = static_cast<PetscInt>(
                A.rowStart()[static_cast<std::size_t>(r + 1)]
                - A.rowStart()[static_cast<std::size_t>(r)]);
        }
        PetscErrorCode ierr = MatCreateSeqAIJ(PETSC_COMM_SELF, pn, pn, 0, dnnz.data(), &M);
        CHKERRABORT(PETSC_COMM_SELF, ierr);
        // Row nnz counts, then the CSR values/colindices.
        // Assemble through explicit (row, col, value) triplets, which is
        // portable across PETSc versions and matches the CSR exactly.
        for (label r = 0; r < n; ++r)
        {
            const label b0 = A.rowStart()[static_cast<std::size_t>(r)];
            const label b1 = A.rowStart()[static_cast<std::size_t>(r + 1)];
            for (label k = b0; k < b1; ++k)
            {
                // PetscInt may be 32-bit while cf::label is 64-bit: convert
                // explicitly so the triplet assembly is width-agnostic.
                const PetscInt prow = static_cast<PetscInt>(r);
                const PetscInt col = static_cast<PetscInt>(A.cols()[static_cast<std::size_t>(k)]);
                const PetscScalar val = A.vals()[static_cast<std::size_t>(k)];
                ierr = MatSetValues(M, 1, &prow, 1, &col, &val, ADD_VALUES);
                CHKERRABORT(PETSC_COMM_SELF, ierr);
            }
        }
        ierr = MatAssemblyBegin(M, MAT_FINAL_ASSEMBLY); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = MatAssemblyEnd(M, MAT_FINAL_ASSEMBLY); CHKERRABORT(PETSC_COMM_SELF, ierr);

        Vec rhs, sol;
        ierr = MatCreateVecs(M, &rhs, &sol); CHKERRABORT(PETSC_COMM_SELF, ierr);
        const std::vector<double> bb = bVec(b);
        for (label i = 0; i < n; ++i)
        {
            // Width-agnostic index conversion (PetscInt may be 32-bit).
            const PetscInt pi = static_cast<PetscInt>(i);
            const PetscScalar v = bb[static_cast<std::size_t>(i)];
            ierr = VecSetValues(rhs, 1, &pi, &v, INSERT_VALUES); CHKERRABORT(PETSC_COMM_SELF, ierr);
            ierr = VecSetValue(sol, static_cast<PetscInt>(i),
                               (i < static_cast<label>(x.size())) ? x[static_cast<std::size_t>(i)] : 0.0,
                               INSERT_VALUES);
            CHKERRABORT(PETSC_COMM_SELF, ierr);
        }
        ierr = VecAssemblyBegin(rhs); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = VecAssemblyEnd(rhs); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = VecAssemblyBegin(sol); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = VecAssemblyEnd(sol); CHKERRABORT(PETSC_COMM_SELF, ierr);

        KSP ksp;
        ierr = KSPCreate(PETSC_COMM_SELF, &ksp); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = KSPSetOperators(ksp, M, M); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = KSPSetType(ksp, KSPGMRES); CHKERRABORT(PETSC_COMM_SELF, ierr);
        PC pc;
        ierr = KSPGetPC(ksp, &pc); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = PCSetType(pc, PCILU); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = KSPSetTolerances(ksp, static_cast<PetscReal>(tol), PETSC_DEFAULT,
                                PETSC_DEFAULT, static_cast<PetscInt>(maxIter));
        CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = KSPSolve(ksp, rhs, sol); CHKERRABORT(PETSC_COMM_SELF, ierr);

        PetscInt its = 0;
        KSPConvergedReason reason;
        ierr = KSPGetIterationNumber(ksp, &its); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = KSPGetConvergedReason(ksp, &reason); CHKERRABORT(PETSC_COMM_SELF, ierr);

        const PetscScalar* solArr = nullptr;
        ierr = VecGetArrayRead(sol, &solArr); CHKERRABORT(PETSC_COMM_SELF, ierr);
        std::vector<double> xx(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) xx[static_cast<std::size_t>(i)] = solArr[i];
        ierr = VecRestoreArrayRead(sol, &solArr); CHKERRABORT(PETSC_COMM_SELF, ierr);

        std::vector<double> ax(static_cast<std::size_t>(n), 0.0);
        A.product(xx, ax);
        double residual = 0.0, bnorm = 0.0;
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            residual = std::max(residual, std::abs(bb[u] - ax[u]));
            bnorm = std::max(bnorm, std::abs(bb[u]));
        }
        x = Field<double>(xx.begin(), xx.end());
        SolverReport rep;
        rep.iterations = static_cast<int>(its);
        rep.finalResidual = residual;
        rep.initialResidual = bnorm;
        rep.converged = (reason > 0)
                        && (residual / std::max(bnorm, 1e-300) < tol);

        ierr = KSPDestroy(&ksp); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = VecDestroy(&rhs); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = VecDestroy(&sol); CHKERRABORT(PETSC_COMM_SELF, ierr);
        ierr = MatDestroy(&M); CHKERRABORT(PETSC_COMM_SELF, ierr);
        return rep;
#else
        cfFatal("solveWithBackend: PETSc backend requested but CHFLOW_WITH_PETSC "
                "was not compiled in");
#endif
    }

    cfFatal("solveWithBackend: unknown backend requested");
}

const char* petscBackendName()
{
#ifdef CHFLOW_WITH_PETSC
    return "petsc";
#else
    return "none";
#endif
}

} // namespace cf
