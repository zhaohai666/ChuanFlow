// 5.479 (IMP3D): restart-GMRES + line-searched Newton on a matrix-free
// residual. See ImplicitSolver.h for what the kernel does and does not claim.
// The GMRES is the textbook restarted algorithm (Saad & Schultz 1986; Saad,
// Iterative Methods for Sparse Linear Systems, 2nd ed., Alg. 6.9/6.12):
// Arnoldi with modified Gram-Schmidt reorthogonalised once, Givens rotations
// to track the residual norm without forming the solution, left preconditioning
// by the caller's diagonal. No third-party dependency is pulled in: the whole
// linear algebra here is a handful of loops over scalar vectors.

#include "cf/fvm/ImplicitSolver.h"

#include <algorithm>
#include <cmath>
#include <new>

namespace cf::implicit
{

namespace
{

scalar norm2(const std::vector<scalar>& v)
{
    scalar s = 0.0;
    for (const scalar a : v) s += a * a;
    return std::sqrt(s);
}

scalar dot(const std::vector<scalar>& a, const std::vector<scalar>& b)
{
    scalar s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

scalar maxAbs(const std::vector<scalar>& v)
{
    scalar m = 0.0;
    for (const scalar a : v) m = std::max(m, std::abs(a));
    return m;
}

/// Linear solve A dx = -f at fixed Newton point x, A = df/dx approximated by the
/// central difference (f(x + eps v) - f(x - eps v)) / (2 eps). Left-preconditioned
/// with the supplied diagonal. Returns true only when the preconditioned linear
/// residual reaches controls.gmresTol relative to its initial value.
bool gmresSolve(const ResidualFn& residual, const Controls& c,
                const std::vector<scalar>& x, const std::vector<scalar>& f,
                const std::vector<scalar>& diag, std::vector<scalar>& dx,
                int& totalIters, std::string& why)
{
    const std::size_t n = x.size();
    dx.assign(n, 0.0);

    // Jacobian-vector product in the caller's scaled coordinates. The step
    // scales with the direction so the perturbed state moves by at most 1e-6
    // of its own scale -- inside the linear regime, far above round-off after
    // the central difference divides by 2 eps.
    auto jvp = [&](const std::vector<scalar>& v, std::vector<scalar>& Av) -> bool
    {
        Av.assign(n, 0.0);
        const scalar vmax = maxAbs(v);
        if (!(vmax > 0.0)) return true;
        if (!std::isfinite(vmax)) return false;
        const scalar eps = 1.0e-6 / vmax;
        std::vector<scalar> xp(n), xm(n), fp, fm;
        for (std::size_t i = 0; i < n; ++i)
        {
            xp[i] = x[i] + eps * v[i];
            xm[i] = x[i] - eps * v[i];
        }
        if (!residual(xp, fp)) return false;
        if (!residual(xm, fm)) return false;
        for (std::size_t i = 0; i < n; ++i)
        {
            const scalar d = (fp[i] - fm[i]) / (2.0 * eps);
            if (!std::isfinite(d)) return false;
            Av[i] = d;
        }
        return true;
    };

    // Left-preconditioned operator: y = M^-1 A v.
    auto matvec = [&](const std::vector<scalar>& v, std::vector<scalar>& y) -> bool
    {
        if (!jvp(v, y)) return false;
        for (std::size_t i = 0; i < n; ++i) y[i] /= diag[i];
        return true;
    };

    // rhs b = -M^-1 f
    std::vector<scalar> b(n);
    for (std::size_t i = 0; i < n; ++i) b[i] = -f[i] / diag[i];
    const scalar beta0 = norm2(b);
    if (!std::isfinite(beta0))
    {
        why = "non-finite right-hand side";
        return false;
    }
    if (beta0 == 0.0) return true;

    const int m = std::max(1, std::min<int>(c.gmresRestart, static_cast<int>(n)));
    std::vector<std::vector<scalar>> V(static_cast<std::size_t>(m) + 1,
                                       std::vector<scalar>(n, 0.0));
    std::vector<scalar> H(static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(m), 0.0);
    std::vector<scalar> cs(static_cast<std::size_t>(m), 0.0), sn(static_cast<std::size_t>(m), 0.0);
    std::vector<scalar> g(static_cast<std::size_t>(m + 1), 0.0);
    std::vector<scalar> w(n), Av(n);

    auto Hat = [&](int i, int j) -> scalar&
    {
        return H[static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * static_cast<std::size_t>(m + 1)];
    };

    scalar beta = beta0;
    int restarts = 0;
    while (totalIters < c.gmresMax)
    {
        for (std::size_t i = 0; i < n; ++i) V[0][i] = b[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        std::fill(cs.begin(), cs.end(), 0.0);
        std::fill(sn.begin(), sn.end(), 0.0);
        std::fill(H.begin(), H.end(), 0.0);

        int k = 0; // number of Arnoldi columns used in this cycle
        bool breakdown = false;
        for (int j = 0; j < m && totalIters < c.gmresMax; ++j)
        {
            if (!matvec(V[static_cast<std::size_t>(j)], w))
            {
                why = "Jacobian-vector product failed on a non-physical trial state";
                return false;
            }
            // modified Gram-Schmidt, reorthogonalised once
            for (int i = 0; i <= j; ++i)
            {
                const scalar h = dot(w, V[static_cast<std::size_t>(i)]);
                Hat(i, j) = h;
                for (std::size_t q = 0; q < n; ++q) w[q] -= h * V[static_cast<std::size_t>(i)][q];
            }
            for (int i = 0; i <= j; ++i)
            {
                const scalar h = dot(w, V[static_cast<std::size_t>(i)]);
                Hat(i, j) += h;
                for (std::size_t q = 0; q < n; ++q) w[q] -= h * V[static_cast<std::size_t>(i)][q];
            }
            const scalar hnext = norm2(w);
            Hat(j + 1, j) = hnext;
            if (!(hnext > 0.0) || !std::isfinite(hnext))
                breakdown = true;
            else
                for (std::size_t q = 0; q < n; ++q) V[static_cast<std::size_t>(j) + 1][q] = w[q] / hnext;

            // apply previous Givens rotations to the new column
            for (int i = 0; i < j; ++i)
            {
                const scalar a = Hat(i, j), d = Hat(i + 1, j);
                Hat(i, j) = cs[static_cast<std::size_t>(i)] * a + sn[static_cast<std::size_t>(i)] * d;
                Hat(i + 1, j) = -sn[static_cast<std::size_t>(i)] * a + cs[static_cast<std::size_t>(i)] * d;
            }
            const scalar a = Hat(j, j), d = Hat(j + 1, j);
            const scalar den = std::hypot(a, d);
            if (!(den > 0.0) || !std::isfinite(den))
            {
                cs[static_cast<std::size_t>(j)] = 1.0;
                sn[static_cast<std::size_t>(j)] = 0.0;
            }
            else
            {
                cs[static_cast<std::size_t>(j)] = a / den;
                sn[static_cast<std::size_t>(j)] = d / den;
                Hat(j, j) = den;
                Hat(j + 1, j) = 0.0;
            }
            const scalar gj = g[static_cast<std::size_t>(j)];
            g[static_cast<std::size_t>(j)] = cs[static_cast<std::size_t>(j)] * gj;
            g[static_cast<std::size_t>(j) + 1] = -sn[static_cast<std::size_t>(j)] * gj;
            ++totalIters;
            k = j + 1;

            const scalar linRes = std::abs(g[static_cast<std::size_t>(j) + 1]);
            if (!std::isfinite(linRes))
            {
                why = "GMRES residual became non-finite";
                return false;
            }
            if (linRes <= c.gmresTol * beta0 || breakdown) break;
        }

        // back substitution on the upper-triangular k x k block
        std::vector<scalar> y(static_cast<std::size_t>(k), 0.0);
        for (int i = k - 1; i >= 0; --i)
        {
            scalar s = g[static_cast<std::size_t>(i)];
            for (int j = i + 1; j < k; ++j) s -= Hat(i, j) * y[static_cast<std::size_t>(j)];
            const scalar piv = Hat(i, i);
            if (!(std::abs(piv) > 0.0) || !std::isfinite(piv))
            {
                why = "singular Hessenberg block in GMRES";
                return false;
            }
            y[static_cast<std::size_t>(i)] = s / piv;
        }
        for (int i = 0; i < k; ++i)
            for (std::size_t q = 0; q < n; ++q) dx[q] += y[static_cast<std::size_t>(i)] * V[static_cast<std::size_t>(i)][q];

        if (std::abs(g[static_cast<std::size_t>(k)]) <= c.gmresTol * beta0) return true;

        // restart: the true linear residual of the accumulated dx. One extra
        // Jacobian-vector product makes the restart honest instead of trusting
        // the Givens estimate across a changed basis.
        ++restarts;
        if (restarts > c.gmresMax) break;
        if (!matvec(dx, Av))
        {
            why = "Jacobian-vector product failed on the GMRES restart";
            return false;
        }
        for (std::size_t i = 0; i < n; ++i) b[i] = (-f[i] / diag[i]) - Av[i];
        beta = norm2(b);
        if (!std::isfinite(beta))
        {
            why = "non-finite linear residual on the GMRES restart";
            return false;
        }
        if (beta <= c.gmresTol * beta0) return true;
    }
    why = "GMRES did not reach its tolerance within gmresMax";
    return false;
}

} // namespace

// 5.488 (IMPPC): restarted GMRES with a general left preconditioner
// (z = M^-1 r, applied by the caller's callback). The diagonal path above is
// left bit-for-bit untouched; this copy differs only in how M^-1 is applied:
// the right-hand side and every Arnoldi matvec go through `apply`.
namespace
{

bool gmresSolvePrecond(const ResidualFn& residual, const Controls& c,
                       const std::vector<scalar>& x,
                       const std::vector<scalar>& f,
                       const PrecondApplyFn& apply,
                       std::vector<scalar>& dx, int& totalIters,
                       std::string& why)
{
    const std::size_t n = x.size();
    dx.assign(n, 0.0);

    auto jvp = [&](const std::vector<scalar>& v, std::vector<scalar>& Av) -> bool
    {
        Av.assign(n, 0.0);
        const scalar vmax = maxAbs(v);
        if (!(vmax > 0.0)) return true;
        if (!std::isfinite(vmax)) return false;
        const scalar eps = 1.0e-6 / vmax;
        std::vector<scalar> xp(n), xm(n), fp, fm;
        for (std::size_t i = 0; i < n; ++i)
        {
            xp[i] = x[i] + eps * v[i];
            xm[i] = x[i] - eps * v[i];
        }
        if (!residual(xp, fp)) return false;
        if (!residual(xm, fm)) return false;
        for (std::size_t i = 0; i < n; ++i)
        {
            const scalar d = (fp[i] - fm[i]) / (2.0 * eps);
            if (!std::isfinite(d)) return false;
            Av[i] = d;
        }
        return true;
    };

    auto matvec = [&](const std::vector<scalar>& v, std::vector<scalar>& y) -> bool
    {
        std::vector<scalar> Av;
        if (!jvp(v, Av)) return false;
        if (!apply(Av, y)) return false;
        if (y.size() != n) return false;
        for (const scalar a : y)
            if (!std::isfinite(a)) return false;
        return true;
    };

    std::vector<scalar> b(n), negf(n);
    for (std::size_t i = 0; i < n; ++i) negf[i] = -f[i];
    if (!apply(negf, b)) return false;
    if (b.size() != n) return false;
    const scalar beta0 = norm2(b);
    if (!std::isfinite(beta0))
    {
        why = "non-finite right-hand side";
        return false;
    }
    if (beta0 == 0.0) return true;

    const int m = std::max(1, std::min<int>(c.gmresRestart, static_cast<int>(n)));
    std::vector<std::vector<scalar>> V(static_cast<std::size_t>(m) + 1,
                                       std::vector<scalar>(n, 0.0));
    std::vector<scalar> H(static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(m), 0.0);
    std::vector<scalar> cs(static_cast<std::size_t>(m), 0.0), sn(static_cast<std::size_t>(m), 0.0);
    std::vector<scalar> g(static_cast<std::size_t>(m + 1), 0.0);
    std::vector<scalar> w(n), Av(n);

    auto Hat = [&](int i, int j) -> scalar&
    {
        return H[static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * static_cast<std::size_t>(m + 1)];
    };

    scalar beta = beta0;
    int restarts = 0;
    while (totalIters < c.gmresMax)
    {
        for (std::size_t i = 0; i < n; ++i) V[0][i] = b[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        std::fill(cs.begin(), cs.end(), 0.0);
        std::fill(sn.begin(), sn.end(), 0.0);
        std::fill(H.begin(), H.end(), 0.0);

        int k = 0;
        bool breakdown = false;
        for (int j = 0; j < m && totalIters < c.gmresMax; ++j)
        {
            if (!matvec(V[static_cast<std::size_t>(j)], w))
            {
                why = "Jacobian-vector product failed on a non-physical trial state";
                return false;
            }
            for (int i = 0; i <= j; ++i)
            {
                const scalar h = dot(w, V[static_cast<std::size_t>(i)]);
                Hat(i, j) = h;
                for (std::size_t q = 0; q < n; ++q) w[q] -= h * V[static_cast<std::size_t>(i)][q];
            }
            for (int i = 0; i <= j; ++i)
            {
                const scalar h = dot(w, V[static_cast<std::size_t>(i)]);
                Hat(i, j) += h;
                for (std::size_t q = 0; q < n; ++q) w[q] -= h * V[static_cast<std::size_t>(i)][q];
            }
            const scalar hnext = norm2(w);
            Hat(j + 1, j) = hnext;
            if (!(hnext > 0.0) || !std::isfinite(hnext))
                breakdown = true;
            else
                for (std::size_t q = 0; q < n; ++q) V[static_cast<std::size_t>(j) + 1][q] = w[q] / hnext;

            for (int i = 0; i < j; ++i)
            {
                const scalar a = Hat(i, j), d = Hat(i + 1, j);
                Hat(i, j) = cs[static_cast<std::size_t>(i)] * a + sn[static_cast<std::size_t>(i)] * d;
                Hat(i + 1, j) = -sn[static_cast<std::size_t>(i)] * a + cs[static_cast<std::size_t>(i)] * d;
            }
            const scalar a = Hat(j, j), d = Hat(j + 1, j);
            const scalar den = std::hypot(a, d);
            if (!(den > 0.0) || !std::isfinite(den))
            {
                cs[static_cast<std::size_t>(j)] = 1.0;
                sn[static_cast<std::size_t>(j)] = 0.0;
            }
            else
            {
                cs[static_cast<std::size_t>(j)] = a / den;
                sn[static_cast<std::size_t>(j)] = d / den;
                Hat(j, j) = den;
                Hat(j + 1, j) = 0.0;
            }
            const scalar gj = g[static_cast<std::size_t>(j)];
            g[static_cast<std::size_t>(j)] = cs[static_cast<std::size_t>(j)] * gj;
            g[static_cast<std::size_t>(j) + 1] = -sn[static_cast<std::size_t>(j)] * gj;
            ++totalIters;
            k = j + 1;

            const scalar linRes = std::abs(g[static_cast<std::size_t>(j) + 1]);
            if (!std::isfinite(linRes))
            {
                why = "GMRES residual became non-finite";
                return false;
            }
            if (linRes <= c.gmresTol * beta0 || breakdown) break;
        }

        std::vector<scalar> y(static_cast<std::size_t>(k), 0.0);
        for (int i = k - 1; i >= 0; --i)
        {
            scalar s = g[static_cast<std::size_t>(i)];
            for (int j = i + 1; j < k; ++j) s -= Hat(i, j) * y[static_cast<std::size_t>(j)];
            const scalar piv = Hat(i, i);
            if (!(std::abs(piv) > 0.0) || !std::isfinite(piv))
            {
                why = "singular Hessenberg block in GMRES";
                return false;
            }
            y[static_cast<std::size_t>(i)] = s / piv;
        }
        for (int i = 0; i < k; ++i)
            for (std::size_t q = 0; q < n; ++q) dx[q] += y[static_cast<std::size_t>(i)] * V[static_cast<std::size_t>(i)][q];

        if (std::abs(g[static_cast<std::size_t>(k)]) <= c.gmresTol * beta0) return true;

        ++restarts;
        if (restarts > c.gmresMax) break;
        if (!jvp(dx, Av))
        {
            why = "Jacobian-vector product failed on the GMRES restart";
            return false;
        }
        std::vector<scalar> rhs(n);
        for (std::size_t i = 0; i < n; ++i) rhs[i] = -f[i] - Av[i];
        if (!apply(rhs, b))
        {
            why = "preconditioner application failed on the GMRES restart";
            return false;
        }
        beta = norm2(b);
        if (!std::isfinite(beta))
        {
            why = "non-finite linear residual on the GMRES restart";
            return false;
        }
        if (beta <= c.gmresTol * beta0) return true;
    }
    why = "GMRES did not reach its tolerance within gmresMax";
    return false;
}

} // namespace

Report solve(const Controls& c, const ResidualFn& residual,
             const PrecondSetupFn& setup, const PrecondApplyFn& apply,
             std::vector<scalar>& x)
{
    Report rep;
    const std::size_t n = x.size();
    std::vector<scalar> f, ftrial, dx, xtrial;
    if (!residual(x, f))
    {
        rep.failure = "initial residual evaluation failed";
        return rep;
    }
    rep.initialResidual = norm2(f);
    scalar fnorm = rep.initialResidual;
    if (!std::isfinite(fnorm))
    {
        rep.failure = "initial residual is not finite";
        return rep;
    }
    if (fnorm <= c.newtonTol)
    {
        rep.converged = true;
        rep.finalResidual = fnorm;
        return rep;
    }

    for (int it = 1; it <= c.maxNewton; ++it)
    {
        if (!setup(x))
        {
            rep.failure = "preconditioner setup failed";
            break;
        }
        dx.assign(n, 0.0);
        std::string why;
        if (!gmresSolvePrecond(residual, c, x, f, apply, dx, rep.gmresIters, why))
        {
            rep.failure = "linear solve: " + why;
            break;
        }

        scalar alpha = 1.0;
        bool accepted = false;
        for (int ls = 0; ls <= c.lineSearchMax; ++ls)
        {
            xtrial.resize(n);
            for (std::size_t i = 0; i < n; ++i) xtrial[i] = x[i] + alpha * dx[i];
            if (residual(xtrial, ftrial))
            {
                const scalar nf = norm2(ftrial);
                if (std::isfinite(nf)
                    && (nf <= (1.0 - 1.0e-4 * alpha) * fnorm || nf <= c.newtonTol))
                {
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted)
        {
            rep.failure = "line search could not reduce the residual";
            break;
        }
        x.swap(xtrial);
        f.swap(ftrial);
        fnorm = norm2(f);
        rep.newtonIters = it;
        if (fnorm <= c.newtonTol)
        {
            rep.converged = true;
            break;
        }
    }
    rep.finalResidual = fnorm;
    if (!rep.converged && rep.failure.empty())
        rep.failure = "Newton did not reach newtonTol within maxNewton";
    return rep;
}

Report solve(const Controls& c, const ResidualFn& residual, const PrecondFn& precond,
             std::vector<scalar>& x)
{
    Report rep;
    const std::size_t n = x.size();
    std::vector<scalar> f, ftrial, diag, dx, xtrial;
    if (!residual(x, f))
    {
        rep.failure = "initial residual evaluation failed";
        return rep;
    }
    rep.initialResidual = norm2(f);
    scalar fnorm = rep.initialResidual;
    if (!std::isfinite(fnorm))
    {
        rep.failure = "initial residual is not finite";
        return rep;
    }
    if (fnorm <= c.newtonTol)
    {
        rep.converged = true;
        rep.finalResidual = fnorm;
        return rep;
    }

    for (int it = 1; it <= c.maxNewton; ++it)
    {
        if (!precond(x, diag))
        {
            rep.failure = "preconditioner evaluation failed";
            break;
        }
        if (diag.size() != n)
        {
            rep.failure = "preconditioner returned the wrong length";
            break;
        }
        for (const scalar d : diag)
        {
            if (!(d > 0.0) || !std::isfinite(d))
            {
                rep.failure = "preconditioner diagonal is not positive and finite";
                break;
            }
        }
        if (!rep.failure.empty()) break;

        dx.assign(n, 0.0);
        std::string why;
        if (!gmresSolve(residual, c, x, f, diag, dx, rep.gmresIters, why))
        {
            rep.failure = "linear solve: " + why;
            break;
        }

        // backtracking line search on the scaled residual norm
        scalar alpha = 1.0;
        bool accepted = false;
        for (int ls = 0; ls <= c.lineSearchMax; ++ls)
        {
            xtrial.resize(n);
            for (std::size_t i = 0; i < n; ++i) xtrial[i] = x[i] + alpha * dx[i];
            if (residual(xtrial, ftrial))
            {
                const scalar nf = norm2(ftrial);
                if (std::isfinite(nf)
                    && (nf <= (1.0 - 1.0e-4 * alpha) * fnorm || nf <= c.newtonTol))
                {
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted)
        {
            rep.failure = "line search could not reduce the residual";
            break;
        }
        x.swap(xtrial);
        f.swap(ftrial);
        fnorm = norm2(f);
        rep.newtonIters = it;
        if (fnorm <= c.newtonTol)
        {
            rep.converged = true;
            break;
        }
    }
    rep.finalResidual = fnorm;
    if (!rep.converged && rep.failure.empty())
        rep.failure = "Newton did not reach newtonTol within maxNewton";
    return rep;
}

} // namespace cf::implicit
