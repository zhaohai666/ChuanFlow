// 5.473 (Regress): shared LOCAL Levenberg-Marquardt weighted least-squares
// engine. See regression.h for the scope statement. Self-contained: partial-
// pivoting dense solve, cyclic Jacobi symmetric eigendecomposition, projected
// box bounds, central finite-difference Jacobian fallback. It reuses the
// mathematical structure of 5.468 (HM, src/1d/src/historyMatch.cpp) without
// depending on the 1D library.

#include "cf/pvt/regression.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "cf/common/Error.h"

namespace cf::pvt
{
namespace
{

constexpr scalar kRankFloor = 1.0e-15;

// Partial-pivoting dense solve A x = b (A copied on entry). Rows are
// equilibrated before elimination so a badly scaled row does not drag a tiny
// pivot through the factorization.
void solveLinear(std::vector<std::vector<scalar>> a, std::vector<scalar>& b)
{
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i)
    {
        scalar rowMax = 0.0;
        for (const scalar v : a[i]) rowMax = std::max(rowMax, std::abs(v));
        if (rowMax < 1.0e-300)
            cfFatal("pvt regress: singular normal equation - row "
                    + std::to_string(i));
        if (rowMax != 1.0)
        {
            for (scalar& v : a[i]) v /= rowMax;
            b[i] /= rowMax;
        }
    }
    for (std::size_t k = 0; k < n; ++k)
    {
        std::size_t piv = k;
        scalar best = std::abs(a[k][k]);
        for (std::size_t i = k + 1; i < n; ++i)
        {
            if (std::abs(a[i][k]) > best)
            {
                best = std::abs(a[i][k]);
                piv = i;
            }
        }
        if (best < 1.0e-14)
            cfFatal("pvt regress: singular normal equation at pivot "
                    + std::to_string(k));
        if (piv != k)
        {
            std::swap(a[piv], a[k]);
            std::swap(b[piv], b[k]);
        }
        for (std::size_t i = k + 1; i < n; ++i)
        {
            const scalar m = a[i][k] / a[k][k];
            if (m == 0.0) continue;
            for (std::size_t j = k; j < n; ++j) a[i][j] -= m * a[k][j];
            b[i] -= m * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;)
    {
        scalar s = b[i];
        for (std::size_t j = i + 1; j < n; ++j) s -= a[i][j] * b[j];
        b[i] = s / a[i][i];
    }
}

void jacobiEigen(const std::vector<std::vector<scalar>>& a,
                 std::vector<scalar>& values,
                 std::vector<std::vector<scalar>>& vectors)
{
    const std::size_t n = a.size();
    values.resize(n);
    vectors.assign(n, std::vector<scalar>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
    {
        values[i] = a[i][i];
        vectors[i][i] = 1.0;
    }
    if (n <= 1) return;

    std::vector<std::vector<scalar>> A = a;
    const scalar tol = 1.0e-15;
    const std::size_t maxSweeps = 100;
    for (std::size_t sweep = 0; sweep < maxSweeps; ++sweep)
    {
        scalar off = 0.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += A[p][q] * A[p][q];
        off = std::sqrt(off);
        if (off < tol) break;

        for (std::size_t p = 0; p < n; ++p)
        {
            for (std::size_t q = p + 1; q < n; ++q)
            {
                const scalar apq = A[p][q];
                if (std::abs(apq) < tol * std::max(1.0, off)) continue;
                const scalar app = A[p][p];
                const scalar aqq = A[q][q];
                const scalar theta = (aqq - app) / (2.0 * apq);
                const scalar t = (theta >= 0 ? 1.0 : -1.0)
                    / (std::abs(theta) + std::sqrt(1.0 + theta * theta));
                const scalar c = 1.0 / std::sqrt(1.0 + t * t);
                const scalar s = t * c;

                for (std::size_t k = 0; k < n; ++k)
                {
                    const scalar akp = A[k][p];
                    const scalar akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k)
                {
                    const scalar apk = A[p][k];
                    const scalar aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < n; ++k)
                {
                    const scalar vkp = vectors[k][p];
                    const scalar vkq = vectors[k][q];
                    vectors[k][p] = c * vkp - s * vkq;
                    vectors[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) values[i] = A[i][i];

    // Sort ascending so eig.back() is the largest eigenvalue.
    for (std::size_t i = 0; i < n; ++i)
    {
        for (std::size_t j = i + 1; j < n; ++j)
        {
            if (values[j] < values[i])
            {
                std::swap(values[i], values[j]);
                for (std::size_t k = 0; k < n; ++k)
                    std::swap(vectors[k][i], vectors[k][j]);
            }
        }
    }
}

bool finiteVec(const std::vector<scalar>& v)
{
    for (const scalar x : v)
        if (!std::isfinite(x)) return false;
    return true;
}

void validateProblem(const RegressProblem& p)
{
    if (p.params.empty())
        cfFatal("pvt regress: at least one parameter must be declared");
    for (std::size_t j = 0; j < p.params.size(); ++j)
    {
        const RegressParam& par = p.params[j];
        if (par.name.empty())
            cfFatal("pvt regress: parameter names must be non-empty");
        for (std::size_t k = 0; k < j; ++k)
            if (p.params[k].name == par.name)
                cfFatal("pvt regress: duplicate parameter name '" + par.name + "'");
        if (!std::isfinite(par.init) || !std::isfinite(par.lo)
            || !std::isfinite(par.hi) || !std::isfinite(par.step))
            cfFatal("pvt regress: parameter '" + par.name
                    + "' init/lo/hi/step must be finite");
        if (!(par.lo < par.hi))
            cfFatal("pvt regress: parameter '" + par.name
                    + "' needs lo < hi (got lo " + std::to_string(par.lo)
                    + ", hi " + std::to_string(par.hi) + ")");
        if (par.init < par.lo || par.init > par.hi)
            cfFatal("pvt regress: parameter '" + par.name
                    + "' init must lie inside [lo, hi]");
        if (!(par.step > 0.0))
            cfFatal("pvt regress: parameter '" + par.name
                    + "' needs a positive finite-difference step");
    }
    if (!p.model)
        cfFatal("pvt regress: forward model must be provided");
    if (p.gradient.empty())
        cfFatal("pvt regress: gradient label must be non-empty");
    if (p.observed.empty())
        cfFatal("pvt regress: at least one observation must be declared");
    if (p.observed.size() != p.sigma.size())
        cfFatal("pvt regress: observations and sigma arrays disagree in length");
    if (p.observed.size() < p.params.size())
        cfFatal("pvt regress: need at least as many observations ("
                + std::to_string(p.observed.size()) + ") as parameters ("
                + std::to_string(p.params.size()) + ")");
    for (std::size_t i = 0; i < p.observed.size(); ++i)
    {
        if (!std::isfinite(p.observed[i]))
            cfFatal("pvt regress: observation " + std::to_string(i)
                    + " is not finite");
        if (!(p.sigma[i] > 0.0) || !std::isfinite(p.sigma[i]))
            cfFatal("pvt regress: observation " + std::to_string(i)
                    + " needs a positive finite sigma");
    }
    const RegressControls& c = p.controls;
    if (c.maxIter < 1)
        cfFatal("pvt regress: maxIter must be at least 1");
    if (!(c.tol >= 0.0) || !std::isfinite(c.tol))
        cfFatal("pvt regress: tol must be non-negative and finite");
    if (!(c.lambda0 > 0.0) || !std::isfinite(c.lambda0))
        cfFatal("pvt regress: lambda0 must be positive and finite");
    if (!(c.lambdaFactor > 1.0) || !std::isfinite(c.lambdaFactor))
        cfFatal("pvt regress: lambdaFactor must be > 1 and finite");
    if (!(c.rankEps > 0.0) || !std::isfinite(c.rankEps))
        cfFatal("pvt regress: rankEps must be positive and finite");
    if (!(c.condMax > 0.0) || !std::isfinite(c.condMax))
        cfFatal("pvt regress: condMax must be positive and finite");
    if (!(c.ridge >= 0.0) || !std::isfinite(c.ridge))
        cfFatal("pvt regress: ridge must be non-negative and finite");
}

} // namespace

RegressResult runLevenbergMarquardt(const RegressProblem& problem)
{
    validateProblem(problem);
    const std::vector<RegressParam>& par = problem.params;
    const std::size_t n = par.size();
    const std::size_t m = problem.observed.size();

    auto project = [&](std::vector<scalar>& t)
    {
        for (std::size_t j = 0; j < n; ++j)
            t[j] = std::max(par[j].lo, std::min(par[j].hi, t[j]));
    };

    auto evaluate = [&](const std::vector<scalar>& t, std::vector<scalar>& mv,
                        std::vector<scalar>& r)
    {
        mv.clear();
        problem.model(t, mv);
        if (mv.size() != m)
            cfFatal("pvt regress: forward model returned "
                    + std::to_string(mv.size())
                    + " values for " + std::to_string(m) + " observations");
        if (!finiteVec(mv))
            cfFatal("pvt regress: non-finite forward model value at parameter '"
                    + par[0].name + "'");
        r.resize(m);
        for (std::size_t i = 0; i < m; ++i)
            r[i] = (mv[i] - problem.observed[i]) / problem.sigma[i];
        if (!finiteVec(r))
            cfFatal("pvt regress: non-finite weighted residual");
    };

    // Weighted Jacobian J_ij = d resid_i / d theta_j = (d model_i / d theta_j) / sigma_i.
    auto weightedJacobian = [&](const std::vector<scalar>& t,
                                const std::vector<scalar>& mv,
                                std::vector<std::vector<scalar>>& J)
    {
        J.assign(m, std::vector<scalar>(n, 0.0));
        if (problem.jacobian)
        {
            std::vector<std::vector<scalar>> dM;
            problem.jacobian(t, mv, dM);
            if (dM.size() != m)
                cfFatal("pvt regress: exact Jacobian row count does not match observations");
            for (std::size_t i = 0; i < m; ++i)
            {
                if (dM[i].size() != n)
                    cfFatal("pvt regress: exact Jacobian column count does not match parameters");
                for (std::size_t j = 0; j < n; ++j)
                {
                    if (!std::isfinite(dM[i][j]))
                        cfFatal("pvt regress: non-finite exact Jacobian entry");
                    J[i][j] = dM[i][j] / problem.sigma[i];
                }
            }
            return;
        }
        for (std::size_t j = 0; j < n; ++j)
        {
            const scalar h = par[j].step * std::max(std::abs(t[j]), 1.0e-6);
            std::vector<scalar> tp = t, tm = t;
            tp[j] += h;
            tm[j] -= h;
            project(tp);
            project(tm);
            const scalar denom = tp[j] - tm[j];
            if (denom == 0.0) continue;
            std::vector<scalar> mp, mm, rp, rm;
            evaluate(tp, mp, rp);
            evaluate(tm, mm, rm);
            for (std::size_t i = 0; i < m; ++i)
                J[i][j] = (mp[i] - mm[i]) / (denom * problem.sigma[i]);
        }
    };

    std::vector<scalar> theta(n);
    for (std::size_t j = 0; j < n; ++j) theta[j] = par[j].init;
    project(theta);

    std::vector<scalar> mv, r;
    evaluate(theta, mv, r);
    scalar chi2 = 0.0;
    for (const scalar x : r) chi2 += x * x;

    const RegressControls& ctl = problem.controls;
    scalar lambda = ctl.lambda0;
    const int maxIter = ctl.maxIter;

    RegressResult rep;
    rep.gradient = problem.gradient;
    rep.params.resize(n);
    rep.stopReason = "maxIterations";

    for (int iter = 0; iter < maxIter; ++iter)
    {
        std::vector<std::vector<scalar>> J;
        weightedJacobian(theta, mv, J);

        // A = J^T J, g = J^T r (weights already folded into J and r).
        std::vector<std::vector<scalar>> A(n, std::vector<scalar>(n, 0.0));
        std::vector<scalar> g(n, 0.0);
        for (std::size_t j = 0; j < n; ++j)
        {
            for (std::size_t k = 0; k < n; ++k)
            {
                scalar s = 0.0;
                for (std::size_t i = 0; i < m; ++i) s += J[i][j] * J[i][k];
                A[j][k] = s;
            }
            if (ctl.ridge > 0.0) A[j][j] += ctl.ridge;
            scalar s = 0.0;
            for (std::size_t i = 0; i < m; ++i) s += J[i][j] * r[i];
            g[j] = s;
        }

        bool accepted = false;
        std::vector<scalar> trial;
        scalar chi2Trial = chi2;
        std::vector<scalar> rTrial, mvTrial;

        for (int inner = 0; inner < 30; ++inner)
        {
            std::vector<std::vector<scalar>> lhs = A;
            for (std::size_t j = 0; j < n; ++j)
                lhs[j][j] += lambda * std::max(A[j][j], kRankFloor);
            std::vector<scalar> rhs(n);
            for (std::size_t j = 0; j < n; ++j) rhs[j] = -g[j];
            try
            {
                solveLinear(lhs, rhs);
            }
            catch (const cf::Error&)
            {
                lambda *= ctl.lambdaFactor;
                if (lambda > 1.0e18) throw;
                continue;
            }
            trial = theta;
            for (std::size_t j = 0; j < n; ++j) trial[j] += rhs[j];
            project(trial);
            evaluate(trial, mvTrial, rTrial);
            chi2Trial = 0.0;
            for (const scalar x : rTrial) chi2Trial += x * x;

            if (chi2Trial < chi2)
            {
                accepted = true;
                break;
            }
            lambda *= ctl.lambdaFactor;
            if (lambda > 1.0e18) break;
        }

        RegressIteration hist;
        hist.k = iter + 1;
        hist.lambda = lambda;
        hist.accepted = accepted;
        hist.chi2 = accepted ? chi2Trial : chi2;
        rep.history.push_back(hist);

        if (accepted)
        {
            const scalar rel = std::abs(chi2 - chi2Trial) / std::max(1.0, chi2);
            theta = trial;
            r = rTrial;
            mv = mvTrial;
            chi2 = chi2Trial;
            lambda = std::max(ctl.lambda0 / 100.0, lambda / ctl.lambdaFactor);
            rep.iterations = iter + 1;
            if (rel < ctl.tol)
            {
                rep.converged = true;
                rep.stopReason = "converged";
                break;
            }
        }
        else
        {
            rep.converged = false;
            rep.stopReason = "stalled";
            break;
        }
    }

    // Conditioning report at the final point.
    std::vector<std::vector<scalar>> J;
    weightedJacobian(theta, mv, J);
    std::vector<std::vector<scalar>> A(n, std::vector<scalar>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = 0; k < n; ++k)
        {
            scalar s = 0.0;
            for (std::size_t i = 0; i < m; ++i) s += J[i][j] * J[i][k];
            A[j][k] = s;
        }
    if (ctl.ridge > 0.0)
        for (std::size_t j = 0; j < n; ++j) A[j][j] += ctl.ridge;

    std::vector<scalar> eig;
    std::vector<std::vector<scalar>> V;
    jacobiEigen(A, eig, V);

    const scalar lamMax = n > 0 ? eig.back() : 0.0;
    scalar lamMinActive = lamMax;
    int rank = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (eig[i] >= ctl.rankEps * std::max(1.0, lamMax))
        {
            ++rank;
            lamMinActive = std::min(lamMinActive, eig[i]);
        }
    }
    const scalar cond = lamMax > 0.0
        ? lamMax / std::max(lamMinActive, 1.0e-300)
        : std::numeric_limits<scalar>::infinity();

    std::string verdict;
    if (rank < static_cast<int>(n)) verdict = "degenerate";
    else if (cond > ctl.condMax) verdict = "ill-conditioned";
    else verdict = "identifiable";

    // Pseudoinverse covariance Sigma = V diag(1/lam_active) V^T.
    std::vector<std::vector<scalar>> Sigma(n, std::vector<scalar>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = 0; k < n; ++k)
        {
            scalar s = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                if (eig[i] >= ctl.rankEps * std::max(1.0, lamMax))
                    s += V[j][i] * V[k][i] / eig[i];
            Sigma[j][k] = s;
        }

    rep.corr.assign(n, std::vector<scalar>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
    {
        RegressParamReport& pr = rep.params[j];
        pr.name = par[j].name;
        pr.value = theta[j];
        pr.init = par[j].init;
        pr.lo = par[j].lo;
        pr.hi = par[j].hi;
        pr.activeBound = !(theta[j] > par[j].lo && theta[j] < par[j].hi);
        scalar col = 0.0;
        for (std::size_t i = 0; i < m; ++i) col += J[i][j] * J[i][j];
        pr.sens = std::sqrt(col);

        const bool identifiable = rank == static_cast<int>(n);
        const scalar sj = std::sqrt(std::max(Sigma[j][j], 0.0));
        pr.sigmaReported = identifiable && std::isfinite(sj) && sj > 0.0;
        pr.sigma = pr.sigmaReported ? sj : std::numeric_limits<scalar>::quiet_NaN();

        for (std::size_t k = 0; k < n; ++k)
        {
            const scalar sk = std::sqrt(std::max(Sigma[k][k], 0.0));
            if (pr.sigmaReported && sk > 0.0)
                rep.corr[j][k] = Sigma[j][k] / (sj * sk);
            else
                rep.corr[j][k] = std::numeric_limits<scalar>::quiet_NaN();
        }
    }

    rep.theta = theta;
    rep.model = mv;
    rep.resid = r;
    rep.jac = J;
    rep.chi2 = chi2;
    rep.dof = static_cast<int>(m) - static_cast<int>(n);
    rep.chi2Dof = rep.dof > 0 ? chi2 / rep.dof : chi2;
    rep.cond = cond;
    rep.rank = rank;
    rep.verdict = verdict;
    rep.lambdaFinal = lambda;
    return rep;
}

} // namespace cf::pvt
