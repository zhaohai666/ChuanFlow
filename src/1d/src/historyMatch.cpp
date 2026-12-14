// 5.468 (HM): multi-parameter history matching / constrained design optimisation
// kernel. See HistoryMatch.h for the scope statement. This file brings the two
// self-contained math primitives (cyclic Jacobi eigendecomposition, deterministic
// splitmix64 + Box-Muller generator) and the damped Gauss-Newton LM loop with box
// projection. The Jacobian is central finite-differenced against the public
// forward solve; it is not the 5.461 analytic Jacobian.

#include "cf/1d/HistoryMatch.h"

#include <algorithm>
#include <limits>

#include "cf/common/Error.h"

namespace cf
{
namespace hm
{
namespace
{

constexpr double kRankFloor = 1.0e-15;

// Partial-pivoting dense solve A x = b. A is n x n (full, copy on entry); the
// matrix is equilibrated by row before elimination the way the 1D Newton solver
// does, so a badly scaled row does not drag a tiny pivot through elimination.
void solveLinear(std::vector<std::vector<double>> A, std::vector<double>& b)
{
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i)
    {
        double rowMax = 0.0;
        for (double v : A[i]) rowMax = std::max(rowMax, std::abs(v));
        if (rowMax < 1.0e-300)
            cfFatal("hm: singular normal equation - row " + std::to_string(i));
        if (rowMax != 1.0)
        {
            for (double& v : A[i]) v /= rowMax;
            b[i] /= rowMax;
        }
    }
    for (std::size_t k = 0; k < n; ++k)
    {
        std::size_t piv = k;
        double best = std::abs(A[k][k]);
        for (std::size_t i = k + 1; i < n; ++i)
        {
            if (std::abs(A[i][k]) > best) { best = std::abs(A[i][k]); piv = i; }
        }
        if (best < 1.0e-14)
            cfFatal("hm: singular normal equation at pivot " + std::to_string(k));
        if (piv != k) { std::swap(A[piv], A[k]); std::swap(b[piv], b[k]); }
        for (std::size_t i = k + 1; i < n; ++i)
        {
            const double m = A[i][k] / A[k][k];
            if (m == 0.0) continue;
            for (std::size_t j = k; j < n; ++j) A[i][j] -= m * A[k][j];
            b[i] -= m * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;)
    {
        double s = b[i];
        for (std::size_t j = i + 1; j < n; ++j) s -= A[i][j] * b[j];
        b[i] = s / A[i][i];
    }
}

bool finiteVec(const std::vector<double>& v)
{
    for (double x : v)
        if (!std::isfinite(x)) return false;
    return true;
}

} // namespace

void jacobiEigen(const std::vector<std::vector<double>>& a,
                 std::vector<double>& values,
                 std::vector<std::vector<double>>& vectors)
{
    const std::size_t n = a.size();
    values.resize(n);
    vectors.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
    {
        values[i] = a[i][i];
        vectors[i][i] = 1.0;
    }
    if (n <= 1) return;

    std::vector<std::vector<double>> A = a;
    const double tol = 1.0e-15;
    const std::size_t maxSweeps = 100;
    bool converged = false;

    for (std::size_t sweep = 0; sweep < maxSweeps; ++sweep)
    {
        double off = 0.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += A[p][q] * A[p][q];
        off = std::sqrt(off);
        if (off < tol) { converged = true; break; }

        for (std::size_t p = 0; p < n; ++p)
        {
            for (std::size_t q = p + 1; q < n; ++q)
            {
                const double apq = A[p][q];
                if (std::abs(apq) < tol * std::max(1.0, off)) continue;
                const double app = A[p][p];
                const double aqq = A[q][q];
                const double theta = (aqq - app) / (2.0 * apq);
                const double t = (theta >= 0 ? 1.0 : -1.0)
                    / (std::abs(theta) + std::sqrt(1.0 + theta * theta));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;

                for (std::size_t k = 0; k < n; ++k)
                {
                    const double g = A[k][p];
                    const double h = A[k][q];
                    A[k][p] = c * g - s * h;
                    A[k][q] = s * g + c * h;
                }
                for (std::size_t k = 0; k < n; ++k)
                {
                    const double g = A[p][k];
                    const double h = A[q][k];
                    A[p][k] = c * g - s * h;
                    A[q][k] = s * g + c * h;
                }
                for (std::size_t k = 0; k < n; ++k)
                {
                    const double g = vectors[k][p];
                    const double h = vectors[k][q];
                    vectors[k][p] = c * g - s * h;
                    vectors[k][q] = s * g + c * h;
                }
            }
        }
    }
    if (!converged)
        cfFatal("hm: symmetric eigendecomposition did not converge after "
                "100 sweeps");

    for (std::size_t i = 0; i < n; ++i) values[i] = A[i][i];

    // Sort eigenvalues ascending, permuting the eigenvector columns with them.
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](std::size_t x, std::size_t y) { return values[x] < values[y]; });
    std::vector<double> sortedV(n);
    std::vector<std::vector<double>> sortedVec(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
    {
        sortedV[i] = values[order[i]];
        for (std::size_t k = 0; k < n; ++k) sortedVec[k][i] = vectors[k][order[i]];
    }
    values = sortedV;
    vectors = sortedVec;
}

HmMatchReport runMatch(const std::vector<HmObservation>& obs,
                       const std::vector<HmParameter>& par,
                       const HmControls& ctl,
                       const std::function<std::vector<double>(
                           const std::vector<double>&)>& model)
{
    const std::size_t M = obs.size();
    const std::size_t n = par.size();
    if (n == 0) cfFatal("hm: declares no parameters");
    if (M == 0) cfFatal("hm: declares no observations");
    if (M < n && ctl.ridge <= 0.0)
        cfFatal("hm: under-determined: " + std::to_string(M) + " observations "
                "for " + std::to_string(n) + " parameters (declare a ridge or "
                "add observations)");

    for (std::size_t i = 0; i < M; ++i)
        if (!(obs[i].sigma > 0.0))
            cfFatal("hm: observation sigma must be positive for '" + obs[i].target
                    + "'");
    for (std::size_t j = 0; j < n; ++j)
    {
        if (par[j].lo > par[j].hi)
            cfFatal("hm: parameter '" + par[j].name + "' bounds conflict (min > "
                    "max)");
        if (!(par[j].init >= par[j].lo && par[j].init <= par[j].hi))
            cfFatal("hm: parameter '" + par[j].name + "' initial value outside "
                    "its declared bounds");
        if (!(par[j].step > 0.0))
            cfFatal("hm: parameter '" + par[j].name + " central-difference step "
                    "must be declared positive");
    }

    std::vector<double> theta(n);
    for (std::size_t j = 0; j < n; ++j) theta[j] = par[j].init;

    auto project = [&](std::vector<double>& t)
    {
        for (std::size_t j = 0; j < n; ++j)
            t[j] = std::max(par[j].lo, std::min(par[j].hi, t[j]));
    };

    // Residual r_i = (mv_i - d_i)/sigma_i.
    auto residual = [&](const std::vector<double>& t, std::vector<double>& r,
                        std::vector<double>& mv)
    {
        mv = model(t);
        if (!finiteVec(mv))
            cfFatal("hm: non-finite forward residual at parameter '" + par[0].name
                    + "'");
        r.resize(M);
        for (std::size_t i = 0; i < M; ++i)
            r[i] = (mv[i] - obs[i].value) / obs[i].sigma;
        if (!finiteVec(r)) cfFatal("hm: non-finite residual");
    };

    std::vector<double> r, mv;
    residual(theta, r, mv);
    double chi2 = 0.0;
    for (double x : r) chi2 += x * x;

    // Central-difference weighted Jacobian J_ij = d r_i / d theta_j.
    auto jacobian = [&](const std::vector<double>& t,
                        std::vector<std::vector<double>>& J)
    {
        J.assign(M, std::vector<double>(n, 0.0));
        for (std::size_t j = 0; j < n; ++j)
        {
            const double h = par[j].step * std::max(std::abs(t[j]), 1.0e-6);
            std::vector<double> tp = t, tm = t;
            tp[j] += h;
            tm[j] -= h;
            project(tp);
            project(tm);
            std::vector<double> mp, mm, rp, rm;
            mp = model(tp);
            mm = model(tm);
            if (!finiteVec(mp) || !finiteVec(mm))
                cfFatal("hm: non-finite finite-difference evaluation");
            for (std::size_t i = 0; i < M; ++i)
                J[i][j] = (mp[i] - mm[i]) / (2.0 * h * obs[i].sigma);
        }
    };

    double lambda = ctl.lambda0;
    HmMatchReport rep;
    rep.iterations = 0;

    for (int iter = 0; iter < ctl.maxIter; ++iter)
    {
        std::vector<std::vector<double>> J;
        jacobian(theta, J);

        // A = J^T W J (here W already folded into J), g = J^T r.
        std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
        std::vector<double> g(n, 0.0);
        for (std::size_t j = 0; j < n; ++j)
        {
            for (std::size_t k = 0; k < n; ++k)
            {
                double s = 0.0;
                for (std::size_t i = 0; i < M; ++i) s += J[i][j] * J[i][k];
                A[j][k] = s;
            }
            if (ctl.ridge > 0.0) A[j][j] += ctl.ridge;
            double s = 0.0;
            for (std::size_t i = 0; i < M; ++i) s += J[i][j] * r[i];
            g[j] = s;
        }

        bool accepted = false;
        std::vector<double> trial;
        double chi2Trial = chi2;
        std::vector<double> rTrial, mvTrial;

        for (int inner = 0; inner < 30; ++inner)
        {
            std::vector<std::vector<double>> LHS = A;
            for (std::size_t j = 0; j < n; ++j)
                LHS[j][j] += lambda * std::max(A[j][j], kRankFloor);
            std::vector<double> rhs(n);
            for (std::size_t j = 0; j < n; ++j) rhs[j] = -g[j];
            try
            {
                solveLinear(LHS, rhs);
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
            residual(trial, rTrial, mvTrial);
            chi2Trial = 0.0;
            for (double x : rTrial) chi2Trial += x * x;

            if (chi2Trial < chi2)
            {
                accepted = true;
                break;
            }
            lambda *= ctl.lambdaFactor;
            if (lambda > 1.0e18) break;
        }

        HmIteration hist;
        hist.k = iter + 1;
        hist.lambda = lambda;
        hist.accepted = accepted;
        hist.chi2 = accepted ? chi2Trial : chi2;
        rep.history.push_back(hist);

        if (accepted)
        {
            const double rel = std::abs(chi2 - chi2Trial) / std::max(1.0, chi2);
            theta = trial;
            r = rTrial;
            mv = mvTrial;
            chi2 = chi2Trial;
            lambda = std::max(ctl.lambda0 / 100.0, lambda / ctl.lambdaFactor);
            rep.iterations = iter + 1;
            if (rel < ctl.tol) { rep.converged = true; break; }
        }
        else
        {
            rep.converged = false;
            break;
        }
    }

    // Conditioning report at the converged point.
    std::vector<std::vector<double>> J;
    jacobian(theta, J);
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = 0; k < n; ++k)
        {
            double s = 0.0;
            for (std::size_t i = 0; i < M; ++i) s += J[i][j] * J[i][k];
            A[j][k] = s;
        }
    if (ctl.ridge > 0.0)
        for (std::size_t j = 0; j < n; ++j) A[j][j] += ctl.ridge;

    std::vector<double> eig;
    std::vector<std::vector<double>> V;
    jacobiEigen(A, eig, V);

    double lamMax = eig.back();
    double lamMinActive = lamMax;
    int rank = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (eig[i] >= ctl.rankEps * std::max(1.0, lamMax))
        {
            ++rank;
            lamMinActive = std::min(lamMinActive, eig[i]);
        }
    }
    const double cond = lamMax > 0.0 ? lamMax / std::max(lamMinActive, 1.0e-300)
                                     : std::numeric_limits<double>::infinity();

    std::string verdict;
    if (rank < static_cast<int>(n)) verdict = "degenerate";
    else if (cond > ctl.condMax) verdict = "ill-conditioned";
    else verdict = "identifiable";

    // Pseudoinverse covariance Sigma = V diag(1/lam_active) V^T.
    std::vector<std::vector<double>> Sigma(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t k = 0; k < n; ++k)
        {
            double s = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                if (eig[i] >= ctl.rankEps * std::max(1.0, lamMax))
                    s += V[j][i] * V[k][i] / eig[i];
            Sigma[j][k] = s;
        }

    rep.params.resize(n);
    rep.corr.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j)
    {
        HmParamReport& pr = rep.params[j];
        pr.name = par[j].name;
        pr.value = theta[j];
        pr.lo = par[j].lo;
        pr.hi = par[j].hi;
        pr.activeBound = !(theta[j] > par[j].lo && theta[j] < par[j].hi);
        double col = 0.0;
        for (std::size_t i = 0; i < M; ++i) col += J[i][j] * J[i][j];
        pr.sens = std::sqrt(col);

        const bool identifiable = rank == static_cast<int>(n);
        const double sj = std::sqrt(std::max(Sigma[j][j], 0.0));
        pr.sigmaReported = identifiable && ctl.ridge >= 0.0 && std::isfinite(sj)
                           && sj > 0.0;
        pr.sigma = pr.sigmaReported ? sj : std::numeric_limits<double>::quiet_NaN();

        for (std::size_t k = 0; k < n; ++k)
        {
            const double sk = std::sqrt(std::max(Sigma[k][k], 0.0));
            if (pr.sigmaReported && sk > 0.0)
                rep.corr[j][k] = Sigma[j][k] / (sj * sk);
            else
                rep.corr[j][k] = std::numeric_limits<double>::quiet_NaN();
        }
    }

    rep.model = mv;
    rep.resid = r;
    rep.jac = J;
    rep.chi2 = chi2;
    rep.dof = static_cast<int>(M) - static_cast<int>(n);
    rep.chi2Dof = rep.dof > 0 ? chi2 / rep.dof : chi2;
    rep.cond = cond;
    rep.rank = rank;
    rep.verdict = verdict;
    rep.lambdaFinal = lambda;
    return rep;
}

} // namespace hm
} // namespace cf
