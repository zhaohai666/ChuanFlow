#include "cf/common/GeometricMultigrid.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

void GeometricMultigrid::applyA(int m, const std::vector<double>& x,
                                std::vector<double>& y)
{
    y.assign(static_cast<std::size_t>(m * m), 0.0);
    auto at = [&](int i, int j) -> double {
        if (i < 0 || j < 0 || i >= m || j >= m) return 0.0;
        return x[static_cast<std::size_t>(j * m + i)];
    };
    for (int j = 0; j < m; ++j)
        for (int i = 0; i < m; ++i)
            y[static_cast<std::size_t>(j * m + i)] =
                4.0 * at(i, j) - at(i - 1, j) - at(i + 1, j)
                - at(i, j - 1) - at(i, j + 1);
}

double GeometricMultigrid::residualInf(int m, const std::vector<double>& u,
                                       const std::vector<double>& rhs)
{
    std::vector<double> au;
    applyA(m, u, au);
    double r = 0;
    for (std::size_t k = 0; k < au.size(); ++k)
        r = std::max(r, std::abs(rhs[k] - au[k]));
    return r;
}

void GeometricMultigrid::smooth(Level& lv, int sweeps) const
{
    const int m = lv.m;
    std::vector<double> un(static_cast<std::size_t>(m * m), 0.0);
    const double omega = 2.0 / 3.0;
    auto at = [&](const std::vector<double>& a, int i, int j) -> double {
        if (i < 0 || j < 0 || i >= m || j >= m) return 0.0;
        return a[static_cast<std::size_t>(j * m + i)];
    };
    for (int s = 0; s < sweeps; ++s)
    {
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i)
            {
                const std::size_t k = static_cast<std::size_t>(j * m + i);
                const double nb = at(lv.u, i - 1, j) + at(lv.u, i + 1, j)
                                  + at(lv.u, i, j - 1) + at(lv.u, i, j + 1);
                const double uj = (lv.f[k] + nb) / 4.0;
                un[k] = (1.0 - omega) * lv.u[k] + omega * uj;
            }
        lv.u.swap(un);
    }
}

void GeometricMultigrid::computeResidual(Level& lv) const
{
    const int m = lv.m;
    std::vector<double> au;
    applyA(m, lv.u, au);
    lv.r.resize(static_cast<std::size_t>(m * m));
    for (std::size_t k = 0; k < au.size(); ++k)
        lv.r[k] = lv.f[k] - au[k];
}

void GeometricMultigrid::restrictResidual(const Level& fine,
                                          Level& coarse) const
{
    const int mf = fine.m, mc = coarse.m;
    auto rf = [&](int i, int j) -> double {
        if (i < 0 || j < 0 || i >= mf || j >= mf) return 0.0;
        return fine.r[static_cast<std::size_t>(j * mf + i)];
    };
    for (int J = 0; J < mc; ++J)
        for (int I = 0; I < mc; ++I)
        {
            const int i = 2 * I + 1, j = 2 * J + 1;
            const double v =
                (4.0 * rf(i, j)
                 + 2.0 * (rf(i - 1, j) + rf(i + 1, j) + rf(i, j - 1) + rf(i, j + 1))
                 + (rf(i - 1, j - 1) + rf(i - 1, j + 1) + rf(i + 1, j - 1)
                    + rf(i + 1, j + 1))) / 4.0;
            coarse.f[static_cast<std::size_t>(J * mc + I)] = v;
        }
}

void GeometricMultigrid::prolongAdd(const Level& coarse, Level& fine) const
{
    const int mc = coarse.m, mf = fine.m;
    auto ec = [&](int I, int J) -> double {
        if (I < 0 || J < 0 || I >= mc || J >= mc) return 0.0;
        return coarse.u[static_cast<std::size_t>(J * mc + I)];
    };
    for (int J = 0; J < mc; ++J)
        for (int I = 0; I < mc; ++I)
        {
            const int i = 2 * I + 1, j = 2 * J + 1;
            const double c = ec(I, J);
            auto add = [&](int fi, int fj, double w) {
                if (fi < 0 || fj < 0 || fi >= mf || fj >= mf) return;
                fine.u[static_cast<std::size_t>(fj * mf + fi)] += w * c;
            };
            add(i, j, 1.0);
            add(i - 1, j, 0.5);
            add(i + 1, j, 0.5);
            add(i, j - 1, 0.5);
            add(i, j + 1, 0.5);
            add(i - 1, j - 1, 0.25);
            add(i + 1, j - 1, 0.25);
            add(i - 1, j + 1, 0.25);
            add(i + 1, j + 1, 0.25);
        }
}

void GeometricMultigrid::vcycle(std::vector<Level>& levels, int idx) const
{
    Level& lv = levels[static_cast<std::size_t>(idx)];
    if (lv.m <= 3)
    {
        // direct dense Gaussian elimination for the tiny coarsest grid
        const int m = lv.m, n = m * m;
        std::vector<std::vector<double>> M(
            static_cast<std::size_t>(n),
            std::vector<double>(static_cast<std::size_t>(n + 1), 0.0));
        auto id = [&](int i, int j) { return j * m + i; };
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i)
            {
                const int r = id(i, j);
                M[static_cast<std::size_t>(r)][static_cast<std::size_t>(r)] = 4.0;
                if (i > 0) M[static_cast<std::size_t>(r)][static_cast<std::size_t>(id(i - 1, j))] = -1.0;
                if (i + 1 < m) M[static_cast<std::size_t>(r)][static_cast<std::size_t>(id(i + 1, j))] = -1.0;
                if (j > 0) M[static_cast<std::size_t>(r)][static_cast<std::size_t>(id(i, j - 1))] = -1.0;
                if (j + 1 < m) M[static_cast<std::size_t>(r)][static_cast<std::size_t>(id(i, j + 1))] = -1.0;
                M[static_cast<std::size_t>(r)][static_cast<std::size_t>(n)] =
                    lv.f[static_cast<std::size_t>(r)];
            }
        for (int k = 0; k < n; ++k)
        {
            int p = k;
            for (int i = k + 1; i < n; ++i)
                if (std::abs(M[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)])
                    > std::abs(M[static_cast<std::size_t>(p)][static_cast<std::size_t>(k)]))
                    p = i;
            std::swap(M[static_cast<std::size_t>(k)], M[static_cast<std::size_t>(p)]);
            const double piv = M[static_cast<std::size_t>(k)][static_cast<std::size_t>(k)];
            if (std::abs(piv) < 1e-300) return;
            for (int i = k + 1; i < n; ++i)
            {
                const double f = M[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] / piv;
                if (f == 0.0) continue;
                for (int j = k; j <= n; ++j)
                    M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] -=
                        f * M[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
            }
        }
        lv.u.assign(static_cast<std::size_t>(n), 0.0);
        for (int i = n - 1; i >= 0; --i)
        {
            double s = M[static_cast<std::size_t>(i)][static_cast<std::size_t>(n)];
            for (int j = i + 1; j < n; ++j)
                s -= M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]
                     * lv.u[static_cast<std::size_t>(j)];
            lv.u[static_cast<std::size_t>(i)] =
                s / M[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
        }
        return;
    }
    smooth(lv, 2);
    computeResidual(lv);
    // Coarse rhs = 4 * (full-weighting residual): for the vertex-centred
    // 5-point stencil, bilinear prolongation and full weighting the Galerkin
    // coarse operator is 1/4 of this stencil, so the factor 4 restores the
    // same unscaled coarse operator.
    Level& coarse = levels[static_cast<std::size_t>(idx + 1)];
    coarse.u.assign(static_cast<std::size_t>(coarse.m * coarse.m), 0.0);
    coarse.f.assign(static_cast<std::size_t>(coarse.m * coarse.m), 0.0);
    restrictResidual(lv, coarse);
    vcycle(levels, idx + 1);
    prolongAdd(coarse, lv);
    smooth(lv, 2);
}

GeometricMultigridReport GeometricMultigrid::solve(
    int m, const std::vector<double>& rhs, std::vector<double>& u,
    double tol, int maxIter) const
{
    if (m < 3 || m % 2 == 0) cfFatal("geometricMultigrid: m must be odd >= 3");
    if (static_cast<int>(rhs.size()) != m * m)
        cfFatal("geometricMultigrid: rhs size mismatch");
    if (!(tol > 0) || maxIter < 1)
        cfFatal("geometricMultigrid: invalid tolerance or maxIter");
    GeometricMultigridReport rep;
    rep.m = m;
    std::vector<Level> levels;
    for (int mm = m; mm >= 3; mm = (mm - 1) / 2)
    {
        Level lv;
        lv.m = mm;
        level_resize:
        lv.u.assign(static_cast<std::size_t>(mm * mm), 0.0);
        lv.f.assign(static_cast<std::size_t>(mm * mm), 0.0);
        lv.r.assign(static_cast<std::size_t>(mm * mm), 0.0);
        levels.push_back(std::move(lv));
        if (mm == 3) break;
        if ((mm - 1) / 2 < 2) break;
    }
    rep.levels = static_cast<int>(levels.size());
    levels[0].f = rhs;
    if (u.size() == static_cast<std::size_t>(m * m))
        levels[0].u = u;
    else
        u.assign(static_cast<std::size_t>(m * m), 0.0);

    double bnorm = 0;
    for (double v : rhs) bnorm = std::max(bnorm, std::abs(v));
    const double scale = std::max(1.0, bnorm);
    rep.initialResidual = residualInf(m, levels[0].u, rhs);
    rep.cycleResiduals.push_back(rep.initialResidual);
    double prev = rep.initialResidual;
    for (int it = 1; it <= maxIter; ++it)
    {
        vcycle(levels, 0);
        const double res = residualInf(m, levels[0].u, rhs);
        rep.iterations = it;
        rep.cycleResiduals.push_back(res);
        rep.lastReduction = prev > 0 ? res / prev : 0.0;
        prev = res;
        rep.finalResidual = res;
        if (res <= tol * scale)
        {
            rep.converged = true;
            break;
        }
    }
    u = levels[0].u;
    return rep;
}

} // namespace cf
