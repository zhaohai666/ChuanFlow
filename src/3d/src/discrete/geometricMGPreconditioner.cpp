#include "cf/fvm/GeometricMGPreconditioner.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace cf
{
namespace
{

bool aggregateByCoordinates(const std::vector<Vector>& coords,
                            std::vector<int>& agg, std::vector<Vector>& coarseCoords)
{
    const int n = static_cast<int>(coords.size());
    if (n <= 8)
        return false;
    double ext[3] = {0.0, 0.0, 0.0};
    double mn[3] = {coords[0].x, coords[0].y, coords[0].z};
    double mx[3] = {mn[0], mn[1], mn[2]};
    for (const auto& p : coords)
    {
        const double v[3] = {p.x, p.y, p.z};
        for (int d = 0; d < 3; ++d)
        {
            mn[d] = std::min(mn[d], v[d]);
            mx[d] = std::max(mx[d], v[d]);
        }
    }
    for (int d = 0; d < 3; ++d)
        ext[d] = mx[d] - mn[d];

    // collect unique coordinate values per axis with a relative tolerance
    std::vector<double> uniq[3];
    for (int d = 0; d < 3; ++d)
    {
        const double tol = std::max(1e-12, 1e-8 * std::max(ext[d], 1.0));
        for (const auto& p : coords)
        {
            const double v = d == 0 ? p.x : (d == 1 ? p.y : p.z);
            if (uniq[d].empty() || std::abs(v - uniq[d].back()) > tol)
                uniq[d].push_back(v);
        }
        std::sort(uniq[d].begin(), uniq[d].end());
        // merge near-duplicates after sorting
        std::vector<double> u;
        for (double v : uniq[d])
        {
            if (u.empty() || std::abs(v - u.back()) > tol)
                u.push_back(v);
        }
        uniq[d] = std::move(u);
    }
    const long long nx = static_cast<long long>(uniq[0].size());
    const long long ny = static_cast<long long>(uniq[1].size());
    const long long nz = static_cast<long long>(uniq[2].size());
    if (nx * ny * nz != n || nx < 1 || ny < 1 || nz < 1)
        return false;

    const long long cx = (nx + 1) / 2;
    const long long cy = (ny + 1) / 2;
    const long long cz = (nz + 1) / 2;
    const long long nc = cx * cy * cz;
    if (nc >= n)
        return false;

    agg.assign(n, 0);
    std::vector<int> count(static_cast<std::size_t>(nc), 0);
    coarseCoords.assign(static_cast<std::size_t>(nc), Vector::zero());
    for (int i = 0; i < n; ++i)
    {
        const Vector& p = coords[i];
        auto rankOf = [](const std::vector<double>& u, double v) -> int {
            int best = 0;
            double bd = std::abs(u[0] - v);
            for (int k = 1; k < static_cast<int>(u.size()); ++k)
            {
                const double dd = std::abs(u[k] - v);
                if (dd < bd)
                {
                    bd = dd;
                    best = k;
                }
            }
            return best;
        };
        const int ix = rankOf(uniq[0], p.x);
        const int iy = rankOf(uniq[1], p.y);
        const int iz = rankOf(uniq[2], p.z);
        const int c = static_cast<int>((ix / 2) * cy * cz + (iy / 2) * cz + (iz / 2));
        agg[i] = c;
        ++count[c];
        coarseCoords[c] = coarseCoords[c] + p;
    }
    for (long long c = 0; c < nc; ++c)
    {
        if (count[c] == 0)
            return false;
        coarseCoords[c] = coarseCoords[c] / static_cast<double>(count[c]);
    }
    return true;
}

SparseMatrix galerkin(const SparseMatrix& A, const std::vector<int>& agg, int nc)
{
    std::map<std::pair<int, int>, double> m;
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (int i = 0; i < A.size(); ++i)
    {
        for (int k = rs[i]; k < rs[i + 1]; ++k)
        {
            const int j = cs[k];
            m[{agg[i], agg[j]}] += vs[k];
        }
    }
    SparseMatrix::Builder b(nc);
    for (const auto& e : m)
        b.add(e.first.first, e.first.second, e.second);
    return b.finish();
}

} // namespace

GeometricMGPreconditioner::GeometricMGPreconditioner(
    const SparseMatrix& A, const std::vector<Vector>& cellCentres)
{
    const int n = A.size();
    if (n <= 0 || static_cast<int>(cellCentres.size()) != n)
        return;
    levels_.clear();
    Level lv;
    lv.n = n;
    lv.A = A;
    levels_.push_back(std::move(lv));
    std::vector<Vector> coords = cellCentres;
    while (levels_.back().n > 8)
    {
        std::vector<int> agg;
        std::vector<Vector> coarseCoords;
        if (!aggregateByCoordinates(coords, agg, coarseCoords))
        {
            structured_ = false;
            levels_.clear();
            return;
        }
        const int nc = static_cast<int>(coarseCoords.size());
        levels_.back().agg = agg;
        levels_.back().coarseN = nc;
        Level next;
        next.n = nc;
        next.A = galerkin(levels_.back().A, agg, nc);
        levels_.push_back(std::move(next));
        coords = std::move(coarseCoords);
    }
    structured_ = true;
}

void GeometricMGPreconditioner::smooth(const Level& lv, const std::vector<double>& b,
                                       std::vector<double>& x, int sweeps, bool reverse)
{
    const int n = lv.n;
    const auto& rs = lv.A.rowStart();
    const auto& cs = lv.A.cols();
    const auto& vs = lv.A.vals();
    for (int s = 0; s < sweeps; ++s)
    {
        if (!reverse)
        {
            for (int i = 0; i < n; ++i)
            {
                double off = 0.0, diag = 0.0;
                for (int k = rs[i]; k < rs[i + 1]; ++k)
                {
                    if (cs[k] == i)
                        diag += vs[k];
                    else
                        off += vs[k] * x[cs[k]];
                }
                if (std::abs(diag) > 1e-30)
                    x[i] = (b[i] - off) / diag;
            }
        }
        else
        {
            for (int i = n - 1; i >= 0; --i)
            {
                double off = 0.0, diag = 0.0;
                for (int k = rs[i]; k < rs[i + 1]; ++k)
                {
                    if (cs[k] == i)
                        diag += vs[k];
                    else
                        off += vs[k] * x[cs[k]];
                }
                if (std::abs(diag) > 1e-30)
                    x[i] = (b[i] - off) / diag;
            }
        }
    }
}

void GeometricMGPreconditioner::denseSolve(const Level& lv, const std::vector<double>& b,
                                           std::vector<double>& x)
{
    const int n = lv.n;
    std::vector<double> M(static_cast<std::size_t>(n) * (n + 1), 0.0);
    const auto& rs = lv.A.rowStart();
    const auto& cs = lv.A.cols();
    const auto& vs = lv.A.vals();
    for (int i = 0; i < n; ++i)
    {
        for (int k = rs[i]; k < rs[i + 1]; ++k)
            M[static_cast<std::size_t>(i) * (n + 1) + cs[k]] += vs[k];
        M[static_cast<std::size_t>(i) * (n + 1) + n] = b[i];
    }
    for (int k = 0; k < n; ++k)
    {
        int p = k;
        for (int i = k + 1; i < n; ++i)
            if (std::abs(M[static_cast<std::size_t>(i) * (n + 1) + k])
                > std::abs(M[static_cast<std::size_t>(p) * (n + 1) + k]))
                p = i;
        for (int j = k; j <= n; ++j)
            std::swap(M[static_cast<std::size_t>(k) * (n + 1) + j],
                      M[static_cast<std::size_t>(p) * (n + 1) + j]);
        const double piv = M[static_cast<std::size_t>(k) * (n + 1) + k];
        if (std::abs(piv) < 1e-30)
            continue;
        for (int i = k + 1; i < n; ++i)
        {
            const double f = M[static_cast<std::size_t>(i) * (n + 1) + k] / piv;
            if (f == 0.0)
                continue;
            for (int j = k; j <= n; ++j)
                M[static_cast<std::size_t>(i) * (n + 1) + j] -=
                    f * M[static_cast<std::size_t>(k) * (n + 1) + j];
        }
    }
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; --i)
    {
        double s = M[static_cast<std::size_t>(i) * (n + 1) + n];
        for (int j = i + 1; j < n; ++j)
            s -= M[static_cast<std::size_t>(i) * (n + 1) + j] * x[j];
        const double d = M[static_cast<std::size_t>(i) * (n + 1) + i];
        x[i] = std::abs(d) > 1e-30 ? s / d : 0.0;
    }
}

void GeometricMGPreconditioner::vcycle(int lv, const std::vector<double>& b,
                                       std::vector<double>& x) const
{
    const Level& L = levels_[lv];
    if (static_cast<int>(x.size()) != L.n)
        x.assign(static_cast<std::size_t>(L.n), 0.0);
    if (lv + 1 == static_cast<int>(levels_.size()))
    {
        denseSolve(L, b, x);
        return;
    }
    smooth(L, b, x, 2, false);
    std::vector<double> Ax(static_cast<std::size_t>(L.n), 0.0);
    L.A.product(x, Ax);
    std::vector<double> rc(static_cast<std::size_t>(L.coarseN), 0.0);
    for (int i = 0; i < L.n; ++i)
        rc[L.agg[i]] += b[i] - Ax[i];
    std::vector<double> xc;
    vcycle(lv + 1, rc, xc);
    for (int i = 0; i < L.n; ++i)
        x[i] += xc[L.agg[i]];
    smooth(L, b, x, 2, true);
}

void GeometricMGPreconditioner::apply(const std::vector<double>& r,
                                      std::vector<double>& z) const
{
    z.assign(r.size(), 0.0);
    if (structured_ && !levels_.empty())
        vcycle(0, r, z);
}

} // namespace cf
