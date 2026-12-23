#include "cf/common/SparseDirect.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace cf
{

void SparseDirectSolver::factorize(const SparseMatrix& A, double singularityTol)
{
    report_ = SparseDirectReport{};
    n_ = A.size();
    report_.n = n_;
    report_.nnzA = static_cast<label>(A.vals().size());
    if (!(singularityTol > 0) || !std::isfinite(singularityTol))
        singularityTol = 1e-14;

    std::vector<std::map<label, double>> rows(static_cast<std::size_t>(n_));
    double maxAbs = 0;
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (label i = 0; i < n_; ++i)
        for (label p = rs[i]; p < rs[i + 1]; ++p)
        {
            if (cs[p] < 0 || cs[p] >= n_) continue;
            rows[i][cs[p]] += vs[p];
            maxAbs = std::max(maxAbs, std::abs(vs[p]));
        }
    perm_.resize(static_cast<std::size_t>(n_));
    for (label i = 0; i < n_; ++i) perm_[i] = i;
    report_.minPivotAbs = maxAbs;
    report_.singular = false;

    const double tiny = singularityTol * std::max(maxAbs, 1e-300);
    for (label k = 0; k < n_; ++k)
    {
        // partial pivoting: largest |a_ik| among rows k..n-1
        label best = -1;
        double bestVal = 0;
        for (label i = k; i < n_; ++i)
        {
            const auto it = rows[i].find(k);
            if (it == rows[i].end()) continue;
            const double av = std::abs(it->second);
            if (best < 0 || av > bestVal)
            {
                best = i;
                bestVal = av;
            }
        }
        if (best < 0 || bestVal <= tiny)
        {
            report_.singular = true;
            return;
        }
        if (best != k)
        {
            std::swap(rows[k], rows[best]);
            std::swap(perm_[k], perm_[best]);
            ++report_.pivotSwaps;
        }
        report_.minPivotAbs = std::min(report_.minPivotAbs, bestVal);
        // collect pivot row entries to the right of k
        std::vector<std::pair<label, double>> pivotRow;
        for (auto it = rows[k].upper_bound(k); it != rows[k].end(); ++it)
            pivotRow.emplace_back(it->first, it->second);
        const double diag = rows[k][k];
        for (label i = k + 1; i < n_; ++i)
        {
            auto it = rows[i].find(k);
            if (it == rows[i].end()) continue;
            const double factor = it->second / diag;
            it->second = factor; // keep multiplier as L(i,k)
            for (const auto& kv : pivotRow)
                rows[i][kv.first] -= factor * kv.second;
        }
    }

    rows_.assign(static_cast<std::size_t>(n_), {});
    label lower = 0, upper = 0;
    for (label i = 0; i < n_; ++i)
    {
        rows_[i].reserve(rows[i].size());
        for (const auto& kv : rows[i])
        {
            if (kv.second == 0.0) continue;
            rows_[i].emplace_back(kv.first, kv.second);
            if (kv.first < i) ++lower;
            else ++upper;
        }
    }
    report_.lowerEntries = lower;
    report_.upperEntries = upper;
    report_.nnzLU = lower + upper;
    report_.fillRatio = report_.nnzA > 0
                            ? static_cast<double>(report_.nnzLU)
                                  / static_cast<double>(report_.nnzA)
                            : 0.0;
}

bool SparseDirectSolver::solve(const std::vector<double>& b,
                               std::vector<double>& x) const
{
    if (report_.singular || n_ == 0
        || b.size() != static_cast<std::size_t>(n_))
        return false;
    std::vector<double> y(static_cast<std::size_t>(n_), 0.0);
    // forward substitution with P b (unit lower triangular L)
    for (label i = 0; i < n_; ++i)
    {
        double s = b[static_cast<std::size_t>(perm_[i])];
        for (const auto& kv : rows_[i])
        {
            if (kv.first >= i) break;
            s -= kv.second * y[static_cast<std::size_t>(kv.first)];
        }
        y[static_cast<std::size_t>(i)] = s;
    }
    x.assign(static_cast<std::size_t>(n_), 0.0);
    for (label i = n_ - 1; i >= 0; --i)
    {
        double s = y[static_cast<std::size_t>(i)];
        double d = 0;
        for (const auto& kv : rows_[i])
        {
            if (kv.first < i) continue;
            if (kv.first == i) d = kv.second;
            else s -= kv.second * x[static_cast<std::size_t>(kv.first)];
        }
        if (d == 0.0) return false;
        x[static_cast<std::size_t>(i)] = s / d;
    }
    return true;
}

} // namespace cf
