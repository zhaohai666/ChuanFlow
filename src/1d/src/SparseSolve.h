#pragma once

// Shared 1D linear algebra: the textbook dense solver (DenseSolve.h) and a
// row-sparse sibling (K2, 2026-12-29). `SparseJac` stores each row as an
// ordered map, so assembling a network Jacobian costs O(nnz) memory instead of
// O(N^2). Elimination is sparse Gaussian elimination with the SAME row
// equilibration and partial pivoting as `solveDenseLinear`: pivot selection
// scans rows ascending with a strict `>` test and the update walks pivot-row
// entries in ascending column order, so the arithmetic sequence is identical
// to the dense path and the two answers agree bit for bit. Fill-in is created
// on demand by the row map.
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include "DenseSolve.h"
#include "cf/common/Error.h"

namespace cf
{
namespace detail
{

class SparseJac
{
public:
    using Row = std::map<std::size_t, double>;

    void reset(std::size_t n) { n_ = n; rows_.assign(n, Row{}); }
    Row& operator[](std::size_t i) { return rows_[i]; }
    const Row& operator[](std::size_t i) const { return rows_[i]; }
    std::size_t rows() const { return n_; }
    std::size_t nnz() const
    {
        std::size_t c = 0;
        for (const Row& r : rows_)
            for (const auto& kv : r)
                if (kv.second != 0.0) ++c;
        return c;
    }

private:
    std::size_t n_ = 0;
    std::vector<Row> rows_;
};

inline void jacReset(SparseJac& j, std::size_t n) { j.reset(n); }
inline void jacReset(std::vector<std::vector<double>>& j, std::size_t n)
{
    j.assign(n, std::vector<double>(n, 0.0));
}

inline std::size_t jacNnz(const SparseJac& j) { return j.nnz(); }
inline std::size_t jacNnz(const std::vector<std::vector<double>>& j)
{
    std::size_t c = 0;
    for (const auto& r : j)
        for (double v : r)
            if (v != 0.0) ++c;
    return c;
}

inline void solveSparseLinear(SparseJac& a, std::vector<double>& b)
{
    const std::size_t n = b.size();
    // Same row equilibration as the dense solver (see DenseSolve.h for the
    // 5.313 rationale): an algebraically identical system on unit row scales.
    for (std::size_t i = 0; i < n; ++i)
    {
        double rowMax = 0.0;
        for (const auto& kv : a[i]) rowMax = std::max(rowMax, std::abs(kv.second));
        if (rowMax == 0.0)
        {
            cfFatal("1d: singular Newton matrix - check that every node has a"
                    " pressure reference (fixed pressure or compliance)");
        }
        if (rowMax != 1.0)
        {
            for (auto& kv : a[i]) kv.second /= rowMax;
            b[i] /= rowMax;
        }
    }
    for (std::size_t k = 0; k < n; ++k)
    {
        std::size_t piv = k;
        double best = 0.0;
        for (std::size_t i = k; i < n; ++i)
        {
            const auto it = a[i].find(k);
            if (it != a[i].end() && std::abs(it->second) > best)
            {
                best = std::abs(it->second);
                piv = i;
            }
        }
        if (best < 1e-12)
        {
            cfFatal("1d: singular Newton matrix - check that every node has a"
                    " pressure reference (fixed pressure or compliance)");
        }
        if (piv != k)
        {
            std::swap(a[piv], a[k]);
            std::swap(b[piv], b[k]);
        }
        const double pivVal = a[k].find(k)->second;
        for (std::size_t i = k + 1; i < n; ++i)
        {
            auto it = a[i].find(k);
            if (it == a[i].end()) continue;
            const double m = it->second / pivVal;
            if (m == 0) continue;
            a[i].erase(it);
            for (const auto& kv : a[k])
            {
                if (kv.first == k) continue;
                if (kv.second == 0.0) continue;
                a[i][kv.first] -= m * kv.second;
            }
            b[i] -= m * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;)
    {
        const SparseJac::Row& r = a[i];
        double s = b[i];
        for (auto it = r.upper_bound(i); it != r.end(); ++it)
            s -= it->second * b[it->first];
        const auto diag = r.find(i);
        if (diag == r.end())
        {
            cfFatal("1d: singular Newton matrix - check that every node has a"
                    " pressure reference (fixed pressure or compliance)");
        }
        b[i] = s / diag->second;
    }
}

inline void solveLinear(std::vector<std::vector<double>>& a,
                        std::vector<double>& b)
{
    solveDenseLinear(a, b);
}
inline void solveLinear(SparseJac& a, std::vector<double>& b)
{
    solveSparseLinear(a, b);
}

} // namespace detail
} // namespace cf
