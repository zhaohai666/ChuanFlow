#pragma once

#include <vector>

#include "cf/common/Matrix.h"

namespace cf
{

/// 5.592 (SPARSEDIRECT, P1-15 native sparse direct solver): sparse LU with
/// threshold-free partial pivoting on the CSR `SparseMatrix`. Rows are kept
/// as ordered maps; during elimination the pivot column is cleared below the
/// diagonal and the multipliers remain in the lower triangle (unit L), while
/// the diagonal and upper entries form U. Deterministic: the pivot at step k
/// is the largest-magnitude entry in column k among rows k..n-1 (first row
/// wins ties), so the result is reproducible bit for bit.
struct SparseDirectReport
{
    label n = 0;
    label nnzA = 0;
    label nnzLU = 0;
    label lowerEntries = 0;
    label upperEntries = 0;
    int pivotSwaps = 0;
    double minPivotAbs = 0;
    double fillRatio = 0; // nnzLU / nnzA
    bool singular = false;
};

/// Factor and solve A x = b in one call. The factorisation is kept inside the
/// solver object so multiple right-hand sides can reuse it. A pivot with
/// |p_k| <= singularityTol * max|A_ij| marks the matrix singular: x is left
/// untouched and report.singular is set (the caller decides whether to abort).
class SparseDirectSolver
{
public:
    /// Factorise A. `singularityTol` must be > 0 (relative to max|A_ij|).
    void factorize(const SparseMatrix& A, double singularityTol = 1e-14);

    /// Solve with the stored factors. Returns false if the matrix was singular.
    bool solve(const std::vector<double>& b, std::vector<double>& x) const;

    const SparseDirectReport& report() const { return report_; }

private:
    label n_ = 0;
    std::vector<std::vector<std::pair<label, double>>> rows_; // col -> val
    std::vector<label> perm_; // position -> original row
    SparseDirectReport report_;
};

} // namespace cf
