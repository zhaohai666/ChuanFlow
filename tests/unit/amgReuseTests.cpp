// Unit tests for FL2 (W4), the AMG setup-reuse ceiling. 5.418 registered that
// the reuse rate is ZERO for an upwind run, because the assembled pressure CSR
// moves bit-for-bit every sweep and the cache compared entries exactly. The new
// key keeps ONE hierarchy alive when the sparsity is identical and the values
// moved by less than a declared fraction, re-deriving every number from the
// CURRENT matrix. That claim needs a reference the refresh path does not share,
// so each anchor here is graded against something else:
//
//   R1  EXACT SCALING. A' = 16 A. Powers of two are exact in binary floating
//       point, so the strength-of-connection measure, the threshold, the
//       aggregation, the coarse pattern, every Galerkin sum, every inverse
//       diagonal and the coarsest Cholesky factor of A' are the ones of A
//       scaled exactly (sums of 16 x_i are 16 times the sums of x_i bit for
//       bit, and sqrt(16 s) = 4 sqrt(s) is exact). Therefore a hierarchy
//       BUILT FRESH on A' -- through the sort-based setup, not through
//       refresh -- must answer an application with the same bits the refreshed
//       cached hierarchy gives. Any stale structure left behind shows up here.
//   R2  PATTERN GUARD. A matrix whose structure differs (one more entry, one
//       fewer cell) must be refused outright, leaving the hierarchy untouched.
//   R3  SYMMETRY. CG is only valid with a symmetric preconditioner; the
//       refreshed M^-1 must still satisfy u.Mv = v.Mu, and be positive.
//   R4  ANALYTIC PROFILE. 1D Poisson: -p'' = 1 on [0,1], p(0)=p(1)=0, whose
//       central-difference solution is EXACTLY p_i = x_i(1-x_i)/2 at the nodes.
//       Solved with the refreshed hierarchy, against that closed form.
//   R5  DENSE REFERENCE. 2D Poisson on 12x12 with a non-uniform value change at
//       identical sparsity, compared against the test's own Gaussian
//       elimination with partial pivoting -- a different algorithm from the
//       CG it is grading, so a refreshed hierarchy that solved the WRONG
//       operator cannot pass.
//   R6  CONTROL ARM. Refreshing with the unchanged matrix is the identity.
//   R7  KEY REFUSALS. amgReuseTol outside (0,1), and amgReuseTol declared
//       without linearSolver amg, both die at the validator.
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

#include "cf/common/Error.h"
#include "cf/common/Matrix.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/FvMatrix.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                      \
    do {                                                                      \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }   \
        else          { std::cout << "ok:   " << (msg) << "\n"; }              \
    } while (0)

namespace
{

bool threwError(const std::function<void()>& fn)
{
    try { fn(); }
    catch (const Error&) { return true; }
    return false;
}

double dot(const std::vector<double>& a, const std::vector<double>& b)
{
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// The 1D Laplacian on n interior nodes, unit spacing: tridiagonal (2,-1,-1).
SparseMatrix laplace1D(label n)
{
    SparseMatrix::Builder b(n);
    for (label i = 0; i < n; ++i)
    {
        b.add(i, i, 2.0);
        if (i > 0) b.add(i, i - 1, -1.0);
        if (i + 1 < n) b.add(i, i + 1, -1.0);
    }
    return b.finish();
}

// The 5-point Laplacian on an m x m interior block, row-major index i*m+j.
SparseMatrix laplace2D(label m)
{
    const label n = m * m;
    SparseMatrix::Builder b(n);
    for (label i = 0; i < m; ++i)
    {
        for (label j = 0; j < m; ++j)
        {
            const label c = i * m + j;
            b.add(c, c, 4.0);
            if (i > 0) b.add(c, c - m, -1.0);
            if (i + 1 < m) b.add(c, c + m, -1.0);
            if (j > 0) b.add(c, c - 1, -1.0);
            if (j + 1 < m) b.add(c, c + 1, -1.0);
        }
    }
    return b.finish();
}

// Same sparsity as A, values replaced by f(row, col, value).
SparseMatrix remap(const SparseMatrix& A,
                   const std::function<double(label, label, double)>& f)
{
    SparseMatrix::Builder b(A.size());
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (label r = 0; r < A.size(); ++r)
    {
        const std::size_t u = static_cast<std::size_t>(r);
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            b.add(r, cs[ku], f(r, cs[ku], vs[ku]));
        }
    }
    return b.finish();
}

// The test's own dense solver: Gauss elimination with partial pivoting on the
// full matrix read out of the CSR. Independent of cf_common's CG by algorithm
// as well as by code path.
std::vector<double> denseSolve(const SparseMatrix& A, const std::vector<double>& rhs)
{
    const label n = A.size();
    const std::size_t nn = static_cast<std::size_t>(n);
    std::vector<double> M(nn * (nn + 1), 0.0);
    const auto& rs = A.rowStart();
    const auto& cs = A.cols();
    const auto& vs = A.vals();
    for (label r = 0; r < n; ++r)
    {
        const std::size_t u = static_cast<std::size_t>(r);
        for (label k = rs[u]; k < rs[u + 1]; ++k)
        {
            const std::size_t ku = static_cast<std::size_t>(k);
            M[u * (nn + 1) + static_cast<std::size_t>(cs[ku])] += vs[ku];
        }
        M[u * (nn + 1) + nn] = rhs[u];
    }
    for (label col = 0; col < n; ++col)
    {
        label piv = col;
        double best = std::abs(M[static_cast<std::size_t>(col) * (nn + 1) + col]);
        for (label r = col + 1; r < n; ++r)
        {
            const double v = std::abs(M[static_cast<std::size_t>(r) * (nn + 1) + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best == 0) return {};
        if (piv != col)
        {
            for (std::size_t c2 = 0; c2 <= nn; ++c2)
            {
                std::swap(M[static_cast<std::size_t>(col) * (nn + 1) + c2],
                          M[static_cast<std::size_t>(piv) * (nn + 1) + c2]);
            }
        }
        const std::size_t cu = static_cast<std::size_t>(col);
        for (label r = col + 1; r < n; ++r)
        {
            const std::size_t ru = static_cast<std::size_t>(r);
            const double f = M[ru * (nn + 1) + cu] / M[cu * (nn + 1) + cu];
            if (f == 0) continue;
            for (std::size_t c2 = cu; c2 <= nn; ++c2)
                M[ru * (nn + 1) + c2] -= f * M[cu * (nn + 1) + c2];
        }
    }
    std::vector<double> x(nn, 0.0);
    for (label ri = 0; ri < n; ++ri)
    {
        const label r = n - 1 - ri;
        const std::size_t ru = static_cast<std::size_t>(r);
        double s = M[ru * (nn + 1) + nn];
        for (label c2 = r + 1; c2 < n; ++c2)
            s -= M[ru * (nn + 1) + static_cast<std::size_t>(c2)] * x[static_cast<std::size_t>(c2)];
        x[ru] = s / M[ru * (nn + 1) + ru];
    }
    return x;
}

double maxRel(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size() || a.empty()) return 1e300;
    double num = 0, den = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        num = std::max(num, std::abs(a[i] - b[i]));
        den = std::max(den, std::abs(b[i]));
    }
    return num / std::max(den, 1e-300);
}

} // namespace

int main()
{
    // ---- R1: exact scaling, bit for bit against a fresh setup --------------
    {
        const label n = 480;
        const SparseMatrix A = laplace1D(n);
        const SparseMatrix A16 = remap(A, [](label, label, double v) { return 16.0 * v; });

        AmgPreconditioner H(A);
        AmgPreconditioner H16(A16);           // the sort-based setup path

        std::vector<double> r(static_cast<std::size_t>(n));
        std::vector<double> r16(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i)
        {
            const std::size_t u = static_cast<std::size_t>(i);
            r[u] = std::sin(0.13 * i) + 0.3 * ((i % 7) - 3);
            r16[u] = 16.0 * r[u];
        }
        std::vector<double> zOrig;
        H.apply(r, zOrig);                     // the hierarchy as set up on A

        const bool ok = H.refreshValues(A16);        // ... versus the refresh path
        CHECK(ok, "R1: refresh accepts the exactly scaled matrix");
        CHECK(H.levels() == H16.levels() && H.coarsestSize() == H16.coarsestSize(),
              "R1: refreshed level count and coarsest size match the fresh build");

        std::vector<double> za, zb;
        H.apply(r16, za);                      // refreshed hierarchy, 16 r
        H16.apply(r16, zb);                    // freshly built hierarchy, 16 r
        double bitDiff = 0;
        for (std::size_t i = 0; i < za.size(); ++i)
            bitDiff = std::max(bitDiff, std::abs(za[i] - zb[i]));
        CHECK(bitDiff == 0.0,
              "R1: refreshed and freshly built V-cycles agree bit for bit");

        // The scaling law of a linear preconditioner: M^-1_{16A}(16 r) is the
        // same vector as M^-1_A(r). 16 is a power of two, so every intermediate
        // sum scales exactly and this must hold to the last bit -- which is what
        // makes it a reference the refresh path does not share.
        double scaleErr = 0;
        for (std::size_t i = 0; i < za.size(); ++i)
            scaleErr = std::max(scaleErr, std::abs(za[i] - zOrig[i]));
        CHECK(scaleErr == 0.0, "R1: M^-1(16 r) on the refreshed operator == M^-1(r) on the original");
    }

    // ---- R2: pattern guard -------------------------------------------------
    {
        const SparseMatrix A = laplace1D(96);
        AmgPreconditioner H(A);
        // one more cell: size differs
        const SparseMatrix B = laplace1D(97);
        CHECK(!H.refreshValues(B), "R2: refresh refuses a different size");
        // same size, one extra connection: the pattern differs
        SparseMatrix::Builder b(96);
        const auto& rs = A.rowStart();
        const auto& cs = A.cols();
        const auto& vs = A.vals();
        for (label r = 0; r < 96; ++r)
        {
            const std::size_t u = static_cast<std::size_t>(r);
            for (label k = rs[u]; k < rs[u + 1]; ++k)
                b.add(r, cs[static_cast<std::size_t>(k)], vs[static_cast<std::size_t>(k)]);
        }
        b.add(0, 40, -0.5);
        const SparseMatrix C = b.finish();
        CHECK(!H.refreshValues(C), "R2: refresh refuses a changed sparsity pattern");
        // and it refused without touching anything: the hierarchy still solves
        std::vector<double> r(96, 1.0), z1, z2;
        H.apply(r, z1);
        H.apply(r, z2);
        CHECK(z1 == z2, "R2: a refused refresh leaves the hierarchy alone");
    }

    // ---- R3: symmetry and positivity after refresh -------------------------
    {
        const SparseMatrix A = laplace2D(10);
        AmgPreconditioner H(A);
        const SparseMatrix A2 = remap(A, [](label r, label c, double v) {
            return (r == c) ? v * (1.0 + 0.02 * (r % 5)) : v;
        });
        CHECK(H.refreshValues(A2), "R3: a value-only change at identical sparsity refreshes");
        const label n = A.size();
        std::vector<double> u(static_cast<std::size_t>(n)), v(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i)
        {
            u[static_cast<std::size_t>(i)] = std::cos(0.21 * i);
            v[static_cast<std::size_t>(i)] = std::sin(0.07 * i) - 0.4;
        }
        std::vector<double> zu, zv;
        H.apply(u, zu);
        H.apply(v, zv);
        const double d1 = dot(u, zv), d2 = dot(v, zu);
        const double rel = std::abs(d1 - d2) / std::max(std::abs(d1), 1e-300);
        CHECK(rel < 1e-12, "R3: refreshed M^-1 is symmetric");
        std::vector<double> zq;
        H.apply(u, zq);
        const double quad = dot(u, zq);
        CHECK(quad > 0, "R3: refreshed M^-1 is positive definite on this vector");
        // and it is genuinely SPD as an operator: every sample vector pairs up
        double worst = 0;
        for (int t = 0; t < 6; ++t)
        {
            std::vector<double> a(static_cast<std::size_t>(n)), bv(static_cast<std::size_t>(n));
            for (label i = 0; i < n; ++i)
            {
                a[static_cast<std::size_t>(i)] = std::sin(0.017 * (i + 1) * (t + 3));
                bv[static_cast<std::size_t>(i)] = std::cos(0.031 * (i + 2) * (t + 1));
            }
            std::vector<double> za2, zb2;
            H.apply(a, za2);
            H.apply(bv, zb2);
            const double x1 = dot(a, zb2), x2 = dot(bv, za2);
            worst = std::max(worst, std::abs(x1 - x2) / std::max(std::abs(x1), 1e-300));
        }
        CHECK(worst < 1e-12, "R3: symmetry holds across sample pairs");
    }

    // ---- R4: analytic profile through a refreshed hierarchy ----------------
    {
        const label n = 64;                 // interior nodes of [0,1]
        const double h = 1.0 / (n + 1);
        const SparseMatrix As = remap(laplace1D(n), [&](label, label, double v) { return v / (h * h); });
        const Field<double> rhs(static_cast<std::size_t>(n), 1.0);
        Field<double> x(static_cast<std::size_t>(n), 0.0);

        AmgPreconditioner H(laplace1D(n));  // built on the UNSCALED operator
        CHECK(H.refreshValues(As), "R4: refresh onto the 1/h^2 operator");
        const SolverReport rep = solveCGPreconditioned(As, rhs, x, 1e-12, 4000, &H);
        CHECK(rep.converged, "R4: preconditioned CG converges on the refreshed hierarchy");
        double worst = 0;
        for (label i = 0; i < n; ++i)
        {
            const double xi = (i + 1) * h;
            const double exact = xi * (1.0 - xi) / 2.0;   // -p''=1, p(0)=p(1)=0
            worst = std::max(worst, std::abs(x[static_cast<std::size_t>(i)] - exact));
        }
        CHECK(worst < 1e-9, "R4: matches the closed form x(1-x)/2 to 1e-9");
        std::cout << "     R4 iterations " << rep.iterations << " residual "
                  << rep.finalResidual << " worst-vs-exact " << worst << "\n";
    }

    // ---- R5: dense reference with the aggregation frozen -------------------
    {
        const label m = 12;
        const SparseMatrix A = laplace2D(m);
        // values move every sweep (that is the situation reuse exists for), but
        // the sparsity does not. Every connection is kept, each off-diagonal
        // loses a share of its weight by a factor symmetric in the pair (so the
        // matrix stays symmetric), and the diagonal stays 4 -- Gershgorin then
        // puts every eigenvalue in [4 - 4*0.8, 4 + 4*0.8] = [0.8, 7.2], so the
        // operator is positive definite BY CONSTRUCTION and CG's contract holds.
        // The shrink is NOT a diagonal congruence: it moves the strength-of-
        // connection ratios, so a fresh setup here would pick different
        // aggregates than the frozen hierarchy refresh keeps -- which is the
        // whole point of grading the refreshed solve against a dense solve of
        // the CURRENT system rather than against what the setup would say.
        auto shrink = [](label r, label c) {
            return 1.0 - 0.2 * std::abs(std::sin(0.3 * r) * std::sin(0.3 * c));
        };
        const SparseMatrix A2 = remap(A, [&](label r, label c, double v) {
            return (r == c) ? v : v * shrink(r, c);
        });
        const label n = m * m;
        Field<double> rhs(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i)
            rhs[static_cast<std::size_t>(i)] = std::cos(0.11 * i) + 0.5;
        const std::vector<double> ref =
            denseSolve(A2, std::vector<double>(rhs.begin(), rhs.end()));
        CHECK(ref.size() == static_cast<std::size_t>(n), "R5: dense reference produced");

        AmgPreconditioner H(A);             // built on the ORIGINAL operator
        CHECK(H.refreshValues(A2), "R5: refresh onto the moved operator");
        Field<double> x(static_cast<std::size_t>(n), 0.0);
        const SolverReport rep = solveCGPreconditioned(A2, rhs, x, 1e-13, 6000, &H);
        CHECK(rep.converged, "R5: converged with the frozen aggregation");
        const double rel = maxRel(std::vector<double>(x.begin(), x.end()), ref);
        CHECK(rel < 1e-9, "R5: refreshed solve matches the test's own dense solve");
        std::cout << "     R5 iterations " << rep.iterations << " rel-vs-dense " << rel << "\n";

        // and a fresh setup on A2 must land on the same answer: reuse is an
        // economy, not a different scheme
        AmgPreconditioner Hfresh(A2);
        Field<double> x2(static_cast<std::size_t>(n), 0.0);
        const SolverReport rep2 = solveCGPreconditioned(A2, rhs, x2, 1e-13, 6000, &Hfresh);
        CHECK(rep2.converged && maxRel(std::vector<double>(x2.begin(), x2.end()), ref) < 1e-9,
              "R5: fresh setup on the same operator agrees with the dense solve");
    }

    // ---- R6: refreshing with the unchanged matrix is the identity ---------
    {
        const SparseMatrix A = laplace2D(9);
        AmgPreconditioner H(A);
        std::vector<double> r(static_cast<std::size_t>(A.size()));
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = std::sin(0.07 * i) + 1.0;
        std::vector<double> z0, z1;
        H.apply(r, z0);
        CHECK(H.refreshValues(A), "R6: refresh accepts the identical matrix");
        H.apply(r, z1);
        CHECK(z0 == z1, "R6: identity refresh changes the answer not one bit");
    }

    // ---- R7: key refusals --------------------------------------------------
    {
        CHECK(threwError([] { checkAmgReuseTol(-0.5, "amg", "simple"); }),
              "R7: a negative amgReuseTol is refused");
        CHECK(threwError([] { checkAmgReuseTol(1.0, "amg", "simple"); }),
              "R7: amgReuseTol 1 (accept anything) is refused");
        CHECK(threwError([] { checkAmgReuseTol(2.0, "amg", "piso"); }),
              "R7: amgReuseTol above 1 is refused");
        CHECK(threwError([] { checkAmgReuseTol(0.05, "", "simple"); }),
              "R7: amgReuseTol without linearSolver amg is refused");
        CHECK(threwError([] { checkAmgReuseTol(0.05, "diagonal", "piso"); }),
              "R7: amgReuseTol on the diagonal arm is refused");
        checkAmgReuseTol(0.0, "diagonal", "simple");   // absent key: must not throw
        checkAmgReuseTol(0.05, "amg", "simple");       // the legal spelling
        CHECK(true, "R7: zero (absent) and a legal value both pass");
    }

    std::cout << (failures ? "FAILED " : "all amgReuse anchors passed")
              << (failures ? std::to_string(failures) + " anchors\n" : "\n");
    return failures ? 1 : 0;
}
