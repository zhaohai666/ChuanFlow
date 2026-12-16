// 5.490 (NATGM): unit tests for the native GMRES(m) solver and the ILU(0)
// preconditioner in cf_common. Every anchor is a small matrix whose exact
// solution is known, so the numbers below grade the solver itself rather
// than a downstream application.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "cf/common/Matrix.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                    \
    do {                                                                    \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }\
        else          { std::cout << "ok:   " << (msg) << "\n"; }            \
    } while (0)

static SparseMatrix convDiff2D(int n)
{
    // 2D upwind convection-diffusion on an n x n cell grid: diffusion 1 per
    // face, convection 10 along +x. Non-symmetric, diagonally dominant.
    SparseMatrix::Builder b(n * n);
    std::vector<double> diag(static_cast<std::size_t>(n * n), 0.0);
    const auto id = [n](int i, int j) { return i * n + j; };
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
        {
            const int c = id(i, j);
            double d = 4.0;
            if (i > 0) { b.add(c, id(i - 1, j), -1.0); d += 10.0; }
            if (i < n - 1) b.add(c, id(i + 1, j), -1.0);
            if (j > 0) b.add(c, id(i, j - 1), -1.0);
            if (j < n - 1) b.add(c, id(i, j + 1), -1.0);
            if (i > 0) b.add(c, id(i - 1, j), -10.0); // upwind convection
            if (i == 0) d += 10.0;                    // inflow Dirichlet
            diag[static_cast<std::size_t>(c)] = d;
        }
    return b.finishWithDiagonal(diag);
}

static SparseMatrix poisson2D(int n)
{
    // SPD 5-point Laplacian with homogeneous Dirichlet boundaries.
    SparseMatrix::Builder b(n * n);
    std::vector<double> diag(static_cast<std::size_t>(n * n), 0.0);
    const auto id = [n](int i, int j) { return i * n + j; };
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
        {
            const int c = id(i, j);
            double d = 0.0;
            if (i > 0) { b.add(c, id(i - 1, j), -1.0); d += 1.0; }
            else d += 2.0;
            if (i < n - 1) { b.add(c, id(i + 1, j), -1.0); d += 1.0; }
            else d += 2.0;
            if (j > 0) { b.add(c, id(i, j - 1), -1.0); d += 1.0; }
            else d += 2.0;
            if (j < n - 1) { b.add(c, id(i, j + 1), -1.0); d += 1.0; }
            else d += 2.0;
            diag[static_cast<std::size_t>(c)] = d;
        }
    return b.finishWithDiagonal(diag);
}

static double relDiff(const Field<double>& a, const Field<double>& b)
{
    double num = 0.0, den = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        num = std::max(num, std::abs(a[i] - b[i]));
        den = std::max(den, std::abs(b[i]));
    }
    return num / std::max(den, 1e-300);
}

int main()
{
    // ---- 1. exact ILU(0) factors on a 2x2 dense-pattern matrix -----------
    // A = [[4, 1], [2, 3]]: L = [[1, 0], [0.5, 1]], U = [[4, 1], [0, 2.5]]
    {
        SparseMatrix::Builder b(2);
        b.add(0, 1, 1.0);
        b.add(1, 0, 2.0);
        SparseMatrix A = b.finishWithDiagonal({4.0, 3.0});
        Ilu0Preconditioner P(A);
        std::vector<double> r{1.0, 0.0}, z;
        P.apply(r, z);
        std::vector<double> Az(2, 0.0);
        A.product(z, Az);
        CHECK(P.valid() && P.zeroPivots() == 0, "ILU(0) 2x2 factors valid");
        CHECK(std::abs(z[0] - 0.3) < 1e-14 && std::abs(z[1] + 0.2) < 1e-14,
              "ILU(0) 2x2 inverse apply exact (0.3, -0.2)");
        CHECK(std::abs(Az[0] - 1.0) < 1e-14 && std::abs(Az[1]) < 1e-14,
              "ILU(0) 2x2 apply solves A z = r to roundoff");
    }

    // ---- 2. non-symmetric convection-diffusion: GMRES + ILU(0) -----------
    {
        const int n = 20;
        SparseMatrix A = convDiff2D(n);
        Field<double> b(static_cast<std::size_t>(n * n), 1.0);
        Field<double> xDiag(static_cast<std::size_t>(n * n), 0.0);
        Field<double> xIlu(static_cast<std::size_t>(n * n), 0.0);
        Field<double> xRef(static_cast<std::size_t>(n * n), 0.0);
        const SolverReport rd = solveGMRES(A, b, xDiag, 1e-10, 2000, 30,
                                           nullptr);
        Ilu0Preconditioner P(A);
        const SolverReport ri = solveGMRES(A, b, xIlu, 1e-10, 2000, 30, &P);
        const SolverReport rb = solveBiCGStab(A, b, xRef, 1e-10, 2000);
        CHECK(rd.converged && ri.converged && rb.converged,
              "conv-diff: GMRES diag, GMRES ILU and BiCGStab all converge");
        CHECK(P.valid() && P.zeroPivots() == 0,
              "conv-diff: ILU(0) factorisation valid");
        CHECK(ri.iterations < rd.iterations,
              "conv-diff: ILU(0) needs fewer GMRES iterations than the"
              " inverse diagonal");
        std::cout << "     conv-diff iterations: diag " << rd.iterations
                  << ", ilu " << ri.iterations
                  << ", bicgstab " << rb.iterations << "\n";
        CHECK(relDiff(xIlu, xDiag) < 1e-8 && relDiff(xIlu, xRef) < 1e-7,
              "conv-diff: GMRES/ILU solution matches diagonal and BiCGStab");
        // the reported finalResidual is the infinity norm of the TRUE
        // residual ||b - A x||_inf, not the Krylov estimate
        std::vector<double> xx(xIlu.begin(), xIlu.end()), Ax(xx.size(), 0.0);
        A.product(xx, Ax);
        double inf = 0.0;
        for (std::size_t i = 0; i < xx.size(); ++i)
            inf = std::max(inf, std::abs(b[i] - Ax[i]));
        CHECK(std::abs(inf - ri.finalResidual) <= 1e-12 + 1e-9 * inf,
              "conv-diff: reported residual equals ||b - A x||_inf");
    }

    // ---- 3. SPD Poisson: agrees with CG, ILU beats diagonal ---------------
    {
        const int n = 30;
        SparseMatrix A = poisson2D(n);
        Field<double> b(static_cast<std::size_t>(n * n), 1.0);
        Field<double> xCg(static_cast<std::size_t>(n * n), 0.0);
        Field<double> xG(static_cast<std::size_t>(n * n), 0.0);
        Field<double> xI(static_cast<std::size_t>(n * n), 0.0);
        const SolverReport rc = solveCG(A, b, xCg, 1e-10, 2000);
        const SolverReport rg = solveGMRES(A, b, xG, 1e-10, 2000, 30,
                                           nullptr);
        Ilu0Preconditioner P(A);
        const SolverReport ri = solveGMRES(A, b, xI, 1e-10, 2000, 30, &P);
        CHECK(rc.converged && rg.converged && ri.converged,
              "poisson: CG, GMRES diag and GMRES ILU converge");
        CHECK(relDiff(xI, xCg) < 1e-8 && relDiff(xG, xCg) < 1e-8,
              "poisson: GMRES solutions match CG");
        CHECK(ri.iterations <= rg.iterations,
              "poisson: ILU(0) iterations <= diagonal iterations");
        std::cout << "     poisson iterations: cg " << rc.iterations
                  << ", gmres-diag " << rg.iterations
                  << ", gmres-ilu " << ri.iterations << "\n";
    }

    // ---- 4. zero-pivot ILU: invalid, inverse-diagonal fallback -----------
    {
        // A = [[0, 1], [1, 2]] (row 0 has no diagonal entry): invertible, but
        // no ILU(0) factorisation exists. valid() must be false and apply()
        // must fall back to 1/d (the stored inverse diagonal defaults to 1
        // where no diagonal was found).
        SparseMatrix::Builder b(2);
        b.add(0, 1, 1.0);
        b.add(1, 0, 1.0);
        b.add(1, 1, 2.0);
        SparseMatrix A = b.finish();
        Ilu0Preconditioner P(A);
        CHECK(!P.valid() && P.zeroPivots() >= 1,
              "zero-pivot: ILU(0) marked invalid with a counted zero pivot");
        std::vector<double> r{2.0, 4.0}, z;
        P.apply(r, z);
        CHECK(std::abs(z[0] - 2.0) < 1e-15 && std::abs(z[1] - 2.0) < 1e-15,
              "zero-pivot: apply falls back to the inverse diagonal (1, 1/2)");
        // the outer GMRES still works on the fallback preconditioner
        Field<double> rhs{3.0, 6.0};   // A * (4, 3) = (3, 10)? solve and check
        Field<double> x(2, 0.0);
        const SolverReport rep = solveGMRES(A, rhs, x, 1e-12, 50, 30, &P);
        std::vector<double> xx(x.begin(), x.end()), Ax(2, 0.0);
        A.product(xx, Ax);
        const double res = std::max(std::abs(3.0 - Ax[0]),
                                    std::abs(6.0 - Ax[1]));
        CHECK(rep.converged && res < 1e-10,
              "zero-pivot: GMRES still solves with the fallback diagonal");
    }

    // ---- 5. iteration cap and restart=1 -----------------------------------
    {
        const int n = 20;
        SparseMatrix A = poisson2D(n);
        Field<double> b(static_cast<std::size_t>(n * n), 1.0);
        Field<double> x(static_cast<std::size_t>(n * n), 0.0);
        const SolverReport capped = solveGMRES(A, b, x, 1e-12, 3, 30, nullptr);
        CHECK(!capped.converged && capped.iterations == 3,
              "cap: maxIter 3 stops at 3 iterations and reports NOT-converged");
        // restart=1 (GMRES(1) = steepest-descent-like) still converges when
        // given enough iterations on this well-conditioned matrix
        Field<double> x1(static_cast<std::size_t>(n * n), 0.0);
        const SolverReport r1 = solveGMRES(A, b, x1, 1e-8, 50000, 1, nullptr);
        std::vector<double> xx(x1.begin(), x1.end()), Ax(xx.size(), 0.0);
        A.product(xx, Ax);
        double inf = 0.0;
        for (std::size_t i = 0; i < xx.size(); ++i)
            inf = std::max(inf, std::abs(b[i] - Ax[i]));
        CHECK(r1.converged && inf < 1e-6,
              "restart=1: single-vector Arnoldi converges to the tolerance");
        std::cout << "     restart=1 iterations: " << r1.iterations << "\n";
    }

    // ---- 6. exact initial guess with tol 0 ---------------------------------
    {
        const int n = 10;
        SparseMatrix A = poisson2D(n);
        std::vector<double> exact(static_cast<std::size_t>(n * n), 0.0);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact[i] = 1.0 + 0.01 * static_cast<double>(i % 7);
        std::vector<double> Ax(exact.size(), 0.0);
        A.product(exact, Ax);
        Field<double> b;
        b.assign(Ax.begin(), Ax.end());
        Field<double> x;
        x.assign(exact.begin(), exact.end());
        const SolverReport rep = solveGMRES(A, b, x, 0.0, 100, 30, nullptr);
        CHECK(rep.converged && rep.iterations == 0
              && rep.initialResidual <= 1e-12,
              "tol=0: exact initial guess converges in zero iterations");
    }

    if (failures)
    {
        std::cout << "FAILED " << failures << " checks\n";
        return 1;
    }
    std::cout << "all linear solver unit checks passed\n";
    return 0;
}
