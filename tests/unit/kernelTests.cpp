// Unit tests for the kernel foundations: mesh geometry, dictionary,
// vector algebra and a minimal fvMatrix assembly.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <algorithm>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Vector.h"
#include "cf/common/BlockTridiagonal.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                    \
    do {                                                                    \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }\
        else          { std::cout << "ok:   " << (msg) << "\n"; }            \
    } while (0)

static bool near(double a, double b, double tol = 1e-10)
{
    return std::abs(a - b) < tol;
}

int main()
{
    // ---- vector algebra ----
    Vector a{1, 2, 3}, b{4, -5, 6};
    CHECK(near(dot(a, b), 4 - 10 + 18), "dot product");
    Vector c = cross(a, b);
    CHECK(near(c.x, 2 * 6 - 3 * (-5)) && near(c.y, 3 * 4 - 1 * 6)
          && near(c.z, 1 * (-5) - 2 * 4), "cross product");

    // ---- dictionary ----
    Dictionary d = Dictionary::parseString(R"(
        alpha 1.5;
        name  myWall;
        dims  (2 3 4);
        words (inlet outlet);
        nested
        {
            inner { deep 7; }
        }
    )");
    CHECK(near(d.getScalar("alpha"), 1.5), "dict scalar");
    CHECK(d.getWord("name") == "myWall", "dict word");
    CHECK(d.getScalarList("dims").size() == 3, "dict numeric list");
    CHECK(d.getWordList("words")[1] == "outlet", "dict word list");
    CHECK(near(d.getDict("nested").getDict("inner").getScalar("deep"), 7), "dict nested");
    bool threw = false;
    try { d.getWord("missing"); } catch (const Error&) { threw = true; }
    CHECK(threw, "dict missing key throws");

    // ---- block mesh geometry: 2x2x2 unit cube ----
    polyMesh mesh = BlockMesh::create({0, 0, 0}, {1, 1, 1}, 2, 2, 2);
    CHECK(mesh.nCells() == 8, "mesh cell count");
    CHECK(mesh.nInternalFaces() == 12, "mesh internal faces");
    CHECK(mesh.nBoundaryFaces() == 24, "mesh boundary faces");
    double totVol = 0;
    for (const auto v : mesh.cellVolumes()) totVol += v;
    CHECK(near(totVol, 1.0, 1e-10), "mesh total volume");
    CHECK(near(mesh.cellVolumes()[0], 0.125, 1e-10), "mesh cell volume");

    // closed surface per cell: sum of area vectors = 0
    bool closed = true;
    {
        std::vector<Vector> sums(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
        for (label f = 0; f < mesh.nFaces(); ++f)
        {
            const auto& sf = mesh.faceSf()[static_cast<std::size_t>(f)];
            sums[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])] += sf;
            if (f < mesh.nInternalFaces())
            {
                sums[static_cast<std::size_t>(mesh.neighbour()[static_cast<std::size_t>(f)])] -= sf;
            }
        }
        for (const auto& s : sums) closed = closed && mag(s) < 1e-12;
    }
    CHECK(closed, "area vectors close every cell");

    // ---- fields + boundary linearisation ----
    volScalarField T(mesh, "T", 0.0);
    const label pLeft = mesh.patchIdByName("xmin");
    T.setPatchValue(pLeft, "fixedValue", 2.0);
    T.setPatchValue(mesh.patchIdByName("xmax"), "zeroGradient", 0.0);
    // find a boundary face on xmin
    label bf = -1;
    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
    {
        const auto& pa = mesh.patches()[static_cast<std::size_t>(pLeft)];
        if (f >= pa.start && f < pa.start + pa.size) { bf = f; break; }
    }
    CHECK(bf >= 0, "found xmin boundary face");
    scalar coeff = 0, konst = 0;
    T.linearise(bf, coeff, konst);
    CHECK(near(coeff, 0) && near(konst, 2.0), "fixedValue linearisation");

    // ---- single-cell diffusion: solve laplacian == 0 with two Dirichlet ----
    polyMesh slab = BlockMesh::create({0, 0, 0}, {1, 1, 1}, 1, 1, 1);
    volScalarField F(slab, "F", 0.5);
    F.setPatchValue(slab.patchIdByName("xmin"), "fixedValue", 0.0);
    F.setPatchValue(slab.patchIdByName("xmax"), "fixedValue", 1.0);
    fvMatrix eq(slab, viewOf(F), "FEqn");
    fvm::laplacian(eq, 1.0, "none", -1);
    auto rep = eq.solve(fvMatrix::Controls{1e-10, 100, 0, "", nullptr});
    // one cell, two Dirichlet faces: diag = sum 1/d * ( -1 ) contributions...
    // A = 2, rhs = 1  => F = 0.5 (linear profile through the cell centre)
    CHECK(rep.converged, "single-cell solve converged");
    CHECK(near(eq.solution()[0][0], 0.5, 1e-9), "single-cell linear profile");

    // ---- block-tridiagonal direct solver (5.433 foundation) ----
    // A dense reference assembles the same (n*m) x (n*m) matrix the block
    // object describes and is LU-solved; the block-Thomas result must match.
    auto denseSolve = [](const std::vector<std::vector<double>>& A,
                         const std::vector<double>& bb,
                         std::vector<double>& xx) -> bool {
        const int N = static_cast<int>(A.size());
        std::vector<std::vector<double>> M(N, std::vector<double>(N + 1));
        for (int i = 0; i < N; ++i)
        {
            for (int j = 0; j < N; ++j) M[i][j] = A[i][j];
            M[i][N] = bb[i];
        }
        for (int c = 0; c < N; ++c)
        {
            int p = c; double best = std::abs(M[c][c]);
            for (int r = c + 1; r < N; ++r)
                if (std::abs(M[r][c]) > best) { best = std::abs(M[r][c]); p = r; }
            if (!(best > 1e-14)) return false;
            std::swap(M[c], M[p]);
            for (int r = c + 1; r < N; ++r)
            {
                const double f = M[r][c] / M[c][c];
                for (int j = c; j <= N; ++j) M[r][j] -= f * M[c][j];
            }
        }
        xx.assign(N, 0.0);
        for (int i = N - 1; i >= 0; --i)
        {
            double s = M[i][N];
            for (int j = i + 1; j < N; ++j) s -= M[i][j] * xx[j];
            xx[i] = s / M[i][i];
        }
        return true;
    };

    // m = 1 degenerates to scalar Thomas.
    {
        BlockTridiagonal A(4, 1);
        const double d[4] = {4, 4, 4, 4};
        const double lo[3] = {1, 1, 1}, up[3] = {1, 1, 1};
        for (int i = 0; i < 4; ++i) A.D(i, 0, 0) = d[i];
        for (int i = 0; i < 3; ++i) { A.L(i + 1, 0, 0) = lo[i]; A.U(i, 0, 0) = up[i]; }
        const std::vector<double> xe = {1, -2, 3, -4};
        std::vector<double> b(4, 0.0);
        for (int i = 0; i < 4; ++i)
            b[i] = d[i] * xe[i] + (i > 0 ? lo[i - 1] * xe[i - 1] : 0)
                 + (i < 3 ? up[i] * xe[i + 1] : 0);
        std::vector<double> x;
        auto rep = solveBlockTridiagonal(A, b, x);
        bool okm = rep.converged && x.size() == 4;
        for (int i = 0; i < 4 && okm; ++i) okm = near(x[i], xe[i], 1e-10);
        CHECK(okm, "block-Thomas m=1 == scalar Thomas");
    }

    // m = 2 and m = 3 against the dense assembly.
    for (int m : {2, 3})
    {
        const int n = 5;
        BlockTridiagonal A(n, m);
        auto key = [](int r, int c, int m) { return (r * 31 + c * 7 + m) % 5; };
        for (int i = 0; i < n; ++i)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c)
                {
                    double v = 0.4 * (key(i + r, c, m) - 2);
                    if (r == c) v += 6.0;             // strict diagonal dominance
                    A.D(i, r, c) = v;
                }
        for (int i = 0; i < n - 1; ++i)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c)
                {
                    A.L(i + 1, r, c) = 0.3 * (key(i + r + 1, c + 3, m) - 2);
                    A.U(i, r, c) = 0.3 * (key(i + c + 5, r + 1, m) - 2);
                }
        // full dense assembly of the same operator
        const int N = n * m;
        std::vector<std::vector<double>> Ad(N, std::vector<double>(N, 0.0));
        for (int i = 0; i < n; ++i)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c)
                {
                    Ad[i * m + r][i * m + c] = A.D(i, r, c);
                    if (i < n - 1)
                    {
                        Ad[i * m + r][(i + 1) * m + c] = A.U(i, r, c);
                        Ad[(i + 1) * m + r][i * m + c] = A.L(i + 1, r, c);
                    }
                }
        std::vector<double> xe(N);
        for (int k = 0; k < N; ++k) xe[k] = std::sin(0.7 * k) + 0.3 * k;
        std::vector<double> b(N, 0.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) b[i] += Ad[i][j] * xe[j];
        std::vector<double> xd; denseSolve(Ad, b, xd);
        std::vector<double> x;
        auto rep = solveBlockTridiagonal(A, b, x);
        double maxerr = 0.0;
        for (int k = 0; k < N; ++k) maxerr = std::max(maxerr, std::abs(x[k] - xe[k]));
        bool match = rep.converged && maxerr < 1e-8;
        // and it agrees with the dense solve too
        double maxerr2 = 0.0;
        for (int k = 0; k < N; ++k) maxerr2 = std::max(maxerr2, std::abs(x[k] - xd[k]));
        CHECK(match && maxerr2 < 1e-7,
              "block-Thomas m=" + std::to_string(m) + " == dense reference");
    }

    // a singular pivot block is reported, not silently wrong.
    {
        const int m = 2, n = 3;
        BlockTridiagonal A(n, m);
        for (int i = 0; i < n; ++i)
            for (int r = 0; r < m; ++r)
                for (int c = 0; c < m; ++c) A.D(i, r, c) = (r == c ? 1.0 : 0.0);
        for (int r = 0; r < m; ++r)
            for (int c = 0; c < m; ++c) A.D(1, r, c) = 0.0; // row-1 block singular
        std::vector<double> b(n * m, 1.0), x;
        auto rep = solveBlockTridiagonal(A, b, x);
        CHECK(!rep.converged, "block-Thomas refuses a singular pivot block");
    }

    if (failures)
    {
        std::cout << failures << " test(s) FAILED\n";
        return 1;
    }
    std::cout << "all kernel unit tests passed\n";
    return 0;
}
