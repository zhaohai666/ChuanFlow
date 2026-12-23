// chflow-3d-sparse-direct (5.592 SPARSEDIRECT): native sparse LU with partial
// pivoting verified on a 2D Poisson manufactured solution (P1-15).
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/common/Matrix.h"
#include "cf/common/SparseDirect.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
const double PI = 3.14159265358979323846;
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-sparse-direct <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("sparseDirect"))
            cfFatal("sparseDirectApp: needs a sparseDirect{} declaration");
        const Dictionary& d = caseDict.getDict("sparseDirect");
        for (const auto& key : d.keys())
            if (key != "nx" && key != "ny" && key != "singularRow" && key != "pivotTest")
                cfFatal("sparseDirect: unknown key '" + key + "'");
        if (!d.has("nx") || !d.has("ny"))
            cfFatal("sparseDirect: needs nx and ny");
        const double nxf = d.getScalar("nx"), nyf = d.getScalar("ny");
        if (!std::isfinite(nxf) || nxf != std::floor(nxf) || nxf < 2 || nxf > 200)
            cfFatal("sparseDirect: nx must be an integer in [2,200]");
        if (!std::isfinite(nyf) || nyf != std::floor(nyf) || nyf < 2 || nyf > 200)
            cfFatal("sparseDirect: ny must be an integer in [2,200]");
        const int nx = static_cast<int>(nxf), ny = static_cast<int>(nyf);
        const int singularRow = d.has("singularRow") ? d.getInt("singularRow") : -1;
        if (d.has("singularRow") && (singularRow < 0 || singularRow >= nx * ny))
            cfFatal("sparseDirect: singularRow out of range");

        const int n = nx * ny;
        const double dx = 1.0 / (nx - 1), dy = 1.0 / (ny - 1);
        auto idx = [&](int i, int j) { return j * nx + i; };
        auto exact = [&](int i, int j) {
            return std::sin(PI * i * dx) * std::sin(PI * j * dy);
        };
        SparseMatrix::Builder b(n);
        std::vector<double> rhs(static_cast<std::size_t>(n), 0.0);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                const int r = idx(i, j);
                if (i == 0 || i == nx - 1 || j == 0 || j == ny - 1)
                {
                    b.add(r, r, 1.0);
                    rhs[static_cast<std::size_t>(r)] = exact(i, j);
                }
                else
                {
                    b.add(r, r, 4.0);
                    b.add(r, idx(i - 1, j), -1.0);
                    b.add(r, idx(i + 1, j), -1.0);
                    b.add(r, idx(i, j - 1), -1.0);
                    b.add(r, idx(i, j + 1), -1.0);
                    rhs[static_cast<std::size_t>(r)] =
                        dx * dy * 2.0 * PI * PI * exact(i, j);
                }
            }
        if (singularRow >= 0)
        {
            SparseMatrix::Builder b2(n);
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                {
                    const int r = idx(i, j);
                    if (r == singularRow) continue; // zero row -> singular
                    if (i == 0 || i == nx - 1 || j == 0 || j == ny - 1)
                        b2.add(r, r, 1.0);
                    else
                    {
                        b2.add(r, r, 4.0);
                        b2.add(r, idx(i - 1, j), -1.0);
                        b2.add(r, idx(i + 1, j), -1.0);
                        b2.add(r, idx(i, j - 1), -1.0);
                        b2.add(r, idx(i, j + 1), -1.0);
                    }
                }
            const SparseMatrix As = b2.finish();
            SparseDirectSolver s;
            s.factorize(As);
            if (s.report().singular)
                cfFatal("sparseDirect: matrix is singular (zero pivot)");
        }
        if (d.has("pivotTest") && d.getBool("pivotTest"))
        {
            // Non-symmetric 3x3 system whose first column has a zero diagonal
            // entry, forcing at least one row swap in partial pivoting.
            SparseMatrix::Builder pb(3);
            pb.add(0, 1, 1.0); pb.add(0, 2, 2.0);
            pb.add(1, 0, 1.0); pb.add(1, 2, 3.0);
            pb.add(2, 0, 4.0); pb.add(2, 1, 5.0); pb.add(2, 2, 6.0);
            const SparseMatrix PA = pb.finish();
            SparseDirectSolver ps;
            ps.factorize(PA);
            if (ps.report().singular) cfFatal("sparseDirect: pivot test singular");
            std::vector<double> px;
            if (!ps.solve({1.0, 2.0, 3.0}, px))
                cfFatal("sparseDirect: pivot test solve failed");
            std::vector<double> pr(3, 0.0);
            PA.product(px, pr);
            double pres = 0;
            const double pbv[3] = {1.0, 2.0, 3.0};
            for (int k = 0; k < 3; ++k)
                pres = std::max(pres, std::abs(pr[static_cast<std::size_t>(k)] - pbv[k]));
            log::info("sparseDirect: pivotTest swaps ", ps.report().pivotSwaps,
                      " residual ", num(pres), " x (", num(px[0]), " ", num(px[1]),
                      " ", num(px[2]), ")");
        }
        const SparseMatrix A = b.finish();
        SparseDirectSolver solver;
        solver.factorize(A);
        if (solver.report().singular)
            cfFatal("sparseDirect: matrix is singular (zero pivot)");
        std::vector<double> x;
        if (!solver.solve(rhs, x))
            cfFatal("sparseDirect: solve failed");
        std::vector<double> r(n, 0.0);
        A.product(x, r);
        double res = 0, errMax = 0, errL2 = 0, bnorm = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                const int k = idx(i, j);
                res = std::max(res, std::abs(r[static_cast<std::size_t>(k)]
                                            - rhs[static_cast<std::size_t>(k)]));
                const double e = x[static_cast<std::size_t>(k)] - exact(i, j);
                errMax = std::max(errMax, std::abs(e));
                errL2 += e * e * dx * dy;
                bnorm = std::max(bnorm, std::abs(rhs[static_cast<std::size_t>(k)]));
            }
        const auto& rep = solver.report();
        log::info("sparseDirect: n ", rep.n, " nx ", nx, " ny ", ny, " nnzA ",
                  rep.nnzA, " nnzLU ", rep.nnzLU, " lower ", rep.lowerEntries,
                  " upper ", rep.upperEntries, " fillRatio ", num(rep.fillRatio),
                  " pivotSwaps ", rep.pivotSwaps, " minPivot ",
                  num(rep.minPivotAbs), " singular ", rep.singular ? 1 : 0);
        log::info("sparseDirect: residual ", num(res), " residualRel ",
                  num(res / std::max(bnorm, 1e-300)), " maxError ", num(errMax),
                  " l2Error ", num(std::sqrt(errL2)));
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "sparseDirect failed: " << e.what() << "\n";
        return 1;
    }
}
