// chflow-3d-geometric-multigrid (5.593 GEOMG): V-cycle geometric multigrid
// verified on the 2D Poisson manufactured solution (P1-15).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/GeometricMultigrid.h"
#include "cf/common/Log.h"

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
bool powerOfTwoPlusOne(int m)
{
    const int n = m + 1;
    return n > 0 && (n & (n - 1)) == 0;
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-geometric-multigrid <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("geometricMultigrid"))
            cfFatal("geometricMultigridApp: needs a geometricMultigrid{} declaration");
        const Dictionary& d = caseDict.getDict("geometricMultigrid");
        for (const auto& key : d.keys())
            if (key != "m" && key != "tolerance" && key != "maxIter")
                cfFatal("geometricMultigrid: unknown key '" + key + "'");
        if (!d.has("m")) cfFatal("geometricMultigrid: needs m");
        const double mf = d.getScalar("m");
        if (!std::isfinite(mf) || mf != std::floor(mf) || mf < 7 || mf > 511
            || !powerOfTwoPlusOne(static_cast<int>(mf)))
            cfFatal("geometricMultigrid: m must be 2^k-1 in [7,511]");
        const int m = static_cast<int>(mf);
        const double tol = d.has("tolerance") ? d.getScalar("tolerance") : 1e-8;
        if (!(tol > 0) || !std::isfinite(tol))
            cfFatal("geometricMultigrid: tolerance must be positive");
        const double maxIterF = d.has("maxIter") ? d.getScalar("maxIter") : 100;
        if (!std::isfinite(maxIterF) || maxIterF != std::floor(maxIterF)
            || maxIterF < 1 || maxIterF > 10000)
            cfFatal("geometricMultigrid: maxIter must be a positive integer");
        const int maxIter = static_cast<int>(maxIterF);

        const double h = 1.0 / (m + 1);
        std::vector<double> rhs(static_cast<std::size_t>(m * m), 0.0);
        std::vector<double> exact(static_cast<std::size_t>(m * m), 0.0);
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i)
            {
                const double x = (i + 1) * h, y = (j + 1) * h;
                const double ue = std::sin(PI * x) * std::sin(PI * y);
                exact[static_cast<std::size_t>(j * m + i)] = ue;
                rhs[static_cast<std::size_t>(j * m + i)] =
                    h * h * 2.0 * PI * PI * ue;
            }
        std::vector<double> u;
        GeometricMultigrid gmg;
        const auto rep = gmg.solve(m, rhs, u, tol, maxIter);
        double emax = 0, el2 = 0;
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i)
            {
                const std::size_t k = static_cast<std::size_t>(j * m + i);
                const double e = u[k] - exact[k];
                emax = std::max(emax, std::abs(e));
                el2 += e * e * h * h;
            }
        log::info("geometricMultigrid: m ", rep.m, " h ", num(h), " levels ",
                  rep.levels, " iterations ", rep.iterations, " initialResidual ",
                  num(rep.initialResidual), " finalResidual ", num(rep.finalResidual),
                  " lastReduction ", num(rep.lastReduction), " converged ",
                  rep.converged ? 1 : 0);
        log::info("geometricMultigrid: maxError ", num(emax), " l2Error ",
                  num(std::sqrt(el2)));
        if (!rep.converged)
            cfFatal("geometricMultigrid: did not converge");
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "geometricMultigrid failed: " << e.what() << "\n";
        return 1;
    }
}
