// chflow-3d-mesh-deform (5.600 MESHDEFORM): structured 2D mesh deformation by
// weighted Jacobi Laplace smoothing of interior displacements, with quad quality.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"

using namespace cf;

namespace
{
constexpr double kPi = 3.14159265358979323846;
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-mesh-deform <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("meshDeform"))
            cfFatal("meshDeform: needs a meshDeform{} declaration");
        const Dictionary& d = caseDict.getDict("meshDeform");
        for (const auto& key : d.keys())
            if (key != "nx" && key != "ny" && key != "lx" && key != "ly"
                && key != "mode" && key != "amplitude" && key != "iterations" && key != "omega")
                cfFatal("meshDeform: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("meshDeform: needs ") + k);
            return d.getScalar(k);
        };
        if (!d.has("mode")) cfFatal("meshDeform: needs mode");
        const std::string mode = d.getWord("mode");
        if (mode != "translate" && mode != "shear" && mode != "bump")
            cfFatal("meshDeform: mode must be translate, shear or bump");
        const double nxf = need("nx"), nyf = need("ny");
        if (!std::isfinite(nxf) || nxf != std::floor(nxf) || nxf < 2 || nxf > 200)
            cfFatal("meshDeform: nx must be an integer in [2,200]");
        if (!std::isfinite(nyf) || nyf != std::floor(nyf) || nyf < 2 || nyf > 200)
            cfFatal("meshDeform: ny must be an integer in [2,200]");
        const int nx = static_cast<int>(nxf), ny = static_cast<int>(nyf);
        const double lx = need("lx"), ly = need("ly"), amp = need("amplitude");
        const double itersF = need("iterations"), omega = need("omega");
        if (!(lx > 0) || !(ly > 0) || !std::isfinite(amp) || !std::isfinite(lx + ly + amp))
            cfFatal("meshDeform: lx and ly must be > 0 and finite");
        if (!std::isfinite(itersF) || itersF != std::floor(itersF) || itersF < 0 || itersF > 1e6)
            cfFatal("meshDeform: iterations must be an integer in [0,1e6]");
        if (!(omega > 0 && omega <= 1))
            cfFatal("meshDeform: omega must be in (0,1]");
        const int iters = static_cast<int>(itersF);

        const int npx = nx + 1, npy = ny + 1;
        std::vector<double> ux(npx * npy, 0.0), uy(npx * npy, 0.0);
        auto idx = [npx](int i, int j) { return j * npx + i; };
        const double dx = lx / nx, dy = ly / ny;
        for (int j = 0; j < npy; ++j)
            for (int i = 0; i < npx; ++i)
            {
                const bool boundary = (i == 0 || i == nx || j == 0 || j == ny);
                if (!boundary)
                    continue;
                const double x = i * dx;
                if (mode == "translate")
                    ux[idx(i, j)] = amp;
                else if (mode == "shear")
                    uy[idx(i, j)] = amp * x / lx;
                else if (j == ny)
                    uy[idx(i, j)] = amp * std::sin(kPi * x / lx);
            }

        std::vector<double> uxNew = ux, uyNew = uy;
        for (int it = 0; it < iters; ++it)
        {
            for (int j = 1; j < ny; ++j)
                for (int i = 1; i < nx; ++i)
                {
                    const int c = idx(i, j);
                    const double ax = 0.25 * (ux[idx(i - 1, j)] + ux[idx(i + 1, j)]
                                            + ux[idx(i, j - 1)] + ux[idx(i, j + 1)]);
                    const double ay = 0.25 * (uy[idx(i - 1, j)] + uy[idx(i + 1, j)]
                                            + uy[idx(i, j - 1)] + uy[idx(i, j + 1)]);
                    uxNew[c] = (1.0 - omega) * ux[c] + omega * ax;
                    uyNew[c] = (1.0 - omega) * uy[c] + omega * ay;
                }
            ux.swap(uxNew);
            uy.swap(uyNew);
        }

        double maxResidual = 0.0, maxDisp = 0.0, meanDisp = 0.0;
        int interior = 0;
        for (int j = 1; j < ny; ++j)
            for (int i = 1; i < nx; ++i)
            {
                const int c = idx(i, j);
                const double ax = 0.25 * (ux[idx(i - 1, j)] + ux[idx(i + 1, j)]
                                        + ux[idx(i, j - 1)] + ux[idx(i, j + 1)]);
                const double ay = 0.25 * (uy[idx(i - 1, j)] + uy[idx(i + 1, j)]
                                        + uy[idx(i, j - 1)] + uy[idx(i, j + 1)]);
                maxResidual = std::max(maxResidual, std::max(std::abs(ax - ux[c]), std::abs(ay - uy[c])));
                const double disp = std::hypot(ux[c], uy[c]);
                maxDisp = std::max(maxDisp, disp);
                meanDisp += disp;
                ++interior;
            }
        meanDisp /= std::max(interior, 1);

        double minAngleSin = 1e300, minArea = 1e300, totalArea = 0.0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                const int c0 = idx(i, j), c1 = idx(i + 1, j), c2 = idx(i + 1, j + 1), c3 = idx(i, j + 1);
                const double x[4] = {i * dx + ux[c0], (i + 1) * dx + ux[c1],
                                     (i + 1) * dx + ux[c2], i * dx + ux[c3]};
                const double y[4] = {j * dy + uy[c0], j * dy + uy[c1],
                                     (j + 1) * dy + uy[c2], (j + 1) * dy + uy[c3]};
                double area = 0.0;
                for (int k = 0; k < 4; ++k)
                {
                    const int k1 = (k + 1) % 4;
                    area += x[k] * y[k1] - x[k1] * y[k];
                    const double ex1 = x[k1] - x[k], ey1 = y[k1] - y[k];
                    const double ex0 = x[(k + 3) % 4] - x[k], ey0 = y[(k + 3) % 4] - y[k];
                    const double l1 = std::hypot(ex1, ey1), l0 = std::hypot(ex0, ey0);
                    if (l1 > 0 && l0 > 0)
                        minAngleSin = std::min(minAngleSin, (ex1 * ey0 - ey1 * ex0) / (l1 * l0));
                }
                area *= 0.5;
                minArea = std::min(minArea, area);
                totalArea += area;
            }

        // Area enclosed by the piecewise-linear boundary polygon.
        double exactArea = lx * ly;
        if (mode == "bump")
        {
            const double dxb = lx / nx;
            double integral = 0.0;
            for (int i = 0; i < nx; ++i)
            {
                const double y0 = std::sin(kPi * (i * dxb) / lx);
                const double y1 = std::sin(kPi * ((i + 1) * dxb) / lx);
                integral += 0.5 * (y0 + y1) * dxb;
            }
            exactArea += amp * integral;
        }
        const int mid = idx(nx / 2, ny / 2);
        std::cout << "meshDeform: nx " << nx << " ny " << ny << " mode " << mode
                  << " lx " << num(lx) << " ly " << num(ly) << " amplitude " << num(amp)
                  << " iterations " << iters << " omega " << num(omega) << "\n";
        std::cout << "meshDeform: maxDisp " << num(maxDisp) << " meanDisp " << num(meanDisp)
                  << " centerX " << num(ux[mid]) << " centerY " << num(uy[mid])
                  << " maxResidual " << num(maxResidual) << "\n";
        std::cout << "meshDeform: minScaledJacobian " << num(minAngleSin) << " minCellArea " << num(minArea)
                  << " totalArea " << num(totalArea) << " exactArea " << num(exactArea)
                  << " areaError " << num(totalArea - exactArea) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "meshDeform fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
