// chflow-3d-added-mass6 (5.605 MASS6): full 6x6 rigid-body added-mass matrix
// of an ellipsoid via Lamb potential-flow integrals, rotated to the reference
// frame and coupled to rotation through an offset reference point (P1-16).
#include <algorithm>
#include <array>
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
// Lamb alpha_i integral over lambda in [0,inf), mapped lambda=s^2(e^u-1)
// with an exponential map; integrand decays like e^{-1.5u}, so Simpson is
// spectrally accurate on [0,30].
double lambAlpha(double a, double b, double c, int idx)
{
    const std::array<double, 3> ax{a, b, c};
    const double s2 = std::min({a, b, c}) * std::min({a, b, c});
    const int n = 4000;
    const double U = 30.0;
    const double h = U / n;
    auto f = [&](double u) {
        const double eu = std::exp(u);
        const double lam = s2 * (eu - 1.0);
        const double dl = s2 * eu;
        const double den = (ax[idx] * ax[idx] + lam)
                           * std::sqrt((a * a + lam) * (b * b + lam) * (c * c + lam));
        return dl / den;
    };
    double sum = f(0.0) + f(U);
    for (int i = 1; i < n; ++i)
        sum += (i % 2 ? 4.0 : 2.0) * f(i * h);
    return a * b * c * sum * h / 3.0;
}
// Symmetric 6x6 Jacobi eigenvalues.
std::array<double, 6> eigenSym6(std::array<std::array<double, 6>, 6> A)
{
    for (int sweep = 0; sweep < 100; ++sweep)
    {
        double off = 0.0;
        for (int p = 0; p < 6; ++p)
            for (int q = p + 1; q < 6; ++q)
                off += A[p][q] * A[p][q];
        if (off < 1e-30)
            break;
        for (int p = 0; p < 6; ++p)
        {
            for (int q = p + 1; q < 6; ++q)
            {
                if (std::abs(A[p][q]) < 1e-18)
                    continue;
                const double phi = 0.5 * std::atan2(2.0 * A[p][q], A[q][q] - A[p][p]);
                const double c = std::cos(phi), s = std::sin(phi);
                for (int k = 0; k < 6; ++k)
                {
                    const double akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 6; ++k)
                {
                    const double apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    std::array<double, 6> ev{};
    for (int i = 0; i < 6; ++i)
        ev[i] = A[i][i];
    std::sort(ev.begin(), ev.end());
    return ev;
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-added-mass6 <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("addedMass6"))
            cfFatal("addedMass6: needs an addedMass6{} declaration");
        const Dictionary& d = caseDict.getDict("addedMass6");
        for (const auto& key : d.keys())
            if (key != "rho" && key != "axes" && key != "offset" && key != "rotation")
                cfFatal("addedMass6: unknown key '" + key + "'");
        if (!d.has("rho") || !d.has("axes"))
            cfFatal("addedMass6: needs rho and axes (a b c)");
        const double rho = d.getScalar("rho");
        const std::vector<double> ax = d.getScalarList("axes");
        if (ax.size() != 3)
            cfFatal("addedMass6: axes must have exactly three components");
        const double a = ax[0], b = ax[1], c = ax[2];
        std::array<double, 3> off{0, 0, 0};
        if (d.has("offset"))
        {
            const std::vector<double> o = d.getScalarList("offset");
            if (o.size() != 3)
                cfFatal("addedMass6: offset must have exactly three components");
            off = {o[0], o[1], o[2]};
        }
        double ang = 0.0;
        std::array<double, 3> axis{0, 0, 1};
        if (d.has("rotation"))
        {
            const std::vector<double> r = d.getScalarList("rotation");
            if (r.size() != 4)
                cfFatal("addedMass6: rotation must be (axis_x axis_y axis_z angle)");
            axis = {r[0], r[1], r[2]};
            ang = r[3];
        }
        const double an = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
        if (!(an > 0) || !std::isfinite(an))
            cfFatal("addedMass6: rotation axis must be nonzero");
        if (!(rho > 0) || !(a > 0) || !(b > 0) || !(c > 0)
            || !std::isfinite(rho + a + b + c + off[0] + off[1] + off[2] + ang))
            cfFatal("addedMass6: rho and axes must be > 0 with finite inputs");
        axis = {axis[0] / an, axis[1] / an, axis[2] / an};

        const double volume = 4.0 / 3.0 * kPi * a * b * c;
        const double m0 = rho * volume;
        std::array<double, 3> k{};
        for (int i = 0; i < 3; ++i)
        {
            const double alpha = lambAlpha(a, b, c, i);
            if (!(alpha > 0 && alpha < 2.0))
                cfFatal("addedMass6: Lamb integral out of physical range (0,2)");
            k[i] = alpha / (2.0 - alpha);
        }
        const std::array<double, 3> mp{m0 * k[0], m0 * k[1], m0 * k[2]};

        // Rodrigues rotation matrix body -> reference frame.
        const double ca = std::cos(ang), sa = std::sin(ang);
        const double ux = axis[0], uy = axis[1], uz = axis[2];
        const double R[3][3] = {
            {ca + ux * ux * (1 - ca), ux * uy * (1 - ca) - uz * sa, ux * uz * (1 - ca) + uy * sa},
            {uy * ux * (1 - ca) + uz * sa, ca + uy * uy * (1 - ca), uy * uz * (1 - ca) - ux * sa},
            {uz * ux * (1 - ca) - uy * sa, uz * uy * (1 - ca) + ux * sa, ca + uz * uz * (1 - ca)}};
        double M[3][3] = {};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int p = 0; p < 3; ++p)
                    M[i][j] += R[i][p] * mp[p] * R[j][p];
        // Skew matrix S = [r]x.
        const double S[3][3] = {{0, -off[2], off[1]}, {off[2], 0, -off[0]}, {-off[1], off[0], 0}};
        auto matmul = [](const double A_[3][3], const double B_[3][3]) {
            std::array<std::array<double, 3>, 3> C{};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    for (int p = 0; p < 3; ++p)
                        C[i][j] += A_[i][p] * B_[p][j];
            return C;
        };
        auto MS = matmul(M, S);
        // B = -M S, B^T = S M, Crot = S^T M S = -S M S.
        std::array<std::array<double, 3>, 3> SM{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int p = 0; p < 3; ++p)
                    SM[i][j] += S[i][p] * M[p][j];
        std::array<std::array<double, 3>, 3> SMS{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int p = 0; p < 3; ++p)
                    SMS[i][j] += SM[i][p] * S[p][j];
        std::array<std::array<double, 6>, 6> A6{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                A6[i][j] = M[i][j];
                A6[i][j + 3] = -MS[i][j];
                A6[i + 3][j] = SM[i][j];
                A6[i + 3][j + 3] = -SMS[i][j];
            }
        double symErr = 0.0, normA = 0.0, couplingNorm = 0.0, rotNorm = 0.0;
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
            {
                symErr = std::max(symErr, std::abs(A6[i][j] - A6[j][i]));
                normA += A6[i][j] * A6[i][j];
                if ((i < 3) != (j < 3))
                    couplingNorm += A6[i][j] * A6[i][j];
                if (i >= 3 && j >= 3)
                    rotNorm += A6[i][j] * A6[i][j];
            }
        const std::array<double, 6> ev = eigenSym6(A6);
        double trace = 0.0;
        for (int i = 0; i < 6; ++i)
            trace += A6[i][i];

        std::cout << "addedMass6: rho " << num(rho) << " axes (" << num(a) << " " << num(b)
                  << " " << num(c) << ") offset (" << num(off[0]) << " " << num(off[1]) << " "
                  << num(off[2]) << ") rotation (" << num(axis[0]) << " " << num(axis[1]) << " "
                  << num(axis[2]) << " " << num(ang) << ")\n";
        std::cout << "addedMass6: volume " << num(volume) << " m0 " << num(m0) << " k "
                  << num(k[0]) << " " << num(k[1]) << " " << num(k[2]) << " mPrincipal "
                  << num(mp[0]) << " " << num(mp[1]) << " " << num(mp[2]) << "\n";
        std::cout << "addedMass6: matrix";
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                std::cout << " " << num(A6[i][j]);
        std::cout << "\n";
        std::cout << "addedMass6: symmetryError " << num(symErr) << " minEigenvalue " << num(ev[0])
                  << " maxEigenvalue " << num(ev[5]) << " trace " << num(trace)
                  << " matrixNorm " << num(std::sqrt(normA)) << " couplingNorm " << num(std::sqrt(couplingNorm))
                  << " rotationalNorm " << num(std::sqrt(rotNorm)) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "addedMass6 fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
