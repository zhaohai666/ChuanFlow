// chflow-3d-pr-eos (5.603 PREOS): Peng-Robinson real-gas EOS point kernel.
// Evaluates cubic Z root (gas/liquid), molar volume, pressure residual,
// departure enthalpy/entropy and fugacity coefficient (P1-17 PR arm).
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
constexpr double kR = 8.314462618;
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
// Real roots of f(z)=z^3+c2 z^2+c1 z+c0 above B, bracketed on the three
// monotone intervals defined by f'(z)=0 (robust at near-critical roots).
std::vector<double> cubicRoots(double c2, double c1, double c0, double B)
{
    auto f = [&](double z) { return ((z + c2) * z + c1) * z + c0; };
    std::vector<double> splits;
    const double discr = c2 * c2 - 3.0 * c1;
    if (discr > 0.0)
    {
        const double sd = std::sqrt(discr);
        splits.push_back((-c2 - sd) / 3.0);
        splits.push_back((-c2 + sd) / 3.0);
    }
    const double lo = B + 1e-13 * std::max(1.0, B);
    const double hi = std::max(10.0, 8.0 * B + 4.0);
    std::vector<double> pts;
    pts.push_back(lo);
    for (double z : splits)
        if (z > lo && z < hi)
            pts.push_back(z);
    pts.push_back(hi);
    std::vector<double> roots;
    for (size_t i = 0; i + 1 < pts.size(); ++i)
    {
        double a = pts[i], b = pts[i + 1];
        double fa = f(a), fb = f(b);
        if (std::abs(fa) < 1e-14 * std::max(1.0, std::abs(a)))
            roots.push_back(a);
        if (fa * fb < 0.0)
        {
            for (int it = 0; it < 200; ++it)
            {
                const double mid = 0.5 * (a + b);
                const double fm = f(mid);
                if (fa * fm <= 0.0)
                    b = mid;
                else
                {
                    a = mid;
                    fa = fm;
                }
            }
            roots.push_back(0.5 * (a + b));
        }
    }
    if (std::abs(f(hi)) < 1e-10)
        roots.push_back(hi);
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end(),
                            [](double x, double y) { return std::abs(x - y) < 1e-12; }),
                roots.end());
    return roots;
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-pr-eos <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("prEos"))
            cfFatal("prEos: needs a prEos{} declaration");
        const Dictionary& d = caseDict.getDict("prEos");
        for (const auto& key : d.keys())
            if (key != "Tc" && key != "Pc" && key != "omega" && key != "T" && key != "p" && key != "phase")
                cfFatal("prEos: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("prEos: needs ") + k);
            return d.getScalar(k);
        };
        const double Tc = need("Tc"), Pc = need("Pc"), omega = need("omega");
        const double T = need("T"), p = need("p");
        std::string phase = "gas";
        if (d.has("phase"))
            phase = d.getWord("phase");
        if (phase != "gas" && phase != "liquid")
            cfFatal("prEos: phase must be gas or liquid");
        if (!(Tc > 0) || !(Pc > 0) || !(T > 0) || !(p > 0) || !(omega >= -1.0 && omega <= 1.0)
            || !std::isfinite(Tc + Pc + T + p + omega))
            cfFatal("prEos: Tc/Pc/T/p must be > 0 and omega in [-1,1]");

        const double kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega;
        const double Tr = T / Tc;
        const double srTr = std::sqrt(Tr);
        const double m = 1.0 + kappa * (1.0 - srTr);
        const double ac = 0.45724 * kR * kR * Tc * Tc / Pc;
        const double b = 0.07780 * kR * Tc / Pc;
        const double a = ac * m * m;
        const double dAdT = ac * (-m * kappa / std::sqrt(T * Tc));
        const double A = a * p / (kR * kR * T * T);
        const double B = b * p / (kR * T);
        const double c2 = -(1.0 - B);
        const double c1 = A - 3.0 * B * B - 2.0 * B;
        const double c0 = -(A * B - B * B - B * B * B);
        std::vector<double> roots = cubicRoots(c2, c1, c0, B);
        std::vector<double> pos;
        for (double z : roots)
        {
            if (!std::isfinite(z) || z <= B)
                cfFatal("prEos: cubic root is not above B; invalid state");
            pos.push_back(z);
        }
        if (pos.empty())
            cfFatal("prEos: no physical positive Z root");
        std::sort(pos.begin(), pos.end());
        const double Z = (phase == "gas") ? pos.back() : pos.front();
        const double v = Z * kR * T / p;
        // Pressure from EOS at the selected root.
        const double pCheck = kR * T / (v - b) - a / (v * (v + b) + b * (v - b));
        const double relPErr = (pCheck - p) / p;
        const double tdb = T * dAdT - a;
        const double sq2 = std::sqrt(2.0);
        const double logTerm = std::log((Z + (1.0 + sq2) * B) / (Z + (1.0 - sq2) * B));
        const double Hres = kR * T * (Z - 1.0) + tdb / (2.0 * sq2 * b) * logTerm;
        const double Sres = kR * std::log(Z - B) + dAdT / (2.0 * sq2 * b) * logTerm;
        const double lnPhi = Z - 1.0 - std::log(Z - B)
                             - A / (2.0 * sq2 * B) * logTerm;
        const double zResidual = Z * Z * Z + c2 * Z * Z + c1 * Z + c0;

        std::cout << "prEos: Tc " << num(Tc) << " Pc " << num(Pc) << " omega " << num(omega)
                  << " T " << num(T) << " p " << num(p) << " phase " << phase << " R " << num(kR) << "\n";
        std::cout << "prEos: a " << num(a) << " b " << num(b) << " dAdT " << num(dAdT)
                  << " A " << num(A) << " B " << num(B) << " Z " << num(Z) << " v " << num(v)
                  << " pCheck " << num(pCheck) << " relPError " << num(relPErr)
                  << " zResidual " << num(zResidual) << "\n";
        std::cout << "prEos: Hres " << num(Hres) << " Sres " << num(Sres) << " lnPhi " << num(lnPhi) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "prEos fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
