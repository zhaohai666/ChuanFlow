// chflow-3d-pr-mix (5.608 PRMIX): Peng-Robinson mixture EOS point kernel.
// Components with standard alpha, quadratic mixing and binary kij;
// evaluates mixture a/b/da/dT, cubic Z root and fugacity coefficients.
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
constexpr double kR = 8.314462618;
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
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
    std::vector<double> pts{lo};
    for (double z : splits)
        if (z > lo && z < hi) pts.push_back(z);
    pts.push_back(hi);
    std::vector<double> roots;
    for (size_t i = 0; i + 1 < pts.size(); ++i)
    {
        double a = pts[i], b = pts[i + 1];
        double fa = f(a), fb = f(b);
        if (std::abs(fa) < 1e-14 * std::max(1.0, std::abs(a))) roots.push_back(a);
        if (fa * fb < 0.0)
        {
            for (int it = 0; it < 200; ++it)
            {
                const double mid = 0.5 * (a + b);
                const double fm = f(mid);
                if (fa * fm <= 0.0) b = mid;
                else { a = mid; fa = fm; }
            }
            roots.push_back(0.5 * (a + b));
        }
    }
    if (std::abs(f(hi)) < 1e-10) roots.push_back(hi);
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end(),
                            [](double x, double y) { return std::abs(x - y) < 1e-12; }),
                roots.end());
    return roots;
}
struct Comp { std::string name; double Tc, Pc, omega, x, ac, bi, ai, dai; };
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-pr-mix <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("prMix")) cfFatal("prMix: needs a prMix{} declaration");
        const Dictionary& d = caseDict.getDict("prMix");
        for (const auto& key : d.keys())
            if (key != "T" && key != "p" && key != "phase" && key != "components" && key != "kij")
                cfFatal("prMix: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("prMix: needs ") + k);
            return d.getScalar(k);
        };
        const double T = need("T"), p = need("p");
        std::string phase = "gas";
        if (d.has("phase")) phase = d.getWord("phase");
        if (phase != "gas" && phase != "liquid") cfFatal("prMix: phase must be gas or liquid");
        if (!(T > 0) || !(p > 0) || !std::isfinite(T + p))
            cfFatal("prMix: T and p must be finite > 0");
        if (!d.has("components") || d.getDict("components").size() == 0)
            cfFatal("prMix: needs non-empty components{}");
        const Dictionary& cd = d.getDict("components");
        std::vector<Comp> cs;
        for (const auto& name : cd.keys())
        {
            const Dictionary& c = cd.getDict(name);
            for (const auto& key : c.keys())
                if (key != "Tc" && key != "Pc" && key != "omega" && key != "x")
                    cfFatal("prMix: component '" + name + "' unknown key '" + key + "'");
            Comp cc;
            cc.name = name;
            for (const char* k : {"Tc", "Pc", "omega", "x"})
                if (!c.has(k)) cfFatal("prMix: component '" + name + "' needs " + k);
            cc.Tc = c.getScalar("Tc");
            cc.Pc = c.getScalar("Pc");
            cc.omega = c.getScalar("omega");
            cc.x = c.getScalar("x");
            if (!(cc.Tc > 0) || !(cc.Pc > 0) || !(cc.x >= 0) || !(cc.omega >= -1.0 && cc.omega <= 1.0)
                || !std::isfinite(cc.Tc + cc.Pc + cc.omega + cc.x))
                cfFatal("prMix: component '" + name + "' invalid Tc/Pc/omega/x");
            cs.push_back(cc);
        }
        const size_t n = cs.size();
        double sumx = 0.0;
        for (const auto& c : cs) sumx += c.x;
        if (std::abs(sumx - 1.0) > 1e-9) cfFatal("prMix: mole fractions must sum to 1");
        std::vector<double> kij(n * n, 0.0);
        if (d.has("kij"))
        {
            const std::vector<double> kv = d.getScalarList("kij");
            if (kv.size() != n * n) cfFatal("prMix: kij must be n x n");
            for (size_t i = 0; i < n * n; ++i)
                if (!std::isfinite(kv[i]) || std::abs(kv[i]) > 1.0)
                    cfFatal("prMix: kij must be finite in [-1,1]");
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                {
                    if (std::abs(kv[i * n + j] - kv[j * n + i]) > 1e-12)
                        cfFatal("prMix: kij must be symmetric");
                    if (i == j && std::abs(kv[i * n + j]) > 1e-12)
                        cfFatal("prMix: kij diagonal must be zero");
                }
            kij = kv;
        }
        for (auto& c : cs)
        {
            const double kappa = 0.37464 + 1.54226 * c.omega - 0.26992 * c.omega * c.omega;
            const double m = 1.0 + kappa * (1.0 - std::sqrt(T / c.Tc));
            c.ac = 0.45724 * kR * kR * c.Tc * c.Tc / c.Pc;
            c.bi = 0.07780 * kR * c.Tc / c.Pc;
            c.ai = c.ac * m * m;
            c.dai = c.ac * (-m * kappa / std::sqrt(T * c.Tc));
        }
        double am = 0.0, bm = 0.0, dam = 0.0;
        std::vector<double> aij(n * n), sij(n);
        auto aijAt = [&](size_t i, size_t j) {
            return (1.0 - kij[i * n + j]) * std::sqrt(cs[i].ai * cs[j].ai);
        };
        for (size_t i = 0; i < n; ++i)
        {
            for (size_t j = 0; j < n; ++j)
            {
                const double aijv = aijAt(i, j);
                aij[i * n + j] = aijv;
                am += cs[i].x * cs[j].x * aijv;
                const double aijp = (1.0 - kij[i * n + j])
                    * (cs[i].dai * cs[j].ai + cs[i].ai * cs[j].dai)
                    / (2.0 * std::sqrt(cs[i].ai * cs[j].ai));
                dam += cs[i].x * cs[j].x * aijp;
            }
            bm += cs[i].x * cs[i].bi;
        }
        if (!(am > 0) || !(bm > 0) || !std::isfinite(am + bm + dam))
            cfFatal("prMix: invalid mixture a/b; check components");
        for (size_t i = 0; i < n; ++i)
        {
            for (size_t j = 0; j < n; ++j) sij[i] += cs[j].x * aij[i * n + j];
        }
        const double A = am * p / (kR * kR * T * T);
        const double B = bm * p / (kR * T);
        const double c2 = -(1.0 - B);
        const double c1 = A - 3.0 * B * B - 2.0 * B;
        const double c0 = -(A * B - B * B - B * B * B);
        std::vector<double> pos;
        for (double z : cubicRoots(c2, c1, c0, B))
        {
            if (!std::isfinite(z) || z <= B) continue;
            pos.push_back(z);
        }
        if (pos.empty()) cfFatal("prMix: no physical positive Z root");
        std::sort(pos.begin(), pos.end());
        const double Z = (phase == "gas") ? pos.back() : pos.front();
        const double v = Z * kR * T / p;
        const double pCheck = kR * T / (v - bm) - am / (v * (v + bm) + bm * (v - bm));
        const double relPErr = (pCheck - p) / p;
        const double zResidual = Z * Z * Z + c2 * Z * Z + c1 * Z + c0;
        const double sq2 = std::sqrt(2.0);
        const double logTerm = std::log((Z + (1.0 + sq2) * B) / (Z + (1.0 - sq2) * B));
        const double Hres = kR * T * (Z - 1.0) + (T * dam - am) / (2.0 * sq2 * bm) * logTerm;
        const double Sres = kR * std::log(Z - B) + dam / (2.0 * sq2 * bm) * logTerm;
        std::vector<double> lnPhi(n);
        double lnPhiMix = 0.0;
        for (size_t i = 0; i < n; ++i)
        {
            const double ratio = 2.0 * sij[i] / am - cs[i].bi / bm;
            lnPhi[i] = cs[i].bi / bm * (Z - 1.0) - std::log(Z - B)
                       - A / (2.0 * sq2 * B) * ratio * logTerm;
            lnPhiMix += cs[i].x * lnPhi[i];
        }
        // Gibbs-Duhem consistency: sum x_i ln phi_i must equal ln phi_mix.
        const double lnPhiMixDirect = Z - 1.0 - std::log(Z - B) - A / (2.0 * sq2 * B) * logTerm;
        std::cout << "prMix: n " << n << " T " << num(T) << " p " << num(p)
                  << " phase " << phase << " R " << num(kR) << "\n";
        std::cout << "prMix: a " << num(am) << " b " << num(bm) << " dAdT " << num(dam)
                  << " A " << num(A) << " B " << num(B) << " Z " << num(Z) << " v " << num(v)
                  << " pCheck " << num(pCheck) << " relPError " << num(relPErr)
                  << " zResidual " << num(zResidual) << "\n";
        for (size_t i = 0; i < n; ++i)
            std::cout << "prMix component " << cs[i].name << " x " << num(cs[i].x)
                      << " aii " << num(cs[i].ai) << " bi " << num(cs[i].bi)
                      << " sumXaij " << num(sij[i]) << " lnPhii " << num(lnPhi[i]) << "\n";
        std::cout << "prMix: lnPhiMix " << num(lnPhiMix) << " lnPhiMixDirect "
                  << num(lnPhiMixDirect) << " Hres " << num(Hres) << " Sres " << num(Sres) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "prMix fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
