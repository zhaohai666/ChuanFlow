// chflow-3d-well-index (5.609 WELLINDEX): Peaceman well-block/index point kernel.
// Centered vertical well in an anisotropic rectangular block (SI units).
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"

using namespace cf;
namespace
{
constexpr double kPi = 3.14159265358979323846;
std::string num(double v) { std::ostringstream os; os << std::setprecision(12) << v; return os.str(); }
}
int main(int argc, char** argv)
{
    if (argc < 2) { std::cerr << "usage: chflow-3d-well-index <case.dict>\n"; return 2; }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("wellIndex")) cfFatal("wellIndex: needs a wellIndex{} declaration");
        const Dictionary& d = caseDict.getDict("wellIndex");
        for (const auto& k : d.keys())
            if (k != "kx" && k != "ky" && k != "dz" && k != "dx" && k != "dy" && k != "rw" && k != "skin")
                cfFatal("wellIndex: unknown key '" + k + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("wellIndex: needs ") + k);
            return d.getScalar(k);
        };
        const double kx = need("kx"), ky = need("ky"), dx = need("dx"), dy = need("dy");
        const double dz = need("dz"), rw = need("rw");
        const double skin = d.has("skin") ? d.getScalar("skin") : 0.0;
        if (!(kx > 0) || !(ky > 0) || !(dx > 0) || !(dy > 0) || !(dz > 0) || !(rw > 0)
            || !(skin >= -2.0) || !std::isfinite(kx + ky + dx + dy + dz + rw + skin))
            cfFatal("wellIndex: k/dx/dy/dz/rw must be finite > 0 and skin >= -2");
        const double ax = std::sqrt(ky / kx);
        const double ay = std::sqrt(kx / ky);
        const double r0 = 0.28 * std::sqrt(ax * dx * dx + ay * dy * dy)
                          / (std::pow(ky / kx, 0.25) + std::pow(kx / ky, 0.25));
        if (!(r0 > 0)) cfFatal("wellIndex: invalid equivalent radius");
        if (!(r0 > rw)) cfFatal("wellIndex: equivalent radius r0 must exceed rw");
        const double denom = std::log(r0 / rw) + skin;
        if (!(denom > 0)) cfFatal("wellIndex: log(r0/rw)+skin must be > 0");
        const double kEff = std::sqrt(kx * ky);
        const double WI = 2.0 * kPi * kEff * dz / denom;
        const double kh = kEff * dz;
        std::cout << "wellIndex: kx " << num(kx) << " ky " << num(ky) << " dx " << num(dx)
                  << " dy " << num(dy) << " dz " << num(dz) << " rw " << num(rw)
                  << " skin " << num(skin) << "\n";
        std::cout << "wellIndex: r0 " << num(r0) << " r0OverDx " << num(r0 / dx)
                  << " kEff " << num(kEff) << " kh " << num(kh) << " denom " << num(denom)
                  << " WI " << num(WI) << " WIperKh " << num(WI / kh) << "\n";
    }
    catch (const std::exception& e) { std::cerr << "wellIndex fatal: " << e.what() << "\n"; return 1; }
    return 0;
}
