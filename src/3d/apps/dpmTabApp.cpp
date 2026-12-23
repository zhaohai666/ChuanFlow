// chflow-3d-dpm-tab (5.596 DPMTAB): TAB droplet deformation/breakup model
// y'' + 5 mu/(rho r^2) y' + 8 sigma/(rho r^3) y = 2 rho_g U^2/(3 rho r^2),
// y(0)=y'(0)=0, breakup when y reaches the critical threshold (P1-11 DPM).
#include <algorithm>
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
        std::cerr << "usage: chflow-3d-dpm-tab <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("tab"))
            cfFatal("dpmTab: needs a tab{} declaration");
        const Dictionary& d = caseDict.getDict("tab");
        for (const auto& key : d.keys())
            if (key != "radius" && key != "rhoL" && key != "rhoG" && key != "muL"
                && key != "sigma" && key != "vRel" && key != "dt" && key != "steps"
                && key != "yCrit")
                cfFatal("tab: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("tab: needs ") + k);
            return d.getScalar(k);
        };
        const double R = need("radius"), rhoL = need("rhoL"), rhoG = need("rhoG");
        const double muL = need("muL"), sigma = need("sigma"), vRel = need("vRel");
        const double dt = need("dt"), stepsF = need("steps");
        const double yCrit = d.has("yCrit") ? d.getScalar("yCrit") : 0.5;
        if (!(R > 0) || !(rhoL > 0) || !(rhoG > 0) || !(muL >= 0) || !(sigma > 0)
            || !(vRel > 0) || !(dt > 0) || !std::isfinite(R + rhoL + rhoG + muL + sigma + vRel + dt))
            cfFatal("tab: radius/rhoL/rhoG/sigma/vRel/dt must be > 0 and muL >= 0");
        if (stepsF != std::floor(stepsF) || stepsF < 1 || stepsF > 1e8)
            cfFatal("tab: steps must be a positive integer");
        if (!(yCrit > 0 && yCrit <= 1.0))
            cfFatal("tab: yCrit must be in (0,1]");
        const int steps = static_cast<int>(stepsF);

        const double A = 5.0 * muL / (rhoL * R * R);
        const double B = 8.0 * sigma / (rhoL * R * R * R);
        const double C = 2.0 * rhoG * vRel * vRel / (3.0 * rhoL * R * R);
        auto accel = [&](double y, double yd) { return C - A * yd - B * y; };
        double y = 0.0, yd = 0.0;
        double yMax = 0.0, tBreak = -1.0;
        for (int s = 0; s < steps && tBreak < 0.0; ++s)
        {
            const double k1y = yd, k1v = accel(y, yd);
            const double k2y = yd + 0.5 * dt * k1v, k2v = accel(y + 0.5 * dt * k1y, yd + 0.5 * dt * k1v);
            const double k3y = yd + 0.5 * dt * k2v, k3v = accel(y + 0.5 * dt * k2y, yd + 0.5 * dt * k2v);
            const double k4y = yd + dt * k3v, k4v = accel(y + dt * k3y, yd + dt * k3v);
            y += dt / 6.0 * (k1y + 2 * k2y + 2 * k3y + k4y);
            yd += dt / 6.0 * (k1v + 2 * k2v + 2 * k3v + k4v);
            yMax = std::max(yMax, y);
            if (y >= yCrit)
                tBreak = (s + 1) * dt;
        }
        const double We = rhoG * vRel * vRel * 2.0 * R / sigma;
        const double tEnd = steps * dt;
        std::cout << "dpmTab: radius " << num(R) << " rhoL " << num(rhoL) << " rhoG " << num(rhoG)
                  << " muL " << num(muL) << " sigma " << num(sigma) << " vRel " << num(vRel)
                  << " yCrit " << num(yCrit) << "\n";
        std::cout << "dpmTab: A " << num(A) << " B " << num(B) << " C " << num(C)
                  << " We " << num(We) << " ySteady " << num(C / B) << "\n";
        std::cout << "dpmTab: yMax " << num(yMax) << " yFinal " << num(y)
                  << " breakup " << (tBreak >= 0.0 ? "true" : "false")
                  << " breakupTime " << num(tBreak) << " tEnd " << num(tEnd) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "dpmTab fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
