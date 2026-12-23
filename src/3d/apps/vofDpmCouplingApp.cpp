// chflow-3d-vof-dpm (5.598 VOFDPM): 0D two-way momentum coupling between a
// VOF gas cell and one DPM droplet using Schiller-Naumann drag.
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
        std::cerr << "usage: chflow-3d-vof-dpm <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("vofDpm"))
            cfFatal("vofDpm: needs a vofDpm{} declaration");
        const Dictionary& d = caseDict.getDict("vofDpm");
        for (const auto& key : d.keys())
            if (key != "rhoG" && key != "muG" && key != "alphaG" && key != "volume"
                && key != "rhoP" && key != "radius" && key != "ug" && key != "up"
                && key != "dt" && key != "steps")
                cfFatal("vofDpm: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("vofDpm: needs ") + k);
            return d.getScalar(k);
        };
        const double rhoG = need("rhoG"), muG = need("muG"), alphaG = need("alphaG");
        const double V = need("volume"), rhoP = need("rhoP"), r = need("radius");
        const double ug0 = need("ug"), up0 = need("up"), dt = need("dt");
        const double stepsF = need("steps");
        if (!(rhoG > 0 && muG > 0 && alphaG > 0 && alphaG <= 1 && V > 0
              && rhoP > 0 && r > 0 && dt > 0)
            || !std::isfinite(rhoG + muG + alphaG + V + rhoP + r + ug0 + up0 + dt))
            cfFatal("vofDpm: rhoG/muG/alphaG/volume/rhoP/radius/dt must be > 0 and alphaG <= 1");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1 || stepsF > 1e8)
            cfFatal("vofDpm: steps must be a positive integer");
        const int steps = static_cast<int>(stepsF);

        const double mg = alphaG * rhoG * V;
        const double mp = 4.0 / 3.0 * kPi * r * r * r * rhoP;
        const double area = kPi * r * r;
        auto dragOnGas = [&](double ug, double up) {
            const double slip = ug - up;
            const double aslip = std::abs(slip);
            if (aslip < 1e-12)
                return 0.0;
            const double Re = 2.0 * r * rhoG * aslip / muG;
            const double Cd = Re <= 1000.0 ? 24.0 / Re * (1.0 + 0.15 * std::pow(Re, 0.687)) : 0.44;
            return 0.5 * Cd * rhoG * area * aslip * slip;
        };
        auto rhs = [&](double ug, double up, double& duG, double& duP) {
            const double F = dragOnGas(ug, up);
            duG = -F / mg;
            duP = F / mp;
        };
        double ug = ug0, up = up0;
        const double p0 = mg * ug0 + mp * up0;
        const double ke0 = 0.5 * mg * ug0 * ug0 + 0.5 * mp * up0 * up0;
        for (int n = 0; n < steps; ++n)
        {
            double a1, b1, a2, b2, a3, b3, a4, b4;
            rhs(ug, up, a1, b1);
            rhs(ug + 0.5 * dt * a1, up + 0.5 * dt * b1, a2, b2);
            rhs(ug + 0.5 * dt * a2, up + 0.5 * dt * b2, a3, b3);
            rhs(ug + dt * a3, up + dt * b3, a4, b4);
            ug += dt / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4);
            up += dt / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4);
        }
        const double tEnd = dt * steps;
        const double p1 = mg * ug + mp * up;
        const double ke1 = 0.5 * mg * ug * ug + 0.5 * mp * up * up;
        const double ueq = p0 / (mg + mp);
        std::cout << "vofDpm: gasMass " << num(mg) << " particleMass " << num(mp)
                  << " area " << num(area) << " uEq " << num(ueq) << "\n";
        std::cout << "vofDpm: ugFinal " << num(ug) << " upFinal " << num(up)
                  << " slipFinal " << num(ug - up) << " momentumInitial " << num(p0)
                  << " momentumFinal " << num(p1) << " momentumResidual " << num(p1 - p0) << "\n";
        std::cout << "vofDpm: tEnd " << num(tEnd) << " kineticInitial " << num(ke0)
                  << " kineticFinal " << num(ke1) << " kineticResidual " << num(ke1 - ke0) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "vofDpm fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
