// chflow-3d-boiling (5.607 BOILING): pool boiling / film condensation
// correlation point kernel: Rohsenow nucleate, Zuber CHF, Bromley film
// boiling and Nusselt vertical-plate condensation (P1-13 phase-change arm).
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
        std::cerr << "usage: chflow-3d-boiling <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("boiling"))
            cfFatal("boiling: needs a boiling{} declaration");
        const Dictionary& d = caseDict.getDict("boiling");
        const char* allowed[] = {"rhoL", "rhoV", "muL", "muV", "kL", "kV", "cpL", "cpV",
                                 "hfg", "sigma", "deltaT", "gravity", "Csf", "s", "L"};
        for (const auto& key : d.keys())
        {
            bool ok = false;
            for (const char* a : allowed)
                if (key == a) ok = true;
            if (!ok)
                cfFatal("boiling: unknown key '" + key + "'");
        }
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("boiling: needs ") + k);
            return d.getScalar(k);
        };
        const double rhoL = need("rhoL"), rhoV = need("rhoV");
        const double muL = need("muL"), muV = need("muV");
        const double kL = need("kL"), kV = need("kV");
        const double cpL = need("cpL"), cpV = need("cpV");
        const double hfg = need("hfg"), sigma = need("sigma");
        const double dT = need("deltaT"), g = need("gravity");
        const double Csf = d.has("Csf") ? d.getScalar("Csf") : 0.013;
        const double sExp = d.has("s") ? d.getScalar("s") : 1.0;
        const double L = d.has("L") ? d.getScalar("L") : 1.0;
        if (!(rhoL > 0) || !(rhoV > 0) || !(rhoL > rhoV) || !(muL > 0) || !(muV > 0)
            || !(kL > 0) || !(kV > 0) || !(cpL > 0) || !(cpV > 0) || !(hfg > 0)
            || !(sigma > 0) || !(dT > 0) || !(g > 0) || !(Csf > 0) || !(sExp > 0) || !(L > 0)
            || !std::isfinite(rhoL + rhoV + muL + muV + kL + kV + cpL + cpV + hfg + sigma
                              + dT + g + Csf + sExp + L))
            cfFatal("boiling: fluid properties/deltaT/gravity/Csf/s/L must be > 0 and rhoL > rhoV");

        const double PrL = muL * cpL / kL;
        const double PrV = muV * cpV / kV;
        const double dRho = rhoL - rhoV;
        // Rohsenow nucleate boiling.
        const double qNuc = muL * hfg * std::sqrt(g * dRho / sigma)
                             * std::pow(cpL * dT / (Csf * hfg * std::pow(PrL, sExp)), 3.0);
        const double hNuc = qNuc / dT;
        // Zuber critical heat flux.
        const double qCHF = 0.149 * hfg * std::sqrt(rhoV)
                            * std::pow(sigma * g * dRho, 0.25);
        // Bromley film boiling.
        const double hfgPrime = hfg + 0.4 * cpV * dT;
        const double hFilm = 0.62 * std::pow(kV * kV * kV * rhoV * dRho * g * hfgPrime
                                              / (muV * L * dT), 0.25);
        const double qFilm = hFilm * dT;
        // Nusselt laminar film condensation on a vertical plate.
        const double hCond = 0.943 * std::pow(kL * kL * kL * rhoL * dRho * g * hfg
                                              / (muL * dT * L), 0.25);
        const double qCond = hCond * dT;

        std::cout << "boiling: rhoL " << num(rhoL) << " rhoV " << num(rhoV) << " muL " << num(muL)
                  << " muV " << num(muV) << " kL " << num(kL) << " kV " << num(kV)
                  << " cpL " << num(cpL) << " cpV " << num(cpV) << " hfg " << num(hfg)
                  << " sigma " << num(sigma) << " deltaT " << num(dT) << " gravity " << num(g)
                  << " Csf " << num(Csf) << " s " << num(sExp) << " L " << num(L) << "\n";
        std::cout << "boiling: PrL " << num(PrL) << " PrV " << num(PrV)
                  << " dRho " << num(dRho) << " hfgPrime " << num(hfgPrime) << "\n";
        std::cout << "boiling: qNuc " << num(qNuc) << " hNuc " << num(hNuc)
                  << " qCHF " << num(qCHF) << " qFilm " << num(qFilm) << " hFilm " << num(hFilm)
                  << " qCond " << num(qCond) << " hCond " << num(hCond)
                  << " ratioCHF " << num(qNuc / qCHF) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "boiling fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
