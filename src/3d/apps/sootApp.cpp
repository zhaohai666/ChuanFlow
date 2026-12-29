// chflow-3d-soot (5.700): acetylene-based two-equation soot point kernel.
// All kinetic constants are declared in soot{}; see SootKernel.h for the law.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/SootKernel.h"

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
        std::cerr << "usage: chflow-3d-soot <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("soot"))
            cfFatal("soot: needs a soot{} declaration");
        const Dictionary& d = caseDict.getDict("soot");
        for (const auto& key : d.keys())
            if (key != "T" && key != "p" && key != "XC2H2" && key != "XO2"
                && key != "rhoSoot" && key != "dPrimary" && key != "A_nuc"
                && key != "E_nuc" && key != "A_sg" && key != "E_sg"
                && key != "A_ox" && key != "E_ox" && key != "initialMassConc"
                && key != "initialNumber" && key != "dt" && key != "steps")
                cfFatal("soot: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("soot: needs ") + k);
            return d.getScalar(k);
        };
        const double T = need("T"), p = need("p");
        const double XC2H2 = need("XC2H2"), XO2 = need("XO2");
        soot::SootKinetics k;
        k.rhoSoot = d.getScalarOr("rhoSoot", k.rhoSoot);
        k.dPrimary = d.getScalarOr("dPrimary", k.dPrimary);
        k.A_nuc = need("A_nuc"); k.E_nuc = need("E_nuc");
        k.A_sg = need("A_sg");   k.E_sg = need("E_sg");
        k.A_ox = need("A_ox");   k.E_ox = need("E_ox");
        const double dt = need("dt");
        const double stepsF = need("steps");
        soot::SootState s;
        s.massConc = d.getScalarOr("initialMassConc", 0.0);
        s.number = d.getScalarOr("initialNumber", 0.0);
        if (!(T > 0) || !(p > 0) || !(k.rhoSoot > 0) || !(k.dPrimary > 0)
            || !(dt > 0) || XC2H2 < 0 || XO2 < 0 || k.A_nuc < 0 || k.A_sg < 0
            || k.A_ox < 0 || s.massConc < 0 || s.number < 0
            || !std::isfinite(T + p + XC2H2 + XO2 + k.rhoSoot + k.dPrimary
                              + k.A_nuc + k.E_nuc + k.A_sg + k.E_sg + k.A_ox
                              + k.E_ox + s.massConc + s.number + dt))
            cfFatal("soot: T/p/rhoSoot/dPrimary/dt must be > 0; mole fractions,"
                    " pre-exponentials and initial state must be finite and >= 0");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF)
            || stepsF < 1 || stepsF > 1e8)
            cfFatal("soot: steps must be a positive integer");

        const soot::SootDiagnostics d0 =
            soot::diagnose(T, p, XC2H2, XO2, s.massConc, s.number, k);
        const double m0 = k.rhoSoot * soot::kPi * k.dPrimary * k.dPrimary
                        * k.dPrimary / 6.0;
        const soot::SootState fin =
            soot::integrate(T, p, XC2H2, XO2, s, k, dt, static_cast<int>(stepsF));
        const soot::SootDiagnostics df =
            soot::diagnose(T, p, XC2H2, XO2, fin.massConc, fin.number, k);
        const double tEnd = dt * stepsF;
        const double massYield = fin.massConc / k.rhoSoot;
        std::cout << "soot: T " << num(T) << " p " << num(p) << " XC2H2 "
                  << num(XC2H2) << " XO2 " << num(XO2) << " rhoSoot "
                  << num(k.rhoSoot) << " dPrimary " << num(k.dPrimary) << "\n";
        std::cout << "soot: cC2H2 " << num(df.cC2H2) << " cO2 " << num(df.cO2)
                  << " kNuc " << num(d0.kExpNuc) << " kSg " << num(d0.kExpSg)
                  << " kOx " << num(d0.kExpOx) << " mPrimary " << num(m0) << "\n";
        std::cout << "soot: initialMassConc " << num(s.massConc) << " initialNumber "
                  << num(s.number) << " initialArea " << num(d0.area)
                  << " initialDp " << num(d0.dp) << "\n";
        std::cout << "soot: tEnd " << num(tEnd) << " steps " << num(stepsF)
                  << " massConc " << num(fin.massConc) << " number "
                  << num(fin.number) << " volumeFraction " << num(df.fv)
                  << " meanDiameter " << num(df.dp) << " surfaceArea "
                  << num(df.area) << " massYield " << num(massYield) << "\n";
        std::cout << "soot: wNucFinal " << num(df.wNuc) << " wSgFinal "
                  << num(df.wSg) << " wOxFinal " << num(df.wOx) << " netRate "
                  << num(df.wNuc + df.wSg - df.wOx) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "soot fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
