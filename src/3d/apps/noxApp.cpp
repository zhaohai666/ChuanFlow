// chflow-3d-nox (5.599 NOX): quasi-steady extended Zeldovich thermal-NO point kernel.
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
        std::cerr << "usage: chflow-3d-nox <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("nox"))
            cfFatal("nox: needs a nox{} declaration");
        const Dictionary& d = caseDict.getDict("nox");
        for (const auto& key : d.keys())
            if (key != "T" && key != "O" && key != "OH" && key != "O2" && key != "N2"
                && key != "NO0" && key != "dt" && key != "steps")
                cfFatal("nox: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("nox: needs ") + k);
            return d.getScalar(k);
        };
        const double T = need("T"), O = need("O"), OH = need("OH"), O2 = need("O2");
        const double N2 = need("N2"), NO0 = need("NO0"), dt = need("dt");
        const double stepsF = need("steps");
        if (!(T > 0) || O < 0 || OH < 0 || O2 < 0 || N2 < 0 || NO0 < 0 || !(dt > 0)
            || !std::isfinite(T + O + OH + O2 + N2 + NO0 + dt))
            cfFatal("nox: T and dt must be > 0; O/OH/O2/N2/NO0 must be finite and >= 0");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1 || stepsF > 1e8)
            cfFatal("nox: steps must be a positive integer");

        // Extended Zeldovich Arrhenius rates (model constants, m3/(kmol s)):
        // O+N2->N+NO, N+O2->NO+O, N+OH->NO+H.
        const double k1 = 1.8e11 * std::exp(-38370.0 / T);
        const double k2 = 1.8e10 * std::exp(-4685.0 / T);
        const double k3 = 7.1e10 * std::exp(-450.0 / T);
        const double lambda = k2 * O2 + k3 * OH;
        if (!(lambda > 0))
            cfFatal("nox: degenerate radical pool (k2*O2 + k3*OH must be > 0)");
        const double r1 = k1 * O * N2;
        const double nSteady = r1 / lambda;
        const double r2 = k2 * nSteady * O2;
        const double r3 = k3 * nSteady * OH;
        const double noRate = r1 + r2 + r3; // = 2*r1 at steady N
        const double tEnd = dt * stepsF;
        const double decay = std::exp(-lambda * tEnd);
        const double nFinal = nSteady * (1.0 - decay);
        const double noFinal = NO0 + 2.0 * r1 * tEnd - nSteady * (1.0 - decay);
        std::cout << "nox: T " << num(T) << " O " << num(O) << " OH " << num(OH)
                  << " O2 " << num(O2) << " N2 " << num(N2) << " NO0 " << num(NO0) << "\n";
        std::cout << "nox: k1 " << num(k1) << " k2 " << num(k2) << " k3 " << num(k3)
                  << " lambda " << num(lambda) << " nSteady " << num(nSteady) << "\n";
        std::cout << "nox: rate1 " << num(r1) << " rate2 " << num(r2) << " rate3 " << num(r3)
                  << " noRate " << num(noRate) << " fracO2 " << num(lambda > 0 ? k2 * O2 / lambda : 0.0)
                  << " fracOH " << num(lambda > 0 ? k3 * OH / lambda : 0.0) << "\n";
        std::cout << "nox: tEnd " << num(tEnd) << " NOFinal " << num(noFinal)
                  << " NOIncrement " << num(noFinal - NO0) << " NFinal " << num(nFinal)
                  << " NTransient " << num(nSteady - nFinal) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "nox fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
