// chflow-3d-adapt-dt (5.610 ADAPDT): embedded Euler/Heun adaptive time-step kernel.
// Integrates du/dt = lambda*u with PI step-size control, rejection and clipping.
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
std::string num(double v) { std::ostringstream os; os << std::setprecision(12) << v; return os.str(); }
}
int main(int argc, char** argv)
{
    if (argc < 2) { std::cerr << "usage: chflow-3d-adapt-dt <case.dict>\n"; return 2; }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("adaptiveDt")) cfFatal("adaptiveDt: needs an adaptiveDt{} declaration");
        const Dictionary& d = caseDict.getDict("adaptiveDt");
        for (const auto& k : d.keys())
            if (k != "lambda" && k != "tEnd" && k != "dtInit" && k != "dtMin" && k != "dtMax"
                && k != "atol" && k != "rtol" && k != "u0" && k != "safety" && k != "maxSteps")
                cfFatal("adaptiveDt: unknown key '" + k + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("adaptiveDt: needs ") + k);
            return d.getScalar(k);
        };
        const double lambda = need("lambda"), tEnd = need("tEnd"), dtInit = need("dtInit");
        const double dtMin = need("dtMin"), dtMax = need("dtMax");
        const double atol = need("atol"), rtol = need("rtol");
        const double u0 = d.has("u0") ? d.getScalar("u0") : 1.0;
        const double safety = d.has("safety") ? d.getScalar("safety") : 0.9;
        const double maxSteps = d.has("maxSteps") ? d.getScalar("maxSteps") : 100000.0;
        if (!(tEnd > 0) || !(dtInit > 0) || !(dtMin > 0) || !(dtMax >= dtMin) || !(dtInit <= dtMax)
            || !(atol > 0) || !(rtol > 0) || !(safety > 0 && safety <= 1.0)
            || !(maxSteps > 0) || !std::isfinite(lambda + tEnd + dtInit + dtMin + dtMax + atol + rtol + u0 + safety + maxSteps))
            cfFatal("adaptiveDt: invalid range/positivity");
        double t = 0.0, u = u0, dt = dtInit;
        int accepted = 0, rejected = 0, steps = 0;
        double maxErr = 0.0, dtUsedMin = dtMax;
        while (t < tEnd - 1e-15)
        {
            if (steps >= static_cast<int>(maxSteps)) cfFatal("adaptiveDt: maxSteps exceeded");
            double h = std::min(dt, tEnd - t);
            const double k1 = lambda * u;
            const double uEuler = u + h * k1;
            const double uHeun = u + 0.5 * h * (k1 + lambda * uEuler);
            const double err = std::abs(uHeun - uEuler);
            const double tol = atol + rtol * std::max(std::abs(u), std::abs(uHeun));
            ++steps;
            if (err <= tol)
            {
                const double ratio = std::max(err / tol, 1e-16);
                t += h; u = uHeun; ++accepted;
                maxErr = std::max(maxErr, err / std::max(tol, 1e-300));
                dtUsedMin = std::min(dtUsedMin, h);
                // PI-like two-term exponent from order-2 embedded pair
                double fac = safety * std::pow(ratio, -1.0 / 3.0);
                fac = std::clamp(fac, 0.2, 5.0);
                dt = std::clamp(h * fac, dtMin, dtMax);
                if (tEnd - t < dtMin) dt = std::max(dtMin, tEnd - t);
            }
            else
            {
                ++rejected;
                double fac = safety * std::pow(err / std::max(tol, 1e-300), -1.0 / 2.0);
                fac = std::clamp(fac, 0.1, 0.5);
                dt = std::max(dtMin, h * fac);
                if (h <= dtMin * (1.0 + 1e-12)) cfFatal("adaptiveDt: error cannot be met at dtMin");
            }
        }
        const double exact = u0 * std::exp(lambda * tEnd);
        std::cout << "adaptiveDt: lambda " << num(lambda) << " tEnd " << num(tEnd) << " atol " << num(atol)
                  << " rtol " << num(rtol) << " safety " << num(safety) << "\n";
        std::cout << "adaptiveDt: accepted " << accepted << " rejected " << rejected << " steps " << steps
                  << " tFinal " << num(t) << " uFinal " << num(u) << " exact " << num(exact)
                  << " relError " << num(std::abs(u - exact) / std::max(std::abs(exact), 1e-300))
                  << " maxErrRatio " << num(maxErr) << " dtUsedMin " << num(dtUsedMin) << "\n";
    }
    catch (const std::exception& e) { std::cerr << "adaptiveDt fatal: " << e.what() << "\n"; return 1; }
    return 0;
}
