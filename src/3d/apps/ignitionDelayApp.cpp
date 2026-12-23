// chflow-3d-ignition (5.597 IGNITION): 0D homogeneous constant-volume ignition
// with single-step Arrhenius chemistry and constant cp (P1-12 ignition subitem).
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
        std::cerr << "usage: chflow-3d-ignition <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("ignition"))
            cfFatal("ignition: needs an ignition{} declaration");
        const Dictionary& d = caseDict.getDict("ignition");
        for (const auto& key : d.keys())
            if (key != "T0" && key != "Yf0" && key != "Yo0" && key != "preExponential"
                && key != "activationTemperature" && key != "heatRelease" && key != "cp"
                && key != "dt" && key != "steps" && key != "stoich")
                cfFatal("ignition: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("ignition: needs ") + k);
            return d.getScalar(k);
        };
        const double T0 = need("T0"), Yf0 = need("Yf0"), Yo0 = need("Yo0");
        const double A = need("preExponential"), EaR = need("activationTemperature");
        const double Q = need("heatRelease"), cp = need("cp"), dt = need("dt");
        const double stepsF = need("steps");
        const double s = d.has("stoich") ? d.getScalar("stoich") : 1.0;
        if (!(T0 > 0) || !(Yf0 > 0 && Yf0 <= 1) || !(Yo0 > 0 && Yo0 <= 1)
            || !(A > 0) || !(EaR > 0) || !(Q > 0) || !(cp > 0) || !(dt > 0)
            || !(s > 0) || !std::isfinite(T0 + Yf0 + Yo0 + A + EaR + Q + cp + dt + s))
            cfFatal("ignition: T0/Yf0/Yo0/preExponential/activationTemperature/heatRelease/cp/dt/stoich must be > 0");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1 || stepsF > 1e8)
            cfFatal("ignition: steps must be a positive integer");
        const int steps = static_cast<int>(stepsF);

        double Yf = Yf0, Yo = Yo0, T = T0;
        auto rhs = [&](double yf, double yo, double t, double& dyf, double& dyo, double& dT) {
            const double k = A * std::exp(-EaR / t);
            const double w = k * yf * yo;
            dyf = -w;
            dyo = -s * w;
            dT = (Q / cp) * w;
        };
        double tIgn = -1.0, maxSource = -1.0, Tign = T0;
        for (int n = 0; n < steps; ++n)
        {
            double a1, b1, c1, a2, b2, c2, a3, b3, c3, a4, b4, c4;
            rhs(Yf, Yo, T, a1, b1, c1);
            rhs(Yf + 0.5 * dt * a1, Yo + 0.5 * dt * b1, T + 0.5 * dt * c1, a2, b2, c2);
            rhs(Yf + 0.5 * dt * a2, Yo + 0.5 * dt * b2, T + 0.5 * dt * c2, a3, b3, c3);
            rhs(Yf + dt * a3, Yo + dt * b3, T + dt * c3, a4, b4, c4);
            const double src = c2; // midpoint heat release rate proxy
            Yf += dt / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4);
            Yo += dt / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4);
            T += dt / 6.0 * (c1 + 2 * c2 + 2 * c3 + c4);
            if (src > maxSource)
            {
                maxSource = src;
                tIgn = (n + 0.5) * dt;
                Tign = T;
            }
        }
        const double tEnd = dt * steps;
        std::cout << "ignition: T0 " << num(T0) << " Yf0 " << num(Yf0) << " Yo0 " << num(Yo0)
                  << " preExponential " << num(A) << " activationTemperature " << num(EaR)
                  << " heatRelease " << num(Q) << " cp " << num(cp) << " stoich " << num(s)
                  << " dt " << num(dt) << " steps " << steps << "\n";
        std::cout << "ignition: ignitionTime " << num(tIgn) << " maxHeatRelease " << num(maxSource)
                  << " Tign " << num(Tign) << " Tfinal " << num(T) << " YfFinal " << num(Yf)
                  << " YoFinal " << num(Yo) << "\n";
        const double energyErr = cp * (T - T0) - Q * (Yf0 - Yf);
        const double stoichErr = (Yo - Yo0) - s * (Yf - Yf0);
        std::cout << "ignition: tEnd " << num(tEnd) << " energyResidual " << num(energyErr)
                  << " stoichResidual " << num(stoichErr) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "ignition fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
