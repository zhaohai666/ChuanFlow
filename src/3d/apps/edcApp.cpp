// chflow-3d-edc (5.606 EDC): Magnussen EDC fine-structure scales + 0D
// partially stirred reactor with Arrhenius chemistry (P1-12 EDC arm).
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
constexpr double kCxi = 2.1377;
constexpr double kCtau = 0.4082;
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
        std::cerr << "usage: chflow-3d-edc <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("edc"))
            cfFatal("edc: needs an edc{} declaration");
        const Dictionary& d = caseDict.getDict("edc");
        const char* allowed[] = {"rho", "mu", "k", "epsilon", "preExponential", "activationTemperature",
                                 "heatRelease", "cp", "YfIn", "YoIn", "Tin", "Yf0", "Yo0", "T0",
                                 "stoich", "dt", "steps"};
        for (const auto& key : d.keys())
        {
            bool ok = false;
            for (const char* a : allowed)
                if (key == a) ok = true;
            if (!ok)
                cfFatal("edc: unknown key '" + key + "'");
        }
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("edc: needs ") + k);
            return d.getScalar(k);
        };
        const double rho = need("rho"), mu = need("mu"), kTurb = need("k"), eps = need("epsilon");
        const double A = need("preExponential"), EaR = need("activationTemperature");
        const double Q = need("heatRelease"), cp = need("cp");
        const double YfIn = need("YfIn"), YoIn = need("YoIn"), Tin = need("Tin");
        const double Yf0 = need("Yf0"), Yo0 = need("Yo0"), T0 = need("T0");
        const double s = d.has("stoich") ? d.getScalar("stoich") : 1.0;
        const double dt = need("dt"), stepsF = need("steps");
        if (!(rho > 0) || !(mu > 0) || !(kTurb > 0) || !(eps > 0) || !(A > 0) || !(EaR > 0)
            || !(Q > 0) || !(cp > 0) || !(Tin > 0) || !(T0 > 0) || !(s > 0)
            || !(YfIn >= 0 && YfIn <= 1) || !(YoIn >= 0 && YoIn <= 1)
            || !(Yf0 >= 0 && Yf0 <= 1) || !(Yo0 >= 0 && Yo0 <= 1) || !(dt > 0)
            || !std::isfinite(rho + mu + kTurb + eps + A + EaR + Q + cp + YfIn + YoIn + Tin
                              + Yf0 + Yo0 + T0 + s + dt))
            cfFatal("edc: physical inputs must be > 0 with mass fractions in [0,1]");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1 || stepsF > 1e8)
            cfFatal("edc: steps must be a positive integer");
        const int steps = static_cast<int>(stepsF);

        const double nu = mu / rho;
        const double tauStar = kCtau * std::sqrt(nu / eps);
        const double gammaStar = kCxi * std::pow(nu * eps / (kTurb * kTurb), 0.25);
        const double gammaFine = gammaStar / (1.0 + gammaStar);
        const double mixRate = 1.0 / tauStar;

        double Yf = Yf0, Yo = Yo0, T = T0;
        auto rhs = [&](double yf, double yo, double t, double& dyf, double& dyo, double& dT) {
            const double kArr = A * std::exp(-EaR / t);
            const double w = kArr * yf * yo;
            dyf = -w + mixRate * (YfIn - yf);
            dyo = -s * w + mixRate * (YoIn - yo);
            dT = (Q / cp) * w + mixRate * (Tin - t);
        };
        double maxW = 0.0, maxT = T0;
        for (int n = 0; n < steps; ++n)
        {
            double a1, b1, c1, a2, b2, c2, a3, b3, c3, a4, b4, c4;
            rhs(Yf, Yo, T, a1, b1, c1);
            rhs(Yf + 0.5 * dt * a1, Yo + 0.5 * dt * b1, T + 0.5 * dt * c1, a2, b2, c2);
            rhs(Yf + 0.5 * dt * a2, Yo + 0.5 * dt * b2, T + 0.5 * dt * c2, a3, b3, c3);
            rhs(Yf + dt * a3, Yo + dt * b3, T + dt * c3, a4, b4, c4);
            const double wMid = A * std::exp(-EaR / (T + 0.5 * dt * c1)) * (Yf + 0.5 * dt * a1) * (Yo + 0.5 * dt * b1);
            if (wMid > maxW) maxW = wMid;
            Yf += dt / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4);
            Yo += dt / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4);
            T += dt / 6.0 * (c1 + 2 * c2 + 2 * c3 + c4);
            if (T > maxT) maxT = T;
        }
        const double tEnd = dt * steps;
        // mixing-only analytic relaxation check for the reservoir deviation
        const double relax = std::exp(-mixRate * tEnd);
        std::cout << "edc: rho " << num(rho) << " mu " << num(mu) << " k " << num(kTurb)
                  << " epsilon " << num(eps) << " Cxi " << num(kCxi) << " Ctau " << num(kCtau) << "\n";
        std::cout << "edc: nu " << num(nu) << " tauStar " << num(tauStar) << " gammaStar " << num(gammaStar)
                  << " gammaFine " << num(gammaFine) << " mixRate " << num(mixRate) << "\n";
        std::cout << "edc: YfIn " << num(YfIn) << " YoIn " << num(YoIn) << " Tin " << num(Tin)
                  << " Yf0 " << num(Yf0) << " Yo0 " << num(Yo0) << " T0 " << num(T0)
                  << " preExponential " << num(A) << " activationTemperature " << num(EaR)
                  << " heatRelease " << num(Q) << " cp " << num(cp) << " stoich " << num(s)
                  << " dt " << num(dt) << " steps " << steps << "\n";
        std::cout << "edc: Yf " << num(Yf) << " Yo " << num(Yo) << " T " << num(T)
                  << " maxReactionRate " << num(maxW) << " maxT " << num(maxT)
                  << " tEnd " << num(tEnd) << " relaxFactor " << num(relax) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "edc fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
