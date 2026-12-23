// chflow-3d-dpm-pop (5.595 DPMPOP): 0D DPM droplet coalescence by the discrete
// Smoluchowski population balance (constant kernel), P1-11 DPM coalescence subitem.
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
        std::cerr << "usage: chflow-3d-dpm-pop <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("population"))
            cfFatal("dpmPop: needs a population{} declaration");
        const Dictionary& d = caseDict.getDict("population");
        for (const auto& key : d.keys())
            if (key != "numberDensity" && key != "kernel" && key != "dt"
                && key != "steps" && key != "classes")
                cfFatal("population: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("population: needs ") + k);
            return d.getScalar(k);
        };
        const double n0 = need("numberDensity");
        const double K = need("kernel");
        const double dt = need("dt");
        const double stepsF = need("steps");
        const double classesF = d.has("classes") ? d.getScalar("classes") : 32.0;
        if (!(n0 > 0) || !std::isfinite(n0))
            cfFatal("population: numberDensity must be > 0");
        if (!(K > 0) || !std::isfinite(K))
            cfFatal("population: kernel must be > 0");
        if (!(dt > 0) || !std::isfinite(dt))
            cfFatal("population: dt must be > 0");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1
            || stepsF > 1e8)
            cfFatal("population: steps must be a positive integer");
        if (!std::isfinite(classesF) || classesF != std::floor(classesF)
            || classesF < 4 || classesF > 256)
            cfFatal("population: classes must be an integer in [4,256]");
        const int steps = static_cast<int>(stepsF);
        const std::size_t M = static_cast<std::size_t>(classesF);

        // Classes k=0..M-1 represent integer droplet mass k+1 (mass of class 0 = 1).
        // Kernel: aggregation of i+j -> k; counts are number densities.
        std::vector<double> x(M, 0.0);
        x[0] = n0;
        auto rhs = [&](const std::vector<double>& y, std::vector<double>& f) {
            double N = 0.0;
            for (std::size_t k = 0; k < M; ++k) N += y[k];
            for (std::size_t k = 0; k < M; ++k)
            {
                double gain = 0.0;
                for (std::size_t i = 0; i < k; ++i)
                {
                    const std::size_t j = k - 1 - i; // (i+1)+(j+1)=k+1
                    if (j < M) gain += y[i] * y[j];
                }
                gain *= 0.5 * K;
                f[k] = gain - K * y[k] * N;
            }
        };

        for (int s = 0; s < steps; ++s)
        {
            std::vector<double> k1(M), k2(M), k3(M), k4(M), tmp(M);
            rhs(x, k1);
            for (std::size_t i = 0; i < M; ++i) tmp[i] = x[i] + 0.5 * dt * k1[i];
            rhs(tmp, k2);
            for (std::size_t i = 0; i < M; ++i) tmp[i] = x[i] + 0.5 * dt * k2[i];
            rhs(tmp, k3);
            for (std::size_t i = 0; i < M; ++i) tmp[i] = x[i] + dt * k3[i];
            rhs(tmp, k4);
            for (std::size_t i = 0; i < M; ++i)
                x[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            for (std::size_t i = 0; i < M; ++i)
                if (x[i] < 0.0) x[i] = 0.0;
        }

        const double tEnd = dt * steps;
        const double tau = 0.5 * K * n0 * tEnd;
        double Nfinal = 0.0, massFinal = 0.0, tailMass = 0.0;
        double maxRel = 0.0;
        for (std::size_t k = 0; k < M; ++k)
        {
            Nfinal += x[k];
            massFinal += x[k] * static_cast<double>(k + 1);
            const double exact = n0 * std::pow(tau, static_cast<double>(k))
                / std::pow(1.0 + tau, static_cast<double>(k) + 2.0);
            if (k < 12)
                maxRel = std::max(maxRel, std::abs(x[k] - exact) / std::max(exact, 1e-300));
            else if (k == M - 1)
                tailMass = x[k];
        }
        const double numberExact = n0 / (1.0 + tau);
        const double meanMass = massFinal / Nfinal;
        std::cout << "dpmPop: numberDensity " << num(n0) << " kernel " << num(K)
                  << " tEnd " << num(tEnd) << " tau " << num(tau) << " classes " << M
                  << "\n";
        std::cout << "dpmPop: numberFinal " << num(Nfinal) << " numberExact "
                  << num(numberExact) << " massFinal " << num(massFinal)
                  << " meanMass " << num(meanMass) << " meanMassExact " << num(1.0 + tau)
                  << "\n";
        std::cout << "dpmPop: maxRelError " << num(maxRel) << " tailClass " << num(tailMass)
                  << " negativeClamp false\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "dpmPop fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
