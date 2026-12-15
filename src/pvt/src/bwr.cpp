#include <cmath>
#include <algorithm>
#include <map>

#include "cf/common/Error.h"
#include "cf/pvt/Bwr.h"

namespace cf::pvt
{

namespace
{

// Published unit system: p kPa, v m3/kmol, rho kmol/m3, T K. The numeric
// value equals kGasConstant (J/(mol K)) because 1 J/mol == 1 kPa m3/kmol.
constexpr scalar kRuKmol = 8.314462618; // kPa m3 / (kmol K)

void bwrCheckCoeffs(const BwrCoeffs& k)
{
    if (!std::isfinite(k.A0) || !std::isfinite(k.B0) || !std::isfinite(k.C0)
        || !std::isfinite(k.a) || !std::isfinite(k.b) || !std::isfinite(k.c)
        || !std::isfinite(k.alpha) || !std::isfinite(k.gamma))
        cfFatal("pvt: bwr coefficients must be finite");
}

} // namespace

BwrCoeffs bwrCoefficients(const Component& comp, bool& found)
{
    // Cengel & Boles, Table 3-4(b) (SI): the eight published constants per
    // fluid, verbatim. Only the four rows reproduced by independent public
    // sources (the book's own worked example, the 2024 过程工程学报 methane
    // reprint, and the JPT-era English-unit natural-gas table after unit
    // conversion) are built in; every other fluid must declare its row
    // in-case (bwr coefficients { }) or is refused by the caller.
    static const std::map<std::string, BwrCoeffs> table = {
        {"methane",       {187.91, 0.04260, 2.286e6, 5.00,   0.003380,
                           2.578e5, 1.244e-4, 0.0060, true}},
        {"nitrogen",      {106.73, 0.04074, 8.164e5, 2.54,   0.002328,
                           7.379e4, 1.272e-4, 0.0053, true}},
        {"carbonDioxide", {277.30, 0.04991, 1.404e7, 13.86,  0.007210,
                           1.511e6, 8.470e-5, 0.00539, true}},
        {"nButane",       {1021.6, 0.12436, 1.006e8, 190.68, 0.039998,
                           3.205e7, 1.101e-3, 0.0340, true}},
    };
    const auto it = table.find(comp.name);
    found = it != table.end();
    return found ? it->second : BwrCoeffs{};
}

scalar bwrPressure(const BwrCoeffs& k, scalar T, scalar rho)
{
    if (!(T > 0.0)) cfFatal("pvt: bwr temperature must be positive");
    if (!(rho > 0.0)) cfFatal("pvt: bwr density must be positive");
    bwrCheckCoeffs(k);

    const scalar r2 = rho * rho;
    const scalar r3 = r2 * rho;
    return kRuKmol * T * rho
         + (k.B0 * kRuKmol * T - k.A0 - k.C0 / (T * T)) * r2
         + (k.b * kRuKmol * T - k.a) * r3
         + k.a * k.alpha * r3 * r3
         + (k.c * r3 / (T * T)) * (1.0 + k.gamma * r2)
             * std::exp(-k.gamma * r2);
}

BwrState bwrDensitySolve(const BwrCoeffs& k, scalar T, scalar pKPa,
                         int maxIter)
{
    if (!(pKPa > 0.0)) cfFatal("pvt: bwr pressure must be positive");
    if (maxIter <= 0) cfFatal("pvt: bwr maxIter must be positive");
    bwrCheckCoeffs(k);

    BwrState s;
    scalar rho = pKPa / (kRuKmol * T); // ideal-gas start
    scalar res = bwrPressure(k, T, rho) - pKPa;
    int iter = 0;
    for (; iter < maxIter && std::abs(res) > 1e-10; ++iter)
    {
        const scalar h = 1e-6 * rho;
        const scalar slope = (bwrPressure(k, T, rho + h)
                            - bwrPressure(k, T, rho - h)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        // trust region: never move more than a factor of 1.5 (or 0.5) in rho
        const scalar step = std::clamp(-res / slope, -0.5 * rho, 0.5 * rho);
        rho = std::max(rho + step, 1e-9);
        res = bwrPressure(k, T, rho) - pKPa;
    }
    s.rho = rho;
    s.Z = pKPa / (kRuKmol * T * rho);
    s.residual = res;
    s.iterations = iter;
    s.converged = std::abs(res) <= 1e-10;
    return s;
}

} // namespace cf::pvt
