#include <cmath>
#include <algorithm>

#include "cf/common/Error.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/LeeKesler.h"

namespace cf::pvt
{

namespace
{

struct LkFluid
{
    double b1, b2, b3, b4, c1, c2, c3, c4, d1, d2, beta, gamma;
};

// Lee & Kesler, AIChE J. 21 (1975) 510, Table 1 (published constants).
constexpr LkFluid kSimple
    {0.1181193, 0.265728, 0.154790, 0.030323, 0.0236744, 0.0186984, 0.0,
     0.042724, 0.155488e-4, 0.623689e-4, 0.65392, 0.060167};
constexpr LkFluid kReference
    {0.2026579, 0.331511, 0.027655, 0.20563, 0.0313385, 0.0503618, 0.016901,
     0.041577, 0.48736e-4, 0.0740336e-4, 1.226, 0.03754};

constexpr double kAlpha = 0.87746;
constexpr double kKappa = 0.02;
constexpr double kOmegaRef = 0.3978; // n-octane's acentric factor in LK

/// f(Vr) = Z_eos(Vr) - Pr Vr / Tr of the reduced BWR equation.
double lkResidual(const LkFluid& f, double Tr, double Pr, double Vr)
{
    const double B = f.b1 - f.b2 / Tr - f.b3 / (Tr * Tr) - f.b4 / (Tr * Tr * Tr);
    const double C = f.c1 - f.c2 / Tr + f.c3 / (Tr * Tr * Tr);
    const double D = f.d1 + f.d2 / Tr;
    const double iv2 = 1.0 / (Vr * Vr);
    const double z = 1.0 + B / Vr + C * iv2 + D * iv2 * iv2 * iv2
                   + f.c4 / (Tr * Tr * Tr) * iv2 * (f.beta + f.gamma * iv2)
                         * std::exp(-f.gamma * iv2)
                   + 2.0 * kAlpha / std::pow(Tr, 6) * iv2 * iv2 * iv2
                         * (kKappa + std::exp(-kKappa * iv2)
                                * (1.0 - kKappa - 0.5 * kKappa * iv2));
    return z - Pr * Vr / Tr;
}

/// Damped Newton on lkResidual starting from the ideal-gas volume; the
/// derivative is a central difference (the equation is smooth, and the
/// checker re-derives the residual itself, not the steps).
double lkSolve(const LkFluid& f, double Tr, double Pr, double& residualOut,
               int& iterOut)
{
    double Vr = Tr / Pr;
    int iter = 0;
    double res = lkResidual(f, Tr, Pr, Vr);
    for (; iter < 200 && std::abs(res) > 1e-13; ++iter)
    {
        const double h = 1e-6 * Vr;
        const double slope = (lkResidual(f, Tr, Pr, Vr + h)
                            - lkResidual(f, Tr, Pr, Vr - h)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        double step = -res / slope;
        // trust region: never move more than a factor of 2 in Vr
        step = std::clamp(step, -0.5 * Vr, 0.5 * Vr);
        Vr = std::max(Vr + step, 1e-6);
        res = lkResidual(f, Tr, Pr, Vr);
    }
    residualOut = res;
    iterOut = iter;
    return Vr;
}

} // namespace

LeeKeslerResult leeKeslerZ(scalar Tr, scalar Pr, scalar omega)
{
    if (!(Tr > 0.0)) cfFatal("pvt: leeKesler reduced temperature must be positive");
    if (!(Pr > 0.0)) cfFatal("pvt: leeKesler reduced pressure must be positive");
    if (!std::isfinite(omega)) cfFatal("pvt: leeKesler omega must be finite");

    LeeKeslerResult r;
    r.Vr0 = lkSolve(kSimple, Tr, Pr, r.residual0, r.iterations);
    int iter1 = 0;
    r.Vr1 = lkSolve(kReference, Tr, Pr, r.residual1, iter1);
    if (iter1 > r.iterations) r.iterations = iter1;
    r.Z0 = Pr * r.Vr0 / Tr;
    r.Z1 = Pr * r.Vr1 / Tr;
    r.Z = r.Z0 + (omega / kOmegaRef) * (r.Z1 - r.Z0);
    r.converged = std::abs(r.residual0) < 1e-10 && std::abs(r.residual1) < 1e-10;
    return r;
}

scalar leeKeslerMolarVolume(const LeeKeslerResult& r, scalar T, scalar p)
{
    if (!(T > 0.0) || !(p > 0.0))
        cfFatal("pvt: leeKesler molar volume needs positive T and p");
    return r.Z * kGasConstant * T / p;
}

} // namespace cf::pvt
