#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/GasPvtCorr.h"

namespace cf::pvt
{

namespace
{
constexpr scalar kRankinePerKelvin = 1.8;
constexpr scalar kPsiaPerPascal = 1.0 / 6894.757293168;
constexpr scalar kLbmPerCubicFootPerKgPerCubicMetre = 0.0624279606;
constexpr scalar kCentipoisePerPascalSecond = 1000.0;
} // namespace

PseudoCritical suttonPseudoCritical(scalar specificGravity)
{
    if (!(specificGravity > 0.0))
        cfFatal("pvt: Sutton pseudo-criticals need a positive specific gravity");
    const scalar g = specificGravity;
    PseudoCritical pc;
    // Published in field units (degR / psia), converted on return.
    const scalar tpcR = 169.0 + 314.0 * g - 71.3 * g * g;
    const scalar ppcPsia = 787.0 - 147.0 * g - 7.5 * g * g;
    if (!(tpcR > 0.0) || !(ppcPsia > 0.0))
        cfFatal("pvt: Sutton pseudo-criticals are non-positive for this gravity");
    pc.Tpc = tpcR / kRankinePerKelvin;
    pc.Ppc = ppcPsia / kPsiaPerPascal;
    return pc;
}

PseudoCritical wichertAzizCorrection(const PseudoCritical& pc,
                                     scalar yH2S, scalar yCO2)
{
    if (!(yH2S >= 0.0) || !(yCO2 >= 0.0) || !(yH2S + yCO2 <= 1.0))
        cfFatal("pvt: Wichert-Aziz needs 0 <= yH2S, yCO2 and yH2S + yCO2 <= 1");
    const scalar A = yH2S + yCO2;
    const scalar B = yH2S;
    const scalar tpcR = pc.Tpc * kRankinePerKelvin;
    const scalar ppcPsia = pc.Ppc * kPsiaPerPascal;
    // eps is a temperature offset expressed in degR.
    const scalar eps = 120.0 * (std::pow(A, 0.9) - std::pow(A, 1.6))
                     + 15.0 * (std::pow(B, 0.5) - std::pow(B, 4.0));
    const scalar tpcAdjR = tpcR - eps;
    if (!(tpcAdjR > 0.0))
        cfFatal("pvt: Wichert-Aziz drives the pseudo-critical temperature non-positive");
    PseudoCritical out;
    out.Tpc = tpcAdjR / kRankinePerKelvin;
    out.Ppc = ppcPsia * tpcAdjR / (tpcR + B * (1.0 - B) * eps) / kPsiaPerPascal;
    return out;
}

scalar lgeGasViscosity(scalar T, scalar rho, scalar MW)
{
    if (!(T > 0.0) || !(rho > 0.0) || !(MW > 0.0))
        cfFatal("pvt: Lee-Gonzalez-Eakin needs positive T, rho and MW");
    const scalar tR = T * kRankinePerKelvin;
    const scalar rhoF = rho * kLbmPerCubicFootPerKgPerCubicMetre;
    const scalar xv = 3.5 + 986.4 / tR + 0.01 * MW;
    const scalar yv = 2.4 - 0.2 * xv;
    const scalar kv = (9.4 + 0.02 * MW) * std::pow(tR, 1.5)
                    / (209.0 + 19.0 * MW + tR);
    const scalar muCp = 1.0e-4 * kv * std::exp(xv * std::pow(rhoF / 62.4, yv));
    return muCp / kCentipoisePerPascalSecond;
}

} // namespace cf::pvt
