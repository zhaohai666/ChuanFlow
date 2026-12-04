#include <cmath>
#include <algorithm>

#include "cf/common/Error.h"
#include "cf/pvt/Iapws95.h"

namespace cf::pvt
{

namespace
{

/// alpha^r and delta * d/ddelta (alpha^r) at (tau, delta).
void helmholtzResidual(const Iapws95Fluid& f, double tau, double delta,
                       double& ar, double& dardd)
{
    ar = 0.0;
    dardd = 0.0;
    for (std::size_t i = 0; i < f.resN.size(); ++i)
    {
        const double dd = std::pow(delta, f.resD[i]);
        const double gate = f.resL[i] == 0.0
            ? 1.0 : std::exp(-std::pow(delta, f.resL[i]));
        const double v = f.resN[i] * dd * std::pow(tau, f.resT[i]) * gate;
        ar += v;
        const double dl = f.resL[i] == 0.0 ? 0.0
            : f.resL[i] * std::pow(delta, f.resL[i]);
        dardd += v * (f.resD[i] - dl);
    }
}

} // namespace

scalar iapws95Pressure(const Iapws95Fluid& f, scalar T, scalar rho)
{
    if (!(T > 0.0)) cfFatal("pvt: iapws95 temperature must be positive");
    if (!(rho > 0.0)) cfFatal("pvt: iapws95 density must be positive");
    // IAPWS-95 uses delta = rho/rhoc and tau = Tc/T with the water critical
    // constants (Tc = 647.096 K, rhoc = 17.873736 mol/m3). The case declares
    // the coefficients in those reduced units.
    constexpr double kTc = 647.096;
    constexpr double kRhoc = 17873.736; // 322 kg/m3 / 18.015268 g/mol
    const double tau = kTc / T;
    const double delta = rho / kRhoc;
    double ar = 0.0, dardd = 0.0;
    helmholtzResidual(f, tau, delta, ar, dardd);
    // helmholtzResidual's second output is ALREADY delta * d(alpha^r)/d(delta)
    return rho * kGasConstant * T * (1.0 + dardd);
}

scalar iapws95Density(const Iapws95Fluid& f, scalar T, scalar p,
                      double& residual, int& iterations, bool& converged)
{
    if (!(p > 0.0)) cfFatal("pvt: iapws95 pressure must be positive");
    scalar rho = p / (kGasConstant * T);
    residual = iapws95Pressure(f, T, rho) - p;
    for (iterations = 0; iterations < 200 && std::abs(residual) > 1e-10; ++iterations)
    {
        const scalar h = 1e-6 * rho;
        const scalar slope = (iapws95Pressure(f, T, rho + h)
                            - iapws95Pressure(f, T, rho - h)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        const scalar step = std::clamp(-residual / slope, -0.5 * rho, 0.5 * rho);
        rho = std::max(rho + step, 1e-9);
        residual = iapws95Pressure(f, T, rho) - p;
    }
    converged = std::abs(residual) <= 1e-10;
    return rho;
}

Iapws95Fluid loadIapws95Fluid(const Dictionary& id)
{
    Iapws95Fluid f;
    f.idealN = id.getScalarList("idealN");
    f.idealJ = id.getScalarList("idealJ");
    if (f.idealN.size() != f.idealJ.size())
        cfFatal("pvt: iapws95 idealN/idealJ must give the same count");
    const std::vector<double> rn = id.getScalarList("resN");
    const std::vector<double> rd = id.getScalarList("resD");
    const std::vector<double> rt = id.getScalarList("resT");
    const std::vector<double> rl = id.getScalarList("resL");
    if (rn.size() != rd.size() || rn.size() != rt.size() || rn.size() != rl.size())
        cfFatal("pvt: iapws95 resN/resD/resT/resL must give the same count");
    f.resN = rn;
    f.resD = rd;
    f.resT = rt;
    f.resL = rl;
    return f;
}

} // namespace cf::pvt
