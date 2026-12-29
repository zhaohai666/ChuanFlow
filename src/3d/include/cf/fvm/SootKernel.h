// 5.700 (P1 soot): two-equation acetylene-based soot point kernel, shared by
// the chflow-3d-soot app and the chflow-3d-combustion optional field post-pass.
//
// State: soot mass concentration m [kg/m3] and particle number density N [1/m3].
// The particle cloud is monodisperse with spherical primaries, so
//   f_v = m / rhoSoot,
//   d_p = (6 f_v / (pi N))^(1/3),
//   A_s = pi N d_p^2  (surface area per unit volume, m2/m3).
// Rates (all kinetic constants are DECLARED by the case; no built-in table):
//   w_nuc = A_nuc exp(-E_nuc/(R T)) C_C2H2          [kg/(m3 s)]
//   w_sg  = A_sg  exp(-E_sg /(R T)) C_C2H2 A_s      [kg/(m3 s)]
//   w_ox  = A_ox  exp(-E_ox /(R T)) C_O2   A_s      [kg/(m3 s)]
//   dm/dt = w_nuc + w_sg - w_ox
//   dN/dt = w_nuc / m_p0,  m_p0 = rhoSoot pi dPrimary^3 / 6
// where C_i = X_i p / (8314.462618 T) is the ideal-gas molar concentration in
// kmol/m3, R = 8314.462618 J/(kmol K), and m is clamped non-negative. The
// nucleation/surface-growth/oxidation steps are the standard acetylene
// two-equation structure (Leung-type); the constants stay user supplied so the
// kernel makes no unverified literature-table claim.
#ifndef CF_FVM_SOOT_KERNEL_H
#define CF_FVM_SOOT_KERNEL_H

#include <algorithm>
#include <cmath>

namespace cf
{
namespace soot
{

constexpr double kGasR = 8314.462618;   // J/(kmol K)
constexpr double kPi = 3.14159265358979323846;

struct SootKinetics
{
    double rhoSoot = 1800.0;   // kg/m3
    double dPrimary = 2.0e-8;  // m
    double A_nuc = 0.0;        // kg/(kmol s) times exp factor
    double E_nuc = 0.0;        // J/mol (used as J/kmol / 1000 below)
    double A_sg = 0.0;         // declared surface-growth pre-exponential
    double E_sg = 0.0;
    double A_ox = 0.0;         // declared oxidation pre-exponential
    double E_ox = 0.0;
};

struct SootState
{
    double massConc = 0.0;     // kg/m3
    double number = 0.0;       // 1/m3
};

struct SootDiagnostics
{
    double fv = 0.0;
    double dp = 0.0;
    double area = 0.0;
    double wNuc = 0.0;
    double wSg = 0.0;
    double wOx = 0.0;
    double cC2H2 = 0.0;
    double cO2 = 0.0;
    double kExpNuc = 0.0, kExpSg = 0.0, kExpOx = 0.0;
};

inline SootDiagnostics diagnose(double T, double p, double XC2H2, double XO2,
                                double massConc, double number,
                                const SootKinetics& k)
{
    SootDiagnostics d;
    d.cC2H2 = XC2H2 * p / (kGasR * T);
    d.cO2 = XO2 * p / (kGasR * T);
    d.kExpNuc = std::exp(-k.E_nuc * 1000.0 / (kGasR * T));
    d.kExpSg = std::exp(-k.E_sg * 1000.0 / (kGasR * T));
    d.kExpOx = std::exp(-k.E_ox * 1000.0 / (kGasR * T));
    d.fv = std::max(massConc, 0.0) / k.rhoSoot;
    if (massConc > 0.0 && number > 0.0)
    {
        d.dp = std::cbrt(6.0 * d.fv / (kPi * number));
        d.area = kPi * number * d.dp * d.dp;
    }
    d.wNuc = k.A_nuc * d.kExpNuc * d.cC2H2;
    d.wSg = k.A_sg * d.kExpSg * d.cC2H2 * d.area;
    d.wOx = k.A_ox * d.kExpOx * d.cO2 * d.area;
    return d;
}

inline SootState derivative(double T, double p, double XC2H2, double XO2,
                            const SootState& s, const SootKinetics& k)
{
    const SootDiagnostics d = diagnose(T, p, XC2H2, XO2, s.massConc, s.number, k);
    const double m0 = k.rhoSoot * kPi * k.dPrimary * k.dPrimary * k.dPrimary / 6.0;
    SootState out;
    out.massConc = d.wNuc + d.wSg - d.wOx;
    out.number = (m0 > 0.0) ? d.wNuc / m0 : 0.0;
    return out;
}

/// RK4 over a fixed number of steps of size dt. A negative intermediate mass is
/// never fed to the rate law (diagnose clamps mass to zero); the committed state
/// is clamped to non-negative after each step.
inline SootState integrate(double T, double p, double XC2H2, double XO2,
                           const SootState& initial, const SootKinetics& k,
                           double dt, int steps)
{
    SootState s = initial;
    s.massConc = std::max(s.massConc, 0.0);
    s.number = std::max(s.number, 0.0);
    for (int i = 0; i < steps; ++i)
    {
        SootState k1 = derivative(T, p, XC2H2, XO2, s, k);
        SootState s2{s.massConc + 0.5 * dt * k1.massConc,
                     s.number + 0.5 * dt * k1.number};
        SootState k2 = derivative(T, p, XC2H2, XO2, s2, k);
        SootState s3{s.massConc + 0.5 * dt * k2.massConc,
                     s.number + 0.5 * dt * k2.number};
        SootState k3 = derivative(T, p, XC2H2, XO2, s3, k);
        SootState s4{s.massConc + dt * k3.massConc,
                     s.number + dt * k3.number};
        SootState k4 = derivative(T, p, XC2H2, XO2, s4, k);
        s.massConc += dt / 6.0 * (k1.massConc + 2.0 * k2.massConc
                                 + 2.0 * k3.massConc + k4.massConc);
        s.number += dt / 6.0 * (k1.number + 2.0 * k2.number
                               + 2.0 * k3.number + k4.number);
        s.massConc = std::max(s.massConc, 0.0);
        s.number = std::max(s.number, 0.0);
    }
    return s;
}

} // namespace soot
} // namespace cf

#endif
